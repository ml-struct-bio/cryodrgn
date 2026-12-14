"""Reconstructing volume(s) from picked cryoEM/ET particles using cryoDRGN-AI.

Example usage
-------------
# Run with fifty total training epochs, the first three of which are for pose search
$ cryodrgn abinit particles.mrcs -o cryodrgn-outs/001_abinit --zdim 8 \
                                   --ctf ctf.pkl -n 50

"""
import os
import sys
import argparse
import pickle
import logging
from datetime import datetime as dt
import time
from types import SimpleNamespace
from typing_extensions import Any
import contextlib

import numpy as np
import torch
import torch.nn.functional as F
from torch.utils.data import DataLoader

from cryodrgn.mrcfile import write_mrc
from cryodrgn.lattice import Lattice
from cryodrgn import utils, dataset, ctf
from cryodrgn.losses import kl_divergence_conf, l1_regularizer, l2_frequency_bias
from cryodrgn.models_ai import DrgnAI, MyDataParallel
from cryodrgn.masking import CircularMask, FrequencyMarchingMask
from cryodrgn.analysis_drgnai import ModelAnalyzer
from cryodrgn.config import save as save_config

import warnings

warnings.filterwarnings("ignore", category=FutureWarning)


def add_args(parser: argparse.ArgumentParser) -> None:
    """The command-line arguments for use with the command `cryodrgn abinit`."""

    parser.add_argument(
        "particles",
        type=os.path.abspath,
        help="Input particles (.mrcs, .star, .cs, or .txt)",
    )
    parser.add_argument(
        "-o",
        "--outdir",
        type=os.path.abspath,
        required=True,
        help="Output directory to save model",
    )

    parser.add_argument(
        "--load",
        type=str,
        help="Path to a checkpoint (weights.<epoch>.pkl) to load.",
    )
    parser.add_argument(
        "--load-poses",
        type=str,
        help="Path to a pose file (pose.<epoch>.pkl) to load.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=np.random.randint(0, 100000),
        help="Fix the random seed used by numpy and PyTorch operations",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Increase verbosity"
    )

    parser.add_argument(
        "--ctf",
        type=os.path.abspath,
        help="Path to CTF parameters (.pkl). Must be the size of the full dataset.",
    )
    parser.add_argument(
        "--datadir",
        type=os.path.abspath,
        help="When using a .star or .cs file with relative paths, "
        "path to the directory containing the .mrcs files.",
    )

    # Dataset loading
    group = parser.add_argument_group("Dataset loading")
    group.add_argument(
        "--ind",
        type=os.path.abspath,
        help="Path to indices (.pkl) or number of images to keep (first images kept). "
        "Use full dataset if None.",
    )
    group.add_argument(
        "--tilt-ind",
        type=os.path.abspath,
        default=None,
        help="Tilt-series ab initio only: filter by tilt-image indices (.pkl), "
        "the previous meaning of --ind for this command. Ignored if None.",
    )
    group.add_argument(
        "--relion31",
        action="store_true",
        help="Flag for relion 3.1 data format.",
    )
    group.add_argument(
        "--uninvert-data",
        dest="invert_data",
        action="store_false",
        help="Flag for not inverting input data (e.g. for EMPIAR-10076).",
    )
    group.add_argument(
        "--lazy",
        action="store_true",
        help="Flag for lazy data loading.",
    )
    group.add_argument(
        "--max-threads",
        type=int,
        default=16,
        help="Number of threads (default: %(default)s).",
    )

    group = parser.add_argument_group("Logging")
    group.add_argument(
        "--log-interval",
        type=int,
        default=10000,
        help="Logging interval in N_IMGS (default: %(default)s)",
    )
    group.add_argument(
        "--checkpoint",
        type=int,
        default=5,
        help="Checkpointing interval in N_EPOCHS (default: %(default)s)",
    )
    group.add_argument(
        "--verbose-time",
        action="store_true",
        help="Print time taken for each training step",
    )

    group = parser.add_argument_group("Training parameters")
    group.add_argument(
        "--num-epochs",
        "-n",
        type=int,
        default=30,
        help="Number of total epochs to train for (default: %(default)s)",
    )
    group.add_argument(
        "--epochs-pose-search",
        type=int,
        default=None,
        help="Number of epochs to train for pose search (default: %(default)s)",
    )
    group.add_argument(
        "--n-imgs-pose-search",
        type=int,
        default=None,
        help="Image budget for pose search. Overrides --epochs-pose-search. "
        "The epoch budget is converted as n_imgs // n_particles + 1",
    )
    group.add_argument(
        "--epochs-sgd",
        type=int,
        default=None,
        help="Number of epochs to train for SGD (default: %(default)s)",
    )
    parser.add_argument(
        "--n-imgs-pretrain",
        type=int,
        default=10000,
        help="Number of images to use for pre-training (default: %(default)s).",
    )
    group.add_argument(
        "--pose-only-phase",
        type=int,
        default=0,
        help="Keep conformations fixed until this many images have been seen "
        "(default: %(default)s). Ignored for homogeneous reconstruction.",
    )
    group.add_argument(
        "--no-shuffle",
        dest="shuffle",
        action="store_false",
        help="Disable shuffling of the dataset for training batches.",
    )
    group.add_argument(
        "--num-workers",
        type=int,
        default=2,
        help="Number of subprocesses to use for data loading (default: %(default)s)",
    )
    group.add_argument(
        "--shuffler-size",
        type=int,
        default=32768,
        help="Size of the shuffler when using accelerated data loading "
        "(default: %(default)s).",
    )
    group.add_argument(
        "--multigpu",
        action="store_true",
        help="Activate multi-GPU mode if more than one GPU is available.",
    )
    group.add_argument(
        "--no-amp",
        action="store_false",
        dest="amp",
        help="Disable automatic mixed precision (torch.amp).",
    )
    group.add_argument(
        "--batch-size-hps",
        type=int,
        default=16,
        help="Training batch size used for hierarchical pose search "
        "(default: %(default)s)",
    )
    group.add_argument(
        "--batch-size-known-poses",
        type=int,
        default=64,
        help="Training batch size used for pose refinement (default: %(default)s)",
    )
    group.add_argument(
        "--batch-size-sgd",
        type=int,
        default=128,
        help="Training batch size used for stochastic gradient descent "
        "(default: %(default)s)",
    )

    group = parser.add_argument_group("Optimizers")
    group.add_argument(
        "--lr",
        type=float,
        default=1e-4,
        help="Learning rate for the optimizer (default: %(default)s)",
    )
    group.add_argument(
        "--lr-pose-table",
        type=float,
        default=1e-3,
        help="Learning rate for the pose table (default: %(default)s). "
        "Single-particle runs use this for both rotations and translations "
        "unless --lr-rot-table or --lr-trans-table is set. "
        "Ignored for subtomogram averaging.",
    )
    group.add_argument(
        "--lr-rot-table",
        type=float,
        default=None,
        help="Pose-table learning rate for rotations. "
        "Default: 1e-5 for subtomogram averaging, otherwise --lr-pose-table.",
    )
    group.add_argument(
        "--lr-trans-table",
        type=float,
        default=None,
        help="Pose-table learning rate for translations. "
        "Default: 1e-2 for subtomogram averaging, otherwise --lr-pose-table.",
    )
    group.add_argument(
        "--lr-conf-table",
        type=float,
        default=1e-2,
        help="Learning rate for the conf table optimizer (default: %(default)s)",
    )
    group.add_argument(
        "--lr-conf-encoder",
        type=float,
        default=1e-4,
        help="Learning rate for the conf encoder optimizer (default: %(default)s)",
    )
    group.add_argument(
        "--wd",
        type=float,
        default=0.0,
        help="Weight decay for the optimizer (default: %(default)s)",
    )
    group.add_argument(
        "--hypervolume-optimizer-type",
        choices=("adam",),
        default="adam",
        help="Optimizer type for the hypervolume (default: %(default)s).",
    )
    group.add_argument(
        "--pose-table-optimizer-type",
        choices=("adam", "lbfgs"),
        default="adam",
        help="Optimizer for the pose table (default: %(default)s).",
    )
    group.add_argument(
        "--conf-table-optimizer-type",
        choices=("adam", "lbfgs"),
        default="adam",
        help="Optimizer for the conformation table (default: %(default)s).",
    )
    group.add_argument(
        "--conf-encoder-optimizer-type",
        choices=("adam",),
        default="adam",
        help="Optimizer for the conformation encoder (default: %(default)s).",
    )

    group = parser.add_argument_group("Masking")
    group.add_argument(
        "--output-mask",
        choices=("circ", "frequency_marching"),
        default="circ",
        help="Type of output mask to use (default: %(default)s)",
    )
    group.add_argument(
        "--add-one-frequency-every",
        type=int,
        default=100000,
        help="Frequency (in images) for adding new frequencies in the output mask "
        "during HPS (default: %(default)s).",
    )
    group.add_argument(
        "--n-frequencies-per-epoch",
        type=int,
        default=10,
        help="Number of frequencies to add in the output mask at each epoch "
        "during SGD (default: %(default)s).",
    )
    group.add_argument(
        "--max-freq",
        type=int,
        help="Highest frequency to use in the loss. Use all frequencies if not set.",
    )
    group.add_argument(
        "--window-radius-gt-real",
        type=float,
        default=0.85,
        help="Radius of the circular mask applied on images in real space; "
        "maximum radius is 1 (default: %(default)s).",
    )

    group = parser.add_argument_group("Losses")
    group.add_argument(
        "--beta-conf",
        type=float,
        default=0.0,
        help="Beta term penalizing KL divergence of conformation posterior; "
        "only used in variational mode (default: %(default)s).",
    )
    group.add_argument(
        "--trans-l1-regularizer",
        type=float,
        default=0.0,
        help="Strength of the L1 regularizer applied on estimated "
        "translations (default: %(default)s).",
    )
    group.add_argument(
        "--l2-smoothness-regularizer",
        type=float,
        default=0.0,
        help="Strength of the L2 smoothness regularization "
        "(penalization of strong gradients) (default: %(default)s).",
    )

    group = parser.add_argument_group("Z / heterogeneity")
    group.add_argument(
        "--variational-het",
        action="store_true",
        help="Activate variational mode of conformation estimation.",
    )
    group.add_argument(
        "--zdim",
        type=int,
        help="Dimension of conformation latent space; required.",
        required=True,
    )
    group.add_argument(
        "--std-z-init",
        type=float,
        default=0.1,
        help="Standard deviation of initial conformations "
        "(i.i.d. centered Gaussian) (default: %(default)s).",
    )
    group.add_argument(
        "--use-conf-encoder",
        action="store_true",
        help="Use an encoder to predict conformations.",
    )
    group.add_argument(
        "--depth-cnn",
        type=int,
        default=5,
        help="Depth of the encoder (default: %(default)s).",
    )
    group.add_argument(
        "--channels-cnn",
        type=int,
        default=32,
        help="Number of channels in the encoder (default: %(default)s).",
    )
    group.add_argument(
        "--kernel-size-cnn",
        type=int,
        default=3,
        help="Size of the kernels in the encoder (default: %(default)s).",
    )
    group.add_argument(
        "--resolution-encoder",
        type=int,
        help="Resolution of images given to the encoder. "
        "Images are not downsampled if not set.",
    )

    group = parser.add_argument_group("Hypervolume")
    group.add_argument(
        "--explicit-volume",
        action="store_true",
        help="Use an explicit volume (voxel array).",
    )
    group.add_argument(
        "--layers",
        type=int,
        default=3,
        help="Number of hidden layers in the hypervolume (default: %(default)s).",
    )
    group.add_argument(
        "--dim",
        type=int,
        default=256,
        help="Dimension of hidden layers in the hypervolume (default: %(default)s).",
    )
    group.add_argument(
        "--pe-type",
        choices=("gaussian",),
        default="gaussian",
        help="Type of positional encoding for Fourier coordinates "
        "(default: %(default)s).",
    )
    group.add_argument(
        "--pe-dim",
        type=int,
        default=64,
        help="Number of frequencies used for "
        "positional encoding (default: %(default)s).",
    )
    group.add_argument(
        "--feat-sigma",
        type=float,
        default=0.5,
        help="Standard deviation of encoding frequencies (default: %(default)s).",
    )
    group.add_argument(
        "--hypervolume-domain",
        choices=("hartley",),
        default="hartley",
        help="Domain of the hypervolume (default: %(default)s).",
    )
    group.add_argument(
        "--pe-type-conf",
        choices=(None, "geom"),
        default=None,
        help="Type of positional encoding for conformations (default: None).",
    )
    group.add_argument(
        "--initial-conf",
        type=os.path.abspath,
        help="Path to initial conformations (.pkl). "
        "Conformations are randomly initialized if not set.",
    )

    group = parser.add_argument_group("Pose search")
    group.add_argument(
        "--l-start",
        type=int,
        default=12,
        help="Number of frequencies to use during the first "
        "pose search step (default: %(default)s).",
    )
    group.add_argument(
        "--l-end",
        type=int,
        default=32,
        help="Number of frequencies to use during the last pose search step "
        "(default: %(default)s).",
    )
    group.add_argument(
        "--niter",
        type=int,
        default=4,
        help="Number of pose search iterations (default: %(default)s).",
    )
    group.add_argument(
        "--t-extent",
        type=float,
        default=20.0,
        help="Extent of the translation search grid, in pixels (default: %(default)s).",
    )
    group.add_argument(
        "--t-ngrid",
        type=int,
        default=7,
        help="Number of points per dimension in the translation search grid "
        "(default: %(default)s).",
    )
    group.add_argument(
        "--t-xshift",
        type=float,
        default=0.0,
        help="X-axis shift of the translation search grid (default: %(default)s).",
    )
    group.add_argument(
        "--t-yshift",
        type=float,
        default=0.0,
        help="Y-axis shift of the translation search grid (default: %(default)s).",
    )
    group.add_argument(
        "--no-trans-search-at-pose-search",
        action="store_true",
        help="Bypass the translation search during pose search.",
    )
    group.add_argument(
        "--nkeptposes",
        type=int,
        default=8,
        help="Number of poses kept per image (default: %(default)s).",
    )
    group.add_argument(
        "--base-healpy",
        type=int,
        default=2,
        help="Base healpy index (default: %(default)s).",
    )
    group.add_argument(
        "--no-trans",
        action="store_true",
        help="Indicate that the dataset does not contain translations.",
    )

    group = parser.add_argument_group("Subtomogram averaging")
    group.add_argument(
        "--subtomogram-averaging",
        action="store_true",
        help="Treat particles as tilt series and run ab initio subtomogram averaging.",
    )
    group.add_argument(
        "--ntilts",
        type=int,
        default=11,
        help="Number of tilts kept per particle (default: %(default)s).",
    )
    group.add_argument(
        "--dose-per-tilt",
        "-d",
        type=float,
        default=None,
        help="Dose per tilt in e-/A^2. Required for subtomogram averaging.",
    )
    group.add_argument(
        "--angle-per-tilt",
        "-a",
        type=float,
        default=None,
        help="Angle between consecutive tilts, in degrees. "
        "Required for subtomogram averaging.",
    )
    group.add_argument(
        "--tilt-scheme",
        choices=dataset.TILT_SCHEMES,
        default="hagen",
        help="Tilt scheme, the order in which the tilts of each series were "
        "collected: `hagen` is the dose-symmetric scheme 0, +a, -a, -2a, +2a, "
        "+3a, ... and `paired` is 0, +a, +2a, -a, -2a, +3a, +4a, ..., where a is "
        "--angle-per-tilt. Under either, the tilts of each particle are ranked in "
        "the order of collection: by _rlnMicrographPreExposure, lowest first, "
        "then by _rlnCtfBfactor and _rlnCtfScalefactor, largest first, then by "
        "their order in the star file. (default: %(default)s).",
    )
    group.add_argument(
        "--ntilts-pose-search",
        type=int,
        default=None,
        help="Number of tilts used during pose search (default: --ntilts).",
    )
    group.add_argument(
        "--tilt-axis-angle",
        type=float,
        default=0.0,
        help="Angle between the vertical axis and the tilt axis, in degrees "
        "(default: %(default)s).",
    )
    group.add_argument(
        "--no-dose-exposure-correction",
        dest="dose_exposure_correction",
        action="store_false",
        help="Do not apply the Grant-Grigorieff dose filter to predicted slices.",
    )
    group.add_argument(
        "--no-dose-exposure-pose-search",
        dest="dose_exposure_pose_search",
        action="store_false",
        help="Score pose search with the undosed CTF. By default the search "
        "uses the same Grant-Grigorieff weights as the training residual.",
    )
    parser.set_defaults(dose_exposure_correction=True, dose_exposure_pose_search=True)

    parser.add_argument(
        "--norm",
        type=float,
        nargs=2,
        default=None,
        help="Data normalization as shift, 1/scale (default: mean, std of dataset)",
    )

    parser.add_argument(
        "--no-analysis",
        dest="do_analysis",
        action="store_false",
        help="Do not run analysis on the final training epoch",
    )


class ModelTrainer:
    """An engine for training the DRGN-AI reconstruction model on particle data.

    The two key methods of this engine class are the `__init__()` method, in which
    model parameters and data structures are initialized, and `train()`, in which the
    model is trained in batches over the particle input data.

    Attributes
    ----------
    configs (TrainingConfigurations)
        Values of all user-set parameters controlling the behaviour of the model.

    outdir (str):   Folder `out/` within the experiment working directory where
                    model results will be saved.

    n_particles_dataset (int):  The number of picked particles in the data.
    pretraining (bool):     Whether we are in the pretraining stage.
    epoch (int):    Which training epoch the model is presently in.

    logger (logging.Logger):    Utility for printing and writing information
                                about the model as it is running.
    """

    # options for optimizers to use
    optim_types = {"adam": torch.optim.Adam, "lbfgs": torch.optim.LBFGS}
    # The options that set the learning rate of each group of each optimizer.
    lr_options = {
        "hypervolume": ["--lr"],
        "pose_table": ["--lr-rot-table", "--lr-trans-table"],
        "conf_encoder": ["--lr-conf-encoder"],
        "conf_table": ["--lr-conf-table"],
    }

    # placeholders for runtimes
    run_phases = [
        "dataloading",
        "to_gpu",
        "ctf",
        "encoder",
        "decoder",
        "decoder_coords",
        "decoder_query",
        "loss",
        "backward",
        "to_cpu",
    ]

    def make_dataloader(self, batch_size: int) -> DataLoader:
        return dataset.make_dataloader(
            self.data,
            batch_size=batch_size,
            num_workers=self.configs.num_workers,
            shuffle=self.configs.shuffle,
            seed=self.configs.seed,
        )

    @staticmethod
    def _load_index_file(path: str | int | None, flag: str) -> np.ndarray | int | None:
        """Load a particle or tilt-image index, or return an integer count."""
        if path is None:
            return None
        if isinstance(path, (int, np.integer)):
            return int(path)
        if not os.path.exists(path):
            raise ValueError(f"{flag} index file `{path}` does not exist!")
        loaded = utils.load_pkl(path)
        if isinstance(loaded, (int, np.integer)):
            return int(loaded)
        return np.asarray(loaded)

    def __init__(self, outdir: str, config_vals: dict[str, Any]) -> None:
        """Initialize model parameters and variables.

        Arguments
        ---------
        outdir:         Location on file where model results will be saved.
        config_vals:    Parsed model parameter values provided by the user.
        """

        self.logger = logging.getLogger(__name__)
        self.outdir = outdir
        self.configs = SimpleNamespace(**config_vals)

        # Create the output folder for model results and log file for model training
        os.makedirs(self.outdir, exist_ok=True)
        self.logger.addHandler(
            logging.FileHandler(os.path.join(self.outdir, "run.log"))
        )
        self.logger.info(" ".join(sys.argv))
        self.logger.info(self.configs)

        # Parallelize training across GPUs if --multigpu config option is selected
        gpu_count = torch.cuda.device_count()
        if self.configs.multigpu and gpu_count > 1:
            self.n_prcs = int(gpu_count)
            self.logger.info(f"Using {gpu_count} GPUs!")
            if self.configs.batch_size_known_poses is not None:
                new_batch_size = self.configs.batch_size_known_poses * self.n_prcs
                self.logger.info(
                    f"Increasing batch size for known poses to {new_batch_size}"
                )
                self.configs.batch_size_known_poses = new_batch_size
            if self.configs.batch_size_hps is not None:
                new_batch_size = self.configs.batch_size_hps * self.n_prcs
                self.logger.info(f"Increasing batch size for HPS to {new_batch_size}")
                self.configs.batch_size_hps = new_batch_size
            if self.configs.batch_size_sgd is not None:
                new_batch_size = self.configs.batch_size_sgd * self.n_prcs
                self.logger.info(f"Increasing batch size for SGD to {new_batch_size}")
                self.configs.batch_size_sgd = new_batch_size
        elif self.configs.multigpu:
            self.n_prcs = 1
            self.logger.warning(
                f"--multigpu selected, but only {gpu_count} GPUs detected!"
            )
        elif gpu_count > 1:
            self.n_prcs = 1
            self.logger.warning(
                f"Using one GPU in spite of {gpu_count} available GPUs "
                f"because --multigpu is not being used!"
            )
        else:
            self.n_prcs = 1

        np.random.seed(self.configs.seed)
        torch.manual_seed(self.configs.seed)

        # Set the compute device, using the first available GPU
        self.use_cuda = torch.cuda.is_available()
        self.device = torch.device("cuda:0" if self.use_cuda else "cpu")
        self.logger.info(f"Use cuda {self.use_cuda}")

        # --ind is particle indices, including on a tilt series. --tilt-ind
        # keeps the older tilt-image index list for ab initio only.
        ind_value = self._load_index_file(self.configs.ind, "--ind")
        tilt_value = self._load_index_file(
            getattr(self.configs, "tilt_ind", None), "--tilt-ind"
        )
        self.index = dataset.TiltSeriesData.image_indices_for_abinit(
            self.configs.particles,
            ind_value,
            tilt_value,
            warn=self.logger.warning,
        )
        if self.index is not None:
            if tilt_value is not None:
                self.logger.info(
                    f"Filtering tilt series to {len(self.index)} tilt images "
                    f"from {self.configs.tilt_ind}"
                )
            elif self.configs.ind is not None:
                self.logger.info(
                    f"Filtering dataset with {self.configs.ind} "
                    f"({len(self.index)} images)"
                )

        self.logger.info("Creating dataset")
        if self.configs.norm is None:
            norm_mean, norm_std = None, None

        # If user provides two values for data norm use them as the mean and standard
        # deviation; if one number is provided, use it as the mean and set std to 1.0
        elif isinstance(self.configs.norm, (list, tuple)):
            norm_mean, norm_std = self.configs.norm
        else:
            norm_mean, norm_std = self.configs.norm, 1.0

        if norm_mean is not None and norm_std is not None:
            data_norm = (norm_mean, norm_std)
        elif norm_mean is not None:
            data_norm = (norm_mean, 1.0)
        elif norm_std is not None:
            data_norm = (0.0, norm_std)
        else:
            data_norm = None
        if data_norm is not None:
            self.logger.info(
                f"Manually overriding data normalization: (mean, std) = {data_norm}"
            )

        if self.configs.subtomogram_averaging:
            if (
                self.configs.dose_per_tilt is None
                or self.configs.angle_per_tilt is None
            ):
                raise ValueError(
                    "dose_per_tilt and angle_per_tilt must both be specified "
                    "for subtomogram averaging."
                )

            if self.configs.n_tilts_pose_search is None:
                self.configs.n_tilts_pose_search = self.configs.n_tilts
            if self.configs.n_tilts_pose_search > self.configs.n_tilts:
                raise ValueError(
                    "n_tilts_pose_search must be smaller than or equal to n_tilts."
                )

            self.logger.info(
                "Subtomogram averaging with "
                f"{self.configs.n_tilts} tilts "
                f"({self.configs.n_tilts_pose_search} used in pose search)"
            )
            self.data = dataset.TiltSeriesData(
                self.configs.particles,
                ntilts=self.configs.n_tilts,
                ind=self.index,
                dose_per_tilt=self.configs.dose_per_tilt,
                angle_per_tilt=self.configs.angle_per_tilt,
                tilt_scheme=self.configs.tilt_scheme,
                tilt_axis_angle=self.configs.tilt_axis_angle,
                stack_tilts=True,
                norm=data_norm,
                keepreal=True,
                invert_data=self.configs.invert_data,
                window_r=self.configs.window_radius_gt_real,
                max_threads=self.configs.max_threads,
                lazy=True,
                datadir=self.configs.datadir,
                device=self.device,
            )
            self.n_particles_dataset = self.data.Np
            self.n_tilts_dataset = self.data.N
        else:
            self.configs.n_tilts_pose_search = 1
            self.data = dataset.ImageDataset(
                self.configs.particles,
                norm=data_norm,
                keepreal=True,
                invert_data=self.configs.invert_data,
                ind=self.index,
                window_r=self.configs.window_radius_gt_real,
                max_threads=self.configs.max_threads,
                lazy=self.configs.lazy,
                datadir=self.configs.datadir,
                device=self.device,
            )
            self.n_particles_dataset = self.data.N
            self.n_tilts_dataset = self.data.N
        self.resolution = self.data.D

        # Load contrast transfer function parameters, if given
        if self.configs.ctf is not None:
            self.logger.info(f"Loading ctf params from {self.configs.ctf}")
            ctf_params = ctf.load_ctf_for_training(
                self.resolution - 1, self.configs.ctf
            )

            if self.index is not None:
                self.logger.info("Filtering dataset")
                ctf_params = ctf_params[self.index]

            assert ctf_params.shape == (self.n_tilts_dataset, 8)
            if self.configs.subtomogram_averaging:
                ctf_params = np.concatenate(
                    (ctf_params, self.data.ctfscalefactor.reshape(-1, 1)), axis=1
                )
                self.data.voltage = float(ctf_params[0, 4])
            self.ctf_params = torch.tensor(ctf_params)
            self.ctf_params = self.ctf_params.to(self.device)

        else:
            self.ctf_params = None

        self.apix = self.ctf_params[0, 0] if self.ctf_params is not None else 1
        self.logger.info("Building lattice")
        self.lattice = Lattice(self.resolution, extent=0.5, device=self.device)

        # Set up the output mask
        if self.configs.output_mask == "circ":
            radius = (
                self.lattice.D // 2
                if self.configs.max_freq is None
                else self.configs.max_freq
            )
            self.output_mask = CircularMask(self.lattice, radius)

        elif self.configs.output_mask == "frequency_marching":
            self.output_mask = FrequencyMarchingMask(
                self.lattice,
                self.lattice.D // 2,
                radius=self.configs.l_start_fm,
                add_one_every=self.configs.add_one_frequency_every,
            )

        else:
            raise NotImplementedError

        # Set up pose search epoch scheduling based on user inputs
        # Default number of pose search epochs is 3 (warmup, training, refinement) and
        # minimum number of pose search epochs is 2
        self.num_epochs = self.configs.num_epochs
        if self.configs.n_imgs_pose_search is not None:
            self.epochs_pose_search = max(
                2, self.configs.n_imgs_pose_search // self.n_particles_dataset + 1
            )
        elif self.configs.epochs_pose_search is not None:
            self.epochs_pose_search = self.configs.epochs_pose_search
        else:
            self.epochs_pose_search = 3

        if self.configs.epochs_sgd is None:
            self.configs.epochs_sgd = self.num_epochs - self.epochs_pose_search
        else:
            self.num_epochs = self.epochs_pose_search + self.configs.epochs_sgd
        self.logger.info(
            f"Pose search will run for {self.epochs_pose_search} epochs "
            f"after pretraining, then {self.configs.epochs_sgd} SGD epochs."
        )

        ps_params = {
            "l_min": self.configs.l_start,
            "l_max": self.configs.l_end,
            "t_extent": self.configs.t_extent,
            "t_n_grid": self.configs.t_n_grid,
            "niter": self.configs.n_iter,
            "nkeptposes": self.configs.n_kept_poses,
            "base_healpy": self.configs.base_healpy,
            "t_xshift": self.configs.t_x_shift,
            "t_yshift": self.configs.t_y_shift,
            "no_trans_search_at_pose_search": self.configs.no_trans_search_at_pose_search,
            "n_tilts_pose_search": self.configs.n_tilts_pose_search,
            "tilting_func": (
                self.data.get_tilting_func()
                if self.configs.subtomogram_averaging
                else None
            ),
            "tilt_scheme_angles": (
                self.data.tilt_scheme_angles
                if self.configs.subtomogram_averaging
                else None
            ),
            "tilt_rots": (
                self.data.tilt_rots if self.configs.subtomogram_averaging else None
            ),
        }

        # CNN
        cnn_params = {
            "conf": self.configs.use_conf_encoder,
            "depth_cnn": self.configs.depth_cnn,
            "channels_cnn": self.configs.channels_cnn,
            "kernel_size_cnn": self.configs.kernel_size_cnn,
        }

        # Conformational encoder
        if self.configs.zdim > 0:
            self.logger.info(
                "Heterogeneous reconstruction with " f"zdim = {self.configs.zdim}"
            )
        else:
            self.logger.info("Homogeneous reconstruction")

        conf_regressor_params = {
            "z_dim": self.configs.zdim,
            "std_z_init": self.configs.std_z_init,
            "variational": self.configs.variational_het,
        }

        # Hypervolume
        hyper_volume_params = {
            "explicit_volume": self.configs.explicit_volume,
            "n_layers": self.configs.hypervolume_layers,
            "hidden_dim": self.configs.hypervolume_dim,
            "pe_type": self.configs.pe_type,
            "pe_dim": self.configs.pe_dim,
            "feat_sigma": self.configs.feat_sigma,
            "domain": self.configs.hypervolume_domain,
            "extent": self.lattice.extent,
            "pe_type_conf": self.configs.pe_type_conf,
        }

        will_use_point_estimates = self.configs.epochs_sgd >= 1
        self.logger.info("Initializing model...")

        self.model = DrgnAI(
            self.lattice,
            self.output_mask,
            self.n_particles_dataset,
            self.n_tilts_dataset,
            cnn_params,
            conf_regressor_params,
            hyper_volume_params,
            resolution_encoder=self.configs.resolution_encoder,
            no_trans=self.configs.no_trans,
            use_gt_poses=False,
            use_gt_trans=False,
            will_use_point_estimates=will_use_point_estimates,
            ps_params=ps_params,
            verbose_time=self.configs.verbose_time,
            pretrain_with_gt_poses=False,
            n_tilts_pose_search=self.configs.n_tilts_pose_search,
        )

        # Initialization from a checkpoint saved to file from a previous training run
        if self.configs.load:
            self.logger.info(f"Loading checkpoint from {self.configs.load}")
            checkpoint = torch.load(self.configs.load, weights_only=False)
            state_dict = checkpoint["model_state_dict"]

            if "base_shifts" in state_dict:
                state_dict.pop("base_shifts")

            self.logger.info(self.model.load_state_dict(state_dict, strict=False))
            self.start_epoch = checkpoint["epoch"] + 1

            if "output_mask_radius" in checkpoint:
                self.output_mask.update_radius(checkpoint["output_mask_radius"])

        else:
            self.start_epoch = 0 if self.configs.n_imgs_pretrain > 0 else 1

        # Move to GPU and parallelize the model if necessary
        self.logger.info(self.model)
        parameter_count = sum(
            p.numel() for p in self.model.parameters() if p.requires_grad
        )
        self.logger.info(f"{parameter_count} parameters in model")

        # TODO: Replace with DistributedDataParallel
        if self.n_prcs > 1:
            self.model = MyDataParallel(self.model)

        self.logger.info("Model initialized. Moving to GPU...")
        self.model.to(self.device)
        self.model.output_mask.binary_mask = self.model.output_mask.binary_mask.cpu()

        self.optimizers = dict()
        self.optimizer_types = dict()

        # Hypervolume
        hyper_volume_params = [{"params": list(self.model.hypervolume.parameters())}]

        self.optimizers["hypervolume"] = self.optim_types[
            self.configs.hypervolume_optimizer_type
        ](hyper_volume_params, lr=self.configs.lr)
        self.optimizer_types["hypervolume"] = self.configs.hypervolume_optimizer_type

        # Pose table. These rates are used only by the SGD pose-table step.
        # Pose search does not read them. Single-particle defaults keep both
        # groups at --lr-pose-table. Subtomogram averaging defaults to 1e-5
        # and 1e-2.
        if self.configs.epochs_sgd > 0:
            pose_table = self.model.pose_table
            if getattr(pose_table, "table_trans", None) is not None:
                pose_table_params = [
                    {
                        "params": [pose_table.table_s2s2],
                        "lr": self.configs.lr_rot_table,
                    },
                    {
                        "params": [pose_table.table_trans],
                        "lr": self.configs.lr_trans_table,
                    },
                ]
                self.optimizers["pose_table"] = self.optim_types[
                    self.configs.pose_table_optimizer_type
                ](pose_table_params)
                self.logger.info(
                    "Pose-table learning rates: rotation "
                    f"{self.configs.lr_rot_table}, translation "
                    f"{self.configs.lr_trans_table}"
                )
            else:
                pose_table_params = [{"params": list(pose_table.parameters())}]
                self.optimizers["pose_table"] = self.optim_types[
                    self.configs.pose_table_optimizer_type
                ](pose_table_params, lr=self.configs.lr_rot_table)
            self.optimizer_types["pose_table"] = self.configs.pose_table_optimizer_type

        # Z-latent-space conformations
        if self.configs.zdim > 0:
            if self.configs.use_conf_encoder:
                conf_encoder_params = [
                    {
                        "params": (
                            list(self.model.conf_cnn.parameters())
                            + list(self.model.conf_regressor.parameters())
                        )
                    }
                ]

                self.optimizers["conf_encoder"] = self.optim_types[
                    self.configs.conf_encoder_optimizer_type
                ](
                    conf_encoder_params,
                    lr=self.configs.lr_conf_encoder,
                    weight_decay=self.configs.wd,
                )
                self.optimizer_types[
                    "conf_encoder"
                ] = self.configs.conf_encoder_optimizer_type

            else:
                conf_table_params = [
                    {"params": list(self.model.conf_table.parameters())}
                ]

                self.optimizers["conf_table"] = self.optim_types[
                    self.configs.conf_table_optimizer_type
                ](conf_table_params, lr=self.configs.lr_conf_table)

                self.optimizer_types[
                    "conf_table"
                ] = self.configs.conf_table_optimizer_type

        self.optimized_modules = []

        # Complete initialization from a previous checkpoint
        if self.configs.load:
            checkpoint = torch.load(self.configs.load, weights_only=False)

            saved_optimizers = checkpoint["optimizers_state_dict"]
            for key in self.optimizers:
                if key not in saved_optimizers:
                    # A run without SGD epochs had no optimizer for the pose table.
                    if key == "pose_table":
                        continue
                    raise ValueError(
                        f"Cannot continue from {self.configs.load}: it holds no "
                        f"state of the `{key}` optimizer, which this run uses. "
                        "Continue a run with the settings it was started with, "
                        "such as --zdim and --use-conf-encoder."
                    )
                # The saved state holds the learning rates of the run that wrote
                # it. Like every other setting, they are this command's.
                param_groups = self.optimizers[key].param_groups
                learning_rates = [group["lr"] for group in param_groups]
                self.optimizers[key].load_state_dict(saved_optimizers[key])
                param_groups = self.optimizers[key].param_groups
                options = list(self.lr_options.get(key, []))
                if key == "pose_table" and not self.configs.subtomogram_averaging:
                    # unless given, both rates follow --lr-pose-table (see main())
                    table_rates = [
                        self.configs.lr_rot_table,
                        self.configs.lr_trans_table,
                    ]
                    options = [
                        "--lr-pose-table"
                        if rate == self.configs.lr_pose_table
                        else name
                        for name, rate in zip(options, table_rates)
                    ]
                warned = set()
                for i, (group, lr) in enumerate(zip(param_groups, learning_rates)):
                    if group["lr"] != lr:
                        option = options[i] if i < len(options) else f"`{key}`"
                        message = (
                            f"Training with {option} {lr}, not with the "
                            f"{group['lr']} saved in {self.configs.load}."
                        )
                        if message not in warned:
                            self.logger.warning(message)
                            warned.add(message)
                        group["lr"] = lr

        # The Hartley transform runs in the dataset on this device. CUDA
        # tensors cannot be built inside DataLoader worker processes.
        if self.device.type == "cuda" and self.configs.num_workers > 0:
            self.logger.info(
                "Hartley transform is on "
                f"{self.device}; using --num-workers 0 "
                f"instead of {self.configs.num_workers}."
            )
            self.configs.num_workers = 0

        # Data loaders used to iterated over training batches of input images
        self.data_generator_pose_search = self.make_dataloader(
            batch_size=self.configs.batch_size_hps
        )
        self.data_generator = self.make_dataloader(
            batch_size=self.configs.batch_size_known_poses
        )
        self.data_generator_latent_optimization = self.make_dataloader(
            batch_size=self.configs.batch_size_sgd
        )

        # Save configurations within the output directory for future reference
        cfg_path = os.path.join(self.outdir, "config.yaml")
        data_norm_mean = float(self.data.norm[0])
        data_norm_std = float(self.data.norm[1])
        payload = {
            "dataset_args": dict(
                particles=self.configs.particles,
                ctf=self.configs.ctf,
                invert_data=self.configs.invert_data,
                ind=self.configs.ind,
                tilt_ind=getattr(self.configs, "tilt_ind", None),
                datadir=self.configs.datadir,
            ),
            "lattice_args": dict(
                D=self.lattice.D,
                extent=self.lattice.extent,
                ignore_DC=self.lattice.ignore_DC,
            ),
            "model_args": dict(
                zdim=self.configs.zdim,
                use_conf_encoder=self.configs.use_conf_encoder,
                pe_type=self.configs.pe_type,
                pe_dim=self.configs.pe_dim,
                feat_sigma=self.configs.feat_sigma,
                domain=self.configs.hypervolume_domain,
            ),
            "training": dict(vars(self.configs)),
            "data_norm_mean": data_norm_mean,
            "data_norm_std": data_norm_std,
        }
        save_config(payload, cfg_path)

        epsilon = 1e-8
        # Booleans used to track the current state of the training process
        self.log_latents = False
        self.pose_only = True
        self.pretraining = False
        self.is_in_pose_search_step = False
        self.use_point_estimates = False
        self.first_switch_to_point_estimates = True
        self.first_switch_to_point_estimates_conf = True
        self.poses_to_load = self.configs.load_poses

        if self.configs.load is not None:
            # The first SGD epoch copies the poses found by pose search into the
            # pose table. A checkpoint saved before that has the table as it was
            # created, and the poses in the pose file saved with it: a run that
            # goes on with SGD from there takes them from that file. Poses given
            # with --load-poses go into the table in any case, and replace those
            # that it holds.
            if self.start_epoch > self.epochs_pose_search and hasattr(
                self.model, "pose_table"
            ):
                if self.poses_to_load is not None:
                    if self.model.pose_table.is_initialized():
                        self.logger.warning(
                            f"Replacing the poses in the pose table of "
                            f"{self.configs.load} with those in {self.poses_to_load}."
                        )
                elif self.model.pose_table.is_initialized():
                    self.first_switch_to_point_estimates = False
                else:
                    self.poses_to_load = self.checkpoint_pose_file()
            elif hasattr(self.model, "pose_table"):
                # This run searches poses again, and its first SGD epoch fills the
                # table from that search. Until then the table holds no poses, so
                # that a run continued from a checkpoint of this search does not
                # take older ones for them.
                self.model.pose_table.reset()
            self.first_switch_to_point_estimates_conf = False

        self.use_kl_divergence = (
            not self.configs.zdim == 0
            and self.configs.variational_het
            and self.configs.beta_conf >= epsilon
        )
        self.use_trans_l1_regularizer = (
            self.configs.trans_l1_regularizer >= epsilon
            and not self.configs.use_gt_trans
            and not self.configs.no_trans
        )
        self.use_l2_smoothness_regularizer = (
            self.configs.l2_smoothness_regularizer >= epsilon
        )

        self.n_particles_pretrain = (
            self.configs.n_imgs_pretrain
            if self.configs.n_imgs_pretrain >= 0
            else self.n_particles_dataset
        )

        # Placeholders for predicted latent variables, last input/output batch, losses
        self.in_dict_last = None
        self.y_pred_last = None

        self.predicted_rots = np.empty((self.n_tilts_dataset, 3, 3))
        self.predicted_trans = (
            np.empty((self.n_tilts_dataset, 2)) if not self.configs.no_trans else None
        )
        self.predicted_conf = (
            np.empty((self.n_particles_dataset, self.configs.zdim))
            if self.configs.zdim > 0
            else None
        )
        # Poses read from a file, kept for the pose table: every epoch, pretraining
        # included, writes the poses it uses into predicted_rots and predicted_trans.
        self.loaded_rots = None
        self.loaded_trans = None

        self.predicted_logvar = (
            np.empty((self.n_particles_dataset, self.configs.zdim))
            if self.configs.zdim > 0 and self.configs.variational_het
            else None
        )

        self.mask_particles_seen_at_last_epoch = np.zeros(self.n_particles_dataset)
        self.mask_tilts_seen_at_last_epoch = np.zeros(self.n_tilts_dataset)

        # Counters used to track the progress of the training process
        self.epoch = None
        self.run_times = {phase: [] for phase in self.run_phases}
        self.current_epoch_particles_count = 0
        self.total_batch_count = 0
        self.total_particles_count = 0
        self.batch_idx = 0
        self.cur_loss = None
        self.norm_mean, self.norm_std = self.data.norm

        # Activating Automatic Mixed Precision (AMP) model training through `torch.amp`
        if self.configs.amp:
            self.logger.info("Using Automatic Mixed Precision training via torch.amp")
            self.logger.info(
                "Pose search uses the same torch.amp autocast as pretraining and SGD"
            )

            if self.configs.pose_table_optimizer_type == "lbfgs":
                raise ValueError("AMP is not compatible with the lbfgs optimizer!")
            if (self.data.D - 1) % 8 != 0:
                self.logger.warning(
                    f"torch.amp mixed precision training is not optimized; "
                    f"image box size {self.data.D-1} is not a multiple of 8!"
                )
            if self.configs.zdim > 0 and self.configs.zdim % 8 != 0:
                self.logger.warning(
                    f"torch.amp mixed precision training is not optimized; "
                    f"{self.configs.zdim=} is not a multiple of 8!"
                )
            if self.configs.batch_size_hps % 8 != 0:
                self.logger.warning(
                    f"torch.amp mixed precision training is not optimized; "
                    f"{self.configs.batch_size_hps=} is not a multiple of 8!"
                )
            if self.configs.batch_size_sgd % 8 != 0:
                self.logger.warning(
                    f"torch.amp mixed precision training is not optimized; "
                    f"{self.configs.batch_size_sgd=} is not a multiple of 8!"
                )
            if self.configs.batch_size_known_poses % 8 != 0:
                self.logger.warning(
                    f"torch.amp mixed precision training is not optimized; "
                    f"{self.configs.batch_size_known_poses=} is not a multiple of 8!"
                )
            if self.configs.hypervolume_dim % 8 != 0:
                self.logger.warning(
                    f"torch.amp mixed precision training is not optimized; "
                    f"{self.configs.hypervolume_dim=} is not a multiple of 8!"
                )

            self.scaler = torch.cuda.amp.GradScaler()
        else:
            self.scaler = None

    def checkpoint_pose_file(self) -> str:
        """The pose file saved with the checkpoint that this run continues from."""
        pose_file = os.path.join(
            os.path.dirname(self.configs.load), f"pose.{self.start_epoch - 1}.pkl"
        )
        if not os.path.exists(pose_file):
            raise ValueError(
                f"Cannot continue from {self.configs.load}: it was saved before "
                "the poses found by pose search were copied into its pose table, "
                f"and they were not found at {pose_file}. "
                "Pass the pose file of that epoch with --load-poses."
            )
        self.logger.info(
            f"The pose table in {self.configs.load} was not filled yet: "
            f"taking the poses of that epoch from {pose_file}"
        )
        return pose_file

    def read_poses(
        self, pose_file: str, warn_units: bool = True
    ) -> tuple[np.ndarray, np.ndarray | None]:
        """The rotation and the shift in pixels of every image, from a pose file.

        A run without shifts (--no-trans) saves the rotations alone.
        """
        poses = utils.load_pkl(pose_file)
        if not isinstance(poses, (tuple, list)):
            poses = (poses,)
        rots = np.asarray(poses[0])
        trans = poses[1] if len(poses) > 1 else None
        if rots.shape != (self.n_tilts_dataset, 3, 3):
            raise ValueError(
                f"{pose_file} has rotations of shape {rots.shape}, "
                f"not {(self.n_tilts_dataset, 3, 3)} as for these images."
            )
        if self.configs.no_trans:
            return rots, None
        if trans is None:
            raise ValueError(
                f"{pose_file} has no shifts, as a pose file saved with --no-trans: "
                "this run needs them."
            )
        trans = np.asarray(trans)
        if trans.shape != (self.n_tilts_dataset, 2):
            raise ValueError(
                f"{pose_file} has shifts of shape {trans.shape}, "
                f"not {(self.n_tilts_dataset, 2)} as for these images."
            )
        # Pose files store shifts as a fraction of the box. The pose table
        # and the Hartley phase ramp use pixels.
        largest = float(np.abs(trans).max()) if trans.size else 0.0
        if largest > 1:
            raise ValueError(
                f"{pose_file} has shifts of up to {largest:.4g}, but pose files "
                "hold shifts as fractions of the box, which cannot be larger "
                "than 1. Pose files of `abinit` in cryoDRGN 4.3.1 and earlier "
                f"hold pixels: divide their shifts by {self.resolution} first."
            )
        if warn_units and largest > 0:
            self.logger.warning(
                f"Taking the shifts in {pose_file} as fractions of the box: the "
                f"largest, {largest:.4g}, is {largest * self.resolution:.4g} pixels. "
                "Pose files of `abinit` in cryoDRGN 4.3.1 and earlier hold pixels: "
                "if this one comes from such a run, divide its shifts by "
                f"{self.resolution} and give the result with --load-poses."
            )
        return rots, trans * self.resolution

    def train(self):
        self.logger.info("--- Training Starts Now ---")
        t_0 = dt.now()

        if self.poses_to_load is not None:
            self.logger.info(f"Loading poses from {self.poses_to_load}")
            first_search_epoch = max(self.start_epoch, 1)
            searched = first_search_epoch <= self.epochs_pose_search
            # The pose file beside a checkpoint holds fractions: a checkpoint with
            # shifts can be continued only from 4.3.2a1 on, which saves them so.
            given = self.poses_to_load == self.configs.load_poses
            self.predicted_rots, self.predicted_trans = self.read_poses(
                self.poses_to_load, warn_units=given and not searched
            )
            self.loaded_rots = self.predicted_rots.copy()
            self.loaded_trans = (
                None if self.predicted_trans is None else self.predicted_trans.copy()
            )
            if searched:
                self.logger.warning(
                    f"Pose search in epochs {first_search_epoch} to "
                    f"{self.epochs_pose_search} replaces the poses in "
                    f"{self.poses_to_load}."
                )
        else:
            self.predicted_rots = (
                np.eye(3).reshape(1, 3, 3).repeat(self.n_tilts_dataset, axis=0)
            )
            self.predicted_trans = (
                np.zeros((self.n_tilts_dataset, 2))
                if not self.configs.no_trans
                else None
            )
        self.predicted_conf = (
            np.zeros((self.n_particles_dataset, self.configs.zdim))
            if self.configs.zdim > 0
            else None
        )

        self.total_batch_count = 0
        self.total_particles_count = 0
        for epoch in range(self.start_epoch, self.num_epochs + 1):
            te = dt.now()

            self.epoch = epoch
            self.mask_particles_seen_at_last_epoch = np.zeros(self.n_particles_dataset)
            self.mask_tilts_seen_at_last_epoch = np.zeros(self.n_tilts_dataset)
            self.current_epoch_particles_count = 0
            self.optimized_modules = ["hypervolume"]

            self.pose_only = (
                self.total_particles_count < self.configs.pose_only_phase
                or self.configs.zdim == 0
                or epoch == 0
            )
            self.pretraining = self.epoch == 0
            self.is_in_pose_search_step = 0 < epoch <= self.epochs_pose_search
            self.use_point_estimates = epoch > self.epochs_pose_search
            if self.is_in_pose_search_step:
                self.loaded_rots = self.loaded_trans = None

            n_max_particles = self.n_particles_dataset
            data_generator = self.data_generator

            # Pre-training
            if self.pretraining:
                n_max_particles = self.n_particles_pretrain
                self.logger.info(f"Will pretrain on {n_max_particles} particles")

            # HPS
            elif self.is_in_pose_search_step:
                n_max_particles = self.n_particles_dataset
                self.logger.info(f"Will use pose search on {n_max_particles} particles")
                data_generator = self.data_generator_pose_search

            # SGD
            elif self.use_point_estimates:
                if self.first_switch_to_point_estimates:
                    self.first_switch_to_point_estimates = False
                    self.logger.info("Switched to autodecoding poses")
                    if self.loaded_rots is not None:
                        self.logger.info(
                            f"Initializing pose table from {self.poses_to_load}"
                        )
                        self.model.pose_table.initialize(
                            self.loaded_rots, self.loaded_trans
                        )
                    else:
                        self.logger.info(
                            "Initializing pose table from hierarchical pose search"
                        )
                        self.model.pose_table.initialize(
                            self.predicted_rots, self.predicted_trans
                        )
                    # As in the first SGD epoch of a run, the optimizer starts on
                    # these poses without the moments of poses it trained before.
                    self.optimizers["pose_table"].state.clear()
                    self.model.to(self.device)

                self.logger.info(
                    "Will use latent optimization on "
                    f"{self.n_particles_dataset} particles"
                )
                data_generator = self.data_generator_latent_optimization
                self.optimized_modules.append("pose_table")

            # GT poses
            else:
                raise RuntimeError("GT poses are not supported in this mode")

            # Z-latent-space conformations
            if not self.pose_only:
                if self.configs.use_conf_encoder:
                    self.optimized_modules.append("conf_encoder")

                else:
                    if self.first_switch_to_point_estimates_conf:
                        self.first_switch_to_point_estimates_conf = False

                        if self.configs.initial_conf is not None:
                            self.logger.info(
                                "Initializing conformation table " "from given z's"
                            )
                            self.model.conf_table.initialize(
                                utils.load_pkl(self.configs.initial_conf)
                            )

                        self.model.to(self.device)

                    self.optimized_modules.append("conf_table")

            will_make_summary = epoch % self.configs.log_heavy_interval == 0
            will_make_summary |= self.is_in_pose_search_step
            will_make_summary |= self.pretraining
            will_make_summary |= epoch == self.num_epochs
            self.log_latents = will_make_summary

            if will_make_summary:
                self.logger.info("Will make a full summary at the end of this epoch")

            for key in self.run_times.keys():
                self.run_times[key] = []

            end_time = time.time()
            self.cur_loss = 0

            # Inner loop
            for batch_idx, in_dict in enumerate(data_generator):
                self.batch_idx = batch_idx

                # with torch.autograd.detect_anomaly():
                self.train_step(in_dict, end_time=end_time)
                if self.configs.verbose_time:
                    torch.cuda.synchronize()

                end_time = time.time()

                if self.current_epoch_particles_count > n_max_particles:
                    break

            # Pretraining wrote random poses over the given ones. The pose file of
            # this epoch holds the given ones, for a run continued from it.
            if self.pretraining and self.loaded_rots is not None:
                self.predicted_rots = self.loaded_rots.copy()
                if self.loaded_trans is not None:
                    self.predicted_trans = self.loaded_trans.copy()

            total_loss = self.cur_loss / self.current_epoch_particles_count
            self.logger.info(
                f"# =====> {self.epoch_type()} Epoch: {self.epoch} "
                f"finished in {dt.now() - te}; "
                f"total loss = {format(total_loss, '.6f')}"
            )

            # Image and pose summary at the end of each epoch
            if will_make_summary:
                self.save_latents()
                self.save_volume()
                self.save_model()

            # Update output mask -- epoch-based scaling
            if hasattr(self.output_mask, "update_epoch") and self.use_point_estimates:
                self.output_mask.update_epoch(self.configs.n_frequencies_per_epoch)

        t_total = dt.now() - t_0
        self.logger.info(
            f"Finished in {t_total} ({t_total / self.num_epochs} per epoch)"
        )

    def get_ctfs_at(self, index):
        batch_size = len(index)
        ctf_params_local = (
            self.ctf_params[index] if self.ctf_params is not None else None
        )

        if ctf_params_local is not None:
            freqs = self.lattice.freqs2d.unsqueeze(0).expand(
                batch_size, *self.lattice.freqs2d.shape
            ) / ctf_params_local[:, 0].view(batch_size, 1, 1)

            ctf_local = ctf.compute_ctf(
                freqs, *torch.split(ctf_params_local[:, 1:], 1, 1)
            ).view(batch_size, self.resolution, self.resolution)
        else:
            ctf_local = None

        return ctf_local

    def train_step(self, in_dict, end_time):
        if self.configs.verbose_time:
            torch.cuda.synchronize()
            self.run_times["dataloading"].append(time.time() - end_time)

        # Update output mask -- image-based scaling
        if hasattr(self.output_mask, "update") and self.is_in_pose_search_step:
            self.output_mask.update(self.total_particles_count)

        if self.is_in_pose_search_step:
            self.model.ps_params["l_min"] = self.configs.l_start

            if self.configs.output_mask == "circ":
                self.model.ps_params["l_max"] = self.configs.l_end
            else:
                self.model.ps_params["l_max"] = min(
                    self.output_mask.current_radius, self.configs.l_end
                )

        y_gt = in_dict["y"]
        ind = in_dict["index"]
        if "tilt_index" not in in_dict or in_dict["tilt_index"] is None:
            in_dict["tilt_index"] = in_dict["index"]
        else:
            in_dict["tilt_index"] = in_dict["tilt_index"].reshape(-1)
        ind_tilt = in_dict["tilt_index"]
        self.total_batch_count += 1
        batch_size = len(y_gt)
        self.total_particles_count += batch_size
        self.current_epoch_particles_count += batch_size

        # Move to GPU
        if self.configs.verbose_time:
            torch.cuda.synchronize()
        start_time_gpu = time.time()

        for key in in_dict.keys():
            if in_dict[key] is not None:
                in_dict[key] = in_dict[key].to(self.device)

        if self.configs.verbose_time:
            torch.cuda.synchronize()
            self.run_times["to_gpu"].append(time.time() - start_time_gpu)

        # Zero grad
        for key in self.optimized_modules:
            self.optimizers[key].zero_grad()

        # Forward pass. Pose search uses the same autocast as pretraining and
        # SGD. --no-amp leaves the scaler unset and skips it for every step.
        if self.scaler is not None:
            amp_mode = torch.cuda.amp.autocast()
        else:
            amp_mode = contextlib.nullcontext()

        with amp_mode:
            latent_variables_dict, y_pred, y_gt_processed = self.forward_pass(in_dict)

            if self.n_prcs > 1:
                self.model.module.is_in_pose_search_step = False
            else:
                self.model.is_in_pose_search_step = False

            # Loss
            if self.configs.verbose_time:
                torch.cuda.synchronize()
            start_time_loss = time.time()
            total_loss, all_losses = self.loss(
                y_pred, y_gt_processed, latent_variables_dict
            )
            if self.configs.verbose_time:
                torch.cuda.synchronize()
                self.run_times["loss"].append(time.time() - start_time_loss)

        # Backward pass
        if self.configs.verbose_time:
            torch.cuda.synchronize()
        start_time_backward = time.time()
        if self.scaler is not None:
            self.scaler.scale(total_loss).backward()
        else:
            total_loss.backward()
        self.cur_loss += total_loss.item() * len(ind)

        for key in self.optimized_modules:
            if self.optimizer_types[key] == "adam":
                if self.scaler is not None:
                    self.scaler.step(self.optimizers[key])
                else:
                    self.optimizers[key].step()

            elif self.optimizer_types[key] == "lbfgs":

                def closure():
                    self.optimizers[key].zero_grad()
                    (
                        _latent_variables_dict,
                        _y_pred,
                        _y_gt_processed,
                    ) = self.forward_pass(in_dict)
                    _loss, _ = self.loss(
                        _y_pred, _y_gt_processed, _latent_variables_dict
                    )
                    _loss.backward()
                    return _loss.item()

                self.optimizers[key].step(closure)

            else:
                raise NotImplementedError

        if self.scaler is not None:
            self.scaler.update()

        if self.configs.verbose_time:
            torch.cuda.synchronize()

            self.run_times["backward"].append(time.time() - start_time_backward)

        # Detach from GPU
        if self.log_latents:
            self.in_dict_last = in_dict
            self.y_pred_last = y_pred

            if self.configs.verbose_time:
                torch.cuda.synchronize()

            start_time_cpu = time.time()
            rot_pred, trans_pred, conf_pred, logvar_pred = self.detach_latent_variables(
                latent_variables_dict
            )

            if self.configs.verbose_time:
                torch.cuda.synchronize()
                self.run_times["to_cpu"].append(time.time() - start_time_cpu)

            # Log
            if self.use_cuda:
                ind = ind.cpu()
                ind_tilt = ind_tilt.cpu()

            self.mask_particles_seen_at_last_epoch[ind] = 1
            self.mask_tilts_seen_at_last_epoch[ind_tilt] = 1
            self.predicted_rots[ind_tilt] = rot_pred.reshape(-1, 3, 3)

            if not self.configs.no_trans:
                self.predicted_trans[ind_tilt] = trans_pred.reshape(-1, 2)

            if self.configs.zdim > 0:
                self.predicted_conf[ind] = conf_pred

                if self.configs.variational_het:
                    self.predicted_logvar[ind] = logvar_pred

        else:
            self.run_times["to_cpu"].append(0.0)

        # Scalar summary
        if self.total_particles_count % self.configs.log_interval < batch_size:
            self.make_light_summary(all_losses)

    def detach_latent_variables(self, latent_variables_dict):
        rot_pred = latent_variables_dict["R"].detach().cpu().numpy()
        trans_pred = (
            latent_variables_dict["t"].detach().cpu().numpy()
            if not self.configs.no_trans
            else None
        )

        conf_pred = (
            latent_variables_dict["z"].detach().cpu().numpy()
            if self.configs.zdim > 0 and "z" in latent_variables_dict
            else None
        )

        logvar_pred = (
            latent_variables_dict["z_logvar"].detach().cpu().numpy()
            if self.configs.zdim > 0 and "z_logvar" in latent_variables_dict
            else None
        )

        return rot_pred, trans_pred, conf_pred, logvar_pred

    def forward_pass(self, in_dict):
        if self.configs.verbose_time:
            torch.cuda.synchronize()

        start_time_ctf = time.time()
        ctf_local = self.get_ctfs_at(in_dict["tilt_index"])
        if self.configs.subtomogram_averaging:
            ctf_local = ctf_local.reshape(
                -1, self.configs.n_tilts, *ctf_local.shape[1:]
            )

        if self.configs.verbose_time:
            torch.cuda.synchronize()
            self.run_times["ctf"].append(time.time() - start_time_ctf)

        # Forward pass
        if "hypervolume" in self.optimized_modules:
            self.model.hypervolume.train()
        else:
            self.model.hypervolume.eval()

        if hasattr(self.model, "conf_cnn"):
            if hasattr(self.model, "conf_regressor"):
                if "conf_encoder" in self.optimized_modules:
                    self.model.conf_cnn.train()
                    self.model.conf_regressor.train()
                else:
                    self.model.conf_cnn.eval()
                    self.model.conf_regressor.eval()

        if hasattr(self.model, "pose_table"):
            if "pose_table" in self.optimized_modules:
                self.model.pose_table.train()
            else:
                self.model.pose_table.eval()

        if hasattr(self.model, "conf_table"):
            if "conf_table" in self.optimized_modules:
                self.model.conf_table.train()
            else:
                self.model.conf_table.eval()

        in_dict["ctf"] = ctf_local
        if (
            self.configs.subtomogram_averaging
            and self.configs.dose_exposure_pose_search
            and self.is_in_pose_search_step
            and ctf_local is not None
        ):
            tilt_index = (
                in_dict["tilt_index"].reshape(-1).to(self.data.tilt_numbers.device)
            )
            dose_filters = self.data.get_dose_filters(
                tilt_index,
                self.lattice,
                self.ctf_params[0, 0],
                apply_tilt_cosine=False,
            )
            in_dict["dose_filter"] = dose_filters.reshape(ctf_local.shape).to(
                ctf_local.device
            )
        if self.configs.subtomogram_averaging:
            in_dict["tilt_index"] = in_dict["tilt_index"].reshape(
                *in_dict["y"].shape[0:2]
            )
        if self.n_prcs > 1:
            self.model.module.pose_only = self.pose_only
            self.model.module.use_point_estimates = self.use_point_estimates
            self.model.module.pretrain = self.pretraining
            self.model.module.is_in_pose_search_step = self.is_in_pose_search_step
            self.model.module.use_point_estimates_conf = (
                not self.configs.use_conf_encoder
            )

        else:
            self.model.pose_only = self.pose_only
            self.model.use_point_estimates = self.use_point_estimates
            self.model.pretrain = self.pretraining
            self.model.is_in_pose_search_step = self.is_in_pose_search_step
            self.model.use_point_estimates_conf = not self.configs.use_conf_encoder

        out_dict = self.model(in_dict)

        self.run_times["encoder"].append(
            torch.mean(out_dict["time_encoder"].cpu())
            if self.configs.verbose_time
            else 0.0
        )
        self.run_times["decoder"].append(
            torch.mean(out_dict["time_decoder"].cpu())
            if self.configs.verbose_time
            else 0.0
        )
        self.run_times["decoder_coords"].append(
            torch.mean(out_dict["time_decoder_coords"].cpu())
            if self.configs.verbose_time
            else 0.0
        )
        self.run_times["decoder_query"].append(
            torch.mean(out_dict["time_decoder_query"].cpu())
            if self.configs.verbose_time
            else 0.0
        )

        latent_variables_dict = out_dict
        y_pred = out_dict["y_pred"]
        y_gt_processed = out_dict["y_gt_processed"]
        if self.configs.subtomogram_averaging and self.configs.dose_exposure_correction:
            tilt_index = (
                in_dict["tilt_index"].reshape(-1).to(self.data.tilt_numbers.device)
            )
            dose_filters = self.data.get_dose_filters(
                tilt_index,
                self.lattice,
                self.ctf_params[0, 0],
                apply_tilt_cosine=False,
            ).reshape(*y_pred.shape[:2], -1)
            y_pred = y_pred * dose_filters[..., self.output_mask.binary_mask].to(
                y_pred.device
            )

        return latent_variables_dict, y_pred, y_gt_processed

    def loss(self, y_pred, y_gt, latent_variables_dict):
        """
        y_pred: [batch_size(, n_tilts), n_pts]
        y_gt: [batch_size(, n_tilts), n_pts]
        """
        all_losses = {}

        # Data loss
        data_loss = F.mse_loss(y_pred, y_gt)
        all_losses["Data Loss"] = data_loss.item()
        total_loss = data_loss

        # KL divergence
        if self.use_kl_divergence:
            kld_conf = kl_divergence_conf(latent_variables_dict)
            total_loss += self.configs.beta_conf * kld_conf / self.resolution**2
            all_losses["KL Div. Conf."] = kld_conf.item()

        # L1 regularization for translations
        if self.use_trans_l1_regularizer and self.use_point_estimates:
            trans_l1_loss = l1_regularizer(latent_variables_dict["t"])
            total_loss += self.configs.trans_l1_regularizer * trans_l1_loss
            all_losses["L1 Reg. Trans."] = trans_l1_loss.item()

        # L2 smoothness prior
        if self.use_l2_smoothness_regularizer:
            smoothness_loss = l2_frequency_bias(
                y_pred,
                self.lattice.freqs2d,
                self.output_mask.binary_mask,
                self.resolution,
            )
            total_loss += self.configs.l2_smoothness_regularizer * smoothness_loss
            all_losses["L2 Smoothness Loss"] = smoothness_loss.item()

        return total_loss, all_losses

    def make_light_summary(self, all_losses: dict[str, float]) -> None:
        """Creates a log describing progress within batches of a training epoch."""
        self.logger.info(
            f"# [Train Epoch: {self.epoch}/{self.num_epochs}] "
            f"[{self.current_epoch_particles_count}"
            f"/{self.n_particles_dataset} particles]"
        )

        if hasattr(self.output_mask, "current_radius"):
            all_losses["Mask Radius"] = self.output_mask.current_radius

        if self.model.trans_search_factor is not None:
            all_losses["Trans. Search Factor"] = self.model.trans_search_factor

        if self.configs.verbose_time:
            for key in self.run_times.keys():
                self.logger.info(
                    f"{key} time: {np.mean(np.array(self.run_times[key]))}"
                )

    def save_latents(self) -> None:
        """Write model's latent variables to file."""
        out_pose = os.path.join(self.outdir, f"pose.{self.epoch}.pkl")

        if self.configs.no_trans:
            with open(out_pose, "wb") as f:
                pickle.dump(self.predicted_rots, f)
        else:
            with open(out_pose, "wb") as f:
                # Fraction of the box, matching standalone drgnai. In-memory
                # shifts stay in pixels for the pose table.
                out_trans = np.array(self.predicted_trans, copy=True)
                out_trans /= self.resolution
                pickle.dump((self.predicted_rots, out_trans), f)

        if self.configs.zdim > 0:
            out_conf = os.path.join(self.outdir, f"z.{self.epoch}.pkl")
            with open(out_conf, "wb") as f:
                pickle.dump(self.predicted_conf, f)

    def save_volume(self) -> None:
        """Write reconstructed volume to file."""
        out_mrc = os.path.join(self.outdir, f"reconstruct.{self.epoch}.mrc")

        self.model.hypervolume.eval()
        if hasattr(self.model, "conf_cnn"):
            if hasattr(self.model, "conf_regressor"):
                self.model.conf_cnn.eval()
                self.model.conf_regressor.eval()

        if hasattr(self.model, "pose_table"):
            self.model.pose_table.eval()
        if hasattr(self.model, "conf_table"):
            self.model.conf_table.eval()

        # For heterogeneous models reconstruct the volume at the latent coordinates
        # of the image whose embedding is closest to the mean of all embeddings
        if self.configs.zdim > 0:
            mean_z = np.mean(self.predicted_conf, axis=0)
            distances = np.linalg.norm(self.predicted_conf - mean_z, axis=1)
            closest_idx = np.argmin(distances)
            zval = self.predicted_conf[closest_idx].reshape(-1)
        else:
            zval = None

        vol = self.model.eval_volume(self.data.norm, zval=zval)
        write_mrc(out_mrc, vol.cpu().numpy().astype(np.float32), Apix=self.apix)

    def save_model(self) -> None:
        """Write current PyTorch model state to file."""
        out_weights = os.path.join(self.outdir, f"weights.{self.epoch}.pkl")

        optimizers_state_dict = {}
        for key in self.optimizers.keys():
            optimizers_state_dict[key] = self.optimizers[key].state_dict()

        saved_objects = {
            "epoch": self.epoch,
            "model_state_dict": (
                self.model.module.state_dict()
                if self.n_prcs > 1
                else self.model.state_dict()
            ),
            "hypervolume_state_dict": (
                self.model.module.hypervolume.state_dict()
                if self.n_prcs > 1
                else self.model.hypervolume.state_dict()
            ),
            "hypervolume_params": self.model.hypervolume.get_building_params(),
            "optimizers_state_dict": optimizers_state_dict,
        }

        if hasattr(self.output_mask, "current_radius"):
            saved_objects["output_mask_radius"] = self.output_mask.current_radius

        torch.save(saved_objects, out_weights)

    def epoch_type(self) -> str:
        """Returns a label for the type of epoch currently being run."""
        if self.pretraining:
            return "Pretrain"
        elif self.is_in_pose_search_step:
            return "HPS"
        else:
            return "SGD"


def main(args: argparse.Namespace) -> None:
    # Unset rotation and translation rates follow --lr-pose-table, so a
    # single-particle run keeps both at 1e-3. Subtomogram averaging keeps
    # the March rates unless a flag overrides one of them.
    if args.subtomogram_averaging:
        if args.lr_rot_table is None:
            args.lr_rot_table = 1e-5
        if args.lr_trans_table is None:
            args.lr_trans_table = 1e-2
    else:
        if args.lr_rot_table is None:
            args.lr_rot_table = args.lr_pose_table
        if args.lr_trans_table is None:
            args.lr_trans_table = args.lr_pose_table

    # Build configs dict from args similar to TrainingConfigurations
    cfg = dict(
        particles=args.particles,
        ctf=args.ctf,
        datadir=args.datadir,
        ind=args.ind,
        tilt_ind=args.tilt_ind,
        relion31=args.relion31,
        invert_data=args.invert_data,
        load=args.load,
        load_poses=args.load_poses,
        lazy=args.lazy,
        max_threads=args.max_threads,
        log_interval=args.log_interval,
        log_heavy_interval=args.checkpoint,
        verbose_time=args.verbose_time,
        shuffle=args.shuffle,
        num_workers=args.num_workers,
        shuffler_size=args.shuffler_size,
        multigpu=args.multigpu,
        amp=args.amp,
        batch_size_known_poses=args.batch_size_known_poses,
        batch_size_hps=args.batch_size_hps,
        batch_size_sgd=args.batch_size_sgd,
        hypervolume_optimizer_type=args.hypervolume_optimizer_type,
        pose_table_optimizer_type=args.pose_table_optimizer_type,
        conf_table_optimizer_type=args.conf_table_optimizer_type,
        conf_encoder_optimizer_type=args.conf_encoder_optimizer_type,
        lr=args.lr,
        lr_pose_table=args.lr_pose_table,
        lr_rot_table=args.lr_rot_table,
        lr_trans_table=args.lr_trans_table,
        lr_conf_table=args.lr_conf_table,
        lr_conf_encoder=args.lr_conf_encoder,
        wd=args.wd,
        n_imgs_pose_search=args.n_imgs_pose_search,
        num_epochs=args.num_epochs,
        epochs_sgd=args.epochs_sgd,
        epochs_pose_search=args.epochs_pose_search,
        pose_only_phase=args.pose_only_phase,
        output_mask=args.output_mask,
        add_one_frequency_every=args.add_one_frequency_every,
        n_frequencies_per_epoch=args.n_frequencies_per_epoch,
        max_freq=args.max_freq,
        window_radius_gt_real=args.window_radius_gt_real,
        beta_conf=args.beta_conf,
        trans_l1_regularizer=args.trans_l1_regularizer,
        l2_smoothness_regularizer=args.l2_smoothness_regularizer,
        variational_het=args.variational_het,
        zdim=args.zdim,
        std_z_init=args.std_z_init,
        use_conf_encoder=args.use_conf_encoder,
        depth_cnn=args.depth_cnn,
        channels_cnn=args.channels_cnn,
        kernel_size_cnn=args.kernel_size_cnn,
        resolution_encoder=args.resolution_encoder,
        explicit_volume=args.explicit_volume,
        hypervolume_layers=args.layers,
        hypervolume_dim=args.dim,
        pe_type=args.pe_type,
        pe_dim=args.pe_dim,
        feat_sigma=args.feat_sigma,
        hypervolume_domain=args.hypervolume_domain,
        pe_type_conf=args.pe_type_conf,
        n_imgs_pretrain=args.n_imgs_pretrain,
        l_start=args.l_start,
        l_end=args.l_end,
        n_iter=args.niter,
        t_extent=args.t_extent,
        t_n_grid=args.t_ngrid,
        t_x_shift=args.t_xshift,
        t_y_shift=args.t_yshift,
        no_trans_search_at_pose_search=args.no_trans_search_at_pose_search,
        n_kept_poses=args.nkeptposes,
        base_healpy=args.base_healpy,
        no_trans=args.no_trans,
        subtomogram_averaging=args.subtomogram_averaging,
        n_tilts=args.ntilts,
        dose_per_tilt=args.dose_per_tilt,
        angle_per_tilt=args.angle_per_tilt,
        tilt_scheme=args.tilt_scheme,
        n_tilts_pose_search=args.ntilts_pose_search,
        tilt_axis_angle=args.tilt_axis_angle,
        dose_exposure_correction=args.dose_exposure_correction,
        dose_exposure_pose_search=args.dose_exposure_pose_search,
        seed=args.seed,
        norm=args.norm,
        initial_conf=args.initial_conf,
    )

    if cfg["load"] is not None:
        if cfg["load"].strip().lower() == "latest":
            weights_pkl, pose_pkl = utils.get_latest_checkpoint(args.outdir)
            cfg["load"] = weights_pkl
        elif not os.path.exists(cfg["load"]):
            raise ValueError(
                f"Invalid load argument which must be a path to "
                f"a .pkl file or `latest`: {cfg['load']}"
            )
        if cfg["load_poses"] is not None:
            if not os.path.exists(cfg["load_poses"]):
                raise ValueError(
                    f"Invalid load_poses argument which must be a path to "
                    f"a .pkl file: {cfg['load_poses']}"
                )

    trainer = ModelTrainer(args.outdir, cfg)
    trainer.train()

    if args.do_analysis:
        anlz_cfgs = {
            "workdir": args.outdir,
            "epoch": trainer.epoch,
            "invert": False,
            "device": trainer.device,
            "skip_vol": False,
            "skip_umap": False,
            "pc": 2,
            "n_per_pc": 10,
            "ksample": 20,
            "apix": trainer.apix or 1.0,
            "flip": False,
            "downsample": None,
            "vol_start_index": 1,
        }
        cfg_file = os.path.join(args.outdir, "config.yaml")
        analyzer = ModelAnalyzer(args.outdir, anlz_cfgs, utils.load_yaml(cfg_file))
        analyzer.analyze()
