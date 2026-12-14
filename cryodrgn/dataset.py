"""Classes for using particle image datasets in PyTorch learning methods.

This module contains classes that implement various preprocessing and data access
methods acting on the image data stored in a cryodrgn.source.ImageSource class.
These methods are used by learning methods such as those used in volume reconstruction
algorithms; the classes are thus implemented as children of torch.utils.data.Dataset
to allow them to inherit behaviour such as batch training.

For example, during initialization, ImageDataset initializes an ImageSource class and
then also estimates normalization parameters, a non-trivial computational step. When
image data is retrieved during model training using __getitem__, the data is whitened
using these parameters.

"""
import numpy as np
from collections import Counter, OrderedDict

import logging
import torch
from typing import Optional, Tuple, Union
from scipy.spatial.transform import Rotation
from cryodrgn import fft
from cryodrgn.source import ImageSource, StarfileSource, parse_star
from cryodrgn.masking import spherical_window_mask

from torch.utils.data import DataLoader
from torch.utils.data.sampler import BatchSampler, RandomSampler, SequentialSampler

logger = logging.getLogger(__name__)

#: Orders in which the tilts of a series can be assumed to have been collected
#: (see ``TiltSeriesData``). The first is the default. The commands write its
#: name out as the default of ``--tilt-scheme``, because the dashboard's command
#: builder reads defaults from their source and takes literals only.
TILT_SCHEMES = ("hagen", "paired")

#: Columns of a tilt-series star file that rank the tilts of each particle
#: (``TiltSeriesData.rank_tilts``), in order of precedence, each with the sign
#: that puts the first exposure first: the pre-exposure, lowest first; the
#: B-factor, largest first (Warp and M write -4 times the dose); the CTF scale
#: factor, largest first (the cosine of the tilt angle, unless refined).
TILT_RANK_COLUMNS = (
    ("_rlnMicrographPreExposure", 1),
    ("_rlnCtfBfactor", -1),
    ("_rlnCtfScalefactor", -1),
)


def _ht2_center_numpy(img: np.ndarray) -> np.ndarray:
    """Centered Hartley transform used for drgnai's scale factor.

    The NumPy path recenters with ``ifftshift`` before the FFT. The training
    transform uses ``fftshift`` on the GPU. Those two conventions differ by one
    pixel when the box is even, so the scale factor has to follow the NumPy path.
    """
    centered = np.fft.fftshift(
        np.fft.fft2(np.fft.ifftshift(img, axes=(-1, -2))), axes=(-1, -2)
    )
    return centered.real - centered.imag


def _symmetrize_ht_numpy(ht: np.ndarray) -> np.ndarray:
    if ht.ndim == 2:
        ht = ht.reshape(1, *ht.shape)
    resolution = ht.shape[-1]
    sym = np.empty((ht.shape[0], resolution + 1, resolution + 1), dtype=ht.dtype)
    sym[:, 0:-1, 0:-1] = ht
    sym[:, -1, :] = sym[:, 0, :]
    sym[:, :, -1] = sym[:, :, 0]
    sym[:, -1, -1] = sym[:, 0, 0]
    return sym


class ImageDataset(torch.utils.data.Dataset):
    def __init__(
        self,
        mrcfile,
        lazy=True,
        norm=None,
        keepreal=False,
        invert_data=False,
        ind=None,
        window=True,
        datadir=None,
        window_r=0.85,
        max_threads=16,
        device: Union[str, torch.device] = "cpu",
    ):
        self.keepreal = keepreal
        datadir = datadir or ""
        self.ind = ind
        self.src = ImageSource.from_file(
            mrcfile,
            lazy=lazy,
            datadir=datadir,
            indices=ind,
            max_threads=max_threads,
        )
        ny = self.src.D
        assert ny % 2 == 0, "Image size must be even."
        self.N = self.src.n
        self.D = ny + 1  # after symmetrization
        self.invert_data = invert_data
        self.device = device

        if window:
            self.window = spherical_window_mask(D=ny, in_rad=window_r, out_rad=0.99).to(
                self.device
            )
        else:
            self.window = None

        norm = norm or self.estimate_normalization()
        norm_real = self.estimate_normalization_real()
        self.norm_real = [float(x) for x in norm_real]
        self.norm = [float(x) for x in norm]
        self.lazy = lazy

        if np.issubdtype(self.src.dtype, np.integer):
            self.window = self.window.int()

    def estimate_normalization(self, n=1000):
        n = min(n, self.N) if n is not None else self.N
        indices = range(0, self.N, self.N // n)  # FIXME: what if the data is not IID??

        # Population standard deviation (NumPy's ddof=0) of a NumPy Hartley transform
        samples = [
            _ht2_center_numpy(np.asarray(img)) for img in self.src.images(indices)
        ]
        imgs = _symmetrize_ht_numpy(np.stack(samples))
        if self.invert_data:
            imgs *= -1
        std = float(np.std(imgs))
        logger.info("Normalizing HT by {} +/- {} (NumPy population std)".format(0, std))

        return (0, std)

    def estimate_normalization_real(self, n=1000):
        n = min(n, self.N) if n is not None else self.N
        indices = range(0, self.N, self.N // n)  # FIXME: what if the data is not IID??
        imgs = self.src.images(indices)
        norm = (torch.mean(imgs), torch.std(imgs))
        logger.info("Normalized real space images by {} +/- {}".format(*norm))

        return norm

    def _process(self, data):
        if data.ndim == 2:
            data = data[np.newaxis, ...]
        if self.window is not None:
            data *= self.window
        if self.invert_data:
            data *= -1

        f_data = fft.ht2_center(data)
        f_data = fft.symmetrize_ht(f_data)
        f_data = (f_data - self.norm[0]) / self.norm[1]

        if self.keepreal:
            r_data = (data - self.norm_real[0]) / self.norm_real[1]
        else:
            r_data = None

        return r_data, f_data

    def __len__(self):
        return self.N

    def __getitem__(self, index):
        if isinstance(index, list):
            index = torch.Tensor(index).to(torch.long)

        r_particles, f_particles = self._process(self.src.images(index).to(self.device))

        # this is why it is tricky for index to be allowed to be a list!
        if r_particles is not None and len(r_particles.shape) == 2:
            r_particles = r_particles[np.newaxis, ...]
        if f_particles is not None and len(f_particles.shape) == 2:
            f_particles = f_particles[np.newaxis, ...]

        if isinstance(index, (int, np.integer)):
            logger.debug(f"ImageDataset returning images at index ({index})")
        else:
            logger.debug(
                f"ImageDataset returning images for {len(index)} indices:"
                f" ({index[0]}..{index[-1]})"
            )

        return {
            "y_real": r_particles,
            "y": f_particles,
            "r_tilt": None,
            "tilt": None,
            "index": index,
        }

    def get_slice(
        self, start: int, stop: int
    ) -> Tuple[np.ndarray, Optional[np.ndarray]]:
        return (
            self.src.images(slice(start, stop), require_contiguous=True).numpy(),
            None,
        )


class TiltSeriesData(ImageDataset):
    """
    Class representing tilt series
    """

    def __init__(
        self,
        tiltstar,
        ntilts=None,
        random_tilts=False,
        ind=None,
        voltage=None,
        expected_res=None,
        dose_per_tilt=None,
        angle_per_tilt=None,
        tilt_axis_angle=0.0,
        stack_tilts=False,
        tilt_scheme=TILT_SCHEMES[0],
        **kwargs,
    ):
        if tilt_scheme not in TILT_SCHEMES:
            raise ValueError(
                f"Unknown tilt scheme `{tilt_scheme}`: "
                f"choose one of {', '.join(TILT_SCHEMES)}."
            )

        # Note: ind is the indices of the *tilts*, not the particles
        super().__init__(tiltstar, ind=ind, **kwargs)

        # Parse unique particles from _rlnGroupName
        star_df, _ = parse_star(tiltstar)
        assert isinstance(self.src, StarfileSource)
        # star_df = self.src.df
        if ind is not None:
            star_df = star_df.loc[ind]

        if "_rlnGroupName" in star_df.columns:
            group_name = list(star_df["_rlnGroupName"])
        elif "_rlnGroupNumber" in star_df.columns:
            group_name = list(star_df["_rlnGroupNumber"])
        else:
            raise ValueError(
                "No tilt-series group name or number column found in star file!"
            )

        particles = OrderedDict()
        for ii, gn in enumerate(group_name):
            if gn not in particles:
                particles[gn] = []
            particles[gn].append(ii)
        self.particles = [np.asarray(pp, dtype=int) for pp in particles.values()]
        self.Np = len(particles)
        self.ctfscalefactor = np.asarray(
            star_df["_rlnCtfScalefactor"], dtype=np.float32
        )
        # Rank 0 is the first exposure of the series, as far as the star file
        # tells, whatever the tilt scheme: a scheme only gives the angle of each
        # rank. Each particle's images stay in the order of the star file;
        # `ntilts` keeps the lowest-ranked of them, lowest first
        # (`lowest_dose_tilts`).
        self.tilt_ranks, rank_columns = self.rank_tilts(star_df, self.particles)
        self.tilt_numbers = torch.tensor(self.tilt_ranks.astype(np.float64)).to(
            self.device
        )
        ranked_by = ", then ".join(
            [
                f"{column} ({'lowest' if sign > 0 else 'largest'} first)"
                for column, sign in TILT_RANK_COLUMNS
                if column in rank_columns
            ]
            + ["their order in the star file"]
        )
        logger.info(f"Loaded {self.N} tilts for {self.Np} particles")
        logger.info(f"Tilts of each particle are ranked by {ranked_by}")
        dose_columns = {"_rlnMicrographPreExposure", "_rlnCtfBfactor"}
        if not dose_columns & set(rank_columns):
            logger.warning(
                f"The tilt scheme `{tilt_scheme}` needs the order in which the tilts "
                "were collected, but neither _rlnMicrographPreExposure nor "
                "_rlnCtfBfactor tells the tilts of a particle apart in this star "
                f"file. They are ranked by {ranked_by} instead, so tilts of the same "
                "size and opposite sign may get each other's angle: add each "
                "image's accumulated dose to the star file as "
                "_rlnMicrographPreExposure."
            )
        counts = Counter(group_name)
        unique_counts = set(counts.values())
        logger.info(f"{unique_counts} tilts per particle")

        self.counts = counts
        self.ntilts = ntilts or min(unique_counts)
        assert self.ntilts <= min(unique_counts)
        self.random_tilts = random_tilts
        self.voltage = voltage
        self.dose_per_tilt = dose_per_tilt
        self.stack_tilts = stack_tilts
        self.subtomogram_averaging = bool(stack_tilts)

        # Geometric tilt of the image of rank i, ranked as above. It comes from
        # the tilt scheme, not from the star file. The default, `hagen`, is the
        # dose-symmetric scheme of Hagen, Wan, Briggs J. Struct. Biol. 2017: 0,
        # +a, -a, -2a, +2a, +3a, -3a, ... cryoDRGN 4.3.1 and earlier took the
        # sizes of its angles for dose weighting. In `paired`, positive steps
        # come in pairs before the matching negative pair: 0, +a, +2a, -a, -2a,
        # +3a, +4a, ... That is the schedule whose magnitudes match
        # _rlnAngleTilt on the purified-yeast tilt series. With the wrong
        # scheme, `abinit` assigns images to the wrong projection direction, and
        # dose weighting takes the cosine of the wrong angle.
        self.tilt_scheme = tilt_scheme
        self.tilt_angles = None
        self.tilt_rots = None
        self.tilt_scheme_angles = None
        if angle_per_tilt is not None:
            rank_np = self.tilt_numbers.detach().cpu().numpy().astype(int)
            full_scheme = self.tilt_scheme_degrees(
                tilt_scheme, int(rank_np.max()) + 1, angle_per_tilt
            )
            self.tilt_angles = torch.tensor(
                np.abs(full_scheme)[rank_np], dtype=torch.float32, device=self.device
            )
            scheme_angles = self.tilt_scheme_degrees(
                tilt_scheme, self.ntilts, angle_per_tilt
            )
            logger.info(
                "Tilt scheme `%s` (deg, dose order): %s",
                tilt_scheme,
                np.array2string(np.asarray(scheme_angles), precision=2),
            )
            tilt_rots = [
                self.tilt_rotation_matrix(tilt_axis_angle, t) for t in scheme_angles
            ]
            self.tilt_rots = torch.tensor(np.stack(tilt_rots)).float()
            self.tilt_scheme_angles = torch.tensor(scheme_angles).float()

    @staticmethod
    def tilt_rotation_matrix(tilt_axis_angle_deg: float, tilt_deg: float) -> np.ndarray:
        """Extrinsic ZYZ rotation: tilt axis, then stage angle, then zero.

        This is the convention used by the March 2026 drgnai trainer and by
        RELION. Intrinsic ``zyz`` agrees with it only at zero stage tilt. With
        a tilt axis near -100 degrees the two differ by about 1.5 degrees per
        degree of stage tilt, which sends pose search to a different orientation.
        """
        return Rotation.from_euler(
            "ZYZ",
            [
                tilt_axis_angle_deg * np.pi / 180.0,
                float(tilt_deg) * np.pi / 180.0,
                0.0,
            ],
        ).as_matrix()

    @staticmethod
    def rank_tilts(
        star_df, particles: list[np.ndarray]
    ) -> tuple[np.ndarray, list[str]]:
        """Rank of each image among the tilts of its particle, 0 for the first.

        The tilts are put in the order in which they were collected, as far as
        the star file tells: by ``_rlnMicrographPreExposure``, lowest first; the
        tilts it leaves tied, or all of them when the star file lacks it, by
        ``_rlnCtfBfactor``, largest first; then by ``_rlnCtfScalefactor``, largest
        first; and last by their order in the star file. That is the order of
        Ryan Feathers' cryodrgn-et versions (pre-exposure, else scale factor, ties
        to the earlier row) with the B-factor between the two. A column that is
        missing, or the same for all tilts of every particle, plays no part.

        ``particles`` holds the rows of each particle in ``star_df``, by position.
        Returns the rank of every row, and the columns that set them, in order of
        precedence.
        """
        keys, columns = [], []
        for column, sign in TILT_RANK_COLUMNS:
            if column not in star_df.columns:
                continue
            values = sign * np.asarray(star_df[column], dtype=np.float64)
            if any(np.ptp(values[ind]) > 0 for ind in particles):
                keys.append(values)
                columns.append(column)

        ranks = np.empty(len(star_df), dtype=int)
        for ind in particles:
            # np.lexsort sorts by its last key first, so the rows, which settle
            # the ties left by every column, come first
            order = np.lexsort([ind] + [values[ind] for values in reversed(keys)])
            ranks[ind[order]] = np.arange(len(ind))
        return ranks, columns

    @classmethod
    def tilt_scheme_degrees(
        cls, tilt_scheme: str, n_tilts: int, angle_per_tilt: float
    ) -> list[float]:
        """Stage tilt, in degrees, of the first ``n_tilts`` images in dose order."""
        if tilt_scheme == "hagen":
            return cls._hagen_tilt_scheme(n_tilts, angle_per_tilt)
        if tilt_scheme == "paired":
            return cls._paired_tilt_scheme(n_tilts, angle_per_tilt)
        raise ValueError(
            f"Unknown tilt scheme `{tilt_scheme}`: "
            f"choose one of {', '.join(TILT_SCHEMES)}."
        )

    @staticmethod
    def _hagen_tilt_scheme(n_tilts: int, angle_per_tilt: float) -> list[float]:
        """0, +a, -a, -2a, +2a, +3a, -3a, -4a, +4a, ... truncated to ``n_tilts``.

        The size of the angle at dose rank ``i`` is ``a * ceil(i / 2)``, which is
        what cryoDRGN 4.3.1 and earlier took from this scheme for dose weighting.
        """
        if n_tilts <= 0:
            return list()

        tilt = [0.0]
        step = float(angle_per_tilt)
        for i in range(1, n_tilts):
            sign = 1.0 if (i // 2) % 2 == 0 else -1.0
            tilt.append(sign * step * ((i + 1) // 2))

        return tilt

    @staticmethod
    def _paired_tilt_scheme(n_tilts: int, angle_per_tilt: float) -> list[float]:
        """0, +a, +2a, -a, -2a, +3a, +4a, -3a, -4a, ... truncated to ``n_tilts``."""
        if n_tilts <= 0:
            return list()

        tilt = [0.0]
        step = float(angle_per_tilt)
        k = step
        while len(tilt) < n_tilts:
            tilt.extend([k, k + step, -k, -(k + step)])
            k += 2.0 * step

        return tilt[:n_tilts]

    def __len__(self):
        return self.Np

    def lowest_dose_tilts(self, tilt_index: np.ndarray) -> np.ndarray:
        """Positions in ``tilt_index`` of its ``ntilts`` lowest-ranked tilts.

        ``tilt_index`` holds the tilts of one particle. Its lowest-ranked tilts are
        its lowest-dose ones as far as the rank key tells, and they come lowest
        first: the tilt of rank ``j`` is the ``j``-th, which is the place that gets
        the tilt scheme's angle ``j`` in subtomogram averaging.
        """
        return np.argsort(self.tilt_ranks[tilt_index], kind="stable")[: self.ntilts]

    def __getitem__(self, index) -> dict[str, torch.Tensor]:
        if isinstance(index, list):
            index = torch.Tensor(index).to(torch.long)
        tilt_indices = []

        for ii in index:
            if self.random_tilts:
                tilt_index = np.random.choice(
                    self.particles[ii], self.ntilts, replace=False
                )
            else:
                tilts = self.particles[ii]
                tilt_index = tilts[self.lowest_dose_tilts(tilts)]
            tilt_indices.append(tilt_index)

        tilt_indices = np.concatenate(tilt_indices)
        r_images, f_images = self._process(
            self.src.images(tilt_indices).to(self.device)
        )
        if self.stack_tilts:
            f_images = f_images.reshape(-1, self.ntilts, *f_images.shape[-2:])
            r_images = r_images.reshape(-1, self.ntilts, *r_images.shape[-2:])

        return {
            "y": f_images,
            "y_real": r_images,
            "tilt_index": torch.as_tensor(tilt_indices, dtype=torch.long),
            "index": index,
        }

    def get_tilting_func(self):
        """Expand a particle rotation across the tilts of the tilt scheme."""
        if self.tilt_rots is None:
            raise ValueError(
                "angle_per_tilt is required to build the subtomogram tilt scheme."
            )

        def tilting_func(rots):
            tilts = self.tilt_rots.to(rots.device)
            return torch.sum(tilts[..., None] * rots[..., None, None, :, :], -2)

        return tilting_func

    @classmethod
    def parse_particle_tilt(
        cls, tiltstar: str
    ) -> tuple[list[np.ndarray], dict[np.int64, int]]:
        star_df, _ = parse_star(tiltstar)

        if "_rlnGroupName" in star_df.columns:
            group_name = list(star_df["_rlnGroupName"])
        elif "_rlnGroupNumber" in star_df.columns:
            group_name = list(star_df["_rlnGroupNumber"])
        else:
            raise ValueError(
                "No tilt-series group name or number column found in star file!"
            )

        particles = OrderedDict()
        for ii, gn in enumerate(group_name):
            if gn not in particles:
                particles[gn] = []
            particles[gn].append(ii)

        particles = [np.asarray(pp, dtype=int) for pp in particles.values()]
        particles_to_tilts = particles
        tilts_to_particles = {}

        for i, j in enumerate(particles):
            for jj in j:
                tilts_to_particles[jj] = i

        return particles_to_tilts, tilts_to_particles

    @staticmethod
    def indices_follow_tilt_images(
        index: np.ndarray, particles_to_tilts: list[np.ndarray]
    ) -> bool:
        """True when ``index`` addresses tilt-image rows, not particles.

        A particle list is no longer than the particle table and every value
        lies in ``0 .. n_particles-1``. A tilt-image list is longer than the
        particle table, or contains a row number past the last particle, while
        still addressing rows of the tilt stack.
        """
        ind = np.asarray(index, dtype=np.int64).ravel()
        n_particles = len(particles_to_tilts)
        if ind.size == 0 or n_particles == 0:
            return False
        n_rows = int(sum(len(group) for group in particles_to_tilts))
        addresses_rows = bool(np.all((ind >= 0) & (ind < n_rows)))
        if not addresses_rows:
            return False
        if ind.size > n_particles or bool(np.any(ind >= n_particles)):
            return True
        return False

    @classmethod
    def particles_to_tilts(
        cls, particles_to_tilts: list[np.ndarray], particles: np.ndarray
    ) -> np.ndarray:
        tilts = [particles_to_tilts[int(i)] for i in particles]
        tilts = np.concatenate(tilts)

        return tilts

    @classmethod
    def tilt_groups(cls, particles_path: str) -> list[np.ndarray] | None:
        """Particle-to-tilt-row groups, or ``None`` when this is not a tilt series."""
        path = str(particles_path or "")
        if not path.lower().endswith(".star"):
            return None
        try:
            groups, _tilt_to_particle = cls.parse_particle_tilt(path)
        except (OSError, ValueError):
            return None
        return groups or None

    @classmethod
    def image_indices_for_abinit(
        cls,
        particles_path: str,
        ind: np.ndarray | int | None,
        tilt_ind: np.ndarray | None,
        *,
        warn=None,
    ) -> np.ndarray | None:
        """Star-row indices kept by ``cryodrgn abinit``.

        On a tilt series, ``ind`` selects particles and is expanded to every
        tilt image of those particles, matching ``train_vae`` and
        ``backproject_voxel``. ``tilt_ind`` selects tilt-image rows directly,
        which is how ``--ind`` used to behave for this command. On a
        single-particle stack, ``ind`` is already an image index and
        ``tilt_ind`` is rejected.
        """
        groups = cls.tilt_groups(particles_path)
        if groups is None:
            if tilt_ind is not None:
                raise ValueError(
                    "--tilt-ind applies only to tilt-series ab initio "
                    "reconstruction."
                )
            if ind is None:
                return None
            if isinstance(ind, (int, np.integer)):
                return np.arange(int(ind))
            return np.asarray(ind, dtype=np.int64).ravel()

        if ind is not None and tilt_ind is not None:
            raise ValueError(
                "Pass particle indices with --ind or tilt-image indices with "
                "--tilt-ind, not both."
            )
        if tilt_ind is not None:
            return np.asarray(tilt_ind, dtype=np.int64).ravel()
        if ind is None:
            return None

        n_particles = len(groups)
        if isinstance(ind, (int, np.integer)):
            n_keep = int(ind)
            if n_keep < 0 or n_keep > n_particles:
                raise ValueError(
                    f"--ind {n_keep} is outside the {n_particles} particles "
                    "in this tilt series."
                )
            particle_ids = np.arange(n_keep)
        else:
            particle_ids = np.asarray(ind, dtype=np.int64).ravel()
            if cls.indices_follow_tilt_images(particle_ids, groups):
                message = (
                    "--ind selects particles for tilt-series ab initio "
                    "reconstruction, as it does elsewhere in cryoDRGN. This "
                    f"index list has {particle_ids.size} entries for "
                    f"{n_particles} particles and addresses tilt-image rows. "
                    "Pass it with --tilt-ind."
                )
                if warn is not None:
                    warn(message)
                raise ValueError(message)
            if particle_ids.size and (
                bool(np.any(particle_ids < 0))
                or bool(np.any(particle_ids >= n_particles))
            ):
                raise ValueError(
                    "A particle index is outside "
                    f"0..{n_particles - 1} for this tilt series."
                )
        if particle_ids.size == 0:
            return np.asarray([], dtype=np.int64)
        return cls.particles_to_tilts(groups, particle_ids)

    @classmethod
    def tilts_to_particles(cls, tilts_to_particles, tilts):
        particles = [tilts_to_particles[i] for i in tilts]
        particles = np.array(sorted(set(particles)))

        return particles

    def get_tilt(self, index):
        return super().__getitem__(index)

    def get_tilt_particle(self, index) -> Union[int, None]:
        """Get the particle index for a given tilt index."""
        for p_i, p_tilts in enumerate(self.particles):
            if index in p_tilts:
                return p_i

        return None

    def get_slice(self, start: int, stop: int) -> Tuple[np.ndarray, np.ndarray]:
        # we have to fetch all the tilts to stay contiguous, and then subset
        tilt_indices = [self.particles[index] for index in range(start, stop)]
        cat_tilt_indices = np.concatenate(tilt_indices)
        images = self.src.images(cat_tilt_indices, require_contiguous=True)

        selected, start = [], 0
        for tilt_idx in tilt_indices:
            if self.random_tilts:
                picked = np.sort(
                    np.random.choice(len(tilt_idx), self.ntilts, replace=False)
                )
            else:
                picked = self.lowest_dose_tilts(tilt_idx)
            selected.append(start + picked)
            start += len(tilt_idx)

        selected = np.concatenate(selected)
        selected_images = images[torch.as_tensor(selected)]
        selected_tilt_indices = cat_tilt_indices[selected]

        return selected_images.numpy(), selected_tilt_indices

    def critical_exposure(self, freq):
        assert (
            self.voltage is not None
        ), "Critical exposure calculation requires voltage"

        assert (
            self.voltage == 300 or self.voltage == 200
        ), "Critical exposure calculation requires 200kV or 300kV imaging"

        # From Grant and Grigorieff, 2015
        scale_factor = 1
        if self.voltage == 200:
            scale_factor = 0.75
        critical_exp = torch.pow(freq, -1.665)
        critical_exp = torch.mul(critical_exp, scale_factor * 0.245)

        return torch.add(critical_exp, 2.81)

    def get_dose_filters(self, tilt_index, lattice, Apix, *, apply_tilt_cosine=True):
        """Grant–Grigorieff exposure filter, one weight per Fourier pixel.

        ``apply_tilt_cosine`` multiplies the filter by ``cos(alpha)``. The tilt
        VAE uses that extra scale. Subtomogram ``abinit`` does not: the March
        2026 trainer's filter is the exposure term alone, and the pose-search
        score has to use the same weights as the training residual.
        """
        D = lattice.D

        N = len(tilt_index)
        freqs = lattice.freqs2d / Apix  # D/A
        x = freqs[..., 0]
        y = freqs[..., 1]
        s2 = x**2 + y**2
        s = torch.sqrt(s2)

        cumulative_dose = self.tilt_numbers[tilt_index] * self.dose_per_tilt
        cd_tile = torch.repeat_interleave(cumulative_dose, D * D).view(N, -1)

        ce = self.critical_exposure(s).to(self.device)
        ce_tile = ce.repeat(N, 1)

        oe_tile = ce_tile * 2.51284  # Optimal exposure
        oe_mask = (cd_tile < oe_tile).long()

        freq_correction = torch.exp(-0.5 * cd_tile / ce_tile)
        freq_correction = torch.mul(freq_correction, oe_mask)
        if apply_tilt_cosine:
            angle_correction = torch.cos(self.tilt_angles[tilt_index] * np.pi / 180)
            ac_tile = torch.repeat_interleave(angle_correction, D * D).view(N, -1)
            freq_correction = torch.mul(freq_correction, ac_tile)

        return freq_correction.float()

    def optimal_exposure(self, freq):
        return 2.51284 * self.critical_exposure(freq)


class DataShuffler:
    def __init__(
        self, dataset: ImageDataset, batch_size, buffer_size, dtype=np.float32
    ):
        if not all(dataset.src.indices == np.arange(dataset.N)):
            raise NotImplementedError(
                "--ind is not supported for the data shuffler. "
                "The purpose of the shuffler is to load chunks contiguously during "
                "lazy loading on huge datasets, which doesn't work with --ind subsets. "
                "We recommend instead using --ind during preprocessing (e.g. with "
                "`cryodrgn downsample`) if you aim to use the shuffler or simply "
                "pass --lazy for on-the-fly data loading (potentially slower)."
            )

        self.dataset = dataset
        self.batch_size = batch_size
        self.buffer_size = buffer_size
        self.dtype = dtype
        assert self.buffer_size % self.batch_size == 0, (
            self.buffer_size,
            self.batch_size,
        )  # FIXME
        self.batch_capacity = self.buffer_size // self.batch_size
        assert self.buffer_size <= len(self.dataset), (
            self.buffer_size,
            len(self.dataset),
        )
        self.ntilts = getattr(dataset, "ntilts", 1)  # FIXME

    def __iter__(self):
        return _DataShufflerIterator(self)


class _DataShufflerIterator:
    def __init__(self, shuffler: DataShuffler):
        self.dataset = shuffler.dataset
        self.buffer_size = shuffler.buffer_size
        self.batch_size = shuffler.batch_size
        self.batch_capacity = shuffler.batch_capacity
        self.dtype = shuffler.dtype
        self.ntilts = shuffler.ntilts

        self.buffer = np.empty(
            (self.buffer_size, self.ntilts, self.dataset.D - 1, self.dataset.D - 1),
            dtype=self.dtype,
        )
        self.index_buffer = np.full((self.buffer_size,), -1, dtype=np.int64)
        self.tilt_index_buffer = np.full(
            (self.buffer_size, self.ntilts), -1, dtype=np.int64
        )
        self.num_batches = (
            len(self.dataset) // self.batch_size
        )  # FIXME off-by-one? Nah, lets leave the last batch behind
        self.chunk_order = torch.randperm(self.num_batches)
        self.count = 0
        self.flush_remaining = -1  # at the end of the epoch, got to flush the buffer
        # pre-fill
        logger.info("Pre-filling data shuffler buffer...")
        for i in range(self.batch_capacity):
            chunk, maybe_tilt_indices, chunk_indices = self._get_next_chunk()
            self.buffer[i * self.batch_size : (i + 1) * self.batch_size] = chunk
            self.index_buffer[
                i * self.batch_size : (i + 1) * self.batch_size
            ] = chunk_indices
            if maybe_tilt_indices is not None:
                self.tilt_index_buffer[
                    i * self.batch_size : (i + 1) * self.batch_size
                ] = maybe_tilt_indices
        logger.info(
            f"Filled buffer with {self.buffer_size} images ({self.batch_capacity} contiguous chunks)."
        )

    def _get_next_chunk(self) -> Tuple[np.ndarray, Optional[np.ndarray], np.ndarray]:
        chunk_idx = int(self.chunk_order[self.count])
        self.count += 1
        particles, maybe_tilt_indices = self.dataset.get_slice(
            chunk_idx * self.batch_size, (chunk_idx + 1) * self.batch_size
        )
        particle_indices = np.arange(
            chunk_idx * self.batch_size, (chunk_idx + 1) * self.batch_size
        )
        particles = particles.reshape(
            self.batch_size, self.ntilts, *particles.shape[1:]
        )
        if maybe_tilt_indices is not None:
            maybe_tilt_indices = maybe_tilt_indices.reshape(
                self.batch_size, self.ntilts
            )
        return particles, maybe_tilt_indices, particle_indices

    def __iter__(self):
        return self

    def __next__(self) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Returns a batch of images, and the indices of those images in the dataset.

        The buffer starts filled with `batch_capacity` random contiguous chunks.
        Each time a batch is requested, `batch_size` random images are selected from the buffer,
        and refilled with the next random contiguous chunk from disk.

        Once all the chunks have been fetched from disk, the buffer is randomly permuted and then
        flushed sequentially.
        """
        if self.count == self.num_batches and self.flush_remaining == -1:
            logger.info(
                "Finished fetching chunks. Flushing buffer for remaining batches..."
            )
            # since we're going to flush the buffer sequentially, we need to shuffle it first
            perm = np.random.permutation(self.buffer_size)
            self.buffer = self.buffer[perm]
            self.index_buffer = self.index_buffer[perm]
            self.flush_remaining = self.buffer_size

        if self.flush_remaining != -1:
            # we're in flush mode, just return chunks out of the buffer
            assert self.flush_remaining % self.batch_size == 0
            if self.flush_remaining == 0:
                raise StopIteration()
            particles = self.buffer[
                self.flush_remaining - self.batch_size : self.flush_remaining
            ]
            particle_indices = self.index_buffer[
                self.flush_remaining - self.batch_size : self.flush_remaining
            ]
            tilt_indices = self.tilt_index_buffer[
                self.flush_remaining - self.batch_size : self.flush_remaining
            ]
            self.flush_remaining -= self.batch_size
        else:
            indices = np.random.choice(
                self.buffer_size, size=self.batch_size, replace=False
            )
            particles = self.buffer[indices]
            particle_indices = self.index_buffer[indices]
            tilt_indices = self.tilt_index_buffer[indices]

            chunk, maybe_tilt_indices, chunk_indices = self._get_next_chunk()
            self.buffer[indices] = chunk
            self.index_buffer[indices] = chunk_indices
            if maybe_tilt_indices is not None:
                self.tilt_index_buffer[indices] = maybe_tilt_indices

        particles = torch.from_numpy(particles)
        particle_indices = torch.from_numpy(particle_indices)
        tilt_indices = torch.from_numpy(tilt_indices)

        # merge the batch and tilt dimension
        particles = particles.view(-1, *particles.shape[2:])
        tilt_indices = tilt_indices.view(-1, *tilt_indices.shape[2:])

        r_particles, f_particles = self.dataset._process(
            particles.to(self.dataset.device)
        )
        # print('ZZZ', particles.shape, tilt_indices.shape, particle_indices.shape)
        return {
            "y": f_particles,
            "y_real": r_particles,
            "tilt_index": tilt_indices,
            "index": particle_indices,
        }


def make_dataloader(
    data: ImageDataset,
    *,
    batch_size: int,
    num_workers: int = 0,
    shuffler_size: int = 0,
    shuffle: bool = True,
    seed: Optional[int] = None,
):
    if shuffler_size > 0 and shuffle:
        assert data.lazy, "Only enable a data shuffler for lazy loading"
        return DataShuffler(data, batch_size=batch_size, buffer_size=shuffler_size)
    else:
        # see https://github.com/zhonge/cryodrgn/pull/221#discussion_r1120711123
        # for discussion of why we use BatchSampler, etc.
        if shuffle:
            generator = None if seed is None else torch.Generator().manual_seed(seed)
            sampler = RandomSampler(data, generator=generator)
        else:
            sampler = SequentialSampler(data)

        return DataLoader(
            data,
            num_workers=num_workers,
            sampler=BatchSampler(sampler, batch_size=batch_size, drop_last=False),
            batch_size=None,
            multiprocessing_context="spawn" if num_workers > 0 else None,
        )
