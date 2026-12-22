"""Structured optional-arg groups for the dashboard command builder.

Mirrors ``add_argument_group`` titles and flags from:
``cryodrgn.commands.abinit``, ``train_vae``, ``train_nn``, ``train_dec``, and
``analyze*`` commands.
``--ctf`` and ``--datadir`` are rendered in the template (required row and
top-row dataset column), not listed here. Other required fields are template-only.

Each field takes what its option takes in the command's parser: its kind, its choices,
and its default (the choice pre-selected, or the placeholder shown). When a command's
arguments change, update this module and ``command_builder_cli_help`` together; the
dashboard tests compare the schema with the parsers.
"""

from __future__ import annotations

import copy
import os
import re
from typing import Any

from jinja2 import Environment
from markupsafe import Markup

from cryodrgn.dashboard.command_builder_cli_help import (
    COMMAND_KEYS,
    attach_help_to_groups,
    jinja_arg_display_name,
    load_cli_defaults_maps,
    load_cli_help_maps,
    load_command_module_docstrings,
    resolved_help_for_flag,
)

# Widget kinds:
#   text, number, select — value optional; omit from command if empty
#   flag_true — append cli[0] when checked
#   flag_false — append cli[0] when unchecked (default-on feature disabled)
#   no_amp — checked = omit (use AMP); unchecked = --no-amp
#   norm2 — two text fields id + "_a" and id + "_b" (values after the flag)
# A field whose command reads it only in tilt mode has ``enabled_by`` (see
# ``_TILT_MODE_FIELDS``): until that mode is on the page disables it and leaves it out.

Arg = dict[str, Any]

Group = dict[str, Any]

Schema = dict[str, list[Group]]

# The help texts and the defaults of each command's options, read from its source.
_cli_help = load_cli_help_maps()
_cli_defaults = load_cli_defaults_maps()


def default_outdir_for_command(cmd: str, workdir: str | None = None) -> str:
    """Default ``-o`` / ``--outdir``: ``001_<cmd>``, optionally under ``workdir``."""
    leaf = f"001_{cmd}"
    return os.path.join(workdir, leaf) if workdir else leaf


def arg_is_num_epochs(arg: object) -> bool:
    """True for ``-n`` / ``--num-epochs`` (total training epoch count).

    Short flags keep their case: ``-N`` is another option (e.g. a number of volumes).
    """
    if not isinstance(arg, dict):
        return False
    cli = arg.get("cli")
    if not isinstance(cli, (list, tuple)):
        return False
    flags = {str(flag) for flag in cli}
    return "-n" in flags or "--num-epochs" in {flag.lower() for flag in flags}


def arg_is_epoch_denominated(arg: object) -> bool:
    """True when a CLI flag name contains ``epoch`` (value is a count of epochs), but
    not ``per-epoch``: such a value counts something else, added at each epoch."""
    if arg_is_num_epochs(arg) or arg_is_image_count(arg):
        return False
    if not isinstance(arg, dict):
        return False
    cli = arg.get("cli")
    if not isinstance(cli, (list, tuple)):
        return False
    for flag in cli:
        s = str(flag).lower()
        if "epoch" in s and "per-epoch" not in s:
            return True
    return False


#: Options that count images without being a batch size.
_IMAGE_COUNT_FLAGS = frozenset({"--pose-only-phase"})


def arg_is_image_count(arg: object) -> bool:
    """True for an option that counts images seen in training, not a batch size."""
    if not isinstance(arg, dict):
        return False
    cli = arg.get("cli")
    if not isinstance(cli, (list, tuple)):
        return False
    return any(str(flag).lower() in _IMAGE_COUNT_FLAGS for flag in cli)


def arg_has_unit_suffix(arg: object) -> bool:
    """True when the form shows an ``epochs`` / ``images`` unit beside the value."""
    return (
        arg_is_num_epochs(arg)
        or arg_is_epoch_denominated(arg)
        or arg_is_batch_size_denominated(arg)
        or arg_is_image_count(arg)
    )


_SUPPRESS_DISPLAY_NAME_FLAGS = frozenset({"--max-threads"})


def arg_show_display_name(arg: object) -> bool:
    """Whether to show the short human label beside the CLI flag."""
    if not isinstance(arg, dict):
        return False
    cli = arg.get("cli")
    if isinstance(cli, (list, tuple)):
        flags = {str(flag).lower() for flag in cli}
        if flags & _SUPPRESS_DISPLAY_NAME_FLAGS:
            return False
        if "-b" in flags:
            return True
    return not arg_has_unit_suffix(arg)


def arg_is_batch_size_denominated(arg: object) -> bool:
    """True when any CLI flag is a batch-size argument (value is a count of images)."""
    if not isinstance(arg, dict):
        return False
    cli = arg.get("cli")
    if not isinstance(cli, (list, tuple)):
        return False
    for flag in cli:
        s = str(flag).lower()
        if "batch-size" in s or s == "-b":
            return True
    return False


def batch_size_arg_ids_for_command(cmd: str) -> list[str]:
    """Return form field ids for batch-size CLI args on ``cmd``."""
    ids: list[str] = []
    for g in COMMAND_BUILDER_SCHEMA.get(cmd, []):
        for a in g.get("args", []):
            if a.get("w") == "number" and arg_is_batch_size_denominated(a):
                ids.append(str(a["id"]))
    return ids


def _g(title: str, args: list[Arg], description: str = "") -> Group:
    return {"title": title, "args": args, "description": description}


# Short blurbs for GitHub Pages group cards
# (also used when ``description`` is omitted on a group).
COMMAND_BUILDER_GROUP_DESCRIPTIONS: dict[str, str] = {
    "Checkpoint & seed": "Restart from saved weights or poses; set RNG seed and verbosity.",
    "Dataset loading": "Particle subsets, datadir layout, lazy I/O, and RELION options.",
    "Logging": "Log frequency, checkpoint intervals, and timing diagnostics.",
    "Training parameters": "Epoch counts, batching, workers, and training schedule.",
    "Optimizers": "Learning rates, schedules, and optimizer hyperparameters.",
    "Masking": "Solvent mask generation, softness, and radial limits.",
    "Losses": "Reconstruction and regularization loss weights.",
    "Z / heterogeneity": "Latent dimensionality and continuous heterogeneity settings.",
    "Hypervolume": "Hypervolume decoder grid and related architecture options.",
    "Pretrain": "Warm-up and pretraining before full reconstruction.",
    "Pose search": "Ab initio pose search iterations and image subsampling.",
    "Normalization & analysis": "Input normalization and post-run analysis flags.",
    "I/O & logging": "Output layout, save cadence, and training logs.",
    "Tilt series parameters": "Tomography tilt geometry and per-tilt treatments.",
    "Pose SGD": "SGD steps for refining particle poses during training.",
    "Encoder Network": "VAE encoder depth, width, and activation choices.",
    "Decoder Network": "VAE decoder architecture and expressiveness.",
    "Network Architecture": "Layer sizes, activations, and backbone layout.",
    "Latent Variables": "Latent dimension, priors, and embedding behaviour.",
    "Backprojection parameters": "Batching, CTF weighting, half-maps, FSCs, and regularization.",
    "Tilt series options": "Tomography tilt geometry and dose per tilt.",
    "Run options": "Device, output paths, and skip flags for the analysis run.",
    "Volumes to generate": "Principal-component traversals, k-means samples, and per-axis density.",
    "Volume post-processing": "Apix, downsampling, filtering, cropping, and contrast for output MRCs.",
    "Extra arguments for volume generation": "Sketch size, Apix, downsampling, and volume-generation toggles.",
    "Extra arguments for mask generation": "Threshold, dilation, cosine edge, and custom mask for landscape volumes.",
    "Extra arguments for clustering": "Agglomerative linkage and cluster count for landscape grouping.",
    "Extra arguments for landscape visualization": "PCA and plot dimensionality for landscape figures.",
    "Volume generation arguments": "Training-volume count, downsampling, and skip flags for landscape_full.",
    "Volume mapping arguments": "Batch sizes, epochs, learning rate, and MLP architecture.",
    "Volume PC clustering arguments": "Neighbour count and Leiden resolution for volume PC clusters.",
}


def attach_group_descriptions(schema: Schema) -> None:
    """Fill ``description`` on each group for static command-builder cards."""
    for groups in schema.values():
        for g in groups:
            if not g.get("description"):
                g["description"] = COMMAND_BUILDER_GROUP_DESCRIPTIONS.get(
                    g["title"],
                    f"Optional flags for {g['title'].lower()}.",
                )


# Argument factories for common patterns
def _text(id: str, cli: list[str], placeholder: str | None = None) -> Arg:
    """Text widget argument with optional placeholder."""
    arg: Arg = {"id": id, "cli": cli, "w": "text"}
    if placeholder is not None:
        arg["placeholder"] = placeholder
    return arg


def _num(id: str, cli: list[str], placeholder: str | None = None) -> Arg:
    """Number widget argument with optional placeholder."""
    arg: Arg = {"id": id, "cli": cli, "w": "number"}
    if placeholder is not None:
        arg["placeholder"] = placeholder
    return arg


def _flag(id: str, cli: list[str]) -> Arg:
    """Flag_true widget argument."""
    return {"id": id, "cli": cli, "w": "flag_true"}


def _flag_false(id: str, cli: list[str]) -> Arg:
    """Flag_false widget argument."""
    return {"id": id, "cli": cli, "w": "flag_false"}


def _no_amp(id: str) -> Arg:
    """no_amp widget argument (checked = omit, unchecked = --no-amp)."""
    return {"id": id, "w": "no_amp"}


def _select(id: str, cli: list[str], choices: list[str], **extra: Any) -> Arg:
    """Select widget argument with choices and optional extra fields."""
    arg: Arg = {"id": id, "cli": cli, "w": "select", "choices": choices}
    arg.update(extra)
    return arg


ABINIT_GROUPS: list[Group] = [
    _g(
        "Checkpoint & seed",
        [
            _text("ab_load", ["--load"]),
            _text("ab_load_poses", ["--load-poses"]),
            _num("ab_seed", ["--seed"]),
            _flag("ab_verbose", ["-v"]),
        ],
    ),
    _g(
        "Dataset loading",
        [
            _text("ab_ind", ["--ind"]),
            _text("ab_tilt_ind", ["--tilt-ind"]),
            _flag("ab_relion31", ["--relion31"]),
            _flag("ab_uninvert", ["--uninvert-data"]),
            _flag("ab_lazy", ["--lazy"]),
            _num("ab_max_threads", ["--max-threads"], "16"),
        ],
    ),
    _g(
        "Logging",
        [
            _num("ab_log_interval", ["--log-interval"], "10000"),
            _num("ab_checkpoint", ["--checkpoint"], "5"),
            _flag("ab_verbose_time", ["--verbose-time"]),
        ],
    ),
    _g(
        "Training parameters",
        [
            _num("ab_n", ["-n", "--num-epochs"], "30"),
            _num("ab_epochs_pose_search", ["--epochs-pose-search"]),
            _num("ab_n_imgs_pose_search", ["--n-imgs-pose-search"]),
            _num("ab_epochs_sgd", ["--epochs-sgd"]),
            _num("ab_pose_only_phase", ["--pose-only-phase"], "0"),
            _flag_false("ab_shuffle", ["--no-shuffle"]),
            _num("ab_num_workers", ["--num-workers"], "2"),
            _num("ab_shuffler_size", ["--shuffler-size"], "32768"),
            _flag("ab_multigpu", ["--multigpu"]),
            _no_amp("ab_use_amp"),
            _num("ab_batch_size_hps", ["--batch-size-hps"], "16"),
            _num("ab_batch_size_known_poses", ["--batch-size-known-poses"], "64"),
            _num("ab_batch_size_sgd", ["--batch-size-sgd"], "128"),
        ],
    ),
    _g(
        "Optimizers",
        [
            _num("ab_lr", ["--lr"], "1e-4"),
            _num("ab_lr_pose_table", ["--lr-pose-table"], "1e-3"),
            _num("ab_lr_conf_table", ["--lr-conf-table"], "1e-2"),
            _num("ab_lr_conf_encoder", ["--lr-conf-encoder"], "1e-4"),
            _num("ab_wd", ["--wd"], "0"),
            _select(
                "ab_hypervolume_optimizer_type",
                ["--hypervolume-optimizer-type"],
                ["adam"],
            ),
            _select(
                "ab_pose_table_optimizer_type",
                ["--pose-table-optimizer-type"],
                ["adam", "lbfgs"],
            ),
            _select(
                "ab_conf_table_optimizer_type",
                ["--conf-table-optimizer-type"],
                ["adam", "lbfgs"],
            ),
            _select(
                "ab_conf_encoder_optimizer_type",
                ["--conf-encoder-optimizer-type"],
                ["adam"],
            ),
            _num("ab_lr_rot_table", ["--lr-rot-table"]),
            _num("ab_lr_trans_table", ["--lr-trans-table"]),
        ],
    ),
    _g(
        "Masking",
        [
            _select(
                "ab_output_mask", ["--output-mask"], ["circ", "frequency_marching"]
            ),
            _num("ab_add_one_frequency_every", ["--add-one-frequency-every"], "100000"),
            _num("ab_n_frequencies_per_epoch", ["--n-frequencies-per-epoch"], "10"),
            _num("ab_max_freq", ["--max-freq"]),
            _num("ab_window_radius_gt_real", ["--window-radius-gt-real"], "0.85"),
        ],
    ),
    _g(
        "Losses",
        [
            _num("ab_beta_conf", ["--beta-conf"], "0"),
            _num("ab_trans_l1_regularizer", ["--trans-l1-regularizer"], "0"),
            _num("ab_l2_smoothness_regularizer", ["--l2-smoothness-regularizer"], "0"),
        ],
    ),
    _g(
        "Z / heterogeneity",
        [
            _flag("ab_variational_het", ["--variational-het"]),
            _num("ab_std_z_init", ["--std-z-init"], "0.1"),
            _flag("ab_use_conf_encoder", ["--use-conf-encoder"]),
            _num("ab_depth_cnn", ["--depth-cnn"], "5"),
            _num("ab_channels_cnn", ["--channels-cnn"], "32"),
            _num("ab_kernel_size_cnn", ["--kernel-size-cnn"], "3"),
            _num("ab_resolution_encoder", ["--resolution-encoder"]),
        ],
    ),
    _g(
        "Hypervolume",
        [
            _flag("ab_explicit_volume", ["--explicit-volume"]),
            _num("ab_layers", ["--layers"], "3"),
            _num("ab_dim", ["--dim"], "256"),
            _select("ab_pe_type", ["--pe-type"], ["gaussian"]),
            _num("ab_pe_dim", ["--pe-dim"], "64"),
            _num("ab_feat_sigma", ["--feat-sigma"], "0.5"),
            _select("ab_hypervolume_domain", ["--hypervolume-domain"], ["hartley"]),
            _select(
                "ab_pe_type_conf",
                ["--pe-type-conf"],
                ["", "geom"],
                labels=["(default None)", "geom"],
            ),
            _text("ab_initial_conf", ["--initial-conf"]),
        ],
    ),
    _g("Pretrain", [_num("ab_n_imgs_pretrain", ["--n-imgs-pretrain"], "10000")]),
    _g(
        "Pose search",
        [
            _num("ab_l_start", ["--l-start"], "12"),
            _num("ab_l_end", ["--l-end"], "32"),
            _num("ab_niter", ["--niter"], "4"),
            _num("ab_t_extent", ["--t-extent"], "20.0"),
            _num("ab_t_ngrid", ["--t-ngrid"], "7"),
            _num("ab_t_xshift", ["--t-xshift"], "0.0"),
            _num("ab_t_yshift", ["--t-yshift"], "0.0"),
            _flag(
                "ab_no_trans_search_at_pose_search",
                ["--no-trans-search-at-pose-search"],
            ),
            _num("ab_nkeptposes", ["--nkeptposes"], "8"),
            _num("ab_base_healpy", ["--base-healpy"], "2"),
            _flag("ab_no_trans", ["--no-trans"]),
        ],
    ),
    _g(
        "Subtomogram averaging",
        [
            _flag("ab_subtomogram_averaging", ["--subtomogram-averaging"]),
            _num("ab_ntilts", ["--ntilts"], "11"),
            _num("ab_dose_per_tilt", ["-d", "--dose-per-tilt"]),
            _num("ab_angle_per_tilt", ["-a", "--angle-per-tilt"]),
            _select("ab_tilt_scheme", ["--tilt-scheme"], ["hagen", "paired"]),
            _num("ab_ntilts_pose_search", ["--ntilts-pose-search"]),
            _num("ab_tilt_axis_angle", ["--tilt-axis-angle"], "0"),
            _flag_false(
                "ab_dose_exposure_correction", ["--no-dose-exposure-correction"]
            ),
            _flag_false(
                "ab_dose_exposure_pose_search", ["--no-dose-exposure-pose-search"]
            ),
        ],
    ),
    _g(
        "Normalization & analysis",
        [
            {"id": "ab_norm", "cli": ["--norm"], "w": "norm2"},
            _flag_false("ab_no_analysis", ["--no-analysis"]),
        ],
    ),
]

TRAIN_VAE_GROUPS: list[Group] = [
    _g(
        "I/O & logging",
        [
            _text("vae_load", ["--load"]),
            _flag_false("vae_no_analysis", ["--no-analysis"]),
            _num("vae_checkpoint", ["--checkpoint"], "1"),
            _num("vae_log_interval", ["--log-interval"], "1000"),
            _flag("vae_verbose", ["-v"]),
            _num("vae_seed", ["--seed"]),
            _num("vae_shuffle_seed", ["--shuffle-seed"]),
        ],
    ),
    _g(
        "Dataset loading",
        [
            _text("vae_ind", ["--ind"]),
            _flag("vae_uninvert", ["--uninvert-data"]),
            _flag_false("vae_window", ["--no-window"]),
            _num("vae_window_r", ["--window-r"], "0.85"),
            _flag("vae_lazy", ["--lazy"]),
            _num("vae_shuffler_size", ["--shuffler-size"], "0"),
            _num("vae_num_workers", ["--num-workers"]),
            _num("vae_max_threads", ["--max-threads"], "16"),
        ],
    ),
    _g(
        "Tilt series parameters",
        [
            _num("vae_ntilts", ["--ntilts"], "10"),
            _flag("vae_random_tilts", ["--random-tilts"]),
            _num("vae_t_emb_dim", ["--t-emb-dim"], "64"),
            _num("vae_tlayers", ["--tlayers"], "3"),
            _num("vae_tdim", ["--tdim"], "1024"),
            _num("vae_dose_per_tilt", ["-d", "--dose-per-tilt"]),
            _num("vae_angle_per_tilt", ["-a", "--angle-per-tilt"], "3"),
            _select("vae_tilt_scheme", ["--tilt-scheme"], ["hagen", "paired"]),
        ],
    ),
    _g(
        "Training parameters",
        [
            _num("vae_n", ["-n", "--num-epochs"], "20"),
            _num("vae_b", ["-b", "--batch-size"], "16"),
            _num("vae_wd", ["--wd"], "0"),
            _num("vae_lr", ["--lr"], "1e-4"),
            _text("vae_beta", ["--beta"]),
            _num("vae_beta_control", ["--beta-control"]),
            {"id": "vae_norm", "cli": ["--norm"], "w": "norm2"},
            _no_amp("vae_use_amp"),
            _flag("vae_multigpu", ["--multigpu"]),
        ],
    ),
    _g(
        "Pose SGD",
        [
            _flag("vae_pose_sgd", ["--do-pose-sgd"]),
            _num("vae_pretrain", ["--pretrain"], "1"),
            _select("vae_emb_type", ["--emb-type"], ["s2s2", "quat"], default="quat"),
            _num("vae_pose_lr", ["--pose-lr"], "3e-4"),
        ],
    ),
    _g(
        "Encoder Network",
        [
            _num("vae_enc_layers", ["--enc-layers"], "3"),
            _num("vae_enc_dim", ["--enc-dim"], "1024"),
            _select(
                "vae_encode_mode",
                ["--encode-mode"],
                ["conv", "resid", "mlp", "tilt"],
                default="resid",
            ),
            _num("vae_enc_mask", ["--enc-mask"]),
            _flag("vae_use_real", ["--use-real"]),
        ],
    ),
    _g(
        "Decoder Network",
        [
            _num("vae_dec_layers", ["--dec-layers"], "3"),
            _num("vae_dec_dim", ["--dec-dim"], "1024"),
            _select(
                "vae_pe_type",
                ["--pe-type"],
                [
                    "geom_ft",
                    "geom_full",
                    "geom_lowf",
                    "geom_nohighf",
                    "linear_lowf",
                    "gaussian",
                    "none",
                ],
                default="gaussian",
            ),
            _num("vae_feat_sigma", ["--feat-sigma"], "0.5"),
            _num("vae_pe_dim", ["--pe-dim"]),
            _select(
                "vae_domain", ["--domain"], ["hartley", "fourier"], default="fourier"
            ),
            _select("vae_activation", ["--activation"], ["relu", "leaky_relu"]),
        ],
    ),
]

TRAIN_NN_GROUPS: list[Group] = [
    _g(
        "I/O & logging",
        [
            _text("nn_load", ["--load"]),
            _num("nn_checkpoint", ["--checkpoint"], "1"),
            _num("nn_log_interval", ["--log-interval"], "1000"),
            _flag("nn_verbose", ["-v"]),
            _num("nn_seed", ["--seed"]),
            _num("nn_shuffle_seed", ["--shuffle-seed"]),
        ],
    ),
    _g(
        "Dataset loading",
        [
            _flag("nn_uninvert", ["--uninvert-data"]),
            _flag_false("nn_window", ["--no-window"]),
            _num("nn_window_r", ["--window-r"], "0.85"),
            _text("nn_ind", ["--ind"]),
            _flag("nn_lazy", ["--lazy"]),
            _num("nn_shuffler_size", ["--shuffler-size"], "0"),
        ],
    ),
    _g(
        "Training parameters",
        [
            _num("nn_n", ["-n", "--num-epochs"], "20"),
            _num("nn_b", ["-b", "--batch-size"], "16"),
            _num("nn_wd", ["--wd"], "0"),
            _num("nn_lr", ["--lr"], "1e-4"),
            {"id": "nn_norm", "cli": ["--norm"], "w": "norm2"},
            _no_amp("nn_use_amp"),
            _flag("nn_multigpu", ["--multigpu"]),
        ],
    ),
    _g(
        "Pose SGD",
        [
            _flag("nn_pose_sgd", ["--do-pose-sgd"]),
            _num("nn_pretrain", ["--pretrain"], "5"),
            _select("nn_emb_type", ["--emb-type"], ["s2s2", "quat"], default="quat"),
            _num("nn_pose_lr", ["--pose-lr"], "1e-4"),
        ],
    ),
    _g(
        "Network Architecture",
        [
            _num("nn_layers", ["--layers"], "3"),
            _num("nn_dim", ["--dim"], "1024"),
            _num("nn_l_extent", ["--l-extent"], "0.5"),
            _select(
                "nn_pe_type",
                ["--pe-type"],
                [
                    "geom_ft",
                    "geom_full",
                    "geom_lowf",
                    "geom_nohighf",
                    "linear_lowf",
                    "gaussian",
                    "none",
                ],
                default="gaussian",
            ),
            _num("nn_pe_dim", ["--pe-dim"]),
            _select(
                "nn_domain", ["--domain"], ["hartley", "fourier"], default="fourier"
            ),
            _select("nn_activation", ["--activation"], ["relu", "leaky_relu"]),
            _num("nn_feat_sigma", ["--feat-sigma"], "0.5"),
        ],
    ),
]

TRAIN_DEC_GROUPS: list[Group] = [
    _g(
        "I/O & logging",
        [
            _text("dec_load", ["--load"]),
            _flag_false("dec_no_analysis", ["--no-analysis"]),
            _num("dec_checkpoint", ["--checkpoint"], "1"),
            _num("dec_log_interval", ["--log-interval"], "1000"),
            _flag("dec_verbose", ["-v"]),
            _num("dec_seed", ["--seed"]),
            _num("dec_shuffle_seed", ["--shuffle-seed"]),
        ],
    ),
    _g(
        "Latent Variables",
        [
            _text("dec_load_z", ["--load-z"]),
            _num("dec_z_lr", ["--z-lr"], "1e-4"),
            _num("dec_pretrain_z", ["--pretrain-z"], "0"),
        ],
    ),
    _g(
        "Dataset loading",
        [
            _flag("dec_uninvert", ["--uninvert-data"]),
            _flag_false("dec_window", ["--no-window"]),
            _num("dec_window_r", ["--window-r"], "0.85"),
            _text("dec_ind", ["--ind"]),
            _flag("dec_lazy", ["--lazy"]),
            _num("dec_shuffler_size", ["--shuffler-size"], "0"),
        ],
    ),
    _g(
        "Training parameters",
        [
            _num("dec_n", ["-n", "--num-epochs"], "20"),
            _num("dec_b", ["-b", "--batch-size"], "8"),
            _num("dec_wd", ["--wd"], "0"),
            _num("dec_lr", ["--lr"], "1e-4"),
            {"id": "dec_norm", "cli": ["--norm"], "w": "norm2"},
            _no_amp("dec_use_amp"),
            _flag("dec_multigpu", ["--multigpu"]),
        ],
    ),
    _g(
        "Pose SGD",
        [
            _flag("dec_pose_sgd", ["--do-pose-sgd"]),
            _num("dec_pretrain_pose", ["--pretrain-pose"], "5"),
            _select("dec_emb_type", ["--emb-type"], ["s2s2", "quat"], default="quat"),
            _num("dec_pose_lr", ["--pose-lr"], "1e-4"),
        ],
    ),
    _g(
        "Network Architecture",
        [
            _num("dec_layers", ["--layers"], "3"),
            _num("dec_dim", ["--dim"], "1024"),
            _num("dec_l_extent", ["--l-extent"], "0.5"),
            _select(
                "dec_pe_type",
                ["--pe-type"],
                [
                    "geom_ft",
                    "geom_full",
                    "geom_lowf",
                    "geom_nohighf",
                    "linear_lowf",
                    "gaussian",
                    "none",
                ],
                default="gaussian",
            ),
            _num("dec_pe_dim", ["--pe-dim"]),
            _select(
                "dec_domain", ["--domain"], ["hartley", "fourier"], default="fourier"
            ),
            _select("dec_activation", ["--activation"], ["relu", "leaky_relu"]),
            _num("dec_feat_sigma", ["--feat-sigma"], "0.5"),
        ],
    ),
]

BACKPROJECT_VOXEL_GROUPS: list[Group] = [
    _g(
        "Dataset loading",
        [
            _flag("bpv_uninvert", ["--uninvert-data"]),
            _flag("bpv_lazy", ["--lazy"]),
            _text("bpv_ind", ["--ind"]),
            _num("bpv_first", ["--first"]),
        ],
    ),
    _g(
        "Backprojection parameters",
        [
            _flag_false("bpv_half_maps", ["--no-half-maps"]),
            _flag_false("bpv_fsc_vals", ["--no-fsc-vals"]),
            _num("bpv_batch_size", ["-b", "--batch-size"], "1000"),
            _select(
                "bpv_ctf_alg",
                ["--ctf-alg"],
                ["flip", "mul"],
                default="mul",
                help="CTF algorithm: phase flip (flip) or multiply (mul).",
            ),
            _num("bpv_reg_weight", ["--reg-weight"], "1.0"),
            _flag("bpv_output_sumcount", ["--output-sumcount"]),
            _text("bpv_log_interval", ["--log-interval"], "5000"),
        ],
    ),
    _g(
        "Tilt series parameters",
        [
            _flag("bpv_tilt", ["--tilt"]),
            _num("bpv_ntilts", ["--ntilts"], "10"),
            _flag("bpv_force_ntilts", ["--force-ntilts"]),
            _num("bpv_dose_per_tilt", ["-d", "--dose-per-tilt"]),
            _num("bpv_angle_per_tilt", ["-a", "--angle-per-tilt"], "3"),
            _select("bpv_tilt_scheme", ["--tilt-scheme"], ["hagen", "paired"]),
        ],
    ),
]


def _remap_group_ids(
    groups: list[Group], from_prefix: str, to_prefix: str
) -> list[Group]:
    out: list[Group] = []
    for g in groups:
        ng = copy.deepcopy(g)
        for a in ng["args"]:
            aid = a.get("id", "")
            if aid.startswith(from_prefix):
                a["id"] = to_prefix + aid[len(from_prefix) :]
        out.append(ng)
    return out


def _arg_in_help_map(a: Arg, help_map: dict[str, str]) -> bool:
    w = a.get("w")
    if w == "no_amp":
        return "--no-amp" in help_map
    cli = a.get("cli") or []
    return bool(cli) and any(c in help_map for c in cli)


def _filter_groups_to_help_map(
    groups: list[Group], help_map: dict[str, str]
) -> list[Group]:
    filtered: list[Group] = []
    for g in groups:
        args = [a for a in g["args"] if _arg_in_help_map(a, help_map)]
        if args:
            filtered.append({**g, "args": args})
    return filtered


def _set_in_groups(groups: list[Group], changes: dict[str, dict[str, Any]]) -> None:
    """Change fields, by id, where an old command's parser differs from the command its
    groups are copied from (its default epochs, widths and domain)."""
    for g in groups:
        for a in g["args"]:
            a.update(changes.get(a["id"], {}))


def _build_abinit_het_old_groups() -> list[Group]:
    """Schema for deprecated ``abinit_het_old`` (VAE + hierarchical pose search)."""
    groups = _remap_group_ids(TRAIN_VAE_GROUPS, "vae_", "ahet_")
    groups = [g for g in groups if g["title"] != "Pose SGD"]
    pose_search = _g(
        "Pose Search parameters",
        [
            _num("ahet_l_start", ["--l-start"], "12"),
            _num("ahet_l_end", ["--l-end"], "32"),
            _num("ahet_niter", ["--niter"], "4"),
            _num("ahet_t_extent", ["--t-extent"], "10"),
            _num("ahet_t_ngrid", ["--t-ngrid"], "7"),
            _num("ahet_t_xshift", ["--t-xshift"], "0"),
            _num("ahet_t_yshift", ["--t-yshift"], "0"),
            _num("ahet_pretrain_ps", ["--pretrain"], "10000"),
            _num("ahet_ps_freq", ["--ps-freq"], "5"),
            _num("ahet_nkeptposes", ["--nkeptposes"], "8"),
            _num("ahet_base_healpy", ["--base-healpy"], "2"),
            _num("ahet_pose_model_update_freq", ["--pose-model-update-freq"]),
        ],
    )
    for i, g in enumerate(groups):
        if g["title"] == "Tilt series parameters":
            g["title"] = "Tilt series"
            g["args"].extend(
                [
                    _flag("ahet_enc_only", ["--enc-only"]),
                    _text("ahet_tilt", ["--tilt"]),
                    _num("ahet_tilt_deg", ["--tilt-deg"], "45"),
                ]
            )
        elif g["title"] == "I/O & logging":
            g["args"].insert(1, _text("ahet_load_poses", ["--load-poses"]))
        elif g["title"] == "Training parameters":
            g["args"].extend(
                [
                    _num("ahet_equivariance", ["--equivariance"]),
                    _num("ahet_eq_start_it", ["--eq-start-it"], "100000"),
                    _num("ahet_eq_end_it", ["--eq-end-it"], "200000"),
                    _num("ahet_l_ramp_epochs", ["--l-ramp-epochs"], "0"),
                    _num("ahet_l_ramp_model", ["--l-ramp-model"], "0"),
                    _num("ahet_reset_model_every", ["--reset-model-every"]),
                    _num("ahet_reset_optim_every", ["--reset-optim-every"]),
                    _num(
                        "ahet_reset_optim_after_pretrain",
                        ["--reset-optim-after-pretrain"],
                    ),
                ]
            )
            groups.insert(i + 1, pose_search)
            break
    _set_in_groups(
        groups,
        {
            "ahet_n": {"placeholder": "30"},
            "ahet_enc_dim": {"placeholder": "256"},
            "ahet_dec_dim": {"placeholder": "256"},
            "ahet_domain": {"default": "hartley"},
        },
    )

    return _filter_groups_to_help_map(groups, _cli_help.get("abinit_het_old", {}))


def _build_abinit_homo_old_groups() -> list[Group]:
    """Schema for deprecated ``cryodrgn abinit_homo_old`` (homo NN + pose search)."""
    groups = _remap_group_ids(TRAIN_NN_GROUPS, "nn_", "ahom_")
    groups = [g for g in groups if g["title"] != "Pose SGD"]
    tilt = _g(
        "Tilt series",
        [
            _text("ahom_tilt", ["--tilt"]),
            _num("ahom_tilt_deg", ["--tilt-deg"], "45"),
        ],
    )
    pose_search = _g(
        "Pose search parameters",
        [
            _num("ahom_l_start", ["--l-start"], "12"),
            _num("ahom_l_end", ["--l-end"], "32"),
            _num("ahom_niter", ["--niter"], "4"),
            _num("ahom_l_ramp_epochs", ["--l-ramp-epochs"], "25"),
            _flag("ahom_probabilistic", ["--probabilistic"]),
            _num("ahom_nkeptposes", ["--nkeptposes"], "8"),
            _num("ahom_base_healpy", ["--base-healpy"], "2"),
            _num("ahom_pose_model_update_freq", ["--pose-model-update-freq"]),
        ],
    )
    homo_train_extra: list[Arg] = [
        _num("ahom_t_extent", ["--t-extent"], "10"),
        _num("ahom_t_ngrid", ["--t-ngrid"], "7"),
        _num("ahom_t_xshift", ["--t-xshift"], "0"),
        _num("ahom_t_yshift", ["--t-yshift"], "0"),
        _flag("ahom_no_trans", ["--no-trans"]),
        _num("ahom_pretrain_train", ["--pretrain"], "10000"),
        _num("ahom_ps_freq", ["--ps-freq"], "5"),
    ]
    homo_resets: list[Arg] = [
        _num("ahom_reset_model_every", ["--reset-model-every"]),
        _num("ahom_reset_optim_every", ["--reset-optim-every"]),
        _num("ahom_reset_optim_after_pretrain", ["--reset-optim-after-pretrain"]),
    ]
    for i, g in enumerate(groups):
        if g["title"] == "I/O & logging":
            g["args"].insert(1, _text("ahom_load_poses", ["--load-poses"]))
        elif g["title"] == "Dataset loading":
            groups.insert(i + 1, tilt)
        elif g["title"] == "Training parameters":
            g["args"] = homo_train_extra + g["args"] + homo_resets
            groups.insert(i + 1, pose_search)
            break
    _set_in_groups(
        groups,
        {
            "ahom_n": {"placeholder": "30"},
            "ahom_dim": {"placeholder": "256"},
            "ahom_domain": {"default": "hartley"},
        },
    )

    return _filter_groups_to_help_map(groups, _cli_help.get("abinit_homo_old", {}))


ABINIT_HET_OLD_GROUPS: list[Group] = _build_abinit_het_old_groups()
ABINIT_HOMO_OLD_GROUPS: list[Group] = _build_abinit_homo_old_groups()

ANALYZE_GROUPS: list[Group] = [
    _g(
        "Run options",
        [
            _num("ana_device", ["--device"]),
            _flag("ana_skip_vol", ["--skip-vol"]),
            _flag("ana_skip_umap", ["--skip-umap"]),
        ],
    ),
    _g(
        "Volumes to generate",
        [
            _num("ana_pc", ["--pc"], "2"),
            _num("ana_n_per_pc", ["--n-per-pc"], "10"),
            _num("ana_ksample", ["--ksample"], "20"),
        ],
    ),
    _g(
        "Volume post-processing",
        [
            _num("ana_apix", ["--Apix"]),
            _flag("ana_flip", ["--flip"]),
            _flag("ana_invert", ["--invert"]),
            _num("ana_downsample", ["-d", "--downsample"]),
            _num("ana_low_pass", ["--low-pass"]),
            _num("ana_crop", ["--crop"]),
            _num("ana_vol_start_index", ["--vol-start-index"], "1"),
        ],
    ),
]

ANALYZE_LANDSCAPE_GROUPS: list[Group] = [
    _g(
        "Run options",
        [
            _num("alsc_device", ["--device"]),
            _flag("alsc_multigpu", ["--multigpu"]),
            _flag("alsc_skip_umap", ["--skip-umap"]),
            _text("alsc_vol_ind", ["--vol-ind"]),
        ],
    ),
    _g(
        "Extra arguments for volume generation",
        [
            _num("alsc_sketch_size", ["-N", "--sketch-size"], "1000"),
            _num("alsc_apix", ["--Apix"], "1"),
            _flag("alsc_flip", ["--flip"]),
            _num("alsc_downsample", ["-d", "--downsample"], "128"),
            _flag("alsc_skip_vol", ["--skip-vol"]),
            _num("alsc_vol_start_index", ["--vol-start-index"], "1"),
        ],
    ),
    _g(
        "Extra arguments for mask generation",
        [
            _num("alsc_thresh", ["--thresh"]),
            _num("alsc_dilate", ["--dilate"], "5"),
            _num("alsc_cosine_edge", ["--cosine-edge"], "0"),
            _text("alsc_mask", ["--mask"]),
        ],
    ),
    _g(
        "Extra arguments for clustering",
        [
            _text("alsc_linkage", ["--linkage"], "average"),
            _num("alsc_n_clusters", ["-M"], "10"),
        ],
    ),
    _g(
        "Extra arguments for landscape visualization",
        [
            _num("alsc_pc_dim", ["--pc-dim"], "20"),
            _num("alsc_plot_dim", ["--plot-dim"], "5"),
        ],
    ),
]

ANALYZE_LANDSCAPE_FULL_GROUPS: list[Group] = [
    _g(
        "Run options",
        [
            _num("alfull_device", ["--device"]),
            _text("alfull_landscape_dir", ["--landscape-dir"]),
            _num("alfull_seed", ["--seed"], "0"),
        ],
    ),
    _g(
        "Volume generation arguments",
        [
            _num("alfull_training_volumes", ["-N", "--training-volumes"], "10000"),
            _flag("alfull_flip", ["--flip"]),
            _num("alfull_downsample", ["-d", "--downsample"], "128"),
            _flag("alfull_skip_vol", ["--skip-vol"]),
        ],
    ),
    _g(
        "Volume mapping arguments",
        [
            _num("alfull_batch_size", ["--batch-size"], "64"),
            _num("alfull_test_batch_size", ["--test-batch-size"], "1000"),
            _num("alfull_epochs", ["--epochs"], "200"),
            _num("alfull_lr", ["--lr"], "1e-4"),
            _num("alfull_dim", ["--dim"], "512"),
            _num("alfull_layers", ["--layers"], "3"),
        ],
    ),
    _g(
        "Volume PC clustering arguments",
        [
            _num("alfull_num_neighbors", ["--num-neighbors"], "50"),
            _num("alfull_resolution", ["--resolution"], "1.5"),
        ],
    ),
]

# Primary manuscript per reconstruction command (GitHub Pages nav link).
COMMAND_BUILDER_MANUSCRIPT_URLS: dict[str, str] = {
    "abinit": "https://www.nature.com/articles/s41592-025-02720-4",
    "train_dec": "https://www.nature.com/articles/s41592-025-02720-4",
    "train_vae": "https://www.nature.com/articles/s41592-020-01049-4",
    "train_nn": "https://www.nature.com/articles/s41592-020-01049-4",
    "abinit_het_old": (
        "https://openaccess.thecvf.com/content/ICCV2021/papers/"
        "Zhong_CryoDRGN2_Ab_Initio_Neural_Reconstruction_of_3D_Protein_Structures_From_"
        "ICCV_2021_paper.pdf"
    ),
    "abinit_homo_old": (
        "https://openaccess.thecvf.com/content/ICCV2021/papers/"
        "Zhong_CryoDRGN2_Ab_Initio_Neural_Reconstruction_of_3D_Protein_Structures_From_"
        "ICCV_2021_paper.pdf"
    ),
}

# Two-line nav label under the manuscript icon (GitHub Pages command builder).
COMMAND_BUILDER_MANUSCRIPT_LABELS: dict[str, str] = {
    "train_nn": "cryoDRGN1\nmanuscript",
    "train_vae": "cryoDRGN1\nmanuscript",
    "abinit_het_old": "cryoDRGN2\nmanuscript",
    "abinit_homo_old": "cryoDRGN2\nmanuscript",
    "abinit": "cryoDRGN-AI\nmanuscript",
    "train_dec": "cryoDRGN-AI\nmanuscript",
}

COMMAND_BUILDER_COMMAND_KEYS: tuple[str, ...] = COMMAND_KEYS

COMMAND_BUILDER_SCHEMA: Schema = {
    "abinit": ABINIT_GROUPS,
    "abinit_het_old": ABINIT_HET_OLD_GROUPS,
    "abinit_homo_old": ABINIT_HOMO_OLD_GROUPS,
    "train_vae": TRAIN_VAE_GROUPS,
    "train_nn": TRAIN_NN_GROUPS,
    "train_dec": TRAIN_DEC_GROUPS,
    "backproject_voxel": BACKPROJECT_VOXEL_GROUPS,
    "analyze": ANALYZE_GROUPS,
    "analyze_landscape": ANALYZE_LANDSCAPE_GROUPS,
    "analyze_landscape_full": ANALYZE_LANDSCAPE_FULL_GROUPS,
}

COMMAND_BUILDER_BATCH_SIZE_ARG_IDS: dict[str, list[str]] = {
    cmd: batch_size_arg_ids_for_command(cmd) for cmd in COMMAND_BUILDER_COMMAND_KEYS
}


def _attach_help(cmd: str, groups: list[Group]) -> None:
    attach_help_to_groups(
        _cli_help.get(cmd, {}),
        groups,
        defaults_map=_cli_defaults.get(cmd, {}),
    )


for _cmd, _groups in COMMAND_BUILDER_SCHEMA.items():
    _attach_help(_cmd, _groups)

attach_group_descriptions(COMMAND_BUILDER_SCHEMA)

#: The fields each command reads only in tilt mode (its code ignores them, or refuses
#: them, otherwise), by what turns that mode on: the field of the switch and, for a
#: choice, the value that does; a box does when ticked and a text field when filled in.
#: The old commands' tilt pairs come with ``--tilt``, which abinit_het_old takes only
#: with ``--encode-mode tilt``. ``abinit --tilt-ind`` is not here: a tilt-series star
#: file takes it in either mode.
_TILT_MODE_FIELDS: dict[tuple[str, str], tuple[str, ...]] = {
    ("ab_subtomogram_averaging", ""): (
        "ab_ntilts",
        "ab_dose_per_tilt",
        "ab_angle_per_tilt",
        "ab_tilt_scheme",
        "ab_ntilts_pose_search",
        "ab_tilt_axis_angle",
        "ab_dose_exposure_correction",
        "ab_dose_exposure_pose_search",
    ),
    ("vae_encode_mode", "tilt"): (
        "vae_ntilts",
        "vae_random_tilts",
        "vae_t_emb_dim",
        "vae_tlayers",
        "vae_tdim",
        "vae_dose_per_tilt",
        "vae_angle_per_tilt",
        "vae_tilt_scheme",
    ),
    ("bpv_tilt", ""): (
        "bpv_ntilts",
        "bpv_force_ntilts",
        "bpv_dose_per_tilt",
        "bpv_angle_per_tilt",
        "bpv_tilt_scheme",
    ),
    ("ahet_encode_mode", "tilt"): ("ahet_tilt",),
    ("ahet_tilt", ""): ("ahet_enc_only", "ahet_tilt_deg"),
    ("ahom_tilt", ""): ("ahom_tilt_deg",),
}


def attach_tilt_modes(schema: Schema) -> None:
    """Give each field of ``_TILT_MODE_FIELDS`` its ``enabled_by``: ``{"id": ...}`` and,
    for a choice, ``"value"``; and each group holding such fields a ``mode_note`` that
    says what they need, naming the group of a switch kept elsewhere (HTML, its
    options set as code)."""
    mode_of = {
        field_id: mode
        for mode, field_ids in _TILT_MODE_FIELDS.items()
        for field_id in field_ids
    }
    code = Markup("<code>{}</code>").format  # options are set as code on the page
    for groups in schema.values():
        group_of = {a["id"]: g for g in groups for a in g["args"]}
        arg_of = {a["id"]: a for g in groups for a in g["args"]}
        for g in groups:
            waiting: dict[tuple[str, str], list[str]] = {}
            for a in g["args"]:
                if a["id"] in mode_of:
                    switch, value = mode_of[a["id"]]
                    a["enabled_by"] = {
                        "id": switch,
                        **({"value": value} if value else {}),
                    }
                    waiting.setdefault((switch, value), []).append(a["cli"][0])
            notes = []
            for (switch, value), options in waiting.items():
                needs = code(f"{arg_of[switch]['cli'][0]} {value}".strip())
                elsewhere = group_of[switch] is not g
                if elsewhere:
                    needs += f" ({group_of[switch]['title']})"
                if len(options) == 1:
                    notes.append(Markup("{} needs {}.").format(code(options[0]), needs))
                elif len(options) == len(g["args"]) - (not elsewhere):
                    which = "These" if elsewhere else "The other"
                    notes.append(Markup("{} options need {}.").format(which, needs))
                else:
                    listed = Markup(", ").join(map(code, options[:-1]))
                    listed += Markup(" and ") + code(options[-1])
                    notes.append(Markup("{} need {}.").format(listed, needs))
            if notes:
                g["mode_note"] = Markup(" ").join(notes)


attach_tilt_modes(COMMAND_BUILDER_SCHEMA)


def _required_field_titles(
    hm: dict[str, str],
    dm: dict[str, Any],
    pairs: dict[str, str | tuple[str, ...]],
) -> dict[str, str]:
    out: dict[str, str] = {}
    for elid, keys in pairs.items():
        seq: tuple[str, ...] = (keys,) if isinstance(keys, str) else keys
        for k in seq:
            t = resolved_help_for_flag(hm, dm, k)
            if t:
                out[elid] = t
                break
    return out


# The fields that the template draws for each command itself (its required row and
# its dataset column), titled with the help of an option: the prefix of their ids, and
# for each id's suffix its option, or the options whose first help is taken. The seven
# commands that read particles have the same three dataset fields.
_OUT = ("-o", "--outdir")
_DATASET = {"ctf": "--ctf", "datadir": "--datadir", "ind": "--ind"}
_REQUIRED_FIELDS: dict[str, tuple[str, dict[str, str | tuple[str, ...]]]] = {
    "abinit": (
        "ab",
        {"particles": "particles", "out": _OUT, "zdim": "--zdim", **_DATASET},
    ),
    "abinit_het_old": (
        "ahet",
        {"particles": "particles", "out": _OUT, "zdim": "--zdim", **_DATASET},
    ),
    "abinit_homo_old": ("ahom", {"particles": "particles", "out": _OUT, **_DATASET}),
    "train_vae": (
        "vae",
        {
            "particles": "particles",
            "out": _OUT,
            "poses": "--poses",
            "zdim": "--zdim",
            **_DATASET,
        },
    ),
    "train_nn": (
        "nn",
        {"particles": "particles", "out": _OUT, "poses": "--poses", **_DATASET},
    ),
    "train_dec": (
        "dec",
        {
            "particles": "particles",
            "out": _OUT,
            "poses": "--poses",
            "zdim": "--zdim",
            **_DATASET,
        },
    ),
    "backproject_voxel": (
        "bpv",
        {"particles": "particles", "out": _OUT, "poses": "--poses", **_DATASET},
    ),
    "analyze": ("ana", {"workdir": "workdir", "epoch": "epoch", "out": _OUT}),
    "analyze_landscape": (
        "alsc",
        {"workdir": "workdir", "epoch": "epoch", "out": _OUT},
    ),
    "analyze_landscape_full": (
        "alfull",
        {
            "workdir": "workdir",
            "epoch": "epoch",
            "out": _OUT,
            "landscape_dir": "--landscape-dir",
        },
    ),
}


def _build_required_field_titles() -> dict[str, str]:
    titles: dict[str, str] = {}
    for cmd, (prefix, fields) in _REQUIRED_FIELDS.items():
        titles.update(
            _required_field_titles(
                _cli_help.get(cmd, {}),
                _cli_defaults.get(cmd, {}),
                {f"{prefix}_{suffix}": flags for suffix, flags in fields.items()},
            )
        )

    return titles


COMMAND_BUILDER_REQUIRED_FIELD_TITLES: dict[str, str] = _build_required_field_titles()

# The commands whose output folder the command builder fills in (``default_outdir_*``).
_OUTDIR_COMMANDS = (
    "abinit",
    "abinit_het_old",
    "abinit_homo_old",
    "train_vae",
    "train_nn",
    "train_dec",
    "backproject_voxel",
)


def command_builder_defaults(workdir: str | None = None) -> dict[str, object]:
    """What ``command_builder.html`` shows with no run to take its fields from: the
    fields empty, and the commands' output folders under ``workdir`` when given; with
    the schema, the titles of the required fields and the commands' descriptions.
    """
    return {
        "default_cmd_type": "abinit",
        "default_particles": "",
        "default_ctf": "",
        "default_workdir": "",
        "default_epoch": "",
        "default_zdim": 8,
        **{
            f"default_outdir_{cmd}": default_outdir_for_command(cmd, workdir)
            for cmd in _OUTDIR_COMMANDS
        },
        "default_poses": "",
        "command_builder_schema": COMMAND_BUILDER_SCHEMA,
        "command_builder_required_field_titles": COMMAND_BUILDER_REQUIRED_FIELD_TITLES,
        "command_builder_command_docs": load_command_module_docstrings(),
    }


def cryodrgn_version_context(version: str | None = None) -> dict[str, str]:
    """The cryoDRGN version the nav shows (the full string in its tooltip): ``version``
    when given (the static page's ``CRYODRGN_VERSION``), else the installed package's.
    """
    ver = (version or "").strip()
    if not ver:
        try:
            from cryodrgn import __version__ as ver  # type: ignore[attr-defined]
        except Exception:
            ver = "unknown"

    ver = str(ver).strip() or "unknown"
    short = ver.split("+", 1)[0].strip() if "+" in ver else ver

    return {"cryodrgn_version": ver, "cryodrgn_version_short": short}


def nav_interface_title(text: object) -> str:
    """Format the nav brand’s interface line (``dashboard · <title>``).

    Lowercase the whole label, then normalise word-bounded ``3d`` / ``3-d`` to
    ``3D`` so dimension wording stays readable while the rest stays quiet.
    """
    s = "" if text is None else str(text).strip()
    if not s:
        return ""

    out = s.lower()
    out = re.sub(r"\b3-d\b", "3d", out)
    out = re.sub(r"\b3d\b", "3D", out)

    return out


def register_template_filters(env: Environment) -> None:
    """Give ``env`` the filters of the dashboard's templates, which the static
    command-builder page renders too: the nav's page title, and those of the command
    builder's fields.
    """
    env.filters.update(
        nav_interface_title=nav_interface_title,
        arg_is_epoch_denominated=arg_is_epoch_denominated,
        arg_is_batch_size_denominated=arg_is_batch_size_denominated,
        arg_is_num_epochs=arg_is_num_epochs,
        arg_is_image_count=arg_is_image_count,
        arg_display_name=jinja_arg_display_name,
        arg_show_display_name=arg_show_display_name,
    )
