"""The options ``cryodrgn analyze`` made a run's volumes with, which the dashboard's
decodes follow, so that a decoded volume comes out as analyze's own would: the same
pixel size, box and origin in its header, and the same processing of its values.

analyze hands these options to ``cryodrgn eval_vol`` (``analysis.gen_volumes``) and
keeps no record of them, but the volumes it wrote carry them all:

- the pixel size in their header (``--Apix``, or the CTF's, scaled to the training box);
- the box (``-d``) and a crop (``--crop``), which also moves the origin;
- a flip of handedness, an inversion of contrast and a low-pass filter in their values,
  which a decode of the same point (from the folder's ``z_values.txt``) reproduces.

A run of which analyze wrote no volume is decoded as analyze decodes when it is given no
option: at the CTF's pixel size scaled to the training box, or 1 Å, and nothing else.
"""

from __future__ import annotations

import argparse
import logging
import os
import re
from dataclasses import dataclass
from typing import Callable, Sequence

import numpy as np

logger = logging.getLogger(__name__)

# A decode reproduces a volume of analyze's when the two differ by less than this, as a
# root mean square relative to the volume's own (decodes of one point on two devices
# differ by about 1e-6; any other option of eval_vol's changes a volume by far more).
REPRODUCED_RTOL = 1e-3


@dataclass(frozen=True)
class VolumeOptions:
    """The options of ``cryodrgn eval_vol`` that shape a volume and its header, as
    ``analysis.gen_volumes`` takes them (``gen_volumes_kwargs``).
    """

    apix: float = 1.0
    flip: bool = False
    invert: bool = False
    downsample: int | None = None
    low_pass: float | None = None
    crop: int | None = None

    def gen_volumes_kwargs(self) -> dict:
        return dict(
            Apix=self.apix,
            flip=self.flip,
            downsample=self.downsample,
            invert=self.invert,
            low_pass=self.low_pass,
            crop=self.crop,
        )

    def eval_vol_args(self) -> list[str]:
        """The options as ``cryodrgn eval_vol`` takes them, exactly as analyze hands
        them on (``analysis.gen_volumes``): each number in full, where ``describe``
        rounds them.
        """
        args = ["--Apix", f"{self.apix}"]

        if self.flip:
            args.append("--flip")

        if self.downsample is not None:
            args += ["-d", f"{self.downsample}"]

        if self.invert:
            args.append("--invert")

        if self.low_pass is not None:
            args += ["--low-pass", f"{self.low_pass}"]

        if self.crop is not None:
            args += ["--crop", f"{self.crop}"]

        return args

    def describe(self) -> str:
        """The options as analyze's command line gives them ("--Apix 0.469 --flip")."""
        words = [f"--Apix {self.apix:g}"]

        if self.downsample:
            words.append(f"-d {self.downsample}")

        if self.flip:
            words.append("--flip")

        if self.invert:
            words.append("--invert")

        if self.low_pass:
            words.append(f"--low-pass {self.low_pass:.4g}")

        if self.crop:
            words.append(f"--crop {self.crop}")

        return " ".join(words)


def ctf_parameters_file(
    workdir: str, train_configs: dict, start_folder: str | None = None
) -> str | None:
    """The file of CTF parameters that the run's configuration names, as
    ``analyze_default_apix`` reads it: a relative path is looked for from
    ``start_folder``, the folder the dashboard was started in (``configured_path``),
    then from the current folder, then from the run's folder. None when it names none.
    """
    ctf = ((train_configs or {}).get("dataset_args") or {}).get("ctf")

    if not ctf:
        return None

    from cryodrgn.dashboard.data import configured_path

    found = configured_path(ctf, start_folder)

    if os.path.isabs(found) or os.path.exists(found):
        return found

    return os.path.join(workdir, ctf)


def analyze_default_apix(
    workdir: str, train_configs: dict, start_folder: str | None = None
) -> float:
    """The pixel size analyze gives its volumes when it is not given one: that of the
    CTF parameters (one for all particles) scaled from their box to the training box,
    rounded as analyze rounds it; else 1 Å. A relative path of the CTF parameters is
    looked for from ``start_folder``, the folder the dashboard was started in
    (``configured_path``), then from the current folder, then from the run's folder.
    """
    try:
        ctf = (train_configs.get("dataset_args") or {}).get("ctf")
        box = int(train_configs["lattice_args"]["D"]) - 1
    except (AttributeError, KeyError, TypeError, ValueError):
        return 1.0

    if not ctf or box < 1:
        return 1.0

    from cryodrgn import utils

    path = ctf_parameters_file(workdir, train_configs, start_folder)
    try:
        params = np.asarray(utils.load_pkl(path))
        apixs = set(params[:, 1].tolist())
        size = float(params[0, 0])
    except Exception:
        return 1.0

    if len(apixs) != 1:
        return 1.0

    return round(float(next(iter(apixs))) * size / box, 6)


def _numbered(names: Sequence[str], pattern: str) -> list[str]:
    found = [(int(m.group(1)), n) for n in names if (m := re.fullmatch(pattern, n))]

    return [n for _, n in sorted(found)]


def analyze_volume_probe(
    analyze_dir: str, first: Sequence[str] = ()
) -> tuple[str, np.ndarray] | None:
    """A volume analyze wrote and the point it decoded it at: the first file there of a
    folder of analyze's volumes (``vol_*.mrc`` beside ``z_values.txt``, one file per
    line; a link to a file that is gone is passed over), looked for in the folders of
    ``first``, then in those of the principal components and of the other k-means
    clusterings.
    """
    try:
        names = os.listdir(analyze_dir)
    except OSError:
        names = []
    folders = list(first)
    folders += [os.path.join(analyze_dir, n) for n in _numbered(names, r"pc(\d+)")]
    folders += [os.path.join(analyze_dir, n) for n in _numbered(names, r"kmeans(\d+)")]
    seen = set()
    for folder in folders:
        if folder in seen:
            continue

        seen.add(folder)
        try:
            files = _numbered(os.listdir(folder), r"vol_(\d+)\.mrc")
            z_values = np.loadtxt(os.path.join(folder, "z_values.txt"), ndmin=2)
        except (OSError, ValueError):
            continue

        if files and len(files) == len(z_values):
            for name, z in zip(files, z_values):
                path = os.path.join(folder, name)

                if os.path.isfile(path):  # not a link to a file that is gone
                    return path, np.asarray(z, np.float64)

    return None


def box_options(
    nx: int, x_origin: float, apix: float, full_box: int
) -> tuple[int | None, int | None] | None:
    """The ``-d`` and ``--crop`` that made a volume of ``nx`` voxels a side with this
    origin, of a decoder whose box is ``full_box``: eval_vol moves the origin of a
    cropped volume by the voxels cut off at each side (``eval_vol.reset_origin``).
    ``None`` for a volume eval_vol does not make of this decoder.
    """
    cut = int(round(x_origin / apix)) if apix > 0 else 0
    before_crop = nx + 2 * cut
    downsample = before_crop if before_crop < full_box else None
    crop = nx if cut > 0 else None

    if cut < 0 or before_crop > full_box or (downsample or 0) % 2 or (crop or 0) % 2:
        return None

    return downsample, crop


def header_options(mrc_path: str, *, full_box: int | None) -> VolumeOptions:
    """The options that a volume of analyze's header shows, read without a decode: its
    pixel size, and its box (``-d``) and crop when eval_vol makes such a volume of a
    decoder whose box is ``full_box`` (``None`` for a DRGN-AI run, whose volumes
    analyze makes at that box). A flip, an inversion and a low-pass filter are in its
    values only.
    """
    from cryodrgn.mrcfile import MRCHeader

    header = MRCHeader.parse(mrc_path)
    apix = float(header.apix)
    box = None

    if full_box is not None:
        box = box_options(int(header.fields["nx"]), header.origin[0], apix, full_box)

    downsample, crop = box or (None, None)

    return VolumeOptions(apix=apix, downsample=downsample, crop=crop)


def _processed(raw: np.ndarray, apix: float, **options) -> np.ndarray:
    """``raw`` processed as eval_vol processes a volume (its own function)."""
    import torch

    from cryodrgn.commands.eval_vol import postprocess_vol

    args = argparse.Namespace(Apix=apix, **options)
    vol = postprocess_vol(torch.from_numpy(np.array(raw, dtype=np.float32)), args)

    return np.ascontiguousarray(vol.numpy())


def _mismatch(vol: np.ndarray, target: np.ndarray) -> float:
    if vol.shape != target.shape:
        return float("inf")

    target = target.astype(np.float64)
    scale = float(np.sqrt(np.mean(target**2))) or 1.0

    return float(np.sqrt(np.mean((vol.astype(np.float64) - target) ** 2))) / scale


def _shells(size: int) -> np.ndarray:
    """The squared radius, in voxels of Fourier space, of each place of a box laid out
    as ``utils.low_pass_filter`` lays it out (centred).
    """
    k = np.rint(np.fft.fftshift(np.fft.fftfreq(size)) * size)

    return k[:, None, None] ** 2 + k[None, :, None] ** 2 + k[None, None, :] ** 2


def _low_pass_of_shell(shell: float, apix: float, size: int) -> float:
    """The ``--low-pass`` (Å) that keeps the shells up to ``shell`` and no other: its
    cutoff lies halfway to the next squared radius, as all of them are whole numbers.
    """
    return apix * size / float(np.sqrt(shell + 0.5))


def _low_pass_matching(
    raw: np.ndarray, target: np.ndarray, apix: float, flip: bool, invert: bool, crop
) -> float | None:
    """The low-pass filter that turns ``raw`` into ``target``, else ``None``.

    Without a crop, the filter kept the shells of the spectrum where the two agree. A
    crop smears the spectrum, so then (or when that reading fails) the shells are
    searched: the mismatch falls as the cutoff nears the filter's, then rises.
    """
    import torch

    from cryodrgn import fft

    size = raw.shape[0]
    shells = _shells(size)

    def mismatch(shell: float) -> float:
        low_pass = _low_pass_of_shell(shell, apix, size)
        vol = _processed(
            raw, apix, flip=flip, invert=invert, low_pass=low_pass, crop=crop
        )

        return _mismatch(vol, target)

    def spectrum(vol: np.ndarray) -> np.ndarray:
        return np.abs(fft.htn_center(torch.from_numpy(vol.copy())).numpy())

    if crop is None:
        unfiltered = _processed(
            raw, apix, flip=flip, invert=invert, low_pass=None, crop=None
        )
        theirs, ours = spectrum(target), spectrum(unfiltered)
        kept = (ours > 1e-6 * float(ours.max() or 1.0)) & (theirs > 0.5 * ours)

        if kept.any() and mismatch(float(shells[kept].max())) < REPRODUCED_RTOL:
            return _low_pass_of_shell(float(shells[kept].max()), apix, size)

    values = np.unique(shells)
    lo, hi = 0, len(values) - 1
    while hi - lo > 2:
        a, b = lo + (hi - lo) // 3, hi - (hi - lo) // 3

        if mismatch(float(values[a])) < mismatch(float(values[b])):
            hi = b
        else:
            lo = a
    best = min((float(v) for v in values[lo : hi + 1]), key=mismatch)

    if mismatch(best) >= REPRODUCED_RTOL:
        return None

    return _low_pass_of_shell(best, apix, size)


def options_from_analyze_volume(
    mrc_path: str,
    decode: Callable[[float, int | None], np.ndarray],
    *,
    full_box: int | None,
) -> tuple[VolumeOptions, bool]:
    """The options a volume of analyze's was made with, and whether a decode with them
    reproduces it.

    ``decode(apix, downsample)`` decodes the volume's point before eval_vol processes
    it. ``full_box`` is the decoder's box; ``None`` for a ``cryodrgn abinit``
    (DRGN-AI) run, whose volumes analyze makes at that box and only inverts. A volume
    no option reproduces gives its pixel size, and its box when eval_vol makes such a
    box of the decoder: what its header holds.
    """
    from cryodrgn.mrcfile import parse_mrc

    target, header = parse_mrc(mrc_path)
    target = np.asarray(target, dtype=np.float32)
    apix = float(header.apix)
    box = (None, None)

    if full_box is not None:
        box = box_options(int(header.fields["nx"]), header.origin[0], apix, full_box)

    if box is None:
        return VolumeOptions(apix=apix), False

    downsample, crop = box
    raw = decode(apix, downsample)
    flips = (False, True) if full_box is not None else (False,)
    tried = []
    for flip in flips:
        for invert in (False, True):
            vol = _processed(
                raw, apix, flip=flip, invert=invert, low_pass=None, crop=crop
            )
            tried.append((_mismatch(vol, target), flip, invert))
    gap, flip, invert = min(tried)
    options = VolumeOptions(apix, flip, invert, downsample, None, crop)

    if gap < REPRODUCED_RTOL:
        return options, True

    if full_box is not None:
        # A low-pass filter keeps the sign and handedness that match best.
        low_pass = _low_pass_matching(raw, target, apix, flip, invert, crop)

        if low_pass is not None:
            return VolumeOptions(apix, flip, invert, downsample, low_pass, crop), True

    return VolumeOptions(apix=apix, downsample=downsample, crop=crop), False
