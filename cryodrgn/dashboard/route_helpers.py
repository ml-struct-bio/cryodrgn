"""HTTP helper utilities shared by :mod:`cryodrgn.dashboard.app` route handlers."""

from __future__ import annotations

import functools
import logging
import os
import re
from typing import Any, Callable

from flask import jsonify, redirect, url_for
from werkzeug.exceptions import HTTPException

from cryodrgn.dashboard.chimerax_animation import ChimeraxUnavailableError
from cryodrgn.dashboard.covariate_labels import (
    covariate_display_map as _covariate_display_map,
)
from cryodrgn.dashboard.data import DashboardExperiment
from cryodrgn.dashboard.particle_explorer import explorer_volumes_eligible
from cryodrgn.dashboard.plots_color_covariate import _lower_color_series_is_discrete
from cryodrgn.dashboard.palette_config import normalize_continuous_palette
from cryodrgn.dashboard.preload import DEFAULT_PRELOAD_IMAGE_LIMIT
from cryodrgn.dashboard.trajectory import has_pc_columns, has_umap_columns

__all__ = ["_covariate_display_map", "discrete_color_columns_for_exp"]


def discrete_color_columns_for_exp(exp: DashboardExperiment) -> list[str]:
    """Colour columns that use discrete toggle legends rather than palettes."""
    return [
        c
        for c in exp.color_covariate_columns
        if c in exp.plot_df.columns and _lower_color_series_is_discrete(exp.plot_df[c])
    ]


_PAIR_DISCRETE_HEX6 = re.compile(r"^#[0-9a-fA-F]{6}$")

_TRAJECTORY_INELIGIBLE_MSG = (
    "Trajectory creator needs a CUDA GPU, single-particle data, "
    "and weights for the current epoch."
)
_EXPLORER_VOLUMES_INELIGIBLE_MSG = (
    "Volume explorer needs a CUDA GPU, single-particle data, "
    "and weights for the current epoch."
)

# The points of a scatter drawn when a request asks for no number, and at most.
SCATTER_POINTS_DEFAULT = 200_000
SCATTER_POINTS_MAX = 2_000_000


def _scatter_cap(default: int) -> tuple[int, bool]:
    """Return clamped scatter cap and whether a valid env override was present.

    Reads ``CRYODRGN_DASHBOARD_FILTER_MAX_POINTS`` environment variable.
    """
    raw = (os.environ.get("CRYODRGN_DASHBOARD_FILTER_MAX_POINTS") or "").strip()
    if not raw:
        return default, False
    try:
        value = int(raw)
    except ValueError:
        return default, False
    return max(50_000, min(value, SCATTER_POINTS_MAX)), True


def _filter_ui_scatter_max_points() -> int:
    """Cap for ``/api/scatter`` when ``filter_ui=1`` (env override available)."""
    return _scatter_cap(500_000)[0]


def _particle_explorer_scatter_max_points() -> int:
    """Cap for particle explorer scatter + thumbnail restrict pool.

    When ``CRYODRGN_DASHBOARD_FILTER_MAX_POINTS`` is set (e.g. ``cryodrgn dashboard
    … --filter-max N``), use that clamped cap. Otherwise keep the historical
    200k default for ``/api/scatter`` without ``filter_ui``.
    """
    return _scatter_cap(SCATTER_POINTS_DEFAULT)[0]


def _particle_explorer_scatter_cap_from_env() -> bool:
    """True when the explorer scatter cap comes from FILTER_MAX_POINTS (CLI or env)."""
    return _scatter_cap(SCATTER_POINTS_DEFAULT)[1]


def default_embedding_xy_cols(
    cols: list[str],
    *,
    zdim: int | None = None,
    prefer_pc: bool = False,
) -> tuple[str, str]:
    """Pick default X/Y axes from an allowed column list."""
    if prefer_pc and zdim is not None and zdim > 2 and "PC1" in cols and "PC2" in cols:
        return "PC1", "PC2"
    if "UMAP1" in cols and "UMAP2" in cols:
        return "UMAP1", "UMAP2"
    if len(cols) >= 2:
        return cols[0], cols[1]
    if len(cols) == 1:
        return cols[0], cols[0]
    return cols[0] if cols else "z0", cols[1] if len(cols) > 1 else "z1"


def _parse_preselect_rows_param(raw: str | None) -> tuple[list[int] | None, str | None]:
    """Parse ``preselect_rows`` query (comma-separated ints).

    Returns ``(rows, err)``.
    """
    s = (raw or "").strip()
    if not s:
        return None, None
    try:
        return [int(p) for p in s.split(",") if p.strip()][:5000], None
    except ValueError as exc:
        return None, f"invalid preselect_rows: {exc}"


def int_field(data: dict, key: str, default: int | None = None) -> int:
    """The integer a request sends as ``key``, or ``default`` when it has no ``key``.

    Anything else it sends (text, null, a list, NaN, Infinity), and no ``key`` without
    a default, is refused by name.
    """
    try:
        return int(data.get(key, default))
    except (TypeError, ValueError, OverflowError) as err:
        raise ValueError(f"{key} must be an integer.") from err


def int_list_field(data: dict, key: str) -> list[int] | None:
    """The integers a request lists as ``key``, or None when it sends none."""
    raw = data.get(key)
    if raw is None:
        return None

    if not isinstance(raw, list):
        raise ValueError(f"{key} must be a list of integers.")

    try:
        return [int(i) for i in raw]
    except (TypeError, ValueError) as err:
        raise ValueError(f"{key} must be a list of integers.") from err


def _parse_preload_image_limit(raw: object) -> int:
    """Positive thumbnail cache size from a request value, defaulting to 5000."""
    if raw is None or raw == "":
        return DEFAULT_PRELOAD_IMAGE_LIMIT
    if isinstance(raw, bool) or not isinstance(raw, (int, float, str)):
        raise ValueError("cache_size must be a positive integer.")
    if isinstance(raw, float) and not raw.is_integer():
        raise ValueError("cache_size must be a positive integer.")
    try:
        value = int(raw)
    except (TypeError, ValueError) as exc:
        raise ValueError("cache_size must be a positive integer.") from exc
    if value < 1:
        raise ValueError("cache_size must be a positive integer.")
    return value


def _redirect(endpoint: str):
    """302 redirect to a named view (same-origin)."""
    return redirect(url_for(endpoint), code=302)


def json_errors(view: Callable) -> Callable:
    """``view`` answering what it raises in JSON, as each ``/api/...`` route does
    (:func:`cryodrgn.dashboard.app.create_app`): a missing ChimeraX with a 503 and
    ``need_chimerax``, a ValueError with a 400 and its message, any other error with a
    500 and its message, logged. HTTP errors raised by Flask are left to Flask.
    """

    @functools.wraps(view)
    def answered(*args, **kwargs):
        try:
            return view(*args, **kwargs)
        except HTTPException:
            raise
        except ChimeraxUnavailableError as err:
            return jsonify(error=str(err), need_chimerax=True), 503
        except ValueError as err:
            return jsonify(error=str(err)), 400
        except Exception as err:
            logging.getLogger(view.__module__).exception("%s failed", view.__name__)

            return jsonify(error=str(err)), 500

    return answered


def require_trajectory(e: DashboardExperiment) -> None:
    """Refuse a request of the trajectory creator where it is not available."""
    if not explorer_volumes_eligible(e):
        raise ValueError(_TRAJECTORY_INELIGIBLE_MSG)


def _parse_pairplot_request(
    e: DashboardExperiment, payload: dict
) -> tuple[str, str, str, str]:
    color_col = payload.get("color_col") or payload.get("lower_color_col")
    if not color_col or not isinstance(color_col, str):
        raise ValueError("Choose a color covariate.")
    if color_col not in e.plot_df.columns:
        raise ValueError("Invalid color column.")
    if color_col in {f"z{i}" for i in range(int(e.z.shape[1]))}:
        raise ValueError("Latent z columns cannot be used as the color covariate.")
    raw_diag = payload.get("diagonal_emb")
    if raw_diag is None or (isinstance(raw_diag, str) and raw_diag.strip() == ""):
        diagonal_emb = "umap" if has_umap_columns(e) else "pc"
    else:
        diagonal_emb = str(raw_diag).lower()
    upper_style = (payload.get("upper_style") or "scatter").lower()
    if diagonal_emb not in ("pc", "umap"):
        raise ValueError("diagonal_emb must be pc or umap.")
    if upper_style not in ("scatter", "hex"):
        raise ValueError("upper_style must be scatter or hex.")
    if diagonal_emb == "umap" and not has_umap_columns(e):
        raise ValueError("UMAP is not available for this run.")
    if diagonal_emb == "pc" and not has_pc_columns(e):
        raise ValueError("PCA components are not available.")
    raw_palette = payload.get("palette")
    pair_palette = normalize_continuous_palette(
        str(raw_palette) if raw_palette is not None else None,
    )
    return color_col, diagonal_emb, upper_style, pair_palette


def _parse_color_filter_for_column(
    color_col: str, payload: dict
) -> dict[str, Any] | None:
    """Parse optional ``color_filter`` from a JSON body."""
    raw = payload.get("color_filter")
    if raw in (None, "", {}):
        return None
    if not isinstance(raw, dict):
        raise ValueError("color_filter must be an object.")
    kind = raw.get("kind")
    if kind == "threshold":
        try:
            level = float(raw["level"])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError("Invalid colour threshold level.") from exc
        use_max = bool(raw.get("use_max"))
        return {"kind": "threshold", "level": level, "use_max": use_max}
    if kind == "range":
        try:
            r0 = float(raw["range_min"])
            r1 = float(raw["range_max"])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError("Invalid colour range bounds.") from exc
        if r0 > r1:
            r0, r1 = r1, r0
        return {
            "kind": "range",
            "range_min": r0,
            "range_max": r1,
            "invert_range": bool(raw.get("invert_range")),
        }
    if kind == "discrete":
        keys = raw.get("keys")
        if not isinstance(keys, list):
            raise ValueError("Discrete colour filter requires a keys array.")
        return {"kind": "discrete", "keys": [str(k) for k in keys]}
    raise ValueError("color_filter kind must be threshold, range, or discrete.")


def _parse_optional_discrete_label_colors(
    raw: dict[str, Any] | Any,
    *,
    max_keys: int = 128,
) -> dict[str, str] | None:
    """Validate optional ``discrete_label_colors`` from JSON (pair grid / APIs).

    Maps legend filter keys (__na__, integers as strings, etc.) to ``#RRGGBB``.
    Unknown keys are ignored server-side during rendering.
    """
    if raw in (None, "", {}):
        return None
    if not isinstance(raw, dict):
        raise ValueError("discrete_label_colors must be an object.")
    out: dict[str, str] = {}
    for k, v in raw.items():
        if len(out) >= max_keys:
            break
        ks = str(k).strip()
        if not ks:
            continue
        if not isinstance(v, str):
            raise ValueError("discrete_label_colors values must be hex strings.")
        hraw = v.strip()
        if hraw.startswith("#") and len(hraw) == 7:
            cand = hraw
        elif len(hraw) == 6:
            cand = "#" + hraw
        else:
            cand = ""
        if not _PAIR_DISCRETE_HEX6.match(cand):
            raise ValueError(
                "Bad hex colour for key " f"{ks!r} (use #RRGGBB — got {str(v)!r})."
            )
        out[ks] = cand.lower()
    return out if out else None
