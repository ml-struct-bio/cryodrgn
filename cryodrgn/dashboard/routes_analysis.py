"""HTTP routes: pair plot, trajectory creator, landscape vol-PCA APIs."""

from __future__ import annotations

import base64
import logging
import os
import shutil
import time

from flask import (
    Response,
    current_app,
    g,
    jsonify,
    render_template,
    request,
)

from cryodrgn.dashboard.context import _request_json_dict, requested_path
from cryodrgn.dashboard.data import DashboardExperiment
from cryodrgn.dashboard.landscape_volpca import (
    LANDSCAPE_SKETCH_GIF_FRAMES_DEFAULT,
    animation_payload_b64,
    generate_landscape_volume_animations,
    landscape_analysis_ready,
    landscape_dir_for_epoch,
    landscape_volpca_scatter_json,
    list_landscape_epochs,
    load_sketch_state_labels,
    meta_for_api,
    save_landscape_animations,
)
from cryodrgn.dashboard.chimerax_animation import (
    ChimeraxUnavailableError,
    chimerax_iso_response_fields,
    chimerax_view_matrix_camera_arg,
    format_chimerax_view_matrix_display,
    nothing_shown_warning,
    shows_nothing,
)
from cryodrgn.dashboard.particle_explorer import (
    DEFAULT_CHIMERAX_PARALLEL,
    cuda_gpu_count_for_decode,
    volume_job_progress_snapshot,
    volume_job_progress_unregister,
    explorer_volumes_eligible,
    generate_trajectory_volume_b64_list,
    generate_trajectory_volume_pngs,
    hold_cached_volumes,
    keep_held_volumes,
    primary_mrc_path_from_volume_cache,
    rerender_chimerax_pngs_from_volume_cache,
    save_cached_volumes_to_dir,
    start_decode_workers,
    trajectory_volume_b64_list_from_cache,
    volume_job_partial_snapshot,
    volume_job_partial_unregister,
    volume_cache_slot_indices,
)
from cryodrgn.dashboard.plot_gif_utils import png_base64_frames_to_gif_bytes
from cryodrgn.dashboard.preload import particle_thumbnail_b64_from_row
from cryodrgn.dashboard.plots import (
    pair_grid_figure_aspect_ratio,
    pair_grid_margin_fractions_for_js,
    pair_grid_png_cached,
    pair_grid_skeleton_placeholder_layout,
)
from cryodrgn.dashboard.route_helpers import (
    _add_direct_anchor_pidx,
    _covariate_display_map,
    _parse_color_filter_for_column,
    _parse_optional_discrete_label_colors,
    _parse_pairplot_request,
    _trajectory_eligibility_error,
    discrete_color_columns_for_exp,
)
from cryodrgn.dashboard.trajectory import (
    attach_trajectory_marker_colors,
    compute_trajectory_latent_path,
    default_trajectory_endpoints_xy,
    has_pc_columns,
    has_umap_columns,
    load_kmeans_center_indices,
    parse_anchor_indices_txt,
    parse_anchor_path_order,
    parse_trajectory_request_body,
    random_dataset_indices,
    resolve_request_chimerax_volume_colors,
    trajectory_anchor_mode_params,
    trajectory_anchor_payload_from_indices,
    trajectory_axes_from_payload,
    trajectory_default_xy_cols,
    trajectory_plot_axis_columns,
    trajectory_shared_json_payload,
    validate_trajectory_plot_axes,
)

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Pair-grid routes
# ---------------------------------------------------------------------------


def pairplot_page():
    """Pair-grid UI: latent vs latent with chosen color covariate.

    Needs PCA + numeric color column.
    """
    e: DashboardExperiment = g.dashboard_exp
    zdim = int(e.z.shape[1])
    if zdim < 2:
        return (
            render_template("pair_grid_need_more_cols.html", kind="zdim", n=zdim),
            200,
        )
    if not has_pc_columns(e):
        return (
            render_template("pair_grid_need_more_cols.html", kind="pca", n=zdim),
            200,
        )
    z_names = frozenset(f"z{i}" for i in range(zdim))
    color_choices = [c for c in e.color_covariate_columns if c not in z_names]
    if not color_choices:
        return (
            render_template("pair_grid_need_more_cols.html", kind="numeric", n=0),
            200,
        )
    default_color = next(
        (c for c in ("labels", "znorm", "UMAP1", "PC1") if c in color_choices),
        color_choices[0],
    )
    return render_template(
        "pair_grid.html",
        color_choices=color_choices,
        covariate_display_map=_covariate_display_map(color_choices),
        discrete_color_columns=discrete_color_columns_for_exp(e),
        default_color=default_color,
        has_umap=has_umap_columns(e),
        zdim=zdim,
        skeleton_placeholder_cells=pair_grid_skeleton_placeholder_layout(zdim),
        pairplot_margin_fractions=pair_grid_margin_fractions_for_js(),
        pairplot_fig_aspect=pair_grid_figure_aspect_ratio(zdim),
        pairplot_save_default_name="zdim_pairplot.png",
        pairplot_save_default_dir=os.path.join(e.workdir, f"analyze.{e.epoch}"),
    )


def api_pairplot():
    """Render the z-dimensional pair grid to an in-memory PNG.

    Returns base64 + cell layout JSON.
    """
    e: DashboardExperiment = g.dashboard_exp
    payload = _request_json_dict()
    try:
        color_col, diagonal_emb, upper_style, palette = _parse_pairplot_request(
            e, payload
        )
        color_filter = _parse_color_filter_for_column(color_col, payload)
        discrete_label_colors = _parse_optional_discrete_label_colors(
            payload.get("discrete_label_colors")
        )
    except ValueError as err:
        return jsonify(error=str(err)), 400
    try:
        png, cells = pair_grid_png_cached(
            e,
            lower_color_col=color_col,
            diagonal_emb=diagonal_emb,
            upper_style=upper_style,
            continuous_palette=palette,
            color_filter=color_filter,
            discrete_label_colors=discrete_label_colors,
            workers=int(current_app.config.get("PRELOAD_CPUS") or 1),
        )
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except Exception as err:
        logger.exception("pair grid failed")
        return jsonify(error=str(err)), 500

    return jsonify(
        png_b64=base64.standard_b64encode(png).decode("ascii"),
        cells=cells,
    )


def api_save_pairplot_png():
    """Write the same pair grid as ``api_pairplot`` to ``analyze.{epoch}/`` on disk."""
    e: DashboardExperiment = g.dashboard_exp
    payload = _request_json_dict()
    try:
        color_col, diagonal_emb, upper_style, palette = _parse_pairplot_request(
            e, payload
        )
        color_filter = _parse_color_filter_for_column(color_col, payload)
        discrete_label_colors = _parse_optional_discrete_label_colors(
            payload.get("discrete_label_colors")
        )
    except ValueError as err:
        return jsonify(error=str(err)), 400

    raw_name = str(payload.get("filename") or "zdim_pairplot.png").strip()
    filename = os.path.basename(raw_name) or "zdim_pairplot.png"
    if not filename.lower().endswith(".png"):
        filename += ".png"
    out_dir = os.path.join(e.workdir, f"analyze.{e.epoch}")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, filename)
    try:
        # The grid on screen was just made for the same request: usually cached.
        png, _ = pair_grid_png_cached(
            e,
            lower_color_col=color_col,
            diagonal_emb=diagonal_emb,
            upper_style=upper_style,
            continuous_palette=palette,
            color_filter=color_filter,
            discrete_label_colors=discrete_label_colors,
            workers=int(current_app.config.get("PRELOAD_CPUS") or 1),
        )
        with open(out_path, "wb") as fh:
            fh.write(png)
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except Exception as err:
        logger.exception("save pairplot failed")
        return jsonify(error=str(err)), 500

    return jsonify(ok=True, path=out_path, filename=filename)


# ---------------------------------------------------------------------------
# Trajectory routes
# ---------------------------------------------------------------------------


def api_default_trajectory_endpoints():
    """Start/end in plot space along the long axis of the point cloud (see helper)."""
    e: DashboardExperiment = g.dashboard_exp
    err = _trajectory_eligibility_error(e)
    if err is not None:
        return err
    xcol = request.args.get("x", "")
    ycol = request.args.get("y", "")
    if xcol not in e.plot_df.columns or ycol not in e.plot_df.columns:
        return jsonify(error="bad axis column"), 400
    try:
        validate_trajectory_plot_axes(e, xcol, ycol)
        start, end = default_trajectory_endpoints_xy(e, xcol, ycol)
    except ValueError as err:
        return jsonify(error=str(err)), 400

    return jsonify(ok=True, start=start, end=end)


def trajectory_creator_page():
    """Trajectory creator UI (requires CUDA + weights like the volume explorer)."""
    e: DashboardExperiment = g.dashboard_exp
    if not explorer_volumes_eligible(e):
        return (
            render_template(
                "no_images.html",
                reason=(
                    "Trajectory creator needs a CUDA GPU and model weights for the "
                    "current epoch."
                ),
            ),
            200,
        )

    start_decode_workers(e)  # ready for the page's first decode
    zdim = int(e.z.shape[1])
    traj_cols = trajectory_plot_axis_columns(e)
    color_cols = e.color_covariate_columns
    dx, dy = trajectory_default_xy_cols(traj_cols, zdim)
    cov_keys = list(dict.fromkeys(traj_cols + color_cols))

    return render_template(
        "trajectory_creator.html",
        traj_axis_cols=traj_cols,
        numeric_cols=color_cols,
        discrete_color_columns=discrete_color_columns_for_exp(e),
        covariate_display_map=_covariate_display_map(cov_keys),
        default_x=dx,
        default_y=dy,
        zdim=zdim,
        exp_workdir=e.workdir,
        exp_epoch=int(e.epoch),
        preload_cpus=int(current_app.config.get("PRELOAD_CPUS", 4)),
        # Honour ``cryodrgn dashboard -c`` for ChimeraX parallelism (not the
        # library default of 16), matching analyze-volume / Render status text.
        chimerax_cpus_default=max(
            1,
            min(
                int(
                    current_app.config.get("PRELOAD_CPUS") or DEFAULT_CHIMERAX_PARALLEL
                ),
                32,
            ),
        ),
        traj_decode_gpu_count=cuda_gpu_count_for_decode(),
        # Typed particle indices are checked against it before the path changes.
        n_particles=int(e.z.shape[0]),
    )


def api_trajectory_save_zpath():
    """Write z-path text to a server-side path (defaults to ``workdir/z-path.txt``)."""
    e: DashboardExperiment = g.dashboard_exp
    err = _trajectory_eligibility_error(e)
    if err is not None:
        return err
    data = _request_json_dict()
    txt = data.get("z_path_txt")
    if not isinstance(txt, str):
        return jsonify(error="z_path_txt must be a string"), 400
    raw_out_path = data.get("out_path")
    if raw_out_path is None or str(raw_out_path).strip() == "":
        out_path = os.path.join(os.path.abspath(e.workdir), "z-path.txt")
    else:
        if not isinstance(raw_out_path, str):
            return jsonify(error="out_path must be a string path"), 400
        req_path = raw_out_path.strip()
        if not req_path:
            return jsonify(error="out_path must not be empty"), 400
        if not req_path.lower().endswith(".txt"):
            req_path = req_path + ".txt"
        if os.path.isabs(req_path):
            out_path = os.path.abspath(req_path)
        else:
            out_path = os.path.abspath(os.path.join(e.workdir, req_path))
    out_dir = os.path.dirname(out_path) or os.path.abspath(e.workdir)
    try:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(txt)
    except OSError as err:
        return jsonify(error=str(err)), 500

    return jsonify(ok=True, path=out_path)


def api_trajectory_save_volumes():
    """Save the volumes of a trajectory into a chosen server-side folder: those of a
    decode's cache, and the volumes of cryodrgn analyze the path shows
    (``volume_order``, :func:`save_cached_volumes_to_dir`).
    """
    e: DashboardExperiment = g.dashboard_exp
    err = _trajectory_eligibility_error(e)
    if err is not None:
        return err
    data = _request_json_dict()
    token = str(data.get("volume_cache_id", "") or "").strip()
    out_dir = str(data.get("out_dir", "") or "").strip()

    if not token:
        return jsonify(error="Missing volume_cache_id. Generate volumes first."), 400
    if not out_dir:
        return jsonify(error="Choose an output folder."), 400

    try:
        from cryodrgn.dashboard.volume_slice_viewer import (
            discover_analyze_volume_catalog,
        )

        out_dir = requested_path(out_dir)
        volume_order = data.get("volume_order")
        analyze_volumes = {}
        if isinstance(volume_order, list) and any(
            isinstance(i, str) for i in volume_order
        ):
            analyze_volumes = {
                entry["id"]: entry
                for entry in discover_analyze_volume_catalog(e)
                if entry.get("path")
            }

        saved = save_cached_volumes_to_dir(
            token,
            out_dir,
            filename_prefix="trajectory_volume",
            volume_order=volume_order,
            analyze_volumes=analyze_volumes,
        )

        return jsonify(ok=True, out_dir=out_dir, files=saved, n_saved=len(saved))
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except OSError as err:
        return jsonify(error=str(err)), 500


def api_trajectory_save_gif():
    """Assemble trajectory ChimeraX PNG frames into a GIF and write server-side."""
    e: DashboardExperiment = g.dashboard_exp
    err = _trajectory_eligibility_error(e)
    if err is not None:
        return err
    data = _request_json_dict()
    raw_frames = data.get("images")
    if raw_frames is None:
        raw_frames = data.get("frames")
    if not isinstance(raw_frames, list):
        return jsonify(error="images must be a list of base64 PNG strings."), 400
    str_frames = [str(x) for x in raw_frames if isinstance(x, (str, bytes))]
    if len(str_frames) != len(raw_frames):
        return jsonify(error="each frame must be a string."), 400
    if len(str_frames) < 2:
        return jsonify(error="At least two frames are required."), 400

    fps_raw = data.get("fps", 4)
    try:
        fps = float(fps_raw)
    except (TypeError, ValueError):
        return jsonify(error="fps must be a number."), 400
    if fps <= 0 or fps > 60:
        return jsonify(error="fps must be between 0 and 60."), 400
    duration_ms = max(1, int(round(1000.0 / fps)))

    try:
        gif_bytes = png_base64_frames_to_gif_bytes(str_frames, durations_ms=duration_ms)
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except RuntimeError as err:
        return jsonify(error=str(err)), 500
    except Exception as err:
        logger.exception("trajectory GIF assembly failed")
        return jsonify(error=str(err)), 500

    raw_out_path = data.get("out_path")
    if raw_out_path is None or str(raw_out_path).strip() == "":
        out_path = os.path.join(os.path.abspath(e.workdir), "trajectory.gif")
    else:
        if not isinstance(raw_out_path, str):
            return jsonify(error="out_path must be a string path"), 400
        req_path = raw_out_path.strip()
        if not req_path:
            return jsonify(error="out_path must not be empty"), 400
        if not req_path.lower().endswith(".gif"):
            req_path = req_path + ".gif"
        if os.path.isabs(req_path):
            out_path = os.path.abspath(req_path)
        else:
            out_path = os.path.abspath(os.path.join(e.workdir, req_path))
    out_dir = os.path.dirname(out_path) or os.path.abspath(e.workdir)
    try:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, "wb") as fh:
            fh.write(gif_bytes)
    except OSError as err:
        return jsonify(error=str(err)), 500

    return jsonify(ok=True, path=out_path)


def _trajectory_anchor_driven_json(
    e: DashboardExperiment, anchor_indices: list[int], data: dict
):
    """Shared tail for k-means/random/import anchor endpoints."""
    xcol, ycol = trajectory_axes_from_payload(e, data)
    mode, n_points, max_neighbors, avg_neighbors = trajectory_anchor_mode_params(data)
    anchor_path_order = parse_anchor_path_order(data)
    return jsonify(
        trajectory_anchor_payload_from_indices(
            e,
            anchor_indices,
            xcol,
            ycol,
            mode=mode,
            n_points=n_points,
            max_neighbors=max_neighbors,
            avg_neighbors=avg_neighbors,
            anchor_path_order=anchor_path_order,
        )
    )


def api_trajectory_import_anchors():
    """Import anchor indices from a server-side ``.txt`` path."""
    e: DashboardExperiment = g.dashboard_exp

    err = _trajectory_eligibility_error(e)
    if err is not None:
        return err

    data = _request_json_dict()
    server_path = str(data.get("server_path", "") or "").strip()
    if not server_path:
        return jsonify(error="no file path provided"), 400
    if not server_path.lower().endswith(".txt"):
        return jsonify(error="select a .txt file"), 400

    try:
        abs_path = requested_path(server_path)
    except ValueError as err:
        return jsonify(error=str(err)), 400

    if not os.path.isfile(abs_path):
        return jsonify(error="file not found on server"), 400

    try:
        from pathlib import Path as _Path

        anchor_indices = parse_anchor_indices_txt(_Path(abs_path).read_bytes())
        return _trajectory_anchor_driven_json(e, anchor_indices, data)
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except Exception as err:
        logger.exception("trajectory anchor import failed")
        return jsonify(error=str(err)), 500


def api_list_server_files():
    """List directories and files for the server-side file browser.

    Query ``kinds`` (comma-separated) selects file extensions: ``txt`` (default),
    ``pkl``, or both.
    """
    e: DashboardExperiment = g.dashboard_exp
    req_dir = request.args.get("dir", "").strip()
    kinds_raw = (request.args.get("kinds") or "txt").strip().lower()
    allowed_exts: set[str] = set()
    for part in kinds_raw.split(","):
        part = part.strip()
        if part in ("txt", "pkl"):
            allowed_exts.add(f".{part}")
    if not allowed_exts:
        allowed_exts = {".txt"}
    root = os.path.abspath(e.workdir)
    if req_dir:
        try:
            browse = requested_path(req_dir)
        except ValueError as err:
            return jsonify(error=str(err)), 400
    else:
        analyze_dir = os.path.join(root, f"analyze.{e.epoch}")
        browse = analyze_dir if os.path.isdir(analyze_dir) else root
    if not os.path.isdir(browse):
        return jsonify(error="directory not found"), 400
    entries: list[dict] = []
    try:
        with os.scandir(browse) as it:
            for entry in it:
                name = entry.name
                if entry.is_dir():
                    entries.append({"name": name, "type": "dir"})
                elif any(name.lower().endswith(ext) for ext in allowed_exts):
                    entries.append({"name": name, "type": "file"})
        entries.sort(key=lambda row: row["name"])
    except PermissionError:
        return jsonify(error="permission denied"), 403
    parent = os.path.dirname(browse) if browse != "/" else None

    return jsonify(ok=True, dir=browse, parent=parent, entries=entries)


def api_trajectory_kmeans_centers():
    """Load ``kmeansK/centers_ind.txt`` for the current ``analyze.N``."""
    e: DashboardExperiment = g.dashboard_exp
    err = _trajectory_eligibility_error(e)
    if err is not None:
        return err

    try:
        from cryodrgn.dashboard.volume_slice_viewer import (
            kmeans_volume_ids_for_anchor_indices,
        )

        data = _request_json_dict()
        xcol, ycol = trajectory_axes_from_payload(e, data)
        mode, n_points, max_neighbors, avg_neighbors = trajectory_anchor_mode_params(
            data
        )
        payload = trajectory_anchor_payload_from_indices(
            e,
            load_kmeans_center_indices(e),
            xcol,
            ycol,
            mode=mode,
            n_points=n_points,
            max_neighbors=max_neighbors,
            avg_neighbors=avg_neighbors,
            anchor_path_order=parse_anchor_path_order(data),
        )
        vol_ids = kmeans_volume_ids_for_anchor_indices(e, payload["anchor_indices"])
        if vol_ids:
            payload["kmeans_volume_ids"] = vol_ids
        return jsonify(payload)
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except Exception as err:
        logger.exception("trajectory k-means centers failed")
        return jsonify(error=str(err)), 500


def api_trajectory_random_indices():
    """Choose up to 10 random dataset indices (fewer if the stack is smaller).

    Optional JSON body fields:
    - ``count``: number of new indices to sample (default 10)
    - ``exclude_indices``: indices already on the trajectory (skipped when sampling)
    - ``x`` / ``y``: scatter axis column names; when both are valid ``plot_df``
      columns, the response includes ``xy`` (parallel to ``indices``) so the
      client can place waypoints that are absent from the scatter subsample
    """
    e: DashboardExperiment = g.dashboard_exp
    err = _trajectory_eligibility_error(e)
    if err is not None:
        return err

    try:
        data = _request_json_dict()
        raw_count = data.get("count", 10)
        try:
            count = max(0, int(raw_count))
        except (TypeError, ValueError):
            return jsonify(error="count must be an integer."), 400
        exclude: list[int] = []
        raw_exclude = data.get("exclude_indices")
        if raw_exclude is not None:
            if not isinstance(raw_exclude, list):
                return jsonify(error="exclude_indices must be a list of integers."), 400
            try:
                exclude = [int(i) for i in raw_exclude]
            except (TypeError, ValueError):
                return jsonify(error="exclude_indices must be a list of integers."), 400
        indices = random_dataset_indices(e, count, exclude=exclude)
        payload: dict = {"ok": True, "indices": indices, "anchor_indices": indices}
        xcol = data.get("x")
        ycol = data.get("y")
        if (
            indices
            and isinstance(xcol, str)
            and isinstance(ycol, str)
            and xcol in e.plot_df.columns
            and ycol in e.plot_df.columns
        ):
            coords = e.plot_df[[xcol, ycol]].to_numpy(dtype=float, copy=False)
            xy_out: list[list[float]] = []
            for idx in indices:
                ri = int(idx)
                if 0 <= ri < len(coords):
                    xy_out.append([float(coords[ri, 0]), float(coords[ri, 1])])
                else:
                    xy_out = []
                    break
            if len(xy_out) == len(indices):
                payload["xy"] = xy_out
        return jsonify(payload)
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except Exception as err:
        logger.exception("trajectory random indices failed")
        return jsonify(error=str(err)), 500


def api_trajectory_coords():
    """Latent z along the trajectory line (no ChimeraX / volume decode)."""
    e: DashboardExperiment = g.dashboard_exp
    err = _trajectory_eligibility_error(e)
    if err is not None:
        return err

    try:
        data = _request_json_dict()
        p = parse_trajectory_request_body(e, data)
        discrete_label_colors = _parse_optional_discrete_label_colors(
            data.get("discrete_label_colors")
        )
    except ValueError as err:
        return jsonify(error=str(err)), 400
    try:
        z_traj, traj_rows, traj_xy = compute_trajectory_latent_path(e, p)
        payload = trajectory_shared_json_payload(
            e,
            z_traj,
            traj_rows,
            traj_xy,
            mode=p["mode"],
            n_points=p["n_points"],
            xcol=p["xcol"],
            ycol=p["ycol"],
            color_col=str(data.get("color") or "none"),
            continuous_palette=data.get("palette"),
            discrete_label_colors=discrete_label_colors,
            z_rows=p.get("z_rows"),
        )
        _add_direct_anchor_pidx(payload, p, z_traj, e)
        attach_trajectory_marker_colors(
            e,
            payload,
            str(data.get("color") or "none"),
            continuous_palette=data.get("palette"),
            discrete_label_colors=discrete_label_colors,
        )
        return jsonify(payload)
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except Exception as err:
        logger.exception("trajectory coords failed")
        return jsonify(error=str(err)), 500


def api_trajectory_volumes_decode_progress():
    """Poll GPU volume-decode progress for an in-flight trajectory request."""
    from flask import request

    token = str(request.args.get("job_id", "") or "").strip()
    if not token:
        return jsonify(ok=False, error="Missing job_id."), 400
    snap = volume_job_progress_snapshot(token)
    if snap is None:
        # 200 (not 404) so in-flight progress polls do not spam the browser
        # console before the server registers the job or after it unregisters.
        return jsonify(ok=False, error="Unknown or expired decode job."), 200
    return jsonify(ok=True, **snap)


def api_trajectory_volumes_partial():
    """Poll partially rendered ChimeraX images during an in-flight volume job."""
    from flask import request

    token = str(request.args.get("job_id", "") or "").strip()
    if not token:
        return jsonify(ok=False, error="Missing job_id."), 400
    snap = volume_job_partial_snapshot(token)
    if snap is None:
        return jsonify(ok=False, error="Unknown or expired volume job."), 200
    return jsonify(ok=True, **snap)


def api_trajectory_volumes():
    e: DashboardExperiment = g.dashboard_exp
    err = _trajectory_eligibility_error(e)
    if err is not None:
        return err

    progress_token: str | None = None
    # The volumes a decode keeps of the decode before it, until its cache has them.
    held_dir: str | None = None
    try:
        data = _request_json_dict()
        raw_job = data.get("decode_job_id")
        if raw_job is not None:
            if not isinstance(raw_job, str):
                return jsonify(error="decode_job_id must be a string."), 400
            progress_token = raw_job.strip() or None

        render_backend = str(data.get("render_backend", "vtk") or "vtk").strip().lower()
        if render_backend not in ("vtk", "slice", "chimerax"):
            return jsonify(error="render_backend must be vtk, slice, or chimerax."), 400
        cache_token = str(data.get("volume_cache_id", "") or "").strip()
        if data.get("volumes_from_cache") and render_backend in ("vtk", "slice"):
            if not cache_token:
                return (
                    jsonify(error="Missing volume_cache_id. Generate volumes first."),
                    400,
                )
            # A reply carries the volumes from ``first`` on that fit one string of the
            # page's; ``next`` says where the page asks again.
            first = data.get("first", 0)

            if isinstance(first, bool) or not isinstance(first, int) or first < 0:
                return jsonify(error="first must be a whole number, 0 or more."), 400

            try:
                vol_payloads, total = trajectory_volume_b64_list_from_cache(
                    cache_token, e, first=first
                )
            except ValueError as err:
                return jsonify(error=str(err)), 400
            payload = {
                "ok": True,
                "volumes": vol_payloads,
                "volume_cache_id": cache_token,
                "render_backend": render_backend,
                "first": first,
                "total": total,
            }
            end = first + len(vol_payloads)

            if end < total:
                payload["next"] = end

            # Partial-decode caches omit endpoints; return slot_indices so the
            # client maps the dense volume list onto the full slider (same as
            # ChimeraX cache rerender).
            try:
                slot_indices = volume_cache_slot_indices(cache_token)
            except ValueError:
                slot_indices = ()
            if slot_indices and len(slot_indices) == total:
                payload["slot_indices"] = [int(i) for i in slot_indices[first:end]]
            return jsonify(payload)
        if data.get("chimerax_rerender_only") and render_backend == "chimerax":
            if not cache_token:
                return (
                    jsonify(error="Missing volume_cache_id. Generate volumes first."),
                    400,
                )
            cc = int(data.get("chimerax_cpus", DEFAULT_CHIMERAX_PARALLEL))
            view_matrix_camera = None
            raw_vm = data.get("view_matrix")
            if raw_vm is not None:
                if not isinstance(raw_vm, str):
                    return jsonify(error="view_matrix must be a string."), 400
                raw_vm = raw_vm.strip()
                if raw_vm:
                    try:
                        view_matrix_camera = chimerax_view_matrix_camera_arg(raw_vm)
                    except ValueError as err:
                        return jsonify(error=str(err)), 400
            view_turns = None
            iso_level = None
            try:
                from cryodrgn.dashboard.volume_slice_viewer import (
                    parse_chimerax_view_turns_from_request,
                    parse_iso_level_from_request,
                )

                if data.get("view_turns") is not None:
                    view_turns = parse_chimerax_view_turns_from_request(
                        data.get("view_turns")
                    )
                iso_level = parse_iso_level_from_request(data)
            except ValueError as err:
                return jsonify(error=str(err)), 400
            volume_colors = None
            # The volumes to draw, each by its place in the decode: a page whose path
            # no longer has every decoded volume, or that needs some of them drawn.
            cache_indices = data.get("cache_indices")
            try:
                slot_indices = volume_cache_slot_indices(cache_token, cache_indices)
            except ValueError as err:
                return jsonify(error=str(err)), 400
            try:
                discrete_label_colors = _parse_optional_discrete_label_colors(
                    data.get("discrete_label_colors")
                )
            except ValueError as err:
                return jsonify(error=str(err)), 400
            # Re-parse into a mutable copy so colour helpers see validated overrides.
            color_data = dict(data)
            if discrete_label_colors is not None:
                color_data["discrete_label_colors"] = discrete_label_colors
            volume_colors = resolve_request_chimerax_volume_colors(
                e,
                color_data,
                slot_indices=list(slot_indices) if slot_indices else None,
            )
            blobs, vm = rerender_chimerax_pngs_from_volume_cache(
                cache_token,
                chimerax_cpus=cc,
                view_matrix_camera=view_matrix_camera,
                view_turns=view_turns,
                volume_level=iso_level,
                volume_colors=volume_colors,
                progress_token=progress_token,
                cache_indices=cache_indices,
            )
            images = [base64.standard_b64encode(b).decode("ascii") for b in blobs]
            payload = {
                "ok": True,
                "images": images,
                "volume_cache_id": cache_token,
                "render_backend": "chimerax",
            }
            if cache_indices is not None:
                payload["cache_indices"] = list(cache_indices)

            # If we know the trajectory slot indices for each cached PNG,
            # return them so the frontend can re-align dense rerender
            # results back onto the full slider index space.
            if slot_indices and len(slot_indices) == len(blobs):
                payload["slot_indices"] = [int(i) for i in slot_indices]

            # By its place on the decoded path. The trajectory creator names white
            # frames by the slots it shows them in, which a reorder changes. A volume
            # that is not on the path (-1) has no place to name.
            slots = payload.get("slot_indices") or range(len(blobs))
            white = [
                slot + 1
                for slot, png in zip(slots, blobs, strict=True)
                if slot >= 0 and shows_nothing(png)
            ]
            if white:
                payload["warning"] = nothing_shown_warning(white)

            mrc_path = primary_mrc_path_from_volume_cache(
                cache_token, cache_indices[0] if cache_indices else 0
            )
            if mrc_path:
                payload.update(
                    chimerax_iso_response_fields(mrc_path, iso_level=iso_level)
                )
            # ChimeraX reports no view for a pinned camera: the view is that camera
            # (as the landscape route answers).
            vm = vm or format_chimerax_view_matrix_display(view_matrix_camera)
            if vm:
                payload["view_matrix"] = vm
            if view_turns:
                payload["view_turns"] = [
                    {"axis": axis, "degrees": degrees} for axis, degrees in view_turns
                ]
            return jsonify(payload)

        p = parse_trajectory_request_body(e, data)
        z_traj, traj_rows, traj_xy = compute_trajectory_latent_path(e, p)
        from cryodrgn.dashboard.trajectory import (
            kept_cache_volumes,
            resolve_trajectory_decode_plan,
        )
        from cryodrgn.dashboard.volume_slice_viewer import (
            latent_path_through_pc_volumes,
        )

        z_traj = latent_path_through_pc_volumes(
            e, z_traj, data.get("catalog_volume_ids")
        )
        z_decode, decode_slot_indices, n_traj = resolve_trajectory_decode_plan(
            data, z_traj
        )
        partial_decode = len(decode_slot_indices) < n_traj
        kept = kept_cache_volumes(data, decode_slot_indices, n_traj)

        if kept is not None:
            held_dir = hold_cached_volumes(kept[0], kept[1])

        cc = int(data.get("chimerax_cpus", DEFAULT_CHIMERAX_PARALLEL))
        progress_display_total = None
        raw_djt = data.get("decode_job_total")
        if raw_djt is not None:
            try:
                progress_display_total = max(0, int(raw_djt))
            except (TypeError, ValueError):
                return jsonify(error="decode_job_total must be an integer."), 400
        view_matrix_camera = None
        raw_vm = data.get("view_matrix")
        if raw_vm is not None:
            if not isinstance(raw_vm, str):
                return jsonify(error="view_matrix must be a string."), 400
            raw_vm = raw_vm.strip()
            if raw_vm:
                try:
                    view_matrix_camera = chimerax_view_matrix_camera_arg(raw_vm)
                except ValueError as err:
                    return jsonify(error=str(err)), 400
        view_turns = None
        iso_level = None
        try:
            from cryodrgn.dashboard.volume_slice_viewer import (
                parse_chimerax_view_turns_from_request,
                parse_iso_level_from_request,
            )

            if data.get("view_turns") is not None:
                view_turns = parse_chimerax_view_turns_from_request(
                    data.get("view_turns")
                )
            iso_level = parse_iso_level_from_request(data)
        except ValueError as err:
            return jsonify(error=str(err)), 400
        try:
            discrete_label_colors = _parse_optional_discrete_label_colors(
                data.get("discrete_label_colors")
            )
        except ValueError as err:
            return jsonify(error=str(err)), 400
        payload = trajectory_shared_json_payload(
            e,
            z_traj,
            traj_rows,
            traj_xy,
            mode=p["mode"],
            n_points=p["n_points"],
            xcol=p["xcol"],
            ycol=p["ycol"],
            color_col=str(data.get("color") or "none"),
            continuous_palette=data.get("palette"),
            discrete_label_colors=discrete_label_colors,
        )
        _add_direct_anchor_pidx(payload, p, z_traj, e)
        # As in api_trajectory_coords: anchors between added points have colours too.
        attach_trajectory_marker_colors(
            e,
            payload,
            str(data.get("color") or "none"),
            continuous_palette=data.get("palette"),
            discrete_label_colors=discrete_label_colors,
        )
        if render_backend == "chimerax":
            color_data = dict(data)
            if discrete_label_colors is not None:
                color_data["discrete_label_colors"] = discrete_label_colors
            volume_colors = resolve_request_chimerax_volume_colors(
                e,
                color_data,
                traj_rows=(
                    [int(r) for r in traj_rows] if traj_rows is not None else None
                ),
                traj_particle_indices=payload.get("traj_particle_indices"),
                slot_indices=(list(decode_slot_indices) if partial_decode else None),
                marker_colors=payload.get("traj_marker_colors"),
            )
            blobs, cache_token = generate_trajectory_volume_pngs(
                e,
                z_decode,
                chimerax_cpus=cc,
                view_matrix_camera=view_matrix_camera,
                view_turns=view_turns,
                volume_level=iso_level,
                volume_colors=volume_colors,
                progress_token=progress_token,
                trajectory_slot_indices=(
                    decode_slot_indices if partial_decode else None
                ),
                n_trajectory_total=n_traj if partial_decode else None,
                progress_display_total=progress_display_total,
            )
            if partial_decode:
                images_sparse: list[str | None] = [None] * n_traj
                for j, slot in enumerate(decode_slot_indices):
                    images_sparse[slot] = base64.standard_b64encode(blobs[j]).decode(
                        "ascii"
                    )
                payload["images"] = images_sparse
            else:
                payload["images"] = [
                    base64.standard_b64encode(b).decode("ascii") for b in blobs
                ]
            payload["volume_cache_id"] = cache_token
            payload["render_backend"] = "chimerax"
            white = [
                int(slot) + 1
                for slot, png in zip(decode_slot_indices, blobs, strict=True)
                if shows_nothing(png)
            ]
            if white:
                payload["warning"] = nothing_shown_warning(white)

            mrc_path = primary_mrc_path_from_volume_cache(cache_token)
            if mrc_path:
                payload.update(
                    chimerax_iso_response_fields(mrc_path, iso_level=iso_level)
                )
        else:
            # Generate (and other vtk/slice decode jobs) may omit shipping
            # multi-hundred-MB volume_b64 blobs: decode into the MRC cache only
            # so Render / volumes_from_cache can use the token afterward.
            omit_xfer = bool(data.get("omit_volume_transfer") or data.get("cache_only"))
            vol_payloads, cache_token = generate_trajectory_volume_b64_list(
                e,
                z_decode,
                progress_token=progress_token,
                trajectory_slot_indices=(
                    list(decode_slot_indices) if partial_decode else list(range(n_traj))
                ),
                include_transfer_payloads=not omit_xfer,
            )
            if partial_decode:
                volumes_sparse: list[dict[str, object] | None] = [None] * n_traj
                for j, slot in enumerate(decode_slot_indices):
                    entry = dict(vol_payloads[j])
                    entry["index"] = int(slot)
                    volumes_sparse[slot] = entry
                payload["volumes"] = volumes_sparse
            else:
                payload["volumes"] = vol_payloads
            payload["volume_cache_id"] = cache_token
            payload["render_backend"] = render_backend
            if omit_xfer:
                payload["omit_volume_transfer"] = True
                payload["slot_indices"] = [int(i) for i in decode_slot_indices]

        if kept is not None:
            # The cache now holds the kept volumes, then those decoded: the reply
            # says which of the older cache's volumes the kept ones are, and the
            # path slot of every volume of the new cache.
            keep_held_volumes(cache_token, held_dir, kept[2])
            held_dir = None
            payload["kept_cache_indices"] = list(kept[1])
            payload["cache_slot_indices"] = [
                int(i) for i in volume_cache_slot_indices(cache_token)
            ]

        if traj_rows is not None and p["mode"] in ("nearest", "graph"):
            payload["particle_thumbs"] = [
                particle_thumbnail_b64_from_row(e, int(r)) for r in traj_rows
            ]
        return jsonify(payload)
    except ChimeraxUnavailableError as err:
        return jsonify(error=str(err), need_chimerax=True), 503
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except Exception as err:
        logger.exception("trajectory volume generation failed")
        return jsonify(error=str(err)), 500
    finally:
        if held_dir:
            shutil.rmtree(held_dir, ignore_errors=True)

        if progress_token:
            volume_job_progress_unregister(progress_token)
            volume_job_partial_unregister(progress_token)


# ---------------------------------------------------------------------------
# Landscape volume PCA (analyze_landscape outputs)
# ---------------------------------------------------------------------------


def landscape_volpca_page():
    """Volume PCA / sketch landscape view (``analyze_landscape`` outputs)."""
    e: DashboardExperiment = g.dashboard_exp
    if not list_landscape_epochs(e.workdir):
        return render_template(
            "landscape_volpca.html",
            no_landscape=True,
            reason=(
                "No landscape.N folders in this output directory — run "
                "<code>cryodrgn analyze_landscape</code> first."
            ),
            exp_epoch=int(e.epoch),
        )
    if not landscape_analysis_ready(e.workdir, e.epoch):
        return render_template(
            "landscape_volpca.html",
            no_landscape=True,
            reason=(
                f"No complete landscape output for <strong>epoch {e.epoch}</strong>. "
                "Switch epoch in the nav or run "
                "<code>cryodrgn analyze_landscape</code> for this epoch."
            ),
            exp_epoch=int(e.epoch),
        )

    return render_template(
        "landscape_volpca.html",
        no_landscape=False,
        reason="",
        exp_epoch=int(e.epoch),
    )


def api_landscape_volpca_meta():
    e: DashboardExperiment = g.dashboard_exp

    try:
        return jsonify(meta_for_api(e))
    except FileNotFoundError as err:
        return jsonify(ok=False, error=str(err)), 400
    except Exception as err:
        logger.exception("landscape volpca meta failed")
        return jsonify(ok=False, error=str(err)), 500


def api_landscape_volpca_scatter():
    e: DashboardExperiment = g.dashboard_exp
    epochs = list_landscape_epochs(e.workdir)
    if not epochs:
        return jsonify(error="No landscape outputs for this workdir."), 400
    le = int(e.epoch)
    if le not in epochs:
        return (
            jsonify(
                error=(
                    f"No landscape.{le} for the current dashboard epoch. "
                    "Switch epoch in the nav or run analyze_landscape."
                ),
            ),
            400,
        )
    ax_x_q = (request.args.get("axis_x") or "").strip()
    ax_y_q = (request.args.get("axis_y") or "").strip()
    if ax_x_q and ax_y_q:
        axis_x = ax_x_q
        axis_y = ax_y_q
    elif ax_x_q or ax_y_q:
        return (
            jsonify(
                error="Provide both axis_x and axis_y (e.g. pc:0 and umap:1), "
                "or use legacy pc_x and pc_y.",
            ),
            400,
        )
    else:
        axis_x = f"pc:{int(request.args.get('pc_x', '0'))}"
        axis_y = f"pc:{int(request.args.get('pc_y', '1'))}"
    # Only the two sentinels are case-insensitive: covariate columns keep the exact
    # names ``landscape_color_options`` advertises, so lower-casing them here would
    # reject every mixed-case column (UMAP1, PC1, ...) the colour menu offers.
    color = (request.args.get("color") or "none").strip()
    if color.lower() in ("none", "state"):
        color = color.lower()
    landscape_dir = landscape_dir_for_epoch(e.workdir, le)
    if color not in ("none", "state") and color not in e.numeric_columns:
        return jsonify(error=f"bad color column: {color!r}"), 400
    if color == "state":
        if load_sketch_state_labels(landscape_dir) is None:
            return (
                jsonify(
                    error=(
                        "Agglomerative state coloring is not available "
                        "for this landscape."
                    ),
                ),
                400,
            )
    try:
        js = landscape_volpca_scatter_json(
            landscape_dir,
            e,
            axis_x=axis_x,
            axis_y=axis_y,
            color_mode=color,
            continuous_palette=request.args.get("palette"),
        )
    except FileNotFoundError as err:
        return jsonify(error=str(err)), 400
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except Exception as err:
        logger.exception("landscape volpca scatter failed")
        return jsonify(error=str(err)), 500

    return Response(js, mimetype="application/json")


def api_landscape_volpca_generate_animations():
    e: DashboardExperiment = g.dashboard_exp
    epochs = list_landscape_epochs(e.workdir)
    if not epochs:
        return jsonify(error="No landscape outputs for this workdir."), 400
    data = _request_json_dict()
    le = int(e.epoch)
    if le not in epochs:
        return jsonify(error=f"No folder landscape.{le} for the current epoch."), 400
    vol_raw = data.get("vol_indices") or data.get("volumes")
    if not isinstance(vol_raw, list) or not vol_raw:
        return jsonify(error="Provide vol_indices (integers)."), 400
    try:
        vol_indices = sorted({int(v) for v in vol_raw})
    except (TypeError, ValueError):
        return jsonify(error="vol_indices must be integers."), 400
    mode = str(data.get("mode") or "cycle").strip().lower()
    gf = int(data.get("gif_frames", LANDSCAPE_SKETCH_GIF_FRAMES_DEFAULT))
    cc = int(data.get("chimerax_cpus", DEFAULT_CHIMERAX_PARALLEL))
    cf = int(data.get("cycle_frames_per_vol", 8))
    plot_color_raw = str(data.get("color_mode") or data.get("color") or "none").strip()
    pcm_lower = plot_color_raw.lower()
    if pcm_lower == "none":
        pcm = "none"
    elif pcm_lower == "state":
        pcm = "state"
    else:
        pcm = plot_color_raw
    cm = "state" if pcm_lower == "state" else "none"
    palette = data.get("palette")
    if palette is not None:
        palette = str(palette).strip() or None
    landscape_dir = landscape_dir_for_epoch(e.workdir, le)
    if cm == "state" and load_sketch_state_labels(landscape_dir) is None:
        cm = "none"
    if pcm == "state" and load_sketch_state_labels(landscape_dir) is None:
        pcm = "none"
    reuse_tok = data.get("reuse_rotate_keyframes_token")
    if reuse_tok is not None:
        reuse_tok = str(reuse_tok).strip() or None
    view_rotations = data.get("view_rotations")
    if view_rotations is not None and not isinstance(view_rotations, dict):
        return (
            jsonify(error="view_rotations must be an object with x, y, and z degrees."),
            400,
        )
    view_matrix = data.get("view_matrix")
    if view_matrix is not None and not isinstance(view_matrix, str):
        return jsonify(error="view_matrix must be a string."), 400
    if view_matrix is not None:
        view_matrix = str(view_matrix).strip() or None
    # The letters the page shows for the volumes, so that the previews carry them.
    vol_labels_raw = data.get("vol_labels")
    vol_labels = None
    if vol_labels_raw is not None:
        try:
            vol_labels = {
                int(v): str(label).strip() for v, label in vol_labels_raw.items()
            }
        except (AttributeError, TypeError, ValueError):
            return jsonify(error="vol_labels must map volume numbers to letters."), 400
        if any(not label or len(label) > 4 for label in vol_labels.values()):
            return jsonify(error="vol_labels must map volume numbers to letters."), 400

    try:
        t0 = time.perf_counter()
        token, files, rendered_vol_indices = generate_landscape_volume_animations(
            landscape_dir,
            vol_indices,
            exp=e,
            mode=mode,
            gif_frames=gf,
            chimerax_cpus=cc,
            cycle_frames_per_vol=cf,
            color_mode=cm,
            plot_color_mode=pcm,
            continuous_palette=palette,
            reuse_rotate_keyframes_token=reuse_tok,
            view_rotations=view_rotations,
            view_matrix=view_matrix,
            vol_labels=vol_labels,
        )
        items = animation_payload_b64(token)
        view_matrix = next(
            (it.get("view_matrix") for it in items if it.get("view_matrix")),
            None,
        )
        elapsed_s = time.perf_counter() - t0
        white = [label for f in files for label in f.get("nothing_shown", ())]
        warning = {"warning": nothing_shown_warning(white)} if white else {}
        return jsonify(
            ok=True,
            token=token,
            items=items,
            landscape_epoch=le,
            duration_s=int(round(elapsed_s)),
            rendered_vol_indices=rendered_vol_indices,
            batch_mode=mode,
            view_matrix=view_matrix,
            **warning,
        )
    except ChimeraxUnavailableError as err:
        return jsonify(error=str(err), need_chimerax=True), 503
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except Exception as err:
        logger.exception("landscape volpca animation generate failed")
        return jsonify(error=str(err)), 500


def api_landscape_volpca_save_animations():
    """Persist generated GIF bytes from ``generate_animations`` to disk.

    JSON body: token, out_dir.
    """
    e: DashboardExperiment = g.dashboard_exp
    data = _request_json_dict()
    token = data.get("token")
    if not token or not isinstance(token, str):
        return jsonify(error="Missing token."), 400
    le = int(e.epoch)
    out_dir = data.get("out_dir")
    if out_dir is not None and not isinstance(out_dir, str):
        return jsonify(error="out_dir must be a string or omitted."), 400

    out_dir = (out_dir or "").strip()
    try:
        paths = save_landscape_animations(
            token,
            requested_path(out_dir) if out_dir else None,
            exp=e,
            landscape_epoch=le,
        )
        return jsonify(ok=True, paths=paths)
    except ValueError as err:
        return jsonify(error=str(err)), 400
    except Exception as err:
        logger.exception("landscape volpca save animations failed")
        return jsonify(error=str(err)), 500
