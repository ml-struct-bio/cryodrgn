"""Flask app for the cryoDRGN analysis dashboard.

Route handlers live in :mod:`cryodrgn.dashboard.routes_explorer` and
:mod:`cryodrgn.dashboard.routes_analysis`; this module defines the app factory,
static/template paths, and URL wiring.
"""

from __future__ import annotations

import logging
import os
import secrets
import signal
import uuid

from flask import Flask

from cryodrgn.dashboard.access import (
    access_url,
    install_access_control,
    new_access_token,
)
from cryodrgn.dashboard.bundled_plotly import bundled_plotly_js
from cryodrgn.dashboard.chimerax_animation import close_render_workers
from cryodrgn.dashboard.command_builder_cli_help import jinja_arg_display_name
from cryodrgn.dashboard.command_builder_data import (
    arg_is_batch_size_denominated,
    arg_is_epoch_denominated,
    arg_is_num_epochs,
    arg_show_display_name,
)
from cryodrgn.dashboard.context import (
    abbrev_middle,
    nav_interface_title,
    api_set_chimerax_path,
    api_set_epoch,
    api_set_workdir,
    bind_dashboard_exp,
    discover_cryodrgn_workdirs,
    inject_meta,
    inject_meta_command_builder_only,
)
from cryodrgn.dashboard import decode_workers
from cryodrgn.dashboard.data import discover_analyzed_workdirs, list_z_epochs
from cryodrgn.dashboard.tempdirs import sweep_stale_tempdirs

# Scatter caps: re-exported for tests that
# use ``from cryodrgn.dashboard import app`` (logic in route_helpers).
from cryodrgn.dashboard import routes_analysis as ra
from cryodrgn.dashboard import routes_explorer as re
from cryodrgn.dashboard.route_helpers import (
    _filter_ui_scatter_max_points,
    _particle_explorer_scatter_cap_from_env,
    _particle_explorer_scatter_max_points,
)

__all__ = [
    "create_app",
    "run_server",
    "_ROUTES",
    "_filter_ui_scatter_max_points",
    "_particle_explorer_scatter_cap_from_env",
    "_particle_explorer_scatter_max_points",
]

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_TEMPLATE_DIR = os.path.join(_THIS_DIR, "templates")
_STATIC_DIR = os.path.join(_THIS_DIR, "static")

# App factory + route table
# ---------------------------------------------------------------------------


# Route table: (path, view_func, methods)
# Single-method routes use GET/POST directly instead of tuple for brevity
_ROUTES = (
    ("/vendor/plotly.min.js", bundled_plotly_js, "GET"),
    ("/api/set_epoch", api_set_epoch, "POST"),
    ("/api/set_workdir", api_set_workdir, "POST"),
    ("/api/set_chimerax_path", api_set_chimerax_path, "POST"),
    ("/", re.index, "GET"),
    ("/command-builder", re.command_builder_page, "GET"),
    ("/abinit-builder", re.abinit_builder_redirect, "GET"),
    ("/filter", re.filter_page_redirect, "GET"),
    ("/api/save_selection", re.api_save_selection, "POST"),
    ("/api/load_covariate_pkl", re.api_load_covariate_pkl, "POST"),
    ("/api/covariate_threshold_rows", re.api_covariate_threshold_rows, "POST"),
    ("/api/covariate_legend_context", re.api_covariate_legend_context, "POST"),
    ("/explorer", re.explorer, "GET"),
    ("/volume-viewer", re.volume_viewer_page, "GET"),
    ("/api/explorer_volume_media", re.api_explorer_volume_media, "POST"),
    (
        "/api/volume_viewer/analyze_volumes",
        re.api_volume_viewer_analyze_volumes,
        "GET",
    ),
    (
        "/api/volume_viewer/analyze_markers",
        re.api_volume_viewer_analyze_markers,
        "GET",
    ),
    (
        "/api/volume_viewer/analyze_volume",
        re.api_volume_viewer_analyze_volume,
        "GET",
    ),
    (
        "/api/volume_viewer/analyze_volumes_batch",
        re.api_volume_viewer_analyze_volumes_batch,
        "POST",
    ),
    (
        "/api/volume_viewer/analyze_volumes_chimerax_batch",
        re.api_volume_viewer_analyze_volumes_chimerax_batch,
        "POST",
    ),
    ("/api/volume_viewer/decode", re.api_volume_viewer_decode, "POST"),
    ("/api/scatter", re.api_scatter, "GET"),
    ("/latent-3d", re.latent_3d_page, "GET"),
    ("/landscape-full-3d", re.landscape_full_3d_page, "GET"),
    ("/api/scatter3d_z", re.api_scatter3d_z, ("GET", "POST")),
    (
        "/api/scatter3d_z_landscape_full",
        re.api_scatter3d_z_landscape_full,
        ("GET", "POST"),
    ),
    ("/api/latent3d_preview.png", re.api_latent3d_preview_png, "GET"),
    (
        "/api/latent3d_plot_gif_from_png_frames",
        re.api_latent3d_plot_gif_from_png_frames,
        "POST",
    ),
    (
        "/api/latent3d_landscape_full_discrete_gif",
        re.api_latent3d_landscape_full_discrete_gif,
        "POST",
    ),
    ("/api/latent3d_discrete_gif", re.api_latent3d_discrete_gif, "POST"),
    ("/api/preview_montage", re.api_preview_montage, "GET"),
    ("/api/particle_tilt_image", re.api_particle_tilt_image, "GET"),
    ("/api/preload_images", re.api_preload_images, ("GET", "POST")),
    ("/pairplot", ra.pairplot_page, "GET"),
    ("/api/pairplot", ra.api_pairplot, "POST"),
    ("/api/save_pairplot_png", ra.api_save_pairplot_png, "POST"),
    ("/trajectory", ra.trajectory_creator_page, "GET"),
    ("/api/trajectory_volumes", ra.api_trajectory_volumes, "POST"),
    (
        "/api/trajectory_volumes_decode_progress",
        ra.api_trajectory_volumes_decode_progress,
        "GET",
    ),
    (
        "/api/trajectory_volumes_partial",
        ra.api_trajectory_volumes_partial,
        "GET",
    ),
    ("/api/trajectory_coords", ra.api_trajectory_coords, "POST"),
    ("/api/trajectory_save_zpath", ra.api_trajectory_save_zpath, "POST"),
    ("/api/trajectory_save_volumes", ra.api_trajectory_save_volumes, "POST"),
    ("/api/trajectory_save_gif", ra.api_trajectory_save_gif, "POST"),
    ("/api/trajectory_import_anchors", ra.api_trajectory_import_anchors, "POST"),
    ("/api/list_server_files", ra.api_list_server_files, "GET"),
    ("/api/trajectory_kmeans_centers", ra.api_trajectory_kmeans_centers, "POST"),
    ("/api/trajectory_random_indices", ra.api_trajectory_random_indices, "POST"),
    ("/api/default_trajectory_endpoints", ra.api_default_trajectory_endpoints, "GET"),
    ("/landscape-volpca", ra.landscape_volpca_page, "GET"),
    ("/api/landscape_volpca/meta", ra.api_landscape_volpca_meta, "GET"),
    ("/api/landscape_volpca/scatter", ra.api_landscape_volpca_scatter, "GET"),
    (
        "/api/landscape_volpca/generate_animations",
        ra.api_landscape_volpca_generate_animations,
        "POST",
    ),
    (
        "/api/landscape_volpca/save_animations",
        ra.api_landscape_volpca_save_animations,
        "POST",
    ),
)


def create_app(
    workdir: str | None,
    epoch: int = -1,
    kmeans: int = -1,
    filter_plot_inds: str | None = None,
    cpus: int = 4,
    discovery_root: str | None = None,
    access_token: str | None = None,
) -> Flask:
    """Construct the Flask app: config, discovery mode, ``before_request``, routes.

    With ``access_token`` every request but those for package files must carry it
    (:mod:`cryodrgn.dashboard.access`); ``cryodrgn dashboard`` always passes one.
    """
    app = Flask(
        __name__,
        template_folder=_TEMPLATE_DIR,
        static_folder=_STATIC_DIR,
        static_url_path="/static",
    )
    app.jinja_env.filters["abbrev_middle"] = abbrev_middle
    app.jinja_env.filters["nav_interface_title"] = nav_interface_title
    app.jinja_env.filters["arg_is_epoch_denominated"] = arg_is_epoch_denominated
    app.jinja_env.filters[
        "arg_is_batch_size_denominated"
    ] = arg_is_batch_size_denominated
    app.jinja_env.filters["arg_is_num_epochs"] = arg_is_num_epochs
    app.jinja_env.filters["arg_display_name"] = jinja_arg_display_name
    app.jinja_env.filters["arg_show_display_name"] = arg_show_display_name
    app.config["PRELOAD_CPUS"] = max(1, cpus)
    # Signs the session cookie. It used to default to a constant, with which anyone
    # could forge a session (and so point the dashboard at another run folder).
    app.secret_key = os.environ.get("CRYODRGN_DASHBOARD_SECRET") or secrets.token_hex(
        32
    )
    # Invalidates Flask session epoch when the dashboard process restarts so CLI
    # ``--epoch`` matches the first load (see :func:`resolve_epoch`).
    app.config["DASHBOARD_SESSION_BOOT_ID"] = str(uuid.uuid4())
    app.config["DASHBOARD_CHIMERAX_BOOT_ENV_SET"] = bool(
        os.environ.get("CHIMERAX_PATH", "").strip()
    )
    command_builder_only = workdir is None
    app.config["COMMAND_BUILDER_ONLY"] = command_builder_only

    if command_builder_only:
        base = (
            os.path.abspath(discovery_root)
            if discovery_root is not None
            else os.getcwd()
        )
        app.config["DASHBOARD_DISCOVERY_CWD"] = base
        discovered = (
            discover_analyzed_workdirs(base)
            if discovery_root is not None
            else discover_cryodrgn_workdirs(base)
        )
        if discovery_root is not None and not discovered:
            raise ValueError(
                f"No cryoDRGN analyzed outputs found under {base!r}. Expected a run "
                "folder with z.N.pkl and analyze.N/, or a directory whose immediate "
                "subfolders are such outputs (after `cryodrgn analyze`)."
            )
    else:
        app.config["DASHBOARD_DISCOVERY_CWD"] = os.getcwd()
        discovered = []
    app.config["DASHBOARD_DISCOVERED_WORKDIRS"] = discovered
    app.config["DASHBOARD_DISCOVERY_BOOT_ID"] = (
        str(uuid.uuid4()) if command_builder_only and discovered else None
    )
    if access_token:
        install_access_control(app, access_token)
    app.before_request(bind_dashboard_exp)

    if command_builder_only:
        app.config["DASHBOARD_WORKDIR"] = None
        app.config["DASHBOARD_KMEANS"] = -1
        app.config["DASHBOARD_EPOCHS"] = [0]
        app.config["DASHBOARD_START_EPOCH"] = 0
        app.config["FILTER_PLOT_INDS"] = None
        app.context_processor(inject_meta_command_builder_only)
    else:
        workdir = os.path.abspath(workdir)
        epochs = list_z_epochs(workdir)
        if not epochs:
            raise ValueError(
                f"No analyzed epochs under {workdir!r} — need z.N.pkl and analyze.N/ "
                "(run `cryodrgn analyze` first)."
            )
        start_epoch = epoch if epoch != -1 else max(epochs)
        if start_epoch not in epochs:
            start_epoch = max(epochs)
        app.config["DASHBOARD_WORKDIR"] = workdir
        app.config["DASHBOARD_KMEANS"] = kmeans
        app.config["DASHBOARD_EPOCHS"] = epochs
        app.config["DASHBOARD_START_EPOCH"] = start_epoch
        app.config["FILTER_PLOT_INDS"] = filter_plot_inds
        app.context_processor(inject_meta)

    for rule, view_func, methods in _ROUTES:
        method_list = [methods] if isinstance(methods, str) else list(methods)
        app.add_url_rule(rule, view_func=view_func, methods=method_list)

    return app


def _exit_cleanly_on_termination_signals() -> None:
    """Turn SIGTERM / SIGHUP into a normal interpreter exit.

    Their default action ends the process without running ``atexit`` hooks, which
    is what removes the temporary volume folders and stops the virtual display.
    Ctrl-C already exits normally. A signal that is being ignored stays ignored,
    so a dashboard started under ``nohup`` still survives a hangup.
    """

    def _exit(signum, _frame) -> None:
        raise SystemExit(128 + signum)

    for name in ("SIGTERM", "SIGHUP"):
        sig = getattr(signal, name, None)
        if sig is None:
            continue
        try:
            if signal.getsignal(sig) is signal.SIG_DFL:
                signal.signal(sig, _exit)
        except (ValueError, OSError):
            # Not the main thread, or the platform does not allow it.
            pass


def run_server(
    workdir: str | None,
    epoch: int = -1,
    kmeans: int = -1,
    plot_inds: str | None = None,
    host: str = "127.0.0.1",
    port: int = 5050,
    debug: bool = False,
    cpus: int = 4,
    discovery_root: str | None = None,
    access_token: str | None = None,
) -> None:
    """Entry point for ``cryodrgn dashboard``: threaded Werkzeug development server.

    Without ``access_token`` a new one is made and the link that carries it is logged.
    """
    sweep_stale_tempdirs()
    _exit_cleanly_on_termination_signals()
    if not access_token:
        access_token = new_access_token()
        logging.getLogger(__name__).warning(
            "Dashboard link: %s", access_url(host, port, "/", access_token)
        )
    app = create_app(
        workdir=workdir,
        epoch=epoch,
        kmeans=kmeans,
        filter_plot_inds=plot_inds,
        cpus=cpus,
        discovery_root=discovery_root,
        access_token=access_token,
    )

    try:
        app.run(host=host, port=port, debug=debug, threaded=True)
    finally:  # Ctrl-C, SIGTERM, SIGHUP: decodes and renders under way end now
        decode_workers.close()
        close_render_workers()
