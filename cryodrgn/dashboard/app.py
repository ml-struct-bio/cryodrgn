"""Flask app for the cryoDRGN analysis dashboard.

Route handlers live in :mod:`cryodrgn.dashboard.routes_explorer` and
:mod:`cryodrgn.dashboard.routes_analysis`; this module defines the app factory,
static/template paths, and URL wiring.
"""

from __future__ import annotations

import errno
import logging
import os
import secrets
import signal
import socket
import sys
import uuid

from flask import Flask
from flask.cli import load_dotenv, show_server_banner
from flask.helpers import get_load_dotenv
from werkzeug.serving import (
    LISTEN_QUEUE,
    get_sockaddr,
    is_running_from_reloader,
    make_server,
    select_address_family,
)

from cryodrgn.dashboard.access import (
    TOKEN_ENV,
    access_url,
    install_access_control,
    new_access_token,
)
from cryodrgn.dashboard.bundled_plotly import bundled_plotly_js
from cryodrgn.dashboard.chimerax_animation import (
    close_render_workers,
    reopen_render_workers,
)
from cryodrgn.dashboard.command_builder_cli_help import jinja_arg_display_name
from cryodrgn.dashboard.command_builder_data import (
    arg_is_batch_size_denominated,
    arg_is_epoch_denominated,
    arg_is_image_count,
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
    start_epoch,
    start_epoch_warning,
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
    "serving_socket",
    "DEFAULT_PORT",
    "PORTS_TRIED",
    "_ROUTES",
    "_filter_ui_scatter_max_points",
    "_particle_explorer_scatter_cap_from_env",
    "_particle_explorer_scatter_max_points",
]

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_TEMPLATE_DIR = os.path.join(_THIS_DIR, "templates")
_STATIC_DIR = os.path.join(_THIS_DIR, "static")

#: The port a dashboard serves on when none is asked for, if it is free; else the first
#: free one above it, of ``PORTS_TRIED`` ports in all (``serving_socket``).
DEFAULT_PORT = 5050
PORTS_TRIED = 100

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
    (:mod:`cryodrgn.dashboard.access`); ``cryodrgn dashboard`` always passes one. The
    decode workers and the render processes, ended as an earlier ``run_server`` of this
    process returned, take decodes and renders again.
    """
    decode_workers.reopen()
    reopen_render_workers()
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
    app.jinja_env.filters["arg_is_image_count"] = arg_is_image_count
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
    # The folder it was started in, taken once: it may be removed while it runs.
    try:
        start_folder = os.getcwd()
    except OSError:  # it was removed before
        start_folder = None
    app.config["DASHBOARD_START_FOLDER"] = start_folder

    if command_builder_only:
        base = (
            os.path.abspath(discovery_root)
            if discovery_root is not None
            else start_folder
        )
        app.config["DASHBOARD_DISCOVERY_CWD"] = base

        if discovery_root is not None:
            discovered = discover_analyzed_workdirs(base)
        elif base is not None:  # the runs in the folder it was started in
            discovered = discover_cryodrgn_workdirs(base)
        else:  # that folder was removed before: none to look in
            discovered = []

        if discovery_root is not None and not discovered:
            raise ValueError(
                f"No cryoDRGN analyzed outputs found under {base!r}. Expected a run "
                "folder with z.N.pkl and analyze.N/, or a directory whose immediate "
                "subfolders are such outputs (after `cryodrgn analyze`)."
            )
    else:
        app.config["DASHBOARD_DISCOVERY_CWD"] = app.config["DASHBOARD_START_FOLDER"]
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
        app.config["DASHBOARD_WORKDIR"] = workdir
        app.config["DASHBOARD_KMEANS"] = kmeans
        app.config["DASHBOARD_EPOCHS"] = epochs
        # One whose analysis has its k-means labels written (``start_epoch``).
        start = start_epoch(workdir, epochs, epoch, kmeans)
        app.config["DASHBOARD_START_EPOCH"] = start
        replaced = start_epoch_warning(epochs, epoch, start, kmeans)

        if replaced:  # shown at the command's default verbosity
            logging.getLogger(__name__).warning(replaced)

        # A relative one names a file of the folder it was started in, which is read
        # while the server works in another (``run_server``).
        if filter_plot_inds and start_folder:
            filter_plot_inds = os.path.join(start_folder, filter_plot_inds)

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


def _work_in_a_folder_that_stays(start_folder: str | None) -> None:
    """Make the root of the file system (``decode_workers.FOLDER``, where the decode
    workers start too) the folder this process works in, once the app has taken the
    folder it was started in (``start_folder``).

    The folder it works in must stay while the dashboard runs: what the dashboard starts
    starts in it (a torch built with Intel's MKL cannot be imported in a folder that is
    gone, nor can loky start a render process from one), and numpy's text files look up
    the folder they are read in. The start folder may be removed meanwhile, and so may
    the dashboard's temporary folder (a cleaner of /tmp removes folders left unused for
    days), but not the root. ``python -m`` (loky's render processes) also puts the
    folder it starts in first on ``sys.path``, where a script of the user's named like
    a module of the standard library (a select.py) would be imported in its place: no
    user writes in the root. What is relative to the start folder is made absolute
    first: a ``CHIMERAX_PATH`` with a folder in it; the entries of ``PATH`` (an empty
    one is that folder), where Xvfb and a ChimeraX named alone are looked for, by this
    process and by those it starts, unless ``PATH`` cannot name the start folder; and
    those of ``sys.path`` (``''`` too), where this process and its decode workers find
    the dashboard's code, even one that names nothing there yet, which would otherwise
    name a folder of the root such as /tmp: only the name an editable install puts
    there for its path hook stays as it is (``decode_workers.paths_named_from``).
    """
    chimerax = os.environ.get("CHIMERAX_PATH", "").strip()

    if start_folder and os.sep in chimerax:
        os.environ["CHIMERAX_PATH"] = os.path.join(start_folder, chimerax)

    programs = os.environ.get("PATH")

    # A start folder whose name holds the separator of PATH entries would split each
    # entry made from it in two, the first of them another folder: PATH cannot name it,
    # and is left as it is. An entry that starts with '~' is left too: bash, which runs
    # a script that starts ChimeraX (a CHIMERAX_PATH may name one), takes it from the
    # home folder.
    if start_folder and programs and os.pathsep not in start_folder:
        entries = programs.split(os.pathsep)
        os.environ["PATH"] = os.pathsep.join(
            entry if entry.startswith("~") else os.path.join(start_folder, entry)
            for entry in entries
        )

    if start_folder:
        sys.path[:] = decode_workers.paths_named_from(start_folder, sys.path)

    try:
        os.chdir(decode_workers.FOLDER)
    except OSError as err:  # it serves on from where it is
        logging.getLogger(__name__).warning(
            "Could not move into %s: %s", decode_workers.FOLDER, err
        )


def _listening(host: str, port: int) -> socket.socket:
    """A socket bound to ``port`` of the address of ``host`` and listening, bound as
    Werkzeug's server binds its own: with ``SO_REUSEADDR``, so that a port is free whose
    connections still linger (TIME_WAIT) after the dashboard that served them stopped.
    """
    family = select_address_family(host, port)
    sock = socket.socket(family, socket.SOCK_STREAM)
    try:
        sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        sock.bind(get_sockaddr(host, port, family))
        sock.listen(LISTEN_QUEUE)
    except BaseException:
        sock.close()
        raise

    return sock


def _cannot_serve(host: str, port: int, err: OSError) -> SystemExit:
    """The end of a dashboard that cannot serve on ``port`` of ``host``, with why."""
    if err.errno == errno.EADDRINUSE:
        return SystemExit(
            f"Port {port} is in use on {host}: choose another port with --port, or "
            f"leave out --port to take the first free port from {DEFAULT_PORT} up."
        )

    return SystemExit(f"Cannot serve on port {port} of {host}: {err.strerror or err}.")


def serving_socket(
    host: str, port: int | None = None, debug: bool = False
) -> socket.socket:
    """The socket a dashboard serves on, bound and listening before its link is printed:
    the link names the port it serves on, no other process can take that port meanwhile,
    and a browser that comes before the dashboard serves waits until it does.

    It is ``port`` of the address of ``host`` (0: a port the system chooses), or, with
    None, the first free one from ``DEFAULT_PORT`` up, of ``PORTS_TRIED`` at most. A
    port that is in use, or that cannot be served on for another reason, ends the
    process with the reason (``SystemExit``), as Werkzeug's server did. With ``debug``,
    in the process that Werkzeug's reloader started to serve, it is the socket that the
    first process bound and handed over (``_serve``).
    """
    if debug and is_running_from_reloader() and "WERKZEUG_SERVER_FD" in os.environ:
        return socket.socket(fileno=int(os.environ["WERKZEUG_SERVER_FD"]))

    if host.startswith("unix://"):  # where Werkzeug's server would take a Unix socket
        raise SystemExit(f"Cannot serve on {host}: the dashboard serves on a TCP port.")

    if port is not None:
        if not 0 <= port <= 65535:
            raise SystemExit(f"Port {port} is not a port number (0 to 65535).")

        try:
            return _listening(host, port)
        except OSError as err:
            raise _cannot_serve(host, port, err) from None

    last = min(DEFAULT_PORT + PORTS_TRIED, 65536) - 1
    for candidate in range(DEFAULT_PORT, last + 1):
        try:
            return _listening(host, candidate)
        except OSError as err:
            if err.errno != errno.EADDRINUSE:
                raise _cannot_serve(host, candidate, err) from None

    raise SystemExit(
        f"Ports {DEFAULT_PORT} to {last} are all in use on {host}: choose a free port "
        "with --port."
    )


def _serve(app: Flask, sock: socket.socket, host: str, debug: bool) -> None:
    """Serve ``app`` on ``sock`` (``serving_socket``) as Flask's ``app.run`` serves it
    with Werkzeug's ``run_simple``, which binds a socket of its own: threaded, with the
    banner and the startup log, and with ``debug`` Werkzeug's debugger and its reloader.
    The reloader starts the command line again in a process that serves on the socket,
    handed over as it hands over Werkzeug's own (``WERKZEUG_SERVER_FD``): the port the
    first process printed. ``sock`` itself is closed, as the server has a copy of it.
    """
    try:
        app.debug = bool(debug)
        show_server_banner(app.debug, app.name)
        served = app

        if debug:
            from werkzeug.debug import DebuggedApplication

            served = DebuggedApplication(app, evalex=True)
            served.trusted_hosts.append(host)

        port = sock.getsockname()[1]
        server = make_server(host, port, served, threaded=True, fd=sock.fileno())
    finally:
        sock.close()

    try:
        if not is_running_from_reloader():
            server.log_startup()
            logging.getLogger("werkzeug").info("Press CTRL+C to quit")

        if not debug:
            server.serve_forever()

            return

        from werkzeug._reloader import run_with_reloader

        # Only the first process hands it over: in the others it would reach the
        # processes they start (decode workers, render processes).
        if not is_running_from_reloader():
            server.socket.set_inheritable(True)
            os.environ["WERKZEUG_SERVER_FD"] = str(server.fileno())

        run_with_reloader(server.serve_forever)
    finally:
        server.server_close()


def run_server(
    workdir: str | None,
    epoch: int = -1,
    kmeans: int = -1,
    plot_inds: str | None = None,
    host: str = "127.0.0.1",
    port: int | None = None,
    debug: bool = False,
    cpus: int = 4,
    discovery_root: str | None = None,
    access_token: str | None = None,
    sock: socket.socket | None = None,
) -> None:
    """Entry point for ``cryodrgn dashboard``: threaded Werkzeug development server.

    It serves on ``sock``, a socket bound to the address of ``host`` and listening,
    which ``cryodrgn dashboard`` binds before it prints the link (``serving_socket``),
    and closes it as it stops serving (the caller closes it if the run cannot be
    loaded). Without one it binds one itself once the run is loaded, for ``port``: None
    for the first free port from ``DEFAULT_PORT`` up, 0 for one the system chooses. A
    port in use ends the process with the reason. Without ``access_token`` a new one is
    made, and the link that carries it, to the port served, is logged. With ``debug``,
    the process in which Werkzeug's reloader runs the command line again serves on the
    same socket, with the same token (``CRYODRGN_DASHBOARD_TOKEN``).
    It serves from the root of the file system, not from the folder it was started in
    (except with ``debug``), and goes back to that folder when it returns, with
    ``sys.path``, ``PATH`` and ``CHIMERAX_PATH`` as it found them. A relative path that
    a request names is still taken from the folder it was started in. The move is the
    whole process's: a program that runs it in a thread of its own works in the root
    too while it serves, where a relative path it opens names a file of the root, and a
    file it writes there is refused. As it returns it ends the decode workers and the
    render processes, and refuses more until a dashboard is made again in this process
    (a program may run it again, or make one with ``create_app``), which takes decodes
    and renders again.
    """
    # As Flask's app.run took them: no host is 127.0.0.1, and a port may be text.
    host = host or "127.0.0.1"
    port = None if port is None else int(port)
    sweep_stale_tempdirs()
    _exit_cleanly_on_termination_signals()
    # Given back as it returns. Taken before the .env file of the start folder is read,
    # which may name one.
    chimerax = os.environ.get("CHIMERAX_PATH")
    # Logged once the port it names is bound.
    log_the_link = not access_token

    if log_the_link:
        access_token = new_access_token()
    app = create_app(
        workdir=workdir,
        epoch=epoch,
        kmeans=kmeans,
        filter_plot_inds=plot_inds,
        cpus=cpus,
        discovery_root=discovery_root,
        access_token=access_token,
    )

    # Flask's run reads the .env and .flaskenv files (with python-dotenv) of the folder
    # this process is in, or of the nearest folder above it that has one: here those
    # of the folder it was started in are read, and never those of the folder it moves
    # to.
    if app.config["DASHBOARD_START_FOLDER"] and get_load_dotenv():
        load_dotenv()

    # What the move changes, given back as it returns.
    paths, programs = sys.path[:], os.environ.get("PATH")
    # Given back as it returns too: with --debug the token is handed over through it.
    named_token = os.environ.get(TOKEN_ENV)

    # Not with --debug: its reloader starts the command line again in the folder this
    # process is in, where the paths typed on it would name other files.
    if not debug:
        _work_in_a_folder_that_stays(app.config["DASHBOARD_START_FOLDER"])

    try:
        if sock is None:  # none bound before, as a program may call it
            sock = serving_socket(host, port, debug)

        if log_the_link and not (debug and is_running_from_reloader()):
            link = access_url(host, sock.getsockname()[1], "/", access_token)
            logging.getLogger(__name__).warning("Dashboard link: %s", link)

        # With --debug, Werkzeug's reloader runs the command line again in a process
        # that serves on the same socket: there the token is this one too
        # (``new_access_token``), so that the link printed here opens the dashboard.
        if debug:
            os.environ[TOKEN_ENV] = access_token

        _serve(app, sock, host, debug)
    finally:  # Ctrl-C, SIGTERM, SIGHUP: decodes and renders under way end now
        if sock is not None:  # no browser waits on a port it no longer serves
            sock.close()

        decode_workers.close()
        close_render_workers()
        # A program that called it goes on as it was: '' and the relative entries of
        # sys.path and PATH name the folder it is in again, and CHIMERAX_PATH is as it
        # was before the move made it absolute or a page chose a ChimeraX.
        sys.path[:] = paths

        if programs is not None:
            os.environ["PATH"] = programs

        if chimerax is None:
            os.environ.pop("CHIMERAX_PATH", None)
        else:
            os.environ["CHIMERAX_PATH"] = chimerax

        if named_token is None:
            os.environ.pop(TOKEN_ENV, None)
        else:
            os.environ[TOKEN_ENV] = named_token

        try:  # a program that called it goes on in the folder it called it from
            os.chdir(app.config["DASHBOARD_START_FOLDER"])
        except (OSError, TypeError):  # removed meanwhile, or before it started (None)
            pass
