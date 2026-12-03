"""Launch a local web dashboard for cryoDRGN interactive analyses.

The dashboard opens in your browser with a particle explorer (scatter, selection,
optional thumbnails), pairwise latent panels, the 3-D Latent Space Visualizer, and a command builder.

Example
-------
$ cryodrgn dashboard
$ cryodrgn dashboard 00_trainvae
$ cryodrgn dashboard 00_trainvae --epoch 30 --port 8080
$ cryodrgn dashboard 00_trainvae --image-viewer
$ cryodrgn dashboard 00_trainvae --particle --filter-max 10000
$ cryodrgn dashboard experiments/   # parent folder: discover analyzed run subfolders

The command prints the dashboard's link and opens it. The link carries an access token
that changes with every launch (``CRYODRGN_DASHBOARD_TOKEN`` fixes it): other users of the
machine can reach the port, but not the dashboard. It serves on port 5050, or, when
another program holds 5050, on the first free port above it, which it names before the
link; --port chooses the port. When the dashboard runs on a remote node, forward the
port it serves on (``ssh -L 5050:localhost:5050 <node>`` for 5050) and open the printed
link.
"""

from __future__ import annotations

import os
import argparse
import logging
import shutil
import subprocess
import sys
import webbrowser
from threading import Timer
from werkzeug.serving import is_running_from_reloader
from cryodrgn.dashboard import app as dashboard_app
from cryodrgn.dashboard.access import access_url, new_access_token
from cryodrgn.dashboard.context import check_k_means_computed
from cryodrgn.dashboard.data import list_z_epochs
from cryodrgn.dashboard.app import run_server, serving_socket

logger = logging.getLogger(__name__)

_IDE_BROWSER_MARKERS = (
    "vscode",
    "cursor",
    "code-insiders",
    "vscodium",
)


def _browser_env_looks_like_ide() -> bool:
    browser = os.environ.get("BROWSER", "").lower()
    if not browser:
        return False
    return any(m in browser for m in _IDE_BROWSER_MARKERS)


def should_auto_open_browser() -> bool:
    """Whether ``cryodrgn dashboard`` should spawn a browser tab on startup.

    Cursor/VS Code terminals often set ``BROWSER`` to a Node helper that prints
    deprecation noise and fails to connect to an IPC socket on batch nodes.
    Set ``CRYODRGN_DASHBOARD_OPEN_BROWSER=1`` to force open, ``0`` to skip.
    """
    override = os.environ.get("CRYODRGN_DASHBOARD_OPEN_BROWSER", "").strip().lower()
    if override in ("0", "false", "no", "off"):
        return False
    if override in ("1", "true", "yes", "on"):
        return True
    if _browser_env_looks_like_ide():
        return False
    if os.environ.get("SSH_CONNECTION") and not os.environ.get("DISPLAY"):
        return False
    return True


def _open_dashboard_link(link: str) -> None:
    """Open ``link`` without leaking IDE browser-helper stderr to the terminal."""
    env_browser = os.environ.get("BROWSER")
    try:
        if env_browser and _browser_env_looks_like_ide():
            os.environ.pop("BROWSER", None)
        if sys.platform == "darwin" and shutil.which("open"):
            subprocess.run(
                ["open", link],
                check=False,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                timeout=15,
            )
            return
        if sys.platform.startswith("linux") and shutil.which("xdg-open"):
            subprocess.run(
                ["xdg-open", link],
                check=False,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                timeout=15,
            )
            return
        webbrowser.open(link)
    except Exception:
        logger.debug("Could not open browser for dashboard link", exc_info=True)
    finally:
        if env_browser is not None:
            os.environ["BROWSER"] = env_browser


def _non_negative_int(value: str) -> int:
    """Argparse type for ``--cpus``: reject negatives and non-integers."""
    try:
        ivalue = int(value)
    except (TypeError, ValueError) as err:
        raise argparse.ArgumentTypeError(
            f"invalid CPU count {value!r}: must be a non-negative integer"
        ) from err
    if ivalue < 0:
        raise argparse.ArgumentTypeError(
            f"invalid CPU count {ivalue}: must be a non-negative integer"
        )
    return ivalue


def _configure_dashboard_logging(verbosity: int) -> None:
    """Configure dashboard-related logger levels from ``-v`` count.

    Levels:
    - 0 (default): quiet; suppress werkzeug internal/request chatter.
    - 1 (``-v``): dashboard info logs.
    - 2 (``-vv``): dashboard debug logs.
    - 3+ (``-vvv``): include werkzeug debug logs.
    """

    verbosity = max(0, int(verbosity or 0))
    if verbosity <= 0:
        dashboard_level = logging.WARNING
        web_level = logging.WARNING
    elif verbosity == 1:
        dashboard_level = logging.INFO
        web_level = logging.WARNING
    elif verbosity == 2:
        dashboard_level = logging.DEBUG
        web_level = logging.INFO
    else:
        dashboard_level = logging.DEBUG
        web_level = logging.DEBUG

    root = logging.getLogger()
    if not root.handlers:
        logging.basicConfig(
            level=min(dashboard_level, web_level),
            format="%(levelname)s:%(name)s:%(message)s",
        )

    logging.getLogger("cryodrgn.dashboard").setLevel(dashboard_level)
    logging.getLogger(__name__).setLevel(dashboard_level)
    # Default suppression target requested by user.
    logging.getLogger("werkzeug").setLevel(web_level)
    logging.getLogger("werkzeug._internal").setLevel(web_level)


def add_args(parser: argparse.ArgumentParser) -> None:

    parser.add_argument(
        "outdir",
        nargs="?",
        default=None,
        type=os.path.abspath,
        help="experiment output directory (optional; omit for command-builder-only launch mode)",
    )
    parser.add_argument(
        "--epoch",
        "-e",
        type=int,
        default=-1,
        help="train epoch to load (default: latest epoch with analyze.N/ output)",
    )
    parser.add_argument(
        "--kmeans",
        "-k",
        type=int,
        default=-1,
        help="k-means folder kmeansK to use (default: first found under analyze.*)",
    )
    parser.add_argument(
        "--plot-inds",
        type=os.path.abspath,
        default=None,
        help="optional path to indices.pkl to pre-highlight on the particle explorer",
    )
    parser.add_argument(
        "--filter-max-points",
        "--filter-max",
        type=int,
        default=None,
        metavar="N",
        dest="filter_max_points",
        help=(
            "max particles drawn in the web filter scatter (default 500000; "
            "clamped 50k–2M; same as env CRYODRGN_DASHBOARD_FILTER_MAX_POINTS)"
        ),
    )
    parser.add_argument(
        "--host",
        type=str,
        default="127.0.0.1",
        help="bind address (default: %(default)s)",
    )
    parser.add_argument(
        "--port",
        "-p",
        type=int,
        default=None,
        help=(
            f"port for the dashboard server (default: {dashboard_app.DEFAULT_PORT}, or "
            "the first free port above it when it is in use); a port given that is in "
            "use is refused"
        ),
    )
    parser.add_argument(
        "--no-browser",
        action="store_true",
        help="do not open a browser tab automatically",
    )
    view = parser.add_mutually_exclusive_group()
    view.add_argument(
        "--particle-selection",
        "--filter",
        "--image-viewer",
        action="store_true",
        dest="particle_selection",
        help="open the particle explorer instead of the launch menu",
    )
    view.add_argument(
        "--pair-grid",
        action="store_true",
        help="open the pairwise latent grid instead of the launch menu",
    )
    view.add_argument(
        "--three-dimensional",
        action="store_true",
        help="open the 3-D Latent Space Visualizer instead of the launch menu",
    )
    view.add_argument(
        "--command-builder",
        action="store_true",
        help="open the command builder instead of the launch menu",
    )
    view.add_argument(
        "--trajectory-creator",
        action="store_true",
        help="open the trajectory creator instead of the launch menu",
    )
    view.add_argument(
        "--sketch-explorer",
        action="store_true",
        help="open the sketched landscape explorer instead of the launch menu",
    )
    view.add_argument(
        "--landscape-three-dimensional",
        action="store_true",
        help="open the landscape 3D visualizer instead of the launch menu",
    )
    view.add_argument(
        "--volume-viewer",
        action="store_true",
        help="open the trajectory creator (integrated volume display) instead of the launch menu",
    )

    parser.add_argument(
        "--cpus",
        "-c",
        type=_non_negative_int,
        default=4,
        metavar="N",
        help=(
            "CPU cores for image-cache generation and ChimeraX parallel renders "
            "(non-negative integer; default: %(default)s)"
        ),
    )
    parser.add_argument(
        "--debug",
        action="store_true",
        help="Flask debug mode (reloads; not for production)",
    )
    parser.add_argument(
        "--verbose",
        "-v",
        action="count",
        default=0,
        help=(
            "increase dashboard log verbosity (repeat: -v info, -vv debug, "
            "-vvv includes werkzeug internals)"
        ),
    )


def main(args: argparse.Namespace) -> None:
    _configure_dashboard_logging(args.verbose)

    if args.filter_max_points is not None:
        os.environ["CRYODRGN_DASHBOARD_FILTER_MAX_POINTS"] = str(args.filter_max_points)

    outdir = args.outdir
    discovery_root: str | None = None
    if outdir is not None:
        outdir = os.path.abspath(outdir)
        if not os.path.isdir(outdir):
            raise ValueError(f"Not a directory: {outdir!r}")
        if not list_z_epochs(outdir):
            discovery_root = outdir
            outdir = None

    command_builder_only = outdir is None

    # Refused before the link is printed and a browser is asked to open it: the start
    # of the server (``create_app``) refuses it too, but only after that.
    if not command_builder_only:
        check_k_means_computed(outdir, args.kmeans)

    view_paths = {
        "particle_selection": "/explorer",
        "pair_grid": "/pairplot",
        "three_dimensional": "/latent-3d",
        "command_builder": "/command-builder",
        "trajectory_creator": "/trajectory",
        "sketch_explorer": "/landscape-volpca",
        "landscape_three_dimensional": "/landscape-full-3d",
        "volume_viewer": "/trajectory",
    }
    experiment_views = set(view_paths) - {"command_builder"}
    if command_builder_only and any(getattr(args, f, False) for f in experiment_views):
        raise ValueError(
            "Dashboard views that require experiment data need an output directory. "
            "Use `cryodrgn dashboard <outdir>` for explorer/pair-grid/3D/trajectory."
        )
    initial_path = next(
        (p for flag, p in view_paths.items() if getattr(args, flag, False)),
        "/",
    )

    access_token = new_access_token()
    # An empty host is 127.0.0.1, as Flask's app.run took it, not every address.
    args.host = args.host or "127.0.0.1"
    # Bound before the link is printed: the link names the port served, no other
    # process can take that port meanwhile, and a port asked for that is in use is
    # refused before a link is printed or a browser is asked to open one.
    sock = serving_socket(args.host, args.port, args.debug)
    port = sock.getsockname()[1]
    link = access_url(args.host, port, initial_path, access_token)

    # With --debug, Werkzeug's reloader runs the command line again in a process that
    # serves on the same socket, with the same token: there the link is not printed or
    # opened again, as the first process did both.
    if not (args.debug and is_running_from_reloader()):
        if args.port is None and port != dashboard_app.DEFAULT_PORT:
            print(
                f"Port {dashboard_app.DEFAULT_PORT} is in use: the dashboard serves on "
                f"port {port} instead (the port to forward over ssh).",
                flush=True,
            )
        # Printed whatever the verbosity: the link is the only way in.
        print(f"cryoDRGN dashboard: {link}", flush=True)

        if args.host not in ("127.0.0.1", "localhost", "::1"):
            print(
                f"Listening on {args.host}: anyone who can reach this machine and has "
                "the link can use the dashboard, and the connection is not encrypted.",
                flush=True,
            )

        if not args.no_browser and should_auto_open_browser():

            def _open() -> None:
                _open_dashboard_link(link)

            Timer(1.0, _open).start()

    if command_builder_only:
        if discovery_root is not None:
            logger.info(
                "Starting dashboard (discover runs under %s) at http://%s:%s%s",
                discovery_root,
                args.host,
                port,
                initial_path,
            )
        else:
            logger.info(
                "Starting dashboard in command-builder-only mode at http://%s:%s%s",
                args.host,
                port,
                initial_path,
            )
    else:
        logger.info(
            "Starting dashboard for %s (epoch=%s) at http://%s:%s%s",
            outdir,
            args.epoch,
            args.host,
            port,
            initial_path,
        )

    with sock:  # closed too when the run cannot be loaded
        run_server(
            workdir=outdir,
            epoch=args.epoch,
            kmeans=args.kmeans,
            plot_inds=args.plot_inds,
            host=args.host,
            port=port,
            debug=args.debug,
            cpus=args.cpus,
            discovery_root=discovery_root,
            access_token=access_token,
            sock=sock,
        )
