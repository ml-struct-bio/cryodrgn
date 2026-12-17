"""Workdir / epoch resolution, caches, and Jinja template context injectors.

This module owns the long-lived per-app state: which run and epoch the user is
viewing, which workdirs the command-builder page should list, and the context
dictionaries used by every rendered template. The HTTP views in :mod:`app`
read everything through these helpers so cache invalidation stays centralised.
"""

from __future__ import annotations

import datetime
import os
import re
import shlex
from pathlib import Path

import yaml
from flask import Flask, current_app, g, jsonify, redirect, request, session, url_for

from cryodrgn.dashboard.command_builder_cli_help import load_command_module_docstrings
from cryodrgn.dashboard.command_builder_data import (
    COMMAND_BUILDER_COMMAND_KEYS,
    COMMAND_BUILDER_REQUIRED_FIELD_TITLES,
    COMMAND_BUILDER_SCHEMA,
    default_outdir_for_command,
)
from cryodrgn.dashboard.data import DashboardExperiment, list_z_epochs
from cryodrgn.dashboard.experiment_store import EXPERIMENT_STORE, has_k_means_labels

# ---------------------------------------------------------------------------
# Template helpers (version / epoch stamp)
# ---------------------------------------------------------------------------


def _cryodrgn_version_context() -> dict[str, str]:
    """Installed package version for nav (full string in tooltips)."""
    try:
        from cryodrgn import __version__ as ver  # type: ignore[attr-defined]
    except Exception:
        ver = "unknown"
    ver = str(ver).strip() or "unknown"
    short = ver.split("+", 1)[0].strip() if "+" in ver else ver
    return {"cryodrgn_version": ver, "cryodrgn_version_short": short}


def _epoch_output_stamp(workdir: str, epoch: int) -> tuple[str | None, str | None]:
    """Human-readable stamp from ``analyze.N`` directory mtime (local time)."""
    if not workdir:
        return None, None
    try:
        ep = int(epoch)
    except (TypeError, ValueError):
        return None, None
    path = os.path.join(workdir, f"analyze.{ep}")
    if not os.path.isdir(path):
        return None, None
    try:
        m = os.path.getmtime(path)
    except OSError:
        return None, None
    dt_local = datetime.datetime.fromtimestamp(m)
    short = dt_local.strftime("%Y-%m-%d %H:%M")
    title = f"{path} — last modified {short} (local time)"
    return short, title


# train_vae logs ``logger.info(f"cryoDRGN {__version__}")`` early in ``run.log``.
# The first line is usually ``sys.argv`` (``.../cryodrgn train_vae ...``); require a
# version-shaped token (leading digit) so we do not capture the subcommand name.
_RUN_LOG_CRYODRGN_VERSION_RE = re.compile(r"(?i)cryodrgn\s+([0-9]\S*)")
_RUN_LOG_HEAD_SCAN_LINES = 900


_RUN_LOG_VERSION_CACHE: dict[
    tuple[str, float], tuple[str | None, str | None, str | None]
] = {}


def _run_log_cryodrgn_version(
    workdir: str,
) -> tuple[str | None, str | None, str | None]:
    """Version from training ``run.log`` (first ``cryoDRGN <semver>``-style line).

    Returns ``(full, short, title_tooltip)``; pieces may be ``None`` if missing.
    """
    if not workdir:
        return None, None, None
    path = os.path.join(workdir, "run.log")
    if not os.path.isfile(path):
        return None, None, None
    try:
        mtime = os.path.getmtime(path)
    except OSError:
        return None, None, None
    cache_key = (workdir, mtime)
    if cache_key in _RUN_LOG_VERSION_CACHE:
        return _RUN_LOG_VERSION_CACHE[cache_key]
    result: tuple[str | None, str | None, str | None] = (None, None, None)
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for i, line in enumerate(fh):
                if i >= _RUN_LOG_HEAD_SCAN_LINES:
                    break
                m = _RUN_LOG_CRYODRGN_VERSION_RE.search(line)
                if not m:
                    continue
                full = m.group(1).strip()
                if not full:
                    continue
                short = full.split("+", 1)[0].strip() if "+" in full else full
                if not short:
                    continue
                title = f"{path} — cryoDRGN version from training log: {full}"
                result = full, short, title
                break
    except OSError:
        result = (None, None, None)
    if len(_RUN_LOG_VERSION_CACHE) > 64:
        _RUN_LOG_VERSION_CACHE.clear()
    _RUN_LOG_VERSION_CACHE[cache_key] = result
    return result


# ---------------------------------------------------------------------------
# Experiment / preload caches (owned by :data:`EXPERIMENT_STORE`).
# ---------------------------------------------------------------------------

EXP_CACHE = EXPERIMENT_STORE.experiments
PRELOAD_CACHE = EXPERIMENT_STORE.preloads

__all__ = [
    "EXPERIMENT_STORE",
    "EXP_CACHE",
    "PRELOAD_CACHE",
    "clear_experiment_caches",
    "clear_preload_cache_for_experiment",
]


def clear_preload_cache_for_experiment(e: object) -> int:
    """Drop the explorer's thumbnails kept for this run folder, epoch and k-means id:
    of a loaded run, only those of the folder its dashboard was started in
    (``ExperimentStore.clear_preloads_for_experiment``); of another object that names
    them, those of every start folder, by the first three parts of :data:`PRELOAD_CACHE`
    keys: ``(workdir, epoch, kmeans_folder_id, ...)``.

    Keeps those of other runs, epochs and analysis folders.
    """
    if isinstance(e, DashboardExperiment):
        return EXPERIMENT_STORE.clear_preloads_for_experiment(e)

    prefix = (
        getattr(e, "workdir"),
        int(getattr(e, "epoch")),
        int(getattr(e, "kmeans_folder_id")),
    )
    to_drop = [k for k in list(PRELOAD_CACHE.keys()) if k[:3] == prefix]
    for k in to_drop:
        del PRELOAD_CACHE[k]

    return len(to_drop)


def clear_experiment_caches() -> None:
    """Drop cached experiments / preloads / graph neighbors across the process."""
    EXPERIMENT_STORE.clear_all()


# Endpoints that require a loaded experiment; every other endpoint is reachable
# in command-builder-only mode too. Names must match Flask endpoint strings from
# :func:`~flask.Flask.add_url_rule` (plain function name, no blueprint prefix).
EXP_REQUIRED_ENDPOINTS = frozenset(
    {
        "abinit_builder_redirect",
        "filter_page_redirect",
        "api_save_selection",
        "api_load_covariate_pkl",
        "api_covariate_threshold_rows",
        "api_covariate_legend_context",
        "explorer",
        "volume_viewer_page",
        "api_explorer_volume_media",
        "api_volume_viewer_analyze_volumes",
        "api_volume_viewer_analyze_markers",
        "api_volume_viewer_analyze_volume",
        "api_volume_viewer_analyze_volumes_batch",
        "api_volume_viewer_analyze_volumes_chimerax_batch",
        "api_volume_viewer_decode",
        "api_scatter",
        "latent_3d_page",
        "landscape_full_3d_page",
        "api_scatter3d_z",
        "api_scatter3d_z_landscape_full",
        "api_latent3d_preview_png",
        "api_latent3d_plot_gif_from_png_frames",
        "api_latent3d_landscape_full_discrete_gif",
        "api_latent3d_discrete_gif",
        "api_preview_montage",
        "api_particle_tilt_image",
        "api_preload_images",
        "pairplot_page",
        "api_pairplot",
        "api_save_pairplot_png",
        "trajectory_creator_page",
        "api_trajectory_volumes",
        "api_trajectory_volumes_decode_progress",
        "api_trajectory_volumes_partial",
        "api_trajectory_coords",
        "api_trajectory_save_gif",
        "api_trajectory_save_volumes",
        "api_trajectory_save_zpath",
        "api_trajectory_import_anchors",
        "api_list_server_files",
        "api_trajectory_kmeans_centers",
        "api_trajectory_random_indices",
        "api_default_trajectory_endpoints",
        "landscape_volpca_page",
        "api_landscape_volpca_meta",
        "api_landscape_volpca_scatter",
        "api_landscape_volpca_generate_animations",
        "api_landscape_volpca_save_animations",
    }
)


# ---------------------------------------------------------------------------
# Workdir discovery (command-builder-only mode)
# ---------------------------------------------------------------------------


def _config_has_cryodrgn_cmd(config: object) -> bool:
    if not isinstance(config, dict):
        return False
    cmd = config.get("cmd")
    if isinstance(cmd, str):
        return "cryodrgn" in cmd.lower()
    if isinstance(cmd, list):
        return any("cryodrgn" in str(part).lower() for part in cmd)
    return False


def discover_cryodrgn_workdirs(cwd: str) -> list[str]:
    """Direct subfolders of ``cwd`` whose ``config.yaml`` records a cryodrgn command."""
    out: list[str] = []
    base = Path(cwd)
    if not base.is_dir():
        return out
    for child in sorted(base.iterdir(), key=lambda p: p.name.lower()):
        if not child.is_dir():
            continue
        cfg = child / "config.yaml"
        if not cfg.is_file():
            continue
        try:
            with cfg.open("r", encoding="utf-8") as fh:
                parsed = yaml.safe_load(fh)
        except Exception:
            continue
        if _config_has_cryodrgn_cmd(parsed):
            out.append(str(child.resolve()))
    return out


def _workdir_options(abs_paths: list[str], base_cwd: str) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for wd in abs_paths:
        try:
            label = os.path.relpath(wd, base_cwd)
        except Exception:
            label = wd
        out.append({"value": wd, "label": label})
    return out


# ---------------------------------------------------------------------------
# Active-workdir / epoch resolution
# ---------------------------------------------------------------------------


def _sync_discovery_session_boot() -> None:
    """Drop stale session workdir when restarting with CWD discovery.

    Only applies when the server was started without an outdir and at least one
    output folder was discovered — avoids auto-resuming a previous run from the
    cookie.
    """
    boot = current_app.config.get("DASHBOARD_DISCOVERY_BOOT_ID")
    if not boot:
        return
    if session.get("dashboard_discovery_boot") == boot:
        return
    session.pop("dashboard_workdir", None)
    session.pop("dashboard_epoch", None)
    session["dashboard_discovery_boot"] = boot


def active_workdir(app: Flask) -> str | None:
    """Resolved output folder: session choice if allowed, else ``DASHBOARD_WORKDIR``."""
    default_wd = app.config.get("DASHBOARD_WORKDIR")
    candidates = set(app.config.get("DASHBOARD_DISCOVERED_WORKDIRS", []))
    if default_wd:
        candidates.add(default_wd)
    selected = session.get("dashboard_workdir")
    if selected and selected in candidates:
        return str(selected)
    return default_wd


def epochs_for_workdir(workdir: str, kmeans: int = -1) -> list[int]:
    """Epochs whose run can be loaded with the k-means id ``kmeans``, as the menu offers
    them (``ExperimentStore.epochs_for_workdir``).
    """
    return EXPERIMENT_STORE.epochs_for_workdir(workdir, kmeans)


def loadable_epochs(workdir: str, kmeans: int) -> list[int]:
    """The epochs of ``epochs_for_workdir`` whose k-means labels are there now: that
    list may be kept from before an analysis lost them, which changes no time of the
    run folder. What opens a run asks this, not the list.
    """
    return [
        ep
        for ep in epochs_for_workdir(workdir, kmeans)
        if has_k_means_labels(workdir, ep, kmeans)
    ]


def _k_means_outputs(kmeans: int) -> str:
    """The k-means outputs that a run is loaded with (``load_experiment``), as a
    message names them.
    """
    return "k-means outputs" if kmeans == -1 else f"k-means outputs for k={kmeans}"


def _no_epoch_with_k_means(workdir: str, kmeans: int) -> str:
    """Why a run whose epochs are analysed cannot be loaded at any of them."""
    return (
        f"No epoch of {workdir} has an analysis with {_k_means_outputs(kmeans)} yet "
        "(is cryodrgn analyze still running?)"
    )


def _no_k_means_for_k(epoch: int, kmeans: int) -> str:
    """Why the run of ``epoch`` cannot be loaded with ``--kmeans K`` (``kmeans``, not
    -1) while its analysis lacks the k-means for k=K: ``cryodrgn analyze --ksample K``
    writes them, and an analysis made with another ``--ksample`` never gets them.
    """
    return (
        f"The analysis of epoch {epoch} has no {_k_means_outputs(kmeans)} "
        f"(cryodrgn analyze --ksample {kmeans} makes them)"
    )


def check_k_means_computed(workdir: str, kmeans: int) -> None:
    """A ValueError when k-means are asked for (``cryodrgn dashboard --kmeans K``) and
    no analysis of the run ``workdir`` has them, rather than every page failing. One
    that analyze is computing is refused too: analyze writes them after the PC volumes,
    and nothing on disk tells such an analysis from one that never gets them.
    """
    if kmeans != -1 and not loadable_epochs(workdir, kmeans):
        raise ValueError(
            f"No k-means results for k={kmeans} under {workdir!r} — no analysis has "
            f"kmeans{kmeans}/labels.pkl yet (run `cryodrgn analyze` with --ksample "
            f"{kmeans} first, or leave out --kmeans)."
        )


def start_epoch(workdir: str, analysed: list[int], epoch: int, kmeans: int) -> int:
    """The epoch that a dashboard started on the run ``workdir`` shows: ``epoch`` (-1
    for none asked) when its analysis has its k-means labels written, else the latest
    whose analysis has them (``loadable_epochs``).

    One whose analysis is under way is not taken before its labels are written while
    another epoch's are; analyze writes its UMAP after them, so the analysis taken may
    still lack it. When no analysis has them, it is ``epoch`` if it is among the
    ``analysed`` epochs, else the latest of them, and the pages say what is missing
    until analyze is done (``resolve_epoch``); k-means asked for that no analysis has
    are refused (``check_k_means_computed``).
    """
    check_k_means_computed(workdir, kmeans)
    loadable = loadable_epochs(workdir, kmeans)
    candidates = loadable or analysed

    return epoch if epoch in candidates else max(candidates)


def start_epoch_warning(
    analysed: list[int], epoch: int, start: int, kmeans: int
) -> str | None:
    """What a dashboard started with ``epoch`` (``cryodrgn dashboard -e N``, -1 for
    none) says when it opens on the epoch ``start`` instead (``start_epoch``), or None.
    """
    if epoch in (-1, start):
        return None

    if epoch not in analysed:
        return f"Epoch {epoch} has no analysis: the dashboard opens on epoch {start}."

    return (
        f"The analysis of epoch {epoch} has no {_k_means_outputs(kmeans)}: the "
        f"dashboard opens on epoch {start}, and its menu offers {epoch} once they are "
        "written."
    )


def resolve_epoch(app: Flask) -> int:
    """The epoch of the browser's session. The first one a browser is shown is kept
    there: ``DASHBOARD_START_EPOCH`` when it is listed, else the latest listed. Listed
    are those whose k-means labels are there now (``loadable_epochs``), not those of
    the run's kept list, which removing labels leaves as it was.

    An epoch whose run is loaded stays in use while its analysis is off the list, as
    when it is removed to be made again: the pages keep showing that run, not another
    epoch's or an error, also when another browser switches meanwhile
    (``ExperimentStore.clear_all`` keeps such a run). One whose run is not held (a
    switch made while its analysis could be loaded drops it) is not replaced while
    analyze makes its analysis again: the pages fail with that reason until analyze is
    done, and their menu still switches away (the switches do not load the run in use).
    One whose analysis is removed for good is replaced by the latest, once. Only an
    epoch whose run can be loaded can be chosen (``api_set_epoch``).
    """
    wd = active_workdir(app)
    if not wd:
        return 0

    kmeans = int(app.config["DASHBOARD_KMEANS"])
    epochs = loadable_epochs(wd, kmeans)
    started_in = app.config.get("DASHBOARD_START_FOLDER")
    loaded = EXPERIMENT_STORE.loaded_epochs(wd, kmeans, started_in)
    usable = set(epochs) | loaded

    if not usable and list_z_epochs(wd):
        raise RuntimeError(_no_epoch_with_k_means(wd, kmeans))

    if not usable:  # its folder, or its z.N.pkl or analyze.N/, removed since
        raise RuntimeError(
            f"{wd} has no analysed epoch (z.N.pkl beside analyze.N/) any more."
        )

    # New server process: drop stale session epoch so ``cryodrgn dashboard -e N``
    # applies on the first request.
    boot = app.config.get("DASHBOARD_SESSION_BOOT_ID")
    if boot and session.get("dashboard_session_boot") != boot:
        session["dashboard_session_boot"] = boot
        session.pop("dashboard_epoch", None)
    sess = session.get("dashboard_epoch")
    if sess is not None:
        try:
            ep = int(sess)
        except (TypeError, ValueError):
            ep = None
        else:
            if ep in usable:
                return ep

            # Neither listed nor held. While analyze makes its analysis again, the pages
            # say so: another epoch's run shown in its place would be left again, with
            # no switch made, once analyze is done. One whose analysis is removed for
            # good gives way to the latest, kept from then on.
            if os.path.isfile(os.path.join(wd, f"z.{ep}.pkl")) and os.path.isdir(
                os.path.join(wd, f"analyze.{ep}")
            ):
                # With --kmeans K, an analysis made again with another --ksample never
                # gets the k-means for k=K: the pages say what makes them, as the
                # refusal of a switch to that epoch does (_epoch_refusal).
                if kmeans != -1:
                    raise RuntimeError(_no_k_means_for_k(ep, kmeans))

                raise RuntimeError(
                    f"The analysis of epoch {ep} has no {_k_means_outputs(kmeans)} "
                    "now (is cryodrgn analyze making it again?)"
                )

            ep = max(epochs or usable)
            session["dashboard_epoch"] = ep

            return ep

    start = app.config.get("DASHBOARD_START_EPOCH")
    # The first epoch a browser is shown is kept in its session: one listed now, not a
    # run held for other browsers whose analysis is gone.
    ep = start if isinstance(start, int) and start in epochs else max(epochs or usable)
    session["dashboard_epoch"] = ep

    return ep


def get_dashboard_exp(app: Flask) -> DashboardExperiment:
    """Load (or return cached) experiment for active workdir, epoch, and k-means id."""
    wd = active_workdir(app)
    if not wd:
        raise RuntimeError("No output directory selected.")
    ep = resolve_epoch(app)
    km = int(app.config["DASHBOARD_KMEANS"])
    start = app.config.get("DASHBOARD_START_FOLDER")

    return EXPERIMENT_STORE.get_experiment(wd, ep, km, start_folder=start)


# Endpoints that serve files only: they read neither the experiment nor the session.
STATIC_ASSET_ENDPOINTS = frozenset({"static", "bundled_plotly_js"})
# Endpoints that switch the run or the epoch: they read neither the experiment in use
# nor ``flask.g``, and a browser whose run fails to load must be able to switch away.
SWITCH_ENDPOINTS = frozenset({"api_set_epoch", "api_set_workdir"})
# Pages that open without the run in use when it fails to load: the landing page, which
# says why, and the command builder, which then has none of the run's defaults, as
# before a run is chosen (with its old address, which leads there).
PAGES_WITHOUT_THE_RUN = frozenset(
    {"index", "command_builder_page", "abinit_builder_redirect"}
)


def bind_dashboard_exp() -> None:
    """``before_request`` hook: attach the loaded experiment to ``flask.g``.

    Static assets are skipped, so stylesheets and scripts neither wait for the
    experiment to load nor trigger a load themselves; so are the switches of run and
    epoch, which work whether or not the run in use loads (``SWITCH_ENDPOINTS``). A run
    that fails to load is answered by ``_answer_without_the_run``.
    """
    if request.endpoint in STATIC_ASSET_ENDPOINTS:
        return
    _sync_discovery_session_boot()
    _sync_session_chimerax_to_environ(current_app)
    wd = active_workdir(current_app)
    if not wd:
        if request.endpoint in EXP_REQUIRED_ENDPOINTS:
            return redirect(url_for("index"), code=302)
        return

    if request.endpoint in SWITCH_ENDPOINTS:
        return

    # A file of the run moved or unreadable, an analysis under way, made again or
    # removed (``resolve_epoch``): the request is answered without the run.
    try:
        g.dashboard_exp = get_dashboard_exp(current_app)
    except Exception as err:
        return _answer_without_the_run(wd, err)


def _answer_without_the_run(workdir: str, err: Exception):
    """What a request is answered when the run in use (``workdir``) fails to load with
    ``err``: the landing page says why, with the menus that switch to another run folder
    or epoch, and the command builder opens without the run (``PAGES_WITHOUT_THE_RUN``);
    every other page sends the browser to the landing page; a request of a page's script
    (``/api/...``) gets the reason as its error; an address that names no page stays a
    404. Those that do not send the browser on log the failure, as an Internal Server
    Error was logged: a page sent to the landing page leaves that to it.

    Every page used to answer Internal Server Error, with no menu to leave the run.
    """
    name = type(err).__name__
    reason = f"{name}: {err}" if str(err) else name

    if request.endpoint is None:
        return None

    if request.endpoint in PAGES_WITHOUT_THE_RUN:
        current_app.logger.error("Could not load the run in %s", workdir, exc_info=err)
        g.dashboard_load_error = {"workdir": workdir, "reason": reason}
        return None

    if request.path.startswith("/api/"):
        current_app.logger.error(
            "Could not load the run in %s for %s %s",
            workdir,
            request.method,
            request.path,
            exc_info=err,
        )
        return jsonify(error=f"Could not load the run in {workdir}: {reason}"), 500

    return redirect(url_for("index"), code=302)


# ---------------------------------------------------------------------------
# Workdir / epoch switching routes (wired under ``/api/set_*``)
# ---------------------------------------------------------------------------


def _request_json_dict() -> dict:
    """Parsed JSON object from the request body, or ``{}`` if missing / invalid."""
    data = request.get_json(force=True, silent=True)
    return data if isinstance(data, dict) else {}


def requested_path(raw: str) -> str:
    """The absolute path of a file or folder on the server that a request names.

    A relative one is taken from the folder the dashboard was started in, as in the
    terminal it was started from, not from the folder its process works in (the root
    of the file system); a ValueError says so when that folder no longer exists.
    """
    if os.path.isabs(raw):
        return os.path.normpath(raw)

    start = current_app.config.get("DASHBOARD_START_FOLDER")

    if not start or not os.path.isdir(start):
        where = f" ({start})" if start else ""
        raise ValueError(
            f"{raw} is relative to the folder the dashboard was started in{where}, "
            "which does not exist any more: give a full path."
        )

    return os.path.normpath(os.path.join(start, raw))


_SESSION_CHIMERAX_PATH_KEY = "dashboard_chimerax_path"


def _validate_chimerax_executable(raw: str) -> tuple[str | None, str | None]:
    """Return ``(resolved_executable_path, error_message)``."""
    try:
        path = requested_path(str(Path(str(raw).strip()).expanduser()))
    except ValueError as exc:
        return None, str(exc)

    try:
        rp = os.path.realpath(path)
    except OSError as exc:
        return None, f"Invalid path ({exc})"
    if not os.path.isfile(rp):
        return None, "Path is not a regular file."
    if not os.access(rp, os.X_OK):
        return None, "File is not executable."
    return rp, None


def _sync_session_chimerax_to_environ(app: Flask) -> None:
    """Mirror session into ``CHIMERAX_PATH`` when the server booted without it.

    ChimeraX subprocesses (including joblib/loky workers) read :func:`chimerax_path`
    from the process environment only.
    """
    if app.config.get("DASHBOARD_CHIMERAX_BOOT_ENV_SET"):
        return
    raw = (session.get(_SESSION_CHIMERAX_PATH_KEY) or "").strip()
    if not raw:
        os.environ.pop("CHIMERAX_PATH", None)
        return
    ok_path, _err = _validate_chimerax_executable(raw)
    if ok_path:
        os.environ["CHIMERAX_PATH"] = ok_path
    else:
        session.pop(_SESSION_CHIMERAX_PATH_KEY, None)
        os.environ.pop("CHIMERAX_PATH", None)


def _chimerax_nav_template_context(app: Flask) -> dict[str, object]:
    boot = bool(app.config.get("DASHBOARD_CHIMERAX_BOOT_ENV_SET"))
    env_path = os.environ.get("CHIMERAX_PATH", "").strip()
    has_now = bool(env_path)
    return {
        "chimerax_boot_env_set": boot,
        "chimerax_dashboard_path_ui": not boot,
        "chimerax_path_resolved": has_now,
        "chimerax_path_display_for_modal": "" if boot else env_path,
    }


def api_set_chimerax_path():
    """API: store ChimeraX path in session + env when boot did not set ``CHIMERAX_PATH``."""
    if current_app.config.get("DASHBOARD_CHIMERAX_BOOT_ENV_SET"):
        return (
            jsonify(
                error="CHIMERAX_PATH was set when the server started; change your shell "
                "environment and restart the dashboard to use a different executable."
            ),
            400,
        )
    data = _request_json_dict()
    raw = data.get("path")
    if raw is None or (isinstance(raw, str) and not str(raw).strip()):
        session.pop(_SESSION_CHIMERAX_PATH_KEY, None)
        os.environ.pop("CHIMERAX_PATH", None)
        return jsonify(ok=True, cleared=True)
    ok_path, err = _validate_chimerax_executable(str(raw))
    if err:
        return jsonify(error=err), 400
    session[_SESSION_CHIMERAX_PATH_KEY] = ok_path
    os.environ["CHIMERAX_PATH"] = ok_path
    return jsonify(ok=True, path=ok_path)


def _epoch_refusal(workdir: str, epoch: int, kmeans: int) -> str | None:
    """Why the run of ``epoch`` cannot be loaded now with the k-means id ``kmeans``, or
    None when it can. Looked at afresh, not in the list that the menu offers, which may
    be kept from before an analysis lost its k-means.
    """
    z = os.path.join(workdir, f"z.{epoch}.pkl")
    analysis = os.path.join(workdir, f"analyze.{epoch}")

    if not (os.path.isfile(z) and os.path.isdir(analysis)):
        return "Epoch not available for this output folder."

    # With --kmeans K, one analysed with another --ksample never gets them.
    if not has_k_means_labels(workdir, epoch, kmeans) and kmeans != -1:
        return _no_k_means_for_k(epoch, kmeans)

    if not has_k_means_labels(workdir, epoch, kmeans):
        return (
            f"The analysis of epoch {epoch} has no {_k_means_outputs(kmeans)} yet "
            "(is cryodrgn analyze still running?)"
        )

    return None


def api_set_epoch():
    """API: persist a validated epoch index in the session and clear caches.

    An epoch whose run cannot be loaded is refused with the reason. The run in use is
    not loaded first (``SWITCH_ENDPOINTS``), so a browser whose run fails to load can
    switch to another epoch.
    """
    wd = active_workdir(current_app)
    if not wd:
        return jsonify(error="Select an output folder first."), 400
    data = _request_json_dict()
    raw_epoch = data.get("epoch")
    if raw_epoch is None:
        return jsonify(error="Invalid epoch."), 400
    try:
        ep = int(raw_epoch)
    except (TypeError, ValueError):
        return jsonify(error="Invalid epoch."), 400
    refusal = _epoch_refusal(wd, ep, int(current_app.config["DASHBOARD_KMEANS"]))

    if refusal:
        return jsonify(error=refusal), 400

    session["dashboard_epoch"] = ep
    # Marked as chosen in this process, as ``resolve_epoch`` would mark it, which this
    # request does not go through: otherwise the next request takes it for an epoch an
    # earlier process left in the cookie, and drops it.
    session["dashboard_session_boot"] = current_app.config.get(
        "DASHBOARD_SESSION_BOOT_ID"
    )
    clear_experiment_caches()
    return jsonify(ok=True, epoch=ep)


def api_set_workdir():
    """API: switch or clear the session workdir (command-builder-only may clear)."""
    data = _request_json_dict()
    raw = data.get("workdir")
    candidates = set(current_app.config.get("DASHBOARD_DISCOVERED_WORKDIRS", []))

    if raw is None or (isinstance(raw, str) and not raw.strip()):
        if not current_app.config.get("COMMAND_BUILDER_ONLY"):
            return jsonify(error="Cannot clear output folder in this mode."), 400
        if not candidates:
            return jsonify(error="No output folders available."), 400
        session.pop("dashboard_workdir", None)
        session.pop("dashboard_epoch", None)
        boot = current_app.config.get("DASHBOARD_DISCOVERY_BOOT_ID")
        if boot:
            session["dashboard_discovery_boot"] = boot
        clear_experiment_caches()
        return jsonify(ok=True, workdir=None)

    requested = str(raw).strip()
    if requested not in candidates:
        return jsonify(error="Invalid output folder."), 400

    kmeans = int(current_app.config["DASHBOARD_KMEANS"])
    epochs = loadable_epochs(requested, kmeans)

    if not epochs and list_z_epochs(requested):
        return jsonify(error=_no_epoch_with_k_means(requested, kmeans)), 400

    if not epochs:
        return jsonify(error="No analyzed epochs found in selected output folder."), 400

    session["dashboard_workdir"] = requested
    session["dashboard_epoch"] = max(epochs)
    # Marked as chosen in this process: otherwise ``resolve_epoch`` takes it for an
    # epoch an earlier process left in the cookie and drops it, and each request then
    # shows the latest epoch, which may be one analysed since.
    session["dashboard_session_boot"] = current_app.config.get(
        "DASHBOARD_SESSION_BOOT_ID"
    )
    boot = current_app.config.get("DASHBOARD_DISCOVERY_BOOT_ID")
    if boot:
        session["dashboard_discovery_boot"] = boot
    clear_experiment_caches()
    return jsonify(ok=True, workdir=requested, epoch=max(epochs))


# ---------------------------------------------------------------------------
# Display helpers
# ---------------------------------------------------------------------------


def abbrev_middle(text: object, maxlen: int = 30) -> str:
    """Shorten a string with a middle Unicode ellipsis when longer than ``maxlen``."""
    s = "" if text is None else str(text)
    if len(s) <= maxlen:
        return s
    if maxlen < 4:
        return s[:maxlen]
    ell = "\u2026"
    inner = maxlen - len(ell)
    left = inner // 2
    return s[:left] + ell + s[-(inner - left) :]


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


def _command_from_config(cfg: dict | None) -> str | None:
    """The cryodrgn command that wrote this training config, where its sections name it.

    Only ``abinit`` writes a ``training`` section; only ``train_vae`` has both an
    encoder (``encode_mode``) and given poses. The other commands' configs look alike.
    """
    if not isinstance(cfg, dict):
        return None
    if isinstance(cfg.get("training"), dict):
        return "abinit"
    model_args = cfg.get("model_args") or {}
    dataset_args = cfg.get("dataset_args") or {}
    if isinstance(model_args, dict) and isinstance(dataset_args, dict):
        if "encode_mode" in model_args and dataset_args.get("poses"):
            return "train_vae"
    return None


def _cmd_argv_for_nav_display(
    cmd_parts: list[str], cfg: dict | None = None
) -> list[str]:
    """Drop the filesystem path to the cryodrgn entrypoint; show ``cryodrgn <args>``.

    A run started by a Python script of the user's that hands its own arguments to a
    command's ``main`` (``run_cryodrgn_abinit.py particles.mrcs -o out ...``) records the
    script and those arguments only: shown as ``cryodrgn <command> <args>`` where
    ``cfg``, the run's config, names the command.
    """
    if not cmd_parts:
        return []
    parts = [str(x) for x in cmd_parts]
    if len(parts) >= 3 and parts[1] == "-m":
        mod = parts[2]
        if mod == "cryodrgn" or mod.startswith("cryodrgn."):
            return ["cryodrgn", *parts[3:]]
    base0 = os.path.basename(parts[0])
    if base0 == "cryodrgn" or base0.lower().startswith("cryodrgn."):
        return ["cryodrgn", *parts[1:]]
    if len(parts) >= 2:
        base1 = os.path.basename(parts[1])
        if base1 == "cryodrgn" or base1.lower().startswith("cryodrgn."):
            return ["cryodrgn", *parts[2:]]
    command = _command_from_config(cfg) if base0.endswith(".py") else None
    if command is not None and (len(parts) < 2 or parts[1] != command):
        return ["cryodrgn", command, *parts[1:]]
    return parts


def _argv_four_command_lines(argv: list[str]) -> list[str]:
    """Format argv as at most four lines for the nav ribbon.

    Line 1 is ``argv[0:2]`` (so it shows e.g. ``cryodrgn abinit``). Args longer
    than 120 characters are abbreviated with a middle-ellipsis.
    """

    def _display_join(tokens: list[str]) -> str:
        return " ".join(abbrev_middle(t, 120) for t in tokens)

    if not argv:
        return []
    if len(argv) == 1:
        return [abbrev_middle(argv[0], 120)]
    if len(argv) == 2:
        return [_display_join(argv)]

    head_tokens = argv[0:2]
    head = _display_join(head_tokens)
    rest = argv[2:]

    def _can_break_after(token: str) -> bool:
        """Allow a line break only after argument values or ``key=value`` pairs."""
        if "=" in token:
            return True
        return not token.startswith("-")

    def chunk_weight(chunk: list[str]) -> int:
        # Use original token lengths (not abbreviated) for balancing.
        if not chunk:
            return 0
        return sum(len(x) for x in chunk) + max(0, len(chunk) - 1)

    # Pieces the command can break between: each ends at a value or a key=value pair,
    # so an option stays on the line of its value.
    pieces: list[list[str]] = [[]]
    for token in rest:
        pieces[-1].append(token)
        if _can_break_after(token):
            pieces.append([])
    if not pieces[-1]:
        pieces.pop()
    if len(pieces) <= 3:
        return [head, *(_display_join(piece) for piece in pieces)]

    # Brute-force two cut points between pieces for similar line "weight".
    def lines_at(i: int, j: int) -> list[list[str]]:
        return [sum(pieces[:i], []), sum(pieces[i:j], []), sum(pieces[j:], [])]

    n = len(pieces)
    avg = chunk_weight(rest) / 3.0
    best_score: float | None = None
    best = (1, n - 1)
    for i in range(1, n - 1):
        for j in range(i + 1, n):
            score = sum((chunk_weight(line) - avg) ** 2 for line in lines_at(i, j))
            if best_score is None or score < best_score:
                best_score = score
                best = (i, j)

    return [head, *(_display_join(line) for line in lines_at(*best))]


def default_cmd_type_from_train_configs(cfg: dict) -> str:
    """Pick the command-builder tab that matches a saved training config."""
    cmd_list = cfg.get("cmd", [])
    raw_parts = [str(x) for x in cmd_list] if isinstance(cmd_list, list) else []
    cmd_parts = _cmd_argv_for_nav_display(raw_parts, cfg)
    if len(cmd_parts) > 1:
        name = cmd_parts[1]
        if name in COMMAND_BUILDER_COMMAND_KEYS:
            return name

    ma = cfg.get("model_args", {}) or {}
    da = cfg.get("dataset_args", {}) or {}
    if "encode_mode" in ma:
        return "train_vae"
    poses = da.get("poses")
    if isinstance(poses, str) and poses.strip():
        return "train_nn"
    return "abinit"


def command_builder_template_kwargs(
    exp: DashboardExperiment | None,
) -> dict[str, object]:
    """Template variables for ``command_builder.html`` from experiment config."""
    if exp is None:
        return {
            "default_cmd_type": "abinit",
            "default_particles": "",
            "default_ctf": "",
            "default_workdir": "",
            "default_epoch": "",
            "default_zdim": 8,
            "default_outdir_abinit": default_outdir_for_command("abinit"),
            "default_outdir_abinit_het_old": default_outdir_for_command(
                "abinit_het_old"
            ),
            "default_outdir_abinit_homo_old": default_outdir_for_command(
                "abinit_homo_old"
            ),
            "default_outdir_train_vae": default_outdir_for_command("train_vae"),
            "default_outdir_train_nn": default_outdir_for_command("train_nn"),
            "default_outdir_train_dec": default_outdir_for_command("train_dec"),
            "default_outdir_backproject_voxel": default_outdir_for_command(
                "backproject_voxel"
            ),
            "default_poses": "",
            "command_builder_schema": COMMAND_BUILDER_SCHEMA,
            "command_builder_required_field_titles": (
                COMMAND_BUILDER_REQUIRED_FIELD_TITLES
            ),
            "command_builder_command_docs": load_command_module_docstrings(),
        }

    cfg = exp.train_configs
    da = cfg.get("dataset_args", {}) or {}
    ma = cfg.get("model_args", {}) or {}
    raw_p = da.get("particles") or ""
    default_particles = raw_p if isinstance(raw_p, str) else str(raw_p)
    raw_c = da.get("ctf")
    default_ctf = raw_c if isinstance(raw_c, str) else (str(raw_c) if raw_c else "")
    try:
        default_zdim = int(ma.get("zdim", 8))
    except (TypeError, ValueError):
        default_zdim = 8
    raw_poses = da.get("poses")
    if isinstance(raw_poses, str) and raw_poses.strip():
        default_poses = raw_poses.strip()
    else:
        default_poses = os.path.join(exp.workdir, f"pose.{exp.epoch}.pkl")
    return {
        "default_cmd_type": default_cmd_type_from_train_configs(cfg),
        "default_particles": default_particles,
        "default_ctf": default_ctf,
        "default_workdir": exp.workdir,
        "default_epoch": str(exp.epoch),
        "default_zdim": default_zdim,
        "default_outdir_abinit": default_outdir_for_command("abinit", exp.workdir),
        "default_outdir_abinit_het_old": default_outdir_for_command(
            "abinit_het_old", exp.workdir
        ),
        "default_outdir_abinit_homo_old": default_outdir_for_command(
            "abinit_homo_old", exp.workdir
        ),
        "default_outdir_train_vae": default_outdir_for_command(
            "train_vae", exp.workdir
        ),
        "default_outdir_train_nn": default_outdir_for_command("train_nn", exp.workdir),
        "default_outdir_train_dec": default_outdir_for_command(
            "train_dec", exp.workdir
        ),
        "default_outdir_backproject_voxel": default_outdir_for_command(
            "backproject_voxel", exp.workdir
        ),
        "default_poses": default_poses,
        "command_builder_schema": COMMAND_BUILDER_SCHEMA,
        "command_builder_required_field_titles": COMMAND_BUILDER_REQUIRED_FIELD_TITLES,
        "command_builder_command_docs": load_command_module_docstrings(),
    }


# ---------------------------------------------------------------------------
# Jinja context processors
# ---------------------------------------------------------------------------


def inject_meta() -> dict:
    """Template context with a loaded experiment (default mode), or without one when
    the run in use failed to load (``_meta_without_run``).
    """
    if not hasattr(g, "dashboard_exp"):  # the landing page says why
        return _meta_without_run()

    e: DashboardExperiment = g.dashboard_exp
    discovered_workdirs = current_app.config.get("DASHBOARD_DISCOVERED_WORKDIRS", [])
    discovery_cwd = current_app.config["DASHBOARD_DISCOVERY_CWD"]
    epochs = epochs_for_workdir(e.workdir, int(current_app.config["DASHBOARD_KMEANS"]))
    cfg = e.train_configs
    cmd_list = cfg.get("cmd", [])
    zdim = cfg.get("model_args", {}).get("zdim", "?")
    raw_parts = [str(x) for x in cmd_list] if isinstance(cmd_list, list) else []
    cmd_parts = _cmd_argv_for_nav_display(raw_parts, cfg)
    if len(cmd_parts) > 1:
        model_type = cmd_parts[1]
    elif len(cmd_list) > 1:
        model_type = cmd_list[1]
    else:
        model_type = "unknown"
    cfg_train_command = shlex.join(cmd_parts) if cmd_parts else ""
    cfg_cmd_display_lines = (
        _argv_four_command_lines(cmd_parts) if cmd_parts else [f"{model_type} z{zdim}"]
    )
    stamp_short, stamp_title = _epoch_output_stamp(e.workdir, e.epoch)
    runlog_ver, runlog_ver_short, runlog_ver_title = _run_log_cryodrgn_version(
        e.workdir
    )
    return {
        "exp_workdir": e.workdir,
        "exp_epoch": e.epoch,
        "exp_kmeans": e.kmeans_folder_id,
        "filter_plot_inds_default": current_app.config["FILTER_PLOT_INDS"] or "",
        # The epoch shown too while its analysis is made again (``resolve_epoch``).
        "dashboard_epochs": sorted({*epochs, e.epoch}),
        "cfg_model_type": model_type,
        "cfg_zdim": zdim,
        "cfg_train_command": cfg_train_command,
        "cfg_cmd_display_lines": cfg_cmd_display_lines,
        "command_builder_only": False,
        "discovered_workdirs": discovered_workdirs,
        "discovered_workdir_options": _workdir_options(
            discovered_workdirs, discovery_cwd
        ),
        "selected_workdir": e.workdir,
        "exp_epoch_output_stamp": stamp_short,
        "exp_epoch_output_stamp_title": stamp_title,
        "exp_run_log_cryodrgn_version": runlog_ver,
        "exp_run_log_cryodrgn_version_short": runlog_ver_short,
        "exp_run_log_cryodrgn_version_title": runlog_ver_title,
        **_cryodrgn_version_context(),
        **_chimerax_nav_template_context(current_app),
    }


def inject_meta_command_builder_only() -> dict:
    """Template context for the command-builder-only launch mode.

    Falls back to :func:`inject_meta` once a workdir has been selected and its run
    loaded.
    """
    if active_workdir(current_app) and hasattr(g, "dashboard_exp"):
        return inject_meta()

    return _meta_without_run()


def _epoch_named(listed: list[int]) -> int:
    """The epoch that a page drawn without its run names: the browser's
    (``resolve_epoch``), or, when the failure is in telling it, the one its session
    holds, else the latest of ``listed``, else 0.
    """
    try:
        return resolve_epoch(current_app)
    except Exception:  # the reason the landing page gives
        pass

    held = session.get("dashboard_epoch")

    return held if isinstance(held, int) else max(listed, default=0)


def _meta_without_run() -> dict:
    """Template context of a page drawn without a loaded run: none is chosen yet
    (command-builder-only launch mode), or the one in use failed to load, whose landing
    page says why (``_answer_without_the_run``), with its epochs in the menu.
    """
    active_wd = active_workdir(current_app)
    discovered_workdirs = current_app.config.get("DASHBOARD_DISCOVERED_WORKDIRS", [])
    discovery_cwd = current_app.config["DASHBOARD_DISCOVERY_CWD"]
    kmeans = int(current_app.config["DASHBOARD_KMEANS"])
    epochs = epochs_for_workdir(active_wd, kmeans) if active_wd else []
    exp_epoch = _epoch_named(epochs) if active_wd else 0
    stamp_short, stamp_title = (
        _epoch_output_stamp(active_wd, exp_epoch)
        if active_wd and exp_epoch
        else (None, None)
    )
    runlog_ver, runlog_ver_short, runlog_ver_title = (
        _run_log_cryodrgn_version(active_wd) if active_wd else (None, None, None)
    )
    return {
        "exp_workdir": "",
        "exp_epoch": exp_epoch,
        "exp_kmeans": -1,
        "filter_plot_inds_default": "",
        "dashboard_epochs": sorted({*epochs, exp_epoch}) if active_wd else [0],
        "cfg_model_type": "cryodrgn",
        "cfg_zdim": "",
        "cfg_train_command": "",
        "cfg_cmd_display_lines": ["No experiment loaded"],
        "command_builder_only": not bool(active_wd),
        "discovered_workdirs": discovered_workdirs,
        "discovered_workdir_options": _workdir_options(
            discovered_workdirs, discovery_cwd
        ),
        "selected_workdir": active_wd or "",
        "exp_epoch_output_stamp": stamp_short,
        "exp_epoch_output_stamp_title": stamp_title,
        "exp_run_log_cryodrgn_version": runlog_ver,
        "exp_run_log_cryodrgn_version_short": runlog_ver_short,
        "exp_run_log_cryodrgn_version_title": runlog_ver_title,
        **_cryodrgn_version_context(),
        **_chimerax_nav_template_context(current_app),
    }
