"""The GPU suite's tier of the real ChimeraX: what the fake ChimeraX of the other tests
stands in for. ``gpu_suite.py`` adds it where ChimeraX and Xvfb run (``--no-chimerax``
leaves it out, ``--chimerax`` makes a machine without them an error); CI never collects
it (it collects ``test_*.py`` files only).

ChimeraX is started through a wrapper that records each start (its arguments, whether
with ``--offscreen``, its display and session, how long it ran and how it ended, its
output and the log it saved) and then runs the real program. joblib's workers are let
go at the end, not killed: each ends the virtual display it started, which a killed one
leaves locked for every user of the machine (``/tmp/.X<n>-lock``).

- The explorer's grid of four, decoded on the GPUs and drawn on four CPUs with a display
  set: ``--offscreen`` is tried once, and where it cannot draw every later start, in the
  server and in joblib's workers, goes to the virtual display; four different pictures,
  and nothing of ChimeraX's left running.
- Each kind of command list the dashboard builds (stills at 2 SDs and at a level,
  turned, from a camera, with the view matrix asked for; a rotating GIF's session; a
  session of several volumes), run on analyze's volumes: the images drawn, ChimeraX's
  log without an error, a view matrix of twelve numbers. The fake ChimeraX takes the
  same lists, and refuses what ChimeraX refuses.
- A volume that shows nothing at the level asked: a white image comes back, with the
  page's warning.
- A time limit: a start that outlives it is stopped, and nothing of it is left running.
"""

import base64
import io
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from joblib.externals.loky import get_reusable_executor

from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard import chimerax_animation as cx
from cryodrgn.mrcfile import parse_mrc, write_mrc
from tests.dashboard.gpu_suite import GPUS, decoding_on
from tests.dashboard.stand_ins import (
    _stop_joblib_workers,
    nothing_shown_map,
    write_fake_chimerax,
)
from tests.dashboard.trajectory_support import ask
from tests.dashboard.volumes_support import ANALYZE, CATALOG
from tests.dashboard.volumes_support import linked_run as folder_of_links

# The catalog's route, as ``ask`` names routes (after ``/api/``).
CATALOG_ROUTE = CATALOG.removeprefix("/api/")

pytestmark = pytest.mark.dashboard

_WRAPPER = r'''#!{python} -I
"""Records each start of ChimeraX, then runs it (written by gpu_suite_chimerax.py)."""
import json, os, shutil, subprocess, sys, time

folder, real = {folder!r}, {real!r}
argv = sys.argv[1:]
start = {{
    "pid": os.getpid(),
    "session": os.getsid(0),
    "argv": argv,
    "offscreen": "--offscreen" in argv,
    "display": os.environ.get("DISPLAY", ""),
    "started": time.time(),
}}
with open(os.path.join(folder, "starts.jsonl"), "a") as fh:
    fh.write(json.dumps(dict(start, event="start")) + "\n")
done = subprocess.run([real, *argv], capture_output=True, text=True)
sys.stdout.write(done.stdout)
sys.stderr.write(done.stderr)
logs = [a.split(" ", 2)[2] for a in argv if a.startswith("log save ")]
kept = os.path.join(folder, f"log_{{os.getpid()}}.html")
if logs and os.path.isfile(logs[0].strip("'")):
    shutil.copyfile(logs[0].strip("'"), kept)
end = dict(start, event="end", status=done.returncode, stderr=done.stderr[-4000:],
           seconds=round(time.time() - start["started"], 2), log=kept)
with open(os.path.join(folder, "starts.jsonl"), "a") as fh:
    fh.write(json.dumps(end) + "\n")
sys.exit(done.returncode)
'''


class Starts:
    """The starts of ChimeraX the wrapper recorded."""

    def __init__(self, folder: str) -> None:
        self.folder = folder

    def all(self) -> list:
        """One record per start, oldest first; ``status`` is missing while it runs (or
        when it was stopped with its session).
        """
        records = {}
        path = os.path.join(self.folder, "starts.jsonl")

        if os.path.isfile(path):
            with open(path) as fh:
                for line in fh:
                    record = json.loads(line)
                    records.setdefault(record["pid"], {}).update(record)

        return sorted(records.values(), key=lambda r: r["started"])

    def forget(self) -> None:
        open(os.path.join(self.folder, "starts.jsonl"), "w").close()

    def errors(self) -> list:
        """ChimeraX's words for each failure, from the logs and output of the starts."""
        said = []
        for start in self.all():
            if os.path.isfile(start.get("log", "")):
                with open(start["log"], encoding="utf-8", errors="replace") as fh:
                    said += cx._CHIMERAX_LOG_ERROR_RE.findall(fh.read())

            said += cx._CHIMERAX_STDERR_ERROR_RE.findall(start.get("stderr", ""))

        return said

    def left_running(self) -> list:
        """The processes still running in the sessions of the starts (ChimeraX starts
        helpers, as QtWebEngineProcess, in its own): "pid name" each, as ps tells.
        """
        alive = []
        for start in self.all():
            listed = subprocess.run(
                ["ps", "-o", "pid=,stat=,comm=", "-s", str(start["session"])],
                capture_output=True,
                text=True,
            ).stdout
            for line in listed.splitlines():
                pid, stat, name = line.split(None, 2)

                if not stat.startswith("Z"):
                    alive.append(f"{pid} {name}")

        return alive


@pytest.fixture(scope="module")
def starts(tmp_path_factory):
    """``CHIMERAX_PATH`` names a wrapper of the real ChimeraX that records each start;
    yields its ``Starts``. Nothing is known of ``--offscreen`` yet, and joblib's
    workers start again on the way in and out, so that each has this ChimeraX.
    """
    real = cx.chimerax_path()
    folder = tmp_path_factory.mktemp("real_chimerax")
    wrapper = folder / "chimerax"
    wrapper.write_text(
        _WRAPPER.format(python=sys.executable, folder=str(folder), real=real)
    )
    wrapper.chmod(0o755)
    _stop_joblib_workers()  # those of other modules: they started no virtual display
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("CHIMERAX_PATH", str(wrapper))
        mp.delenv(
            "DISPLAY", raising=False
        )  # the virtual display, unless a test sets one
        mp.delenv("CRYODRGN_CHIMERAX_XVFB", raising=False)
        mp.delenv(cx._OFFSCREEN_UNAVAILABLE_ENV, raising=False)
        mp.setattr(cx, "_OFFSCREEN_UNAVAILABLE", set())
        try:
            yield Starts(str(folder))
        finally:
            get_reusable_executor().shutdown(wait=True, kill_workers=False)


# A pixel size as of real data. The fixture run's (analyze's 0.469 A) makes its maps
# 30 A across: ChimeraX hides every piece of them as dust (``surface dust all size 10``,
# in A).
APIX = 3.0


@pytest.fixture(scope="module")
def run(dashboard_workdir, tmp_path_factory) -> str:
    """The fixture run as links, but for the k-means volumes of its analyze folder: the
    same maps at ``APIX``, from which the dashboard's decodes take their pixel size.
    """
    folder = folder_of_links(
        dashboard_workdir,
        str(tmp_path_factory.mktemp("real_chimerax_run") / "run"),
        without=(ANALYZE,),
    )
    there, here = os.path.join(dashboard_workdir, ANALYZE), os.path.join(
        folder, ANALYZE
    )
    kmeans = next(n for n in sorted(os.listdir(there)) if n.startswith("kmeans"))
    folder_of_links(there, here, without=(kmeans,))
    made = [n for n in os.listdir(os.path.join(there, kmeans)) if n.endswith(".mrc")]
    folder_of_links(
        os.path.join(there, kmeans), os.path.join(here, kmeans), without=made
    )
    for name in made:
        data = np.asarray(parse_mrc(os.path.join(there, kmeans, name))[0])
        write_mrc(os.path.join(here, kmeans, name), data, Apix=APIX)

    return folder


@pytest.fixture(scope="module")
def kmeans_files(run) -> list:
    """The volumes analyze made of the k-means centres, in order."""
    folder = os.path.join(run, ANALYZE)
    kmeans = next(n for n in sorted(os.listdir(folder)) if n.startswith("kmeans"))
    names = sorted(
        n for n in os.listdir(os.path.join(folder, kmeans)) if n.endswith(".mrc")
    )

    return [os.path.join(folder, kmeans, name) for name in names]


def drawn(image) -> bool:
    """Whether an image (a file, or base64 as replies send it) holds a drawing: it is
    not one colour, and not marked as of a volume that shows nothing
    (``shows_nothing``).
    """
    from PIL import Image

    if not os.path.isfile(image):
        image = base64.b64decode(image.split(",", 1)[-1])

    with Image.open(image if isinstance(image, str) else io.BytesIO(image)) as im:
        grey = np.asarray(im.convert("L"), dtype=np.float32)

    return grey.std() > 1.0 and not cx.shows_nothing(image)


class TestTheRealChimerax:
    def test_the_grid_is_drawn_on_the_virtual_display_once_offscreen_fails(
        self, starts, run, monkeypatch: pytest.MonkeyPatch, record_property
    ):
        """With a display set the dashboard tries ``--offscreen`` first, once: where it
        cannot draw (della-rse's ChimeraX ends with 70), the server and joblib's
        workers go to the virtual display from then on.
        """
        monkeypatch.setenv("DISPLAY", ":7777")  # set, and not there
        starts.forget()
        started = time.monotonic()
        with dash_app.create_app(workdir=run).test_client() as client:
            with decoding_on(GPUS):
                reply = ask(
                    client,
                    "explorer_volume_media",
                    rows=[3, 7, 11, 19],
                    mode="static",
                    chimerax_cpus=4,
                )
        record_property(
            "the real ChimeraX: a grid of 4 decoded and drawn (s)",
            round(time.monotonic() - started, 1),
        )
        done = starts.all()
        record_property(
            "the real ChimeraX: starts of the grid (offscreen, status, seconds)",
            [(s["offscreen"], s.get("status"), s.get("seconds")) for s in done],
        )
        first, *later = done
        images = reply["images"]
        assert len(images) == 4 and all(drawn(image) for image in images)
        assert len(set(images)) == 4

        if first.get("status") == 0:  # this ChimeraX draws without a display
            assert [s["offscreen"] for s in done] == [True] * len(done)
        else:
            assert first["offscreen"] and later
            assert [(s["offscreen"], s["display"] != ":7777") for s in later] == [
                (False, True)
            ] * len(later)

        assert starts.left_running() == []

    def test_each_kind_of_command_list_runs_in_chimerax_and_in_the_fake(
        self, starts, kmeans_files, tmp_path, record_property
    ):
        """The stills of the explorer's grid (2 SDs), of the trajectory creator (a
        level, a camera from the page) and of a landscape's cycle (turned, its view
        matrix asked for), a rotating GIF and a session of several volumes.
        """
        first, second = kmeans_files[:2]
        level = cx.mrc_iso_metadata(first)["level"]
        out = str(tmp_path)

        def grid():
            tasks = [(0, first, f"{out}/grid_0.png", 100)]

            return cx.render_static_pngs_parallel(tasks, chimerax_cpus=1)

        def cycle():
            views = [
                cx.LandscapeStaticView(
                    mrc_path=first,
                    out_png=f"{out}/cycle_0.png",
                    volume_level=level,
                    view_turns=[("x", 30.0), ("y", 20.0)],
                    report_view_matrix=True,
                )
            ]

            return cx.render_landscape_cycle_static_views(views, chimerax_cpus=1)

        def from_a_camera():
            views = [
                cx.LandscapeStaticView(
                    mrc_path=second,
                    out_png=f"{out}/camera_0.png",
                    volume_level=level,
                    view_matrix_camera="0,0,1,200,0,1,0,15,-1,0,0,15",
                )
            ]

            return cx.render_landscape_cycle_static_views(views, chimerax_cpus=1)

        def gif():
            return cx.render_rotating_gif(
                first, f"{out}/cell.gif", gif_frames=4, ncpus=1
            )

        def gifs():
            specs = [
                {"vol_key": k, "mrc_path": p, "out_gif": f"{out}/rotate_{k}.gif"}
                for k, p in enumerate((first, second))
            ]

            return cx.render_landscape_rotate_gifs(specs, gif_frames=4, chimerax_cpus=1)

        starts.forget()
        kinds = [grid, cycle, from_a_camera, gif, gifs]
        started = time.monotonic()
        with ThreadPoolExecutor(len(kinds)) as pool:
            done = dict(zip(kinds, pool.map(lambda kind: kind(), kinds)))
        record_property(
            "the real ChimeraX: five kinds of command list (s)",
            round(time.monotonic() - started, 1),
        )
        _, matrix = done[cycle]
        numbers = re.findall(r"-?\d+(?:\.\d+)?(?:e-?\d+)?", matrix or "")
        stills = done[grid] + done[cycle][0] + done[from_a_camera][0]
        gifs_made = [f"{out}/cell.gif", f"{out}/rotate_0.gif", f"{out}/rotate_1.gif"]
        assert [drawn(path) for path in stills + gifs_made] == [True] * 6
        assert len(numbers) == 12, matrix
        assert starts.errors() == []
        assert starts.left_running() == []

        # The fake takes each list ChimeraX took (its files saved elsewhere: the
        # dashboard's folders are gone), and refuses what ChimeraX refuses.
        taken = [s["argv"][s["argv"].index("--cmd") + 1] for s in starts.all()]
        bad = [
            f"open {first} ; frobnicate #1 ; save {out}/bad_0.png width 10",
            f"open {out}/missing.mrc ; save {out}/bad_1.png width 10",
        ]
        record_property("the real ChimeraX: command lists run", len(taken))
        assert self.fake_takes(taken + bad, tmp_path) == [True] * len(taken) + [
            False
        ] * len(bad)
        assert self.real_takes(bad, starts) == [False] * len(bad)
        assert starts.left_running() == []

    @staticmethod
    def fake_takes(lists: list, tmp_path) -> list:
        """Whether the fake ChimeraX ends each list without a failure (``--offscreen``:
        it ends with 70 at the first).
        """
        fake = write_fake_chimerax(str(tmp_path / "fake"), 4)
        saves = iter(range(10**6))

        def elsewhere(cmds: str) -> str:
            return re.sub(
                r"\b(save) (\S+?)(\.\w+)(?= |$)",
                lambda m: f"{m[1]} {tmp_path}/fake_{next(saves)}{m[3]}",
                cmds,
            )

        return [
            subprocess.run(
                [fake, "--offscreen", "--exit", "--cmd", elsewhere(cmds)],
                capture_output=True,
                text=True,
                timeout=120,
            ).returncode
            == 0
            for cmds in lists
        ]

    @staticmethod
    def real_takes(lists: list, starts: Starts) -> list:
        """Whether the real ChimeraX ran each list without a failure, started as the
        dashboard starts it: in a window it ends with 0 whatever failed, and says so in
        its log only.
        """
        out = []
        for cmds in lists:
            starts.forget()
            try:
                cx.run_chimerax_cmds(cmds.split(" ; "), images=())
            except Exception:
                out.append(False)
            else:
                out.append(not starts.errors())

        return out

    def test_a_volume_that_shows_nothing_comes_back_white_with_the_warning(
        self, starts, run, kmeans_files, tmp_path
    ):
        """The first k-means volume shows nothing at any level (``nothing_shown_map``),
        for a while: the module's run has volumes of its own.
        """
        data, header = parse_mrc(kmeans_files[0])
        kept = str(tmp_path / "kept.mrc")
        os.replace(kmeans_files[0], kept)
        try:
            empty = nothing_shown_map(np.asarray(data).shape)
            write_mrc(kmeans_files[0], empty, Apix=header.apix)
            with dash_app.create_app(workdir=run).test_client() as client:
                reply = ask(client, CATALOG_ROUTE, ids=["kmeans:0", "kmeans:1"])
        finally:
            os.replace(kept, kmeans_files[0])
        images = reply["images"]
        assert [drawn(image) for image in images] == [False, True]
        assert "shows nothing at this contour level" in reply["warning"]
        assert starts.left_running() == []

    def test_a_start_past_its_time_limit_is_stopped_with_nothing_left(
        self, starts, kmeans_files, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        monkeypatch.setenv(cx.CHIMERAX_TIMEOUT_ENV, "2")
        starts.forget()
        cmds = cx.chimerax_render_cmds(
            kmeans_files[0], str(tmp_path / "late.png"), 100, vol_name="v", turn_y=None
        )
        with pytest.raises(cx.ChimeraxTimeoutError):
            cx.run_chimerax_cmds(cmds, images=[str(tmp_path / "late.png")])
        assert [s.get("status") for s in starts.all()] == [None]
        assert starts.left_running() == []
