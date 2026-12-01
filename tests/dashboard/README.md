# Dashboard tests

How the tests of `cryodrgn dashboard` are laid out and what a new test is supposed to look like.


## Motivation

The goal of a dashboard test should be to do what a user might do and then check what a user would see: new controls and
messages on the page, updated points in a plot or images in a montage, saved files, etc.
Many dashboard defects we used to find in a previous dashboard testing regime (i.e. before commit 290248d4) were not the
kinds of wrong computations caught by small unit tests; they were instead issues such as pages that ended in the
wrong state after two actions overlapped, replies that arrived in another order, or a page and a server that each kept
their own copy of one fact. Only a test that drives the entire page can uncover those.

There are now three kinds of dashboard tests — in order of preference:

1. **Journeys** drive an interface page in headless Chromium. A journey is several user actions in a row, with
   the page's state compared after each. Marked `browser` automatically.
2. **Server replies** ask a route for what a page asks it for (Flask test client) and check the data that comes back, or
   the file that is written. Use them for what a journey cannot reach cheaply: error replies, many input combinations,
   routes behind a GPU.
3. **Tables** pin a computation whose result a user relies on and whose correctness neither of the above can see
   precisely (a shortest path, a dose order, a raster, which slider slot holds which volume): one parametrized test,
   inputs and expected outputs side by side. Tables of a script module run it in a blank page (`dashboard_js`, marked
   `jsunit`).

Not tested on their own: private helpers, argument parsing, the text of scripts and templates, one function's return
value when a route or a page already runs it.


## Layout

Within each file: journeys first, then server replies, then tables.

- `test_dashboard_core.py`: launch and access, the landing page, loading and switching runs, the navigation bar, shared
  script modules
- `test_dashboard_particle_explorer.py`: the particle explorer, tilt-series runs included
- `test_dashboard_pairplot.py`: the pair plot
- `test_dashboard_scatter3d.py`: the 3-D latent and 3-D landscape pages
- `test_dashboard_landscape_volpca.py`: the volume landscape page
- `test_dashboard_trajectory_page.py`: the trajectory creator as a user drives it: the page as it opens, its tabs and
  its path
- `test_dashboard_trajectory_viewers.py`: its viewers and the files it writes, and what it says when the decode, the
  renderer or a request fails
- `test_dashboard_trajectory_order.py`: the anchor visit order: at each position the volume of the point marked there,
  after every order and a Reverse
- `test_dashboard_trajectory_overlaps.py`: requests that overlap or are answered late, and the iso level a drawing asks
  for
- `test_dashboard_trajectory_no_pc1_volumes.py`: a run whose PC1 traversal has no volume files saved to disk
  yet: its decode through Reset, the tabs, the other particle sets and the viewers
- `test_dashboard_trajectory.py`: the trajectory creator's routes for paths: who may ask and for which axes, paths
  through anchors and between two ends, visit orders, where anchors come from, the z-path and GIF files written
- `test_dashboard_trajectory_decode.py`: its routes for volumes: decoding, drawing and saving them along a path, the
  progress of a job, the volumes `cryodrgn analyze` left on disk, the volume viewer's routes and where the catalog
  volumes are drawn; tables of the volume arithmetic
- `test_dashboard_trajectory_slots.py`: its bookkeeping of which slider slot holds which volume, run in a blank page,
  and the scenario scripts of `tests/dashboard/js/`
- `test_dashboard_volumes.py`: decoding volumes and drawing them with ChimeraX, end to end, on every page that does it
- `test_dashboard_volume_requests.py`: what those pages ask the server for: replies, refusals, who may decode, starting
  ChimeraX, its failures and its time limit, and the warning of volumes that show nothing at their contour level
- `test_dashboard_command_builder.py`: the command builder, in the dashboard and as the published site; the
  `cryodrgn dashboard` command line
- `test_dashboard_figure_columns.py`: the compact figure format against the JSON one
- `test_dashboard_controls.py`, `test_dashboard_browser_guard.py`: every control of every page is reachable; the guard
  below works
- `gpu_suite.py`: not collected by CI; a script run by hand on a machine with one or more GPUs: the pages a GPU makes
  available, decodes on one GPU, on two and on all of them (a DRGN-AI run's too), the 3-D viewer on real WebGL (a box
  of 160 among it), GPU memory over decodes, and the tests above that need WebGL, in Chromium on the GPU; it prints
  and keeps a report of the machine and of what the tests recorded
- `gpu_suite_chimerax.py`: the GPU suite's tier of the real ChimeraX (Xvfb, `--offscreen`, each kind of command list,
  the time limit), which the script adds where ChimeraX runs


## Shared pieces

- **`tests/dashboard/interface_pages/`**: one driver per page (`ExplorerPage`, `PairPlotPage`, `Latent3dPage`,
  `Landscape3dPage`, `VolumeLandscapePage`, `TrajectoryPage`, `CommandBuilderPage`, `LandingPage` with the
  `NavigationBar` every page has), all built on `DashboardPage`. Methods are a user's actions; `state()` returns what
  the user sees as a plain dict. `controls.py` holds what several pages share: the colour legend, the server file
  dialog, the wait for a plot at rest, and `open_with_webgl()` for journeys that need a scene that redraws. Add an
  action or a state field to a driver instead of writing `page.evaluate(...)` in a test.
- **`tests/dashboard/browser_support.py`**: the problems guard (a passing browser test fails if its page reported a page
  error, a console error, or a failed dashboard request it did not `browser_problems.allow(...)`), `HeldReplies` (the
  test decides when and in which order requests are answered) and `RequestActivity` (wait until the page's requests are
  at rest). Their waits raise `PageStuck` when they run out, as the trajectory driver's do, not an `AssertionError`: a
  strict expected failure must not take a wait for its defect.
- **`tests/dashboard/stand_ins.py`**: stand-ins for the GPU and for ChimeraX, at two levels. `stand_in_dashboard`
  replaces the decode and the render as wholes and keeps each volume's identity readable in the page: for journeys about
  which volume is shown where. `stand_in_gpu` and `fake_chimerax` replace only `cryodrgn eval_vol` and the ChimeraX
  program (by an executable that saves images saying what it was asked to draw), so the dashboard's own decode, cache
  and ChimeraX code runs: for tests of that code. The stand-in GPU is one GPU; with `stand_in_gpu(run, gpus=2)` the
  dashboard shares each decode of several volumes out between joblib's worker processes, as on a machine with two GPUs,
  and `eval_vol` is replaced there too: the dashboard's decode of a share is wrapped in `decode_on_a_stand_in_gpu`,
  which the workers import. The fake ChimeraX fails as ChimeraX 1.9 does: with `--offscreen` its first failure ends it
  with 70; in a window a failure ends only its own `--cmd`, it ends with 0, and its words are in its log only. It sets
  contour levels as ChimeraX 1.9 does (the level it opens a map at; x SDs from zero), and of a volume that shows nothing
  at its level, or that lies behind the camera, it draws an empty scene in the background colour (white, as the
  dashboard sets it; `read_render(src, empty=True)` reads such a frame as `None`). `nothing_shown_map` shows nothing at
  any level the dashboard asks for, in ChimeraX as here; with one stand-in GPU, the particle rows a test puts in
  `StandInGPU.empty` decode to it. The fake turns the view about ChimeraX's "front center" unless told otherwise, and
  takes what a volume shows to be three times as long along z as across, so that a turn about its front swings it out
  of the picture. `FakeChimeraX.hanging()` makes its next starts wait until they are stopped (or end with 75 after a
  cap); `left_running()` says what is still running. The stand-in `eval_vol` writes the pixel size, box and origin it
  is given (`downsample`, `crop`) and marks the flip, inversion and low-pass filter it is asked for, which
  `read_stand_in_volume(...)["options"]` reads back; the stand-in GPU decodes one of analyze's points to analyze's own
  volume, from which the dashboard works out the options it follows. A file `HOLD_DECODES` in a run's folder holds its
  decodes (of the GPUs the file names, or all), `FAIL_DECODES` makes them fail, in whichever process they run;
  `joblib_worker_pids()` lists joblib's workers.
- **`tests/dashboard/trajectory_support.py`**: asking the trajectory routes from a Flask test client (`ask`, `refused`,
  `path_for`, `only`, `ANCHORS`), for the two route files of the trajectory creator.
- **`tests/dashboard/trajectory_page_support.py`**: what the five journey files of the trajectory creator share: the
  particles they type (`SIX`, `FIVE`), the PC1 catalog volumes, the page's requests they hold back or watch,
  `linked_run`, and `disagreements` (where the path, the list and the volume shown at a slider position do not agree).
- **`tests/dashboard/volumes_support.py`**: what the two volume files share: the run they serve (`run_with_landscape`:
  the fixture run as links, with an analyze folder of its own and a volume landscape of three sketch volumes), the
  routes they ask (`EXPLORER`, `CATALOG`, `TRAJECTORY`, `ANIMATIONS`), what a stand-in image shows (`shown`, `latents`),
  the views and cameras ChimeraX was asked for (`after_turns`, `camera_of`, `same_camera`, `same_direction`,
  `turns_once_round`), `unreadable` (a volume file empty for a while), `nothing_to_show` (a map that shows nothing,
  for a while), `Brake` (holds the stand-in decode) and `drgnai_run` (a run as `cryodrgn abinit` makes it, with a
  decoder of random weights; the GPU suite's too).
- **Fixtures** (`conftest.py`): `dashboard_workdir` (a small trained and analysed run, built on the CPU once per run and
  shared by its xdist workers), `dashboard_linked_run(src, dst)` (that run as a folder of links, for a test that changes
  or adds files), `dashboard_live_url` and its siblings (a server on the run), `flask_client` and its siblings,
  `browser_page` (a page of its own for one test), `playwright_page` (one tab for a module), `dashboard_js` (script
  modules in a blank page).


## Conventions

- **Names say what the user gets**: `test_a_second_colour_choice_wins_over_a_late_first_reply`, not
  `test_scatter_generation_counter`. Classes group one situation: `TestExplorerSelection`.
- **One docstring per class** says who is doing what. A test gets a docstring only when its name cannot carry the
  reason, and then it gives the reason (the defect it records, the rule it pins).
- **Act, then compare state.** Prefer one comparison of a dict to a column of single asserts. Where the server holds the
  truth, compare with it: the rows plotted against the rows the route returned, the file written against the selection.
- **Never wait for a fixed time.** No `wait_for_timeout`, no `time.sleep`. Wait for what the user would see
  (`driver.wait_state(...)`) or for the requests to rest (`driver.settle()`).
- **Every test runs alone.** A class may share one page or one server between its tests for speed, but each test brings
  the page to where it starts from: `pytest file::Class::test` must pass by itself.
- **A known defect is a strict expected failure** with the reason:
  `@pytest.mark.xfail(strict=True, raises=AssertionError, reason="...")`. The test asserts what the page should do, so
  it starts failing the suite the day the defect is fixed, and `raises` keeps a broken set-up from passing for a defect.
- **The shared run is read-only.** A test that writes into a run folder, or needs files there (a covariate `.pkl` to
  load, a folder to save into), works on a `dashboard_linked_run`. A journey that saves through the file browser saves
  inside that run: the temporary folder may lie on another file system than the run, where the browser cannot walk to
  it.
- **Same test, other values: `parametrize`.** No copies of a test body.
- **No test reads script or template text**, and none asserts that some text is absent.
- **Real WebGL is optional.** A journey that needs a scene that redraws opens its page with `open_with_webgl()`, which
  skips in a browser that cannot. Set `CRYODRGN_TEST_BROWSER_ARGS` to put Chromium on a GPU (see `conftest.py`);
  `CRYODRGN_REQUIRE_WEBGL=1` turns those skips into failures.
- `black` and `flake8` as for the rest of the repository; lines up to 88 characters.


## Executing tests

```
pytest tests/dashboard -n4 --dist=loadscope      # everything
pytest tests/dashboard -m browser                # the journeys
pytest tests/dashboard -m "not browser and not jsunit"
CRYODRGN_TEST_BROWSER_ARGS="--use-angle=vulkan --enable-features=Vulkan --ignore-gpu-blocklist --enable-gpu" \
    pytest tests/dashboard -m browser            # with real WebGL
python tests/dashboard/gpu_suite.py              # on a machine with GPUs (pytest options after it)
python tests/dashboard/gpu_suite.py -n2          # two workers, the fixture run trained on two GPUs
```

The fixture run is trained on the CPU, as in CI, in a Python of its own with at most 8 threads per pool, once per run:
the first xdist worker to need it builds it and the others wait for it. `CRYODRGN_DASHBOARD_TEST_OUTDIR=<folder>` keeps
it between sessions. `gpu_suite.py` trains it instead on as many GPUs as `-n` asks for (one without `-n`; it stops when
the machine has fewer), the first time, in `$TMPDIR/cryodrgn_gpu_suite/gpus<N>` (under that variable when it is set).
It starts Chromium on the GPU (unless `CRYODRGN_TEST_BROWSER_ARGS` is set) and fails when a test skips;
`CUDA_VISIBLE_DEVICES=0` checks a machine with one GPU. Where ChimeraX and Xvfb run it adds the tier of the real
ChimeraX (`--no-chimerax` leaves it out; `--chimerax` makes a machine without them an error). It prints the machine and
the checkout first, and after the tests what they recorded; the report is kept in `reports/` beside the fixture runs,
with what changed since the last run on the same host and number of GPUs.
