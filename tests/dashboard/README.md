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

Within each file: journeys first, then server replies, then tables. What a file covers in detail is in its header.

- `test_dashboard_core.py`: a user opens the dashboard, loads a run and moves between runs and epochs, on the landing
  page, the navigation bar and what the pages share. The tests check that the pages, the server and the process agree
  on which run is open and which folder the server is in.
- `test_dashboard_particle_explorer.py`: a user picks particles on the scatter, colours them and looks at their images,
  a tilt series included and a run whose stack is named from a project folder. The page is compared with the run's own
  files.
- `test_dashboard_pairplot.py`: the server draws every pair of latent dimensions as one PNG grid. The grid on the page
  is compared with the grid the server renders for the same controls.
- `test_dashboard_scatter3d.py`: a user colours, filters, turns and animates the 3-D latent plot and the 3-D landscape,
  and the page is compared with what the server holds. The points the page hands the plot are checked in any browser;
  the view on screen needs a browser that can redraw WebGL.
- `test_dashboard_landscape_volpca.py`: a user chooses the sketched volumes of a run on the plot and watches them in the
  animation panel. The renders name each volume, so a test can tell which volume the panel was given.
- `test_dashboard_trajectory_page.py`: a user opens the trajectory creator, moves between its tabs and builds a path
  from particles, PC samples and k-means volumes. Each image names the volume it stands for, so the test can say which
  volume is shown where.
- `test_dashboard_trajectory_viewers.py`: the ChimeraX images, the slices, the 3-D viewer, the gallery, the GIF dialog
  and the files the page writes, and what the page says when a decode, a render or a request fails. The press that
  failed can be made again.
- `test_dashboard_trajectory_order.py`: after each visit order and a Reverse, the volume at a slider position is the
  volume of the path point marked there, and an order that cannot be exact says so.
- `test_dashboard_trajectory_overlaps.py`: when two requests overlap, or a reply arrives after the page has moved on,
  the page ends where the user's last action put it. A drawing asks for the iso level of the path's first point unless
  the user set one.
- `test_dashboard_trajectory_no_pc1_volumes.py`: the page opens on a PC1 traversal that has coordinates and no volume
  files yet, and offers to decode it. Through Reset, the other tabs and the viewers, each slider position shows the
  volume of the vector listed there.
- `test_dashboard_trajectory.py`: the trajectory creator's path routes, asked as the page asks them: who may ask and for
  which axes, the path through anchors and between two ends, where the anchors come from, and the z-path and GIF files
  that are written.
- `test_dashboard_trajectory_decode.py`: the volume routes, asked as the page asks them: decoding, drawing and saving
  the volumes of a path, the progress of a job, and the volumes analyze left on disk. Tables pin the arithmetic the
  viewers rely on.
- `test_dashboard_trajectory_slots.py`: the script modules that remember which slider slot holds which volume, run in a
  blank page, with the scenario scripts of `tests/dashboard/js/`. They keep the page's own account of the path while it
  changes and while volumes arrive late.
- `test_dashboard_volumes.py`: from the request a user makes to the image on the page, on every page that decodes a
  volume and draws it with ChimeraX. Only `cryodrgn eval_vol` and the ChimeraX program are replaced, so the dashboard's
  own decode and drawing code runs.
- `test_dashboard_volume_requests.py`: what those pages ask the server for, through the routes rather than a browser:
  what a reply holds, what is refused, who may decode, and how ChimeraX is started, how it fails and how several pages
  draw at once.
- `test_dashboard_decode_workers.py`: each decode runs in its own process, one for each GPU. The tests look at what no
  page shows: which process decoded what, a failure or a worker that dies, a dashboard stopped while it decodes, and
  what that process needs of its folders. `worker_calls.py` holds the calls its tests send the workers.
- `test_dashboard_command_builder.py`: the command builder, in the dashboard and as the published site, hands a user a
  command line that works, so the text on the page is given to the parser the command itself uses. The `cryodrgn
  dashboard` command line is tested the same way, including the port it serves on.
- `test_dashboard_figure_columns.py`: a scatter route can answer in a compact columns format, which the page decodes in
  the browser. For any request, that figure is the figure the JSON reply carries.
- `test_dashboard_controls.py`: a control whose handler a test can call may still sit under another element, have no
  size, or lie outside an area that does not scroll. These tests use a real pointer on each page as the browser lays it
  out.
- `test_dashboard_browser_guard.py`: a browser test fails when its page reports something a user would call broken.
  These tests check that the guard catches such a report, and that it lets through a request cancelled because the test
  left the page. They also check the folder a failed test leaves for whoever reads its failure.
- `test_dashboard_run_records.py`: whoever compares two runs of the tests reads in each which fixture run its tests
  had. These tests check that the fingerprint names the particles the pages mark, differs when the latents do, and is
  printed once and kept once by a session, with pytest-xdist or without. Of a failed test that is run again, they check
  that the output and the ledger say so, that a session past its budget fails, and that the script of CI's last job
  fails for a test run again in two jobs.
- `gpu_suite.py`: a script run by hand on a machine with GPUs, in tiers (see [Executing tests](#executing-tests)), and
  not collected by CI. It runs what needs a GPU: the pages a GPU makes available, a real `eval_vol`, a decode shared
  across GPUs, and a 3-D scene drawn with WebGL on a GPU.
- `gpu_suite_chimerax.py`: the real ChimeraX, in place of the fake the other tests use. The script adds the file only
  where ChimeraX and Xvfb run.
- `gpu_suite_plugin.py`: the suite loads it into its own pytest and into the workers of pytest-xdist. It places each
  test in a tier, ends one that runs too long, and keeps the report. It imports no torch, which is why
  `test_dashboard_gpu_suite_plugin.py` can test it in CI.
- `gpu_suite_server.py`: `cryodrgn dashboard` on the machine's GPUs, started as a user starts it: stopped while a decode
  runs, a decode that runs out of GPU memory, and a dashboard started afresh that holds no GPU itself.
- `gpu_suite_pages.py`: journeys that do not fit in the main script: the trajectory creator's GIF dialog at Chromium's
  own limit of WebGL contexts, and fifty volumes of 128 px in the 3-D viewer.
- `gpu_suite_runs.py`: collected only for runs given with `--run`. Their volume options and k-means centres are decoded
  as analyze made them, and a few journeys are driven on the run. Nothing is written into it.
- `gpu_suite_support.py`: the helpers the GPU suite's own files share: a dashboard in a process of its own, what
  nvidia-smi lists of each process, a process that fills a GPU, and a run whose decodes need more of a GPU.


## Shared pieces

- **`tests/dashboard/interface_pages/`**: one driver per page (`ExplorerPage`, `PairPlotPage`, `Latent3dPage`,
  `Landscape3dPage`, `VolumeLandscapePage`, `TrajectoryPage`, `CommandBuilderPage`, `LandingPage` with the
  `NavigationBar` every page has), all built on `DashboardPage`. Methods are a user's actions; `state()` returns what
  the user sees as a plain dict. `controls.py` holds what several pages share: the colour legend, the server file
  dialog, the wait for a plot at rest, and `open_with_webgl()` for journeys that need a scene that redraws.
  `TrajectoryPage.open_until(condition)` inside `overlapping()` returns once the condition holds, without waiting for
  the requests to rest (for a journey that holds a request the page makes as it opens), and
  `TrajectoryPage.wait_for_path(points)` waits until the path drawn goes through given points. Add an action or a state
  field to a driver instead of writing `page.evaluate(...)` in a test.
- **`tests/dashboard/browser_support.py`**: the problems guard (a passing browser test fails if its page reported a page
  error, a console error, or a failed dashboard request it did not `browser_problems.allow(...)`), `HeldReplies` (the
  test decides when and in which order requests are answered, and `release_changed` answers one with the server's reply
  changed) and `RequestActivity` (wait until the page's requests are at rest). Their waits raise `PageStuck` when they
  run out, as the trajectory driver's do, not an `AssertionError`: a strict expected failure must not take a wait for
  its defect. Where `CRYODRGN_TEST_BROWSER_REPORTS` names a folder, as in CI, which uploads it, each failed test of
  this folder leaves a folder of its own there (`report_failed_test`): the failure, the stacks of the threads, the
  installed versions of the packages that draw and serve (`versions.txt`), and of a browser test a screenshot, the
  console and the GPU report of its pages. A test or a helper hands over what would explain a failure with
  `keep_for_the_report(name, data)`: bytes, text, what `json` can write, or a function to ask once the test has
  failed. It is written under `evidence/` of that folder if the test fails, and dropped if it passes.
- **`tests/dashboard/run_records.py`**: what a session leaves for comparing it with another, a job of CI with the next
  or with a developer's machine: the fingerprint of its fixture run (a hash of the latents, the particles at the
  k-means centres and nearest the PC samples, the session's libraries), printed after the tests and kept in the folder
  `CRYODRGN_TEST_RECORDS` names. `tests/conftest.py` loads it as a plugin: with pytest-xdist the main process prints
  and writes, and it loads no conftest below that one. With `CRYODRGN_TEST_RERUNS` it also has the failed tests of this
  folder run again (`Reruns`; pytest-rerunfailures does the running) and keeps their ledger.
- **`tests/dashboard/rerun_ledger.py`**: the ledger of the tests that were run again (`reruns.jsonl`: for each further
  attempt the test, how the attempt ended and the failure before it, in a line and in full) and what it allows: a
  budget of tests for a session, and no test run again in two jobs of one run of CI. As a script it reads the ledgers
  of several jobs; it imports the standard library only, as CI's last job installs nothing.
- **`tests/dashboard/stand_ins.py`**: stand-ins for the GPU and for ChimeraX, at two levels.
  - The decode and the render replaced as wholes, for journeys about which volume is shown where:
    - `stand_in_dashboard` keeps each volume's identity readable in the page (`read_identity`).
    - `stand_in_volume_renders` does the same for the sketched volumes of the landscape pages (`volumes_in_gif`).
  - One level lower, only `cryodrgn eval_vol` and the ChimeraX program are replaced, so the dashboard's own decode,
    cache and ChimeraX code runs:
    - `stand_in_gpu` replaces `eval_vol`, and `fake_chimerax` replaces the ChimeraX program.
    - `chimerax_stand_in_dashboard` is a live server with both, and `StandInDashboard` is `cryodrgn dashboard` on
      stand-in GPUs in a process of its own (`family`, `still_running`), started as the `cryodrgn` command from a script
      (its render processes run the script again as `__mp_main__`, hence its `__main__` guard) in the folder `cwd=`
      names (the tests' own by default); its `ask` gives the status and JSON of a reply, or the reply's text when it is
      not JSON.
    - The stand-in GPU decodes only in the dashboard's decode workers, one process for each GPU; with `gpus` above
      one, a decode of several volumes is shared between them.
    - A decode of one of analyze's points returns analyze's own volume, from which the dashboard works out the
      options it follows (`read_stand_in_volume`).
    - A test holds a decode, names particle rows whose volumes show nothing, or asks which process decoded what,
      through `StandInGPU` (`hold`, `empty`, `decodes()`).
    - From inside a worker already running, files in the run's folder steer the decode: `HOLD_DECODES` holds (the
      GPUs it names, or all of them; `probe` is analyze's point), `FAIL_DECODES` makes a decode fail, and
      `MARK_DECODES` leaves marks (`decode_marks`).
    - A decode a test supplies has to be a function of a module, or a `functools.partial` of one: the workers import
      it by name.
    - The fake ChimeraX saves an image of what it was asked to draw (`read_render`). It sets contour levels as
      ChimeraX 1.9 does, and of a volume that shows nothing, or lies behind the camera, it draws an empty scene
      (`read_render(..., empty=True)` is `None`). Every image a test reads is kept for its report (`images_read`:
      `render-001.gif`, ...). So are the fake's starts, as they are once the test has failed, for a test that read a
      picture or called `forget` or `launches`.
    - With `--offscreen` the fake's first failure ends it with status 70; in a window a failure ends only that
      `--cmd`, the program ends with 0, and its words are in the log.
    - `nothing_shown_map` shows nothing at any level the dashboard asks for; the rows in `StandInGPU.empty` decode
      to it.
    - `hanging()` makes the next starts wait until they are stopped (`left_running`), and `holding()` until
      `release()` (`held`), after which they run as any other start.
    - `stand_in_xvfb` puts a stand-in Xvfb first on `PATH`, the machine's `/tmp` stood in for by a folder of the test
      (`StandInXvfb`): it takes the display it is told (the dashboard tells it one of the user's block,
      `xvfb_displays()`; with `-displayfd` alone, the first free one), ends at once when another server holds that
      display, or refuses `-displayfd` as an Xvfb older than X.Org 1.13 does, and the fake draws in a window only on a
      display one of those servers serves; `StandInXvfb.start(display)` starts someone else's `Xvfb :N`.
- **`tests/dashboard/trajectory_support.py`**: asking the trajectory routes from a Flask test client (`ask`, `refused`,
  `path_for`, `only`, `ANCHORS`), for the two route files of the trajectory creator.
- **`tests/dashboard/trajectory_page_support.py`**: what the five journey files of the trajectory creator share: the
  particles they type (`SIX`, `FIVE`), the PC1 catalog volumes, the page's requests they hold back or watch,
  `linked_run`, `run_with_pc1_particles_as_kmeans_centres` (the fixture run as links in which the particles nearest
  PC1·2 and PC1·5 are k-means centres, as on runs trained on GPUs; `test_dashboard_trajectory_page.py` runs journeys on
  it through `RUNS`, an indirect parameter of its function fixture `stand_in_server`, which picks that run's server
  (`fixture_run_server`, `derived_run_server`: each started once for the file)) and `disagreements` (where the path, the
  list and the volume shown at a slider position do not agree).
- **`tests/dashboard/volumes_support.py`**: what the two volume files share: the run they serve (`run_with_landscape`:
  the fixture run as links, with an analyze folder of its own and a volume landscape of three sketch volumes), the
  routes they ask (`EXPLORER`, `CATALOG`, `TRAJECTORY`, `ANIMATIONS`), what a stand-in image shows (`shown`, `latents`),
  the views and cameras ChimeraX was asked for (`after_turns`, `camera_of`, `same_camera`, `same_direction`,
  `turns_once_round`), `unreadable` (a volume file empty for a while), `nothing_to_show` (a map that shows nothing,
  for a while), `Brake` (holds the stand-in decode, in whichever process it runs, and says when a volume has come to
  it) and `drgnai_run` (a run as `cryodrgn abinit` makes it, with a decoder of random weights; the GPU suite's too).
  `JobClock` is the clock by which the server keeps its decode and render jobs, which a test sets ahead instead of
  waiting (the trajectory files' too). `turns_once_round` does not answer False: it fails, and the failure says what
  each image the test has read shows (which pictures its frames are, of which volume, the turn from each frame to the
  next) and when and what for the fake ChimeraX was started.
- **Fixtures** (`conftest.py`): `dashboard_workdir` (a small trained and analysed run, built on the CPU once per run and
  shared by its xdist workers), `dashboard_linked_run(src, dst)` (that run as a folder of links, for a test that changes
  or adds files), `dashboard_live_url` and its siblings (a server on the run), `flask_client` and its siblings,
  `browser_page` (a page of its own for one test), `playwright_page` (one tab for a module), `dashboard_js` (script
  modules in a blank page), `ports_in_a_row(*kinds)` (ports one after the other that a test holds: `PORT_IN_USE`, or as
  a dashboard that stopped leaves them, `PORT_LEFT_BY_A_DASHBOARD` and `PORT_IN_TIME_WAIT`, which a dashboard may listen
  on and no other program can take meanwhile) and `bound_without_reuse(port)`.


## Conventions

- **Names say what the user gets**: `test_a_second_colour_choice_wins_over_a_late_first_reply`, not
  `test_scatter_generation_counter`. Classes group one situation: `TestExplorerSelection`.
- **One docstring per class** says who is doing what. A test gets a docstring only when its name cannot carry the
  reason, and then it gives the reason (the defect it records, the rule it pins).
- **Act, then compare state.** Prefer one comparison of a dict to a column of single asserts. Where the server holds the
  truth, compare with it: the rows plotted against the rows the route returned, the file written against the selection.
- **Never wait for a fixed time.** No `wait_for_timeout`, no `time.sleep`. Wait for what the user would see
  (`driver.wait_state(...)`) or for the requests to rest (`driver.settle()`).
- **A place on the page is read with the web fonts in, and at rest.** Text is laid out in other fonts until the page's
  own have come from their host, and again when they have. A driver method that reads where something is first waits for
  them (`wait_for_fonts()`, which gives up after a few seconds) and then until the place is the same from one animation
  frame to the next, as `PairPlotPage.legend_box()` does: a page with nothing left to do (`settle()`) may still be
  fitting the labels of its buttons, frame after frame.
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
  `CRYODRGN_REQUIRE_WEBGL=1` turns those skips into failures. Without WebGL Plotly lays a "WebGL is not supported"
  box over a plot, which opens a web page when clicked: a driver action that clicks a plot with the pointer takes it
  away first (`TrajectoryPage.double_click_with_the_pointer`).
- **No test depends on the ports other users hold.** A test that starts `cryodrgn dashboard` or `run_server` without a
  port points `cryodrgn.dashboard.app.DEFAULT_PORT` at a port it holds (`ports_in_a_row`). One that names a port holds
  it, or takes one the system chooses (`--port 0`): 5050 may be another user's dashboard at any time.
  `StandInDashboard`, the GPU suite's `Dashboard` and `DashboardCommand` take one the system chooses: the dashboard
  binds it before it prints its link, and they read the port from the link.
- **A test that was run again is still to be looked at.** CI runs a failed test of this folder again, so that one rare
  failure does not cost a tag its twelve green jobs; it then lists the test at the end of the job and on the summary
  page of the run, and fails the run when the test was run again in two jobs (see
  [Executing tests](#executing-tests)). A test whose failure a second attempt cannot show again, such as a comparison of
  a reply's content that does not print what it saw, is to be marked `@pytest.mark.flaky(reruns=0)`: it is then never
  run again. The rotating-grid test of `test_dashboard_volumes.py` is marked so as well, until what failed it at
  4.3.2-b6 is known.
- `black` and `flake8` as for the rest of the repository; lines up to 88 characters.


## Executing tests

```
pytest tests/dashboard -n4 --dist=loadscope      # everything
pytest tests/dashboard -m browser                # the journeys
pytest tests/dashboard -m "not browser and not jsunit"
CRYODRGN_TEST_RERUNS=2 pytest tests/dashboard    # as CI: a failed test is run again, up to twice
CRYODRGN_TEST_BROWSER_ARGS="--use-angle=vulkan --enable-features=Vulkan --ignore-gpu-blocklist --enable-gpu" \
    pytest tests/dashboard -m browser            # with real WebGL
python tests/dashboard/gpu_suite.py              # on a machine with GPUs: the normal tier (pytest options after it)
python tests/dashboard/gpu_suite.py --fast       # about a minute: is each path that needs a GPU alive?
python tests/dashboard/gpu_suite.py --long       # about ten minutes: everything
python tests/dashboard/gpu_suite.py -n2          # two workers, the fixture run trained on two GPUs
python tests/dashboard/gpu_suite.py --run <run>  # and the tests of gpu_suite_runs.py on a run of one's own
```

The fixture run is trained on the CPU, as in CI, in a Python of its own with at most 8 threads per pool, once per run:
the first xdist worker to need it builds it and the others wait for it. `CRYODRGN_DASHBOARD_TEST_OUTDIR=<folder>` keeps
it between sessions. `gpu_suite.py` trains it instead on as many GPUs as `-n` asks for (one without `-n`; it stops when
the machine has fewer), the first time, while the suite starts, in `$TMPDIR/cryodrgn_gpu_suite/gpus<N>` (under that
variable when it is set: set it where `$TMPDIR` is a folder of each session, as the build takes about 25 s).

**What a run leaves.** Each session prints, after its tests, which fixture run they had: a hash of the latents and the
particles the pages mark. Two runs of the tests whose lines differ did not test the same data, which is the first thing
to rule out when a journey fails in one of them only. `CRYODRGN_TEST_RECORDS=<folder>` keeps the lines there
(`fixture-runs.jsonl`); CI sets it, adds the machine and what pip installed (`environment.txt`) and each test's outcome
and time (`junit-*.xml`), and uploads the folder from every job as `test-records-<os>-py<version>`, whether the job
passed or failed, beside the reports of its failed tests of this folder (`browser-reports-<os>-py<version>`).

**Tests that are run again.** Without `CRYODRGN_TEST_RERUNS` a test runs once, and that is how to run the tests while
working on them. With `CRYODRGN_TEST_RERUNS=2`, which CI sets, a test of this folder that fails is run again, up to
twice (it needs pytest-rerunfailures at the one version the dev extras name), and a rerun is never silent:
- each further attempt is listed after the tests, below the failure before it in full, and has a line in
  `reruns.jsonl` in the records; a failed attempt of a browser test leaves its report folder as any failure does
  (`...-attempt2-...` for the second);
- a session that ran more than three tests again fails, whatever the further attempts did
  (`CRYODRGN_TEST_RERUN_BUDGET`), and a process that is past the budget runs no test again;
- CI's last job, `reruns_across_jobs`, puts the tests that were run again on the summary page of the run and fails
  when the cases of one test function were run again in two jobs, or the steps of one job together ran more tests
  again than the budget (`python tests/dashboard/rerun_ledger.py <folder of the jobs' records>`).

In the JUnit file a test that was run again has an entry for each attempt, and the entry of a failed attempt that was
followed by another holds no failure: the ledger is where to look. A run of the workflow started by hand can leave the
reruns out (`gh workflow run tests.yml --ref <branch> -f rerun_failed_tests=false`); every failure then fails its job.

**A test that hangs.** In CI, once a test has taken 30 minutes, set-up and teardown included, pytest prints the stacks
of all the threads of its process to the log and lets the test go on (`-o faulthandler_timeout=1800`; the longest test
took 913 s at 4.3.2-b7 and about 1,060 s at any tag). That is the place it waits at; which test it is, the log tells by
the line of a test's start that no line with its outcome follows. The stacks land on the line the log was at, often the
start of a test of the other worker, and a wait inside Playwright shows as Playwright's event loop, without the test.
At 45 minutes the test fails with `Failed: Timeout (>2700.0s) from pytest-timeout.` and the line it waited at, and the
session goes on (`--timeout=2700 --timeout-method=signal`; pytest-timeout is one of the dev extras). A test that failed
so is not run again, whatever `CRYODRGN_TEST_RERUNS` says: when it was its first attempt, the ledger has no line for
it. A set-up that tests share and that hung costs the limit once: the tests after it fail at once, with the same
failure. Without `--timeout` no test has a limit, as before. Neither the stacks nor the limit outlast a test's first
failure, of whatever kind: its teardown, another attempt, and the clean-up of a test that was stopped at the limit have
neither. Those, and one long call into compiled code, which a signal does not end, are left to the limit of each of the
two pytest steps (`timeout-minutes`, 60 and 240). At it GitHub ends the step's shell and fails the job, but not pytest,
which runs on with all it started until the job ends (`Terminate orphan process` in the log). So the uploads still run,
as a rule without the JUnit file of that step, which pytest writes as it ends.

**The GPU suite's tiers.** Each runs its own tests and those of the smaller ones. Its time is the script's wall time
with one pytest worker, every GPU of the machine and the fixture run kept from an earlier run (della-rse's two H100s);
the script warns when a run takes longer, and never fails for it.
- `--fast` (60 s): is each path that needs a GPU alive? Chromium draws with WebGL on a GPU; the PC1 traversal decoded on
  the GPUs and shown in both viewers; the explorer's grid decoded on the GPUs; the pages a GPU offers; the k-means
  centres, a path with its Save and two paths at once decoded on one GPU and on all, as analyze made them; requests at
  once from the server's threads, which follow options worked out once; three of CI's decodes of the options analyze
  made its volumes with (a DRGN-AI run's among them), here with CUDA; the real ChimeraX's white image of a volume that
  shows nothing, and its time limit.
- `--normal` (180 s, the default): each check of the current behaviour that needs a GPU. The decodes on one GPU, two and
  all that `--fast` leaves out (a render between two decodes, a DRGN-AI path decoded on one GPU as `eval_vol`, the CPU
  and analyze decode it), the rest of CI's decodes of analyze's options, `cryodrgn dashboard` stopped with SIGTERM while
  it decodes, a dashboard started afresh that works out the options in a decode worker and holds no GPU itself, the
  decode worker of each GPU ready for a page's first path as the page opens, the trajectory creator's 3-D viewer and its
  double click with the pointer, the census of the pages with 3-D plots, and the real ChimeraX: the virtual display once
  `--offscreen` fails, each kind of command list, one display, in the user's block, for the server and its render
  processes.
- `--long` (600 s): everything. The 160-px volume averaged to 128 in the 3-D viewer, fifty volumes of 128 px in it, a
  decode worker's memory over decodes, the DRGN-AI path on every GPU, decodes that run out of GPU memory on a GPU
  another process has filled and a worker that cannot start on one (these need GPUs that no other user's process is on:
  they fail, saying so, where one is), the dashboard stopped with Ctrl-C, the trajectory creator's GIF dialog at
  Chromium's own limit of WebGL contexts, the expected failures that CI holds too, and more of the journeys that CI runs
  on its software renderer, on the pages that draw with WebGL: the 3-D scenes (the orbit animation among them), the
  volume landscape, the explorer, the trajectory creator's plot (a point of it dragged with the pointer), particle sets
  taken off on the run trained there (where the particles nearest PC1 samples are often k-means centres), its 3-D viewer
  through its other journeys, and its GIF dialog.

A test of the suite's own files names its tier with `@pytest.mark.gpu_tier("fast")`; a parametrized test may put a mark
on each parameter (`pytest.param(..., marks=pytest.mark.gpu_tier(...))`), which wins over the function's. A test of
another file has its tier from an entry of `OTHER_FILES` in `gpu_suite.py`. A test in no tier, or an entry that names no
test, stops the run before its tests. `-k` and `-m` narrow a run within its tier (`--long -k <name>` runs any one test).
`--run PATH` (again for more runs) adds the tests of `gpu_suite_runs.py` on runs of one's own that the dashboard can
load, each in its tier; their time does not count.

`gpu_suite.py` starts Chromium on the GPU (unless `CRYODRGN_TEST_BROWSER_ARGS` is set) and fails when a test skips;
`CUDA_VISIBLE_DEVICES=0` checks a machine with one GPU. Where ChimeraX and Xvfb run it adds the tests of the real
ChimeraX (`--no-chimerax` leaves them out; `--chimerax` makes a machine without them an error); it asks ChimeraX for its
version once for each install. It prints the tier, the machine and the checkout first, and after the tests what they
recorded and the run's time: its start-up and tests, a build of the fixture run apart, the slowest tests, on `--long`
what the smaller tiers would take, and last a line for scripts (`GPU suite tier: --normal 157 s of 180 s`). The report
is kept in `reports/` beside the fixture runs, with the set-up, call and teardown of each test, and what changed since
the last run of the same tier on the same host, GPUs and workers.
