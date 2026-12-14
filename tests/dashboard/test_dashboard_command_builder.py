"""The command builder, in the dashboard and as the published site; ``cryodrgn dashboard``.

The builder exists to hand a user a command line that works. Its journeys therefore give
the text on the page to the parser the command itself uses (``add_args`` of
``cryodrgn.commands.<name>``) and compare what that parser reads with what was typed.

The ``cryodrgn dashboard`` command line (``TestDashboardCLI``), on a default port and a
port asked for that the test holds, and the port it serves on
(``TestDashboardCLIPort``). The default port in use passed over for the next free one,
named in a line before the link. A port asked for in use, every port tried in use, a
port number out of range and a Unix-socket host refused before the link is printed or
opened. A port left by a dashboard that stopped, in FIN_WAIT or TIME_WAIT, served on
again. ``--port 0`` for 127.0.0.1, localhost, 0.0.0.0 and ::1, and an empty host served
on 127.0.0.1. With ``--debug``, the process the reloader starts serving on the socket
and token handed over, printing no link.
"""

from __future__ import annotations

import argparse
import contextlib
import copy
import functools
import http.server
import importlib
import io
import logging
import os
import shutil
import socket
import subprocess
import threading
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import pytest
import yaml

from cryodrgn.commands import dashboard as dash_cli
from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard.command_builder_data import (
    COMMAND_BUILDER_COMMAND_KEYS,
    COMMAND_BUILDER_SCHEMA,
)
from cryodrgn.dashboard.command_builder_page import (
    _rewrite_root_paths,
    main as build_site,
    render_command_builder_html,
)
from tests.dashboard.conftest import (
    PORT_IN_TIME_WAIT,
    PORT_IN_USE,
    PORT_LEFT_BY_A_DASHBOARD,
    bound_without_reuse,
    ports_in_a_row,
)
from tests.dashboard.interface_pages import VIEWPORT
from tests.dashboard.interface_pages.command_builder import (
    CommandBuilderPage,
    split_command,
)

pytestmark = pytest.mark.dashboard

COMMANDS = list(COMMAND_BUILDER_COMMAND_KEYS)
ANALYSIS = [command for command in COMMANDS if command.startswith("analyze")]
RECONSTRUCTION = [command for command in COMMANDS if command not in ANALYSIS]
#: The fields of the form that stand for positional arguments, by their labels.
POSITIONAL = {"Particles": "particles", "Workdir": "workdir", "Epoch": "epoch"}
REPOSITORY = "https://github.com/ml-struct-bio/cryodrgn"


# ---------------------------------------------------------------------------
# The commands' own parsers, and the schema in the terms of the page
# ---------------------------------------------------------------------------


@functools.lru_cache(maxsize=None)
def real_parser(command: str) -> argparse.ArgumentParser:
    """The parser ``cryodrgn <command>`` itself uses."""
    parser = argparse.ArgumentParser(prog=f"cryodrgn {command}")
    importlib.import_module(f"cryodrgn.commands.{command}").add_args(parser)
    return parser


def arguments(command: str) -> dict[str, argparse.Action]:
    """The command's arguments, by each option name and by ``dest`` for positional ones."""
    named = {}
    for action in real_parser(command)._actions:
        for name in action.option_strings or [action.dest]:
            named[name] = action
    return named


def argument_of(command: str, field: dict) -> argparse.Action:
    """The argument of ``command`` that a field of its form stands for."""
    return arguments(command)[field["option"] or POSITIONAL[field["label"]]]


def read_by_the_parser(argv: list[str]) -> dict:
    """What ``cryodrgn`` reads from a command line. A line it refuses fails the test."""
    assert argv[0] == "cryodrgn", argv
    refusal = io.StringIO()
    try:
        with contextlib.redirect_stderr(refusal):
            return vars(real_parser(argv[1]).parse_args(argv[2:]))
    except SystemExit:
        pytest.fail(f"cryodrgn {argv[1]} refuses {argv[2:]}:\n{refusal.getvalue()}")


def printed_help(command: str, argument: argparse.Action) -> str:
    """The help of an argument as ``cryodrgn <command> --help`` prints it, on one line."""
    values = {**vars(argument), "prog": real_parser(command).prog}
    return " ".join((argument.help % values).split())


def a_value_for(field: dict, argument: argparse.Action, n: int) -> tuple | None:
    """Something to enter into a field, and what the parser then reads.

    A box is ticked or unticked and a choice changed, so that their option has to appear
    on the line (``None``: nothing else to choose). Numbers differ from field to field;
    text has a space in it, which the builder must quote.
    """
    if field["kind"] == "check":
        return not field["value"], argument.const
    if field["kind"] == "choice":
        others = [choice for choice in field["choices"] if choice != field["value"]]
        return (others[0], others[0]) if others else None
    if argument.type is float:
        entered = f"0.{n + 1}"
    elif argument.type is int or field["kind"] == "number":
        entered = str(n + 2)
    else:
        entered = f"my data/file {n}.pkl"
    return entered, argument.type(entered) if argument.type else entered


def as_listed(field: dict) -> tuple:
    """What a field shows of its schema entry: option, kind, untouched content, choices."""
    untouched = field["value"] if "default" not in field else field["default"]
    return field["option"], field["kind"], untouched, field.get("choices")


def listed(command: str) -> dict[str, tuple]:
    """The fields the schema lists for ``command``: each one's group, then what
    ``as_listed`` reads off the page."""
    fields = {}
    for group in COMMAND_BUILDER_SCHEMA[command]:
        for entry in group["args"]:
            kind, key = entry["w"], entry["id"]
            option = "--no-amp" if kind == "no_amp" else entry["cli"][0]
            if kind == "norm2":
                shows = {
                    f"{key}_a": ("text", "shift", None),
                    f"{key}_b": ("text", "scale", None),
                }
            elif kind == "select":
                chosen = entry.get("default", entry["choices"][0])
                shows = {key: ("choice", chosen, entry["choices"])}
            elif kind in ("flag_true", "flag_false", "no_amp"):
                shows = {key: ("check", kind != "flag_true", None)}
            else:
                empty = "(omit if blank)" if kind == "text" else ""
                shows = {key: (kind, entry.get("placeholder", empty), None)}
            fields.update({k: (group["title"], option, *v) for k, v in shows.items()})
    return fields


# ---------------------------------------------------------------------------
# Servers
# ---------------------------------------------------------------------------


@contextlib.contextmanager
def live(app):
    """A dashboard on a port of its own, for launches ``dashboard_live_server`` lacks."""
    from werkzeug.serving import make_server

    server = make_server("127.0.0.1", 0, app, threaded=True)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield f"http://127.0.0.1:{server.server_port}"
    finally:
        server.shutdown()
        thread.join(timeout=10)


@contextlib.contextmanager
def static_files(folder: Path):
    """A plain web server on ``folder``, as GitHub Pages is for the published site."""

    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *args) -> None:
            pass

    server = http.server.ThreadingHTTPServer(
        ("127.0.0.1", 0), functools.partial(Quiet, directory=str(folder))
    )
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        yield f"http://127.0.0.1:{server.server_address[1]}"
    finally:
        server.shutdown()
        server.server_close()


# ---------------------------------------------------------------------------
# Journeys
# ---------------------------------------------------------------------------

#: What turns a command's tilt mode on, in order: options of its form and what each is
#: given (``True`` ticks a box). abinit_het_old's tilt pairs need both of its switches.
TILT_MODE = {
    "abinit": [("--subtomogram-averaging", True)],
    "abinit_het_old": [("--encode-mode", "tilt"), ("--tilt", "tilt pairs.mrcs")],
    "abinit_homo_old": [("--tilt", "tilt pairs.mrcs")],
    "train_vae": [("--encode-mode", "tilt")],
    "backproject_voxel": [("--tilt", True)],
}
#: The options a command reads only in that mode: until it is on they are disabled and
#: left off the command line.
WAIT_FOR_TILT_MODE = {
    "abinit": [
        "--ntilts",
        "-d",
        "-a",
        "--tilt-scheme",
        "--ntilts-pose-search",
        "--tilt-axis-angle",
        "--no-dose-exposure-correction",
        "--no-dose-exposure-pose-search",
    ],
    "abinit_het_old": ["--enc-only", "--tilt", "--tilt-deg"],
    "abinit_homo_old": ["--tilt-deg"],
    "train_vae": [
        "--ntilts",
        "--random-tilts",
        "--t-emb-dim",
        "--tlayers",
        "--tdim",
        "-d",
        "-a",
        "--tilt-scheme",
    ],
    "backproject_voxel": ["--ntilts", "--force-ntilts", "-d", "-a", "--tilt-scheme"],
}


class _FormsOfEveryCommand:
    """What holds for the form of every command, however the builder is served.

    ``builder`` is the page, open once for the class. ``forms`` is every command's form
    as it first appears: it is read before any test of the class types into the page.
    """

    @pytest.fixture(scope="class")
    @classmethod
    def opened(cls, builder) -> dict:
        """The page as it comes up."""
        return builder.state()

    @pytest.fixture(scope="class", autouse=True)
    @classmethod
    def forms(cls, builder, opened) -> dict:
        forms = {}
        for command in opened["commands"]:
            builder.choose_command(command)
            forms[command] = {**builder.state(), "fields": builder.fields()}
        return forms

    def fields_to_fill(self, builder, fields: list[dict]):
        """The fields a journey types into, each made reachable first."""
        return fields

    def reach(self, builder, field: dict) -> None:
        """Make a field of the chosen command reachable: a dashboard shows them all."""

    def turn_tilt_mode_on(self, builder, command: str, fields: list[dict]) -> dict:
        """Give the switches of ``TILT_MODE`` their values: what the parser reads of
        each, by its ``dest``."""
        by_option = {field["option"]: field for field in fields}
        read = {}
        for option, value in TILT_MODE.get(command, []):
            self.reach(builder, by_option[option])
            builder.set(by_option[option], value)
            read[argument_of(command, by_option[option]).dest] = value
        return read

    def test_the_menu_holds_every_command_and_shows_one_form_at_a_time(self, forms):
        assert sorted(forms) == sorted(COMMANDS)
        assert {c: form["panels"] for c, form in forms.items()} == {
            c: [c] for c in COMMANDS
        }
        assert {c: split_command(form["text"])[:2] for c, form in forms.items()} == {
            c: ["cryodrgn", c] for c in COMMANDS
        }

    @pytest.mark.parametrize("command", COMMANDS)
    def test_a_form_presents_its_command_as_the_command_does(self, forms, command):
        """Every field stands for an argument of the command and carries its help as
        tooltip (``--ctf`` adds the run's file); what the command requires is under
        Required."""
        fields = forms[command]["fields"]
        stands_for = {field["id"]: argument_of(command, field) for field in fields}
        required = {
            argument.dest
            for argument in real_parser(command)._actions
            if argument.required or not argument.option_strings
        }
        under_required = {
            stands_for[field["id"]].dest
            for field in fields
            if field["group"] == "Required"
        }
        printed = {
            key: printed_help(command, argument)
            for key, argument in stands_for.items()
            if argument.help
        }
        tooltips = {field["id"]: field["help"] for field in fields}
        assert required - under_required == set()
        assert {
            key: tooltips[key][: len(text)] for key, text in printed.items()
        } == printed

    def test_the_forms_hold_what_the_schema_lists(self, forms):
        """Every group of the schema has its fields, as the schema lists them, in both
        renderings."""
        left_out = {}
        for command in COMMANDS:
            schema = listed(command)
            shown = {
                field["id"]: as_listed(field)
                for field in forms[command]["fields"]
                if field["id"] in schema
            }
            assert shown == {key: schema[key][1:] for key in shown}, command
            groups = sorted({schema[key][0] for key in set(schema) - set(shown)})
            left_out.update({command: groups} if groups else {})
        assert left_out == {}

    @pytest.mark.parametrize("command", COMMANDS)
    def test_the_real_parser_reads_back_what_is_typed(self, builder, forms, command):
        """Its tilt mode turned on first, so that no field waits for it."""
        builder.choose_command(command)
        switched = self.turn_tilt_mode_on(builder, command, forms[command]["fields"])
        typed: dict[str, list] = {dest: [value] for dest, value in switched.items()}
        fields = self.fields_to_fill(builder, forms[command]["fields"])
        for n, field in enumerate(fields):
            if field["option"] in dict(TILT_MODE.get(command, [])):
                continue
            argument = argument_of(command, field)
            value = a_value_for(field, argument, n)
            if value:
                builder.set(field, value[0])
                typed.setdefault(argument.dest, []).append(value[1])
        text = builder.state()["text"]
        read = read_by_the_parser(split_command(text))
        assert {dest: read[dest] for dest in typed} == {
            dest: values if isinstance(read[dest], list) else values[0]
            for dest, values in typed.items()
        }
        broken_after_an_option = [
            line for line in text.splitlines()[:-1] if line.split()[-2].startswith("-")
        ]
        assert broken_after_an_option == []

    def test_no_form_opens_in_tilt_mode(self, forms):
        """The options a command reads only in tilt mode are disabled as its form first
        appears, and nothing else is."""
        assert {
            command: sorted(
                f["option"] for f in forms[command]["fields"] if f["disabled"]
            )
            for command in COMMANDS
        } == {
            command: sorted(WAIT_FOR_TILT_MODE.get(command, [])) for command in COMMANDS
        }

    @pytest.mark.parametrize("command", sorted(TILT_MODE))
    def test_the_tilt_mode_lets_its_options_into_the_command(
        self, builder, forms, command
    ):
        """With the mode on, what is typed into its options is on the command line.
        Turned off at its first switch, the options are disabled and leave the line;
        turned on again, they are back as they were typed."""
        builder.open().choose_command(command)
        for n, field in enumerate(forms[command]["fields"]):
            if field["group"] == "Required" and field["value"] == "":  # no run here
                builder.set(
                    field, a_value_for(field, argument_of(command, field), n)[0]
                )
        fields = {field["option"]: field for field in forms[command]["fields"]}
        typed = self.turn_tilt_mode_on(builder, command, forms[command]["fields"])
        switches = dict(TILT_MODE[command])
        waiting = [o for o in WAIT_FOR_TILT_MODE[command] if o not in switches]
        for n, option in enumerate(waiting):
            argument = argument_of(command, fields[option])
            value = a_value_for(fields[option], argument, n)
            self.reach(builder, fields[option])
            builder.set(fields[option], value[0])
            typed[argument.dest] = value[1]
        on = builder.argv()
        switch, value = TILT_MODE[command][0]
        self.reach(builder, fields[switch])
        builder.set(fields[switch], fields[switch]["value"])  # as the form opened
        off, still = builder.argv(), builder.fields()
        builder.set(fields[switch], value)
        parser = real_parser(command)
        assert {dest: read_by_the_parser(on)[dest] for dest in typed} == typed
        assert {dest: read_by_the_parser(off)[dest] for dest in typed} == {
            dest: parser.get_default(dest) for dest in typed
        }
        assert sorted(f["option"] for f in still if f["disabled"]) == sorted(
            WAIT_FOR_TILT_MODE[command]
        )
        assert builder.argv() == on


class TestBuilderInTheDashboard(_FormsOfEveryCommand):
    """A user of a dashboard on a ``train_vae`` run opens its command builder."""

    @pytest.fixture(scope="class")
    @classmethod
    def builder(cls, playwright_browser, dashboard_live_url):
        context = playwright_browser.new_context(viewport=VIEWPORT)
        yield CommandBuilderPage(context.new_page(), dashboard_live_url).open()
        context.close()

    def test_it_opens_on_the_run_with_its_command_and_inputs(
        self, opened, forms, dashboard_experiment
    ):
        run = dashboard_experiment
        inputs = run.train_configs["dataset_args"]
        read = {
            c: read_by_the_parser(split_command(forms[c]["text"])) for c in COMMANDS
        }
        assert opened["command"] == "train_vae"
        assert (read["train_vae"]["poses"], read["train_vae"]["zdim"]) == (
            inputs["poses"],
            run.z.shape[1],
        )
        assert {
            c: (read[c]["particles"], read[c]["ctf"], read[c]["outdir"])
            for c in RECONSTRUCTION
        } == {
            c: (inputs["particles"], inputs["ctf"], f"{run.workdir}/001_{c}")
            for c in RECONSTRUCTION
        }
        assert {
            c: (read[c]["workdir"], int(read[c]["epoch"]), read[c]["outdir"])
            for c in ANALYSIS
        } == {c: (run.workdir, run.epoch, None) for c in ANALYSIS}

    def test_plus_and_minus_renumber_the_output_folder(self, builder):
        builder.choose_command("abinit")
        stepped = {}
        for folder in ("001_abinit", "runs/007_my run", "plain", "", "998_x"):
            builder.fill("ab_out", folder)
            builder.step_output_folder(+1)
            builder.step_output_folder(+1)
            up = builder.value("ab_out")
            for _ in range(3):
                builder.step_output_folder(-1)
            stepped[folder] = (up, builder.value("ab_out"))
        assert stepped == {
            "001_abinit": ("003_abinit", "001_abinit"),
            "runs/007_my run": ("runs/009_my run", "runs/006_my run"),
            "plain": ("003_abinit", "001_abinit"),
            "": ("003_abinit", "001_abinit"),
            "998_x": ("999_x", "996_x"),
        }
        assert read_by_the_parser(builder.argv())["outdir"] == os.path.abspath("996_x")

    def test_colourize_paints_each_group_of_arguments_without_changing_them(
        self, builder, forms
    ):
        builder.open().choose_command("train_nn")
        fields = {field["option"]: field for field in forms["train_nn"]["fields"]}
        builder.set(fields["--lazy"], True)  # group "Dataset loading"
        builder.set(fields["--dim"], 256)  # group "Network Architecture"
        plain = builder.state()
        builder.colourize()
        painted = builder.state()
        builder.colourize()
        again = builder.state()
        assert [s["coloured"] for s in (plain, painted, again)] == [False, True, False]
        assert [s["hues"] for s in (plain, painted, again)] == [0, 3, 0]
        assert split_command(painted["text"]) == split_command(plain["text"])
        assert again["text"] == plain["text"]

    def test_copy_puts_the_command_on_the_clipboard(self, builder):
        shown = builder.state()["text"]
        refused = builder.copy(allowed=False)
        copied = builder.copy()
        assert refused["said"] == "Copy failed — select the command manually."
        assert copied == {"said": "Copied.", "clipboard": shown}


_TRAINED = {"-n": "total epochs", "-b": "images"}
_ANALYSED = {"Epoch": "epochs"}
#: What each number of a form counts, as the static site says beside it.
UNITS = {
    "abinit": {
        "-n": "total epochs",
        "--epochs-pose-search": "epochs",
        "--epochs-sgd": "epochs",
        "--batch-size-hps": "images",
        "--batch-size-known-poses": "images",
        "--batch-size-sgd": "images",
        "--pose-only-phase": "images",
    },
    "abinit_het_old": {**_TRAINED, "--l-ramp-epochs": "epochs"},
    "abinit_homo_old": {**_TRAINED, "--l-ramp-epochs": "epochs"},
    "train_vae": _TRAINED,
    "train_nn": _TRAINED,
    "train_dec": _TRAINED,
    "backproject_voxel": {"-b": "images"},
    "analyze": _ANALYSED,
    "analyze_landscape": _ANALYSED,
    "analyze_landscape_full": {
        **_ANALYSED,
        "--batch-size": "images",
        "--test-batch-size": "images",
        "--epochs": "epochs",
    },
}
_AI = {
    "label": "cryoDRGN-AI manuscript",
    "link": "https://www.nature.com/articles/s41592-025-02720-4",
}
_ONE = {
    "label": "cryoDRGN1 manuscript",
    "link": "https://www.nature.com/articles/s41592-020-01049-4",
}
_TWO = {
    "label": "cryoDRGN2 manuscript",
    "link": "https://openaccess.thecvf.com/content/ICCV2021/papers/Zhong_CryoDRGN2_Ab_"
    "Initio_Neural_Reconstruction_of_3D_Protein_Structures_From_ICCV_2021_paper.pdf",
}
#: The manuscript the header of the static site links for a command; the others have none.
MANUSCRIPT = {
    "abinit": _AI,
    "train_dec": _AI,
    "train_vae": _ONE,
    "train_nn": _ONE,
    "abinit_het_old": _TWO,
    "abinit_homo_old": _TWO,
}


class TestPublishedBuilder(_FormsOfEveryCommand):
    """A visitor of the static site, which runs the page's script in a mode of its own.

    Its group cards, the sizing of its always-visible fields and its header exist only
    there: a script that fails in that mode alone passes every dashboard test.
    """

    @pytest.fixture(scope="class")
    @classmethod
    def site(cls, tmp_path_factory):
        """The site as its command writes it, served under ``/cryodrgn/`` as on GitHub."""
        root = tmp_path_factory.mktemp("published")
        folder, options = str(root / "cryodrgn"), ["--base-path", "/cryodrgn/"]
        assert build_site(["-o", folder, *options, "--repo-url", REPOSITORY]) == 0
        with static_files(root) as url:
            yield url

    @pytest.fixture(scope="class")
    @classmethod
    def asked(cls) -> list[str]:
        """Every address the page asks for, from its first request on."""
        return []

    @pytest.fixture(scope="class")
    @classmethod
    def builder(cls, playwright_browser, site, asked):
        context = playwright_browser.new_context(viewport=VIEWPORT)
        page = context.new_page()
        page.on("request", lambda request: asked.append(request.url))
        yield CommandBuilderPage(page, site, path="/cryodrgn/").open()
        context.close()

    def fields_to_fill(self, builder, fields):
        """The fields on screen, then the first option of each card, its card opened."""
        yield from (field for field in fields if field["shown"])
        cards: dict[str, list[dict]] = {}
        for field in fields:
            if not field["shown"]:
                cards.setdefault(field["group"], []).append(field)
        for title, inside in cards.items():
            builder.open_card(title)
            yield from (f for f in inside if f["option"] == inside[0]["option"])

    def reach(self, builder, field):
        """A field of a card: its card opened."""
        if not field["shown"]:
            builder.open_card(field["group"])

    def test_it_opens_on_abinit_with_every_file_from_under_its_project_path(
        self, site, asked, opened
    ):
        """GitHub Pages serves a project under ``/<repository>/``: a link that starts at
        the root of the host leaves the site."""
        own = [urlsplit(url).path for url in asked if url.startswith(site)]
        assert len(own) > 10
        assert [path for path in own if not path.startswith("/cryodrgn/")] == []
        assert (opened["command"], opened["text"]) == (
            "abinit",
            "cryodrgn abinit -o 001_abinit --zdim 8",
        )

    def test_the_header_describes_the_command_and_links_its_manuscript(self, forms):
        about = {}
        for command in COMMANDS:
            doc = importlib.import_module(f"cryodrgn.commands.{command}").__doc__
            about[command] = " ".join(doc.strip().split("\n\n")[0].split())
        assert {c: forms[c]["about"] for c in COMMANDS} == about
        assert {c: forms[c]["manuscript"] for c in COMMANDS} == {
            c: MANUSCRIPT.get(c, "none") for c in COMMANDS
        }

    def test_the_unit_beside_a_number_says_what_it_counts(self, forms):
        """``-N`` of the landscape commands counts volumes, not epochs (as ``-n`` does);
        ``--pose-only-phase`` counts images and ``--n-frequencies-per-epoch``
        frequencies, though their names hold "epoch"."""
        units = {
            c: {
                f["option"] or f["label"]: f["unit"]
                for f in forms[c]["fields"]
                if f["unit"]
            }
            for c in COMMANDS
        }
        assert units == UNITS

    def test_options_carry_the_short_name_their_help_gives_them(self, forms):
        names = {field["option"]: field["name"] for field in forms["abinit"]["fields"]}
        expected = {
            "--wd": "weight decay",
            "--lazy": "lazy data loading",
            "--load": "checkpoint",
            "--lr-pose-table": "learning rate (pose table)",
            "--ind": "filtering .pkl",
            "--max-threads": "",  # its help says no more than its name
            "-n": "",  # its unit says it
        }
        assert {option: names[option] for option in expected} == expected

    def test_cards_open_one_at_a_time_and_close_again(self, builder):
        builder.open().choose_command("abinit")
        steps = {"closed": builder.state()}
        builder.open_card("Optimizers")
        steps["one open"] = builder.state()
        builder.open_card("Masking")
        steps["another instead"] = builder.state()
        builder.close_card("×")
        steps["closed by its ×"] = builder.state()
        builder.open_card("Losses")
        builder.close_card("title")
        steps["closed by its title"] = builder.state()
        builder.open_card("Pose search")
        builder.choose_command("train_vae")
        builder.choose_command("abinit")
        steps["after another command"] = builder.state()
        order = steps["closed"]["cards"]
        assert {
            step: (s["open_card"], s["card_fields"] > 0) for step, s in steps.items()
        } == {
            "closed": (None, False),
            "one open": ("Optimizers", True),
            "another instead": ("Masking", True),
            "closed by its ×": (None, False),
            "closed by its title": (None, False),
            "after another command": (None, False),
        }
        assert steps["one open"]["cards"][0] == "Optimizers"
        assert [s["cards"] for s in steps.values() if not s["open_card"]] == [order] * 4

    @pytest.mark.xfail(
        strict=True,
        reason="opening a second card puts the first one last in the list of the other "
        "groups, until all are closed",
    )
    def test_the_other_groups_keep_their_order_beside_an_open_card(self, builder):
        builder.open().choose_command("abinit")
        order = builder.state()["cards"]
        builder.open_card("Optimizers")
        builder.open_card("Masking")
        assert builder.state()["cards"][1:] == [t for t in order if t != "Masking"]

    def test_the_tilt_series_options_are_a_card_as_in_abinit(self, forms):
        """``train_vae`` keeps them in a card of the advanced parameters, as ``abinit``
        does; ``backproject_voxel``, which has no cards, shows them with its form."""
        ntilts = {
            command: next(
                f for f in forms[command]["fields"] if f["option"] == "--ntilts"
            )
            for command in ("abinit", "train_vae", "backproject_voxel")
        }
        assert {
            command: (field["group"], field["group"] in forms[command]["cards"])
            for command, field in ntilts.items()
        } == {
            "abinit": ("Subtomogram averaging", True),
            "train_vae": ("Tilt series parameters", True),
            "backproject_voxel": ("Tilt series parameters", False),
        }

    def test_a_short_window_scrolls_to_every_option(self, builder):
        """In a window 650 px tall (a laptop screen 768 px tall, less the browser's bars)
        the form scrolls in its box below the header: every option of every command can
        be brought on screen, those of a card once a click on its title has opened it.
        The page used to hold the form to the window and squeeze the advanced parameters
        to nothing there."""
        builder.open()
        builder.resize_window(VIEWPORT["width"], 650)
        out_of_reach = {}
        try:
            for command in COMMANDS:
                builder.choose_command(command)
                missed = builder.out_of_reach()
                out_of_reach.update({command: missed} if missed else {})
        finally:
            builder.resize_window(VIEWPORT["width"], VIEWPORT["height"])
        assert out_of_reach == {}

    def test_the_batch_size_buttons_scale_every_batch_size(self, builder):
        """``abinit`` has three batch sizes on screen; those of ``analyze_landscape_full``
        are in a card. A size that was never typed starts from its default."""

        def sizes() -> list:
            read = read_by_the_parser(builder.argv())
            return [read[dest] for dest in sorted(read) if "batch_size" in dest]

        scaled = {}
        for command, card, required in (
            ("abinit", None, {"ab_particles": "particles.mrcs"}),
            (
                "analyze_landscape_full",
                "Volume mapping arguments",
                {"alfull_workdir": "run", "alfull_epoch": 2},
            ),
        ):
            builder.open().choose_command(command)
            for field_id, value in required.items():
                builder.fill(field_id, value)
            if card:
                builder.open_card(card)
            builder.scale_batch_sizes("2")
            doubled = sizes()
            for _ in range(3):
                builder.scale_batch_sizes("0.5")
            scaled[command] = (doubled, sizes())
        builder.fill("alfull_batch_size", 1)
        builder.scale_batch_sizes("0.5")
        assert scaled == {
            "abinit": ([32, 128, 256], [4, 16, 32]),
            "analyze_landscape_full": ([128, 2000], [16, 250]),
        }
        assert sizes() == [1, 125]

    @pytest.mark.parametrize(
        "command",
        [
            pytest.param(
                c,
                marks=pytest.mark.xfail(
                    strict=True,
                    reason="the label of -b is a few pixels too wide for its box and "
                    "does not shrink with the rest, so the sizing gives up at its "
                    "smallest: 'Backprojection parameters' is drawn at 40% in a window "
                    "1400 px wide or narrower (it is whole at 1600 px)",
                ),
            )
            if c == "backproject_voxel"
            else c
            for c in COMMANDS
        ],
    )
    def test_the_fields_always_on_screen_are_whole_and_full_size(self, forms, command):
        assert (forms[command]["field_scale"], forms[command]["cut_off"]) == (1, [])

    def test_a_narrower_window_shrinks_them_and_a_wide_one_restores_them(self, builder):
        builder.choose_command("abinit")
        builder.resize(1160, then="s.field_scale < 1")
        builder.resize(VIEWPORT["width"], then="s.field_scale === 1")
        assert builder.state()["cut_off"] == []

    @pytest.mark.xfail(
        strict=True,
        reason="in a window 1160 px wide abinit's dataset fields shrink to their smallest "
        "(40%) and --tilt-ind and --max-threads are still cut off: shrinking does not "
        "reduce what overflows",
    )
    def test_shrunken_fields_are_whole(self, builder):
        builder.choose_command("abinit")
        builder.resize(1160, then="s.field_scale < 1")
        cut_off = builder.state()["cut_off"]
        builder.resize(VIEWPORT["width"], then="s.field_scale === 1")
        assert cut_off == []


class TestBuilderWithoutARun:
    """``cryodrgn dashboard <folder of runs> --command-builder``: no run is loaded until
    the user picks one in the header, and the form takes its inputs from that run."""

    #: Runs by what their configuration records, and the command the form opens on.
    OPENS_ON = {
        "a_made_by_train_dec": "train_dec",
        "b_poses_and_no_encoder": "train_nn",
        "c_neither": "abinit",
    }

    @pytest.fixture(scope="class")
    @classmethod
    def runs(cls, tmp_path_factory, dashboard_experiment) -> dict[str, str]:
        """Small copies of the fixture run that differ in their ``config.yaml``."""
        like, parent = dashboard_experiment, tmp_path_factory.mktemp("runs")
        kmeans = f"analyze.{like.epoch}/kmeans{like.kmeans_folder_id}"
        kept = [f"z.{like.epoch}.pkl", f"analyze.{like.epoch}/umap.pkl"]
        kept += [
            f"{kmeans}/{name}"
            for name in ("labels.pkl", "centers.txt", "centers_ind.txt")
        ]
        for name in cls.OPENS_ON:
            run = parent / name
            (run / kmeans).mkdir(parents=True)
            for file in kept:
                shutil.copy(f"{like.workdir}/{file}", run / file)
            configs = copy.deepcopy(like.train_configs)
            configs["cmd"] = ["python", "train.py"]
            if name.startswith("a"):
                configs["cmd"] = ["/env/bin/cryodrgn", "train_dec", "particles.mrcs"]
            else:
                del configs["model_args"]["encode_mode"]
            if name.startswith("c"):  # no command on record either; its own poses serve
                del configs["cmd"]
                poses = configs["dataset_args"].pop("poses")
                shutil.copy(poses, run / f"pose.{like.epoch}.pkl")
            (run / "config.yaml").write_text(yaml.safe_dump(configs))
        return {name: str(parent / name) for name in cls.OPENS_ON}

    @pytest.fixture(scope="class")
    @classmethod
    def launched(cls, runs):
        folder = os.path.dirname(next(iter(runs.values())))
        with live(dash_app.create_app(workdir=None, discovery_root=folder)) as url:
            yield url

    def test_the_form_follows_the_run_picked_in_the_header(
        self, browser_page, launched, runs, dashboard_experiment
    ):
        builder = CommandBuilderPage(browser_page, launched).open()
        particles = dashboard_experiment.train_configs["dataset_args"]["particles"]

        def form() -> tuple:
            state = builder.state()
            if not state["run"]:
                return state["command"], state["text"]
            read = read_by_the_parser(split_command(state["text"]))
            return state["command"], read["particles"], read["outdir"]

        seen = {"no run": form()}
        for name in runs:
            builder.nav.choose_run(name)
            seen[name] = form()
        builder.nav.choose_no_run()
        seen["no run again"] = form()
        package_defaults = ("abinit", "cryodrgn abinit -o 001_abinit --zdim 8")
        assert seen == {
            "no run": package_defaults,
            **{
                name: (command, particles, f"{runs[name]}/001_{command}")
                for name, command in self.OPENS_ON.items()
            },
            "no run again": package_defaults,
        }


# ---------------------------------------------------------------------------
# What the static site's command writes
# ---------------------------------------------------------------------------


class _Elements(HTMLParser):
    """The attributes of a document's elements, by class name; ``text`` is what an
    element says before its first child."""

    def __init__(self, html: str) -> None:
        super().__init__()
        self.by_class: dict[str, dict] = {}
        self.base = None
        self._opened: dict | None = None
        self.feed(html)

    def handle_starttag(self, tag, attrs) -> None:
        attrs = dict(attrs)
        if tag == "base":
            self.base = attrs["href"]
        for name in (attrs.get("class") or "").split():
            self.by_class.setdefault(name, attrs)
        self._opened = attrs

    def handle_data(self, data) -> None:
        if self._opened is not None and data.strip():
            self._opened.setdefault("text", data.strip())
        self._opened = None


class TestStaticSiteBuild:
    """``python -m cryodrgn.dashboard.command_builder_page`` writes the site a release
    publishes: for the place it will be served from, and naming the release."""

    @pytest.mark.parametrize(
        "repository, arguments, base, code",
        [
            (None, [], "/cryodrgn/", REPOSITORY),
            ("someone/a-fork", [], "/a-fork/", "https://github.com/someone/a-fork"),
            (
                "someone/a-fork",
                [
                    "--base-path",
                    "/docs/builder",
                    "--repo-url",
                    "https://example.org/code",
                ],
                "/docs/builder/",
                "https://example.org/code",
            ),
        ],
    )
    def test_it_is_built_for_the_repository_it_is_published_from(
        self, monkeypatch, tmp_path, repository, arguments, base, code
    ):
        monkeypatch.setenv("CRYODRGN_VERSION", "4.3.1")
        monkeypatch.delenv("GITHUB_REPOSITORY", raising=False)
        if repository:
            monkeypatch.setenv("GITHUB_REPOSITORY", repository)
        folder = tmp_path / "site"
        (folder / "from an older build").mkdir(parents=True)
        assert build_site(["-o", str(folder), *arguments]) == 0
        page = _Elements((folder / "index.html").read_text(encoding="utf-8"))
        assert sorted(os.listdir(folder)) == [".nojekyll", "index.html", "static"]
        assert (page.base, page.by_class["nav-github-release-link"]["href"]) == (
            base,
            f"{code}/tree/4.3.1",
        )

    @pytest.mark.parametrize(
        "version, label, hint, tree",
        [
            ("4.3.1", "v4.3.1", "cryoDRGN 4.3.1", "/tree/4.3.1"),
            ("4.3.0a8+local", "v4.3.0a8", "cryoDRGN 4.3.0a8+local", "/tree/4.3.0-a8"),
            ("4.3.0-a8", "v4.3.0-a8", "cryoDRGN 4.3.0-a8", "/tree/4.3.0-a8"),
            ("4.3.0rc1", "v4.3.0rc1", "cryoDRGN 4.3.0rc1", "/tree/4.3.0-rc1"),
            ("unknown", "vunknown", "cryoDRGN unknown", ""),
        ],
    )
    def test_the_page_names_its_release_and_links_to_that_code(
        self, monkeypatch, version, label, hint, tree
    ):
        """The header shows the release without a local build tag and keeps the whole
        version in its hint. Release tags carry a hyphen before ``a8`` or ``rc1`` that
        versions lack."""
        monkeypatch.setenv("CRYODRGN_VERSION", version)
        page = _Elements(render_command_builder_html(repo_url=REPOSITORY))
        release = page.by_class["nav-brand-version"]
        assert (
            release["text"],
            release["title"],
            page.by_class["nav-github-release-link"]["href"],
        ) == (label, hint, REPOSITORY + tree)

    @pytest.mark.parametrize(
        "in_the_dashboard, on_the_site",
        [
            ('src="/static/js/app.js"', 'src="static/js/app.js"'),
            ('href="/"', 'href="/cryodrgn/"'),
            ('href="/command-builder"', 'href="/cryodrgn/"'),
            ('href="/cryodrgn/more/page"', 'href="more/page"'),
            ('href="/cryodrgn"', 'href="."'),
            ('action="/api/set_workdir"', 'action="#"'),
            ('href="//fonts.example/x.css"', 'href="//fonts.example/x.css"'),
            ('href="/elsewhere"', 'href="/elsewhere"'),
        ],
    )
    def test_links_from_the_root_are_made_relative_to_the_site(
        self, in_the_dashboard, on_the_site
    ):
        """The real page has only ``/static/`` links today; the others are provided for."""
        assert _rewrite_root_paths(f"<a {in_the_dashboard}>", "/cryodrgn/") == (
            f"<a {on_the_site}>"
        )


# ---------------------------------------------------------------------------
# ``cryodrgn dashboard``
# ---------------------------------------------------------------------------


def dashboard_arguments(argv: list[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(prog="cryodrgn dashboard")
    dash_cli.add_args(parser)
    return parser.parse_args(argv)


def ipv6_loopback() -> bool:
    """Whether a socket can be bound to ::1 here (a container may have no IPv6)."""
    try:
        with socket.socket(socket.AF_INET6) as probe:
            probe.bind(("::1", 0))
    except OSError:
        return False

    return True


@pytest.fixture
def log_levels():
    """The loggers a launch configures, put back afterwards."""
    names = (
        "cryodrgn.dashboard",
        dash_cli.__name__,
        "werkzeug",
        "werkzeug._internal",
    )
    loggers = [logging.getLogger(name) for name in names]
    before = [logger.level for logger in loggers]
    yield dict(zip(names, loggers))
    for logger, level in zip(loggers, before):
        logger.setLevel(level)


@pytest.fixture
def started(monkeypatch) -> dict:
    """What the server would have been started with, and the address of the socket it
    was handed to serve on (``"listening"``), taken as it is handed over.
    """
    started: dict = {}

    def instead_of_serving(**how) -> None:
        sock = how.get("sock")
        started.update(how, listening=sock.getsockname()[:2] if sock else None)

    monkeypatch.setattr(dash_cli, "run_server", instead_of_serving)

    return started


@pytest.fixture
def asked_to_open(monkeypatch) -> list:
    """The links a browser would have been asked to open, where one can appear."""
    asked: list = []

    class Opening:  # in place of the timer that has a browser open the link
        def __init__(self, delay, open_link) -> None:
            asked.append(open_link)

        def start(self) -> None:
            pass

    monkeypatch.setenv("CRYODRGN_DASHBOARD_OPEN_BROWSER", "1")
    monkeypatch.setattr(dash_cli, "Timer", Opening)

    return asked


@pytest.mark.usefixtures("log_levels")
class TestDashboardCLI:
    """What ``cryodrgn dashboard`` starts for the arguments it is given.

    ``RUN`` stands for an analysed output folder, ``RUNS`` for the folder that holds it,
    ``KEPT`` for the file ``kept.pkl`` of the folder the command is typed in,
    ``DEFAULT`` for the port it serves on when none is asked for, ``ASKED`` for a port
    asked for with ``--port``. The ports are free for a dashboard and held by the test
    against other programs: what other users of the machine hold (5050 itself, say)
    changes no launch.
    """

    @pytest.fixture
    def folders(self, tmp_path) -> dict[str, str]:
        run = tmp_path / "runs" / "run1"
        # The k-means that ``--kmeans 5`` asks for, which the command looks for.
        (run / "analyze.0" / "kmeans5").mkdir(parents=True)
        (run / "analyze.0" / "kmeans5" / "labels.pkl").write_bytes(b"")
        (run / "z.0.pkl").write_bytes(b"")
        (tmp_path / "FILE").write_text("not a folder")
        return {
            "RUN": str(run),
            "RUNS": str(run.parent),
            "FILE": str(tmp_path / "FILE"),
            "KEPT": os.path.join(os.getcwd(), "kept.pkl"),
        }

    @pytest.fixture(autouse=True)
    def ports(self, monkeypatch) -> dict[str, int]:
        """``DEFAULT`` and ``ASKED``, each left by a dashboard that stopped."""
        with ports_in_a_row(PORT_LEFT_BY_A_DASHBOARD) as (default,):
            with ports_in_a_row(PORT_LEFT_BY_A_DASHBOARD) as (asked,):
                monkeypatch.setattr(dash_app, "DEFAULT_PORT", default)
                yield {"DEFAULT": default, "ASKED": asked}

    @pytest.mark.parametrize(
        "argv, server, opens",
        [
            (
                [],
                {"workdir": None, "discovery_root": None, "epoch": -1, "kmeans": -1}
                | {"host": "127.0.0.1", "port": "DEFAULT", "cpus": 4, "debug": False},
                "/",
            ),
            (["--command-builder"], {"workdir": None}, "/command-builder"),
            (["RUN"], {"workdir": "RUN", "discovery_root": None, "epoch": -1}, "/"),
            (["RUNS"], {"workdir": None, "discovery_root": "RUNS"}, "/"),
            (
                ["RUN", "--epoch", "3", "--kmeans", "5", "-p", "ASKED", "-c", "2"],
                {"epoch": 3, "kmeans": 5, "port": "ASKED", "cpus": 2}
                | {"host": "127.0.0.1"},
                "/",
            ),
            (["RUN", "--plot-inds", "kept.pkl"], {"plot_inds": "KEPT"}, "/"),
            (["RUN", "--particle-selection"], {"workdir": "RUN"}, "/explorer"),
            (["RUN", "--filter"], {}, "/explorer"),
            (["RUN", "--image-viewer"], {}, "/explorer"),
            (["RUN", "--pair-grid"], {}, "/pairplot"),
            (["RUN", "--three-dimensional"], {}, "/latent-3d"),
            (["RUN", "--command-builder"], {"workdir": "RUN"}, "/command-builder"),
            (["RUN", "--trajectory-creator"], {}, "/trajectory"),
            (["RUN", "--volume-viewer"], {}, "/trajectory"),
            (["RUN", "--sketch-explorer"], {}, "/landscape-volpca"),
            (["RUN", "--landscape-three-dimensional"], {}, "/landscape-full-3d"),
        ],
    )
    def test_a_launch_starts_the_server_and_prints_the_link_to_the_page_asked_for(
        self, capsys, folders, ports, started, argv, server, opens
    ):
        words = {**folders, **ports}
        argv = [str(words.get(word, word)) for word in argv]
        dash_cli.main(dashboard_arguments([*argv, "--no-browser"]))
        link = urlsplit(capsys.readouterr().out.split()[-1])
        assert {key: started[key] for key in server} == {
            key: words.get(value, value) for key, value in server.items()
        }
        assert (link.netloc, link.path) == (f"127.0.0.1:{started['port']}", opens)
        assert parse_qs(link.query) == {"token": [started["access_token"]]}
        assert started["listening"] == ("127.0.0.1", started["port"])

    @pytest.mark.parametrize(
        "argv, refusal",
        [
            (["--particle-selection"], "need an output directory"),
            (["--pair-grid"], "need an output directory"),
            (["FILE"], "Not a directory"),
            (["--pair-grid", "--command-builder"], "not allowed with argument"),
            (["--cpus", "-1"], "must be a non-negative integer"),
            (["--cpus", "many"], "must be a non-negative integer"),
        ],
    )
    def test_a_launch_that_cannot_work_is_refused_with_the_reason(
        self, capsys, folders, started, argv, refusal
    ):
        argv = [folders.get(word, word) for word in argv]
        with pytest.raises((ValueError, SystemExit)) as refused:
            dash_cli.main(dashboard_arguments([*argv, "--no-browser"]))
        assert refusal in f"{refused.value} {capsys.readouterr().err}"
        assert started == {}

    def test_filter_max_reaches_the_server_through_its_environment(
        self, monkeypatch, started
    ):
        monkeypatch.setenv(
            "CRYODRGN_DASHBOARD_FILTER_MAX_POINTS", "not set by the test"
        )
        dash_cli.main(dashboard_arguments(["--filter-max", "123000", "--no-browser"]))
        assert os.environ["CRYODRGN_DASHBOARD_FILTER_MAX_POINTS"] == "123000"

    @pytest.mark.parametrize(
        "flags, dashboard, web",
        [
            ([], logging.WARNING, logging.WARNING),
            (["-v"], logging.INFO, logging.WARNING),
            (["-vv"], logging.DEBUG, logging.INFO),
            (["-vvv"], logging.DEBUG, logging.DEBUG),
        ],
    )
    def test_each_v_makes_the_dashboard_then_the_web_server_say_more(
        self, started, log_levels, flags, dashboard, web
    ):
        dash_cli.main(dashboard_arguments([*flags, "--no-browser"]))
        assert {name: logger.level for name, logger in log_levels.items()} == {
            "cryodrgn.dashboard": dashboard,
            dash_cli.__name__: dashboard,
            "werkzeug": web,
            "werkzeug._internal": web,
        }


@pytest.mark.usefixtures("log_levels")
class TestDashboardCLIPort:
    """The port ``cryodrgn dashboard`` serves on, bound before it prints the link, and
    what it prints about it. The ports are held by the test (``ports_in_a_row``) or
    chosen by the system: what other users of the machine hold changes nothing here.
    """

    def test_the_default_port_in_use_is_passed_over_for_the_next_one_which_is_free(
        self, capsys, started, monkeypatch
    ):
        """Another program holds the default port (another user's dashboard on a shared
        node, say): the dashboard serves on the port after it, which is free, says so in
        a line before the link (where an ssh tunnel must lead), and the link names that
        port. (It printed the link to the port held and had a browser open it, then
        failed to start: the browser reached the other program.)
        """
        with ports_in_a_row(PORT_IN_USE, PORT_LEFT_BY_A_DASHBOARD) as (held, free):
            monkeypatch.setattr(dash_app, "DEFAULT_PORT", held)
            dash_cli.main(dashboard_arguments(["--no-browser"]))
        token = started["access_token"]

        assert (capsys.readouterr().out.splitlines(), started["listening"]) == (
            [
                f"Port {held} is in use: the dashboard serves on port {free} instead "
                "(the port to forward over ssh).",
                f"cryoDRGN dashboard: http://127.0.0.1:{free}/?token={token}",
            ],
            ("127.0.0.1", free),
        )

    def test_a_port_asked_for_that_is_in_use_is_refused_before_the_link_is_printed(
        self, capsys, started, asked_to_open
    ):
        """``--port N`` with N in use. What holds it is unknown: the dashboard says to
        choose another port, or to leave the option out. It refuses before it prints
        the link and before a browser is asked to open it, and starts nothing.
        """
        with ports_in_a_row(PORT_IN_USE) as (held,):
            with pytest.raises(SystemExit) as refused:
                dash_cli.main(dashboard_arguments(["--port", str(held)]))

        assert (
            str(refused.value),
            capsys.readouterr().out,
            started,
            asked_to_open,
        ) == (
            f"Port {held} is in use on 127.0.0.1: choose another port with --port, or "
            "leave out --port to take the first free port from "
            f"{dash_app.DEFAULT_PORT} up.",
            "",
            {},
            [],
        )

    def test_with_every_port_tried_in_use_it_is_refused_before_the_link_is_printed(
        self, capsys, started, asked_to_open, monkeypatch
    ):
        """The ports from the default one up are tried, so many of them and no more."""
        with ports_in_a_row(PORT_IN_USE, PORT_IN_USE) as (first, last):
            monkeypatch.setattr(dash_app, "DEFAULT_PORT", first)
            monkeypatch.setattr(dash_app, "PORTS_TRIED", 2)
            with pytest.raises(SystemExit) as refused:
                dash_cli.main(dashboard_arguments([]))

        assert (
            str(refused.value),
            capsys.readouterr().out,
            started,
            asked_to_open,
        ) == (
            f"Ports {first} to {last} are all in use on 127.0.0.1: choose a free port "
            "with --port.",
            "",
            {},
            [],
        )

    @pytest.mark.parametrize(
        "argv, refusal",
        [
            (["--port", "70000"], "Port 70000 is not a port number (0 to 65535)."),
            (["--port", "-1"], "Port -1 is not a port number (0 to 65535)."),
            (
                ["--host", "unix:///tmp/dashboard"],
                "Cannot serve on unix:///tmp/dashboard: the dashboard serves on a TCP "
                "port.",
            ),
        ],
    )
    def test_a_port_it_cannot_serve_on_is_refused_before_the_link_is_printed(
        self, capsys, started, argv, refusal
    ):
        """A port that is no port number (70000 became port 4464) or a host for a Unix
        socket, which Werkzeug's server would take.
        """
        with pytest.raises(SystemExit) as refused:
            dash_cli.main(dashboard_arguments([*argv, "--no-browser"]))

        assert (str(refused.value), capsys.readouterr().out, started) == (
            refusal,
            "",
            {},
        )

    @pytest.mark.parametrize("left", [PORT_LEFT_BY_A_DASHBOARD, PORT_IN_TIME_WAIT])
    @pytest.mark.parametrize(
        "asked", [False, True], ids=["the default port", "a port asked for"]
    )
    def test_a_port_a_dashboard_that_stopped_left_is_served_on_again(
        self, capsys, started, monkeypatch, left, asked
    ):
        """A dashboard is stopped (Ctrl-C) and started again at once. The connections
        the first one ended still linger on its port (in TIME_WAIT for a minute), and a
        program that binds without ``SO_REUSEADDR`` is refused the port meanwhile: the
        dashboard binds as Werkzeug's server does, and serves on that port again.
        """
        with ports_in_a_row(left) as (port,):
            if bound_without_reuse(port):
                pytest.skip("this system lets a port go as soon as its server stops")

            if asked:
                argv = ["--port", str(port)]
            else:
                monkeypatch.setattr(dash_app, "DEFAULT_PORT", port)
                argv = []

            dash_cli.main(dashboard_arguments([*argv, "--no-browser"]))
        token = started["access_token"]

        assert (capsys.readouterr().out.splitlines(), started["listening"]) == (
            [f"cryoDRGN dashboard: http://127.0.0.1:{port}/?token={token}"],
            ("127.0.0.1", port),
        )

    @pytest.mark.parametrize(
        "host, bound_to, in_the_link",
        [
            ("127.0.0.1", "127.0.0.1", "127.0.0.1"),
            ("localhost", "127.0.0.1", "localhost"),
            ("0.0.0.0", "0.0.0.0", "127.0.0.1"),
            ("::1", "::1", "[::1]"),
        ],
    )
    def test_port_0_is_one_the_system_chooses_for_the_host_and_the_link_names_it(
        self, capsys, started, host, bound_to, in_the_link
    ):
        """``--port 0``, which Werkzeug's server takes for a port the system chooses,
        for each kind of ``--host``: the socket is bound where Werkzeug's server binds
        (``localhost``: 127.0.0.1), and the link names the port chosen (it named 0).
        """
        if host == "::1" and not ipv6_loopback():
            pytest.skip("this machine has no IPv6 loopback address")

        dash_cli.main(dashboard_arguments(["--host", host, "-p", "0", "--no-browser"]))
        token = started["access_token"]
        port = started["port"]
        link = f"cryoDRGN dashboard: http://{in_the_link}:{port}/?token={token}"

        assert (
            port > 0,
            capsys.readouterr().out.splitlines()[0],
            started["listening"],
        ) == (True, link, (bound_to, port))

    def test_an_empty_host_is_served_on_127_0_0_1(self, capsys, started):
        """``--host ''`` served on 127.0.0.1, as Flask's ``app.run`` took an empty host,
        not on every address of the machine.
        """
        dash_cli.main(dashboard_arguments(["--host", "", "-p", "0", "--no-browser"]))
        port = started["port"]
        token = started["access_token"]

        assert (capsys.readouterr().out.splitlines(), started["listening"]) == (
            [f"cryoDRGN dashboard: http://127.0.0.1:{port}/?token={token}"],
            ("127.0.0.1", port),
        )

    def test_with_debug_the_process_the_reloader_starts_serves_on_the_socket_given(
        self, capsys, started, asked_to_open, monkeypatch
    ):
        """With ``--debug``, Werkzeug's reloader runs the command line again in a
        process that serves, and hands it the socket of the first process
        (``WERKZEUG_SERVER_FD``), which also hands it its token. That process serves on
        the socket with the token, whatever port is free by then, and prints no link
        of its own: it used to print a second link, to another token, and to have a
        browser open it, while the first link was refused.
        """
        with socket.socket() as first:
            first.bind(("127.0.0.1", 0))
            first.listen()
            port = first.getsockname()[1]
            monkeypatch.setenv("WERKZEUG_RUN_MAIN", "true")
            monkeypatch.setenv("WERKZEUG_SERVER_FD", str(os.dup(first.fileno())))
            monkeypatch.setenv("CRYODRGN_DASHBOARD_TOKEN", "the first process's")
            dash_cli.main(dashboard_arguments(["--debug"]))

        assert (
            capsys.readouterr().out,
            asked_to_open,
            started["listening"],
            started["port"],
            started["access_token"],
        ) == ("", [], ("127.0.0.1", port), port, "the first process's")


class TestDashboardBrowserAutoOpen:
    """Whether a launch opens a browser tab, and how quietly."""

    @pytest.mark.parametrize(
        "environment, opens",
        [
            ({"BROWSER": "/home/user/.cursor/bin/code-browser"}, False),
            ({"SSH_CONNECTION": "1.2.3.4 22 5.6.7.8 999"}, False),
            (
                {"BROWSER": "/usr/bin/cursor", "CRYODRGN_DASHBOARD_OPEN_BROWSER": "1"},
                True,
            ),
            ({"CRYODRGN_DASHBOARD_OPEN_BROWSER": "0"}, False),
            ({"SSH_CONNECTION": "1.2.3.4 22 5.6.7.8 999", "DISPLAY": ":0"}, True),
            ({}, True),
        ],
        ids=[
            "an editor's browser helper",
            "ssh without a display",
            "forced open",
            "forced closed",
            "ssh with a display",
            "a desktop",
        ],
    )
    def test_a_tab_is_opened_where_one_can_appear(
        self, monkeypatch, environment, opens
    ):
        for name in (
            "BROWSER",
            "SSH_CONNECTION",
            "DISPLAY",
            "CRYODRGN_DASHBOARD_OPEN_BROWSER",
        ):
            monkeypatch.delenv(name, raising=False)
        for name, value in environment.items():
            monkeypatch.setenv(name, value)
        assert dash_cli.should_auto_open_browser() is opens

    def test_open_dashboard_link_suppresses_subprocess_io(
        self,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        calls: list[dict] = []

        def fake_run(cmd, **kwargs):
            calls.append(kwargs)

        monkeypatch.setenv("BROWSER", "cursor-server")
        monkeypatch.setattr(dash_cli.shutil, "which", lambda _: "/usr/bin/xdg-open")
        monkeypatch.setattr(dash_cli.subprocess, "run", fake_run)
        dash_cli._open_dashboard_link("http://127.0.0.1:5050/")
        assert len(calls) == 1
        assert calls[0].get("stderr") is subprocess.DEVNULL
        assert calls[0].get("stdout") is subprocess.DEVNULL


# ---------------------------------------------------------------------------
# The schema against the commands' parsers
# ---------------------------------------------------------------------------

#: Options the template lays out itself, in the Required row and beside the dataset.
LAID_OUT_BY_THE_TEMPLATE = {"--outdir", "--zdim", "--poses", "--ctf", "--datadir"}
_NO_FIELD = "an option of the command without a field"


def long_name(argument: argparse.Action) -> str:
    return max(argument.option_strings, key=len)


def is_number(value) -> bool:
    try:
        float(value)
    except (TypeError, ValueError):
        return False
    return True


def schema_drift(command: str) -> dict[str, str]:
    """Where the schema of ``command`` and its parser disagree, by option."""
    known = arguments(command)
    drift, offered = {}, set(LAID_OUT_BY_THE_TEMPLATE)
    for group in COMMAND_BUILDER_SCHEMA[command]:
        for entry in group["args"]:
            names = entry.get("cli") or ["--no-amp"]
            if (
                len({id(known.get(name)) for name in names}) > 1
                or names[0] not in known
            ):
                drift[names[0]] = "a field that names no option, or two"
                continue
            argument, kind = known[names[0]], entry["w"]
            option, default = long_name(argument), argument.default
            offered.add(option)
            takes = {"flag_true": 0, "flag_false": 0, "no_amp": 0, "norm2": 2}.get(kind)
            shown = entry.get("placeholder")
            if argument.nargs != takes:  # ``None``: one value
                drift[
                    option
                ] = f"a {kind} field, the option takes {argument.nargs} values"
            elif kind == "select":
                choices = [choice for choice in entry["choices"] if choice != ""]
                chosen = entry.get("default", entry["choices"][0])
                if choices != [c for c in argument.choices or () if c is not None]:
                    drift[option] = f"offers {choices}, the parser {argument.choices}"
                elif chosen != ("" if default is None else default):
                    drift[
                        option
                    ] = f"pre-selects {chosen}, the parser's default is {default}"
            elif kind == "number" and default is not None and not is_number(default):
                drift[option] = f"a number field, the option takes text ({default})"
            elif shown is not None and not (
                float(shown) == float(default)
                if is_number(shown) and is_number(default)
                else shown == str(default)
            ):
                drift[option] = f"shows the default {shown}, the parser has {default}"
    for argument in real_parser(command)._actions:
        if argument.option_strings and long_name(argument) not in offered | {"--help"}:
            drift[long_name(argument)] = _NO_FIELD
    return drift


class TestSchemaAgainstTheParsers:
    """The form is drawn from a schema retyped from the commands' ``add_args``.

    One table: every entry names one real option of its command and takes what that option
    takes; the default and the choices it shows are the parser's; and every option of the
    parser has a field. A choice the form pre-selects is left off the command line, so
    any other default would run the command with the parser's instead.
    """

    @pytest.mark.parametrize("command", COMMANDS)
    def test_the_schema_is_the_parser_of_its_command(self, command):
        assert schema_drift(command) == {}

    def test_no_two_fields_share_a_name(self):
        ids = [
            entry["id"]
            for groups in COMMAND_BUILDER_SCHEMA.values()
            for group in groups
            for entry in group["args"]
        ]
        assert sorted(set(ids)) == sorted(ids)
