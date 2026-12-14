"""The ledger of the dashboard tests that were run again after they failed, and how many
of them a run of the tests may hold.

With ``CRYODRGN_TEST_RERUNS=N`` a test of ``tests/dashboard`` that fails is run again, up
to N times (``tests/dashboard/run_records.py``). Each further attempt leaves a line in
``reruns.jsonl``, in the folder ``CRYODRGN_TEST_RECORDS`` names: the test, the attempt,
how it ended, and the failure that made it necessary. A test that fails now and then is
a defect to find, in the test or in the dashboard, and a second attempt that passes
would otherwise leave nothing of the first. Two rules keep the reruns from hiding one:

- a session runs again no more tests than its budget, ``CRYODRGN_TEST_RERUN_BUDGET``
  (3): with more it fails, whatever the further attempts did;
- no test is run again in two jobs of one run of CI.

    python tests/dashboard/rerun_ledger.py FOLDER

reads the ledgers below ``FOLDER``, each job's in a folder of its own (as
``actions/download-artifact`` leaves the records of the jobs), prints the tests that were
run again and ends with status 1 when a rule is broken. The last job of
``.github/workflows/tests.yml`` runs it, on a machine where nothing is installed: this
module imports the standard library only.
"""

import json
import os
import sys

LEDGER = "reruns.jsonl"

# How many times a failed test of tests/dashboard is run again: unset, empty or 0, never.
RERUNS_ENV = "CRYODRGN_TEST_RERUNS"
# How many tests a session may run again before it fails for that alone.
BUDGET_ENV = "CRYODRGN_TEST_RERUN_BUDGET"
DEFAULT_BUDGET = 3


def count_from_env(name: str, default: int) -> int:
    """The whole number a variable of the environment holds, or ``default`` when it is
    unset or empty. Anything else is a ``ValueError`` that names the variable.
    """
    text = os.environ.get(name, "").strip()

    if not text:
        return default

    if not text.isdigit():
        raise ValueError(f"{name}={text!r}: a whole number, 0 or more, is needed")

    return int(text)


def read_ledger(path: str) -> list[dict]:
    """The lines of a ledger. A line that is not one, as a session that was killed while
    it wrote may leave, is left out.
    """
    lines = []
    with open(path) as ledger:
        for text in ledger:
            try:
                line = json.loads(text)
            except ValueError:
                continue

            if isinstance(line, dict) and {"test", "attempt", "outcome"} <= set(line):
                lines.append(line)

    return lines


def tests_run_again(lines: list[dict]) -> list[str]:
    return sorted({line["test"] for line in lines})


def function_of(test: str) -> str:
    """A test without its parameters. Across jobs the cases of one test function count as
    one test: when two of them fail, it is for one reason more often than not.
    """
    return test.split("[", 1)[0]


def run_again_in_several_jobs(jobs: dict[str, list[dict]]) -> dict[str, list[str]]:
    """The test functions that two or more of ``jobs`` (the lines of each) ran again,
    with those jobs.
    """
    where: dict[str, list[str]] = {}
    for job, lines in jobs.items():
        for function in {function_of(line["test"]) for line in lines}:
            where.setdefault(function, []).append(job)

    return {
        function: sorted(found)
        for function, found in sorted(where.items())
        if len(found) > 1
    }


def listed(lines: list[dict], indent: str = "") -> list[str]:
    """The attempts of each test in ``lines``, for a reader: every failure that was
    followed by another attempt, then how the last attempt ended.
    """
    said = []
    for test in tests_run_again(lines):
        said.append(f"{indent}{test}")
        attempts = sorted(
            (line for line in lines if line["test"] == test),
            key=lambda line: line["attempt"],
        )
        for line in attempts:
            failure = line.get("failure", "(its failure was not recorded)")
            phase = f" in {line['failed_in']}" if line.get("failed_in") else ""
            said.append(
                f"{indent}  attempt {line['attempt'] - 1} failed{phase}: {failure}"
            )
        last = attempts[-1]
        worker = f" [{last['worker']}]" if last.get("worker") else ""
        said.append(f"{indent}  attempt {last['attempt']} {last['outcome']}{worker}")

    return said


def ledgers_below(folder: str) -> dict[str, list[dict]]:
    """``{job: lines}`` for every ledger below ``folder``. A job is named by the folder
    its ledger lies in; one that lies in ``folder`` itself (the download of a single
    job's records has no folder of its own) by ``folder``.
    """
    jobs = {}
    for where, _, files in sorted(os.walk(folder)):
        if LEDGER in files:
            job = os.path.relpath(where, folder)
            job = os.path.basename(os.path.abspath(folder)) if job == "." else job
            jobs[job] = read_ledger(os.path.join(where, LEDGER))

    return jobs


def across_jobs(jobs: dict[str, list[dict]], budget: int) -> tuple[list[str], bool]:
    """What to print of the ledgers of ``jobs``, and whether a rule is broken."""
    again = {job: lines for job, lines in jobs.items() if lines}
    said = [
        f"Jobs with a ledger: {len(jobs)}. Jobs that ran tests again: {len(again)}."
    ]
    for job, lines in again.items():
        said += ["", f"{job}: tests run again: {len(tests_run_again(lines))}"]
        said += listed(lines, indent="  ")

    broken = []
    for function, found in run_again_in_several_jobs(again).items():
        broken.append(f"  {function}: run again in {', '.join(found)}")
    for job, lines in again.items():
        count = len(tests_run_again(lines))

        if count > budget:
            broken.append(
                f"  {job}: {count} tests run again, more than the {budget} a job may"
            )

    if broken:
        said += [
            "",
            "FAILED. A test that fails now and then is a defect to find, and a test"
            " run again in two jobs, or more tests in one job than its budget, is"
            " not left to the reruns:",
            *broken,
        ]
    else:
        said += [
            "",
            "No test was run again in two jobs, and no job ran again more tests"
            f" than its budget ({budget}).",
        ]

    return said, bool(broken)


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(f"usage: {os.path.basename(argv[0])} FOLDER", file=sys.stderr)

        return 2

    jobs = ledgers_below(argv[1])

    if not jobs:
        print(
            f"No ledger ({LEDGER}) below {argv[1]}: the tests ran without reruns"
            f" ({RERUNS_ENV} unset), or no job uploaded its records."
        )

        return 0

    said, broken = across_jobs(jobs, count_from_env(BUDGET_ENV, DEFAULT_BUDGET))
    print("\n".join(said))

    return 1 if broken else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
