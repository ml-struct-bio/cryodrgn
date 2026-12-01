"""The GPU suite's watchdog: ``gpu_suite.py`` loads it with ``-p``, so that the workers
of pytest-xdist load it too. A test that runs for longer than ``LIMIT_S`` ends the run,
with every thread's traceback: pytest-timeout is not installed, and a decode or a
ChimeraX that never ends would hold the suite for good (a test once waited 3.5 days).
"""

import faulthandler

import pytest

# Far beyond any test of the suite (its longest, a journey, takes about a minute).
LIMIT_S = 900


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_protocol(item, nextitem):
    faulthandler.dump_traceback_later(LIMIT_S, exit=True)
    try:
        yield
    finally:
        faulthandler.cancel_dump_traceback_later()
