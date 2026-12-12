"""Asking the trajectory creator's routes from a Flask test client, for the route tests
of ``test_dashboard_trajectory.py`` and ``test_dashboard_trajectory_decode.py``."""

from __future__ import annotations


# Three anchors as the page sends them.
ANCHORS = {"anchor_indices": [0, 5, 10], "mode": "direct", "x": "z0", "y": "z1"}


def ask(client, route: str, expect: int = 200, **body) -> dict:
    """POST ``body`` to a route as the page does; the reply, its status checked.

    The check raises ``AssertionError`` itself: pytest rewrites the asserts of test
    modules only, and ``python -O`` would drop a plain ``assert`` here.
    """
    r = client.post(f"/api/{route}", json=body)

    if r.status_code != expect:
        raise AssertionError(
            f"{route}: {r.status_code} (expected {expect}) {r.get_data(as_text=True)}"
        )

    return r.get_json()


def refused(client, route: str, **body) -> str:
    """The message of a request the server must turn down as the sender's mistake."""
    return ask(client, route, 400, **body)["error"]


def path_for(client, **body) -> dict:
    """The path the server draws for a request of the page."""
    return ask(client, "trajectory_coords", **body)


def only(reply: dict, *keys: str) -> dict:
    return {key: reply.get(key) for key in keys}
