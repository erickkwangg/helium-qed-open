"""Tests of helium/checks/w3c/pause_check.py (W3c run 138) on made-up task lists only."""
import importlib.util
import pathlib

import pytest

REPO = pathlib.Path(__file__).resolve().parent.parent
SPEC = importlib.util.spec_from_file_location("w3c_pause_check", REPO / "helium" / "checks" / "w3c" / "pause_check.py")
pc = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(pc)

MADE_UP = "\n".join([
    "# Tasks",
    "",
    "### W3 — Lead task `fable`",
    "- Status: done",
    "- Prerequisites: none",
    "",
    pc.HEADING,
    "- Status: in progress (run 1)",
    pc.PREREQS,
    "- Notes: made up.",
    "",
    "### Z9 — Another task",
    "- Status: todo",
    "- Prerequisites: none",
    "",
])


def test_variants_change_only_their_line():
    v = pc.variants(MADE_UP)
    assert list(v) == ["as stored", "tag `paused` added to W3c's heading", "W3c's prerequisites W3, W3c2, W3c4"]
    assert v["as stored"] == MADE_UP
    for name, text in v.items():
        old, new = MADE_UP.split("\n"), text.split("\n")
        changed = [(a, b) for a, b in zip(old, new) if a != b]
        assert len(old) == len(new)
        if name == "as stored":
            assert changed == []
        elif name.startswith("tag"):
            assert changed == [(pc.HEADING, pc.HEADING + " `paused`")]
        else:
            assert changed == [(pc.PREREQS, "- Prerequisites: W3, W3c2, W3c4")]


@pytest.mark.parametrize("text", [
    MADE_UP.replace(pc.HEADING, "### W3c — Blind check of W3 `checker` `paused`"),
    MADE_UP.replace(pc.PREREQS, "- Prerequisites: W3, W3c4"),
    MADE_UP + "\n" + pc.HEADING + "\n",
])
def test_variants_refuse_an_unexpected_entry(text):
    with pytest.raises(SystemExit):
        pc.variants(text)


def test_paused_tag_stops_w3c_on_a_made_up_list():
    v = pc.variants(MADE_UP)
    stored = pc.facts(v["as stored"], preregistered=True)
    paused = pc.facts(v["tag `paused` added to W3c's heading"], preregistered=True)
    assert stored["W3c eligible"] and stored["W3c first eligible"]
    assert stored["W3c prerequisites read"] == ["W3"]
    assert not paused["W3c eligible"] and not paused["W3c first eligible"]
    assert stored["parsed as tasks"]["W3c"] and paused["parsed as tasks"]["W3c"]
