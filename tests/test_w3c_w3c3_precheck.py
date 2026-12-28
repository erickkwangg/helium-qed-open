"""W3c run 135: helium/checks/w3c/w3c3_precheck.py, Phi(4)'s strings and the k nodes of task W3c3's drows jobs against
the stored records they merge into (NOTES.md section 154). Made-up records, and (slow) the stored ones."""
import json
import os
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_2p_ver_lnk as vl  # noqa: E402
import w3c3_precheck as P  # noqa: E402

S = {"E": "-2.1", "<P^2>": "4.5", "<H_B>": "-1.9"}


def _rec():
    return {**S, "omega": 4, "sizes": {"Pe": 3}, "c_L": {"Pe": "1"}, "a_L": {"Pe": "2"},
            "rows": [{"k": k, "Pe": "0"} for k in vl.KS]}


def _run(tmp_path, recs, ladders=("a", "b")):
    path = tmp_path / "rows.json"
    path.write_text(json.dumps(recs))
    return P.check(ladders, 4, lambda om, lad: dict(S), str(path))


def test_check_on_made_up_records(tmp_path):
    ok, lines = _run(tmp_path, {"4 a": _rec(), "4 b": _rec()})
    assert ok and lines[-1] == "all equal: True" and len(lines) == 6
    b = _rec()
    b["E"] = "-2.2"
    ok, lines = _run(tmp_path, {"4 a": _rec(), "4 b": b})
    assert not ok and "E equal False (here -2.1, stored -2.2)" in lines[3] and lines[-1] == "all equal: False"
    b = _rec()
    b["rows"] = b["rows"][:-1]
    ok, lines = _run(tmp_path, {"4 a": _rec(), "4 b": b})
    assert not ok and "k nodes equal False" in lines[3]
    b = _rec()
    del b["a_L"]
    ok, lines = _run(tmp_path, {"4 a": _rec(), "4 b": b})
    assert not ok and "entries to fill present False" in lines[3]
    ok, lines = _run(tmp_path, {"4 a": _rec()})
    assert not ok and lines[3] == "record 4 b: missing"


@pytest.mark.slow
def test_strings_match_the_stored_records():
    """In the sandbox (x86-64) Phi(4)'s strings equal the stored records' (about 20 s)."""
    ok, lines = P.check()
    assert ok, lines
