"""Tests of rule PT6 (helium/w5/pt6_checkd_reread_p.py, W5 run 70): rule PT5's committed numbers read again with PT5's
check (5) replaced by (5'). Written after the rule's push and while it ran; the rule unchanged. Fast: the checks on
PT5's committed file, tampered copies of it, and the refusal to rerun. The last tests read PT6's committed output and
are skipped until it exists."""

import copy
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pt5_checkd_split_p as P5  # noqa: E402
import pt6_checkd_reread_p as P  # noqa: E402

OUT_JSON = W5 / "pt6_checkd_reread.json"
OUT_TXT = W5 / "pt6_checkd_reread_output.txt"


def pt5():
    return json.loads((W5 / "pt5_checkd_split.json").read_text())


def pt4():
    return json.loads(P5.PT4_ROW.read_text())


def test_constants_and_pt5s_code():
    assert P.P5 is P5 and P.pt is P5.pt and P.VEC_TOL == 1e-10
    assert P.PT5_KEPT == ("(1) PT4's parts", "(2) state", "(3) V0 reproduces PT4", "(4) V1 exact")
    assert P.PT5_JSON == W5 / "pt5_checkd_split.json" and P.OUT_JSON == OUT_JSON and P.OUT_TXT == OUT_TXT


def test_pt5s_file_passes_check_1():
    r5 = pt5()
    assert not r5["readings_formed"] and not r5["checks"]["(5) s_g part"]["passed"]   # PT5 formed no reading
    assert P.check_pt5_file(r5, pt4())[0]


@pytest.mark.parametrize("change", ["rule", "omega", "N", "E", "check4", "family"])
def test_check_1_fails(change):
    r5 = copy.deepcopy(pt5())
    if change == "rule":
        r5["rule"] = "PT4"
    elif change == "omega":
        r5["omega"] = 10
    elif change == "N":
        r5["N"] = 572
    elif change == "E":
        r5["E"] = r5["E"][:-1] + "0"
    elif change == "check4":
        r5["checks"]["(4) V1 exact"]["passed"] = False
    elif change == "family":
        del r5["families"]["1Po"]
    assert not P.check_pt5_file(r5, pt4())[0]


def test_pt5s_readings_follow_from_its_numbers():
    assert P.check_readings(pt5())[0]


@pytest.mark.parametrize("change", ["R1", "R2", "eps", "V2", "V4"])
def test_check_6_fails(change):
    r5 = copy.deepcopy(pt5())
    d = r5["families"]["1Po"]
    if change == "R1":
        d["R1"] = "mixed"
    elif change == "R2":
        d["R2"] = "one rounding of the exact vector fails check D"
    elif change == "eps":
        d["eps_star"] *= 1.01
    elif change == "V2":
        d["gaps"]["V2"]["rel"] = 0.01 * d["gaps"]["V0a"]["rel"]      # R1 would no longer be 'sy'
    elif change == "V4":
        d["gaps"]["V4"]["rel"] = 2e-3                               # R2 would fail
    assert not P.check_readings(r5)[0]


def test_not_rerun(monkeypatch, tmp_path):
    f = tmp_path / "out.txt"
    f.write_text("")
    monkeypatch.setattr(P, "OUT_JSON", tmp_path / "out.json")
    monkeypatch.setattr(P, "OUT_TXT", f)
    monkeypatch.setattr(P, "run", lambda *a, **k: pytest.fail("the rule ran"))
    with pytest.raises(SystemExit, match="not rerun"):
        P.main(["run"])


@pytest.mark.skipif(not OUT_JSON.exists(), reason="PT6's output is not committed yet")
def test_committed_output():
    res = json.loads(OUT_JSON.read_text())
    r5 = pt5()
    assert res["rule"] == "PT6" and (res["omega"], res["quadrature_n"], res["N"], res["E"]) == \
        (12, 10, 910, pt4()["E"])
    assert res["readings_formed"] == all(c["passed"] for c in res["checks"].values())
    for lab, v in res["vectors"].items():
        assert (v["max_dev"] <= P.VEC_TOL) == res["checks"]["(5') sy* against PT1's double vector"]["passed"] or \
            any(w["max_dev"] > P.VEC_TOL for w in res["vectors"].values())
        assert v["sg_dev_pt5"] == r5["families"][lab]["sg_dev"]
        assert v["sg_dev_pt4"] == pt4()["forms"]["nuclear"][lab]["checkD_sg_dev"]
    if res["readings_formed"]:
        for lab, d in res["readings"].items():
            f5 = r5["families"][lab]
            assert (d["R1"], d["R2"], d["eps_star"], d["slopes"]) == (f5["R1"], f5["R2"], f5["eps_star"], f5["slopes"])
            assert d["production"] == f5["production"]


@pytest.mark.skipif(not OUT_TXT.exists(), reason="PT6's output is not committed yet")
def test_committed_text_is_the_report():
    res = json.loads(OUT_JSON.read_text())
    assert OUT_TXT.read_text() == "\n".join(P.report(res)) + "\n"
