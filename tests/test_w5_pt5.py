"""Tests of rule PT5 (helium/w5/pt5_checkd_split_p.py, W5 run 70): rule PT4's failed check D at (Omega, order) =
(12, 10) split into its sources from PT4's committed quadrature sums. Written after the rule's push and while it ran;
the rule unchanged. Fast: the constants, the readings' arithmetic on made-up numbers, the parts' checks on PT4's
committed part records (their sums are not used) and the refusal to rerun. One slow test runs the whole rule on a
small basis (Omega = 3, order 4, two parts) against PT1's own code path. The last tests read the committed output and
are skipped until it exists."""

import copy
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pt5_checkd_split_p as P  # noqa: E402
import pt_split_p as split  # noqa: E402
import pt_transformed_p as pt  # noqa: E402

OUT_JSON = W5 / "pt5_checkd_split.json"
OUT_TXT = W5 / "pt5_checkd_split_output.txt"


def test_constants_and_code_used_unchanged():
    assert (P.OMEGA, P.ORDER, P.PARTS, P.PREC) == (12, 10, 4, 512)
    assert P.EPS_SY == (1e-16, 1e-15, 1e-14, 1e-13) and P.EPS_ROW == (1e-16, 1e-13) and P.DRAWS == 4
    assert (P.SEED_SY, P.SEED_ROW) == (20261233, 20261234)
    assert (P.LIMIT_D, P.REPRO_TOL, P.EXACT_TOL, P.SG_TOL) == (1e-3, 1e-12, 1e-20, 1e-6)
    assert P.FAM_LABEL == {"B": "3Po", "C": "1Po"} and P.ROW_VARIANT == {"B": "full", "C": "nuclear"}
    assert P.split is split and P.pt is pt and pt.Y_SEED == 20261230
    assert [p.name for p in P.PT4_PARTS] == [f"pt4_O12_n10_part{k}of4.json" for k in range(4)]
    assert P.PT4_ROW == W5 / "pt4_rows" / "pt4_O12_n10.json"
    assert P.OUT_JSON == OUT_JSON and P.OUT_TXT == OUT_TXT


def test_reading_r1():
    assert P.reading_r1(1.0, 0.9, 0.05) == "sy"
    assert P.reading_r1(1.0, 0.5, 0.1) == "sy"                  # both limits inclusive
    assert P.reading_r1(1.0, 0.05, 0.95) == "scalars"
    assert P.reading_r1(1.0, 0.4, 0.05) == "mixed"
    assert P.reading_r1(1.0, 0.9, 0.2) == "mixed"
    assert P.reading_r1(1.0, 0.6, 0.6) == "mixed"


def test_eps_star_by_hand():
    eps = P.EPS_SY
    gaps = [2e-16, 2e-15, 2e-14, 2e-13]                         # linear: gap = 2 eps
    assert P.eps_star(eps, gaps, 2e-15) == pytest.approx(1e-15, rel=1e-12)
    assert P.eps_star(eps, gaps, 2e-14 * math.sqrt(10)) == pytest.approx(1e-14 * math.sqrt(10), rel=1e-12)
    assert P.eps_star(eps, gaps, 1e-16) == "below 1e-16"
    assert P.eps_star(eps, gaps, 1e-12) == "above 1e-13"
    quad = [1e-20, 1e-18, 1e-16, 1e-14]                         # quadratic: slope 2
    assert P.eps_star(eps, quad, 1e-17) == pytest.approx(10 ** -15.5, rel=1e-12)


@pytest.fixture
def rule_size(monkeypatch):
    """merge_sums asks ea_prime.log_rule only for the rule's size; building the order-10 rule takes about 15 s, so the
    fast tests answer with an array of PT4's point count (the parts' own sum) at order 10 and of none otherwise. The
    real rule: test_pt4s_committed_parts_pass_check_1_real_rule (slow)."""
    size = sum(p["points"] for p in P.load_parts())
    monkeypatch.setattr(split.pt.ep, "log_rule", lambda n=8: (np.zeros(size if n == 10 else 0),))
    return size


def test_pt4s_committed_parts_pass_check_1(rule_size):
    parts = P.load_parts()
    assert rule_size == 4_259_960
    ok, acc, detail = P.check_parts(parts)
    assert ok and acc is not None and "merge_sums" in detail
    assert acc["y"].size == json.loads(P.PT4_ROW.read_text())["N"] == 910


@pytest.mark.slow
def test_pt4s_committed_parts_pass_check_1_real_rule():
    ok, acc, _ = P.check_parts(P.load_parts())
    assert ok and acc["y"].size == 910


@pytest.mark.parametrize("change", ["rule", "omega", "order", "parts", "missing", "duplicate"])
def test_check_1_fails(change, rule_size):
    parts = [copy.deepcopy(p) for p in P.load_parts()]
    if change == "rule":
        parts[1]["rule"] = "PT3"
    elif change == "omega":
        parts[0]["omega"] = 10
    elif change == "order":
        for p in parts:
            p["quadrature_n"] = 8
    elif change == "parts":
        parts = parts[:3]
    elif change == "missing":
        parts = parts[:3] + [copy.deepcopy(parts[2])]
    elif change == "duplicate":
        parts[3]["index"] = 2
    ok, _, _ = P.check_parts(parts)
    assert not ok


def test_check_1_refuses_without_the_state(monkeypatch, rule_size):
    parts = [copy.deepcopy(p) for p in P.load_parts()]
    parts[2]["rule"] = "PT3"
    monkeypatch.setattr(P.pt.sp1, "solve_p", lambda *a, **k: pytest.fail("the state was built"))
    res = P.run(parts=parts, pt4_row=json.loads(P.PT4_ROW.read_text()), log=lambda *a: None)
    assert res["readings"] is None and not res["checks"]["(1) PT4's parts"][0]


def test_not_rerun(monkeypatch, tmp_path):
    f = tmp_path / "out.json"
    f.write_text("{}")
    monkeypatch.setattr(P, "OUT_JSON", f)
    monkeypatch.setattr(P, "OUT_TXT", tmp_path / "out.txt")
    monkeypatch.setattr(P, "run", lambda *a, **k: pytest.fail("the rule ran"))
    with pytest.raises(SystemExit, match="not rerun"):
        P.main(["run"])


@pytest.mark.slow
def test_small_basis_end_to_end(monkeypatch):
    """The whole rule on Omega = 3, order 4, two parts (labelled PT4's): V0 is PT1's code path, so check (3) holds
    exactly; every input exact gives no gap; the s_g part matches; the perturbation gaps are linear in eps."""
    om, n, K = 3, 4, 2
    parts = [split.run_part(om, n, K, k, log=lambda *a: None) for k in range(K)]
    for p in parts:
        p["rule"] = "PT4"
    row = split.merged_row(parts, log=lambda *a: None)
    monkeypatch.setattr(P, "OMEGA", om)
    monkeypatch.setattr(P, "ORDER", n)
    monkeypatch.setattr(P, "PARTS", K)
    res = P.run(parts=parts, pt4_row=row, log=lambda *a: None)
    assert res["all_checks_pass"] and res["readings_formed"]
    for lab, d in res["families"].items():
        assert d["V0_code"] == d["V0_pt4"]
        assert d["gaps"]["V0a"]["rel"] == pytest.approx(d["V0_code"], rel=1e-9)
        assert d["gaps"]["V1"]["rel"] <= 1e-20
        assert d["sg_dev"] == pytest.approx(d["sg_dev_pt4"], rel=1e-6)
        assert all(s == pytest.approx(1.0, abs=1e-6) for s in d["slopes"])
        assert d["gaps"]["V4"]["rel"] < 1e-15
        assert d["R1"] in ("sy", "scalars", "mixed")
    lines = P.report(res)
    assert lines[0].startswith("W5 run 70: rule PT5") and lines[-1].startswith("Every number here is an estimate")


@pytest.mark.skipif(not OUT_JSON.exists(), reason="PT5's output is not committed yet")
def test_committed_output():
    res = json.loads(OUT_JSON.read_text())
    assert res["rule"] == "PT5" and (res["omega"], res["quadrature_n"], res["N"]) == (12, 10, 910)
    pt4 = json.loads(P.PT4_ROW.read_text())
    assert res["E"] == pt4["E"]
    assert set(res["checks"]) == {"(1) PT4's parts", "(2) state", "(3) V0 reproduces PT4", "(4) V1 exact",
                                  "(5) s_g part"}
    assert res["readings_formed"] == res["all_checks_pass"] == all(c["passed"] for c in res["checks"].values())
    for lab, d in res["families"].items():
        assert d["V0_pt4"] == pt4["forms"]["nuclear"][lab]["checkD_T_rel"]
        assert d["R1"] == P.reading_r1(d["gaps"]["V0a"]["rel"], d["gaps"]["V2"]["rel"], d["gaps"]["V3"]["rel"])
        assert d["R2"].startswith("one rounding")
        assert (d["gaps"]["V4"]["rel"] > P.LIMIT_D) == d["R2"].endswith("fails check D")
        for k, v in d["eps_gaps"].items():
            assert len(v["draws"]) == P.DRAWS and v["min"] <= v["median"] <= v["max"]


@pytest.mark.skipif(not OUT_TXT.exists(), reason="PT5's output is not committed yet")
def test_committed_text_is_the_report():
    res = json.loads(OUT_JSON.read_text())
    assert OUT_TXT.read_text() == "\n".join(P.report(res)) + "\n"
