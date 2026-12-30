"""Tests for W5 stage D10, part 2b (helium/w5/d10_e9_gauge_d5.py): E_9 in Coulomb gauge in d = 5,
against stage D6 part 1's Feynman-gauge kernel, with stage D10 part 2's functions unchanged.

Fast tests read the committed output, check that its d = 5 rows have the same form as part 2's
committed d = 3 and 4 rows, and that each off-shell row is 2 F1p/|q|^2 times the plane-wave kernel of
a commutator with H0 (stage D10 part 4's reading, made there for d = 3 and 4 only). The slow test runs
the script's worker in d = 3 and checks that it reproduces part 2's committed d = 3 rows exactly (the
d = 5 run itself takes about half an hour and is not repeated here). No test rewrites a committed file.
"""

import json
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

ZERO = "0 identically (off the shell too)"


def _d5():
    return json.loads((W5 / "d10_e9_gauge_d5.json").read_text())


def _rows():
    """Part 2's committed rows (d = 3, 4) and this part's (d = 5), keyed by the dimension."""
    rows = dict(json.loads((W5 / "d10_e9_gauge.json").read_text())["coulomb_minus_feynman_times_q2_at_eta2"])
    rows.update(_d5()["coulomb_minus_feynman_times_q2_at_eta2"])
    return rows


def _parse(expr, d):
    P1 = sp.symbols(" ".join(f"P1_{i}" for i in range(d)))
    P2 = sp.symbols(" ".join(f"P2_{i}" for i in range(d)))
    qs = sp.symbols(" ".join(f"q{i}" for i in range(d)))
    loc = {str(s): s for s in (*P1, *P2, *qs)}
    F1p = sp.Symbol("F1p")
    loc["F1p"] = F1p
    w1 = sum(P1[i] * qs[i] for i in range(d))
    w2 = sum(P2[i] * qs[i] for i in range(d))
    return sp.sympify(expr.split(" / |q|^2")[0], locals=loc), F1p, w1, w2


def test_committed_d5_result():
    res = _d5()
    assert res["dimensions"] == [5]
    assert res["c_zero_in_d5"] is True and res["c_zero_in_d3_d4_d5"] is True
    assert res["negative_control_d5_vanishes_on_shell"] is False
    rows = res["coulomb_minus_feynman_times_q2_at_eta2"]["5"]
    assert rows["c"] == ZERO
    for pres in ("a", "b", "d"):
        assert "F1p" in rows[pres] and "vanishes on the shell" in rows[pres]
        assert "F2p" not in rows[pres] and "F1pp" not in rows[pres]
        assert "P1_4" in rows[pres] and "q4" in rows[pres]          # five components
    assert res["all_checks_pass"] is True
    assert all(ok for _, ok in res["checks"]) and len(res["checks"]) >= 29
    text = (W5 / "d10_e9_gauge_d5_output.txt").read_text()
    assert "FAIL" not in text and " 0 failed" in text and "No printed coefficient is used or compared." in text
    # the rule part 2b applies is part 2's: same prescriptions
    stored = json.loads((W5 / "d10_e9_gauge.json").read_text())
    assert res["prescriptions"] == stored["prescriptions"]


def test_rows_have_the_same_form_in_d3_d4_d5():
    """Coulomb - Feynman = -2 F1p (omega1 omega2 - q0^2)/|q|^2 in every committed dimension."""
    rows = _rows()
    assert sorted(rows) == ["3", "4", "5"]
    for dstr, r in rows.items():
        d = int(dstr)
        assert r["c"] == ZERO
        for pres in ("a", "b", "d"):
            stored, F1p, w1, w2 = _parse(r[pres], d)
            q0sq = {"a": w1 ** 2, "b": w2 ** 2, "d": ((w1 + w2) / 2) ** 2}[pres]
            assert sp.expand(stored + 2 * F1p * (w1 * w2 - q0sq)) == 0, (d, pres)


def test_d5_rows_are_commutator_kernels():
    """Stage D10 part 4's reading in d = 5: each off-shell row is 2 F1p x the plane-wave kernel of
    [H0, [H0,V1] V2], [H0, V1 [H0,V2]] or (1/4)[H0, [H0, V1 V2]], i.e. (omega1 - omega2) x (...)."""
    r = _d5()["coulomb_minus_feynman_times_q2_at_eta2"]["5"]
    for pres in ("a", "b", "d"):
        stored, F1p, w1, w2 = _parse(r[pres], 5)
        kern = {"a": (w1 - w2) * w1, "b": (w1 - w2) * (-w2), "d": (w1 - w2) ** 2 / 4}[pres]
        assert sp.expand(stored - 2 * F1p * kern) == 0
        # negative control: the wrong commutator for (a) does not match
        if pres == "a":
            assert sp.expand(stored - 2 * F1p * (w1 - w2) * (-w2)) != 0


@pytest.mark.slow
def test_worker_reproduces_part2_d3_rows():
    import d10_e9_gauge_d5 as d5
    stored = json.loads((W5 / "d10_e9_gauge.json").read_text())["coulomb_minus_feynman_times_q2_at_eta2"]["3"]
    for pres in ("c", "b"):
        task, res, checks, _ = d5.run_one(3, pres)
        assert task == pres and res["desc"] == stored[pres]
        assert len(checks) == 6 and all(ok for _, ok in checks)
    task, res, checks, _ = d5.run_one(3, "neg")
    assert res["vanishes_on_shell"] is False and all(ok for _, ok in checks)
