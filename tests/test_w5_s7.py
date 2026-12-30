"""Tests of W5 run 19, task step 5 part 3: rule S7, the total of the four radiative terms (helium/w5/s7_total.py).
No test rewrites a committed file: the values are recomputed in memory, the dry run writes nothing, and the negative
control stops at a guard before any file is written."""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import s5_vp_rad as s5  # noqa: E402
import s6_se as s6  # noqa: E402
import s7_total as s7  # noqa: E402

STORED = json.loads((W5 / "s7_values.json").read_text())


def test_stored_values_pass_their_guards():
    assert STORED["rule"] == "S7" and STORED["all_guards_pass"]
    assert all(STORED["guards"].values()) and len(STORED["guards"]) == 34
    for st in ("2^3S", "2^3P"):
        r = STORED["values"][st]
        parts = sum(mp.mpf(r["terms"][k]["value"]) for k in s7.TERMS)
        assert abs(parts - mp.mpf(r["A_T"])) < mp.mpf("1e-12")
        assert float(r["u_num_A_T_joint"]) <= float(r["u_num_sum_of_terms"])
    hep = STORED["values"]["He+(1S)"]
    assert abs(sum(mp.mpf(hep["terms"][k]["value"]) for k in s7.TERMS) - mp.mpf(hep["total"])) < mp.mpf("1e-12")


def test_values_recomputed_in_memory():
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    for st in ("2^3S", "2^3P"):
        vals, _ = s5.helium_inputs(st)
        vals["S_spin"], _ = s6.spin_input(st)
        a, u, _, _ = s5.evaluate(total, vals, const)
        r = STORED["values"][st]
        assert s7.rel_close(a, r["A_T"])
        assert abs(u - float(r["u_num_A_T_joint"])) <= 0.01 * u
        assert s7.rel_close(-mp.mpf(vals["Q10"][0]) / mp.pi, r["B"])


def test_joint_budget_adds_the_derivatives_of_shared_inputs():
    """S_HR enters E_SE and E_VP; the joint budget takes the sum of the two derivatives (rules S5 and S6 stored each)."""
    s5v = json.loads((W5 / "s5_values.json").read_text())
    s6v = json.loads((W5 / "s6_values.json").read_text())
    for st in ("2^3S", "2^3P"):
        joint = STORED["values"][st]["budget"]
        for x in ("S_HR", "Q1", "E0"):
            d_se = s6v["values"][st]["budget"].get(x, {"dE_dx": 0.0})["dE_dx"]
            d_rest = sum(s5v["values"][st][t]["budget"].get(x, {"dE_dx": 0.0})["dE_dx"]
                         for t in ("E_VP", "E_rad2", "E_rad3"))
            assert abs(joint[x]["dE_dx"] - (d_se + d_rest)) <= 1e-9 * max(1.0, abs(joint[x]["dE_dx"]))


def test_dry_run_writes_nothing(capsys):
    before = {p: p.stat().st_mtime_ns for p in (W5 / "s7_values.json", W5 / "s7_values_output.txt")}
    assert s7.main(["--dry-run"]) == 0
    assert "DRY RUN" in capsys.readouterr().out
    assert {p: p.stat().st_mtime_ns for p in before} == before


def test_a_changed_term_stops_at_a_guard(monkeypatch, capsys):
    before = {p: p.stat().st_mtime_ns for p in (W5 / "s7_values.json", W5 / "s7_values_output.txt")}
    real = s5.vp_expression
    monkeypatch.setattr(s5, "vp_expression", lambda d9: real(d9) + sp.Rational(1, 10**6))
    assert s7.main([]) == 1
    out = capsys.readouterr().out
    assert "2^3S: E_VP equals rule S5's stored value: FAIL" in out and "No value (a guard failed)." in out
    assert {p: p.stat().st_mtime_ns for p in before} == before
