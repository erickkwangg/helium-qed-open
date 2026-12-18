"""R3c (blind checker), run 33: rule EI-2's arithmetic (ei_rule2.apply, NOTES.md 8by) on made-up points (those of
tests/test_r3c_ei_rule1.py): its value is EI-1's formula, its input error e_in is the change of that value when the re-solved
points take the swap and probe columns, and its new guards stop it. No helium number."""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import ei_rule1  # noqa: E402
import ei_rule2  # noqa: E402
from test_r3c_ei_rule1 import A, B, E41, made_up  # noqa: E402

CHECKS = {"union": [6e-16, 2e-18], "S12": [5e-16, 1e-18]}


def points_and_rows(shift=None):
    """EI-1's made-up points with F13 too noisy (so m* = 12, as in EI-1's outcome), and re-solve rows whose first column
    repeats them; shift: name -> (swap, probe 7, probe 8) shifts of that point."""
    P, limit = made_up(F13=(A + B / 169, 1e-5))
    rows = {k: {"d": [P[k][0]] * 4} for k in list(ei_rule2.RESOLVE) + ["S12_R10"]}
    for k, sh in (shift or {}).items():
        rows[k]["d"] = [P[k][0]] + [P[k][0] + x for x in sh]
    return P, rows, limit


def test_columns():
    rng = np.random.default_rng(1)
    b = np.asarray(rng.normal(size=50), dtype=np.longdouble)
    old = b * (1 + np.asarray(rng.normal(size=50) * 1e-16, dtype=np.longdouble))
    b1 = np.asarray(rng.normal(size=50), dtype=np.longdouble)
    cols = ei_rule2.columns(b, old, b1)
    assert len(cols) == len(ei_rule2.COLS) == 4
    assert cols[0][0] is b and cols[0][1] is b1 and cols[1][0] is old and cols[1][1] is b1
    for bb, bb1 in cols[2:]:
        assert bb is b
        d = np.abs(bb1 - b1)
        assert 0 < np.max(d) <= ei_rule2.EPS1 * np.max(np.abs(b1))
    assert np.any(cols[2][1] != cols[3][1])
    again = ei_rule2.columns(b, old, b1)
    assert np.all(again[2][1] == cols[2][1])            # seeded


def test_b_checks():
    old = np.array([10.0, -5.0, 1e-6, 2e-6], dtype=np.longdouble)
    b = old.copy()
    b[0] += 1e-17                                        # psi's component: 1e-18 relative
    b[3] += 3e-15                                        # a small component: 1.5e-9 relative, 3e-16 of max|old|
    norm, psi = ei_rule2.b_checks(b, old, 2)
    assert abs(norm - 3e-16) < 1e-18 and abs(psi - 1e-18) < 1e-19            # 10 + 1e-17 rounds to an ulp of 8.7e-19


def test_value_is_ei1_formula_plus_input_error():
    P, rows, limit = points_and_rows({"F12": (2e-7, 1e-8, -3e-8), "F11": (5e-8, 0.0, 0.0)})
    out = ei_rule2.apply(P, rows, CHECKS, E41)
    assert out["outcome"] == "value", out
    assert out["m*"] == 12
    base = dict(P)
    base["store b rel"] = (CHECKS["union"][0], 0.0)
    r1 = ei_rule1.apply(base, E41, g2c_max=ei_rule2.G2C_NORM)
    assert r1["outcome"] == "value" and out["V"] == r1["V"]
    vx = out["V variants"]
    e_in = abs(vx["swap"] - r1["V"]) + max(abs(vx["b1 probe 7"] - r1["V"]), abs(vx["b1 probe 8"] - r1["V"]))
    assert e_in > 0 and abs(out["e_in"] - e_in) < 1e-18
    assert abs(out["u"] - (r1["u"] + e_in)) < 1e-15
    assert abs(out["V"] - limit) < out["u"]


def test_unchanged_rows_give_no_input_error():
    P, rows, _ = points_and_rows()
    out = ei_rule2.apply(P, rows, CHECKS, E41)
    assert out["outcome"] == "value" and out["e_in"] == 0.0


def test_guards_stop_the_rule():
    P, rows, _ = points_and_rows({"F12": (1e-3, 0.0, 0.0)})           # the swap moves F12 by far more than u/4
    assert ei_rule2.apply(P, rows, CHECKS, E41)["outcome"] == "no value: G9 input error failed"
    P, rows, _ = points_and_rows()
    rows["G12"]["d"][0] += 1e-9                                         # the re-solve does not repeat EI-1's point
    assert "G0 re-solve" in ei_rule2.apply(P, rows, CHECKS, E41)["outcome"]
    P, rows, _ = points_and_rows()
    bad = {"union": [6e-16, 2e-18], "S12": [5e-16, 1e-14]}            # a psi component of the S(12) store off
    assert "G2c norm-relative b" in ei_rule2.apply(P, rows, bad, E41)["outcome"]
    bad = {"union": [2e-14, 2e-18], "S12": [5e-16, 1e-18]}            # above G2C_NORM: EI-1's G2 fails too
    assert ei_rule2.apply(P, rows, bad, E41)["outcome"].startswith("no value: EI-1's formula")
    P, rows, _ = points_and_rows()
    del rows["S12_R10"]
    assert ei_rule2.apply(P, rows, CHECKS, E41)["outcome"] == "no value: a point or a check is missing"


def test_ei1_unchanged_by_the_new_options():
    """ei_rule1.apply's defaults are EI-1's rule: a store b off by 1e-11 relative still fails G2 there."""
    P, _ = made_up(**{"store b rel": (1e-11, 0.0)})
    out = ei_rule1.apply(P, E41)
    assert out["outcome"] == "no value: G2 first order failed" and "V" not in out
    forced = ei_rule1.apply(P, E41, force=True)
    assert forced["outcome"] == "no value: G2 first order failed" and "V" in forced
