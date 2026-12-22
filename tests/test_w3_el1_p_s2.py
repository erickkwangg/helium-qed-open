"""W3 run 25: tests of helium/w3/el1_p_s2.py (S_2 = <H_A G' W> of a P state by the formula with two multipliers
by part; rules S2P and D1P). The formula is tested exactly on one-electron functions; the pointwise pieces
against SymPy and against el1_p_a1.part_terms; the rules on made-up rows. The tests of the stored output are
at the end: they were added after the rules had been applied and compared."""
import json
import math
import pathlib
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
for p in ("wavefunctions", "w2", "checks/h5", "w3"):
    sys.path.insert(0, str(ROOT / "helium" / p))
import el1_p_a1  # noqa: E402
import el1_p_s2 as mod  # noqa: E402

W3 = ROOT / "helium" / "w3"


# ------------------------------------------------------------------------------------------------
# Exact, one electron: the formula with two multipliers
# ------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("l,coef", [(1, sp.Rational(5, 384)), (2, sp.Rational(1, 2916))])
def test_formula_with_two_multipliers_is_exact_on_nodeless_functions(l, coef):
    """S_2 by the formula equals the exact value for Q_W = kappa/r with kappa = 1 (W side exact, chi_wt = 0) and
    kappa != 1 (every term nonzero): the formula does not depend on the multiplier."""
    for charge in (1, 2):
        exact = coef * charge**5
        assert el1_p_a1.one_electron_s2(charge, l)["S2_W_side"] == exact
        for kappa in (1, sp.Rational(1, 2), 3):
            res = mod.formula_one_electron(charge, l, kappa)
            assert res["S2"] == exact, (l, charge, kappa)
            assert res["residual"] == 0 and res["gA_QW_minus_QA_gW"] == 0
            assert (res["terms"]["chi_ft"] == 0) == (kappa == 1)


def test_formula_terms_change_with_the_multiplier_but_their_sum_does_not():
    a, b = mod.formula_one_electron(2, 1, 1), mod.formula_one_electron(2, 1, 3)
    assert a["terms"]["f_QW"] != b["terms"]["f_QW"] and a["terms"]["gA_QW"] != b["terms"]["gA_QW"]
    assert a["S2"] == b["S2"] == sp.Rational(5, 12)
    with pytest.raises(ValueError):
        mod.formula_one_electron(2, 0)


# ------------------------------------------------------------------------------------------------
# The pointwise pieces
# ------------------------------------------------------------------------------------------------
def _symbolic_case():
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    c1, c2 = X[:3], X[3:]
    r1, r2 = sp.sqrt(sum(s**2 for s in c1)), sp.sqrt(sum(s**2 for s in c2))
    r = sp.sqrt(sum((a - b)**2 for a, b in zip(c1, c2)))
    F = sp.exp(-sp.Rational(3, 2) * r1 - sp.Rational(4, 5) * r2) * (1 + r / 3 + r1 * r2 / 5)
    G = sp.exp(-sp.Rational(4, 5) * r1 - sp.Rational(3, 2) * r2) * (1 + r / 3 + r1 * r2 / 5) + r**2 * sp.exp(-r1 - r2) / 7
    return X, c1, c2, r1, r2, r, c1[2] * F, -c2[2] * G


@pytest.mark.parametrize("side", ["A", "W"])
def test_multiplied_against_sympy(side):
    """Q psi, its gradient, its two Laplacians and g = (H - E) Q psi as typed in `multiplied`, against SymPy at
    random points, for both sets of constants, on two parts that are eigenfunctions of nothing."""
    X, c1, c2, r1, r2, r, A, B = _symbolic_case()
    Zs, E = sp.Integer(2), sp.Rational(-11, 5)
    if side == "A":
        q0 = lambda t: Zs**2 / 2 * sp.log(t)                                   # noqa: E731
        q1 = lambda t: Zs**2 / 3 * sp.log(t) - Zs / (4 * t)                    # noqa: E731
        consts = mod.A_SIDE
    else:
        q0 = lambda t: 2 * Zs * sp.log(t)                                      # noqa: E731
        q1 = lambda t: 1 / t                                                   # noqa: E731
        consts = mod.W_SIDE
    Qpsi = (q1(r1) + q0(r2)) * A + (q0(r1) + q1(r2)) * B
    V = -Zs / r1 - Zs / r2 + 1 / r
    L1, L2 = sum(sp.diff(Qpsi, s, 2) for s in c1), sum(sp.diff(Qpsi, s, 2) for s in c2)
    g = -(L1 + L2) / 2 + (V - E) * Qpsi
    grad = lambda f: [sp.diff(f, s) for s in X]                                # noqa: E731
    hess = lambda f: [[sp.diff(f, s, t) for t in X] for s in X]                # noqa: E731
    fn = sp.lambdify(X, [A, grad(A), hess(A), B, grad(B), hess(B), Qpsi, grad(Qpsi), L1, L2, g], "numpy")
    rng = np.random.default_rng(25)
    for _ in range(6):
        pt = rng.uniform(-1.5, 1.5, 6)
        a, ga, ha, b, gb, hb, want_q, want_grad, want_l1, want_l2, want_g = fn(*pt)
        arr = lambda v, shape: np.asarray(v, float).reshape(shape)             # noqa: E731
        x1, x2 = pt[None, :3], pt[None, 3:]
        val, gr, l1, l2, gg = mod.multiplied(arr(a, (1,)), arr(ga, (1, 6)), arr(ha, (1, 6, 6)), arr(b, (1,)), arr(gb, (1, 6)),
                                             arr(hb, (1, 6, 6)), x1, x2, x1 - x2, float(E), *consts, charge=2)
        assert val[0] == pytest.approx(float(want_q), rel=1e-11, abs=1e-13)
        assert np.allclose(gr[0], np.asarray(want_grad, float), rtol=1e-10, atol=1e-12)
        assert l1[0] == pytest.approx(float(want_l1), rel=1e-10, abs=1e-12)
        assert l2[0] == pytest.approx(float(want_l2), rel=1e-10, abs=1e-12)
        assert gg[0] == pytest.approx(float(want_g), rel=1e-10, abs=1e-12)


def test_multiplied_with_the_constants_of_rule_a1p_is_part_terms():
    rng = np.random.default_rng(3)
    n = 30
    A, B, chi = rng.normal(size=n), rng.normal(size=n), rng.normal(size=n)
    gA, gB = rng.normal(size=(n, 6)), rng.normal(size=(n, 6))
    hA, hB = rng.normal(size=(n, 6, 6)), rng.normal(size=(n, 6, 6))
    x1, x2 = rng.uniform(-1.5, 1.5, (n, 3)), rng.uniform(-1.5, 1.5, (n, 3))
    ref = el1_p_a1.part_terms(A, gA, hA, B, gB, hB, chi, gA, hA, x1, x2, x1 - x2, -2.13)
    val, _, _, _, g = mod.multiplied(A, gA, hA, B, gB, hB, x1, x2, x1 - x2, -2.13, *mod.A_SIDE)
    assert np.allclose(chi * g, ref["chi_gq"], rtol=1e-12, atol=1e-13)
    assert np.allclose(val * (A + B), ref["q"], rtol=1e-12, atol=1e-13)
    assert mod.A_SIDE == (2.0, 4 / 3, 0.5) and mod.W_SIDE == (4.0, 0.0, -1.0)


def test_basis_parts_rebuild_the_p_function():
    """sum_n x_n (r_1m direct_n - r_2m swapped_n) is the function that hessian.cartesian_derivatives evaluates."""
    from fractions import Fraction

    import quadrature as qd
    from hessian import Evaluator2, cartesian_derivatives
    from pstate import pstate_set
    basis = pstate_set(2, Fraction(3, 5), Fraction(2)) + pstate_set(1, Fraction(5, 2), Fraction(5, 2))
    rng = np.random.default_rng(11)
    x = rng.normal(size=len(basis))
    coeffs = {}
    for c, f in zip(x, basis):
        d = coeffs.setdefault((f.alpha, f.beta), {})
        d[(f.a, f.b, f.c)] = d.get((f.a, f.b, f.c), 0.0) + float(c)
    r1, r2 = rng.uniform(0.2, 3.0, 25), rng.uniform(0.2, 3.0, 25)
    r12 = np.abs(r1 - r2) + rng.uniform(0.05, 0.95, 25) * (r1 + r2 - np.abs(r1 - r2))
    psi = cartesian_derivatives(Evaluator2(coeffs), "P", r1, r2, r12)[0]
    direct, swapped = mod.basis_parts(basis, r1, r2, r12)
    x1, x2, _ = qd.frame(r1, r2, r12)
    for m in range(3):
        assert np.allclose(x1[:, m] * (direct @ x) - x2[:, m] * (swapped @ x), psi[:, m], rtol=1e-12, atol=1e-14)


# ------------------------------------------------------------------------------------------------
# Helium: one small row, read through smoke_view (guards and differences between routes; no S_2)
# ------------------------------------------------------------------------------------------------
@pytest.mark.slow
def test_smoke_row_of_2_3P():
    """One row at Omega = 4, order 6, with the code as it is now, against the smoke row of the same size that
    was stored before rule S2P was pushed: the same guard quantities and the same differences between routes.
    (The row function gained an optional argument for the diagnostics after the rule was applied; this pins
    that its default path still gives what the pushed code gave.)"""
    from states import solve_state
    row = mod.s2_row_p(solve_state("2^3P", 4), n=6)
    view = mod.smoke_view(row)
    assert "S2" not in view and not any(k.startswith("S2") for k in view) and "w_side" not in row
    stored = [r for r in json.loads((W3 / "el1_p_s2_smoke.json").read_text())["rows"] if (r["omega"], r["order"]) == (4, 6)][0]
    assert row["N"] == stored["N"] == 70 and row["points"] == stored["points"]
    for key in ("norm_rel", "vec_psi", "chi_psi", "sym_g", "psi_gA", "psi_gW", "psi_gs", "s_minus_parts", "plain_minus_parts"):
        assert view[key] == pytest.approx(stored[key], rel=1e-7, abs=1e-12), key
    assert abs(view["chi_w_rel"]) < 1e-10               # the same sum in two orders: rounding only, at this size
    assert 1e-4 < abs(view["s_minus_parts"]) < 0.1 and 1e-4 < abs(view["plain_minus_parts"]) < 0.1


def test_w_variants_of_the_diagnostics():
    assert mod.W_VARIANTS["parts"] == mod.W_SIDE and mod.W_VARIANTS["s"] == (4.0, 4.0, 0.0)
    assert mod.W_VARIANTS["none"] == (0.0, 0.0, 0.0)


# ------------------------------------------------------------------------------------------------
# Rule S2P on made-up rows
# ------------------------------------------------------------------------------------------------
def _made_up_rows():
    rows = []
    values = {6: -1.00, 7: -1.02, 8: -1.030, 9: -1.034, 10: -1.036}
    for key in mod.BASE + mod.ROUNDING + [mod.QUADRATURE]:
        omega, order, block = key
        s2 = values[omega] + (2e-7 if block == 7000 else 0.0) + (3e-6 if order == 12 else 0.0)
        row = {"omega": omega, "order": order, "block": block, "S2": s2, "S2_s": s2 + 1e-3 / omega**2,
               "S2_plain": s2 + 1e-2 / omega, "H_A_mean": -2.0 - 1e-6 * omega, "W_mean": -15.8}
        row.update({k: 0.1 * v for k, v in mod.LIMITS.items()})
        rows.append(row)
    return rows


def test_rule_s2p_value_and_u_on_made_up_rows():
    res = mod.apply_rule_s2p(_made_up_rows())
    assert res["value"] == -1.036 and res["top"] == 10
    b = res["budget"]
    assert b["basis"] == pytest.approx(6 * 0.006, rel=1e-9) and mod.BASIS_FACTOR == 6
    assert b["quadrature"] == pytest.approx(3e-6, rel=1e-6) and b["rounding"] == pytest.approx(2e-7, rel=1e-6)
    assert b["routes"] == pytest.approx(1e-5, rel=1e-9)
    assert res["u"] == pytest.approx(0.036 + 3e-6 + 2e-7 + 1e-5, rel=1e-9)
    assert res["unit_steps"]["Omega 9 -> 10"] == pytest.approx(-0.002, rel=1e-9) and len(res["unit_steps"]) == 4
    assert res["minus_2Z_S2"] == pytest.approx(4.144)


def test_rule_s2p_falls_back_to_omega_9_when_a_top_row_fails():
    for which in ((10, 10, 20000), (10, 10, 7000)):
        rows = _made_up_rows()
        [r for r in rows if (r["omega"], r["order"], r["block"]) == which][0]["chi_psi"] = 2 * mod.LIMITS["chi_psi"]
        res = mod.apply_rule_s2p(rows)
        assert res["top"] == 9 and res["value"] == -1.034
        assert res["budget"]["basis"] == pytest.approx(6 * 0.014, rel=1e-9)
        assert list(res["failed guards on rows not used"]) == [str(which)]
        assert "Omega 9 -> 10" not in res["unit_steps"]


def test_rule_s2p_gives_no_value():
    rows = _made_up_rows()
    res = mod.apply_rule_s2p([r for r in rows if r["block"] != 7000 or r["omega"] != 10])
    assert res["value"] is None and res["why"]["missing rows"] == [(10, 10, 7000)]
    for key in mod.LIMITS:                               # a row that both tops need
        rows = _made_up_rows()
        [r for r in rows if (r["omega"], r["order"], r["block"]) == mod.QUADRATURE][0][key] = -2 * mod.LIMITS[key]
        res = mod.apply_rule_s2p(rows)
        assert res["value"] is None and res["why"]["failed guards"] == {str(mod.QUADRATURE): [key]}, key
    rows = _made_up_rows()                               # both tops fail
    for r in rows:
        if r["omega"] in (9, 10) and r["block"] == 7000:
            r["vec_psi"] = 1e-6
    assert mod.apply_rule_s2p(rows)["value"] is None
    rows = _made_up_rows()                               # the routes do not come together
    for r in rows:
        if r["omega"] == 10:
            r["S2_s"] = r["S2"] + 1e-3
    res = mod.apply_rule_s2p(rows)
    assert res["value"] is None and "routes" in res["why"]["failed guards"]


def test_rule_d1p_gives_no_value_without_s2(tmp_path):
    f = tmp_path / "s2.json"
    f.write_text(json.dumps({"rule": {"value": None}, "rows": []}))
    res = mod.helium_d1_p(f)
    assert res["value"] is None and res["guards_pass"] is False


def test_rule_d1p_arithmetic_on_made_up_rows(tmp_path):
    """Rule D1P on made-up rows: the value is el1_d1.d1_assemble of the inputs it names, and u is the linear sum."""
    from el1_d1 import D1_INPUTS, d1_assemble
    rows = _made_up_rows()
    ops = json.loads((ROOT / "helium/checks/h5/assemble_h5.json").read_text())["2^3P"]["operators"]
    for r in rows:
        r["W_mean"] = -float(ops["Q1"]["ours"]) + 2e-6
    f = tmp_path / "s2.json"
    f.write_text(json.dumps({"rule": mod.apply_rule_s2p(rows), "rows": rows}))
    res = mod.helium_d1_p(f)
    x = {k: float(ops[k]["ours"]) for k in D1_INPUTS}
    energies = {r["omega"]: float(r["E"]) for r in
                json.loads((ROOT / "helium/checks/h5/results_h5_23P.json").read_text())["runs"]}
    want = d1_assemble(energies[18], 2.0, x, math.log(2), -2.0 - 1e-5, -1.036)
    assert res["guards_pass"] and res["value"] == pytest.approx(want, rel=1e-13)
    assert res["inputs"]["S2"]["coefficient"] == pytest.approx(-4.0, rel=1e-8)
    assert res["inputs"]["E4"]["u"] == pytest.approx(2 * 2e-6, rel=1e-6)
    assert res["u"] == pytest.approx(sum(res["budget"].values())) and res["budget"]["S2"] == pytest.approx(4 * 0.0360132, rel=1e-6)
    for r in rows:                                       # the guard on the state of the row
        r["W_mean"] += 1e-3
    f.write_text(json.dumps({"rule": mod.apply_rule_s2p(rows), "rows": rows}))
    assert mod.helium_d1_p(f)["value"] is None


# ------------------------------------------------------------------------------------------------
# The stored output (added after rules S2P and D1P were applied, pushed and compared)
# ------------------------------------------------------------------------------------------------
def test_stored_rows_follow_the_formula_and_pass_the_guards():
    stored = json.loads((W3 / "el1_s2_23P.json").read_text())
    rows = stored["rows"]
    assert sorted((r["omega"], r["order"], r["block"]) for r in rows) == sorted(mod.BASE + mod.ROUNDING + [mod.QUADRATURE])
    for r in rows:
        p, ha, w = r["pieces"], r["H_A_mean"], r["W_mean"]
        w_side = -(p["qW_ha"] - ha * p["qW"])
        assert r["S2"] == pytest.approx((p["chi_ha"] - p["chi_gA"]) + w_side - (p["qA_w"] - w * p["qA"]) + p["gA_qW"], abs=1e-12)
        assert r["S2_s"] == pytest.approx((p["chi_ha"] - p["chi_gs"]) + w_side - (p["qL_w"] - w * p["qL"]) + p["gs_qW"], abs=1e-12)
        assert r["S2_plain"] == pytest.approx(p["chi_ha"] + w_side, abs=1e-12)
        assert mod.guards(r) == [] and "w_side" not in r
        assert abs(r["psi_gs"]) < 1e-9                   # an identity for the whole-function multiplier


def test_stored_output_of_rule_s2p():
    stored = json.loads((W3 / "el1_s2_23P.json").read_text())
    rule = stored["rule"]
    assert mod.apply_rule_s2p(stored["rows"]) == rule      # the rule's code still gives the stored output
    assert rule["top"] == 10 and rule["failed guards on rows not used"] == {}
    assert rule["value"] == pytest.approx(-47.699650008, abs=5e-10)
    assert rule["u"] == pytest.approx(2.0060e-4, rel=1e-4)
    b = rule["budget"]
    assert b["basis"] == pytest.approx(3.611e-5, rel=1e-3) and b["routes"] == pytest.approx(1.6338e-4, rel=1e-4)
    assert b["quadrature"] == pytest.approx(1.05e-6, rel=1e-2) and b["rounding"] == pytest.approx(5.8e-8, rel=2e-2)
    steps = list(rule["unit_steps"].values())
    assert [s > 0 for s in steps] == [False, True, False, True]          # the unit steps alternate
    assert [abs(s) for s in steps] == sorted((abs(s) for s in steps), reverse=True)
    gaps = [abs(rule["s_minus_parts"][str(om)]) for om in (7, 8, 9, 10)]
    assert max(gaps) < 1.4 * min(gaps)                    # the gap between the two multipliers has stopped shrinking
    assert rule["minus_2Z_S2"] == pytest.approx(190.798600, abs=1e-6)


def test_stored_output_of_rule_d1p_and_its_comparison():
    stored = json.loads((W3 / "el1_d1_23P.json").read_text())["rule"]
    again = mod.helium_d1_p()
    assert again["value"] == stored["value"] and again["u"] == stored["u"] and stored["guards_pass"] is True
    assert stored["value"] == pytest.approx(-127.498111611, abs=5e-9)
    assert stored["u"] == pytest.approx(1.17952e-3, rel=1e-4)
    assert stored["budget"]["S2"] == pytest.approx(4 * 2.0060e-4, rel=1e-4)
    assert stored["budget"]["Q56"] == pytest.approx(2.098e-4, rel=1e-3) and stored["budget"]["E4"] == pytest.approx(1.453e-4, rel=1e-3)
    assert stored["parts"]["E4_term"] == pytest.approx(-17.835931, abs=1e-6)
    assert stored["parts"]["first_order"] == pytest.approx(-300.460780, abs=1e-6)
    assert abs(stored["guards"]["W_mean_plus_Q1"]) < 1e-5
    text = (W3 / "compare_el1_p_d1_output.txt").read_text()
    line = [ln for ln in text.splitlines() if ln.startswith("D_1 (2^3P)")][0]
    assert "-127.49849392" in line and "3.82e-04" in line and line.rstrip().endswith("agree")
    # the same sign and nearly the same size as the difference of D_1 of 2^3S (NOTES.md 16d', 33e)
    s_state = json.loads((W3 / "el1_d1_23S.json").read_text())["rule"]["value"]
    assert s_state - (-132.15824269) == pytest.approx(3.35e-4, abs=2e-6)
    assert stored["value"] - (-127.49849392) == pytest.approx(3.82e-4, abs=2e-6)


def test_smoke_file_holds_no_s2():
    smoke = json.loads((W3 / "el1_p_s2_smoke.json").read_text())
    assert len(smoke["rows"]) == 5
    for row in smoke["rows"]:
        assert not any(k.startswith("S2") or k in ("pieces", "smooth_part", "H_A_mean") for k in row)


def test_reading_made_after_the_comparison_and_the_diagnostic_rows():
    """el1_p_s2_reading.py gives its stored output again; the numbers the notes quote (NOTES.md 33e, 33f)."""
    import el1_p_s2_reading as rd
    out = json.loads(json.dumps(rd.reading()))
    assert out == json.loads((W3 / "el1_p_s2_reading.json").read_text())
    assert out["d1"]["2^3P"]["S2_change_that_would_close_it"] == pytest.approx(9.56e-5, rel=5e-3)
    assert out["d1"]["2^3S"]["S2_change_that_would_close_it"] == pytest.approx(8.38e-5, rel=5e-3)
    assert out["e4"]["ours_minus_that"] == pytest.approx(2.23e-6, rel=2e-2)
    assert out["e4"]["worth_in_D1"] == pytest.approx(2.0e-5, rel=3e-2)
    means = out["pair_means_parts"]
    assert max(means[2:]) - min(means[2:]) < 5e-6          # the rule's rows: the two means from Omega = 8 on agree
    assert out["pair_means_s"] == sorted(out["pair_means_s"])            # the route "s" still rises
    ex = {(x["omega"], tuple(x["w_side"])): x for x in out["explore"]}
    assert len(ex) == 3
    both_s = {om: ex[(om, (4.0, 4.0, 0.0))] for om in (8, 10)}
    assert both_s[8]["s_minus_rule_row"] == pytest.approx(-2.703e-3, rel=1e-3)      # run 8's formula as it is
    assert both_s[10]["s_minus_rule_row"] == pytest.approx(-2.203e-3, rel=1e-3)
    assert both_s[8]["parts_minus_rule_row"] == pytest.approx(-2.009e-4, rel=1e-3)
    assert both_s[10]["parts_minus_rule_row"] == pytest.approx(-1.605e-4, rel=1e-3)
    assert ex[(8, (0.0, 0.0, 0.0))]["plain_minus_rule_row"] == pytest.approx(3.171, rel=1e-3)   # no multiplier at all
    for x in out["explore"]:
        assert all(abs(x["guards"][k]) <= lim for k, lim in mod.LIMITS.items())
    # two exploratory rows on larger bases, with the rule's multipliers: Omega = 11 passes, Omega = 12 does not
    assert rd.LIMITS == mod.LIMITS
    big = {x["omega"]: x for x in out["larger"]}
    assert sorted(big) == [11, 12] and big[11]["N"] == 728 and big[12]["N"] == 910
    assert big[11]["failed_guards"] == [] and big[12]["failed_guards"] == ["chi_psi", "chi_w_rel"]
    assert big[11]["unit_step"] == pytest.approx(-7.74e-6, rel=1e-2)
    assert big[11]["mean_with_the_row_below"] - means[2] == pytest.approx(1.6e-5, rel=3e-2)   # 0.8e-5 per unit, two units
    assert "unit_step" not in big[12]
