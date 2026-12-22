"""W3 run 24: tests of helium/w3/el1_p_a1.py (the form of the large-k constant A_1 of P_L1 for a P state, its
exact one-electron tests, and the pointwise pieces for helium 2^3P). No test looks at a published value, and no
test forms an A_1 of helium: the one helium row here (slow) is read through `smoke_view`, which shows guard
quantities and differences between routes only."""
import math
import pathlib
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
for p in ("wavefunctions", "w2", "checks/h5", "w3"):
    sys.path.insert(0, str(ROOT / "helium" / p))
import el1_p_a1 as mod  # noqa: E402


# ------------------------------------------------------------------------------------------------
# Exact, one electron
# ------------------------------------------------------------------------------------------------
def test_radial_integral_against_numerical_quadrature():
    """The exact integrator against mpmath's quadrature at 30 digits (sympy.integrate takes minutes on the
    logarithm), and against the elementary m!/a^(m+1)."""
    import mpmath
    r = mod._r
    assert mod.radial_integral(r**3 * sp.exp(-3 * r), 3) == sp.Rational(120, 3**6)
    mpmath.mp.dps = 30
    for expr, a in ((sp.log(r) * r * sp.exp(-r / 2) / r**2, sp.Rational(1, 2)),
                    ((2 - r + 5 * r**2 * sp.log(r)) * sp.exp(-2 * r), 2), (sp.log(r) * sp.exp(-r) / r**2, 1)):
        f = sp.lambdify(r, expr * r**2, "mpmath")
        direct = mpmath.quad(f, [0, 0.5, 1, 2, 5, 10, 20, 50, mpmath.inf])
        assert abs(mpmath.mpf(sp.N(mod.radial_integral(expr, a), 30)) - direct) < mpmath.mpf(10)**-20
    with pytest.raises(ValueError):
        mod.radial_integral(sp.exp(-r) / r**3, 1)                  # not integrable with the weight r^2
    with pytest.raises(ValueError):
        mod.radial_integral(sp.exp(-r) * sp.exp(-r**2), 1)         # not of the form the routine knows


@pytest.mark.parametrize("l", [0, 1, 2])
def test_one_electron_routes_agree_and_chi_solves_its_equation(l):
    """1s, 2p, 3d: the plain and the transformed route (with q_l) give the same A_1 exactly; chi's closed form
    has residual 0 and is orthogonal to psi; the values are -2 Z^4, -7 Z^4/48, -Z^4/45."""
    exact = {0: lambda Z: -2 * Z**4, 1: lambda Z: -sp.Rational(7, 48) * Z**4, 2: lambda Z: -sp.Rational(1, 45) * Z**4}[l]
    for charge in (1, 2):
        res = mod.one_electron(charge, l)
        assert res["residual"] == 0 and res["chi_psi"] == 0
        assert res["plain"] == res["transformed"] == exact(sp.Integer(charge))
        assert res["p2"] == sp.Integer(charge)**2 / (l + 1)**2      # <p^2> = -2E for a Coulomb state
        # H_A psi has the terms below psi/r; with g = (H - E)(q_l psi) taken off, none is left, and no logarithm
        terms, log = res["singular_HA"]
        assert not log and set(terms) == ({-2} if l == 0 else {-3, -2})
        if l:
            assert terms[-3] == -sp.Integer(charge) * l / 4
        assert res["singular_rest"] == ({}, False)


def test_wrong_multiplier_leaves_a_singular_term():
    """The test above can fail: with the s-wave multiplier on a p wave (no 1/r term, Z^2/2 for Z^2/3) the
    remainder keeps its psi/r^3 term, although both routes still agree (they are equal for any multiplier)."""
    orig = mod.multiplier
    try:
        mod.multiplier = lambda charge, l: orig(charge, 0)
        res = mod.one_electron(2, 1)
    finally:
        mod.multiplier = orig
    assert res["plain"] == res["transformed"] == -sp.Rational(7, 3)
    assert res["singular_rest"][0].get(-3) == -sp.Rational(1, 2)


@pytest.mark.parametrize("l,e4,a1", [(1, -sp.Rational(7, 384), -sp.Rational(7, 48)), (2, -sp.Rational(1, 360), -sp.Rational(1, 45))])
def test_closed_form_from_the_scaling_with_Z(l, e4, a1):
    """A_1 = 2 Z dE4/dZ for l >= 1, an independent route: E4 = -<p^4>/8 is the known m alpha^4 energy of the
    nodeless state, -(Z^4/(2 n^3)) (1/(l + 1/2) - 3/(4n)) with n = l + 1."""
    E4, A1, Z = mod.closed_form(l)
    n = l + 1
    assert sp.simplify(E4 - e4 * Z**4) == 0 and sp.simplify(A1 - a1 * Z**4) == 0
    assert sp.simplify(E4 + Z**4 / (2 * n**3) * (1 / (l + sp.Rational(1, 2)) - sp.Rational(3, 4 * n))) == 0
    for charge in (1, 2):
        assert mod.one_electron(charge, l)["plain"] == a1 * charge**4
    with pytest.raises(ValueError):
        mod.closed_form(0)


@pytest.mark.parametrize("l", [0, 1, 2, 3])
def test_partial_wave_coefficients(l):
    """The two lowest powers of H_A psi_l at a nucleus, -(Z l/4) r^(l-3) - (Z^2/4) r^(l-2), are those of
    (H - E)(q_l psi_l), with the logarithm's coefficient Z^2/(2l+1) (Z^2/2 for l = 0)."""
    Z = sp.symbols("Z", positive=True)
    ha, g = mod.partial_wave(l)
    assert sp.simplify(ha[0] + Z * l / 4) == 0 and sp.simplify(ha[1] + Z**2 / 4) == 0
    assert sp.simplify(g[0] - ha[0]) == 0 and sp.simplify(g[1] - ha[1]) == 0


@pytest.mark.parametrize("l", [0, 1, 2, 3])
def test_partial_wave_coefficients_of_w(l):
    """For S_2: W psi_l starts with l r^(l-3) - Z r^(l-2), and (H - E)(q^W_l psi_l) with q^W_0 = 2Z ln r and
    q^W_l = 1/r (l >= 1, no logarithm) has the same two terms."""
    Z = sp.symbols("Z", positive=True)
    w, g = mod.partial_wave_w(l)
    assert sp.simplify(w[0] - l) == 0 and sp.simplify(w[1] + Z) == 0
    assert sp.simplify(g[0] - w[0]) == 0 and sp.simplify(g[1] - w[1]) == 0
    assert mod.multiplier_w(2, l) == (4 * sp.log(mod._r) if l == 0 else 1 / mod._r)


@pytest.mark.parametrize("l", [1, 2, 3])
def test_w_is_a_commutator_on_a_function_that_vanishes_at_the_nucleus(l):
    """[H, 1/r] = W + 2 pi delta: on the nodeless eigenfunctions with l >= 1, W psi = (H - E)(psi/r) for every r."""
    for charge in (1, 2):
        assert mod.w_identity(charge, l) == 0
    with pytest.raises(ValueError):
        mod.w_identity(2, 0)


@pytest.mark.parametrize("l,coef", [(1, sp.Rational(5, 384)), (2, sp.Rational(1, 2916))])
def test_one_electron_s2_by_two_routes(l, coef):
    """S_2 = <H_A G' W> of 2p and 3d, exact: the perturbed function on the W side, -(1/r - <1/r>) psi, and the one
    on the H_A side, (al/r + be ln r + ga r + de) psi with al = Z/4 and be = -Z^2/(2l+1), give the same number,
    5 Z^5/384 and Z^5/2916; <H_A> is the m alpha^4 energy and <W> is zero."""
    for charge in (1, 2):
        res = mod.one_electron_s2(charge, l)
        Zc = sp.Integer(charge)
        assert res["S2_W_side"] == res["S2_HA_side"] == coef * Zc**5
        assert res["residual_W"] == 0 and res["residual_HA"] == 0 and res["W_mean"] == 0
        assert res["phi_A"]["al"] == Zc / 4 and res["phi_A"]["be"] == -Zc**2 / (2 * l + 1)
        e4, _, Z = mod.closed_form(l)
        assert res["HA_mean"] == e4.subs(Z, charge)
    with pytest.raises(ValueError):
        mod.one_electron_s2(2, 0)


# ------------------------------------------------------------------------------------------------
# Helium: the typed pieces against SymPy, pointwise (no quadrature, no state)
# ------------------------------------------------------------------------------------------------
def _symbolic_case():
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    c1, c2 = X[:3], X[3:]
    r1, r2 = sp.sqrt(sum(s**2 for s in c1)), sp.sqrt(sum(s**2 for s in c2))
    r = sp.sqrt(sum((a - b)**2 for a, b in zip(c1, c2)))
    F = sp.exp(-sp.Rational(3, 2) * r1 - sp.Rational(4, 5) * r2) * (1 + r / 3 + r1 * r2 / 5)
    G = sp.exp(-sp.Rational(4, 5) * r1 - sp.Rational(3, 2) * r2) * (1 + r / 3 + r1 * r2 / 5) + r**2 * sp.exp(-r1 - r2) / 7
    A, B = c1[2] * F, -c2[2] * G                       # the z components of two parts that are no eigenfunctions
    chi = sp.exp(-r1 - sp.Rational(6, 5) * r2) * (c1[2] * (1 + r) - c2[2] * r1 / 2)
    return X, c1, c2, r1, r2, r, A, B, chi


def test_part_terms_against_sympy():
    """g = (H - E)(Q psi) with the multiplier by part, <Q psi|psi>, the gradient form of <Q psi|P^2 psi> and
    (H - E) chi, as typed in `part_terms`, against SymPy at random points."""
    X, c1, c2, r1, r2, r, A, B, chi = _symbolic_case()
    Zs, E = sp.Integer(2), sp.Rational(-11, 5)
    V = -Zs / r1 - Zs / r2 + 1 / r
    lap6 = lambda f: sum(sp.diff(f, s, 2) for s in X)                          # noqa: E731
    q0 = lambda t: Zs**2 / 2 * sp.log(t)                                       # noqa: E731
    q1 = lambda t: Zs**2 / 3 * sp.log(t) - Zs / (4 * t)                        # noqa: E731
    Qpsi = (q1(r1) + q0(r2)) * A + (q0(r1) + q1(r2)) * B
    psi = A + B
    hE = lambda f: -lap6(f) / 2 + (V - E) * f                                  # noqa: E731
    D = lambda f: [sp.diff(f, a) + sp.diff(f, b) for a, b in zip(c1, c2)]      # noqa: E731
    want = {"chi_gq": chi * hE(Qpsi), "psi_gq": psi * hE(Qpsi), "q": Qpsi * psi,
            "q_p2": sum(a * b for a, b in zip(D(Qpsi), D(psi))), "hchi_q": hE(chi) * Qpsi}
    grad = lambda f: [sp.diff(f, s) for s in X]                                # noqa: E731
    hess = lambda f: [[sp.diff(f, s, t) for t in X] for s in X]                # noqa: E731
    fn = sp.lambdify(X, [A, grad(A), hess(A), B, grad(B), hess(B), chi, grad(chi), hess(chi), [want[k] for k in sorted(want)]], "numpy")
    rng = np.random.default_rng(24)
    for _ in range(6):
        pt = rng.uniform(-1.5, 1.5, 6)
        a, ga, ha, b, gb, hb, ch, gc, hc, ref = fn(*pt)
        arr = lambda v, shape: np.asarray(v, float).reshape(shape)             # noqa: E731
        x1, x2 = pt[None, :3], pt[None, 3:]
        got = mod.part_terms(arr(a, (1,)), arr(ga, (1, 6)), arr(ha, (1, 6, 6)), arr(b, (1,)), arr(gb, (1, 6)), arr(hb, (1, 6, 6)),
                             arr(ch, (1,)), arr(gc, (1, 6)), arr(hc, (1, 6, 6)), x1, x2, x1 - x2, float(E), charge=2)
        for k, v in zip(sorted(want), ref):
            assert got[k][0] == pytest.approx(float(v), rel=1e-10, abs=1e-12), k


def test_parts_sum_to_the_p_function():
    """A + B of `parts_derivatives` is hessian.cartesian_derivatives(ev, "P"): values, gradients, Hessians; and
    each part is a coordinate times a scalar (A_m/x_1m is the same for the two components that are not zero)."""
    from fractions import Fraction

    from hessian import Evaluator2, cartesian_derivatives
    ev = Evaluator2({(Fraction(3, 2), Fraction(3, 5)): {(0, 0, 0): 1.0, (1, 0, 1): -0.3, (0, 2, 0): 0.2, (0, 0, 2): 0.05},
                     (Fraction(5, 2), Fraction(5, 2)): {(0, 1, 0): 0.7, (1, 1, 1): 0.1}})
    rng = np.random.default_rng(7)
    r1, r2 = rng.uniform(0.2, 3.0, 40), rng.uniform(0.2, 3.0, 40)
    r12 = np.abs(r1 - r2) + rng.uniform(0.05, 0.95, 40) * (r1 + r2 - np.abs(r1 - r2))
    (A, gA, hA), (B, gB, hB) = mod.parts_derivatives(ev, r1, r2, r12)
    psi, grad, hess = cartesian_derivatives(ev, "P", r1, r2, r12)
    assert np.allclose(A + B, psi, rtol=1e-13, atol=1e-15) and np.allclose(gA + gB, grad, rtol=1e-13, atol=1e-15)
    assert np.allclose(hA + hB, hess, rtol=1e-12, atol=1e-14)
    assert np.all(A[:, 1] == 0) and np.all(B[:, 1] == 0)           # the frame has y = 0 for both electrons
    assert np.all(A[:, 0] == 0)                                    # and r1 along z
    assert np.max(np.abs(A[:, 2])) > 0.01 and np.max(np.abs(B[:, 0])) > 0.01


# ------------------------------------------------------------------------------------------------
# Helium: one small row, read through smoke_view (guards and differences between routes; no A_1)
# ------------------------------------------------------------------------------------------------
@pytest.mark.slow
def test_smoke_row_of_2_3P():
    from states import solve_state
    row = mod.a1_row_p(solve_state("2^3P", 4), 6)
    view = mod.smoke_view(row)
    assert not any(k.startswith("A1") for k in view) and "QY_term" not in view
    assert view["N"] == 70 and view["points"] == 919656
    # quadrature of order 6 against the exact matrices: a few 1e-6 (order 8 and 10 are in the notes)
    for k in ("norm_rel", "chi_p2_rel", "qy_minus_exact", "p2_minus_exact"):
        assert abs(view[k]) < 1e-5, k
    assert abs(view["chi_psi"]) < 2e-5 and view["ortho_arb"] < 1e-20
    # the typed g against (H - E) chi formed pointwise: equal up to the quadrature at the nuclei
    assert abs(view["g_identity"]) < 1e-3
    # the routes: the plain one is far from the two with a multiplier, which lie close together
    assert 0.01 < abs(view["plain_minus_parts"]) < 0.2 and abs(view["s_minus_parts"]) < 0.01 * abs(view["plain_minus_parts"]) * 5
    assert math.isfinite(row["A1"]) and math.isfinite(row["A1_s"]) and math.isfinite(row["A1_plain"])


# ------------------------------------------------------------------------------------------------
# Rule A1P on made-up rows (no helium number): the arithmetic of the value and u, and every guard
# ------------------------------------------------------------------------------------------------
def _made_up_rows():
    rows = []
    for (omega, order), a1, s, plain in (((6, 10), -3.10, 2e-4, 2e-2), ((8, 10), -3.14, 5e-5, 6e-3),
                                         ((10, 8), -3.14158, 1.1e-5, 2e-3), ((10, 10), -3.14159, 1e-5, 2e-3)):
        row = {"omega": omega, "order": order, "A1": a1, "A1_s": a1 + s, "A1_plain": a1 + plain, "psi_g_parts": 1e-6,
               "delta2E": -9.0, "P2_exact": 4.2}
        row.update({k: 0.1 * v for k, v in mod.LIMITS[order].items()})
        rows.append(row)
    return rows


def test_rule_a1p_value_and_u_on_made_up_rows():
    res = mod.apply_rule_a1p(_made_up_rows())
    assert res["value"] == -3.14159
    assert res["u_basis"] == pytest.approx(2 * 0.00159, rel=1e-9) and res["u_quadrature"] == pytest.approx(1e-5, rel=1e-6)
    assert res["u_routes"] == pytest.approx(1e-5, rel=1e-6) and res["u"] == pytest.approx(2 * 0.00159 + 2e-5, rel=1e-9)
    assert res["steps"]["Omega 8 -> 10 (order 10)"] == pytest.approx(-0.00159, rel=1e-9)
    assert mod.NEED == [(6, 10), (8, 10), (10, 8), (10, 10)] and mod.TOP == 10


def test_rule_a1p_gives_no_value_when_a_row_is_missing_or_a_guard_fails():
    rows = _made_up_rows()
    res = mod.apply_rule_a1p(rows[:-1])
    assert res["value"] is None and res["why"]["missing rows"] == [(10, 10)]
    for key in mod.LIMITS[10]:
        spoiled = _made_up_rows()
        spoiled[1][key] = -2.0 * mod.LIMITS[10][key]              # the row (8, 10), either sign
        res = mod.apply_rule_a1p(spoiled)
        assert res["value"] is None and res["why"]["failed guards"] == {"(8, 10)": [key]}, key
    # the order-8 row has its own, wider limits: what would fail at order 10 passes there, and its limit fails
    wide = _made_up_rows()
    wide[2]["norm_rel"] = 4e-8
    assert mod.apply_rule_a1p(wide)["value"] is not None
    wide[2]["norm_rel"] = 6e-8
    assert mod.apply_rule_a1p(wide)["value"] is None


def test_rule_a1p_gives_no_value_when_the_routes_do_not_come_together():
    for key, where in (("A1_plain", "plain"), ("A1_s", "s")):
        rows = _made_up_rows()
        rows[3][key] = rows[3]["A1"] + 2 * abs(rows[0][key] - rows[0]["A1"])
        res = mod.apply_rule_a1p(rows)
        assert res["value"] is None and where in res["why"]["failed guards"]["routes"]


# ------------------------------------------------------------------------------------------------
# The rule's stored output (applied once after its four rows; pushed; then compared by script)
# ------------------------------------------------------------------------------------------------
def test_stored_output_of_rule_a1p_and_its_comparison():
    import json
    W3 = ROOT / "helium" / "w3"
    out = json.loads((W3 / "el1_a1_23P.json").read_text())
    res = out["rule"]
    assert sorted((r["omega"], r["order"]) for r in out["rows"]) == sorted(mod.NEED)
    assert all(mod.guards(r) == [] for r in out["rows"])
    again = mod.apply_rule_a1p(out["rows"])                         # the stored rule output is the rule on the stored rows
    assert again == res
    assert res["value"] == pytest.approx(-31.977542756, abs=2e-9) and res["u"] == pytest.approx(2.742e-4, rel=1e-3)
    assert res["u"] == pytest.approx(res["u_basis"] + res["u_quadrature"] + res["u_routes"], rel=1e-12)
    assert res["u_basis"] == pytest.approx(2.590e-4, rel=1e-3) and res["u_routes"] == pytest.approx(1.504e-5, rel=1e-3)
    assert res["u_quadrature"] < 3e-7
    # the three routes come together as the basis grows, the plain one slowly
    for key, at10 in (("plain_minus_parts", 1.752e-3), ("s_minus_parts", 1.504e-5)):
        gap = res[key]
        assert gap["6"] > gap["8"] > gap["10"] > 0 and gap["10"] == pytest.approx(at10, rel=1e-3)
    # the state's sizes, and <P^2> = 2 T + 2 <p1.p2> of the exact matrices beside the quadrature
    assert [r["N"] for r in sorted(out["rows"], key=lambda r: (r["omega"], r["order"]))] == [168, 330, 572, 572]
    assert abs(res["guards_at_the_value_row"]["p2_minus_exact"]) < 1e-11
    # the comparison was made by script after the push: the published row agrees under the section 2 rule
    lines = [x for x in (W3 / "compare_el1_p_constants_output.txt").read_text().splitlines() if x.startswith("A_1 (2^3P)")]
    assert len(lines) == 1 and lines[0].split()[-1] == "agree" and "-31.977565646" in lines[0]
    # B_1 and C_1 of 2^3P are B_3/8 and -C_3/8 of rule D3 (the same Q1)
    bc = json.loads((W3 / "el1_b1_c1_23P.json").read_text())
    d3 = json.loads((W3 / "el3_d3_23P.json").read_text())
    assert bc["B1"]["value"] == pytest.approx(d3["B3"]["value"] / 8, rel=1e-14) == pytest.approx(44.743762409, abs=1e-8)
    assert bc["C1"]["value"] == pytest.approx(-d3["C3"]["value"] / 8, rel=1e-14) == pytest.approx(63.277235631, abs=1e-8)


def test_smoke_file_holds_no_a1():
    import json
    smoke = json.loads((ROOT / "helium" / "w3" / "el1_p_a1_smoke.json").read_text())
    assert len(smoke["rows"]) == 4 and all(not any(k.startswith("A1") for k in r) for r in smoke["rows"])
    by = {(r["omega"], r["order"]): r for r in smoke["rows"]}
    # the identity for the typed g falls with the quadrature order; the gaps between routes do not
    g = [abs(by[(4, n)]["g_identity"]) for n in (6, 8, 10)]
    assert g[0] > 50 * g[1] > 50 * 50 * g[2] * 0.9
    assert by[(4, 6)]["plain_minus_parts"] == pytest.approx(by[(4, 10)]["plain_minus_parts"], rel=3e-3)
    assert by[(6, 8)]["s_minus_parts"] < by[(4, 8)]["s_minus_parts"] / 3
