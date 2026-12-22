"""W3 run 8: tests of helium/w3/el1_a1.py (rule A1 for the large-k constant A_1 of P_L1, helium 2^3S).

No test looks at a published value. Marked slow: the SymPy checks and the small helium row take about a minute.
"""
import math
import pathlib
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w3"))
import el1_a1  # noqa: E402


def test_one_electron_limit():
    """The formulas of rule A1 on the hydrogen-like 1s state: both routes give the exact A_1 = -2 Z^4 (run 1,
    P-133), and the closed form of chi solves its equation."""
    plain, transformed, residual = el1_a1.one_electron_a1(2)
    assert plain == -32 and transformed == -32 and residual == 0


def test_integrands_against_sympy():
    """Every integrand typed in `integrands`, against SymPy on two smooth functions of the six coordinates that
    are not eigenfunctions of anything: H_A psi with its two integrations by parts undone term by term, g =
    (H - E)(Q_L psi) - Q_L (H - E) psi, and the gradient forms of <Q psi|P^2 psi>."""
    import sympy as sp
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    c1, c2 = X[:3], X[3:]
    r1, r2 = sp.sqrt(sum(s**2 for s in c1)), sp.sqrt(sum(s**2 for s in c2))
    r = sp.sqrt(sum((a - b)**2 for a, b in zip(c1, c2)))
    Zs, E = sp.Integer(2), sp.Rational(-11, 5)
    psi = (r1 - r2) * sp.exp(-sp.Rational(3, 2) * r1 - sp.Rational(4, 5) * r2) * (1 + r / 3) + sp.exp(-2 * (r1 + r2)) * (r1**2 - r2**2)
    chi = sp.exp(-r1 - sp.Rational(6, 5) * r2) * (r1 * r + sp.Rational(1, 2) * r2 + c1[0] * c2[0] / 4 + c1[2] * c2[2] / 4 + c1[1] * c2[1] / 4)
    V = -Zs / r1 - Zs / r2 + 1 / r
    lap = lambda f, c: sum(sp.diff(f, s, 2) for s in c)                        # noqa: E731
    grad = lambda f, c: [sp.diff(f, s) for s in c]                             # noqa: E731
    dot = lambda a, b: sum(p * q for p, q in zip(a, b))                        # noqa: E731
    rv = [a - b for a, b in zip(c1, c2)]
    g1p, g2p, g1c = grad(psi, c1), grad(psi, c2), grad(chi, c1)
    h0 = (-sp.Rational(1, 2) * (E - V)**2 * psi - Zs / 4 * (dot(c1, g1p) / r1**3 + dot(c2, g2p) / r2**3))
    oo = -sp.Rational(1, 2) * sum(g1c[i] * ((1 if i == j else 0) / r + rv[i] * rv[j] / r**3) * g2p[j]
                                  for i in range(3) for j in range(3))
    plain = chi * h0 + sp.Rational(1, 8) * (lap(chi, c1) * lap(psi, c2) + lap(chi, c2) * lap(psi, c1)) + oo
    QL = Zs**2 / 2 * (sp.log(r1) + sp.log(r2))
    QY = -sp.Rational(1, 4) * (Zs / r1 + Zs / r2 - 2 / r)
    H = lambda f: -(lap(f, c1) + lap(f, c2)) / 2 + V * f                       # noqa: E731
    g = H(QL * psi) - QL * H(psi)
    D = lambda f: [sp.diff(f, a) + sp.diff(f, b) for a, b in zip(c1, c2)]      # noqa: E731
    want = {"norm": psi**2, "chi_psi": chi * psi, "plain": plain, "chi_g": chi * g, "psi_g": psi * g,
            "chi_p2": dot(D(chi), D(psi)), "p2": dot(D(psi), D(psi)), "ql": QL * psi**2,
            "ql_p2": dot(D(QL * psi), D(psi)), "qy": QY * psi**2, "qy_p2": dot(D(QY * psi), D(psi))}
    f_psi = sp.lambdify(X, [psi, sp.Matrix([sp.diff(psi, s) for s in X]), sp.hessian(psi, X)], "numpy")
    f_chi = sp.lambdify(X, [chi, sp.Matrix([sp.diff(chi, s) for s in X]), sp.hessian(chi, X)], "numpy")
    f_want = {k: sp.lambdify(X, v, "numpy") for k, v in want.items()}
    rng = np.random.default_rng(8)
    pts = rng.uniform(-1.5, 1.5, size=(6, 6))
    for p in pts:
        a, ga, ha = f_psi(*p)
        b, gb, hb = f_chi(*p)
        got = el1_a1.integrands(np.array([a]), np.array(ga, dtype=float).reshape(1, 6), np.array(ha, dtype=float)[None],
                                np.array([b]), np.array(gb, dtype=float).reshape(1, 6), np.array(hb, dtype=float)[None],
                                p[None, :3], p[None, 3:], (p[:3] - p[3:])[None], float(E))
        for k, f in f_want.items():
            ref = float(f(*p))
            assert got[k][0] == pytest.approx(ref, rel=1e-9, abs=1e-11), k


def _row(omega, order, a1, plain, **bad):
    row = {"omega": omega, "order": order, "rule": "log", "A1": a1, "A1_plain": plain, "delta2E": -9.0,
           "norm_rel": 1e-12, "chi_psi": 1e-12, "chi_p2_rel": 1e-9, "qy_minus_exact": 1e-10, "psi_g": 1e-11,
           "p2_minus_exact": 1e-10}
    row.update(bad)
    return row


def test_rule_logic():
    """Rule A1 on synthetic rows: the value's row, u = twice the last basis step plus the order step, and no
    value when a row is missing, a guard fails or the two routes do not come together."""
    vals = {6: -33.98, 8: -33.988, 10: -33.9889, 12: -33.98899, 14: -33.989}
    rows = [_row(om, 10, v, v - 10.0**(-om / 2)) for om, v in vals.items()] + [_row(14, 8, -33.9890004, -33.99)]
    out = el1_a1.apply_rule_a1(rows)
    assert out["value"] == -33.989
    assert out["u"] == pytest.approx(2 * 1e-5 + 4e-7, rel=1e-6)
    assert el1_a1.apply_rule_a1(rows[:-1])["value"] is None
    assert el1_a1.apply_rule_a1(rows[1:])["value"] is None
    broken = [dict(r, norm_rel=2e-8) if (r["omega"], r["order"]) == (12, 10) else r for r in rows]
    assert el1_a1.apply_rule_a1(broken)["why"]["failed guards"] == {"(12, 10)": ["norm_rel"]}
    apart = [dict(r, A1_plain=r["A1"] - 1.0) if (r["omega"], r["order"]) == (14, 10) else r for r in rows]
    assert "routes" in el1_a1.apply_rule_a1(apart)["why"]["failed guards"]
    sym = [dict(r, rule="symmetric") if r["omega"] == 8 else r for r in rows]
    assert el1_a1.apply_rule_a1(sym)["why"]["missing rows"] == [(8, 10)]


def test_small_helium_row():
    """One small row (Omega = 4, order 8): the quadrature agrees with the exact matrices (norm, <P^2>, <Q_Y>,
    <chi|P^2 psi>), chi is orthogonal to psi, and the two routes are close. Not a row of the rule; no value."""
    sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
    from states import solve_state
    st = solve_state("2^3S", 4)
    row = el1_a1.a1_row(st, 8)
    assert row["N"] == 48 and row["ortho_arb"] < 1e-20
    assert abs(row["norm_rel"]) < 1e-7 and abs(row["p2_minus_exact"]) < 1e-6 and abs(row["qy_minus_exact"]) < 1e-6
    assert abs(row["chi_p2_rel"]) < 1e-5 and abs(row["chi_psi"]) < 1e-6 and abs(row["psi_g"]) < 1e-6
    assert abs(row["A1"] - row["A1_plain"]) < 0.02
    assert row["delta2E"] < 0 and math.isfinite(row["A1"])
    assert el1_a1.guards(dict(row, norm_rel=1.0)) == sorted(set(el1_a1.guards(row)) | {"norm_rel"})


def test_b1_c1():
    """B_1 and C_1 against B_3 and C_3 of rule D3 (the same Q1): B_1 = B_3/8, C_1 = -C_3/8."""
    import json
    d3 = json.loads((ROOT / "helium" / "w3" / "el3_d3_23S.json").read_text())
    bc = el1_a1.b1_c1()
    assert bc["B1"]["value"] == pytest.approx(d3["B3"]["value"] / 8, rel=1e-14)
    assert bc["C1"]["value"] == pytest.approx(-d3["C3"]["value"] / 8, rel=1e-14)


def test_against_r3_vectors():
    """The pointwise sums of a row against R3's vectors on the same basis and the same quadrature rule (an
    independent code for the same integrals: `ea_prime.vectors_regularized` evaluates every basis function at
    the points, this script evaluates chi): <chi|H_A psi> = b.c/s and <chi|g> = gv.c/s, and <Q_L>. Added after
    the comparison of A_1; Omega = 4 at order 6, not a row of the rule."""
    for p in ("wavefunctions", "w2", "checks/h5"):
        sys.path.insert(0, str(ROOT / "helium" / p))
    import ea_prime
    from states import solve_state
    st = solve_state("2^3S", 4)
    prep = el1_a1.prepare(st)
    row = el1_a1.a1_row(st, 6, prep=prep)
    b, gv, sums = ea_prime.vectors_regularized(st, st.energy, n=6, rule="log")
    c, s = prep["c"], prep["s"]
    # the vectors are normalized like the matrices (s = x^T S x); the row divides by the quadrature norm instead
    ratio = 1 + row["norm_rel"]
    assert float(b @ c) / s / ratio == pytest.approx(row["HA_G_P2_plain"], rel=1e-9)
    assert float(gv @ c) / s / ratio == pytest.approx(row["HA_G_P2_plain"] - row["smooth_part"], rel=1e-9)
    assert sums["q"] / sums["norm"] == pytest.approx(row["QL_mean"], rel=1e-11)
