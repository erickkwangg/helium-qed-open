"""W3 run 8: tests of helium/w3/el1_d1.py (rule S2: the second-order term S_2 = <H_A G' W> of the large-k
constant D_1 of P_L1, helium 2^3S).

No test looks at a published value. Marked slow (the SymPy check alone takes about a minute).
"""
import json
import pathlib
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w3"))
import el1_a1  # noqa: E402
import el1_d1  # noqa: E402


def test_one_electron_s2():
    """Hydrogen-like 1s, exact: the transformed formula equals the direct <chi_W|H_A psi> = -3 Z^5/2, and
    -2Z S_2 equals the second-order term of D_1 in run 1's form; the three closed-form perturbed functions
    solve their equations."""
    direct, transformed, sec, residuals = el1_d1.one_electron_s2(2)
    assert direct == -48 and transformed == -48 and sec == 192
    assert residuals == (0, 0, 0)


def _state():
    from states import solve_state
    return solve_state("2^3S", 4)


def test_basis_values_and_fields():
    """`basis_values` against the evaluator of psi (sum_n x_n Phi_n = psi at random points), and `fields`
    against el1_a1.integrands (g) and a direct form of W psi."""
    import quadrature as qd
    from hessian import Evaluator2, cartesian_derivatives
    st = _state()
    rng = np.random.default_rng(3)
    r1, r2 = rng.uniform(0.05, 6.0, 300), rng.uniform(0.05, 6.0, 300)
    r = np.abs(r1 - r2) + rng.uniform(0.05, 0.95, 300) * (r1 + r2 - np.abs(r1 - r2))
    psi, grad, hess = (v[:, 0] for v in cartesian_derivatives(Evaluator2(st.float_coefficients()), "S", r1, r2, r))
    x = np.array([float(v.mid()) for v in st.x])
    assert el1_d1.basis_values(st.basis, r1, r2, r) @ x == pytest.approx(psi, rel=1e-9, abs=1e-13)
    x1, x2, xr = qd.frame(r1, r2, r)
    Wpsi, g = el1_d1.fields(psi, grad, x1, x2)
    ref = el1_a1.integrands(psi, grad, hess, psi, grad, hess, x1, x2, xr, float(st.energy.mid()))
    assert psi * g == pytest.approx(ref["psi_g"], rel=1e-12, abs=1e-14)
    direct = (np.einsum("ni,ni->n", x1, grad[:, :3]) / r1**3 + np.einsum("ni,ni->n", x2, grad[:, 3:]) / r2**3)
    assert Wpsi == pytest.approx(direct, rel=1e-12, abs=1e-14)


def test_small_row_against_r3():
    """One small row (Omega = 4, order 6, not a row of the rule): the integrals over psi equal R3's stored row
    of the same basis and quadrature rule (helium/w2/ea_prime_23S.json, written by other code: Q_f =
    <psi|(Q - <Q>)|H_A psi>, Q_g = <psi|(Q - <Q>)|g>, <Q>, <H_A>; R3 divides by the exact norm, this row by
    the quadrature norm), and the vectors agree with the pointwise sums."""
    st = _state()
    row = el1_d1.s2_row(st, 6)
    r3 = [r for r in json.loads((ROOT / "helium" / "w2" / "ea_prime_23S.json").read_text())["rows"]
          if r["omega"] == 4 and r["quadrature_n"] == 6 and r.get("rule") == "log"][0]
    r3 = {key: float(r3[key]) for key in ("Q_mean", "H_A_prime", "Q_f", "Q_g")}       # stored as strings
    k = 1 + row["norm_rel"]                                   # quadrature norm / exact norm
    assert row["QL_mean"] * k == pytest.approx(r3["Q_mean"], rel=1e-10)
    assert row["H_A_mean"] * k == pytest.approx(r3["H_A_prime"], rel=1e-10)
    assert (row["qf"] - row["H_A_mean"] * k * row["QL_mean"]) * k == pytest.approx(r3["Q_f"], rel=1e-10)
    assert (row["qg"] - row["psi_g"] * k * row["QL_mean"]) * k == pytest.approx(r3["Q_g"], rel=1e-10)
    assert abs(row["chi_w_rel"]) < 1e-10 and abs(row["vec_psi"]) < 1e-4
    assert -52 < row["S2"] < -49                              # one electron at Z = 2: -48; the 2s electron adds
    assert "norm_rel" in el1_d1.s2_guards(row)                # order 6 is too low for the rule's guards


def _row(omega, order, s2, block=20000, **bad):
    row = {"omega": omega, "order": order, "block": block, "S2": s2, "norm_rel": 1e-12, "chi_psi": 1e-12,
           "psi_g": 1e-11, "vec_psi": 1e-11, "chi_w_rel": 1e-14}
    row.update(bad)
    return row


def test_rule_logic():
    rows = [_row(6, 10, -50.76), _row(8, 10, -50.7601), _row(10, 10, -50.76012), _row(10, 8, -50.760121),
            _row(10, 10, -50.760123, block=7000)]
    out = el1_d1.apply_rule_s2(rows)
    assert out["value"] == -50.76012
    assert out["u"] == pytest.approx(2 * 2e-5 + 1e-6 + 3e-6, rel=1e-6)
    assert out["minus_2Z_S2"] == pytest.approx(4 * 50.76012)
    assert el1_d1.apply_rule_s2(rows[:-1])["value"] is None
    assert el1_d1.apply_rule_s2(rows[1:])["value"] is None
    broken = [dict(r, vec_psi=1e-6) if r["omega"] == 8 else r for r in rows]
    assert el1_d1.apply_rule_s2(broken)["why"]["failed guards"] == {"(8, 10, 20000)": ["vec_psi"]}


def test_rule_b_logic():
    """Rule S2b: the order-12 row is the value, the order-8 row is not used, rule S2's limits apply to the rows
    it uses."""
    rows = [_row(6, 10, -50.76), _row(8, 10, -50.7601), _row(10, 10, -50.76012), _row(10, 8, -50.7602, vec_psi=4e-7),
            _row(10, 10, -50.760123, block=7000)]
    assert el1_d1.apply_rule_s2(rows)["value"] is None
    assert el1_d1.apply_rule_s2b(rows)["why"]["missing rows"] == [(10, 12)]
    out = el1_d1.apply_rule_s2b(rows + [_row(10, 12, -50.7601205)])
    assert out["value"] == -50.7601205
    assert out["u"] == pytest.approx(2 * 2e-5 + 5e-7 + 3e-6, rel=1e-6)
    bad = el1_d1.apply_rule_s2b(rows + [_row(10, 12, -50.7601205, vec_psi=2e-7)])
    assert bad["value"] is None and bad["why"]["failed guards"] == {"(10, 12, 20000)": ["vec_psi"]}


def test_d1_first_order_one_electron_limit():
    """The reading of YPP18's first-order terms of D_1 in el1_d1.d1_first_order_per_electron: with the exact
    values of a hydrogen-like 1s state (SymPy; the two-electron operators set to zero, <p delta p> = 0 as in
    run 1, one electron) and S_2 = -3 Z^5/2 (test_one_electron_s2), d1_assemble is run 1's exact D_1 of
    hydrogen_el.py. Tests the terms with Q1, Q11, Q22, Q53, Q56 and E only; no helium value is formed."""
    import sympy as sp
    import hydrogen_el as hel

    r = sp.symbols("r", positive=True)
    for Z in (1, 2, 3):
        Zs = sp.Integer(Z)
        dens = Zs**3 * sp.exp(-2 * Zs * r) / sp.pi                     # psi^2
        f = 4 * sp.pi * dens                                           # <g> = int f g r^2 dr
        q = dict.fromkeys(el1_d1.D1_INPUTS, sp.Integer(0))
        q["Q1"] = 4 * sp.pi * dens.subs(r, 0)
        q["Q53"] = sp.integrate(f * r, (r, 0, sp.oo))
        q["Q11"] = sp.integrate(f, (r, 0, sp.oo))
        q["Q56"] = sp.EulerGamma * f.subs(r, 0) - sp.integrate(sp.diff(f, r) * sp.log(r), (r, 0, sp.oo))
        q["Q22"] = sp.integrate(4 * sp.pi * Zs**2 * dens, (r, 0, sp.oo))    # <p (1/r^2) p>
        e4 = -Zs**4 / 8                                                # -<p^4>/8 + pi Z <delta>/2 of 1s
        assert sp.simplify(e4 - hel.derive()["E4"].subs(hel._Z, Zs)) == 0
        got = el1_d1.d1_assemble(-Zs**2 / 2, Zs, q, sp.log(2), e4, -3 * Zs**5 / 2, electrons=1)
        want = hel.constants(Z)[1]["D"]
        assert sp.simplify(sp.expand_log(got - want, force=True)) == 0


def test_rule_d1_stored_outcome():
    """Rule D1's stored outcome (el1_d1_23S.json) is what helium_d1 gives from the stored inputs; its parts add up
    to the value; u is the sum of its budget; the S_2 term of the budget is 2 Z u(S_2). No published value."""
    stored = json.loads((pathlib.Path(el1_d1.__file__).resolve().parent / "el1_d1_23S.json").read_text())["rule"]
    again = el1_d1.helium_d1()
    assert again["guards_pass"] and stored["guards_pass"]
    assert again["value"] == pytest.approx(stored["value"], rel=1e-13)
    assert again["u"] == pytest.approx(stored["u"], rel=1e-9)
    assert sum(stored["parts"].values()) == pytest.approx(stored["value"], rel=1e-13)
    assert sum(stored["budget"].values()) == pytest.approx(stored["u"], rel=1e-12)
    assert stored["budget"]["S2"] == pytest.approx(4 * stored["inputs"]["S2"]["u"], rel=1e-6)
    assert set(stored["inputs"]) == set(el1_d1.D1_INPUTS) | {"E", "E4", "S2"}


def test_rule_c_logic():
    """Rule S2c (run 9): the row at Omega = 12, order 12 is the value; u = twice its change from Omega = 10 at
    order 12, plus the order step and the block step at Omega = 10; rule S2's limits on every row it uses; rule
    S2b is unchanged by the new row."""
    rows = [_row(6, 10, -50.76), _row(8, 10, -50.7601), _row(10, 10, -50.76012), _row(10, 8, -50.7602, vec_psi=4e-7),
            _row(10, 10, -50.760123, block=7000), _row(10, 12, -50.7601205)]
    assert el1_d1.apply_rule_s2c(rows)["why"]["missing rows"] == [(12, 12)]
    out = el1_d1.apply_rule_s2c(rows + [_row(12, 12, -50.7601225)])
    assert out["value"] == -50.7601225
    assert out["u"] == pytest.approx(2 * 2e-6 + 5e-7 + 3e-6, rel=1e-6)
    assert out["minus_2Z_S2"] == pytest.approx(4 * 50.7601225)
    assert el1_d1.apply_rule_s2b(rows + [_row(12, 12, -50.7601225)])["value"] == -50.7601205
    bad = el1_d1.apply_rule_s2c(rows + [_row(12, 12, -50.7601225, chi_psi=2e-7)])
    assert bad["value"] is None and bad["why"]["failed guards"] == {"(12, 12, 20000)": ["chi_psi"]}


def test_rule_d_logic():
    """Rule S2d (run 9): the row at Omega = 11, order 12 is the value; its rounding term is the change with the
    other block size at Omega = 11; the failed row at Omega = 12 is not used; rule S2's limits on every row it
    uses; rules S2b and S2c are unchanged by the new rows."""
    rows = [_row(6, 10, -50.76), _row(8, 10, -50.7601), _row(10, 10, -50.76012), _row(10, 8, -50.7602, vec_psi=4e-7),
            _row(10, 10, -50.760123, block=7000), _row(10, 12, -50.7601205), _row(12, 12, -50.76, chi_psi=6e-7)]
    assert el1_d1.apply_rule_s2c(rows)["value"] is None
    assert el1_d1.apply_rule_s2d(rows)["why"]["missing rows"] == [(11, 12), "(11, 12) with blocks of 7000"]
    new = [_row(11, 12, -50.7601225), _row(11, 12, -50.7601229, block=7000)]
    out = el1_d1.apply_rule_s2d(rows + new)
    assert out["value"] == -50.7601225
    assert out["u"] == pytest.approx(2 * 2e-6 + 5e-7 + 4e-7, rel=1e-6)
    assert el1_d1.apply_rule_s2b(rows + new)["value"] == -50.7601205
    bad = el1_d1.apply_rule_s2d(rows + [new[0], dict(new[1], chi_w_rel=2e-6)])
    assert bad["value"] is None and bad["why"]["failed guards"] == {"(11, 12, 7000)": ["chi_w_rel"]}
