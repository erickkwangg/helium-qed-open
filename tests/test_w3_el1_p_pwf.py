"""W3 run 26: tests of helium/w3/el1_p_pwf.py (P_pwf(k) of helium 2^3P on the three even families: trial rows,
no value of E_L1). The new vector <Phi_n|H_A psi> over a 3P^o basis is tested against SymPy derivatives on
made-up fields (fast) and against the pointwise route of rules A1P and S2P (slow); the S side against rule
A1P's own route on the same quadrature (slow); the stored rows against their own checks."""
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
import el1_p_pwf as mod  # noqa: E402

W3 = ROOT / "helium" / "w3"
ROWS = sorted((W3 / "el1_p_pwf_rows").glob("*.json"))


# ------------------------------------------------------------------------------------------------
# The vector <Phi_n|H_A psi>: closed forms of a primitive's derivatives against SymPy, term by term
# ------------------------------------------------------------------------------------------------
def _sympy_basis_function(a, b, c, al, be):
    """Phi_m = r_1m f(r1, r2, r) - r_2m f(r2, r1, r), m = 0, 1, 2: lambdified value, grad_1, lap_1, lap_2."""
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    r1 = sp.sqrt(sum(u**2 for u in X[:3]))
    r2 = sp.sqrt(sum(u**2 for u in X[3:]))
    r = sp.sqrt(sum((u - v)**2 for u, v in zip(X[:3], X[3:])))
    f = r1**a * r2**b * r**c * sp.exp(-al * r1 - be * r2)
    fs = r1**b * r2**a * r**c * sp.exp(-be * r1 - al * r2)
    out = []
    for m in range(3):
        phi = X[m] * f - X[3 + m] * fs
        out += [phi] + [sp.diff(phi, X[i]) for i in range(3)]
        out += [sum(sp.diff(phi, X[i], 2) for i in range(3)), sum(sp.diff(phi, X[3 + i], 2) for i in range(3))]
    return sp.lambdify(X, out, "numpy")


PRIMS = [(0, 0, 0, sp.Rational(3, 5), 2), (1, 2, 1, sp.Rational(3, 5), 2), (2, 0, 3, sp.Rational(5, 2), sp.Rational(5, 2)),
         (0, 3, 2, 2, sp.Rational(3, 5))]


@pytest.fixture(scope="module")
def made_up():
    rng = np.random.default_rng(26)
    n = 6
    x1, x2 = rng.normal(size=(n, 3)), rng.normal(size=(n, 3)) * 1.7
    fields = {"w": rng.uniform(0.5, 1.5, n), "h0": rng.normal(size=(n, 3)), "lp1": rng.normal(size=(n, 3)),
              "lp2": rng.normal(size=(n, 3)), "Kg": rng.normal(size=(n, 3, 3))}
    vals = []
    for prim in PRIMS:
        got = np.array([np.broadcast_to(v, (n,)) for v in _sympy_basis_function(*prim)(*x1.T, *x2.T)], float)
        vals.append(got.reshape(3, 6, n))                    # [m, (value, d1x, d1y, d1z, lap1, lap2), point]
    arrays = tuple(np.array([float(p[k]) for p in PRIMS]) for k in range(5))
    return x1, x2, fields, vals, arrays


@pytest.mark.parametrize("keep", ["h0", "lp1", "lp2", "Kg", "all"])
def test_ha_vector_sums_equal_sympy_derivatives_term_by_term(made_up, keep):
    """`ha_vector_sums` (closed forms of the primitive's Laplacians and gradient) against the integrand built
    from SymPy's Cartesian derivatives of Phi_n,m, with one of the four point fields of psi kept at a time."""
    x1, x2, fields, vals, arrays = made_up
    f = {k: (v if keep in (k, "all") or k == "w" else np.zeros_like(v)) for k, v in fields.items()}
    got, _, _ = mod.ha_vector_sums(arrays, x1, x2, x1 - x2, f["w"], f["h0"], f["lp1"], f["lp2"], f["Kg"])
    for j, v in enumerate(vals):
        brute = 0.0
        for m in range(3):
            brute += np.sum(f["w"] * (v[m, 0] * f["h0"][:, m] + (v[m, 4] * f["lp2"][:, m] + v[m, 5] * f["lp1"][:, m]) / 8
                                      - sum(v[m, 1 + i] * f["Kg"][:, m, i] for i in range(3))))
        assert brute != 0
        assert got[j] == pytest.approx(brute, rel=1e-11), (keep, PRIMS[j])


def test_psi_point_fields_are_the_integrands_of_el1_a1():
    """With chi = 1 (no derivatives) the "plain" integrand of el1_a1.integrands is h0; with chi = x_1i it is
    x_1i h0 - Kg_i: so `psi_point_fields` forms h0 and Kg as that tested routine does."""
    from el1_a1 import integrands
    rng = np.random.default_rng(3)
    n = 5
    x1, x2 = rng.normal(size=(n, 3)), rng.normal(size=(n, 3))
    psi, grad, hess = rng.normal(size=(n, 3)), rng.normal(size=(n, 3, 6)), rng.normal(size=(n, 3, 6, 6))
    h0, lp1, lp2, Kg = mod.psi_point_fields(psi, grad, hess, x1, x2, x1 - x2, -2.13)
    one, zero6, zero66 = np.ones(n), np.zeros((n, 6)), np.zeros((n, 6, 6))
    for m in range(3):
        plain = integrands(psi[:, m], grad[:, m], hess[:, m], one, zero6, zero66, x1, x2, x1 - x2, -2.13)["plain"]
        assert np.allclose(plain, h0[:, m], rtol=1e-13)
        assert np.allclose(lp1[:, m], np.trace(hess[:, m, :3, :3], axis1=1, axis2=2))
        assert np.allclose(lp2[:, m], np.trace(hess[:, m, 3:, 3:], axis1=1, axis2=2))
        for i in range(3):
            e = np.zeros((n, 6))
            e[:, i] = 1.0
            plain = integrands(psi[:, m], grad[:, m], hess[:, m], x1[:, i], e, zero66, x1, x2, x1 - x2, -2.13)["plain"]
            assert np.allclose(plain, x1[:, i] * h0[:, m] - Kg[:, m, i], rtol=1e-12, atol=1e-13)


# ------------------------------------------------------------------------------------------------
# Reading a row
# ------------------------------------------------------------------------------------------------
def test_kp_and_poles_on_a_made_up_row():
    row = {"s": 2.0, "families": {"S": {"omegas": [-0.05, 3.0], "alpha": [1.0, 2.0], "beta": [0.5, -1.0]},
                                  "D": {"omegas": [7.0], "alpha": [3.0], "beta": [4.0]}}}
    om, r = mod.poles(row)
    assert list(om) == [-0.05, 3.0, 7.0]
    assert np.allclose(r, [2 * 0.5 / 18, 2 * -2.0 / 18, 2 * 12.0 / 6])
    k = 11.0
    want = -k * (r[0] / (k - 0.05) + r[1] / (k + 3.0) + r[2] / (k + 7.0))
    assert mod.kp(row, k)[0] == pytest.approx(want, rel=1e-14)
    assert mod.kp(row, 1e12)[0] == pytest.approx(-np.sum(r), rel=1e-9)       # the closure
    # the principal value of int_0^K k P_pwf dk: per pole K - omega ln|1 + K/omega|, also for the negative omega
    K = 40.0
    want = -sum(ri * (K - oi * math.log(abs(1 + K / oi))) for oi, ri in zip(om, r))
    assert mod.low_integral(row, K) == pytest.approx(want, rel=1e-13)
    # and against a numerical integral away from the pole (the family 'D' alone has none)
    only_d = {"s": 2.0, "families": {"D": row["families"]["D"]}}
    grid = np.linspace(0.0, K, 400001)
    vals = mod.kp(only_d, grid)
    numeric = float(np.sum((vals[1:] + vals[:-1]) / 2) * (grid[1] - grid[0]))
    assert mod.low_integral(only_d, K) == pytest.approx(numeric, rel=1e-8)


# ------------------------------------------------------------------------------------------------
# The stored trial rows (diagnostics; no value of E_L1)
# ------------------------------------------------------------------------------------------------
def test_stored_rows_exist():
    assert len(ROWS) >= 2


@pytest.mark.parametrize("path", ROWS, ids=lambda p: p.stem)
def test_stored_row_passes_its_checks(path):
    row = json.loads(path.read_text())
    assert "TRIAL" in row["label"] and "no value of E_L1" in row["label"]
    side, chk = row["s_side"], row["s_side"]["checks"]
    lim = 1e-9 if row["s_order"] >= 10 else 2e-7
    assert abs(chk["norm_rel"]) < lim and chk["vec_psi"] < 100 * lim
    assert abs(chk["ha_vec_rel"]) < 1e-11 and abs(chk["psi_gA_vec_minus_pointwise"]) < 1e-11
    assert abs(chk["chi_ft_psi"]) < 1e-20
    assert abs(chk["qy_minus_exact"]) < 100 * lim and abs(chk["p2_minus_exact"]) < 100 * lim
    own = row["A1_own_rule_A1P_row"]
    if own is not None and row["s_order"] == 10:             # the same basis and quadrature: an identity
        assert abs(side["A1_HA_side"] - own) < 1e-9
    fams = row["families"]
    assert set(fams) == {"S", "Pe", "D"}
    assert fams["S"]["negative_omegas"] == 1 and fams["Pe"]["negative_omegas"] == 0 and fams["D"]["negative_omegas"] == 0
    assert -0.0425 < fams["S"]["lowest_omega"] < -0.0415       # 2^3S below 2^3P
    for part in fams.values():
        assert part["check1_b_quadrature_error"] < 1e-9 and part["orthonormality"] < 1e-20
        assert len(part["omegas"]) == len(part["alpha"]) == len(part["beta"]) == part["N"]
        assert part["closure"] == pytest.approx(part["closure_chi_ft"] + part["closure_minus_Q_psi"] + part["closure_Q_mean"],
                                                abs=1e-9)
        assert part["closure_quadrature_b"] == pytest.approx(part["closure"], abs=1e-7)
    assert abs(row["trk"] - 2) < 1e-4
    assert row["sum_w"] < side["P2_exact"] and row["sum_w"] > 0.9999 * side["P2_exact"]
    assert row["closure"] == pytest.approx(sum(p["closure"] for p in fams.values()), abs=1e-12)
    assert np.allclose(mod.kp(row, row["kgrid"]), row["k_P_pwf"], rtol=1e-12)
    assert mod.kp(row, 1e13)[0] == pytest.approx(row["closure"], abs=1e-6)
    # families that are not complete lack the weight above their ladder's top: the closure is short of this
    # state's own A_1 by 0.0042 or less with the ladder to 5120 (0.12 on the first small row, ladder to 160)
    assert 0 < row["closure_minus_A1_HA_side"] < (0.2 if float(row["rungs"][-1]) < 1000 else 0.01)


def _row(name):
    return json.loads((W3 / "el1_p_pwf_rows" / f"{name}.json").read_text())


def test_readings_of_run_26():
    """The numbers of NOTES.md section 34: identities, closures and differences of rows (no value of E_L1)."""
    a, b, c, t, d = (_row(n) for n in ("S6_O4", "S6_O5", "S8_O4", "S6_O4_top20480", "S10_O5"))
    # A_1 from the H_A side is rule A1P's A_1 of the same basis (the perturbed function on the other side)
    for row, lim in ((a, 1e-11), (b, 1e-11), (t, 1e-11), (c, 2e-10), (d, 1e-8)):
        assert row["s_order"] == 10 and abs(row["s_side"]["A1_HA_side"] - row["A1_own_rule_A1P_row"]) < lim
    assert a["A1_own_rule_A1P_row"] == pytest.approx(-31.976766080221573, abs=1e-13)
    assert d["A1_own_rule_A1P_row"] == pytest.approx(-31.97754275645096, abs=1e-13)      # rule A1P's value row
    # the closure against that A_1: 1.3 parts in 1e4 with the ladder to 5120, at both states; 2.9 times less
    # with the ladder to 20 480
    for row, lo, hi in ((a, 0.0041, 0.0043), (c, 0.0041, 0.0043), (b, 0.0039, 0.0040), (t, 0.0014, 0.0015)):
        assert lo < row["closure_minus_A1_HA_side"] < hi
    assert a["closure_minus_A1_HA_side"] / t["closure_minus_A1_HA_side"] == pytest.approx(2.93, abs=0.01)
    assert t["rungs"][-1] == "20480" and t["families"]["D"]["highest_omega"] > 15 * a["families"]["D"]["highest_omega"]
    ks = [10, 100, 1000, 1e4, 1e5]
    assert np.max(np.abs(mod.kp(t, ks) - mod.kp(a, ks))) < 1e-5            # the ladder's top does not matter below 1e5
    step_f = mod.kp(b, ks) - mod.kp(a, ks)                                 # the families, Omega_f 4 -> 5
    assert np.all(step_f < 0) and np.max(np.abs(step_f)) < 1.01e-4
    step_s = mod.kp(c, ks) - mod.kp(a, ks)                                 # the state, Omega 6 -> 8
    own = c["s_side"]["A1_HA_side"] - a["s_side"]["A1_HA_side"]
    assert own == pytest.approx(-6.472e-4, abs=1e-7)
    assert np.all(np.abs(step_s - own) < 1.0e-4) and step_s[2] == pytest.approx(-7.08e-4, abs=1e-6)
    # where A_1 comes from: the closed-form part carries nearly all of it
    assert a["closure_minus_Q_psi"] == pytest.approx(-33.3526, abs=1e-4) and a["closure_chi_ft"] == pytest.approx(-0.02396, abs=1e-5)
    fam = a["families"]
    assert fam["Pe"]["closure"] / fam["S"]["closure"] == pytest.approx(2.84, abs=0.01)
    assert fam["D"]["closure"] / fam["S"]["closure"] == pytest.approx(4.84, abs=0.01)
    # the quadrature order of q_N, 8 -> 10: the same row again (built after the repair of s_side's normalization)
    o = _row("S6_O4_o10")
    assert a["order"] == 8 and o["order"] == 10 and o["points"] > 1.9 * a["points"]
    assert np.max(np.abs(mod.kp(o, [1] + ks) - mod.kp(a, [1] + ks))) < 1.5e-10
    assert abs(o["closure"] - a["closure"]) < 1.5e-10
    assert abs(o["s_side"]["A1_HA_side"] - o["A1_own_rule_A1P_row"]) < 1e-11
    assert max(o["families"][f]["check1_b_quadrature_error"] for f in ("S", "Pe", "D")) < 1e-12


def test_stored_table_lists_every_row():
    text = (W3 / "el1_p_pwf_trial.txt").read_text()
    assert "no value of" in text and "no F(K), no fit" in text
    for path in ROWS:
        row = json.loads(path.read_text())
        assert path.stem + ":" in text and "%.6f" % row["closure"] in text
        assert "%.9f" % row["s_side"]["A1_HA_side"] in text
    assert "He+(1s), scaled" in text and "times 0.988707" in text


# ------------------------------------------------------------------------------------------------
# Slow: the vector against the pointwise route, and the S side against rule A1P's own route
# ------------------------------------------------------------------------------------------------
@pytest.mark.slow
def test_s_side_against_the_pointwise_route_and_rule_a1p():
    """On the 2^3P state at Omega = 4 and ea_prime.log_rule(6): (1) the lean vector equals
    `reference_vector` (hessian.cartesian_derivatives of single basis functions with el1_a1.integrands) for
    two functions; (2) A_1 from the H_A side equals el1_p_a1.a1_row_p's A_1, whose perturbed function is on the
    P^2 side: the same number in the same basis on the same points."""
    import ea_prime
    import el1_p_a1
    from hessian import Evaluator2
    from states import solve_state
    st = solve_state("2^3P", 4)
    rule = ea_prime.log_rule(6)[:4]
    mod._W.update(ev=Evaluator2(st.float_coefficients()), arrays=mod.basis_arrays(st.basis), rule=rule, chunk=4000,
                  E0=float(st.energy.mid()))
    hv = mod._s_worker((0, rule[0].size))[0] / (3 * 2 * math.pi**2)
    idx = [7, 69]
    ref = mod.reference_vector(st, idx, order=6)
    assert np.allclose(hv[idx], ref, rtol=1e-12)
    side = mod.s_side(st, order=6)
    chk = side["checks"]
    assert abs(chk["ha_vec_rel"]) < 1e-12 and abs(chk["psi_gA_vec_minus_pointwise"]) < 1e-12
    assert abs(chk["chi_ft_psi"]) < 1e-20
    row = el1_p_a1.a1_row_p(st, 6)
    assert side["A1_HA_side"] == pytest.approx(row["A1"], abs=1e-9)
    assert side["QY_term"] == pytest.approx(row["QY_term"], abs=1e-12)
