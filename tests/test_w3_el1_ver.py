"""W3 run 10: tests of helium/w3/el1_ver.py, the vertex half P_ver(k) of the response of E_L1.

Nothing here looks at a published number. The helium rows of el1_ver.py are trial rows (estimates,
diagnostics); these tests check the identities, the typed formula and the pointwise sums.
"""
import argparse
import json
import pathlib
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w3"))
import el1_ver  # noqa: E402


def test_identity_pointwise():
    """YPP18's identity H4 = H_B + {H - E, Q_B} - (H - E)^2/2 holds pointwise on a generic function (exact)."""
    assert all(c == 0 for c in el1_ver.check_identity())


def test_identity_is_not_empty():
    """Another factor of the p (1/r1 + 1/r2) p term, or of E in Q_B, fails: the check can fail."""
    import sympy as sp
    assert any(c != 0 for c in el1_ver.check_identity(pfp=sp.Rational(-1, 2)))
    assert any(c != 0 for c in el1_ver.check_identity(qb_constant=0))


def test_identity_weak_one_electron():
    """The nuclear delta of the identity, between two functions with cusps that are eigenfunctions of nothing."""
    assert el1_ver.weak_identity_one_electron() == 0


def test_formula_against_run1_one_electron():
    """The regularized P_ver, typed term by term, gives the unregularized one of run 1's exact Sturmian code
    (hydrogen_el.responses) for the 1s state: every term and sign of the formula used in `assemble`."""
    import flint
    import hydrogen_el as hel
    old = flint.ctx.prec
    flint.ctx.prec = 256
    try:
        for charge, k, tol in ((1, 0.5, 1e-6), (2, 10, 1e-6), (2, 300, 1e-5)):
            ref = float(hel.responses(charge, k, parts=(1,))["ver"].mid())
            assert abs(el1_ver.one_electron_ver(charge, k) / ref - 1) < tol
    finally:
        flint.ctx.prec = old


def test_density_on_the_state():
    """<H_B> of the 2^3S state by the typed density equals R3's E4 (exact matrices), up to the small basis:
    all four parts of the density on a two-electron function. A wrong sign of the orbit-orbit part would
    move it by 3e-3, of any other part by 0.2 or more. Measured at these settings (Omega = 4, order 6): the
    mean is 1.1e-4 from E4 and the quadrature norm 1.3e-6 from the exact one (at Omega = 6 and order 8:
    2.8e-6 and 4e-9); the first limit I typed for the norm, 1e-6, was a guess that this order does not meet."""
    mean, parts, norm = el1_ver.hb_mean_on_state(omega=4, order=6)
    e4 = float(json.loads((ROOT / "helium" / "w2" / "eq_23S.json").read_text())["values"]["E4"])
    assert abs(norm) < 1e-5
    assert abs(mean - e4) < 3e-4
    assert abs(parts["hb_oo"]) > 1e-3 and abs(parts["hb_lap"]) > 0.1


def test_u_sums_on_explicit_fields():
    """`u_sums` on fields typed by hand at two points: one function, components along x and y only."""
    n, K = 2, 1
    val = np.zeros((n, 3, K))
    g1 = np.zeros((n, 3, 3, K))
    g2 = np.zeros((n, 3, 3, K))
    l1 = np.zeros((n, 3, K))
    l2 = np.zeros((n, 3, K))
    val[:, 0, 0] = [2.0, 1.0]
    g1[:, 0, 0, 0] = [3.0, 1.0]            # d/dx1 of component x
    g2[:, 0, 0, 0] = [5.0, 2.0]
    g2[:, 0, 1, 0] = [7.0, 0.0]            # d/dy2 of component x
    l1[:, 0, 0] = [1.5, 2.0]
    l2[:, 0, 0] = [-4.0, 0.5]
    r1, r2, r = np.array([1.0, 2.0]), np.array([2.0, 1.0]), np.array([1.5, 2.5])
    ur = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    w = np.array([0.5, 2.0])
    energy, charge = -2.0, 2.0
    out = el1_ver.u_sums(val, g1, g2, l1, l2, r1, r2, r, ur, w, energy, charge)
    ne = 1 / r1 + 1 / r2
    V = -charge * ne + 1 / r
    assert np.isclose(out["uu"][0], 0.5 * 4 + 2.0 * 1)
    assert np.isclose(out["ne"][0], np.sum(w * ne * np.array([4.0, 1.0])))
    assert np.isclose(out["t_grad"][0], 0.5 * (0.5 * (9 + 25 + 49) + 2.0 * (1 + 4)))
    assert np.isclose(out["t_lap"][0], -0.5 * (0.5 * 2.0 * (1.5 - 4.0) + 2.0 * 1.0 * 2.5))
    assert np.isclose(out["hb_pot"][0], np.sum(-0.5 * w * (energy - V) * (energy - 1 / r) * np.array([4.0, 1.0])))
    assert np.isclose(out["hb_lap"][0], 0.25 * (0.5 * 1.5 * -4.0 + 2.0 * 2.0 * 0.5))
    assert np.isclose(out["hb_pfp"][0], np.sum(-(charge / 4) * w * ne * np.array([9 + 25 + 49, 1 + 4.0])))
    # orbit-orbit: -(1/2) g1_mi (delta_ij + ur_i ur_j)/r g2_mj; point 1: ur = x, 3*5*(1 + 1); point 2: ur = y, 1*2
    assert np.isclose(out["hb_oo"][0], -0.5 * (0.5 * 30.0 / 1.5 + 2.0 * 2.0 / 2.5))


def test_small_row_end_to_end(tmp_path):
    """A small helium row: the pointwise sums against the exact matrices at every k, and the assembly."""
    out = tmp_path / "row.json"
    args = argparse.Namespace(omega_s=4, omega_p=2, rungs=2, extra=0, low=False, bulk44=None, amax=1, cmax=1,
                              order=4, reach=64.0, chunk=600, workers=2, kgrid=[0.1, 1.0, 10.0, 100.0], out=str(out))
    row = el1_ver.build(args)
    assert json.loads(out.read_text())["N_P"] == row["N_P"] == 36
    c = row["checks"]
    assert c["b_quadrature_error"] < 1e-5
    for key in ("uu", "ne", "ee", "T_from_gradients", "T_from_laplacians"):
        assert max(abs(v) for v in c[key]) < 2e-5, key
    # the assembly: the parts add up to P_ver, and the basis's closure of <P^2> lies below the exact value
    total = np.sum([row["parts"][name] for name in row["parts"]], axis=0)
    assert np.allclose(total, row["P_ver"], rtol=1e-12, atol=1e-14)
    assert 0 < row["defect_delta"] < 0.05
    assert all(v < 0 for v in row["k_P_ver"])


def test_stored_trial_rows_pass_their_checks():
    """Every stored trial row: the pointwise sums agree with the exact matrices to 1e-7 at every k."""
    files = sorted((ROOT / "helium" / "w3" / "el1_ver_rows").glob("*.json"))
    assert files
    for f in files:
        row = json.loads(f.read_text())
        assert row["label"].startswith("TRIAL")
        c = row["checks"]
        assert c["b_quadrature_error"] < 1e-7, f.name
        for key in ("uu", "ne", "ee", "T_from_gradients", "T_from_laplacians"):
            assert max(abs(v) for v in c[key]) < 1e-7, (f.name, key)


def test_gl_grid_on_a_rational_function():
    """The k quadrature (one panel in k, then panels in ln k) on a function with the poles of a response."""
    import math
    k, w, last = el1_ver.gl_grid(n=5)
    assert len(k) == last[-1] == 5 * len(el1_ver.EDGES)
    f = k * (1 / (0.04 + k) ** 2 + 3 / (2 + k) ** 2 + 50 / (300 + k) ** 2)
    for j, K in enumerate(el1_ver.EDGES):
        exact = sum(c * (math.log(1 + K / o) + o / (o + K) - 1) for c, o in ((1, 0.04), (3, 2), (50, 300)))
        assert abs(np.sum(w[:last[j]] * f[:last[j]]) / exact - 1) < 1e-7, K


def test_low_integrals_on_a_synthetic_row():
    """`low_integrals` on a row whose k P_ver is one of the closed-form pieces: F_ver is its closed form."""
    k, w, last = el1_ver.gl_grid(n=5)
    om, be = np.array([0.05, 0.7, 9.0, 400.0]), np.array([0.3, -1.0, 0.5, 0.2])
    kp = k * np.sum((be[None, :] * om[None, :] / (om[None, :] + k[:, None]))**2, axis=1)
    row = {"k": list(k), "k_P_ver": list(kp), "omegas": list(om), "beta": list(be),
           "gl": {"edges": el1_ver.EDGES, "n": 5, "weights": list(w), "last": last}}
    out = el1_ver.low_integrals(row)
    K = el1_ver.EDGES[-1]
    closed = float(np.sum(be**2 * om**2 * (np.log1p(K / om) + om / (om + K) - 1)))
    assert abs(out["F_ver"][-1] / closed - 1) < 1e-7
    assert max(abs(v) for v in out["guard_square"]) < 1e-7 and max(abs(v) for v in out["guard_uu"]) < 1e-7


def test_stored_gl_rows_pass_the_k_quadrature_guards():
    files = sorted((ROOT / "helium" / "w3" / "el1_ver_rows").glob("*gl*.json"))
    for f in files:
        row = json.loads(f.read_text())
        li = row["low_integrals"]
        assert max(abs(v) for v in li["guard_square"]) < 1e-6 and max(abs(v) for v in li["guard_uu"]) < 1e-6, f.name


def test_estimator_test_identities():
    """el1_estimator_test.py: every form is recovered exactly from data of its own shape, and for lam = 1 the
    'helium' is He+ itself, so E0(K) is the exact E_L1(He+) at any K."""
    import el1_estimator_test as et
    import el1_tail
    Ks = np.array(et.GRIDS["G9"], float)
    x = Ks ** -0.5
    for form, y in (("L", -41.0 - 6 * x - x**2 * (3 + 2 * np.log(Ks))), ("Q", -41.0 - 6 * x - 3 * x**2 - 7 * x**3),
                    ("LW", -41.0 - 6 * x - x**2 * (3 + 2 * np.log(Ks)) + 0.01 * Ks / 1000),
                    ("P", -41.0 - x * (6 + 0.5 * np.log(Ks)) - 3 * x**2),
                    ("PW", -41.0 - x * (6 + 0.5 * np.log(Ks)) - 3 * x**2 + 0.01 * Ks / 1000),
                    ("N", -41.0 - x * (6 + 0.5 * np.log(Ks)) - x**2 * (3 + 2 * np.log(Ks)))):
        E, p, m, res = et.fit(Ks, y, form)
        assert abs(E + 41.0) < 1e-7 and abs(p - 6) < 1e-5 and res < 1e-9, form
        assert m is None or abs(m - 0.01) < 1e-7, form
    assert abs(et.exact_e(1.0) - el1_tail.el1_hydrogen()) < 1e-14
    assert abs(et.e0(1.0, 100.0) - el1_tail.el1_hydrogen()) < 1e-10
    c = el1_tail.hydrogen_constants()
    assert c["A"] == -32.0 and c["C"] == 64.0 and abs(c["B"] - 32 * 2**0.5) < 1e-12


def test_fit_weights():
    """el1_estimator_test.weights: the fitted E is the weighted sum of the data; the weights add up to 1; a form
    with W is blind to a term K/1000, a form with x ln K to that term, and a form without them is not."""
    import el1_estimator_test as et
    rng = np.random.default_rng(5)
    for grid, form in (("M", "L"), ("G9", "LW"), ("G9", "P"), ("G9", "PW"), ("hi", "Q")):
        Ks = np.array(et.GRIDS[grid], float)
        w = et.weights(Ks, form)
        y = -41.0 + rng.normal(size=len(Ks))
        assert abs(w @ y - et.fit(Ks, y, form)[0]) < 1e-8 * np.sum(np.abs(w)), (grid, form)
        assert abs(np.sum(w) - 1) < 1e-8 * np.sum(np.abs(w)), (grid, form)
        slope, xlog = w @ (Ks / 1000), w @ (Ks**-0.5 * np.log(Ks))
        assert (abs(slope) < 1e-8 * np.sum(np.abs(w))) == form.endswith("W"), (grid, form, slope)
        assert (abs(xlog) < 1e-8 * np.sum(np.abs(w))) == (form[0] in "PN"), (grid, form, xlog)


def test_stored_pwf_rows_pass_their_checks():
    """The stored trial rows of P_pwf (run 9's three and the one added at the end of run 10): b by quadrature agrees
    with the exact vector; the TRK sum is 2 as far as the 3P family reaches; rows of one S basis share its own A_1;
    the closure misses that A_1 by an amount that belongs to the 3P family (4.1e-3 with 369 functions, 1.1e-3 with
    772; measured, NOTES.md 17d and 18j)."""
    files = sorted((ROOT / "helium" / "w3" / "el1_pwf_rows").glob("*.json"))
    assert len(files) >= 4
    own, gap = {}, {}
    for f in files:
        row = json.loads(f.read_text())
        assert row["label"].startswith("TRIAL"), f.name
        assert abs(row["check1_b_quadrature_error"]) < 1e-10, f.name
        assert abs(row["check4_trk"] - 2) < 2e-4, f.name
        d = row["check2_closure"] - row["check2_own_A1"]
        assert 0 < d < 5e-3, f.name
        own.setdefault(row["omega_s"], []).append(row["check2_own_A1"])
        gap.setdefault(row["N_P"], []).append(d)
    assert all(max(v) - min(v) < 1e-10 for v in own.values())
    assert all(max(v) - min(v) < 1e-5 for v in gap.values())


def test_pwf_low_integral_on_made_up_pseudostates():
    """`pwf_low_integral`: the closed form of int_0^K k P_pwf dk against the k quadrature of the same response
    (made-up pseudostates with energies from 0.05 to 2e9; no helium row), and the small-x branch against mpmath."""
    import mpmath as mp
    om = np.array([0.05, 0.7, 9.0, 400.0, 3.0e5, 2.0e9])
    al, be, s = np.array([0.4, 1.1, 0.8, 0.3, 0.05, 0.002]), np.array([0.3, 1.0, 0.5, 0.2, 0.1, 0.01]), 1.3
    row = {"omegas": list(om), "alpha": list(al), "beta": list(be), "s": s}
    k, w, last = el1_ver.gl_grid(n=5)
    import el1_pwf
    kp = el1_pwf.kp_row(row, k)                      # the function that the tables of P_pwf use
    assert np.allclose(kp, -6 * k * np.sum(al * be / (om + k[:, None]), axis=1) / s, rtol=1e-13)
    for j, K in enumerate(el1_ver.EDGES):
        assert abs(np.sum(w[:last[j]] * kp[:last[j]]) / el1_ver.pwf_low_integral(row, K) - 1) < 1e-7, K
    mp.mp.dps = 40
    for K in (0.001, 1.0, 3000.0):
        exact = -6 / mp.mpf(s) * sum(mp.mpf(float(a)) * mp.mpf(float(b)) * (K - mp.mpf(float(o)) * mp.log1p(K / mp.mpf(float(o))))
                                     for a, b, o in zip(al, be, om))
        assert abs(el1_ver.pwf_low_integral(row, K) / float(exact) - 1) < 1e-12, K
    x = np.array([1e-12, 1e-6, 0.00999, 0.01, 0.0101, 0.5, 30.0])
    ref = np.array([float(mp.mpf(float(v)) - mp.log1p(mp.mpf(float(v)))) for v in x])
    assert np.max(np.abs(el1_ver._closed_first(x) / ref - 1)) < 1e-12
