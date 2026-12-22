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
