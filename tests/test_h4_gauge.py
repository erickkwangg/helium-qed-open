"""Tests for task H4, item (iv), step 1 (helium/derivation/a7-nonradiative/x1/h4_gauge.py).

They check current conservation for the engine's vertices (k.j = [T, rho] = [H, rho]), that X1's
vertex words equal the symmetrized current for transverse polarizations, the seagull Ward
identity (and that half the seagull fails it), the one-photon identity between the longitudinal
photon at order n and the scalar photon at order n + 2 (fast orders here; n up to 3 in the
committed-output test), that the identity check can fail (a wrong sign or a wrong order is
caught), the scalar photon's three-body content at low orders, the same identity with the full
resolvent on random matrices (all orders at once; numeric), and that the committed output is
what the script prints (about 4 minutes).
"""

import importlib.util
import pathlib

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
X1 = ROOT / "helium" / "derivation" / "a7-nonradiative" / "x1"


def load(name):
    spec = importlib.util.spec_from_file_location(name, X1 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


g = load("h4_gauge")


def test_current_conservation_and_x1_vertex_words():
    res = g.check_current_conservation()
    assert len(res) == 6
    assert all(res.values()), res


def test_seagull_ward_identity_fixes_the_factor_two():
    assert g.check_seagull_ward(sp.Integer(1)) == 0
    half = g.check_seagull_ward(sp.Rational(1, 2))
    assert half != 0
    assert sp.expand(half + g.kn.dot(g.k, g.e2) / 2) == 0


def test_one_photon_identity_low_orders():
    rows = g.check_single_photon(nmax=2)
    assert len(rows) == 6
    assert all(ok for _, _, ok, _ in rows), rows
    assert all(ng > 0 for _, _, _, ng in rows), rows  # an empty comparison would pass vacuously
    assert all(g.weights_cancel())


def test_identity_check_can_fail():
    # a wrong sign of the longitudinal form, or a scalar form of the wrong order, is caught
    lng = g.cf(g.L1, g.L2, 1, g.hs_long(1))
    sca = g.cf(g.RHO1, g.RHO2, 3, g.hs_scalar(1))
    assert g.kernel_difference_zero(lng, sca)[0]
    assert not g.kernel_difference_zero(g.scale(lng, -1), sca)[0]
    sca2 = g.cf(g.RHO1, g.RHO2, 2, g.hs_scalar(0))
    assert not g.kernel_difference_zero(lng, sca2)[0]


def test_scalar_order_one_vanishes():
    o = g.cf(g.RHO1, g.RHO2, 1, [g.ham("t")])
    assert all(v == 0 for v in g.groups(o).values())


def test_three_body_content_low_orders():
    rows = g.three_body_content(mmax=3)
    scalar = {(m, o): (nw, allzero, s2) for kind, m, o, nw, allzero, degs, s2 in rows
              if kind == "scalar"}
    # order 0 has no H, so no V_N; orders 1 to 3 have Z-linear words that cancel exactly
    for o in ("inner", "outer"):
        assert scalar[(0, o)][0] == 0
        for m in (1, 2, 3):
            nw, allzero, s2 = scalar[(m, o)]
            assert nw > 0 and allzero and not s2


def test_exact_resolvent_identity_random_matrices():
    """The all-orders form of the one-photon identity, with the full resolvent (no expansion in
    (H - E)/k), checked numerically on random matrices (an algebraic identity; floating point):
    with L1 = [H, rho1], L2 = -[H, rho2] and G = 1/(E - H - k), for an eigenstate phi,
    <L1 G L2>/k^2 (longitudinal, metric +1) - <rho1 G rho2> (scalar, metric -1)
    = <rho1 rho2>/k - <rho1 (H - E) rho2>/k^2, for any k, rho1, rho2."""
    import numpy as np

    rng = np.random.default_rng(7)
    n = 7
    for trial in range(5):
        a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        H = (a + a.conj().T) / 2
        evals, evecs = np.linalg.eigh(H)
        E, phi = evals[trial % n], evecs[:, trial % n]
        r1 = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        r2 = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        L1 = H @ r1 - r1 @ H
        L2 = -(H @ r2 - r2 @ H)
        x = H - E * np.eye(n)
        for k in (0.37, 1.9, 13.0):
            G = np.linalg.inv((E - k) * np.eye(n) - H)
            lhs = phi.conj() @ L1 @ G @ L2 @ phi / k**2 - phi.conj() @ r1 @ G @ r2 @ phi
            rhs = phi.conj() @ r1 @ r2 @ phi / k - phi.conj() @ r1 @ x @ r2 @ phi / k**2
            assert abs(lhs - rhs) < 1e-10 * (1 + abs(rhs))
            # without the scalar photon the identity fails (the check can fail)
            assert abs(phi.conj() @ L1 @ G @ L2 @ phi / k**2 - rhs) > 1e-6


def test_committed_output(tmp_path):
    out = tmp_path / "h4_gauge_output.txt"
    g.main(out)
    assert out.read_text() == (X1 / "h4_gauge_output.txt").read_text()
