"""Tests for task H4, item (iv), step 1 (helium/derivation/a7-nonradiative/x1/h4_gauge.py).

They check current conservation for the engine's vertices (k.j = [T, rho] = [H, rho]), that X1's
vertex words equal the symmetrized current for transverse polarizations, the seagull Ward
identity (and that half the seagull fails it), the one-photon identity between the longitudinal
photon at order n and the scalar photon at order n + 2 (fast orders here; all orders in the
committed-output test), that the identity check can fail (a wrong sign or a wrong order is
caught), the scalar photon's three-body content at low orders, and that the committed output is
what the script prints (a few minutes).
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


def test_committed_output(tmp_path):
    out = tmp_path / "h4_gauge_output.txt"
    g.main(out)
    assert out.read_text() == (X1 / "h4_gauge_output.txt").read_text()
