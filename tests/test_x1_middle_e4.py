"""Tests for task X1, step 3 (helium/derivation/a7-nonradiative/x1/middle_e4.py).

They check the two-photon polarization sum against a direct 3-d matrix product, that the
integrand derived from the three time orderings is the same for both ways of evaluating
<X (H-E) Y>, equals PYP20's intermediate form (E4) and, for the b1 and b2 structures, PYP20's
reduced E_4,3 (after the K1 <-> K2 relabeling), that the b3 integrand is finite and its exact
integral agrees with quadrature, and that the committed output is what middle_e4.py prints.
"""

import importlib.util
import pathlib
import random
import sys

import mpmath as mp
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
X1 = ROOT / "helium" / "derivation" / "a7-nonradiative" / "x1"


def load(name):
    sys.path.insert(0, str(X1))
    spec = importlib.util.spec_from_file_location(name, X1 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


m4 = load("middle_e4")
kn = m4.kn


def test_two_photon_polarization_sum_against_matrix_product():
    rng = random.Random(7)
    vecs = {name: [sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(3)]
            for name in ("P2", "Q", "s", "k1")}
    k1v = sp.Matrix(vecs["k1"])
    k2v = sp.Matrix(vecs["Q"]) - k1v
    K1v, K2v = sp.sqrt(k1v.dot(k1v)), sp.sqrt(k2v.dot(k2v))
    eye = sp.eye(3)
    T = (eye - k1v * k1v.T / K1v**2) * (eye - k2v * k2v.T / K2v**2)
    for xn, yn in (("s", "s"), ("P2", "Q"), ("k1", "s"), ("Q", "k1")):
        expr = kn.dot(m4.e1, kn.vec(xn)) * kn.dot(m4.e2, kn.vec(yn))
        summed = kn.polarization_sum_two(expr, m4.k1, m4.k2, m4.K1, m4.K2)
        subs = {}
        for (a, b), sym in kn._DOT.items():
            if a in vecs and b in vecs:
                subs[sym] = sp.Matrix(vecs[a]).dot(sp.Matrix(vecs[b]))
        got = sp.simplify(summed.subs(subs).subs({m4.K1: K1v, m4.K2: K2v}))
        want = sp.simplify((sp.Matrix(vecs[xn]).T * T * sp.Matrix(vecs[yn]))[0])
        assert sp.simplify(got - want) == 0, (xn, yn)


def test_integrand_identities():
    right, per = m4.derived_integrand("right")
    left, _ = m4.derived_integrand("left")
    red = m4.pyp20_reduced_integrand()
    e4 = m4.pyp20_e4_form_integrand()
    for key in ("s.s", "(s.q)^2", "s.q", "1"):
        assert m4.compare(right.get(key, 0), left.get(key, 0)) == 0, key
        assert m4.compare(right.get(key, 0), e4.get(key, 0)) == 0, key
    for key in ("s.s", "(s.q)^2"):
        assert m4.compare(right.get(key, 0), red.get(key, 0)) == 0, key
    # the b3 structure: present in the derived integrand and in (E4), absent from E_4,3
    assert sp.simplify(m4.compare(right.get("s.q", 0), red.get("s.q", 0))) != 0
    zero_terms = [n for n, r in per if all(sp.simplify(v) == 0 for v in r.values())]
    assert zero_terms == ["(c)ii: ab(H-E)S", "(a)i: S(H-E)ab"]


def test_b3_integrand_finite_and_integral():
    F = m4.b3_integrand()
    lead_ir, sym, lead_uv = m4.b3_finiteness(F)
    assert lead_ir == -2 and sym and lead_uv == 5
    exact = (mp.log(8) - 4) / (30 * mp.pi**2)
    assert abs(m4.b3_integral_numeric(dps=15) - exact) < 1e-13


def test_committed_output_matches_a_fresh_run(tmp_path):
    # Regenerates middle_e4_output.txt (about 3.5 minutes) and compares it with the committed file.
    committed = (X1 / "middle_e4_output.txt").read_text()
    m4.main(tmp_path / "middle_e4_output.txt")
    fresh = (tmp_path / "middle_e4_output.txt").read_text()
    assert fresh == committed
    assert committed.count("difference 0") == 2
    assert "steps 1-2 require +8/9: True" in committed
    assert "b3 = 16 pi^2 * that = -32/15 + 8*log(2)/5" in committed
