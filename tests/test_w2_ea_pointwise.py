"""Tests for task R3 (W2), run 8: H'_A psi as a function of the point (helium/w2/ea_pointwise.py) and
the term mu/r12 of the transformed E'_A sum (ea_prime.py --ee). Physics numbers are estimates."""
import json
import pathlib
import sys

import mpmath
import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

import ea_pointwise as pw  # noqa: E402
from pstate import _r1, _r2, _r12  # noqa: E402


def test_stored_terms_are_what_the_derivation_gives():
    fresh, stored = pw.derive_terms(), pw.terms()
    assert set(fresh) == set(stored) == set(pw.PIECES)
    for key in fresh:
        a = {t[1:]: t[0] for t in fresh[key]}
        b = {t[1:]: t[0] for t in stored[key]}
        assert set(a) == set(b), key
        assert all(sp.expand(a[k] - b[k]) == 0 for k in a), key


def test_terms_against_cartesian_derivatives_of_one_primitive():
    """Every piece, for the primitive r1^2 r2 r12^3 exp(-(3/2) r1 - (2/3) r2), against derivatives
    taken in the six Cartesian coordinates of the same function written out, at one point."""
    x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    X1, X2 = (x1, y1, z1), (x2, y2, z2)
    R1, R2 = sp.sqrt(x1**2 + y1**2 + z1**2), sp.sqrt(x2**2 + y2**2 + z2**2)
    R12 = sp.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)
    a, b, c, al, be = 2, 1, 3, sp.Rational(3, 2), sp.Rational(2, 3)
    phi = R1**a * R2**b * R12**c * sp.exp(-al * R1 - be * R2)
    lap = lambda f, X: sum(sp.diff(f, v, 2) for v in X)
    rel = [u - v for u, v in zip(X1, X2)]
    K = [[(int(i == j) + rel[i] * rel[j] / R12**2) / (2 * R12) for j in range(3)] for i in range(3)]
    direct = {
        "lap1": lap(phi, X1), "lap2": lap(phi, X2), "lap1lap2": lap(lap(phi, X2), X1),
        "oo": sum(sp.diff(K[i][j] * sp.diff(phi, X2[j]), X1[i]) for i in range(3) for j in range(3)),
        "rad1": sum(v * sp.diff(phi, v) for v in X1) / R1**2, "rad2": sum(v * sp.diff(phi, v) for v in X2) / R2**2,
        "rad": sum(v * sp.diff(phi, v) for v in X1) / R1**3 + sum(v * sp.diff(phi, v) for v in X2) / R2**3,
        "rel1": sum(rel[k] * sp.diff(phi, X1[k]) for k in range(3)) / R12,
        "rel2": sum(rel[k] * sp.diff(phi, X2[k]) for k in range(3)) / R12,
    }
    point = {x1: sp.Rational(3, 10), y1: sp.Rational(-7, 10), z1: sp.Rational(11, 10),
             x2: sp.Rational(-9, 10), y2: sp.Rational(2, 5), z2: sp.Rational(1, 2)}
    lengths = {_r1: R1.subs(point), _r2: R2.subs(point), _r12: R12.subs(point)}
    params = {pw._A: a, pw._B: b, pw._C: c, pw._AL: al, pw._BE: be}
    phi0 = sp.N(phi.subs(point), 40)
    for name, rows in pw.terms().items():
        ours = sum(coeff.subs(params) * _r1**p * _r2**q * _r12**s for coeff, p, q, s, _ in rows).subs(lengths)
        want = sp.N(direct[name].subs(point), 40) / phi0
        assert abs(sp.N(ours, 40) - want) < sp.Float("1e-30") * (1 + abs(want)), name


def test_commutator_of_the_hamiltonian_with_mu_over_r12():
    """What ea_prime.vectors_regularized adds to g for Q = mu/r12: [H, mu/r] phi = -(1/2)(lap1 + lap2)(mu phi/r)
    + (mu/r)(1/2)(lap1 + lap2) phi = mu (rhat . grad1 - rhat . grad2) phi / r^2 on any primitive (r != 0):
    the Laplacian of 1/r vanishes there and grad1 (1/r) = -rhat/r^2 = -grad2 (1/r)."""
    ops = pw.generic_operators()
    mu = sp.Symbol("mu")
    w = mu / _r12
    left = -(pw.apply(ops["lap1"], w) + pw.apply(ops["lap2"], w)) / 2 + w * (pw.apply(ops["lap1"]) + pw.apply(ops["lap2"])) / 2
    right = mu * (pw.apply(ops["rel1"]) - pw.apply(ops["rel2"])) / _r12**2
    assert sp.simplify(left - right) == 0
    # and the pieces themselves
    assert sp.simplify(pw.apply(ops["lap1"], 1 / _r12) - pw.apply(ops["lap1"]) / _r12
                       + 2 * pw.apply(ops["rel1"]) / _r12**2) == 0


def test_where_the_electrons_meet():
    """NOTES.md 14c: for a triplet state r^2 H'_A psi tends to a constant times psi/r as r12 -> 0, the
    same constant in every direction, close to -1/2 (it is -2 x the cusp coefficient, 1/4 for the
    exact state); almost all of it is the term (1/4) lap1 lap2 psi. Omega = 6."""
    from states import solve_state

    rows = pw.coalescence(solve_state("2^3S", 6), radii=(1e-3, 1e-4), cosines=(1.0, 0.5, -0.7))
    ratios = [r["r2_HA_psi"] / r["psi_over_r"] for r in rows if r["r"] == 1e-4]
    assert all(-0.51 < v < -0.48 for v in ratios) and max(ratios) - min(ratios) < 1e-3
    lap_only = [r["r2_quarter_lap1lap2_psi"] / r["psi_over_r"] for r in rows if r["r"] == 1e-4]
    assert all(abs(a - b) < 2e-4 for a, b in zip(ratios, lap_only))
    # the limit is approached linearly in r
    coarse = [r["r2_HA_psi"] / r["psi_over_r"] for r in rows if r["r"] == 1e-3]
    assert all(abs(c - f) < 2e-3 for c, f in zip(coarse, ratios))


def test_mu_term_changes_nothing_when_it_is_zero_and_keeps_the_identity(monkeypatch):
    """ea_prime.vectors_regularized on a few thousand points: mu = 0 gives the vectors of run 5, and
    with mu = -1/4 only g and the integrals with Q change (b does not)."""
    import ea_prime as ea
    from states import solve_state

    st = solve_state("2^3S", 4)
    full = ea.log_rule(4)
    pick = slice(0, None, max(1, full[0].size // 3000))
    monkeypatch.setattr(ea, "log_rule", lambda n: tuple(a[pick] for a in full))
    b0, g0, s0 = ea.vectors_regularized(st, st.energy.mid(), n=4, rule="log")
    b1, g1, s1 = ea.vectors_regularized(st, st.energy.mid(), n=4, rule="log", mu=ea.MU_EE)
    assert np.array_equal(b0, b1) and s0["norm"] == s1["norm"] and not np.allclose(g0, g1)
    assert ea.MU_EE == -0.25 and s0["q"] != s1["q"] and s0["qf"] != s1["qf"]
    bl, gl, sl = ea.vectors_regularized_ld(st, st.energy.mid(), n=4, rule="log", chunk=113, mu=ea.MU_EE)
    assert float(np.max(np.abs(gl - g1)) / np.max(np.abs(g1))) < 1e-12
    for key, value in s1.items():
        assert sl[key] == pytest.approx(float(value), rel=1e-11, abs=1e-14), key


def test_third_term_removes_what_is_left_at_a_nucleus():
    """NOTES.md 14e (estimates; the Omega = 6 state): at a nucleus r1^2 (f - g) keeps a constant that changes
    sign with the direction, with one term in Q or two. With g3 = (H - E) U3 taken off as well,
    U3 = -(Z/4)(r1hat . grad1 + r2hat . grad2) psi, what is left is a hundred times smaller and the same in
    every direction (the error of the state's own cusp). Where the electrons meet, g3 changes nothing."""
    from states import solve_state

    w, hw = pw.third_term_terms()
    assert (len(w), len(hw)) == (7, 47)
    rows = pw.singular_rows(solve_state("2^3S", 6), radii=(1e-3, 1e-4))
    nucleus = {(r["cos"], r["distance"]): r for r in rows if r["where"] == "nucleus"}
    assert len(nucleus) == 6
    for cos, sign in ((1.0, -1), (-1.0, 1)):
        for d in (1e-3, 1e-4):
            assert 2e-3 < sign * nucleus[(cos, d)]["d2_remainder_logs_and_ee"] < 3.5e-3
            assert abs(nucleus[(cos, d)]["d2_remainder_logs"] - nucleus[(cos, d)]["d2_remainder_logs_and_ee"]) < 1e-6
    left = [nucleus[(cos, 1e-4)]["d2_remainder_all_three"] for cos in (1.0, 0.0, -1.0)]
    assert all(0 < v < 3e-5 for v in left) and max(left) - min(left) < 2e-6
    electrons = [r for r in rows if r["where"] == "electrons"]
    assert len(electrons) == 6
    assert all(abs(r["d2_remainder_all_three"] - r["d2_remainder_logs_and_ee"]) < 1e-7 for r in electrons)
