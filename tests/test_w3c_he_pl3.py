"""W3c run 16: tests of helium/checks/w3c/he_pl3.py (P_L3(k) of helium 2³S in the direct form).

  * the channel forms of T+ psi, W+ psi and P psi against SymPy on Cartesian coordinates, for a function of r1, r2 and r12
    with every kind of term the helium psi has (powers of r1, r2, r12 and two exponentials);
  * R3c's contractions C_ab = P[t_a]:P[t_b] (de.CONTRACTIONS), which the source vector tau uses, against SymPy;
  * the identity G3 (definition, -(3 ||T+ psi||^2 - 2 <W+ psi|P psi>)/10) = YPP18 appendix C's (1/5) <p1 M p2> on a small
    2³S psi, to the working precision;
  * the basis projections stay below the exact norms (S^-1 projections), and the rows are finite and real;
  * the k = 0 identities of an exact eigenstate (W0 = -2 T0 exactly) and the basis rows near them.
"""
import os
import random
import sys

import mpmath as mp
import pytest
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))

import de  # noqa: E402
import he_pl3  # noqa: E402


@pytest.fixture(autouse=True)
def _dps():
    old = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = old


X1 = sp.symbols("x1 y1 z1", real=True)
X2 = sp.symbols("x2 y2 z2", real=True)
A, B, C = sp.symbols("A B C", positive=True)          # stand-ins for r1, r2, r12 in the channel functions


def _cart():
    r1v, r2v = sp.Matrix(X1), sp.Matrix(X2)
    r1, r2 = sp.sqrt(r1v.dot(r1v)), sp.sqrt(r2v.dot(r2v))
    r = sp.sqrt((r1v - r2v).dot(r1v - r2v))
    return r1v, r2v, r1, r2, r

# a test function of (r1, r2, r12): powers and exponentials of the kinds the helium psi has
F_ABC = (A ** 2 * B * C * sp.exp(-sp.Rational(5, 2) * A - sp.Rational(4, 5) * B)
         - 3 * B ** 3 * C ** 2 * sp.exp(-sp.Rational(4, 5) * A - sp.Rational(5, 2) * B) + A * B ** 2)


def _point():
    rnd = random.Random(16)
    return {s: sp.Rational(rnd.randint(-9, 9), 7) for s in X1 + X2}


def _sub_channel(expr, r1, r2, r):
    return expr.subs({A: r1, B: r2, C: r}, simultaneous=True)


def _traceless_sym(M):
    S = (M + M.T) / 2
    return S - sp.eye(3) * S.trace() / 3


def test_channel_forms_cartesian():
    r1v, r2v, r1, r2, r = _cart()
    f = _sub_channel(F_ABC, r1, r2, r)
    g1 = sp.Matrix([sp.diff(f, s) for s in X1])
    g2 = sp.Matrix([sp.diff(f, s) for s in X2])
    # channel functions from the (r1, r2, r12) derivatives
    u = _sub_channel(sp.diff(F_ABC, A) / A, r1, r2, r)
    w = _sub_channel(sp.diff(F_ABC, B) / B, r1, r2, r)
    q = _sub_channel(sp.diff(F_ABC, C) / C, r1, r2, r)
    d = r1v.dot(r2v)
    pt = _point()
    # T+ psi / (-i) = P[sum_a r_a^j d_a^i psi]
    direct_T = _traceless_sym(g1 * r1v.T + g2 * r2v.T)        # (i, j) entry d^i psi r^j
    t1, t2, t3 = r1v * r1v.T, r2v * r2v.T, r1v * r2v.T + r2v * r1v.T
    chan_T = _traceless_sym(t1 * (u + q) + t2 * (w + q) - t3 * q)
    diff_T = (direct_T - chan_T).subs(pt)
    assert max(abs(sp.N(x, 40)) for x in diff_T) < sp.Float("1e-35")
    assert max(abs(sp.N(x, 40)) for x in chan_T.subs(pt)) > sp.Float("1e-3")
    # W+ psi / (-i) = sum_a (2 r_a^2 grad_a psi - r_a (r_a . grad_a psi))
    direct_W = 2 * r1 ** 2 * g1 - r1v * r1v.dot(g1) + 2 * r2 ** 2 * g2 - r2v * r2v.dot(g2)
    AW = r1 ** 2 * (u + q) + d * q - 2 * r2 ** 2 * q
    BW = r2 ** 2 * (w + q) + d * q - 2 * r1 ** 2 * q
    diff_W = (direct_W - (r1v * AW + r2v * BW)).subs(pt)
    assert max(abs(sp.N(x, 40)) for x in diff_W) < sp.Float("1e-35")
    # P psi / (-i) = grad1 psi + grad2 psi = r1 u + r2 w
    diff_P = (g1 + g2 - (r1v * u + r2v * w)).subs(pt)
    assert max(abs(sp.N(x, 40)) for x in diff_P) < sp.Float("1e-35")


def test_contractions_against_sympy():
    r1v, r2v, r1, r2, r = _cart()
    t = {1: r1v * r1v.T, 2: r2v * r2v.T, 3: r1v * r2v.T + r2v * r1v.T}
    P = {c: _traceless_sym(m) for c, m in t.items()}
    pt = _point()
    for (a, b), mons in de.CONTRACTIONS.items():
        exact = sum(P[a][i, j] * P[b][i, j] for i in range(3) for j in range(3))
        coded = sum(sp.Rational(int(v.p), int(v.q)) * r1 ** p * r2 ** q_ * r ** s for (p, q_, s), v in mons.items())
        assert abs(sp.N((exact - coded).subs(pt), 40)) < sp.Float("1e-35"), (a, b)


@pytest.fixture(scope="module")
def small():
    return he_pl3.PL3(3, 2, 2)


def test_g3_identity_on_psi(small):
    ex = he_pl3.exact_constants(small.psi, small.E, small.norm, small.ch)
    assert abs(ex["G3_def"] - ex["G3_ypp"]) < mp.mpf("1e-35")
    assert abs(ex["G3_def"]) > mp.mpf("1e-3")          # a pure two-electron term, nonzero on helium


def test_projections_below_norms(small):
    ex = he_pl3.exact_constants(small.psi, small.E, small.norm, small.ch)
    _, _, ntn, nwn = small.constants_N()
    nt = mp.mpf(ntn.str(30, radius=False))
    assert 0 < nt <= ex["normT"]
    assert nt > ex["normT"] * mp.mpf("0.95")          # the small basis already holds most of T+ psi
    # <W+ psi|P psi>_N is a cross pairing, not a norm: only its closeness is asked
    assert abs(mp.mpf(nwn.str(30, radius=False)) / ex["pairW"] - 1) < mp.mpf("0.05")


def test_rows_finite_and_small_k(small):
    vals = [small.P(k) for k in ("1e-6", "0.01", "1", "100")]
    for v in vals:
        assert v.rad() < 1e-30
    # P_L3 = (k^2/10) x (a bracket finite at k = 0) as k -> 0. The bracket varies on the scale of the 2³P - 2³S gap
    # (about 0.04), so compare P(1e-6)/1e-12 with the bracket at k = 0 itself (relative change of order 1e-6/0.04).
    t0, w0 = small.parts(0)
    lim = mp.mpf(((t0 + w0) / 10).str(30, radius=False))
    r = mp.mpf(vals[0].str(30, radius=False)) / mp.mpf("1e-12")
    assert abs(r / lim - 1) < mp.mpf("1e-3")
    assert lim > 0


def test_k0_identity(small):
    """For an exact eigenstate, (E-H)^-1 T+ psi = -(i/2)(P[t_1] + P[t_2]) psi and (E-H)^-1 P psi = -i (r1 + r2) psi. Both
    parts then reduce by parts to expectation values with W0 = -2 T0 for any psi (one electron: -15/(2 Z^2) and 15/Z^2);
    the basis rows at k = 0 come near them on the small basis (2 % for T, 8 % for W, whose 2³P pole is close)."""
    t0x, w0x = he_pl3.k0_identity(small.psi, small.norm, small.ch)
    assert abs(w0x + 2 * t0x) < mp.mpf("1e-30")
    assert t0x < 0
    t0n, w0n = small.parts(0)
    t0n, w0n = mp.mpf(t0n.str(30, radius=False)), mp.mpf(w0n.str(30, radius=False))
    assert abs(t0n / t0x - 1) < mp.mpf("0.03")
    assert abs(w0n / w0x - 1) < mp.mpf("0.10")
