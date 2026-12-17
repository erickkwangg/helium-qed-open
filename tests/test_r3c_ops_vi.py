"""R3c run 23: ops_vi.py, the operators new in PYP16's E_vi (NOTES.md 8an), on a tiny made-up state.

1. Every integrand Q32 .. Q50 equals, at random points, the operator written out in SymPy from the printed text of PYP16's
   table `oprsQ2` (explicit index sums and Cartesian derivatives; no contraction of mine), with a control that must fail.
2. Q31's direction average at r1 -> 0 (the derivation in ops_vi's docstring) against a direct evaluation of -grad1.grad2 psi
   on a small sphere around r1 = 0; Q31's two 1D forms agree.
3. The by-parts second forms of Q32, Q34 .. Q39, Q47 .. Q49 agree with the direct forms under the quadrature, and the
   vector fields used in the by-parts forms of Q48 and Q49 are divergence free (SymPy).
"""
import os
import sys

import mpmath as mp
import numpy as np
import pytest
import sympy as sp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "r3c"))

pytestmark = pytest.mark.slow  # about 45 s

import ops  # noqa: E402
import ops_vi  # noqa: E402

R = sp.Rational
GROUPS = [  # (alpha, beta, {(a, b, c): coefficient}), made up
    (R(5, 2), R(4, 5), {(0, 0, 0): R(1), (1, 0, 0): R(-3, 10), (0, 1, 1): R(1, 5), (0, 0, 2): R(1, 10),
                        (1, 1, 0): R(-1, 20)}),
    (R(3, 2), R(1), {(0, 0, 0): R(2, 5), (0, 0, 1): R(-1, 4), (2, 0, 0): R(1, 8), (1, 0, 1): R(3, 20)}),
]


def _state():
    groups = []
    for al, be, cs in GROUPS:
        C = np.zeros((3, 3, 3))
        for (a, b, c), v in cs.items():
            C[a, b, c] = float(v)
        groups.append((float(al), float(be), C))
    return {"groups": groups, "norm": 1.0}


X1 = sp.symbols("x1 y1 z1", real=True)
X2 = sp.symbols("x2 y2 z2", real=True)
V1, V2 = sp.Matrix(X1), sp.Matrix(X2)
VR = V1 - V2
N1, N2, NR = (sp.sqrt(v.dot(v)) for v in (V1, V2, VR))


def _psi_sym():
    out = 0
    for al, be, cs in GROUPS:
        for (a, b, c), v in cs.items():
            out += v * (N1 ** a * N2 ** b * NR ** c * sp.exp(-al * N1 - be * N2)
                        - N2 ** a * N1 ** b * NR ** c * sp.exp(-al * N2 - be * N1))
    return out


def _d(i, j):
    return 1 if i == j else 0


def _sympy_integrands():
    """The operators of table `oprsQ2` as printed, written with explicit index sums (my transcription of the text)."""
    Psi = _psi_sym()
    d1 = [sp.diff(Psi, x) for x in X1]
    d2 = [sp.diff(Psi, x) for x in X2]
    dP = [d1[k] + d2[k] for k in range(3)]
    r1, r2, r = N1, N2, NR
    v1, v2, vr = V1, V2, VR
    rho = Psi ** 2
    out = {}
    out["Q32"] = rho * v1.dot(v2) / (r1 ** 3 * r2 ** 3)
    out["Q33"] = sum(d1[k] * d2[k] for k in range(3))
    for key, f in (("Q34", 1 / r1), ("Q35", 1 / r), ("Q36", 1 / r1 ** 2), ("Q37", 1 / (r1 * r2)), ("Q38", 1 / (r1 * r)),
                   ("Q39", 1 / r ** 2)):
        out[key] = f * sum(dP[k] ** 2 for k in range(3))
    # Q40 = p1^2 p2^2 P^2: sum_ijk (d1i d2j (d1k + d2k) Psi)^2
    mix = [[sp.diff(d1[i], X2[j]) for j in range(3)] for i in range(3)]
    t3 = [[[sp.diff(mix[i][j], X1[k]) + sp.diff(mix[i][j], X2[k]) for k in range(3)] for j in range(3)] for i in range(3)]
    out["Q40"] = sum(t3[i][j][k] ** 2 for i in range(3) for j in range(3) for k in range(3))
    # Q41 = P^2 p1^i (r^i r^j + d^ij r^2)/r^3 p2^j = sum_k <P^k ...>: sum_ijk d1i(dP_k) a_ij d2j(dP_k)
    a = [[(vr[i] * vr[j] + _d(i, j) * r ** 2) / r ** 3 for j in range(3)] for i in range(3)]
    d1P = [[sp.diff(dP[k], X1[i]) for k in range(3)] for i in range(3)]
    d2P = [[sp.diff(dP[k], X2[j]) for k in range(3)] for j in range(3)]
    out["Q41"] = sum(d1P[i][k] * a[i][j] * d2P[j][k] for i in range(3) for j in range(3) for k in range(3))
    t1 = [[(v1[i] * v1[j] + _d(i, j) * r1 ** 2) for j in range(3)] for i in range(3)]
    out["Q42"] = sum(d1[i] * t1[i][j] / r1 ** 4 * dP[j] for i in range(3) for j in range(3))
    out["Q43"] = sum(d1[i] * t1[i][j] / (r1 ** 3 * r2) * dP[j] for i in range(3) for j in range(3))
    # Q44 = p1^i p2^k (r1^i r1^j + d^ij r1^2)/r1^3 p2^k P^j
    out["Q44"] = sum(mix[i][k] * t1[i][j] / r1 ** 3 * d2P[k][j] for i in range(3) for j in range(3) for k in range(3))
    tr = [[(vr[i] * vr[j] + _d(i, j) * r ** 2) for j in range(3)] for i in range(3)]
    t2 = [[(v2[i] * v2[j] + _d(i, j) * r2 ** 2) for j in range(3)] for i in range(3)]
    out["Q45"] = sum(d2[i] * tr[i][j] * t1[j][k] / (r1 ** 3 * r ** 3) * dP[k]
                     for i in range(3) for j in range(3) for k in range(3))
    out["Q46"] = sum(d1[i] * t1[i][j] * t2[j][k] / (r1 ** 3 * r2 ** 3) * d2[k]
                     for i in range(3) for j in range(3) for k in range(3))
    out["Q47"] = rho * v1.dot(v2) / (r1 ** 3 * r2 ** 2)
    out["Q48"] = rho * sum(v1[i] * vr[j] * (v1[i] * v1[j] - 3 * _d(i, j) * r1 ** 2) for i in range(3) for j in range(3)) \
        / (r1 ** 4 * r ** 3)
    out["Q49"] = rho * sum(v1[i] * vr[j] * (v2[i] * v2[j] - 3 * _d(i, j) * r2 ** 2) for i in range(3) for j in range(3)) \
        / (r1 ** 3 * r2 * r ** 3)
    out["Q50"] = sum(d2[k] * v1[i] / r1 ** 3 * (_d(j, k) * v2[i] / r2 - _d(i, k) * v2[j] / r2 - _d(i, j) * v2[k] / r2
                                              - v2[i] * v2[j] * v2[k] / r2 ** 3) * d2[j]
                     for i in range(3) for j in range(3) for k in range(3))
    # control: Q50 with the sign of the d^ik term flipped (must differ)
    out["Q50_control"] = sum(d2[k] * v1[i] / r1 ** 3 * (_d(j, k) * v2[i] / r2 + _d(i, k) * v2[j] / r2
                                                      - _d(i, j) * v2[k] / r2 - v2[i] * v2[j] * v2[k] / r2 ** 3) * d2[j]
                             for i in range(3) for j in range(3) for k in range(3))
    return out, Psi


POINTS = [((0.31, -0.42, 0.77), (-0.55, 1.13, 0.29)), ((1.4, 0.2, -0.3), (0.1, -0.6, 1.9)),
          ((-0.12, 0.25, -0.18), (0.9, 0.7, -1.1))]


@pytest.fixture(scope="module")
def sym():
    return _sympy_integrands()


def test_pointwise_against_printed_operators(sym):
    exprs, _ = sym
    keys = sorted(exprs)
    f = sp.lambdify(X1 + X2, [exprs[k] for k in keys], modules="mpmath")
    st = _state()
    mp.mp.dps = 30
    for p1, p2 in POINTS:
        vals = dict(zip(keys, f(*[mp.mpf(v) for v in p1 + p2])))
        a = np.array(p1)
        b = np.array(p2)
        r1, r2, r = (np.array([np.linalg.norm(v)]) for v in (a, b, a - b))
        mine = ops_vi.integrands_vi(st, r1, r2, r)
        for k in keys:
            if k.endswith("_control"):
                continue
            ref = float(vals[k])
            assert abs(mine[k][0] - ref) <= 1e-10 * abs(ref) + 1e-15, (k, p1, p2, mine[k][0], ref)
        assert abs(mine["Q50"][0] - float(vals["Q50_control"])) > 1e-3 * abs(float(vals["Q50"]))


def test_q31_direction_average(sym):
    """-grad1.grad2 psi averaged over the 6 directions +-x, +-y, +-z at |r1| = eps equals the form A integrand / g0."""
    _, Psi = sym
    lap12 = sum(sp.diff(Psi, X1[k], X2[k]) for k in range(3))
    f = sp.lambdify(X1 + X2, -lap12, modules="mpmath")
    mp.mp.dps = 40
    st = _state()
    eps = mp.mpf("1e-12")
    for p2 in ((0.3, -0.5, 0.9), (1.2, 0.4, -0.7)):
        dirs = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
        avg = sum(f(*[eps * c for c in d], *[mp.mpf(v) for v in p2]) for d in dirs) / 6
        rho = float(np.linalg.norm(p2))
        z = np.zeros(1)
        x = np.array([rho])
        P = ops_vi.psi_partials3(st, z, x, x)
        formA = P[(0, 1, 1)][0] + P[(0, 0, 2)][0] + 2 * P[(0, 0, 1)][0] / rho
        assert abs(float(avg) - formA) <= 1e-8 * max(1.0, abs(formA)), (float(avg), formA)
        # control: without the 2 Psi_r / rho term it must differ
        assert abs(float(avg) - (formA - 2 * P[(0, 0, 1)][0] / rho)) > 1e-4


def test_divergence_free_fields():
    r1, r2 = N1, N2
    T48 = [-sum(V1[i] * (V1[i] * V1[j] - 3 * _d(i, j) * r1 ** 2) for i in range(3)) / r1 ** 4 for j in range(3)]
    T49 = [sum(V1[i] * (V2[i] * V2[j] - 3 * _d(i, j) * r2 ** 2) for i in range(3)) / (r1 ** 3 * r2) for j in range(3)]
    for T in (T48, T49):
        div = sum(sp.diff(T[j], X2[j]) for j in range(3))
        assert sp.simplify(div) == 0
    # control: a field that is not divergence free
    T_bad = [V2[j] * V1.dot(V2) / (r1 ** 3 * r2 ** 2) for j in range(3)]
    assert sp.simplify(sum(sp.diff(T_bad[j], X2[j]) for j in range(3))) != 0


def test_byparts_and_q31_forms():
    st = _state()
    q = ops.rule(nR=12, nq=12, nr=24)
    ev = ops_vi.expectation_values_vi(st, q, chunk=20000)
    st["norm"] = ev["norm"]
    lt = ops_vi.q31_terms(st)
    assert abs(lt["Q31"] - lt["Q31_formB"]) <= 1e-10 * max(1.0, abs(lt["Q31"]))
    pairs = {"Q32": "bp32", "Q47": "bp47", "Q48": "bp48", "Q49": "bp49", "Q34": "bp34", "Q35": "bp35", "Q37": "bp37",
             "Q38": "bp38", "Q39": "bp39"}
    for k, b in pairs.items():
        assert abs(ev[k] - ev[b]) <= 2e-6 * max(1.0, abs(ev[k])), (k, ev[k], ev[b])
    assert abs(ev["Q36"] - (ev["bp36"] + lt["B36"])) <= 2e-6 * max(1.0, abs(ev["Q36"])), (ev["Q36"], ev["bp36"], lt["B36"])
    # control: without its boundary term the by-parts form of Q36 differs
    assert abs(ev["Q36"] - ev["bp36"]) > 1e-3 * abs(ev["Q36"])
