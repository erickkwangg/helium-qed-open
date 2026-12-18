"""R3c (blind checker), run 30: ei_source.bl_vectors and kphi_values (NOTES.md 8bq) against exact matrices. With g = psi,
<chi_i|L0 g> (T in hermitian form) must equal 2 pi^2 [T/2 + (E/2) S - V/2 + 2Q] x^ from the exact S7 elements; and the plain
integral of chi_i (P^2/2 - k) psi must equal 2 pi^2 (T + p1.p2 - k S) x^ (mpol's exact p1.p2). The wrong sign of the T part fails.
Also b_all (b, b1, b_L in one pass, two processes) against the serial functions."""
import math
import os
import sys

import flint
import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import ei_source as es  # noqa: E402
import test_r3c_ei_source as tsrc  # noqa: E402
import mpol  # noqa: E402
import ops  # noqa: E402
import recoil4  # noqa: E402
import run_ea  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive, _Elements, build_matrices, hylleraas_set, lowest_eigenvalue  # noqa: E402

pytestmark = pytest.mark.slow
RESP = [(0, 0, 0, "5/2", "4/5"), (1, 0, 1, "5/2", "4/5"), (0, 1, 0, "3", "1"), (2, 0, 0, "10", "4/5"), (0, 0, 1, "1", "2")]
Z = 2


@pytest.fixture(scope="module")
def setup():
    omega = 3
    basis = hylleraas_set(omega, "5/2", "4/5", triplet=True)
    H, S = build_matrices(basis, Z, triplet=True)
    E, x = lowest_eigenvalue(H, S, -2.1752, prec=256)
    flint.ctx.prec = 256
    xa = flint.arb_mat(x)
    xSx = (xa.transpose() * flint.arb_mat(S) * xa)[0, 0]
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    groups = {}
    for (a, b, c, al, be), v in zip(prims, [float(x[k, 0].mid()) for k in range(len(basis))]):
        groups.setdefault((al, be), np.zeros((omega + 1,) * 3))[a, b, c] += v
    st = {"groups": [(ops._frac(al), ops._frac(be), C) for (al, be), C in groups.items()], "E": float(E.mid()),
          "E_str": E.str(40, radius=False), "norm": 2 * math.pi ** 2 * float(xSx.mid()), "omega": omega, "prims": prims}
    resp = [Primitive(a, b, c, to_fmpq(al), to_fmpq(be)) for a, b, c, al, be in RESP]
    el = _Elements(max(f.a + f.b + f.c for f in list(basis) + resp) + 2)
    two_pi2 = 2 * flint.arb.pi() ** 2
    xh = xa * (1 / (two_pi2 * xSx).sqrt())

    def apply(elem):
        out = []
        for f in resp:
            acc = flint.arb(0)
            for j, g in enumerate(basis):
                acc += flint.arb(elem(f, g) - elem(f, g.swapped())) * xh[j, 0]
            out.append(acc * two_pi2)
        return out
    sv = apply(lambda f, g: el.pair(f, g)[0])
    tv = apply(lambda f, g: el.pair(f, g)[1])
    nv = apply(lambda f, g: el.pair(f, g)[2])
    rv = apply(lambda f, g: el.pair(f, g)[3])
    pv = apply(lambda f, g: mpol.pair(f, g, el))
    Hq, Sq, Tq = recoil4.build_HST(basis)
    Pq = mpol.build_P(basis, True)
    k = (xh.transpose() * (flint.arb_mat(Tq) + flint.arb_mat(Pq)) * xh)[0, 0] * two_pi2
    Ea = flint.arb(st["E_str"])

    def exact_L(tsign=1):
        return np.array([float((tsign * tv[i] / 2 + Ea / 2 * sv[i] - (-Z * nv[i] + rv[i]) / 2
                                + 2 * (-flint.arb(Z) / 4 * nv[i] + rv[i] / 2)).mid()) for i in range(len(resp))])
    exact_K = np.array([float((tv[i] + pv[i] - k * sv[i]).mid()) for i in range(len(resp))])
    return st, [list(p) for p in RESP], exact_L, exact_K, float(k.mid())


QUAD = dict(nR=8, nq=8, nr=16, graded0=8)


def test_bl_vectors_against_exact(setup):
    st, prims, exact_L, _, _ = setup
    q = ops.rule(**QUAD)
    g = lambda r1, r2, r: ops.psi_partials(st, r1, r2, r)["0"] / math.sqrt(st["norm"])  # noqa: E731
    bl = np.array(es.bl_vectors(st, prims, q, g), dtype=float)
    ref = exact_L()
    assert np.max(np.abs(bl - ref)) < 1e-10 * np.max(np.abs(ref))
    wrong = exact_L(tsign=-1)                       # control: the T part with the wrong sign
    assert np.max(np.abs(bl - wrong)) > 1e-3 * np.max(np.abs(ref))


def test_kphi_values_against_exact(setup):
    st, prims, _, exact_K, k = setup
    q = ops.rule(**QUAD)
    P = run_ea.prim_arrays(prims)
    N = len(prims)
    bk = np.zeros(N, dtype=np.longdouble)
    for order in (0, 1):
        A1, A2 = (q[0], q[1]) if order == 0 else (q[1], q[0])
        g = np.asarray(es.kphi_values(st, A1, A2, q[2], k), dtype=np.longdouble)
        f = run_ea.basis_scalars(P, N, *(np.asarray(v, dtype=np.longdouble) for v in (A1, A2, q[2])))[0]
        bk += f @ (np.asarray(q[3], dtype=np.longdouble) * g)
    assert np.max(np.abs(np.array(bk, dtype=float) - exact_K)) < 1e-10 * np.max(np.abs(exact_K))
    bk2 = np.zeros(N, dtype=np.longdouble)                 # control: k off by 1 per cent
    for order in (0, 1):
        A1, A2 = (q[0], q[1]) if order == 0 else (q[1], q[0])
        g = np.asarray(es.kphi_values(st, A1, A2, q[2], 1.01 * k), dtype=np.longdouble)
        f = run_ea.basis_scalars(P, N, *(np.asarray(v, dtype=np.longdouble) for v in (A1, A2, q[2])))[0]
        bk2 += f @ (np.asarray(q[3], dtype=np.longdouble) * g)
    assert np.max(np.abs(np.array(bk2, dtype=float) - exact_K)) > 1e-5 * np.max(np.abs(exact_K))


def test_b_all_equals_the_serial_functions():
    """One pass over the chunks, split over two processes, gives the three serial vectors up to summation order."""
    st = tsrc.made_up_state()
    st1 = es.state1_from(st, [0.1, 0.4, -0.2, 0.3])
    quad = ops.rule(nR=4, nq=4, nr=6, graded0=6)
    prims = [(0, 0, 0, "2", "1"), (1, 0, 1, "1", "3/2"), (0, 2, 0, "5/2", "1/2")]
    k = 0.37
    b, b1, bl = es.b_all(st, st1, prims, quad, k, parts=2, chunk=700)
    ref_b = es.b_vectors(st, prims, quad, which="h", chunk=700)
    ref_b1 = es.b_vectors(st, prims, quad, which="h1", state1=st1, k=k, chunk=700)
    ref_bl = es.bl_vectors(st, prims, quad, lambda r1, r2, r: es.kphi_values(st, r1, r2, r, k), chunk=700)
    for got, ref in ((b, ref_b), (b1, ref_b1), (bl, ref_bl)):
        assert np.max(np.abs(got - ref)) <= 1e-15 * np.max(np.abs(ref))
        assert np.max(np.abs(ref)) > 1e-6


def test_b_all_values_only_and_parts():
    """with_bl=False gives the same b, b1 from the values alone; two chunk ranges add up to the whole."""
    st = tsrc.made_up_state()
    st1 = es.state1_from(st, [0.1, 0.4, -0.2, 0.3])
    quad = ops.rule(nR=4, nq=4, nr=6, graded0=6)
    prims = [(0, 0, 0, "2", "1"), (1, 0, 1, "1", "3/2"), (0, 2, 0, "5/2", "1/2")]
    k = 0.37
    b, b1, _ = es.b_all(st, st1, prims, quad, k, parts=2, chunk=700)
    bv, b1v, blv = es.b_all(st, st1, prims, quad, k, parts=2, chunk=700, with_bl=False)
    assert np.max(np.abs(bv - b)) <= 1e-15 * np.max(np.abs(b)) and np.max(np.abs(b1v - b1)) <= 1e-15 * np.max(np.abs(b1))
    assert not np.any(blv)
    nch = -(-len(quad[3]) // 700)
    pa = es.b_all(st, st1, prims, quad, k, parts=1, chunk=700, with_bl=False, lo=0, hi=nch // 2)
    pb = es.b_all(st, st1, prims, quad, k, parts=1, chunk=700, with_bl=False, lo=nch // 2, hi=nch)
    assert np.max(np.abs(pa[1] + pb[1] - b1)) <= 1e-15 * np.max(np.abs(b1))


def test_bl_vectors_parts_equal_the_serial_pass():
    """Run 34: bl_vectors' chunk ranges over three processes give the serial vector up to the order of summation; the default
    (parts=1) is the serial pass itself."""
    st = tsrc.made_up_state()
    quad = ops.rule(nR=4, nq=4, nr=6, graded0=6)
    prims = [(0, 0, 0, "2", "1"), (1, 0, 1, "1", "3/2"), (0, 2, 0, "5/2", "1/2")]
    k = 0.37

    def gfun(r1, r2, r):
        return es.kphi_values(st, r1, r2, r, k)
    ref = es.bl_vectors(st, prims, quad, gfun, chunk=700)
    got = es.bl_vectors(st, prims, quad, gfun, chunk=700, parts=3)
    assert np.max(np.abs(ref)) > 1e-6
    assert np.max(np.abs(got - ref)) <= 1e-15 * np.max(np.abs(ref))
    assert es._BL_JOB is None
    # two chunk ranges add up to the whole; leaving out one middle chunk (5 per cent of the largest entry) does not
    nch = -(-len(quad[3]) // 700)
    h = nch // 2
    two = es._bl_range(st, prims, quad, gfun, 700, 2.0, 0, h) + es._bl_range(st, prims, quad, gfun, 700, 2.0, h, nch)
    assert np.max(np.abs(two - ref)) <= 1e-15 * np.max(np.abs(ref))
    gap = es._bl_range(st, prims, quad, gfun, 700, 2.0, 0, h) + es._bl_range(st, prims, quad, gfun, 700, 2.0, h + 1, nch)
    assert np.max(np.abs(gap - ref)) > 1e-3 * np.max(np.abs(ref))
