"""R3c (blind checker), run 17: the mass-polarization operator p1.p2 = -grad1.grad2 in the S-state Hylleraas basis of the
shared S8 solver, exactly (rationals from the S7 integrals). Groundwork for the recoil rows; nothing here is a value.

For primitives f = r1^a r2^b r12^c exp(-alpha r1 - beta r2) and g (primed), <f| p1.p2 |g> = Int grad1 f . grad2 g, with the
formula checked in SymPy by derive_mpol.py. Each factor is a Laurent polynomial in r1, r2, r12, multiplied out here, so no term
is expanded by hand:

    grad1 f . grad2 g / (f g) = F1 G2 K1 - F1 G12 K2 + F12 G2 K3 - F12 G12,
    F1 = a/r1 - alpha, G2 = b'/r2 - beta', F12 = c/r12, G12 = c'/r12,
    K1 = (r1^2 + r2^2 - r12^2)/(2 r1 r2), K2 = (r1^2 - r2^2 + r12^2)/(2 r1 r12), K3 = (r1^2 - r2^2 - r12^2)/(2 r2 r12).

Matrices follow the solver's convention (the common factor 2 pi^2 and the factor 2 of the symmetrization dropped), so
x^T P x / x^T S x is <p1.p2> for the solver's vector x.

Run from the repository root:  python helium/checks/r3c/mpol.py OMEGA   (<p1.p2> for psi = S(OMEGA) from cache/2S3_single_OMEGA.json)
"""
import json
import os
import sys
import time

import flint

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

from solver import Primitive, _Elements, build_matrices  # noqa: E402
from integrals import to_fmpq  # noqa: E402

Q = flint.fmpq
HALF = Q(1, 2)


def _mul(p, q):
    out = {}
    for (a, b, c), v in p.items():
        for (a2, b2, c2), v2 in q.items():
            k = (a + a2, b + b2, c + c2)
            out[k] = out.get(k, Q(0)) + v * v2
    return {k: v for k, v in out.items() if v != 0}


def _add(*ps):
    out = {}
    for sgn, p in ps:
        for k, v in p.items():
            out[k] = out.get(k, Q(0)) + sgn * v
    return {k: v for k, v in out.items() if v != 0}


K1 = _mul({(2, 0, 0): HALF, (0, 2, 0): HALF, (0, 0, 2): -HALF}, {(-1, -1, 0): Q(1)})
K2 = _mul({(2, 0, 0): HALF, (0, 2, 0): -HALF, (0, 0, 2): HALF}, {(-1, 0, -1): Q(1)})
K3 = _mul({(2, 0, 0): HALF, (0, 2, 0): -HALF, (0, 0, 2): -HALF}, {(0, -1, -1): Q(1)})


def kernel(f, g):
    """The Laurent polynomial grad1 f . grad2 g / (f g) for primitives f, g."""
    F1 = {k: v for k, v in {(-1, 0, 0): Q(f.a), (0, 0, 0): -f.alpha}.items() if v != 0}
    G2 = {k: v for k, v in {(0, -1, 0): Q(g.b), (0, 0, 0): -g.beta}.items() if v != 0}
    F12 = {(0, 0, -1): Q(f.c)} if f.c else {}
    G12 = {(0, 0, -1): Q(g.c)} if g.c else {}
    return _add((1, _mul(_mul(F1, G2), K1)), (-1, _mul(_mul(F1, G12), K2)), (1, _mul(_mul(F12, G2), K3)),
                (-1, _mul(F12, G12)))


def pair(f, g, elements):
    """Int grad1 f . grad2 g / pi^2 (exact)."""
    I = elements.table(f.alpha + g.alpha, f.beta + g.beta).value
    A, B, C = f.a + g.a, f.b + g.b, f.c + g.c
    tot = Q(0)
    for (p, q, s), v in kernel(f, g).items():
        if min(A + p, B + q, C + s) < -1:
            raise ValueError(f"index below -1: {(A + p, B + q, C + s)} for {f}, {g}")
        tot += v * I(A + p, B + q, C + s)
    return tot


def build_P(basis, triplet, check_symmetry=False):
    """The p1.p2 matrix (fmpq_mat) for the symmetrized basis, in the solver's convention. With check_symmetry, also
    the matrix from the other order of integration by parts (Int grad2 f . grad1 g), which must be equal."""
    sign = -1 if triplet else 1
    max_power = max(f.a + f.b + f.c for f in basis)
    el = _Elements(max_power + 1)
    n = len(basis)
    P = flint.fmpq_mat(n, n)
    P2 = flint.fmpq_mat(n, n) if check_symmetry else None
    for i, f in enumerate(basis):
        for j in range(i if not check_symmetry else 0, n):
            g = basis[j]
            v = pair(f, g, el) + sign * pair(f, g.swapped(), el)
            P[i, j] = v
            if not check_symmetry:
                P[j, i] = v
            else:
                P2[i, j] = pair(g, f, el) + sign * pair(g.swapped(), f, el)
    return (P, P2) if check_symmetry else P


def load_psi(omega, kind="single"):
    with open(os.path.join(HERE, "cache", f"2S3_{kind}_{omega}.json")) as fh:
        d = json.load(fh)
    prims = [Primitive(a, b, c, to_fmpq(al), to_fmpq(be)) for a, b, c, al, be in d["primitives"]]
    return prims, d


def expectation(omega, kind="single", prec=512):
    """<p1.p2> of psi = 2³S on the cached basis S(omega), with S rebuilt exactly and x from the cache (40 digits)."""
    prims, d = load_psi(omega, kind)
    t0 = time.time()
    _, S = build_matrices(prims, 2, triplet=True)
    P = build_P(prims, triplet=True)
    flint.ctx.prec = prec
    x = flint.arb_mat([[flint.arb(v)] for v in d["x"]])
    num = (x.transpose() * flint.arb_mat(P) * x)[0, 0]
    den = (x.transpose() * flint.arb_mat(S) * x)[0, 0]
    return num / den, {"N": len(prims), "seconds": round(time.time() - t0, 1), "energy": d["energy"]}


if __name__ == "__main__":
    om = int(sys.argv[1])
    v, info = expectation(om)
    print(om, v.str(25, radius=False), info)
