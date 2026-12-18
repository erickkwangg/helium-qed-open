"""R3c (blind checker), run 31: E_i's derivative on subsets of one stored basis (for a rule for E_i; NOTES.md 8bu to 8bw).

EIBordered(prims, x, x1, E, k) builds, once, the exact S, H, T and p1.p2 matrices on the primitives `prims` (recoil4.build_HST,
mpol.build_P; psi's primitives first, x and x1 its coefficient strings and its first-order change under P^2/2, as in
ei_trial1.py), and u = S x^, u1 = S x1^ on the whole basis. solve(idx, pairs) then gives, for the response subset idx and each
(b, b1) pair (b: E'_A's source h, b1: h1 = D62 psi + R psi1, both on the whole basis), the bordered value g = b^T c of
A c + mu u = b, u^T c = 0 (A = E S - H on idx) and dg/dlambda = src + res + proj (ei_deriv's formula, NOTES.md 8bq):
src = 2 b1^T c, res = c^T (K - k S) c, proj = -2 mu u1^T c, K = T + p1.p2. All in arb at `prec` bits (320, as E'_A's rules).
It is the ea_cond.Bordered of rule EA-5 with the derivative added, and on the full basis it is ei_trial1.py's point (tested).
No helium number here.
"""
import os
import sys

import flint
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import mpol  # noqa: E402
import recoil4  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402


def _arb(v):
    if isinstance(v, str):
        return flint.arb(v)
    return flint.arb(np.format_float_positional(v, precision=30, unique=False))


class EIBordered:
    def __init__(self, prims, x, x1, E, k, prec=320, matrices=None, N=None):
        """x, x1: coefficient strings on psi's primitives (the first len(x) of prims); E, k: strings.
        matrices: (H, S, T, P) as fmpq matrices or float arrays, to skip the build (tests; then prims may be None and N given)."""
        flint.ctx.prec = prec
        self.prec = prec
        N = len(prims) if prims is not None else N
        if matrices is None:
            basis = [Primitive(a, b, c, to_fmpq(al), to_fmpq(be)) for a, b, c, al, be in prims]
            H, S, T = recoil4.build_HST(basis)
            P = mpol.build_P(basis, True)
        else:
            H, S, T, P = matrices
        conv = lambda M: flint.arb_mat(M.tolist()) if isinstance(M, np.ndarray) else flint.arb_mat(M)  # noqa: E731
        Sa, Ha = conv(S), conv(H)
        Ka = conv(T) + conv(P)
        self.x1_strings = list(x1)
        two_pi2 = 2 * flint.arb.pi() ** 2
        xp = flint.arb_mat([[_arb(v)] for v in list(x) + ["0"] * (N - len(x))])
        x1p = flint.arb_mat([[_arb(v)] for v in list(x1) + ["0"] * (N - len(x1))])
        scale = 1 / (two_pi2 * (xp.transpose() * Sa * xp)[0, 0]).sqrt()
        self.xhat, self.x1hat = xp * scale, x1p * scale
        self.k = flint.arb(k)
        self.A = (Sa * flint.arb(E) - Ha) * two_pi2
        self.u = Sa * self.xhat * two_pi2
        self.u1 = Sa * self.x1hat * two_pi2
        self.Kd = (Ka - Sa * self.k) * two_pi2
        self.N = N

    def first(self, b, b1):
        """(x^T b, F1 = x^T b1 + x1^T b) on the whole basis (NOTES.md 8bu)."""
        flint.ctx.prec = self.prec
        ba = flint.arb_mat([[_arb(v)] for v in b])
        b1a = flint.arb_mat([[_arb(v)] for v in b1])
        f0 = (self.xhat.transpose() * ba)[0, 0]
        f1 = (self.xhat.transpose() * b1a)[0, 0] + (self.x1hat.transpose() * ba)[0, 0]
        return float(f0.mid()), float(f1.mid())

    def solve(self, idx, pairs):
        """[{g, mu, src, res, proj, d}] for each (b, b1) pair on the response subset idx (all if None)."""
        flint.ctx.prec = self.prec
        idx = list(range(self.N)) if idx is None else list(idx)
        n, m = len(idx), len(pairs)
        M = flint.arb_mat(n + 1, n + 1)
        Kd = flint.arb_mat(n, n)
        u1 = flint.arb_mat(n, 1)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                M[p, q] = self.A[i, j]
                Kd[p, q] = self.Kd[i, j]
            M[p, n] = self.u[i, 0]
            M[n, p] = self.u[i, 0]
            u1[p, 0] = self.u1[i, 0]
        rhs = flint.arb_mat(n + 1, m)
        B, B1 = flint.arb_mat(n, m), flint.arb_mat(n, m)
        for col, (b, b1) in enumerate(pairs):
            for p, i in enumerate(idx):
                rhs[p, col] = B[p, col] = _arb(b[i])
                B1[p, col] = _arb(b1[i])
        sol = M.solve(rhs, nonstop=True)
        C = flint.arb_mat(n, m)
        for p in range(n):
            for col in range(m):
                C[p, col] = sol[p, col]
        G, SRC, RES, U1C = B.transpose() * C, B1.transpose() * C, C.transpose() * (Kd * C), u1.transpose() * C
        out = []
        f = lambda z: float(z.mid())  # noqa: E731
        for col in range(m):
            mu = sol[n, col]
            src, res, proj = 2 * SRC[col, col], RES[col, col], -2 * mu * U1C[0, col]
            out.append({"g": f(G[col, col]), "mu": f(mu), "src": f(src), "res": f(res), "proj": f(proj),
                        "d": f(src + res + proj)})
        return out
