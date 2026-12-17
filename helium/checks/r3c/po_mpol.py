"""R3c (blind checker), run 19: the mass-polarization operator p1.p2 = -grad1.grad2 in po.py's odd-parity P basis, exactly
(rationals over pi^2, as po.build_matrices), for ln k0 of h(lam) = T + V + lam p1.p2 (YP10's ln(k0)_M, arXiv:1001.0406v2
appendix eq. label `be4`; NOTES.md 8l). The formulas are identities (4) and (5) of derive_po_mpol.py (SymPy):

    grad1.grad2 (x1 A + x2 B) = x1 [G A - A_r/r + B_1/r1 + B_r/r] + x2 [A_2/r2 + A_r/r + G B - B_r/r],
    G f = c12 f_12 + (d - r2^2)/(r2 r) f_2r - (r1^2 - d)/(r1 r) f_1r - f_rr - 2 f_r/r,   d = r1.r2,  c12 = d/(r1 r2),

so with <x1 f| x1 g + x2 h> = Int f (r1^2 g + d h):  <x1 phi| grad1.grad2 (x1 g)> = Int phi Y1(g),
Y1(g) = r1^2 (G g - g_r/r) + d (g_2/r2 + g_r/r), and <x1 phi| grad1.grad2 (x2 g)> = Int phi Y2(g),
Y2(g) = r1^2 (g_1/r1 + g_r/r) + d (G g - g_r/r). The matrix is built from this non-symmetric form; its exact symmetry is a test.
"""
import os
import sys

import flint

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

from pe import d1, d2, dr, lin, mono, mul  # noqa: E402
from po import DOT, R1SQ, Elements  # noqa: E402

C12 = mul(DOT, mono(-1, -1, 0))                                       # d/(r1 r2)
K2R = mul(lin((1, DOT), (-1, mono(0, 2, 0))), mono(0, -1, -1))       # (d - r2^2)/(r2 r)
K1R = mul(lin((1, mono(2, 0, 0)), (-1, DOT)), mono(-1, 0, -1))       # (r1^2 - d)/(r1 r)


def g_action(prim):
    """G g and g's first partials (monomials times g's exponential)."""
    al, be = prim.alpha, prim.beta
    f = mono(prim.a, prim.b, prim.c)
    f1, f2, fr = d1(f, al), d2(f, be), dr(f)
    G = lin((1, mul(C12, d2(f1, be))), (1, mul(K2R, dr(f2))), (-1, mul(K1R, dr(f1))), (-1, dr(fr)),
            (-2, mul(fr, mono(0, 0, -1))))
    return G, f1, f2, fr


def y1_action(prim):
    G, f1, f2, fr = g_action(prim)
    fr_r = mul(fr, mono(0, 0, -1))
    return lin((1, mul(R1SQ, lin((1, G), (-1, fr_r)))), (1, mul(DOT, lin((1, mul(f2, mono(0, -1, 0))), (1, fr_r)))))


def y2_action(prim):
    G, f1, f2, fr = g_action(prim)
    fr_r = mul(fr, mono(0, 0, -1))
    return lin((1, mul(R1SQ, lin((1, mul(f1, mono(-1, 0, 0))), (1, fr_r)))), (1, mul(DOT, lin((1, G), (-1, fr_r)))))


def build_P(basis, sign=-1, upper_only=False):
    """Exact <F_k| p1.p2 |F_l> / pi^2 (flint.fmpq_mat) for F_k = x1 phi_k + sign x2 phi_k(2, 1); p1.p2 = -grad1.grad2."""
    max_power = max(f.a + f.b + f.c for f in basis) + 2
    el = Elements(max_power)
    n = len(basis)
    sw = [g.swapped() for g in basis]
    y_l = [y1_action(g) for g in basis]
    y_t = [y2_action(g) for g in sw]
    P = flint.fmpq_mat(n, n)
    for i, f in enumerate(basis):
        for j in range(i if upper_only else 0, n):
            v = -2 * (el.integral(f, y_l[j], basis[j]) + sign * el.integral(f, y_t[j], sw[j]))
            P[i, j] = v
            if upper_only:
                P[j, i] = v
    return P


