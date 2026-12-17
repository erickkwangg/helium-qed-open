"""R3c (blind checker), run 19: SymPy identities for the mass-polarization operator p1.p2 = -grad1.grad2 on the odd-parity
P functions x1 A + x2 B of po.py (needed for YP10's ln(k0)_M, arXiv:1001.0406v2 appendix eq. label `be4`, or for ln k0 of
h(lam) = T + V + lam p1.p2 by finite differences; NOTES.md 8l). No hand algebra: each identity is checked here, with a wrong
variant that must fail. Method and helpers as derive_pe.py / derive_po.py (partials as independent symbols, chain rule, then
the frame r1 = (0, 0, a), r2 = (b, e, c)).

 (4) the scalar S form:  grad1.grad2 f = c12 f_12 + (d - r2^2)/(r2 r) f_2r - (r1^2 - d)/(r1 r) f_1r - f_rr - 2 f_r/r,
     d = r1.r2 = (r1^2 + r2^2 - r^2)/2, c12 = d/(r1 r2);
 (5) grad1.grad2 (x1 A) = x1 [grad1.grad2 A - A_r/r] + x2 [A_2/r2 + A_r/r],
     grad1.grad2 (x2 B) = x2 [grad1.grad2 B - B_r/r] + x1 [B_1/r1 + B_r/r].
With <x1 f| x1 g + x2 h> = Int f (r1^2 g + d h) (po.py), the matrix element of grad1.grad2 between F_k and F_l follows as
2 Int phi_k [r1^2 (G A - A_r/r + B_1/r1 + B_r/r) + d (A_2/r2 + A_r/r + G B - B_r/r)], G = grad1.grad2 in the S form (4),
A = phi_l, B = sign phi~_l; every term is a Hylleraas integral with indices >= -1 (to be built in code next run).
Run:  python helium/checks/r3c/derive_po_mpol.py     (prints each identity and OK, or raises)
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from derive_pe import D, R1v, R2v, X, d  # noqa: E402
from derive_po import check2, dB, diff2  # noqa: E402


def g12(expr):
    """grad1 . grad2 of an expression in A's and B's partials, by the chain rule."""
    return sum(diff2(diff2(expr, X[3 + i]), X[i]) for i in range(3))


def s_g12(part, sign_fr=1):
    """The S form (4) for a function whose partials are part(i, j, k); sign_fr = -1 is a wrong variant."""
    r1, r2, r = D
    dd = (r1 ** 2 + r2 ** 2 - r ** 2) / 2
    return (dd / (r1 * r2) * part(1, 1, 0) + (dd - r2 ** 2) / (r2 * r) * part(0, 1, 1)
            - (r1 ** 2 - dd) / (r1 * r) * part(1, 0, 1) - part(0, 0, 2) - sign_fr * 2 * part(0, 0, 1) / r)


def identities():
    r1, r2, r = D
    A, B = d(0, 0, 0), dB(0, 0, 0)
    out = [("(4) grad1.grad2 f, S form", g12(A), s_g12(d))]
    GA, GB = s_g12(d), s_g12(dB)
    for j in range(3):
        out.append((f"(5) grad1.grad2 (x1 A)_{j}", g12(R1v[j] * A),
                    R1v[j] * (GA - d(0, 0, 1) / r) + R2v[j] * (d(0, 1, 0) / r2 + d(0, 0, 1) / r)))
        out.append((f"(5) grad1.grad2 (x2 B)_{j}", g12(R2v[j] * B),
                    R2v[j] * (GB - dB(0, 0, 1) / r) + R1v[j] * (dB(1, 0, 0) / r1 + dB(0, 0, 1) / r)))
    return out


def wrong_variants():
    """Each must fail: the S form with the wrong sign of 2 f_r/r; (5) without the x2 term."""
    r1, r2, r = D
    A = d(0, 0, 0)
    return [("(4) wrong sign of 2 f_r/r", g12(A), s_g12(d, sign_fr=-1)),
            ("(5) without the x2 term", g12(R1v[0] * A), R1v[0] * (s_g12(d) - d(0, 0, 1) / r))]


def check():
    for name, lhs, rhs in identities():
        check2(name, lhs, rhs)
    failed = []
    for name, lhs, rhs in wrong_variants():
        try:
            check2(name, lhs, rhs)
        except AssertionError:
            failed.append(name)
    return failed


if __name__ == "__main__":
    print({"wrong variants rejected": check()})
