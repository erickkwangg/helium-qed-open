"""R3c (blind checker), run 15: SymPy identities for the odd-parity P (3P-odd) intermediate states of the
Bethe logarithm (NOTES.md section 6, step 3). No hand algebra: each identity below is checked here.

For an S state psi(r1, r2, r) (r = |r1 - r2|) the total momentum gives an odd-parity P function, and the
general odd-parity P function is x1 A + x2 B with A, B functions of the three distances. The code in
po.py needs, for generic A, B (their partials are independent symbols, as in derive_pe.py):

 (1) (grad1 + grad2) psi = x1 psi_1/r1 + x2 psi_2/r2           (the r12 terms cancel);
 (2) lap1 (x1 A) = x1 [lap1 A + 2 A_1/r1 + 2 A_r/r] - x2 [2 A_r/r],   lap2 (x1 A) = x1 lap2 A,
     lap2 (x2 B) = x2 [lap2 B + 2 B_2/r2 + 2 B_r/r] - x1 [2 B_r/r],   lap1 (x2 B) = x2 lap1 B,
     hence, with K0 = -(lap1 + lap2)/2 + V,
     H (x1 A + x2 B) = x1 [K0 A - A_1/r1 - A_r/r + B_r/r] + x2 [K0 B - B_2/r2 - B_r/r + A_r/r];
 (3) (grad1 + grad2) (1/r) = 0, so [H, p1 + p2] involves only the nuclear potential, and
     <p (H - E) p> = (1/2) <(grad1 + grad2)^2 V> = 2 pi Z <delta(r1) + delta(r2)>  (the delta from
     lap(1/r_a) = -4 pi delta(r_a); the vanishing of the r12 part is what is checked here).

(Here lap_a f of an S-type function is the S form of derive_pe.py, checked there as identity (0).)
Method as derive_pe.py: Cartesian derivatives by the chain rule, then the frame r1 = (0, 0, a),
r2 = (b, e, c); every coefficient of the difference must simplify to zero.
Run:  python helium/checks/r3c/derive_po.py     (prints each identity and OK, or raises)
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from derive_pe import D, R1v, R2v, X, check, d, diff, grad, lap  # noqa: E402


def dB(i, j, k):
    """Partials of the second function B (independent of A's)."""
    return sp.Symbol(f"e{i}{j}{k}")


def _is_e(s):
    n = s.name
    return len(n) == 4 and n[0] == "e" and n[1:].isdigit()


def diff2(expr, x):
    """Chain rule for expressions holding both A's partials (d_ijk) and B's (e_ijk)."""
    out = diff(expr, x)
    for s in expr.free_symbols:
        if isinstance(s, sp.Symbol) and _is_e(s):
            i, j, k = (int(ch) for ch in s.name[1:])
            out += sp.diff(expr, s) * (dB(i + 1, j, k) * sp.diff(D[0], x) + dB(i, j + 1, k) * sp.diff(D[1], x)
                                       + dB(i, j, k + 1) * sp.diff(D[2], x))
    return out


def lap2x(expr, which):
    v = X[0:3] if which == 1 else X[3:6]
    return sum(diff2(diff2(expr, q), q) for q in v)


def check2(name, lhs, rhs):
    """As derive_pe.check, with B's partials also treated as independent symbols."""
    delta = sp.expand(lhs - rhs)
    syms = sorted((s for s in delta.free_symbols if s.name[0] in "de" and len(s.name) == 4
                   and s.name[1:].isdigit()), key=lambda s: s.name)
    poly = sp.Poly(delta, *syms) if syms else None
    coeffs = poly.coeffs() if poly is not None else [delta]
    from derive_pe import FRAME
    for co in coeffs:
        z = sp.simplify(sp.together(co.subs(FRAME)))
        if z != 0:
            raise AssertionError(f"{name}: a coefficient does not vanish: {z}")
    print(f"{name}: OK")


def s_lap(f, which, part):
    """The S form of lap_a for a function whose partials are part(i, j, k)."""
    r1, r2, r = D
    if which == 1:
        c1 = (r1 ** 2 - r2 ** 2 + r ** 2) / (2 * r1 * r)
        return part(2, 0, 0) + 2 * part(1, 0, 0) / r1 + part(0, 0, 2) + 2 * part(0, 0, 1) / r \
            + 2 * c1 * part(1, 0, 1)
    c2 = (r1 ** 2 - r2 ** 2 - r ** 2) / (2 * r2 * r)
    return part(0, 2, 0) + 2 * part(0, 1, 0) / r2 + part(0, 0, 2) + 2 * part(0, 0, 1) / r - 2 * c2 * part(0, 1, 1)


def identities():
    r1, r2, r = D
    A = d(0, 0, 0)
    B = dB(0, 0, 0)
    out = []
    # (1)
    g = grad(A, 1) + grad(A, 2)
    for j in range(3):
        out.append((f"(1) ((grad1 + grad2) psi)_{j}", g[j], R1v[j] * d(1, 0, 0) / r1 + R2v[j] * d(0, 1, 0) / r2))
    # (2), component by component (x, y, z of the vector function)
    lapA1, lapA2 = s_lap(A, 1, d), s_lap(A, 2, d)
    lapB1, lapB2 = s_lap(B, 1, dB), s_lap(B, 2, dB)
    for j in range(3):
        out.append((f"(2) lap1 (x1 A)_{j}", lap(R1v[j] * A, 1),
                    R1v[j] * (lapA1 + 2 * d(1, 0, 0) / r1 + 2 * d(0, 0, 1) / r) - R2v[j] * 2 * d(0, 0, 1) / r))
        out.append((f"(2) lap2 (x1 A)_{j}", lap(R1v[j] * A, 2), R1v[j] * lapA2))
        out.append((f"(2) lap2 (x2 B)_{j}", lap2x(R2v[j] * B, 2),
                    R2v[j] * (lapB2 + 2 * dB(0, 1, 0) / r2 + 2 * dB(0, 0, 1) / r) - R1v[j] * 2 * dB(0, 0, 1) / r))
        out.append((f"(2) lap1 (x2 B)_{j}", lap2x(R2v[j] * B, 1), R2v[j] * lapB1))
        # the assembled form of H (x1 A + x2 B), V a multiplier (it cancels), kinetic part only
        lhs = -(lap2x(R1v[j] * A + R2v[j] * B, 1) + lap2x(R1v[j] * A + R2v[j] * B, 2)) / 2
        rhs = (R1v[j] * (-(lapA1 + lapA2) / 2 - d(1, 0, 0) / r1 - d(0, 0, 1) / r + dB(0, 0, 1) / r)
               + R2v[j] * (-(lapB1 + lapB2) / 2 - dB(0, 1, 0) / r2 - dB(0, 0, 1) / r + d(0, 0, 1) / r))
        out.append((f"(2) T (x1 A + x2 B)_{j}", lhs, rhs))
    # (3)
    inv_r = 1 / r
    for j in range(3):
        out.append((f"(3) ((grad1 + grad2) 1/r)_{j}", diff(inv_r, X[j]) + diff(inv_r, X[3 + j]), sp.Integer(0)))
    return out


def main():
    for name, lhs, rhs in identities():
        check2(name, lhs, rhs)


if __name__ == "__main__":
    main()
