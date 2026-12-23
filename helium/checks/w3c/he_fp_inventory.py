"""W3c run 8: which integrals the two-electron D(psi) of NOTES.md section 16 would need on run 5's route (an inventory;
no integral is evaluated, no helium number is formed).

Section 16 writes FP <a|(H - E)|c> = Z FP <a.(x1/r1^3 + x2/r2^3) psi> - FP <a.grad_P R>, with R = (H - E) psi and
grad_P R = x1 R_1/r1 + x2 R_2/r2: two values of <V|a> for V = x1 A + x2 B,
    V1:  A = Z psi/r1^3,   B = Z psi/r2^3;          V2:  A = R_1/r1,   B = R_2/r2.
he_pl2.a_entry(A, B) gives <V|a> by run 5's route (kinetic part by parts, Breit part through the kernels 1/r and
(r1^2 - r2^2)^2/r^3). Here its integral() is replaced by a stub that only records the index classes (i, j, k, e) of
I_e(i, j, k) = Int r1^i r2^j r^k [(r1^2 - r2^2)^2/r^3 if e == 2] exp(-A r1 - B r2), so the script lists what exists and
what is new. It does not add the surface term at r1 = eps that the integration by parts drops (section 16's caution).

Routes that exist: the exact table (e = 0, i, j, k >= -1); e = 2 by the table for k >= -1 and k3_exact for k = -3
(i, j >= -1); r2_exact (k = -2, i, j >= -1); he_d2's radial route (i = -2, or i = -3 regularized, with j >= -1 and
k >= -1, e = 0); quad_I (i, j >= -2, k >= -3, finite cases only). Divergent classes need a finite part (the r1 > eps
scheme of hyd_own_d.py) and are flagged.

Run:  python helium/checks/w3c/he_fp_inventory.py [OMEGA_PSI]      (default 3)
"""
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import he_pl2 as P  # noqa: E402


def swap(f):
    """f(r2, r1, r): keys (A, B) -> (B, A), monomials (p, q, s) -> (q, p, s)."""
    return {(b, a): {(q, p, s): v for (p, q, s), v in m.items()} for (a, b), m in f.items()}


def residual(psi, L1, E, Z=2):
    """R = (H - E) psi = -(1/2)(lap1 + lap2) psi + (-Z/r1 - Z/r2 + 1/r - E) psi, as a function (fmpq coefficients;
    E rounded to a 60-digit rational). For the antisymmetric psi, lap2 psi = -(lap1 psi) swapped."""
    from fractions import Fraction
    Eq = Fraction(P.mp.nstr(E, 60))
    L2 = P.fscale(swap(L1), -1)
    out = P.fscale(P.fadd(L1, L2), P.Q(-1, 2))
    out = P.fadd(out, P.fmulmono(psi, P.mono(-1, 0, 0)), -Z)
    out = P.fadd(out, P.fmulmono(psi, P.mono(0, -1, 0)), -Z)
    out = P.fadd(out, P.fmulmono(psi, P.mono(0, 0, -1)))
    out = P.fadd(out, psi, P.Q(-Eq.numerator, Eq.denominator))
    return P.clean(out)


def classify(i, j, k, e):
    if e == 0 and i >= -1 and j >= -1 and k >= -1:
        return "table"
    if e == 2 and i >= -1 and j >= -1 and k in (-3,) + tuple(range(-1, 40)):
        return "table/k3_exact"
    if e == 0 and k == -2 and i >= -1 and j >= -1:
        return "r2_exact"
    if e == 2 and k == -2 and i >= -1 and j >= -1:
        return "r2_exact"
    if e == 0 and i in (-2, -3) and j >= -1 and k >= -1:
        return "radial route (i = -3 regularized)" if i == -3 else "radial route"
    if i >= -2 and j >= -2 and k >= -3:
        return "quad_I if finite"
    return "NEW"


def inventory(omega_psi=3):
    basis, xs, E = P.solve_psi(omega_psi)
    psi, L1, u, w = P.psi_functions(basis, xs)
    saved = dict(P.PSI_FN)                                # restored at the end: other code registers its own
    for name, g in (("L1", L1), ("u", u), ("w", w), ("upw", P.fadd(u, w)), ("umw", P.fadd(u, w, -1))):
        P.register(name, P.clean(g))
    seen = Counter()
    real = P.integral

    def stub(i, j, k, e, A, B):
        # the radial route needs j >= -1; a class with j < -1 and i >= -1 is the mirror image of one with i < -1
        seen[(i, j, k, e) if i <= j else (j, i, k, e)] += 1
        return P.mp.mpf(0)
    P.integral = stub
    try:
        R = residual(psi, L1, E)
        out = {}
        for label, A, B in (("V1 = Z (x1/r1^3 + x2/r2^3) psi", P.fmulmono(psi, P.mono(-3, 0, 0)),
                             P.fmulmono(psi, P.mono(0, -3, 0))),
                            ("V2 = grad_P R", P.fmulmono(P.fd1(R), P.mono(-1, 0, 0)),
                             P.fmulmono(P.fd2(R), P.mono(0, -1, 0)))):
            seen.clear()
            P.contracted.cache_clear()
            P.a_entry(P.clean(A), P.clean(B))
            out[label] = Counter({key: n for key, n in seen.items()})
    finally:
        P.integral = real
        P.PSI_FN.clear()
        P.PSI_FN.update(saved)
        P.contracted.cache_clear()
    return out


def main():
    om = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    print(f"W3c run 8: index classes (i, j, k, e) that he_pl2.a_entry would request for the two vectors of section 16's "
          f"split, psi at omega = {om} (stubbed; no integral evaluated). Mirror classes are folded (i <= j).")
    for label, cnt in inventory(om).items():
        groups = Counter()
        for (i, j, k, e), n in cnt.items():
            groups[(classify(i, j, k, e), min(i, -1), k if k < -1 else ">= -1", e)] += n
        print(f"\n{label}: {sum(cnt.values())} requests, {len(cnt)} distinct (i, j, k, e)")
        for (route, imin, k, e), n in sorted(groups.items(), key=lambda t: (t[0][0], t[0][1], str(t[0][2]), t[0][3])):
            print(f"  {route:38s} i {'<= -1' if imin == -1 else imin}  k {k}  e {e}: {n}")
        new = sorted({key for key in cnt if classify(*key) == "NEW"})
        lows = sorted({(i, k, e) for (i, j, k, e) in new})
        print(f"  NEW classes by (min(i, j), k, e): {lows}")


if __name__ == "__main__":
    main()
