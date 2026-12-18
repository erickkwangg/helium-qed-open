"""R3c (blind checker), run 30: which H_R acts on G'(P^2/2)phi in the second term of PYP16's E_i (NOTES.md 7c, 8bp).

PYP16 = arXiv:1610.04060v1 (`herecoil.tex`). Eq. label `59`: H_A^M = H_R^M + {H_M - E_M, Q_M} with
  Q_M = -(1/4)[Z/r1 + Z/r2 - 2/r - 3(m/M)(Z/r1 + Z/r2)],  so  Q = -(Z/4)(1/r1 + 1/r2) + 1/(2r),  d_M Q = (3Z/4)(1/r1 + 1/r2);
`48`: H_A^M = -(p1^4 + p2^4)/8 + (Z pi/2)[delta(r1) + delta(r2)] - p1^i V^ij(r) p2^j - Z (m/M) sum_a p_a^i V^ij(r_a) P^j;
`61`: H_R phi = {-(E - V)^2/2 - (Z/4) r1.grad1/r1^3 - (Z/4) r2.grad2/r2^3 + (1/4) lap1 lap2 - p1^i V^ij(r) p2^j} phi;
`62`: d_M H_R phi = {(E - V)(P^2/2 - <P^2/2>) + (3Z/4) r1.grad2/r1^3 + (3Z/4) r2.grad1/r2^3 - Z sum_a p_a^i V^ij(r_a) P^j} phi;
V = -Z/r1 - Z/r2 + 1/r (`63`), V^ij(x) = (delta^ij + x^i x^j/x^2)/(2x) (`64`), P = p1 + p2 (source line 600, before `47`;
runs 29 and 30 had P = -(p1 + p2), corrected in run 31, NOTES.md 8bu), H_M = H + (m/M) P^2/2.

Notation: lambda = m/M, K = P^2/2, k = <K> = d_M E, H - E = T - W with T = -(lap1 + lap2)/2 and W = E - V;
O = H_A - {H - E, Q} (the operator of `59` at lambda = 0); R = the differential expression of `61`;
dO = d/dlambda of the operator O_lambda = H_A^lambda - {H_lambda - E_lambda, Q_lambda}:
  dO = d_M H_A - {K - k, Q} - {H - E, d_M Q};
D62 = the differential expression of `62`; L0 = (T + W)/2 + 2Q.

Identities proved here, pointwise (r1, r2, r != 0), for an arbitrary function f of the six coordinates:
 (I)  O f - R f = -L0 (H - E) f;
 (II) dO f - D62 f = -L0 (K - k) f - [2 d_M Q - (K - k)/2] (H - E) f.
Consequence, for the eigenstate phi and its first-order change phi1 = G'(K - k) phi, (H - E) phi1 = -(K - k) phi:
  d/dlambda (H_R^lambda phi_lambda) = dO phi + O phi1 = D62 phi + R phi1
  (by (I) on phi1 and (II) on phi: the L0 terms cancel and (H - E) phi = 0).
So eq. `62` as printed is the derivative of the expression `61` (not of the operator `59`, whose derivative on phi differs from
D62 phi by -L0 (K - k) phi): the second and third terms of `Ei` add up to the derivative of H_R^M phi_M only if the middle H_R of
the second term acts as the expression `61` on G'(P^2/2) phi. With the operator `59` there, E_i would change by
2<H_R G' (O - R) G'(P^2/2) phi> = 2<H_R G' L0 (P^2/2 - d_M E) phi>.
Also shown: with lambda's first order, R_lambda = R + lambda D62 obeys (I) with L_lambda = -[(T + W_lambda - lambda K)/2 + 2 Q_lambda]
(W_lambda = E + lambda k - V), i.e. (I) and (II) together are (I) for the moving-nucleus problem.

Not covered: the delta-function terms at the nuclei (distributions), which a pointwise identity cannot see. For the triplet the
electron-electron delta vanishes; the nuclear ones are PYP16's own regularization, taken as printed (as P06's `11` was for E'_A).

Method: r1, r2, r are symbols R1, R2, R12 with the chain rule dR1/dx1 = x1/R1 etc.; f is an undefined function of the six
coordinates (its derivatives are independent). The difference of the two sides is expanded, split by f's derivatives, and each
coefficient's numerator reduced modulo R_a^2 = s_a (s1 = x1^2 + y1^2 + z1^2 etc.); it must be the zero polynomial. The reduced
numerator is linear in each R_a, and 1, R1, R2, R12 and their products are linearly independent over the rational functions of the
coordinates, so a zero function gives a zero polynomial and the test is exact.
Controls (each must fail): (I) with L0's 2Q replaced by Q; (II) with d_M Q = 0 (Q_M without its recoil part); (II) without the
-L0 (K - k) f term (the reading that `62` is dO phi).

Run:  python helium/checks/r3c/derive_ei_7c.py      (prints each identity and OK, or raises)
"""
import sys
import time

import sympy as sp

X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
x1, y1, z1, x2, y2, z2 = X
R1, R2, R12 = sp.symbols("R1 R2 R12", positive=True)
Z, E, k = sp.symbols("Z E k")
f = sp.Function("f")(*X)

S = {R1: x1 ** 2 + y1 ** 2 + z1 ** 2, R2: x2 ** 2 + y2 ** 2 + z2 ** 2,
     R12: (x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2}
V1 = sp.Matrix([x1, y1, z1])
V2 = sp.Matrix([x2, y2, z2])
V12 = V1 - V2
_dR = {R1: [x1 / R1, y1 / R1, z1 / R1, 0, 0, 0],
       R2: [0, 0, 0, x2 / R2, y2 / R2, z2 / R2],
       R12: [(x1 - x2) / R12, (y1 - y2) / R12, (z1 - z2) / R12,
             -(x1 - x2) / R12, -(y1 - y2) / R12, -(z1 - z2) / R12]}


def D(u, j):
    """Total derivative along coordinate j (0..5); the distances by the chain rule, f's derivatives as SymPy's."""
    out = sp.diff(u, X[j])
    for R in (R1, R2, R12):
        dr = _dR[R][j]
        if dr != 0:
            out += sp.diff(u, R) * dr
    return out


def lap(u, a):
    js = range(3) if a == 1 else range(3, 6)
    return sum(D(D(u, j), j) for j in js)


def T(u):
    return -(lap(u, 1) + lap(u, 2)) / 2


def Kop(u):
    """P^2/2 = -(grad1 + grad2)^2/2."""
    return -sum(D(D(u, j), j) + 2 * D(D(u, j), j + 3) + D(D(u, j + 3), j + 3) for j in range(3)) / 2


V = -Z / R1 - Z / R2 + 1 / R12
W = E - V
Q = -(Z / 4) * (1 / R1 + 1 / R2) + 1 / (2 * R12)
DQ = sp.Rational(3, 4) * Z * (1 / R1 + 1 / R2)


def HmE(u):
    return T(u) - W * u


def vij(vec, R):
    return (sp.eye(3) + vec * vec.T / R ** 2) / (2 * R)


def breit(u):
    """-p1^i V^ij(r) p2^j u = +grad1^i [V^ij(r) grad2^j u]  (p = -i grad)."""
    M = vij(V12, R12)
    return sum(D(M[i, j] * D(u, 3 + j), i) for i in range(3) for j in range(3))


def recoil(u):
    """-Z sum_a p_a^i V^ij(r_a) P^j u = +Z sum_a grad_a^i [V^ij(r_a)(grad1 + grad2)^j u]  (P = p1 + p2, PYP16's definition before
    `47`; runs 29 and 30 had P = -(p1 + p2) and the sign -Z here, corrected in run 31, NOTES.md 8bu. The term enters dO and D62 alike,
    so (I) and (II) hold with either sign.)"""
    out = 0
    for vec, R, off in ((V1, R1, 0), (V2, R2, 3)):
        M = vij(vec, R)
        out += sum(D(M[i, j] * (D(u, j) + D(u, 3 + j)), off + i) for i in range(3) for j in range(3))
    return Z * out


def rdot(vec, R, u, off):
    """(vec . grad_{electron at offset off} u) / R^3."""
    return sum(vec[i] * D(u, off + i) for i in range(3)) / R ** 3


def O(u):
    """The operator of `59` at lambda = 0 (pointwise part of H_A, no delta terms)."""
    HA = -(lap(lap(u, 1), 1) + lap(lap(u, 2), 2)) / 8 + breit(u)
    return HA - HmE(Q * u) - Q * HmE(u)


def Rexpr(u):
    """The expression of `61`."""
    return (-W ** 2 * u / 2 - (Z / 4) * rdot(V1, R1, u, 0) - (Z / 4) * rdot(V2, R2, u, 3)
            + lap(lap(u, 2), 1) / 4 + breit(u))


def dO(u, dq=DQ):
    Ku = Kop(u) - k * u
    return recoil(u) - (Kop(Q * u) - k * Q * u) - Q * Ku - HmE(dq * u) - dq * HmE(u)


def D62(u):
    return (W * (Kop(u) - k * u) + sp.Rational(3, 4) * Z * rdot(V1, R1, u, 3)
            + sp.Rational(3, 4) * Z * rdot(V2, R2, u, 0) + recoil(u))


def L0(g, qfac=2):
    return (T(g) + W * g) / 2 + qfac * Q * g


def residual_I(control=None):
    qfac = 1 if control == "halfQ" else 2
    return O(f) - Rexpr(f) + L0(HmE(f), qfac)


def residual_II(control=None):
    dq = 0 if control == "noDQ" else DQ
    g = HmE(f)
    out = dO(f, dq) - D62(f) + 2 * dq * g - (Kop(g) - k * g) / 2
    if control != "noL0":
        out += L0(Kop(f) - k * f)
    return out


def _reduce(num):
    for R in (R1, R2, R12):
        num = sp.rem(sp.expand(num), R ** 2 - S[R], R)
    return sp.expand(num)


def vanishes(expr):
    """True if expr is zero for every f: each coefficient of f's derivatives reduces to the zero polynomial."""
    expr = sp.expand(expr)
    atoms = sorted(expr.atoms(sp.Derivative), key=sp.default_sort_key) + [f]
    gs = sp.symbols(f"g0:{len(atoms)}")
    e2 = sp.expand(expr.xreplace(dict(zip(atoms, gs))))
    if e2 == 0:
        return True
    for co in sp.Poly(e2, *gs).coeffs():
        num, _ = sp.fraction(sp.together(co))
        if _reduce(num) != 0:
            return False
    return True


def identities():
    return [("(I) O f - R f + L0 (H - E) f = 0", residual_I),
            ("(II) dO f - D62 f + L0 (K - k) f + [2 dQ - (K - k)/2](H - E) f = 0", residual_II)]


CONTROLS = [("(I) with L0's 2Q replaced by Q", residual_I, "halfQ"),
            ("(II) with d_M Q = 0", residual_II, "noDQ"),
            ("(II) without -L0 (K - k) f (eq. 62 read as dO phi)", residual_II, "noL0")]


def main():
    for name, fn in identities():
        t0 = time.time()
        if not vanishes(fn()):
            raise AssertionError(f"{name}: does not vanish")
        print(f"{name}: OK ({time.time() - t0:.1f} s)")
        sys.stdout.flush()
    for name, fn, control in CONTROLS:
        t0 = time.time()
        if vanishes(fn(control)):
            raise AssertionError(f"control {name} passed")
        print(f"control {name}: fails, as it must ({time.time() - t0:.1f} s)")
        sys.stdout.flush()


if __name__ == "__main__":
    main()
