"""H2 run 5: our own J-dependent ln[(Z alpha)^-2] terms for 1s2p 3P_J at leading and (partly) first order in 1/Z.

Exploratory (D-003). Goal (NOTES.md section 6(b)): make the 2^3P_0, 2^3P_2 comparison of c1^(7,1) with YPP23
Table 2 independent of the published fine-structure numbers that fs_log_compare.py (run 4) borrows.

SOURCE (transcribed here; arXiv:1001.5116v2 = Pachucki & Yerokhin, PRL 104, 070403 (2010), main.tex, e-print
SHA-256 4d453203669aa95172620b59482c3937dec45f432f9749fe5789dd156a8971a4, lines 240-256, eq. `E7log`):
  E7_log = ln[(Z alpha)^-2] [ <(2Z/3) i p1 x delta^3(r1) p1 . sigma1>
                              - <(1/4) (sigma1 . grad)(sigma2 . grad) delta^3(r)>
                              - <(3/2) i p1 x delta^3(r) p1 . sigma1>
                              + (8Z/3) <H_fs^(4) (E0 - H0)'^-1 [delta^3(r1) + delta^3(r2)]> ],   r = r1 - r2,
in units m alpha^7 with atomic-unit operators. H_fs^(4) is "the spin-dependent part of the Breit-Pauli Hamiltonian
(see Eq. (3) of Ref. pachucki:09:hefs)" = arXiv:0905.3046 (fine_yer_submitted.tex, e-print SHA-256
eadb5de5bab82691a3ca12c2a81a8a9291aad5eab765b9238668cfb6dd47167b): its eq. (3) (label fs2, line 183) splits
H_fs = H_fs^(4) + H_fs^(5) + ..., so H_fs^(4) is its eq. (1) (lines 152-170) with a_e = 0:
  H_fs^(4) = (1/4)[sigma1.sigma2/r^3 - 3 sigma1.r sigma2.r/r^5]
           + (Z/4)[r1 x p1 . sigma1 / r1^3 + r2 x p2 . sigma2 / r2^3]
           + 1/(4 r^3) [(sigma2 + 2 sigma1) . r x p2 - (sigma1 + 2 sigma2) . r x p1].
Reading (judgment, then checked): the operators are taken literally, electron 1 only where the formula says p1,
sigma1 (no implied sum over electrons). Check: at leading order only the first term survives (below) and the literal
reading reproduces the paper's exact Z -> infinity values in Table tab:E7 (0.003316 and 0.009947); a sum over
electrons would double them.

METHOD. Z-scaled units (Z = 1, lambda = 1/Z). The leading-order states are built explicitly: hydrogenic 1s and 2p
orbitals in Cartesian form, |3P_J M_J> = sum CG(1 M_L 1 M_S | J M_J) psi_{M_L} chi_{M_S} with
psi_M = [1s(1) 2p_M(2) - 2p_M(1) 1s(2)]/sqrt2 and the triplet spin states as 4-vectors; sigma_a as Kronecker
products. Each operator is evaluated for every M_J (they must agree: the operators are scalars).
  A = <i p1 x delta^3(r1) p1 . sigma1> = i eps_ijk int d^3r2 (d1j Psi)^+ sigma1^i (d1k Psi) at r1 = 0, with the
      s-wave cusp's gradient dropped (C4a's L = 0 rule for p1 delta^3(r1) p1; the cross product removes the s-s part
      anyway). Scales as Z^5, enters as (2Z/3) A, so it gives Z^6: A0 feeds c0 and A1 feeds c1.
  B = <(sigma1.grad)(sigma2.grad) delta^3(r)> = int d^3R sum_ij [(d_i Psi)^+ s1^i s2^j (d_j Psi) + (i <-> j)] at r = 0,
      d = d/dr at fixed R = (r1 + r2)/2 (two integrations by parts; Psi vanishes at r = 0 for a triplet). Z^5: only B0.
  C = <i p1 x delta^3(r) p1 . sigma1> = i eps_ijk int d^3R (d1j Psi)^+ sigma1^i (d1k Psi) at r1 = r2 = R. Z^5: only C0.
  D = <H_fs^(4) R0 [delta^3(r1) + delta^3(r2)]>: the one-body part of H_fs^(4) scales as Z^4, so (8Z/3) D ~ Z^6, but
      its leading coefficient D0 vanishes (shown below); D starts at Z^5 and only D1 feeds c1.
Angular integrals use the exact moments of x^a y^b z^c over the sphere; radial integrals are exact (SymPy).

FIRST ORDER of A (exact relation, checked at leading order in code): in a pure triplet with L = 1 only the
(l1, l2) = (1, 0) part of the slope of Psi at r1 = 0 contributes to the first-order cross term (the leading slope is
proportional to 1s(r2), so an l2 = 2 part integrates to zero), and that part has the leading-order spin-angle
structure. Hence A(lambda) = -(Q51(lambda)/(4 pi)) <L.S>_J through first order, with Q51 = 4 pi p1 delta^3(r1) p1 of
run 3 (q51_first_order.py: Q51_0 = 1/16, Q51_1 = -0.160 382 67, u = 2e-7). <L.S>_J = J(J+1)/2 - 2.

What is NOT done here: D1 (the first-order coefficient of the second-order term). It is printed as an unknown with
its exact coefficient, and the value the published table implies is printed as a TARGET, not a result.
"""

import argparse
import math
import pathlib
import re
import sys
import time

import numpy as np
import sympy as sp
from sympy.physics.quantum.cg import CG

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

X1, Y1, Z1, X2, Y2, Z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
RHO = sp.Symbol("rho", positive=True)
U, V, W = sp.symbols("u v w", real=True)
I = sp.I

SIG = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
ID2 = sp.eye(2)


def kron(a, b):
    return sp.kronecker_product(a, b)


SIG1 = [kron(s, ID2) for s in SIG]
SIG2 = [kron(ID2, s) for s in SIG]
# triplet spin states as 4-vectors in the basis (uu, ud, du, dd)
CHI = {1: sp.Matrix([1, 0, 0, 0]), 0: sp.Matrix([0, 1, 1, 0]) / sp.sqrt(2), -1: sp.Matrix([0, 0, 0, 1])}


def rad(x, y, z):
    return sp.sqrt(x**2 + y**2 + z**2)


def orb_1s(x, y, z):
    return sp.exp(-rad(x, y, z)) / sp.sqrt(sp.pi)


def rY1(m, x, y, z):
    """r Y_1m in Cartesian form (Condon-Shortley phases)."""
    if m == 0:
        return sp.sqrt(sp.Rational(3, 4) / sp.pi) * z
    if m == 1:
        return -sp.sqrt(sp.Rational(3, 8) / sp.pi) * (x + I * y)
    return sp.sqrt(sp.Rational(3, 8) / sp.pi) * (x - I * y)


def orb_2p(m, x, y, z):
    """R_21(r) Y_1m with R_21 = r e^(-r/2) / (2 sqrt 6) (Z = 1)."""
    return sp.exp(-rad(x, y, z) / 2) / (2 * sp.sqrt(6)) * rY1(m, x, y, z)


def spatial(M, drop_s_at_1=False):
    """psi_M(r1, r2) = [1s(1) 2p_M(2) - 2p_M(1) 1s(2)]/sqrt2.

    drop_s_at_1: the part that is linear in r1 near r1 = 0, i.e. -(1/sqrt2) (r1 Y_1M(r1)/(2 sqrt6)) 1s(r2). Its gradient
    in r1 is the regular slope of psi at r1 = 0 (e^(-r1/2) = 1 + O(r1)); the 1s(1) term's cusp gradient is dropped
    (C4a's L = 0 rule).
    """
    if drop_s_at_1:
        return -(rY1(M, X1, Y1, Z1) / (2 * sp.sqrt(6))) * orb_1s(X2, Y2, Z2) / sp.sqrt(2)
    t1 = orb_1s(X1, Y1, Z1) * orb_2p(M, X2, Y2, Z2)
    t2 = orb_2p(M, X1, Y1, Z1) * orb_1s(X2, Y2, Z2)
    return (t1 - t2) / sp.sqrt(2)


def state(J, MJ, drop_s_at_1=False):
    """|3P_J M_J> as a 4-component column of functions of (r1, r2)."""
    out = sp.zeros(4, 1)
    for ML in (-1, 0, 1):
        MS = MJ - ML
        if abs(MS) > 1:
            continue
        c = CG(1, ML, 1, MS, J, MJ).doit()
        if c == 0:
            continue
        out += c * spatial(ML, drop_s_at_1) * CHI[MS]
    return out


def dag(col):
    return col.conjugate().T


def sphere_moment(a, b, c):
    """int dOmega u^a v^b w^c over the unit sphere (exact)."""
    if a % 2 or b % 2 or c % 2:
        return sp.Integer(0)
    df = lambda n: sp.factorial2(n) if n > 0 else sp.Integer(1)  # noqa: E731
    return 4 * sp.pi * df(a - 1) * df(b - 1) * df(c - 1) / df(a + b + c + 1)


def polar(expr, x, y, z):
    """Replace every power of x^2 + y^2 + z^2 by a power of rho, then x, y, z = rho (u, v, w) (u, v, w, rho real)."""
    base = x**2 + y**2 + z**2
    e = expr.replace(lambda t: t.is_Pow and sp.expand(t.base - base) == 0, lambda t: RHO ** (2 * t.exp))
    return e.subs({x: RHO * U, y: RHO * V, z: RHO * W}, simultaneous=True)


def integrate_polar(e):
    """int d^3R of an expression already in polar form: sum of (polynomial in u, v, w) * f(rho), exactly."""
    e = sp.expand(sp.powsimp(sp.expand(e)))
    total = sp.Integer(0)
    poly = sp.Poly(e, U, V, W)
    for (a, b, c), coeff in poly.terms():
        mom = sphere_moment(a, b, c)
        if mom == 0:
            continue
        radial = sp.integrate(sp.expand(coeff * RHO**2), (RHO, 0, sp.oo))
        total += mom * radial
    return sp.nsimplify(sp.simplify(total))


def integrate_R3(expr, x, y, z):
    """int d^3R expr(x, y, z) for expr = sum of (polynomial in x, y, z, rho^k) * exp(-g rho), exactly."""
    return integrate_polar(polar(expr, x, y, z))


# ------------------------------------------------------------------ the three contact operators at leading order
def term_A(J, MJ):
    """<i p1 x delta^3(r1) p1 . sigma1>_0: slope of Psi at r1 = 0 (2p on electron 1 only), times |1s(r2)|^2 integrated."""
    psi = state(J, MJ, drop_s_at_1=True)
    grads = [psi.diff(v).subs({X1: 0, Y1: 0, Z1: 0}) for v in (X1, Y1, Z1)]
    # each component is (const) * 1s(r2): factor it out and integrate |1s(r2)|^2 = 1
    s = orb_1s(X2, Y2, Z2)
    g = [sp.simplify(gi / s) for gi in grads]
    for gi in g:
        assert all(sp.simplify(sp.diff(c, X2)) == 0 for c in gi), "slope should be const * 1s(r2)"
    val = 0
    for i in range(3):
        for j in range(3):
            for k in range(3):
                e = sp.LeviCivita(i, j, k)
                if e == 0:
                    continue
                val += I * e * (dag(g[j]) * SIG1[i] * g[k])[0, 0]
    return sp.nsimplify(sp.simplify(val))  # times int |1s(r2)|^2 d^3r2 = 1


def q51_lo(J, MJ):
    """Q51 = 4 pi p1 delta^3(r1) p1 with the same slope (C4a's L = 0 rule): 4 pi sum_k |d1k Psi(0, r2)|^2 integrated."""
    psi = state(J, MJ, drop_s_at_1=True)
    s = orb_1s(X2, Y2, Z2)
    g = [sp.simplify(psi.diff(v).subs({X1: 0, Y1: 0, Z1: 0}) / s) for v in (X1, Y1, Z1)]
    return sp.nsimplify(sp.simplify(4 * sp.pi * sum((dag(gk) * gk)[0, 0] for gk in g)))


def _at_coincidence(expr, R):
    return expr.subs({X1: R[0], Y1: R[1], Z1: R[2], X2: R[0], Y2: R[1], Z2: R[2]}, simultaneous=True)


def term_B(J, MJ):
    """<(sigma1.grad)(sigma2.grad) delta^3(r)>_0 = int d^3R sum_ij [(d_i Psi)^+ s1^i s2^j (d_j Psi) + (i<->j)], r = 0."""
    psi = state(J, MJ)
    Xs, Ys, Zs = sp.symbols("X Y Z", real=True)
    R = (Xs, Ys, Zs)
    d_rel = []
    for v1, v2 in ((X1, X2), (Y1, Y2), (Z1, Z2)):
        d_rel.append(polar(_at_coincidence((psi.diff(v1) - psi.diff(v2)) / 2, R), Xs, Ys, Zs))
    integrand = 0
    for i in range(3):
        for j in range(3):
            M = SIG1[i] * SIG2[j]
            integrand += (dag(d_rel[i]) * M * d_rel[j])[0, 0] + (dag(d_rel[j]) * M * d_rel[i])[0, 0]
    return integrate_polar(integrand)


def term_C(J, MJ):
    """<i p1 x delta^3(r) p1 . sigma1>_0 = i eps_ijk int d^3R (d1j Psi)^+ sigma1^i (d1k Psi) at r1 = r2 = R."""
    psi = state(J, MJ)
    Xs, Ys, Zs = sp.symbols("X Y Z", real=True)
    R = (Xs, Ys, Zs)
    g = [polar(_at_coincidence(psi.diff(v), R), Xs, Ys, Zs) for v in (X1, Y1, Z1)]
    integrand = 0
    for i in range(3):
        for j in range(3):
            for k in range(3):
                e = sp.LeviCivita(i, j, k)
                if e == 0:
                    continue
                integrand += I * e * (dag(g[j]) * SIG1[i] * g[k])[0, 0]
    return integrate_polar(integrand)


def norm(J, MJ):
    """<Psi|Psi> by the same R^3 machinery applied to the separable product (check of the states' normalization)."""
    psi = state(J, MJ)
    # <Psi|Psi> = sum over components of int |f|^2 d^3r1 d^3r2; the components are sums of products, so do it
    # term by term via the orbital overlaps (exact): 1s, 2p_M orthonormal.
    tot = 0
    for comp in range(4):
        f = sp.expand(psi[comp])
        tot += _overlap6(f, f)
    return sp.nsimplify(sp.simplify(tot))


def _overlap6(f, g_):
    """int f^* g over R^6 for f, g sums of products a(r1) b(r2) of the orbitals above (expanded)."""
    def split(expr):
        out = []
        for t in sp.Add.make_args(sp.expand(expr)):
            if t == 0:
                continue
            a = sp.Mul(*[fac for fac in sp.Mul.make_args(t) if fac.free_symbols & {X1, Y1, Z1}])
            b = sp.Mul(*[fac for fac in sp.Mul.make_args(t) if fac.free_symbols & {X2, Y2, Z2}])
            c = sp.Mul(*[fac for fac in sp.Mul.make_args(t) if not fac.free_symbols & {X1, Y1, Z1, X2, Y2, Z2}])
            out.append((c, a, b))
        return out
    tot = 0
    Xs, Ys, Zs = sp.symbols("X Y Z", real=True)
    for c1, a1, b1 in split(f):
        for c2, a2, b2 in split(g_):
            ia = integrate_R3((sp.conjugate(a1) * a2).subs({X1: Xs, Y1: Ys, Z1: Zs}), Xs, Ys, Zs)
            ib = integrate_R3((sp.conjugate(b1) * b2).subs({X2: Xs, Y2: Ys, Z2: Zs}), Xs, Ys, Zs)
            tot += sp.conjugate(c1) * c2 * ia * ib
    return tot


LS = {J: sp.Rational(J * (J + 1), 2) - 2 for J in (0, 1, 2)}

# hand transcription, arXiv:1001.5116v2 Table tab:E7 (same numbers as fs_log_compare.py, run 4)
ZS = list(range(2, 11))
LOG = {
    "01": [0.0011053, -0.0011490, -0.0018464, -0.0018362, -0.0015932, -0.0012877, -0.0009806, -0.0006931, -0.0004315],
    "02": [0.0010256, -0.0023658, -0.0029478, -0.0024164, -0.0015874, -0.0007315, 0.0000661, 0.0007834, 0.0014207],
}
LOG_INF_EXACT = {"01": 0.003316, "02": 0.009947}


def fit_a1(y, a0, K):
    Z = np.array(ZS, float)
    A = np.array([[1 / z**k for k in range(1, K + 1)] for z in Z])
    coef, *_ = np.linalg.lstsq(A, np.array(y) - a0, rcond=None)
    return coef[0]


# ------------------------------------------------------------------ mechanical reading of the two LaTeX sources
E7LOG_TERMS = [("+", "2Z", "3", r"i\bfp_1\times\delta^3(r_1)\bfp_1\cdot\bsigma_1"),
               ("-", "1", "4", r"(\bsigma_1\cdot\bnabla)(\bsigma_2\cdot\bnabla)\delta^3(r)"),
               ("-", "3", "2", r"i\bfp_1\times\delta^3(r)\bfp_1\cdot\bsigma_1"),
               ("+", "8Z", "3", r"H^{(4)}_{\rmfs}\frac1{(E_0-H_0)'}\bigl[\delta^3(r_1)+\delta^3(r_2)\bigr]")]
HFS_PIECES = [r"\frac{\alpha}{4\,m^2}\left(\frac{\bsigma_1\cdot\bsigma_2}{r^3}-3\,\frac{\bsigma_1\cdot\bfr\,\bsigma_2\cdot\bfr}{r^5}\right)(1+a_e)^2",
              r"{Z\alpha\over4m^2}\left[\frac{1}{r_1^3}\,\bfr_1\times\bfp_1\cdot\bsigma_1+\frac{1}{r_2^3}\,\bfr_2\times\bfp_2\cdot\bsigma_2\right](1+2a_e)",
              r"\frac{\alpha}{4\,m^2\,r^3}\biggl[\bigl[(1+2\,a_e)\,\bsigma_2+2\,(1+a_e)\,\bsigma_1\bigr]\cdot\bfr\times\bfp_2",
              r"-\bigl[(1+2\,a_e)\,\bsigma_1+2\,(1+a_e)\,\bsigma_2\bigr]\cdot\bfr\times\bfp_1\biggr]"]


def _squash(t):
    for tok in ("\\nonumber", "\\\\", "&", "\\left.", "\\right.", "\\,", "\\ ", " ", "\n"):
        t = t.replace(tok, "")
    return t


def mechanical_e7log(path):
    """Read eq. E7log (arXiv:1001.5116v2 main.tex lines 240-256) and return [(sign, numerator, denominator, operator)]."""
    lines = pathlib.Path(path).read_text().splitlines()
    block = "\n".join(lines[239:256])
    assert "\\label{E7log}" in block
    body = _squash(block).split("\\ln[(Z\\alpha)^{-2}]", 1)[1]
    terms = re.findall(r"([+-]?)(?:\\lbr)?\\frac\{(\w+)\}\{(\d+)\}(?:\\lbr)?(.*?)\\rbr", body)
    return [(sg or "+", n, d, op) for sg, n, d, op in terms]


def mechanical_hfs(path):
    """True if every piece of H_fs (arXiv:0905.3046 fine_yer_submitted.tex lines 152-170, eq. (1)) appears verbatim
    (after removing spaces) in that block."""
    lines = pathlib.Path(path).read_text().splitlines()
    block = "".join(lines[151:170]).replace(" ", "")
    assert "\\label{HSD}" in block
    return all(pc.replace(" ", "") in block for pc in HFS_PIECES)


def q51_first_order_from_output():
    txt = (HERE / "q51_first_order_output.txt").read_text()
    m = re.search(r"Q51_1 estimate (-?[0-9.]+) \(u = ([0-9.e+-]+)\)", txt)
    return float(m.group(1)), float(m.group(2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="M_J = J only (for tests)")
    ap.add_argument("--source", nargs=2, metavar=("MAIN_TEX", "HFS_TEX"),
                    help="arXiv:1001.5116v2 main.tex and arXiv:0905.3046 fine_yer_submitted.tex for the mechanical reading")
    args = ap.parse_args()
    if args.source:
        got = mechanical_e7log(args.source[0])
        want = [(sg, n, d, _squash(op)) for sg, n, d, op in E7LOG_TERMS]
        print(f"mechanical reading of eq. E7log: {got}")
        print(f"  agrees with the transcription used here (signs, coefficients, operators): {got == want}")
        print(f"mechanical reading of H_fs (arXiv:0905.3046 eq. (1)): all four pieces found verbatim: {mechanical_hfs(args.source[1])}")
    t0 = time.time()
    print("H2 run 5: J-dependent ln[(Z alpha)^-2] terms of arXiv:1001.5116v2 eq. E7log for 1s2p 3P_J. Exploratory (D-003).")
    print("Per level J, in units m alpha^7 Z^k ln[(Z alpha)^-2]; Z-scaled; <L.S>_J = -2, -1, 1 for J = 0, 1, 2.")
    res = {}
    for J in (0, 1, 2):
        mjs = [J] if args.quick else list(range(-J, J + 1))
        vals = {"norm": [], "A": [], "Q51": [], "B": [], "C": []}
        for MJ in mjs:
            vals["norm"].append(norm(J, MJ))
            vals["A"].append(term_A(J, MJ))
            vals["Q51"].append(q51_lo(J, MJ))
            vals["B"].append(term_B(J, MJ))
            vals["C"].append(term_C(J, MJ))
        for key, lst in vals.items():
            assert all(sp.simplify(x - lst[0]) == 0 for x in lst), (J, key, lst)
        res[J] = {k: v[0] for k, v in vals.items()}
        print(f"  J = {J} (M_J = {', '.join(map(str, mjs))} agree): <Psi|Psi> = {res[J]['norm']}; "
              f"A0 = {res[J]['A']}; Q51_0 = {res[J]['Q51']}; B0 = {res[J]['B']}; C0 = {res[J]['C']}")
    print(f"[{time.time() - t0:.0f} s]", file=sys.stderr)

    print("\n1. Checks of the leading-order building blocks")
    ok_rel = all(sp.simplify(res[J]["A"] + res[J]["Q51"] / (4 * sp.pi) * LS[J]) == 0 for J in res)
    print(f"  A0 = -(Q51_0/(4 pi)) <L.S>_J for every J: {ok_rel}; Q51_0 = {res[0]['Q51']} (run 3: 1/16)")
    cent = {k: sp.nsimplify(sp.simplify(sum((2 * J + 1) * res[J][k] for J in res) / 9)) for k in ("A", "B", "C")}
    print(f"  J-centroid (sum (2J+1) X_J / 9): A0 {cent['A']}, B0 {cent['B']}, C0 {cent['C']}")
    print("  D0 = 0: R0 [delta^3(r1) + delta^3(r2)] psi0 = A[w(1) 2p(2)] with w the s-wave DL function, orthogonal to 1s;")
    print("     the one-body spin-orbit operator gives zero on s waves and <1s|SO|2p> = 0, so every term of")
    print("     <SO psi0 | A[w 2p]> carries <1s|w> = 0 or a vanishing angular factor (s_hr_dl.solve_dl imposes <1s|w> = 0).")

    print("\n2. Leading order (Z^6 coefficient): (2/3) A0 per level; intervals (J, J') = E(P_J) - E(P_J')")
    lead = {J: sp.Rational(2, 3) * res[J]["A"] for J in res}
    for J in res:
        print(f"  P_{J}: (2/3) A0 = {sp.nsimplify(lead[J])} = {float(lead[J]):.7f}")
    iv0 = {"01": lead[0] - lead[1], "02": lead[0] - lead[2]}
    for k_, v in iv0.items():
        print(f"  ({k_[0]},{k_[1]}): {sp.nsimplify(v)} = {float(v):.7f}; Table tab:E7 exact Z -> inf: {LOG_INF_EXACT[k_]}"
              f" (difference {float(v) - LOG_INF_EXACT[k_]:+.1e}, printed to 6 decimals)")
    print("  (a sum over both electrons in the first term would give twice these values)")

    print("\n3. First order (Z^5 coefficient): (2/3) A1 - (1/4) B0 - (3/2) C0 + (8/3) D1 per level")
    q1, uq1 = q51_first_order_from_output()
    print(f"  A1 = -(Q51_1/(4 pi)) <L.S>_J with Q51_1 = {q1:.10f} (u = {uq1:.0e}; q51_first_order_output.txt)")
    known = {}
    for J in res:
        a1 = -q1 / (4 * math.pi) * float(LS[J])
        b0, c0 = float(res[J]["B"]), float(res[J]["C"])
        known[J] = 2 / 3 * a1 - b0 / 4 - 1.5 * c0
        print(f"  P_{J}: (2/3)A1 = {2 / 3 * a1:+.9f}, -(1/4)B0 = {-b0 / 4:+.9f}, -(3/2)C0 = {-1.5 * c0:+.9f};"
              f" sum = {known[J]:+.9f} + (8/3) D1(J)")
    iv1 = {"01": known[0] - known[1], "02": known[0] - known[2]}
    print("  intervals, known part (D1 missing):")
    for k_, v in iv1.items():
        print(f"    ({k_[0]},{k_[1]}): {v:+.7f} + (8/3)[D1(0) - D1({k_[1]})]")
    print("  TARGET (not a result): the 1/Z coefficient a1 of a fit of Table tab:E7 (a0 fixed to the exact value), and")
    print("  the D1 interval it implies; fs_log_compare.py prints the same fits")
    for K in (4, 5, 6):
        a1 = {k_: fit_a1(LOG[k_], LOG_INF_EXACT[k_], K) for k_ in LOG}
        impl = {k_: (a1[k_] - iv1[k_]) * 3 / 8 for k_ in LOG}
        print(f"    K = {K}: a1(01) = {a1['01']:+.6f}, a1(02) = {a1['02']:+.6f}; implied D1(0) - D1(1) = {impl['01']:+.6f},"
              f" D1(0) - D1(2) = {impl['02']:+.6f}")


if __name__ == "__main__":
    main()
