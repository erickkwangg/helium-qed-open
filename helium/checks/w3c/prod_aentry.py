"""W3c run 12: an independent check of the a and b entries of the x1/r1 functions (he_x1r1.py) on product states.
No helium number: the states are products of two s orbitals with no electron correlation. NOTES.md section 20.

Run 11 added functions F = x1 phi - x2 phi~ with phi = r1^-1 r2^b exp(-zeta r1 - beta r2) to the 3Po basis and took
their entries a_m = <F_m| a> from he_pl2.a_vector, whose kinetic part rests on an integration by parts (no surface term
claimed at r1 = 0) and whose Breit part rests on the Sack-monopole quadrature of he_pl2.integral. NOTES.md section 19
left both unchecked for these functions. Here, for psi = phi_A(r1) phi_B(r2) - phi_B(r1) phi_A(r2) (any two s orbitals,
c = 0) and any F with c = 0, the same entries come by a different route:

* kinetic part, a_kin = -1/2 (grad1 lap1 + grad2 lap2) psi, taken directly (no integration by parts): with
  G(r1, r2) = r1 phi(r1, r2) and D_X = d/dr (phi_X'' + 2 phi_X' / r), the cross terms r1-hat . r2-hat average to zero
  and the two halves of F add, so
      <F| a_kin> / pi^2 = -16 (K_A L_B - K_B L_A),   K_X = Int_0^inf r^2 G_1(r) D_X(r) dr,  L_X = Int_0^inf r^2 G_2(r) phi_X(r) dr,
  where G(r1, r2) = G_1(r1) G_2(r2); every integral is exact (SymPy, rationals).
* b_m = <F_m| (grad1 + grad2) psi> / pi^2 = 32 (M_A L_B - M_B L_A),  M_X = Int_0^inf r^2 G_1(r) phi_X'(r) dr  (exact).
* Breit part, 1/2 <F| B v> with B^ij = delta^ij / r + r^i r^j / r^3, v = (grad1 + grad2) psi = r1-hat psi_1 + r2-hat psi_2:
  in Hylleraas coordinates (r1, r2, r = r12), d3r1 d3r2 = 8 pi^2 r1 r2 r dr1 dr2 dr, the vectors written with
  mu = (r1^2 + r2^2 - r^2) / (2 r1 r2):  F.v = G1 psi_1 - G2 psi_2 + mu (G1 psi_2 - G2 psi_1),
  F.r_vec = G1 (r1 - r2 mu) - G2 (r1 mu - r2),  v.r_vec = psi_1 (r1 - r2 mu) + psi_2 (r1 mu - r2)  (G1 = G(r1, r2),
  G2 = G(r2, r1)). The r integral is done exactly (only r^(2m), m >= -1, appear), separately for r1 < r2 and r1 > r2;
  the rest by a 2D tanh-sinh quadrature in (t, R) with the smaller radius = t R. he_pl2 instead averages over angles
  first (Sack) and splits B v into (A+B)(u+w) Dl^2 / r^3 and two more terms.

The orbitals: '1s2s' is hydrogenic 1s and 2s for Z = 2 (unnormalized: e^(-2r), (1 - r) e^(-r)); 'mixed' is two
arbitrary s orbitals with phi(0) != 0, (1 + r/3) e^(-5r/2) and (2 - r + r^2/4) e^(-4r/5). The functions: run 11's 12
(zeta 3, 6; beta 4/5, 5/2; b = 1, 2, 3), the steepest zeta of its ladders (640, 5120) with b = 1, and four old
functions (a = 0, 1, c = 0) as a control. Every number printed is a check of code, not an estimate of anything physical.

Part 2. Helium's psi has powers of r12, which part 1's states lack. With them the new functions need r1^-2 (or r2^-2)
integrals with powers of r12, which he_pl2.integral takes by its t quadrature. direct_I computes them by the route of the
Breit part above (r12 integral and radial scale exact, one integral over the ratio of the radii left), for 72 cases.
That checks the integrals, not the branches of he_pl2.lap1 and of the Breit sum that assemble them for such psi.

Run:  python helium/checks/w3c/prod_aentry.py   (writes prod_aentry_output.txt; about 2 minutes)
"""
import os
import sys
import time

import flint
import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import he_pl2  # noqa: E402
import po  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402

r, r1, r2, s, t, R = sp.symbols("r r1 r2 s t R", positive=True)

# each orbital: list of (coefficient, power, exponent) for coefficient * r^power * exp(-exponent r)
STATES = {
    "1s2s": ([(1, 0, "2")], [(1, 0, "1"), (-1, 1, "1")]),
    "mixed": ([(1, 0, "5/2"), (sp.Rational(1, 3), 1, "5/2")],
              [(2, 0, "4/5"), (-1, 1, "4/5"), (sp.Rational(1, 4), 2, "4/5")]),
}


def orbital(terms, x=r):
    return sum(sp.Rational(c) * x ** p * sp.exp(-sp.Rational(e) * x) for c, p, e in terms)


def code_psi(A, B):
    """psi = A(r1) B(r2) - B(r1) A(r2) as he_pl2's (basis, xs): psi = sum x (chi - chi~), chi = r1^a r2^b e^(-al r1 - be r2)."""
    basis, xs = [], []
    for ca, pa, ea in A:
        for cb, pb, eb in B:
            basis.append(Primitive(pa, pb, 0, to_fmpq(ea), to_fmpq(eb)))
            c = sp.Rational(ca) * sp.Rational(cb)
            xs.append(flint.fmpq(int(c.p), int(c.q)))
    return basis, xs


def test_functions():
    fs = []
    for z in ("3", "6"):
        for be in ("4/5", "5/2"):
            for b in (1, 2, 3):
                fs.append(Primitive(-1, b, 0, to_fmpq(z), to_fmpq(be)))
    for z in ("640", "5120"):
        fs.append(Primitive(-1, 1, 0, to_fmpq(z), to_fmpq("4/5")))
    for a, b, z, be in ((0, 0, "5/2", "4/5"), (0, 1, "4/5", "5/2"), (1, 0, "6", "4/5"), (1, 2, "3", "5/2")):
        fs.append(Primitive(a, b, 0, to_fmpq(z), to_fmpq(be)))
    return fs


def q(x):
    return sp.Rational(int(x.p), int(x.q))


def direct_kin_b(f, A, B):
    """<F| a_kin> / pi^2 and <F| v> / pi^2, exact, for F = x1 phi - x2 phi~, phi = f (c = 0)."""
    pA, pB = orbital(A), orbital(B)
    g1 = r ** (f.a + 1) * sp.exp(-q(f.alpha) * r)       # G(r1, r2) = r1 phi = g1(r1) g2(r2)
    g2 = r ** f.b * sp.exp(-q(f.beta) * r)

    def lapd(p):
        return sp.diff(sp.diff(p, r, 2) + 2 * sp.diff(p, r) / r, r)

    def I(expr):
        return sp.integrate(sp.expand(expr), (r, 0, sp.oo))

    K = {X: I(r ** 2 * g1 * lapd(p)) for X, p in (("A", pA), ("B", pB))}
    L = {X: I(r ** 2 * g2 * p) for X, p in (("A", pA), ("B", pB))}
    M = {X: I(r ** 2 * g1 * sp.diff(p, r)) for X, p in (("A", pA), ("B", pB))}
    kin = -16 * (K["A"] * L["B"] - K["B"] * L["A"])
    bb = 32 * (M["A"] * L["B"] - M["B"] * L["A"])
    return kin, bb


def _terms(expr):
    """expr (sums of c r1^m r2^n exp(-A r1 - B r2)) -> list of (c, m, n, A, B), all exact."""
    out = []
    for term in sp.Add.make_args(sp.expand(expr)):
        term = sp.powsimp(term, combine="exp")
        c, m, n, A, B = sp.Integer(1), 0, 0, sp.Integer(0), sp.Integer(0)
        for fac in sp.Mul.make_args(term):
            if isinstance(fac, sp.exp):
                arg = sp.expand(fac.args[0])
                A, B = A - arg.coeff(r1), B - arg.coeff(r2)
                assert sp.expand(arg + A * r1 + B * r2) == 0
            elif fac.free_symbols:
                base, e = fac.as_base_exp()
                if base == r1:
                    m += int(e)
                elif base == r2:
                    n += int(e)
                else:
                    raise ValueError(fac)
            else:
                c *= fac
        out.append((c, m, n, A, B))
    return out


def direct_breit(f, A, B, dps=30):
    """1/2 <F| B v> / pi^2 = 4 Int r1 r2 r [F.v / r + (F.r)(v.r) / r^3] dr dr1 dr2, by the route in the docstring.

    With Dl = r1^2 - r2^2 and mu = M0 - r^2 / (2 r1 r2), M0 = (r1^2 + r2^2) / (2 r1 r2):
      F.v = F0 + F2 r^2,  F0 = G1 psi_1 - G2 psi_2 + M0 (G1 psi_2 - G2 psi_1),  F2 = -(G1 psi_2 - G2 psi_1) / (2 r1 r2);
      F.r_vec = T0 + T2 r^2,  T0 = Dl X,  X = G1 / (2 r1) - G2 / (2 r2),  T2 = G1 / (2 r1) + G2 / (2 r2);
      v.r_vec = S0 + S2 r^2,  S0 = Dl Y,  Y = psi_1 / (2 r1) + psi_2 / (2 r2),  S2 = psi_1 / (2 r1) - psi_2 / (2 r2).
    The r integral from lo = |r1 - r2| to hi = r1 + r2 of 4 r1 r2 [F.v + (F.r)(v.r) / r^2] is then
      4 r1 r2 {(F0 + T0 S2 + T2 S0)(hi - lo) + (F2 + T2 S2)(hi^3 - lo^3)/3 + X Y Dl^2 (1/lo - 1/hi)},
    and Dl^2 (1/lo - 1/hi) = 2 min(r1, r2) lo hi exactly (|Dl| = lo hi), so no term is singular at r1 = r2.
    Each region (r1 < r2, r1 > r2) is a sum of c r1^m r2^n exp(-A r1 - B r2); with the smaller radius t R and the larger
    R, the R integral is exact, (m + n + 1)! t^m / (A t + B)^(m + n + 2) (r1 < r2), and the t integral is numerical.
    """
    pA1, pB1, pA2, pB2 = orbital(A, r1), orbital(B, r1), orbital(A, r2), orbital(B, r2)
    psi = pA1 * pB2 - pB1 * pA2
    p1, p2 = sp.diff(psi, r1), sp.diff(psi, r2)
    G1 = r1 ** (f.a + 1) * r2 ** f.b * sp.exp(-q(f.alpha) * r1 - q(f.beta) * r2)
    G2 = r2 ** (f.a + 1) * r1 ** f.b * sp.exp(-q(f.alpha) * r2 - q(f.beta) * r1)
    Dl = r1 ** 2 - r2 ** 2
    M0 = (r1 ** 2 + r2 ** 2) / (2 * r1 * r2)
    F0 = G1 * p1 - G2 * p2 + M0 * (G1 * p2 - G2 * p1)
    F2 = -(G1 * p2 - G2 * p1) / (2 * r1 * r2)
    X, T2 = G1 / (2 * r1) - G2 / (2 * r2), G1 / (2 * r1) + G2 / (2 * r2)
    Y, S2 = p1 / (2 * r1) + p2 / (2 * r2), p1 / (2 * r1) - p2 / (2 * r2)
    T0, S0 = Dl * X, Dl * Y
    total = mp.mpf(0)
    with mp.workdps(dps):
        for region in ("r1<r2", "r1>r2"):
            small, large = (r1, r2) if region == "r1<r2" else (r2, r1)
            lo, hi = large - small, large + small
            d1 = 2 * small                                       # hi - lo
            d3 = sp.Rational(2, 3) * small ** 3 + 2 * small * large ** 2   # (hi^3 - lo^3) / 3
            body = 4 * r1 * r2 * ((F0 + T0 * S2 + T2 * S0) * d1 + (F2 + T2 * S2) * d3 + X * Y * 2 * small * lo * hi)
            terms = []
            for c, m, n, Aa, Bb in _terms(body):
                ms, ml, As, Al = (m, n, Aa, Bb) if region == "r1<r2" else (n, m, Bb, Aa)
                assert ms >= 0 and ms + ml + 1 >= 0, (region, c, m, n)
                terms.append((mp.mpf(sp.N(c, dps + 10)) * mp.factorial(ms + ml + 1), ms, ms + ml + 2,
                              mp.mpf(sp.N(As, dps + 10)), mp.mpf(sp.N(Al, dps + 10))))

            def g(tt, terms=terms):
                return mp.fsum(c * tt ** ms / (As * tt + Al) ** p for c, ms, p, As, Al in terms)

            total += mp.quad(g, [0, mp.mpf(10) ** -6, mp.mpf(10) ** -5, mp.mpf(10) ** -4, mp.mpf(10) ** -3,
                                 mp.mpf(10) ** -2, mp.mpf(10) ** -1, 1])
    return total


def direct_I(i, j, k, e, A, B, dps=40):
    """I_e(i, j, k) / pi^2 = Int d3r1 d3r2 r1^i r2^j r^k Dl^e exp(-A r1 - B r2) / pi^2 by the route of direct_breit:
    8 N! [Int_0^1 t^(i+1) (t^2 - 1)^e K(t) (A t + B)^-(N+1) dt + Int_0^1 t^(j+1) (1 - t^2)^e K(t) (A + B t)^-(N+1) dt],
    N = i + j + k + 2e + 5, K(t) = [(1 + t)^(k+2) - (1 - t)^(k+2)]/(k + 2), or ln((1 + t)/(1 - t)) for k = -2."""
    with mp.workdps(dps):
        Am, Bm = mp.mpf(sp.Rational(A).p) / sp.Rational(A).q, mp.mpf(sp.Rational(B).p) / sp.Rational(B).q
        N = i + j + k + 2 * e + 5

        def K(tt):
            if k == -2:
                return mp.log((1 + tt) / (1 - tt))
            return ((1 + tt) ** (k + 2) - (1 - tt) ** (k + 2)) / (k + 2)

        def g(tt):
            return (tt ** (i + 1) * (tt ** 2 - 1) ** e / (Am * tt + Bm) ** (N + 1)
                    + tt ** (j + 1) * (1 - tt ** 2) ** e / (Am + Bm * tt) ** (N + 1)) * K(tt)
        pts = [mp.mpf(0)] + [mp.mpf(10) ** -m for m in range(6, 0, -1)] + [mp.mpf(1)]
        return 8 * mp.factorial(N) * mp.quad(g, pts)


# the r1^-2 (and r2^-2) integrals with powers of r12 that psi's r12 terms bring in, which part 1 does not reach
I_CASES = [(i, j, k, e) for (i, j) in ((-2, 0), (-2, 1), (-2, 3), (1, -2)) for k in (-1, 0, 1, 2, 3, 4) for e in (0,)]
I_CASES += [(i, j, k, 2) for (i, j) in ((-2, 1), (1, -2)) for k in (-3, -2, -1, 0, 1, 2)]
I_PAIRS = (("11/2", "13/10"), ("10245/2", "33/10"))


def main():
    mp.mp.dps = he_pl2.DPS
    lines = ["W3c run 12: a and b entries of x1/r1 (and some old) functions, he_pl2/po against a direct route,",
             "on product states (no helium number). kin, br, b are <F|a_kin>/pi^2, <F|a_Breit>/pi^2, <F|v>/pi^2.",
             ""]
    worst = {"kin": 0, "br": 0, "b": 0}
    fs = test_functions()
    for name, (A, B) in STATES.items():
        t0 = time.time()
        basis, xs = code_psi(A, B)
        _, L1, u, w = he_pl2.psi_functions(basis, xs)
        parts = he_pl2.a_vector(fs, L1, u, w, parts=True)
        bv = po.b_vector(fs, basis, xs)
        lines.append(f"state {name}  (code side {time.time() - t0:.1f} s)")
        lines.append(f"{'function (a b c zeta beta)':>30}  {'kin (code)':>24} {'rel diff':>9}  {'Breit (code)':>24} "
                     f"{'rel diff':>9}  {'b (code)':>24} {'rel diff':>9}")
        for f, (kc, bc), bcode in zip(fs, parts, bv):
            kd, bd = direct_kin_b(f, A, B)
            brd = direct_breit(f, A, B)
            bcode = mp.mpf(int(bcode.p)) / int(bcode.q) if isinstance(bcode, flint.fmpq) else mp.mpf(str(bcode))
            rel = {}
            for key, cv, dv in (("kin", kc, mp.mpf(int(kd.p)) / int(kd.q)), ("br", bc, brd),
                                ("b", bcode, mp.mpf(int(bd.p)) / int(bd.q))):
                rel[key] = abs(cv - dv) / max(abs(dv), mp.mpf(10) ** -30)
                worst[key] = max(worst[key], rel[key])
            lab = f"{f.a} {f.b} {f.c} {f.alpha} {f.beta}"
            lines.append(f"{lab:>30}  {mp.nstr(kc, 18):>24} {mp.nstr(rel['kin'], 2):>9}  {mp.nstr(bc, 18):>24} "
                         f"{mp.nstr(rel['br'], 2):>9}  {mp.nstr(bcode, 18):>24} {mp.nstr(rel['b'], 2):>9}")
        lines.append("")
    lines.append("worst relative differences: " + ", ".join(f"{k} {mp.nstr(v, 2)}" for k, v in worst.items()))
    lines.append("")
    lines.append("part 2: he_pl2.integral (its t quadrature) for r1^-2 or r2^-2 with powers of r12, against direct_I")
    worst_I = mp.mpf(0)
    for A, B in I_PAIRS:
        for (i, j, k, e) in I_CASES:
            code = he_pl2.integral(i, j, k, e, A, B)
            dv = direct_I(i, j, k, e, A, B)
            rel = abs(code - dv) / abs(dv)
            worst_I = max(worst_I, rel)
            lines.append(f"  A {A:>8} B {B:>5}  i {i:>2} j {j:>2} k {k:>2} e {e}  {mp.nstr(code, 22):>30}  rel diff {mp.nstr(rel, 2)}")
    lines.append(f"part 2: {2 * len(I_CASES)} integrals, worst relative difference {mp.nstr(worst_I, 2)}")
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(HERE, "prod_aentry_output.txt"), "w", encoding="utf-8") as fh:
        fh.write(text + "\n")
    return worst


if __name__ == "__main__":
    main()
