"""W3c run 13: an independent check of the a and b entries when psi has powers of r12 (NOTES.md section 21).
No helium number: the states are products of two s orbitals times a polynomial in r12.

Section 20 (run 12, prod_aentry.py) checked the a and b entries of run 11's x1/r1 functions, and of old functions with
c = 0, on product states with no r12. Helium's psi has powers of r12, and with them he_pl2 goes through branches that
those states never reach: in lap1, g_rr + 2 g_r / r + 2 C1 g_1r; in div1, the A_r and B_r terms (old functions with
c >= 1); and in the Breit sum, the classes that psi's r12 powers bring in. Here the same entries are computed by a
direct route that shares no code with he_pl2 or po, and no formula with he_pl2 beyond the Laplacian in (r1, r2, r12),
which part 1 checks against Cartesian derivatives:

* kinetic part, with no integration by parts and no use of exchange symmetry: a_kin = -1/2 (grad1 L1 + grad2 L2),
  L_i = lap_i psi, and for F = x1 A + x2 B (A = phi(r1, r2, r), B = -phi(r2, r1, r)), d = x1.x2 = (r1^2 + r2^2 - r^2)/2,
      F.grad1 g = A r1 g_1 + B (d / r1) g_1 + P g_r / r,   F.grad2 g = A (d / r2) g_2 + B r2 g_2 - P g_r / r,
      P = F.r_vec = A (r1^2 - d) + B (d - r2^2),
      lap1 g = g_11 + 2 g_1 / r1 + g_rr + 2 g_r / r + 2 (r1^2 - d) g_1r / (r1 r)   (lap2 likewise);
* Breit part, 1/2 <F| B v> = 1/2 Int [F.v / r + (F.r_vec)(v.r_vec) / r^3], v = x1 u + x2 w, u = psi_1 / r1,
  w = psi_2 / r2 (the r12 derivatives cancel in grad1 + grad2), F.v = A u r1^2 + (A w + B u) d + B w r2^2;
* b = <F| v>.

Part 1 checks every formula above against SymPy's Cartesian derivatives at random points. Part 2: each integrand, with
the measure 8 pi^2 r1 r2 r, is expanded in SymPy (exponentials kept apart, so every term is c r1^m r2^n r^j times a
known exp(-a1 r1 - a2 r2)). With the smaller radius t R and the larger R, the r integral (from R (1 - t) to R (1 + t))
and the R integral are exact, which leaves one integral over t in [0, 1], summed over all terms and done at 50 digits.
Terms with j = -2 (from 1/r^3) come with a factor Dl = r1^2 - r2^2 (from r1^2 - d and d - r2^2), so their 1/(1 - t)
parts cancel in the sum; the working precision covers the cancellation (tanh-sinh weights vanish at the end points).

The states: '1s2s_r', hydrogenic 1s and 2s for Z = 2 (unnormalized) times r12; 'mixed_r3', two arbitrary s orbitals
with phi(0) != 0, (1 + r/3) e^(-5r/2) and (2 - r) e^(-4r/5), times 1 + r/2 - r^2/5 + r^3/7. The functions: run 11's
12 x1/r1 functions, the two steepest zeta of its ladders (640, 5120, b = 1), run 12's four old c = 0 functions, and
five old functions with c = 1, 2 (one steep). Every number printed is a check of code, not an estimate of anything
physical.

Run:  python helium/checks/w3c/prod_r12.py   (writes prod_r12_output.txt; the direct side runs on 4 processes)
"""
import math
import os
import random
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

r1, r2, r, x = sp.symbols("r1 r2 r x", positive=True)
D = (r1 ** 2 + r2 ** 2 - r ** 2) / 2          # x1 . x2
DQ = 50                                        # working digits of the direct route's t integral

# orbital: (exponent, polynomial in x); state: (orbital A, orbital B, polynomial in x for the r12 factor)
STATES = {
    "1s2s_r": (("2", sp.Integer(1)), ("1", 1 - x), x),
    "mixed_r3": (("5/2", 1 + x / 3), ("4/5", 2 - x), 1 + x / 2 - x ** 2 / 5 + x ** 3 / 7),
}


def pairs_of(state):
    """psi = A(r1) B(r2) R(r) - B(r1) A(r2) R(r) as [((alpha, beta), polynomial part)], exponentials kept apart."""
    (ea, pa), (eb, pb), rr = STATES[state]
    ea, eb = sp.Rational(ea), sp.Rational(eb)
    return [((ea, eb), sp.expand(pa.subs(x, r1) * pb.subs(x, r2) * rr.subs(x, r))),
            ((eb, ea), sp.expand(-pb.subs(x, r1) * pa.subs(x, r2) * rr.subs(x, r)))]


def code_psi(state):
    """The same psi as he_pl2's (basis, xs): psi = sum x (chi - chi~), chi = r1^p r2^q r^s exp(-ea r1 - eb r2)."""
    (ea, pa), (eb, pb), rr = STATES[state]
    poly = sp.Poly(sp.expand(pa.subs(x, r1) * pb.subs(x, r2) * rr.subs(x, r)), r1, r2, r)
    basis, xs = [], []
    for (p, q, s), c in zip(poly.monoms(), poly.coeffs()):
        basis.append(Primitive(p, q, s, to_fmpq(ea), to_fmpq(eb)))
        c = sp.Rational(c)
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
    for a, b, c, z, be in ((0, 0, 0, "5/2", "4/5"), (0, 1, 0, "4/5", "5/2"), (1, 0, 0, "6", "4/5"),
                           (1, 2, 0, "3", "5/2"), (0, 0, 1, "5/2", "4/5"), (1, 0, 1, "3", "5/2"),
                           (0, 1, 2, "4/5", "5/2"), (2, 0, 1, "6", "4/5"), (0, 0, 1, "640", "4/5")):
        fs.append(Primitive(a, b, c, to_fmpq(z), to_fmpq(be)))
    return fs


def q(v):
    return sp.Rational(int(v.p), int(v.q))


# ---------------------------------------------------------------------------------------------------------------
# the integrands, per exponent pair (each function is a polynomial part times exp(-al r1 - be r2))

def pair_derivs(al, be, P):
    """u, w, (lap1 psi)_1, (lap1 psi)_r, (lap2 psi)_2, (lap2 psi)_r for the part P exp(-al r1 - be r2)."""
    def d1(g):
        return sp.diff(g, r1) - al * g

    def d2(g):
        return sp.diff(g, r2) - be * g

    def dr(g):
        return sp.diff(g, r)
    L1 = d1(d1(P)) + 2 * d1(P) / r1 + dr(dr(P)) + 2 * dr(P) / r + 2 * (r1 ** 2 - D) / (r1 * r) * d1(dr(P))
    L2 = d2(d2(P)) + 2 * d2(P) / r2 + dr(dr(P)) + 2 * dr(P) / r + 2 * (r2 ** 2 - D) / (r2 * r) * d2(dr(P))
    return {"u": d1(P) / r1, "w": d2(P) / r2, "L1_1": d1(L1), "L1_r": dr(L1), "L2_2": d2(L2), "L2_r": dr(L2),
            "L1": L1, "L2": L2}


def f_parts(f):
    """F = x1 A + x2 B: [(exponent pair, A part, B part)], one of the two parts zero in each."""
    za, zb = q(f.alpha), q(f.beta)
    return [((za, zb), r1 ** f.a * r2 ** f.b * r ** f.c, sp.Integer(0)),
            ((zb, za), sp.Integer(0), -(r2 ** f.a * r1 ** f.b * r ** f.c))]


def integrands(Ap, Bp, g):
    """(kinetic, Breit, b) integrands / pi^2 with the measure 8 r1 r2 r, for F = x1 Ap + x2 Bp and one pair g."""
    P = Ap * (r1 ** 2 - D) + Bp * (D - r2 ** 2)
    fg1 = Ap * r1 * g["L1_1"] + Bp * D / r1 * g["L1_1"] + P * g["L1_r"] / r
    fg2 = Ap * D / r2 * g["L2_2"] + Bp * r2 * g["L2_2"] - P * g["L2_r"] / r
    kin = -4 * r1 * r2 * r * (fg1 + fg2)
    Fv = Ap * g["u"] * r1 ** 2 + (Ap * g["w"] + Bp * g["u"]) * D + Bp * g["w"] * r2 ** 2
    S = g["u"] * (r1 ** 2 - D) + g["w"] * (D - r2 ** 2)
    br = 4 * r1 * r2 * (Fv + P * S / r ** 2)
    bb = 8 * r1 * r2 * r * Fv
    return kin, br, bb


# ---------------------------------------------------------------------------------------------------------------
# the integral of sum c r1^m r2^n r^j exp(-a1 r1 - a2 r2) over the triangle |r1 - r2| < r < r1 + r2

def _monomials(expr):
    out = []
    for term in sp.Add.make_args(sp.expand(expr)):
        c, rest = term.as_coeff_Mul()
        pw = {} if rest == 1 else rest.as_powers_dict()
        assert set(pw) <= {r1, r2, r}, term
        out.append((sp.Rational(c), int(pw.get(r1, 0)), int(pw.get(r2, 0)), int(pw.get(r, 0))))
    return out


class Accumulator:
    """Collects terms (exponent pair, monomials) and integrates them all at once over t (both regions)."""

    def __init__(self):
        self.groups = {}       # (region, j, N, a1, a2) -> {t power: coefficient}

    def add(self, a1, a2, expr):
        for c, m, n, j in _monomials(expr):
            if c == 0:
                continue
            N = m + n + j + 2
            # single terms may be singular at t = 0 (m or n = -2, e.g. d / r2 = (r1^2 + r2^2 - r^2) / (2 r2) taken term
            # by term) or at t = 1 (j = -2); their sum is finite, and g(t) below sums them before integrating
            assert N >= 0 and j >= -2 and m >= -3 and n >= -3, (m, n, j)
            for region, tp in ((1, m), (2, n)):
                key = (region, j, N, a1, a2)
                poly = self.groups.setdefault(key, {})
                poly[tp] = poly.get(tp, 0) + c

    def integral(self, dps=DQ):
        with mp.workdps(dps):
            items = []
            for (region, j, N, a1, a2), poly in self.groups.items():
                cs = [(mp.mpf(c.p) / c.q, p) for p, c in poly.items() if c != 0]
                if cs:
                    items.append((region, j, mp.factorial(N), N + 1, mp.mpf(a1.p) / a1.q, mp.mpf(a2.p) / a2.q, cs))
            js = sorted({it[1] for it in items})

            def K(j, tt):
                if j == -2:
                    return 2 * tt / (1 - tt * tt)
                if j == -1:
                    return 2 * mp.atanh(tt)
                n = j + 1
                return 2 * mp.fsum(math.comb(n, l) * tt ** l for l in range(1, n + 1, 2)) / n

            def g(tt):
                if tt == 0 or 1 - tt < mp.mpf(10) ** (8 - dps):     # the integrand is finite at both ends
                    return mp.mpf(0)
                ks = {j: K(j, tt) for j in js}
                tot = []
                for region, j, fac, p, A1, A2, cs in items:
                    s_ = A1 * tt + A2 if region == 1 else A1 + A2 * tt
                    tot.append(fac * ks[j] * mp.fsum(c * tt ** e for c, e in cs) / s_ ** p)
                return mp.fsum(tot)
            pts = [mp.mpf(0)] + [mp.mpf(10) ** -k for k in range(8, 0, -1)] + [mp.mpf(1)]
            return +mp.quad(g, pts)


def direct_entries(f, gs):
    """(kin, Breit, b) / pi^2 by the direct route, for F of primitive f and psi given by its pairs' derivatives gs."""
    accs = [Accumulator(), Accumulator(), Accumulator()]
    for (fa1, fa2), Ap, Bp in f_parts(f):
        for (al, be), g in gs:
            for acc, expr in zip(accs, integrands(Ap, Bp, g)):
                acc.add(fa1 + al, fa2 + be, expr)
    return [acc.integral() for acc in accs]


# ---------------------------------------------------------------------------------------------------------------
# part 1: the formulas against Cartesian derivatives

def cartesian_check(npoints=3, seed=13):
    """max relative difference of F.grad1 lap1 psi, F.grad2 lap2 psi, F.v and (F.r_vec)(v.r_vec), Hylleraas form
    against SymPy's Cartesian derivatives, for psi = P exp(-al r1 - be r2) with r12 powers up to 3 and two F."""
    X = sp.symbols("X1 Y1 Z1 X2 Y2 Z2", real=True)
    x1, x2 = sp.Matrix(X[:3]), sp.Matrix(X[3:])
    R1, R2, R12 = sp.sqrt(x1.dot(x1)), sp.sqrt(x2.dot(x2)), sp.sqrt((x1 - x2).dot(x1 - x2))
    al, be = sp.Rational(5, 2), sp.Rational(4, 5)
    P = (1 + r1 / 2) * (2 - r2) * (1 + r / 2 - r ** 2 / 5 + r ** 3 / 7)
    sub = {r1: R1, r2: R2, r: R12}
    psi = P.subs(sub) * sp.exp(-al * R1 - be * R2)
    lap1 = sum(sp.diff(psi, X[i], 2) for i in range(3))
    lap2 = sum(sp.diff(psi, X[i], 2) for i in range(3, 6))
    g1 = sp.Matrix([sp.diff(lap1, X[i]) for i in range(3)])
    g2 = sp.Matrix([sp.diff(lap2, X[i]) for i in range(3, 6)])
    v = sp.Matrix([sp.diff(psi, X[i]) + sp.diff(psi, X[i + 3]) for i in range(3)])
    g = pair_derivs(al, be, P)
    rng = random.Random(seed)
    worst = 0
    for fprim in (Primitive(-1, 2, 0, to_fmpq("3"), to_fmpq("5/2")), Primitive(1, 0, 2, to_fmpq("6"), to_fmpq("4/5"))):
        za, zb = q(fprim.alpha), q(fprim.beta)
        phi = lambda a_, b_: a_ ** fprim.a * b_ ** fprim.b * R12 ** fprim.c * sp.exp(-za * a_ - zb * b_)  # noqa: E731
        Fc = x1 * phi(R1, R2) - x2 * phi(R2, R1)
        cart = [Fc.dot(g1), Fc.dot(g2), Fc.dot(v), Fc.dot(x1 - x2) * v.dot(x1 - x2)]
        # Hylleraas form, with the exponentials put back
        Ah = r1 ** fprim.a * r2 ** fprim.b * r ** fprim.c * sp.exp(-za * r1 - zb * r2)
        Bh = -(r2 ** fprim.a * r1 ** fprim.b * r ** fprim.c * sp.exp(-za * r2 - zb * r1))
        E = sp.exp(-al * r1 - be * r2)
        Ph = Ah * (r1 ** 2 - D) + Bh * (D - r2 ** 2)
        hyl = [(Ah * r1 * g["L1_1"] + Bh * D / r1 * g["L1_1"] + Ph * g["L1_r"] / r) * E,
               (Ah * D / r2 * g["L2_2"] + Bh * r2 * g["L2_2"] - Ph * g["L2_r"] / r) * E,
               (Ah * g["u"] * r1 ** 2 + (Ah * g["w"] + Bh * g["u"]) * D + Bh * g["w"] * r2 ** 2) * E,
               Ph * (g["u"] * (r1 ** 2 - D) + g["w"] * (D - r2 ** 2)) * E]
        for _ in range(npoints):
            pt = [sp.Rational(rng.randint(-20, 20), 10) for _ in range(6)]
            subs = dict(zip(X, pt))
            vals = {r1: R1.subs(subs), r2: R2.subs(subs), r: R12.subs(subs)}
            for cexpr, hexpr in zip(cart, hyl):
                cv = sp.N(cexpr.subs(subs), 40)
                hv = sp.N(hexpr.subs(vals), 40)
                worst = max(worst, abs(cv - hv) / max(abs(cv), sp.Float(10) ** -30))
    return worst


# ---------------------------------------------------------------------------------------------------------------

_GS = {}


def _direct_job(args):
    """One (state, function index) of the direct side, for the process pool."""
    name, idx = args
    if name not in _GS:
        _GS[name] = [(pair, pair_derivs(pair[0], pair[1], Pp)) for pair, Pp in pairs_of(name)]
    t0 = time.time()
    vals = direct_entries(test_functions()[idx], _GS[name])
    return name, idx, [mp.nstr(v, DQ - 5) for v in vals], time.time() - t0


def main(states=None, nproc=4):
    import multiprocessing
    mp.mp.dps = he_pl2.DPS
    states = list(STATES) if states is None else states
    lines = ["W3c run 13: a and b entries for psi with powers of r12, he_pl2/po against a direct route, on product",
             "states times a polynomial in r12 (no helium number). kin, br, b are <F|a_kin>/pi^2, <F|a_Breit>/pi^2,",
             "<F|v>/pi^2. F = x1 phi - x2 phi~, phi = r1^a r2^b r12^c exp(-zeta r1 - beta r2).", ""]
    fs = test_functions()
    jobs = [(name, i) for name in states for i in range(len(fs))]
    with multiprocessing.get_context("fork").Pool(nproc) as pool:
        pending = pool.map_async(_direct_job, jobs)
        t0 = time.time()
        wc = cartesian_check()
        lines.append(f"part 1: Hylleraas-form integrands against Cartesian derivatives (2 F, 3 points, 4 quantities): "
                     f"worst relative difference {sp.N(wc, 3)}  ({time.time() - t0:.0f} s)")
        lines.append("")
        code = {}
        for name in states:
            t0 = time.time()
            basis, xs = code_psi(name)
            _, L1, u, w = he_pl2.psi_functions(basis, xs)
            parts = he_pl2.a_vector(fs, L1, u, w, parts=True)
            bv = po.b_vector(fs, basis, xs)
            code[name] = (len(basis), parts, bv, time.time() - t0)
        direct = {(name, idx): (vals, dt) for name, idx, vals, dt in pending.get()}
    worst = {"kin": 0, "br": 0, "b": 0}
    for name in states:
        nb, parts, bv, dt = code[name]
        lines.append(f"state {name}  ({nb} primitives; code side {dt:.0f} s, direct side "
                     f"{sum(direct[(name, i)][1] for i in range(len(fs))):.0f} s in all)")
        lines.append(f"{'function (a b c zeta beta)':>30}  {'kin (code)':>24} {'rel diff':>9}  {'Breit (code)':>24} "
                     f"{'rel diff':>9}  {'b (code)':>24} {'rel diff':>9}")
        for i, (f, (kc, bc), bcode) in enumerate(zip(fs, parts, bv)):
            kd, brd, bd = (mp.mpf(v) for v in direct[(name, i)][0])
            bcode = mp.mpf(int(bcode.p)) / int(bcode.q) if isinstance(bcode, flint.fmpq) else mp.mpf(str(bcode))
            rel = {}
            for key, cv, dv in (("kin", kc, kd), ("br", bc, brd), ("b", bcode, bd)):
                rel[key] = abs(cv - dv) / max(abs(dv), mp.mpf(10) ** -30)
                worst[key] = max(worst[key], rel[key])
            lab = f"{f.a} {f.b} {f.c} {f.alpha} {f.beta}"
            lines.append(f"{lab:>30}  {mp.nstr(kc, 18):>24} {mp.nstr(rel['kin'], 2):>9}  {mp.nstr(bc, 18):>24} "
                         f"{mp.nstr(rel['br'], 2):>9}  {mp.nstr(bcode, 18):>24} {mp.nstr(rel['b'], 2):>9}")
        lines.append("")
    lines.append("worst relative differences: " + ", ".join(f"{k} {mp.nstr(v, 2)}" for k, v in worst.items()))
    text = "\n".join(lines)
    print(text)
    if states == list(STATES):
        with open(os.path.join(HERE, "prod_r12_output.txt"), "w", encoding="utf-8") as fh:
            fh.write(text + "\n")
    return worst


if __name__ == "__main__":
    main()
