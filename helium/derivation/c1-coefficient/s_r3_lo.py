"""H2 run 6: S_R3 = <r^-3 (E0 - H0)'^-1 H_R> at leading order, the tenth new Z^5 value of YPP23 eq:4 (exploratory, D-003).

Source: YPP23 = arXiv:2211.17062v1 (helike_ma7_4.tex, SHA-256 961cd108...70b4), E_sec on lines 315-321:
E_sec = ... - (7/(3 pi)) < (1/r^3) (E0 - H0)'^-1 H_R >, with r = |r1 - r2| (V = -Z/r1 - Z/r2 + 1/r, line 331) and
H_R defined by its action on the ket eigenstate (lines 323-331). e70_parts.py counts it as Z^5 (p = 5), so c1^(7,0)
needs only its leading value S_R3,0 (Z-scaled units: S_R3 = Z^5 S_R3,0 + O(Z^4)).

Method. At leading order chi_R = R0 h_R0 psi0 = A[w_u(1) v(2) + u(1) w_v(2)] with run 4's closed-form one-electron
Dalgarno-Lewis functions w_x (s_hr_dl.py; there S_HR,0 = <h' psi0|chi_R> reproduces YPP23's c0^(7,1) exactly, which
fixes the sign and the reading of R0). Then S_R3,0 = sum_M <psi0_M| r^-3 |chi_M> / sum_M <psi0_M|psi0_M>, a two-electron
integral with a 1/r^3 kernel. It is finite without regularization: both functions are antisymmetric in space (triplet)
and smooth at r1 = r2 away from the nucleus, so their product vanishes like r^2 at r = 0.
Write psi0_M = A n2_M - B n1_M and chi_M = C n2_M - D n1_M (n = unit vector, Cartesian M; for 2^3S the n factors are
absent), with A = u(1)v(2), B = A(2,1), C = w_u(1)v(2) + u(1)w_v(2), D = C(2,1). Then (checked in code at random points)
  sum_M psi0_M chi_M = P + Q cos(theta12),  P = AC + BD,  Q = -(AD + BC)   (2^3P);   = (A - B)(C - D)   (2^3S),
and with d^3r1 d^3r2 = 8 pi^2 r1 r2 r12 dr1 dr2 dr12 the r12 integral is done in closed form by SymPy (cos theta12 =
(r1^2 + r2^2 - r12^2)/(2 r1 r2)); SymPy also checks the cancellation-free form used numerically,
  r1 r2 int r12 (P + Q cos) / r12^3 dr12 = 2m [r1 r2 (A - B)(C - D)/|r1^2 - r2^2| - m Q/(r1 + r2)],  m = min(r1, r2),
whose first term is finite at r1 = r2 ((A - B) and (C - D) both vanish there). What is left is a 2D integral over
(r1, r2) with a kink on the diagonal (a panel edge) and ln r at the nucleus (graded panels): ROUTE 1.
ROUTE 2 (check, a different code path): run 4's (r1, r2, r12) triangle quadrature (oo_t3_3p.integrate) of
sum_M psi0_M chi_M / r12^3 built from the Cartesian functions, as fs_log_t3.py does for its 1/r^3 kernels.
Pipeline checks: the norms against the exact 16 pi^2 (S) and 3 x 64 pi^2 (P, M-summed); route 1 with chi -> psi0 gives
<1/r^3> = Q9, against run 5's value from task H3's quadrature (e70_lo_quadrature_output.txt; a third code path).
Rigor: floating point; every value is an ESTIMATE. Its u is twice the change between the two largest node counts,
but at least 1e-13 (a judgment: the round-off floor of double precision; the node change itself is ~1e-17).
Run: python s_r3_lo.py   (about 1 minute)
     python s_r3_lo.py --mp 16 24   (route 1 in mpmath at 30 digits, a round-off check of the float64 values;
     about 6 minutes; output s_r3_lo_mp_output.txt)
"""

import argparse
import pathlib
import re
import sys
import time

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s_hr_dl as dl  # noqa: E402
from oo_t3_3p import EDGES, integrate  # noqa: E402

COEF_SR3 = -sp.Rational(7, 3) / sp.pi  # coefficient of S_R3 in E^(7,0) (e70_parts.py, ESEC)


def radial_np(f):
    """numpy function of a term dict {(n, k, g): c} = sum c r^n (ln r)^k e^(-g r)."""
    terms = [(n, k, float(g), float(sp.N(c, 20))) for (n, k, g), c in f.items()]

    def fn(r):
        out = np.zeros_like(r, dtype=float)
        lr = np.log(r)
        for n, k, g, c in terms:
            out = out + c * r**n * lr**k * np.exp(-g * r)
        return out
    return fn


def orbitals(state):
    """(u, v, w_u, w_v) as numpy radial functions; v = 2s or 2p; w = DL functions of h_R0 (s_hr_dl.py)."""
    v = "2s" if state == "3S" else "2p"
    D = dl.dl_functions(state)
    return (radial_np(dl.ORB["1s"][0]), radial_np(dl.ORB[v][0]),
            radial_np(D[("hr", "1s")][0]), radial_np(D[("hr", v)][0])), D


# ------------------------------------------------------------------ symbolic steps (SymPy)
def r12_reduction_check():
    """SymPy: the closed-form r12 integral equals the cancellation-free form (difference must simplify to 0)."""
    a, b, t = sp.symbols("a b t", positive=True)  # a = r1 > b = r2 (the other triangle by symmetry)
    A, B, C, D = sp.symbols("A B C D")
    P, Q = A * C + B * D, -(A * D + B * C)
    cos = (a**2 + b**2 - t**2) / (2 * a * b)
    inner = sp.integrate(t * (P + Q * cos) / t**3, (t, a - b, a + b))
    form = 2 * b * (a * b * (A - B) * (C - D) / (a**2 - b**2) - b * Q / (a + b))
    d1 = sp.simplify(a * b * inner - form)
    # 2^3S (no angular factors): P -> (A - B)(C - D), Q -> 0
    inner_s = sp.integrate(t * (A - B) * (C - D) / t**3, (t, a - b, a + b))
    d2 = sp.simplify(a * b * inner_s - 2 * b * a * b * (A - B) * (C - D) / (a**2 - b**2))
    return d1, d2


def cartesian_functions(state, D):
    x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    V1, V2 = (x1, y1, z1), (x2, y2, z2)
    N1, N2 = sp.sqrt(x1**2 + y1**2 + z1**2), sp.sqrt(x2**2 + y2**2 + z2**2)
    v = "2s" if state == "3S" else "2p"

    def rad(f, N):
        return sum(sp.sympify(cf) * N**n * sp.log(N) ** k * sp.exp(-g * N) for (n, k, g), cf in f.items())
    u_, v_ = dl.ORB["1s"][0], dl.ORB[v][0]
    wu, wv = D[("hr", "1s")][0], D[("hr", v)][0]
    pairs = []
    for M in (range(1) if state == "3S" else range(3)):
        a1, a2 = (1, 1) if state == "3S" else (V1[M] / N1, V2[M] / N2)
        psi = rad(u_, N1) * rad(v_, N2) * a2 - rad(v_, N1) * a1 * rad(u_, N2)
        chi = (rad(wu, N1) * rad(v_, N2) + rad(u_, N1) * rad(wv, N2)) * a2 \
            - (rad(v_, N1) * rad(wu, N2) + rad(wv, N1) * rad(u_, N2)) * a1
        pairs.append((psi, chi))
    return pairs, (x1, y1, z1, x2, y2, z2)


def angular_reduction_check(state, D, fns, rng):
    """max |sum_M psi_M chi_M - (P + Q cos)| (and the same for psi_M psi_M) at random points."""
    pairs, X = cartesian_functions(state, D)
    spc = sp.lambdify(X, sum(p * c for p, c in pairs), "numpy")
    spp = sp.lambdify(X, sum(p * p for p, _ in pairs), "numpy")
    u, v, wu, wv = fns
    worst = 0.0
    for _ in range(20):
        p1, p2 = rng.normal(size=3), rng.normal(size=3)
        r1, r2 = np.array([np.linalg.norm(p1)]), np.array([np.linalg.norm(p2)])
        cs = float(p1 @ p2 / (r1[0] * r2[0]))
        A, B = u(r1) * v(r2), v(r1) * u(r2)
        C, Dd = wu(r1) * v(r2) + u(r1) * wv(r2), v(r1) * wu(r2) + wv(r1) * u(r2)
        if state == "3S":
            pc, pp = (A - B) * (C - Dd), (A - B) ** 2
        else:
            pc, pp = A * C + B * Dd - (A * Dd + B * C) * cs, A * A + B * B - 2 * A * B * cs
        worst = max(worst, abs(spc(*p1, *p2) - pc[0]), abs(spp(*p1, *p2) - pp[0]))
    return worst


# ------------------------------------------------------------------ route 1: 2D quadrature after the exact r12 integral
def panels(edges, xg, wg):
    return (np.concatenate([a + (b - a) * xg for a, b in zip(edges[:-1], edges[1:])]),
            np.concatenate([(b - a) * wg for a, b in zip(edges[:-1], edges[1:])]))


def route1(state, fns, nodes, kernel="chi"):
    """8 pi^2 int dr1 dr2 G(r1, r2) and the norm (M-summed); kernel 'chi' (S_R3) or 'psi' (Q9)."""
    u, v, wu, wv = fns
    xg, wg = np.polynomial.legendre.leggauss(nodes)
    xg, wg = (xg + 1) / 2, wg / 2
    xa, wa = panels(EDGES, xg, wg)
    tot = nrm = 0.0
    for r1, w1 in zip(xa, wa):
        r2, w2 = panels(sorted(set(EDGES + [r1])), xg, wg)
        R1 = np.full_like(r2, r1)
        A, B = u(R1) * v(r2), v(R1) * u(r2)
        if kernel == "chi":
            C, Dd = wu(R1) * v(r2) + u(R1) * wv(r2), v(R1) * wu(r2) + wv(R1) * u(r2)
        else:
            C, Dd = A, B
        m = np.minimum(R1, r2)
        G = 2 * m * R1 * r2 * (A - B) * (C - Dd) / np.abs(R1**2 - r2**2)
        if state == "3P":
            G = G - 2 * m * m * (-(A * Dd + B * C)) / (R1 + r2)
        tot += w1 * np.sum(w2 * G)
        # norm: int d^3r1 d^3r2 sum_M psi_M^2 = (4 pi)^2 int r1^2 r2^2 (A^2 + B^2 [- 2 A B <cos> = 0 for 3P]) ...
        nn = (A - B) ** 2 if state == "3S" else A * A + B * B
        nrm += w1 * np.sum(w2 * R1**2 * r2**2 * nn)
    return 8 * np.pi**2 * tot, 16 * np.pi**2 * nrm


# ------------------------------------------------------------------ route 2: triangle quadrature of sum psi chi / r12^3
def route2_integrands(state, D):
    pairs, X = cartesian_functions(state, D)
    x1, y1, z1, x2, y2, z2 = X
    R1s, R2s, c, sn = sp.symbols("R1s R2s c sn", positive=True)
    r12 = sp.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)
    sub = {x1: R1s, y1: 0, z1: 0, x2: R2s * c, y2: R2s * sn, z2: 0}
    f_chi = (sum(p * ch for p, ch in pairs) / r12**3).subs(sub)
    f_nrm = sum(p * p for p, _ in pairs).subs(sub)
    return (sp.lambdify((R1s, R2s, c, sn), sp.N(f_chi, 30), "numpy"),
            sp.lambdify((R1s, R2s, c, sn), sp.N(f_nrm, 30), "numpy"))


def q9_run5():
    """Run 5's Q9 (task H3's quadrature on the hydrogenic states) from the committed output."""
    text = (HERE / "e70_lo_quadrature_output.txt").read_text()
    out = {}
    for st in ("S", "P"):
        m = re.search(rf"2\^3{st} Q9\s+=\s+(-?[\d.]+e[+-]\d+)", text)
        out["3" + st] = float(m.group(1))
    return out


# ------------------------------------------------------------------ optional: route 1 in mpmath (round-off check)
def mp_gauss_legendre(n, mp):
    """Gauss-Legendre nodes and weights on [0, 1] at mp.dps: numpy's nodes polished by Newton's method."""
    out = []
    for x0 in np.polynomial.legendre.leggauss(n)[0]:
        x = mp.mpf(x0)
        for _ in range(8):
            p, p1 = mp.legendre(n, x), mp.legendre(n - 1, x)
            dp = n * (x * p - p1) / (x * x - 1)
            x -= p / dp
        p, p1 = mp.legendre(n, x), mp.legendre(n - 1, x)
        dp = n * (x * p - p1) / (x * x - 1)
        out.append(((x + 1) / 2, 1 / ((1 - x * x) * dp * dp)))
    return out


def route1_mp(state, D, nodes, dps=30):
    """Route 1 at dps digits (mpmath; nodes, weights, panel edges and functions all in mp): S_R3,0 and Q9_0."""
    import mpmath as mp
    mp.mp.dps = dps
    v = "2s" if state == "3S" else "2p"

    def fn(f):
        terms = [(n, k, mp.mpf(sp.Rational(g).p) / sp.Rational(g).q, mp.mpf(str(sp.N(c, dps + 10))))
                 for (n, k, g), c in f.items()]

        def ev(r):
            lr = mp.log(r)
            return sum(c * r**n * lr**k * mp.exp(-g * r) for n, k, g, c in terms)
        return ev
    u, vv = fn(dl.ORB["1s"][0]), fn(dl.ORB[v][0])
    wu, wv = fn(D[("hr", "1s")][0]), fn(D[("hr", v)][0])
    gl = mp_gauss_legendre(nodes, mp.mp)
    edges = [mp.mpf(0), mp.mpf("1e-4"), mp.mpf("1e-3"), mp.mpf("1e-2"), mp.mpf("0.05"), mp.mpf("0.2"), mp.mpf("0.5"),
             mp.mpf(1), mp.mpf(2), mp.mpf(4), mp.mpf(8), mp.mpf(16), mp.mpf(32), mp.mpf(64)]

    def pts(ed):
        return [(a + (b - a) * x, (b - a) * w) for a, b in zip(ed[:-1], ed[1:]) for x, w in gl]
    tot = tq = nrm = mp.mpf(0)
    for r1, w1 in pts(edges):
        u1, v1, wu1, wv1 = u(r1), vv(r1), wu(r1), wv(r1)
        for r2, w2 in pts(sorted(set(edges + [r1]))):
            u2, v2, wu2, wv2 = u(r2), vv(r2), wu(r2), wv(r2)
            A, B = u1 * v2, v1 * u2
            C, Dd = wu1 * v2 + u1 * wv2, v1 * wu2 + wv1 * u2
            m = min(r1, r2)
            den = abs(r1 * r1 - r2 * r2)
            g = 2 * m * r1 * r2 * (A - B) * (C - Dd) / den
            gq = 2 * m * r1 * r2 * (A - B) ** 2 / den
            if state == "3P":
                g -= 2 * m * m * (-(A * Dd + B * C)) / (r1 + r2)
                gq -= 2 * m * m * (-(2 * A * B)) / (r1 + r2)
            nn = (A - B) ** 2 if state == "3S" else A * A + B * B
            tot += w1 * w2 * g
            tq += w1 * w2 * gq
            nrm += w1 * w2 * r1 * r1 * r2 * r2 * nn
    N = 16 * mp.pi**2 * nrm
    return 8 * mp.pi**2 * tot / N, 8 * mp.pi**2 * tq / N, N


EXACT_NORM = {"3S": 16 * np.pi**2, "3P": 3 * 64 * np.pi**2}
U_FLOOR = 1e-13


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nodes", type=int, nargs="+", default=[16, 24, 32])
    ap.add_argument("--nodes2", type=int, nargs="+", default=[16, 24, 32])
    ap.add_argument("--mp", type=int, nargs="*", default=None,
                    help="only run route 1 in mpmath (30 digits) at these node counts (round-off check)")
    args = ap.parse_args()
    if args.mp is not None:
        import mpmath as mpm
        print("H2 run 6: route 1 of S_R3,0 (and Q9_0) in mpmath at 30 digits, a round-off check of the float64 values")
        for state in ("3S", "3P"):
            _, D = orbitals(state)
            for n in args.mp or [16]:
                t0 = time.time()
                s0, q9, N = route1_mp(state, D, n)
                print(f"  {state}, {n} nodes/panel: S_R3,0 = {s0}  Q9_0 = {q9}  "
                      f"norm/exact - 1 = {float(N / ((16 if state == '3S' else 192) * mpm.pi**2) - 1):.1e}"
                      f"  [{time.time() - t0:.0f} s]")
                sys.stdout.flush()
        return
    print("H2 run 6: S_R3 = <r^-3 R0 H_R> at leading order (YPP23 E_sec, lines 315-321). ESTIMATES; exploratory (D-003).")
    d1, d2 = r12_reduction_check()
    print(f"1. SymPy: closed-form r12 integral minus the cancellation-free form: 2^3P {d1}; 2^3S {d2}")
    q9 = q9_run5()
    rng = np.random.default_rng(6)
    results = {}
    for state in ("3S", "3P"):
        fns, D = orbitals(state)
        print(f"== {state} ==")
        print(f"  angular reduction sum_M psi chi = P + Q cos (and psi psi) at 20 random points: largest deviation "
              f"{angular_reduction_check(state, D, fns, rng):.1e}")
        r1 = []
        for n in args.nodes:
            t0 = time.time()
            I, N = route1(state, fns, n, "chi")
            Iq, _ = route1(state, fns, n, "psi")
            r1.append((n, I / N, Iq / N, N))
            print(f"  route 1, {n} nodes/panel: norm {N:.13f} (exact {EXACT_NORM[state]:.13f}); <1/r^3> = Q9_0 = {Iq / N:.13f}"
                  f" (run 5, H3 quadrature: {q9[state]:.13f}); S_R3,0 = {I / N:.13f}  [{time.time() - t0:.1f} s]")
        # u: twice the change between the two largest node counts (PREREGISTRATION section 2), with a floor of
        # 1e-13 for double-precision round-off (a judgment; the node change itself is ~1e-17)
        s1, u1 = r1[-1][1], max(2 * abs(r1[-1][1] - r1[-2][1]), U_FLOOR)
        uq = abs(r1[-1][2] - r1[-2][2])
        print(f"  route 1: S_R3,0 = {s1:.12f} (u = {u1:.1e}); Q9_0 = {r1[-1][2]:.12f} (u = {uq:.1e}), "
              f"minus run 5's value: {r1[-1][2] - q9[state]:+.1e}")
        t0 = time.time()
        Fc, Fn = route2_integrands(state, D)
        print(f"  route 2 integrands built [{time.time() - t0:.0f} s]")
        r2 = []
        for n in args.nodes2:
            t0 = time.time()
            nr = integrate(Fn, n, EDGES)
            ic = integrate(Fc, n, EDGES)
            r2.append((n, ic / nr))
            print(f"  route 2 (triangle quadrature), {n} nodes: norm {nr:.10f}; S_R3,0 = {ic / nr:.12f}, "
                  f"minus route 1: {ic / nr - s1:+.2e}  [{time.time() - t0:.0f} s]")
            sys.stdout.flush()
        results[state] = (s1, u1, r2[-1][1])
        contrib = float(COEF_SR3) * s1
        print(f"  contribution to c1^(7,0): (-7/(3 pi)) x S_R3,0 = {contrib:+.12f} (u = {abs(float(COEF_SR3)) * u1:.1e})")
        print(f"  RESULT {state} S_R3_0 {s1:.14f} {u1:.3e}")


if __name__ == "__main__":
    main()
