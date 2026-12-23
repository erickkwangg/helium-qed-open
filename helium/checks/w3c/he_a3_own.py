"""W3c run 18: psi's own A3 of P_L3 for helium 2³S by direct quadrature (blind; NOTES.md section 28). An estimate (double
precision), not a proof; no integral over k and no value of E_L3.

With X = T+ psi/(-i), Y = W+ psi/(-i), v = P psi/(-i) and A = E - H (he_pl3_sub.py), the large-k limit of k R(k)/10 is

    A3(psi) = -(3 ||A X||^2 - 2 <A Y|A v>) / (10 N).

The basis value A3_N (he_pl3_sub.Sub.A3_N) projects A X, A Y and A v on the ³Dᵉ and ³Pᵒ bases; here the functions themselves
are formed and integrated. X = sum_c P[t_c] h_c (he_pl3.channels), and by R3c's de.py H (P[t_b] g) = sum_c P[t_c] K_bc g:
K_11 g = H_S g - 2 g_1/r1 - 2 g_r/r, K_13 = K_23 = g_r/r, K_22 like K_11 with 1 <-> 2, K_33 g = H_S g - g_1/r1 - g_2/r2 - 2 g_r/r,
K_31 = K_32 = 2 g_r/r; on the ³Pᵒ side H (x1 g) = x1 (H_S g - g_1/r1 - g_r/r) + x2 g_r/r and H (x2 g) = x2 (H_S g - g_2/r2
- g_r/r) + x1 g_r/r (po.py's identity). These hold pointwise away from r1, r2, r = 0, and A X is square integrable (about
P[r1 r1] / r1^3, so |A X|^2 ~ 1/r1^2, near the nucleus), so ||A X||^2 is an absolutely convergent integral of a positive
function, which H3's rule can do point by point although its monomials diverge one by one. A v is not square integrable
(about r1^ / r1^2), so only its pairing with A Y is formed. The channel functions are exact function dicts (fmpq); they
are evaluated in double precision at the rule's points.

Checks: ||X||^2 and <Y|v> by the same quadrature against he_pl3's exact norm_T and pair_W; and the result against the
basis values A3_N (he_pl3_reach_output.txt), whose T part is a bound (||A X||^2 >= sigma^T S^-1 sigma), and the fits
of he_pl3_tail.py.

Run:  python helium/checks/w3c/he_a3_own.py OMEGA_PSI [N_QUAD...] [nopart]
      (the singular integrals are taken as 2 <chi ...> with chi = r2^4/(r1^4 + r2^4), so that only electron 1's nucleus,
      which H3's rule resolves, is singular; `nopart` integrates them plainly, which converges slowly in the order)
"""
import math
import os
import sys
import time

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import he_pl3 as h3  # noqa: E402
import he_pl3_sub as hs  # noqa: E402
import quadrature as hq  # noqa: E402
from flint import fmpq  # noqa: E402

hp, de = h3.hp, h3.de
Z = 2


def _m(a, b, c, v=1):
    return {(a, b, c): fmpq(v)}


def H_S(f):
    """The S-state Hamiltonian on a function dict: -(lap1 + lap2)/2 + V f."""
    l1 = hp.lap1(f)
    l2 = hs._swap(hp.lap1(hs._swap(f)))
    V = {(-1, 0, 0): fmpq(-Z), (0, -1, 0): fmpq(-Z), (0, 0, -1): fmpq(1)}
    out = hp.fadd(hp.fscale(l1, fmpq(-1, 2)), hp.fscale(l2, fmpq(-1, 2)))
    return hp.clean(hp.fadd(out, hp.fmulmono(f, V)))


def _g1r1(f):
    return hp.fmulmono(hp.fd1(f), _m(-1, 0, 0))


def _g2r2(f):
    return hp.fmulmono(hp.fd2(f), _m(0, -1, 0))


def _grr(f):
    return hp.fmulmono(hp.fdr(f), _m(0, 0, -1))


def lin(*terms):
    out = {}
    for c, f in terms:
        out = hp.fadd(out, hp.fscale(f, fmpq(c)) if c != 1 else f)
    return hp.clean(out)


def a_channels(ch, E):
    """H X = sum_c P[t_c] HX[c], H Y = x1 HY[0] + x2 HY[1], H v = x1 Hv[0] + x2 Hv[1], as exact function dicts (A = E - H
    is formed at the points)."""
    h1, h2, h3_ = ch["h1"], ch["h2"], ch["h3"]
    k11 = lin((1, H_S(h1)), (-2, _g1r1(h1)), (-2, _grr(h1)))
    k22 = lin((1, H_S(h2)), (-2, _g2r2(h2)), (-2, _grr(h2)))
    k33 = lin((1, H_S(h3_)), (-1, _g1r1(h3_)), (-1, _g2r2(h3_)), (-2, _grr(h3_)))
    HX = {1: lin((1, k11), (2, _grr(h3_))), 2: lin((1, k22), (2, _grr(h3_))),
          3: lin((1, _grr(h1)), (1, _grr(h2)), (1, k33))}

    def hvec(A, B):
        a = lin((1, H_S(A)), (-1, _g1r1(A)), (-1, _grr(A)), (1, _grr(B)))
        b = lin((1, H_S(B)), (-1, _g2r2(B)), (-1, _grr(B)), (1, _grr(A)))
        return a, b
    HY, Hv = hvec(ch["AW"], ch["BW"]), hvec(ch["u"], ch["w"])
    return HX, HY, Hv


class Laurent:
    """Evaluate several function dicts (Laurent monomials times exponentials) at arrays of points, in double precision."""

    def __init__(self, fns):
        groups = {}
        for j, f in enumerate(fns):
            for (al, be), mons in f.items():
                g = groups.setdefault((float(int(al.p)) / float(int(al.q)), float(int(be.p)) / float(int(be.q))), {})
                for m, v in mons.items():
                    g.setdefault(m, np.zeros(len(fns)))[j] += int(v.p) / int(v.q)
        self.groups = []
        for (al, be), g in groups.items():
            mons = sorted(g)
            P = np.array(mons, dtype=int)
            C = np.array([g[m] for m in mons])
            self.groups.append((al, be, P, P.min(axis=0), C))
        self.n = len(fns)

    def __call__(self, r1, r2, r):
        out = np.zeros((r1.size, self.n))
        for al, be, P, lo, C in self.groups:
            top = P.max(axis=0)
            p1 = r1[:, None] ** np.arange(lo[0], top[0] + 1)
            p2 = r2[:, None] ** np.arange(lo[1], top[1] + 1)
            p3 = r[:, None] ** np.arange(lo[2], top[2] + 1)
            mon = p1[:, P[:, 0] - lo[0]] * p2[:, P[:, 1] - lo[1]] * p3[:, P[:, 2] - lo[2]]
            out += (mon @ C) * np.exp(-al * r1 - be * r2)[:, None]
        return out


def contraction(cd, r1, r2, r):
    """de.CONTRACTIONS[cd] at the points, with r1.r2 = (r1^2 + (r2 - r)(r2 + r))/2 to avoid cancellation."""
    p = (r1 ** 2 + (r2 - r) * (r2 + r)) / 2
    c = {(1, 1): 2 / 3 * r1 ** 4, (2, 2): 2 / 3 * r2 ** 4, (1, 2): p * p - r1 ** 2 * r2 ** 2 / 3,
         (1, 3): 4 / 3 * r1 ** 2 * p, (2, 3): 4 / 3 * r2 ** 2 * p, (3, 3): 2 * r1 ** 2 * r2 ** 2 + 2 / 3 * p * p}
    return c[cd] if cd in c else c[(cd[1], cd[0])]


def check_contractions():
    """The closed forms of contraction() against de.CONTRACTIONS (monomials in r1, r2, r), at a few points."""
    pts = [(0.3, 0.7, 0.6), (1.1, 0.4, 0.9), (2.0, 1.5, 3.1)]
    worst = 0.0
    for cd, mons in de.CONTRACTIONS.items():
        for (x1, x2, x3) in pts:
            ref = sum(int(v.p) / int(v.q) * x1 ** a * x2 ** b * x3 ** c for (a, b, c), v in mons.items())
            val = contraction(cd, np.array([x1]), np.array([x2]), np.array([x3]))[0]
            worst = max(worst, abs(val - ref) / max(1.0, abs(ref)))
    return worst


def main(omega_psi, ns=(8, 12), partition=True):
    t0 = time.time()
    mp.mp.dps = hp.DPS
    basis, xs, E = hp.solve_psi(omega_psi)
    psi, _, _, _ = hp.psi_functions(basis, xs)
    ch = h3.channels(psi)
    hs.use_exact_rm2()
    N = hp.psi_expect(psi, {(0, 0, 0): fmpq(1)})
    nT, pW = h3.norm_T(ch) / N, h3.pair_W(ch) / N
    HX, HY, Hv = a_channels(ch, E)
    fns = [ch["h1"], ch["h2"], ch["h3"], HX[1], HX[2], HX[3], ch["AW"], ch["BW"], HY[0], HY[1], ch["u"], ch["w"],
           Hv[0], Hv[1], psi]
    ev = Laurent(fns)
    Ef = float(E)
    print(f"omega_psi {omega_psi}  E {mp.nstr(E, 15)}  monomials per group {[len(g[2]) for g in ev.groups]}  "
          f"contractions check {check_contractions():.1e}  (setup {round(time.time() - t0, 1)} s)")
    print(f"  exact: ||X||^2/N {mp.nstr(nT, 15)}  <Y|v>/N {mp.nstr(pW, 15)}")
    for n in ns:
        t1 = time.time()
        r1, r2, r, w, _, _, _ = hq.triangle_rule(n)
        s = dict.fromkeys(("norm", "XX", "Yv", "AXAX", "AYAv"), 0.0)
        for st in range(0, r1.size, 5000):
            sl = slice(st, st + 5000)
            a1, a2, a, ww = r1[sl], r2[sl], r[sl], w[sl]
            F = ev(a1, a2, a)
            h = {1: F[:, 0], 2: F[:, 1], 3: F[:, 2]}
            ax = {c: Ef * h[c] - F[:, 2 + c] for c in (1, 2, 3)}
            C = {cd: contraction(cd, a1, a2, a) for cd in ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3))}

            def quad(x):
                return (C[(1, 1)] * x[1] ** 2 + C[(2, 2)] * x[2] ** 2 + C[(3, 3)] * x[3] ** 2
                        + 2 * (C[(1, 2)] * x[1] * x[2] + C[(1, 3)] * x[1] * x[3] + C[(2, 3)] * x[2] * x[3]))
            p = (a1 ** 2 + (a2 - a) * (a2 + a)) / 2

            def vpair(A, B, X, Y):
                return a1 ** 2 * A * X + p * (A * Y + B * X) + a2 ** 2 * B * Y
            AY = (Ef * F[:, 6] - F[:, 8], Ef * F[:, 7] - F[:, 9])
            Av = (Ef * F[:, 10] - F[:, 12], Ef * F[:, 11] - F[:, 13])
            s["norm"] += (ww * F[:, 14] ** 2).sum()
            s["XX"] += (ww * quad(h)).sum()
            s["Yv"] += (ww * vpair(F[:, 6], F[:, 7], F[:, 10], F[:, 11])).sum()
            # |A X|^2 and the pairing are symmetric under 1 <-> 2 and singular at both nuclei; H3's rule resolves the
            # nucleus of electron 1 only, so integrate 2 chi times them, chi = r2^4/(r1^4 + r2^4) (as he_a3_printed (i))
            w2 = 2 * ww * a2 ** 4 / (a1 ** 4 + a2 ** 4) if partition else ww
            s["AXAX"] += (w2 * quad(ax)).sum()
            s["AYAv"] += (w2 * vpair(AY[0], AY[1], Av[0], Av[1])).sum()
        nq = s["norm"]
        t, wpart = -3 * s["AXAX"] / (10 * nq), 2 * s["AYAv"] / (10 * nq)
        print(f"  quadrature n {n} ({r1.size} points, {round(time.time() - t1, 1)} s): norm / exact - 1 "
              f"{nq / (float(N) * math.pi ** 2) - 1:.1e};  ||X||^2/N {s['XX'] / nq:.14f} ({s['XX'] / nq - float(nT):.1e})"
              f"  <Y|v>/N {s['Yv'] / nq:.14f} ({s['Yv'] / nq - float(pW):.1e})")
        print(f"    A3(psi) {t + wpart:.12f}  (T part {t:.12f}, W part {wpart:.12f}){'' if partition else '  (no partition)'}")
    print(f"seconds {round(time.time() - t0, 1)}")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "nopart"]
    om = int(args[0]) if args else 5
    main(om, tuple(int(a) for a in args[1:]) or (8, 12), partition="nopart" not in sys.argv)
