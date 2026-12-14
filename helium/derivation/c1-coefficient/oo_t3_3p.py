"""H2 run 4: the orbit-orbit part of T3 for 2^3P, T3_OO = <chi'| OO |psi0>, by quadrature (exploratory, D-003).

T3 = <chi'| h_R1 psi0> (s_hr_first_order.py) contains lambda * OO with OO = -(1/2) p1^i K^ij p2^j,
K = (delta^ij r^2 + r^i r^j)/r^3 (PYP20 eq. breit; run 3's breit_first_order.py). For real functions
<f| p1^i K p2^j |g> = int (d_1i f) K^ij (d_2j g) d^6r (integration by parts; boundary terms vanish, since f has at
most ln r singularities at the nuclei and K ~ 1/r).
chi' = R0 h' psi0 = A[w'_1s(1) 2p(2) + 1s(1) w'_2p(2)] from s_hr_dl.py (closed form), psi0 = A[1s(1) 2p(2)],
both with the same unnormalized orbitals, M-averaged over the three real 2p orbitals so the integrand is
rotationally invariant; it is evaluated at r1 = (R1, 0, 0), r2 = (R2 c, R2 s, 0) (as gradient_pair_lo.py does) and
integrated over the triangle (r1, r2, r12) with composite Gauss-Legendre panels graded towards r = 0 (the
ln r of w'_1s). Floating point: an ESTIMATE; its error is judged from two node counts.
Check through the same pipeline: <psi0|psi0> against the exact 64 pi^2 (M-averaged, unnormalized orbitals, no 1/sqrt 2) and the
leading-order <p1 K p2>_0 = -320/6561 (run 3: OO_0 = 160/6561 = -(1/2) <p1 K p2>_0).
"""

import argparse
import pathlib
import sys
import time

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s_hr_dl as dl  # noqa: E402

x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
R1s, R2s, c, sn = sp.symbols("R1s R2s c sn", positive=True)
V1, V2 = (x1, y1, z1), (x2, y2, z2)
N1 = sp.sqrt(x1**2 + y1**2 + z1**2)
N2 = sp.sqrt(x2**2 + y2**2 + z2**2)


def radial(f, N):
    return sum(sp.sympify(cf) * N**n * sp.log(N) ** k * sp.exp(-g * N) for (n, k, g), cf in f.items())


def functions():
    D = dl.dl_functions("3P")
    u = lambda N: radial(dl.ORB["1s"][0], N)  # noqa: E731
    p = lambda N: radial(dl.ORB["2p"][0], N)  # noqa: E731
    wu = lambda N: radial(D[("hp", "1s")][0], N)  # noqa: E731
    wp = lambda N: radial(D[("hp", "2p")][0], N)  # noqa: E731
    out = []
    for M in range(3):
        a1, a2 = V1[M] / N1, V2[M] / N2
        psi0 = u(N1) * p(N2) * a2 - p(N1) * a1 * u(N2)
        chi = (wu(N1) * p(N2) * a2 + u(N1) * wp(N2) * a2) - (p(N1) * a1 * wu(N2) + wp(N1) * a1 * u(N2))
        out.append((psi0, chi))
    return out


def kernel():
    rv = [V1[i] - V2[i] for i in range(3)]
    rr2 = sum(t * t for t in rv)
    rn = sp.sqrt(rr2)
    return [[(rv[i] * rv[j] + (rr2 if i == j else 0)) / rn**3 for j in range(3)] for i in range(3)]


def integrand(kind):
    K = kernel()
    tot = 0
    for psi0, chi in functions():
        if kind == "norm":
            tot += psi0 * psi0
            continue
        bra = chi if kind == "t3" else psi0
        g1 = [sp.diff(bra, v) for v in V1]
        g2 = [sp.diff(psi0, v) for v in V2]
        tot += sum(g1[i] * K[i][j] * g2[j] for i in range(3) for j in range(3))
    tot = tot / 3
    sub = {x1: R1s, y1: 0, z1: 0, x2: R2s * c, y2: R2s * sn, z2: 0}
    e = tot.subs(sub)
    return sp.lambdify((R1s, R2s, c, sn), e, "numpy")


def integrate(F, nodes, edges):
    xg, wg = np.polynomial.legendre.leggauss(nodes)
    xg, wg = (xg + 1) / 2, wg / 2

    def panel_nodes(ed):
        return (np.concatenate([a + (b - a) * xg for a, b in zip(ed[:-1], ed[1:])]),
                np.concatenate([(b - a) * wg for a, b in zip(ed[:-1], ed[1:])]))

    xa, wa_ = panel_nodes(edges)
    tot = 0.0
    for a, wa in zip(xa, wa_):
        x2_, w2 = panel_nodes(sorted(set(edges + [a])))
        lo, hi = np.abs(a - x2_), a + x2_
        for t, wt in zip(xg, wg):
            rr = lo + (hi - lo) * t
            cc = (a * a + x2_ * x2_ - rr * rr) / (2 * a * x2_)
            ss = np.sqrt(np.clip(1 - cc * cc, 0, None))
            tot += wa * wt * np.sum(w2 * (hi - lo) * F(a, x2_, cc, ss) * a * x2_ * rr)
    return 8 * np.pi**2 * tot


EDGES = [0.0, 1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nodes", type=int, nargs="+", default=[16, 24])
    args = ap.parse_args()
    print("H2 run 4: orbit-orbit part of T3 for 2^3P by quadrature (an ESTIMATE). Exploratory (D-003).")
    t0 = time.time()
    Fn, Fo, Ft = integrand("norm"), integrand("oo0"), integrand("t3")
    print(f"  integrands built [{time.time() - t0:.0f} s]")
    res = []
    for n in args.nodes:
        t0 = time.time()
        nrm = integrate(Fn, n, EDGES)
        oo = integrate(Fo, n, EDGES)
        t3 = integrate(Ft, n, EDGES)
        res.append((n, nrm, oo, t3))
        print(f"  nodes {n}: <psi0|psi0> = {nrm:.12f} (exact 64 pi^2 = {64 * np.pi**2:.12f});"
              f" <p1 K p2>_0/N = {oo / nrm:.12f} (exact -320/6561 = {-320 / 6561:.12f});"
              f" <chi'|p1 K p2|psi0>/N = {t3 / nrm:.12f}  [{time.time() - t0:.0f} s]")
        sys.stdout.flush()
    n, nrm, oo, t3 = res[-1]
    u = abs(t3 / nrm - res[-2][3] / res[-2][1]) if len(res) > 1 else float("nan")
    print(f"  T3_OO = -(1/2) <chi'|p1 K p2|psi0>/N = {-0.5 * t3 / nrm:.10f} (u = {0.5 * u:.1e}, difference of the two"
          f" node counts; an ESTIMATE)")
    print(f"  RESULT 3P T3_OO {-0.5 * t3 / nrm:.12f} {0.5 * u:.3e}")


if __name__ == "__main__":
    main()
