"""W3c (blind checker), run 2: E_L3 of a hydrogen-like 1s state from hyd_pl3.py's P_L3(k). One electron, Z = 1 only.

THE ESTIMATOR AND ITS u ARE FIXED HERE, BEFORE ANY VALUE OF E_L3 EXISTS (run 2, rule H-E3). Pushed before the
first application; the script's output is stored as hyd_el3_output.txt. Only hyd_pl3.py's printout of P_L3(k) and
its large-k constants (NOTES.md section 6) preceded it; no integral over k had been formed.

Definition (YPP18 = arXiv:1808.00806v3, `eqL3`), in units of alpha^7 m (YPP18 drops the prefactor):

    E_L3 = (2/3pi) I3,
    I3 = int_0^inf dk [ k P_L3(k) - G3 k^2 - F3 k - A3 - B3/sqrt(k) - (C3 ln k + D3)/k theta(k - 1) ],

for one electron G3 = 0, F3 = Z^2/2, A3 = -3 Z^4, B3 = 8 sqrt(2) Z^5, C3 = -8 Z^6 (hyd_pl3.exact; exact, and the rows
follow them), and D3 = Z^6 (-10 + 24 ln 2 + 16 ln Z): YPP18 appendix C's D3 read for one electron with the term
(3/4) p 4 pi Z delta(r) p evaluated with the projection onto L = 0 between the p's that the paper prescribes, which
is zero on 1s (p phi is a p wave). The reading without that projection (hyd_d3.py, 7.235532 for Z = 1) is 0.6 above
what the rows give (6.635561 on 96 functions, 6.635580 on 72); this one is 3e-5 below them. D3 is not free: with any
other value the integral diverges like ln k. k in atomic units, so theta(k - 1) is at k = 1 hartree.

In the subtracted form of hyd_pl3.py, k P_L3 - F3 k = k R(k)/10 exactly, so the integrand is
    k R(k)/10 - A3 - B3/sqrt(k) - (C3 ln k + D3)/k theta(k - 1).

Estimator (rule H-E3):
  I3 = Q1 + Q2 + T on the ladder L96 = (96, 0.01 Z, 1.22) of hyd_pl3 (the largest there), 60 digits:
  Q1 = int_0^1 (k R/10 - A3) dk - 2 B3, Gauss-Legendre with N1 = 40 nodes in k on [0, 1] (smooth: no l = 1 or l = 2
       state lies below 1s, so P_L3 has no pole for k >= 0);
  Q2 = int_1^K Rs(k) dk, Rs = k R/10 - A3 - B3/sqrt(k) - (C3 ln k + D3)/k, K = 10^6 Z^2, in u = ln k, Gauss-Legendre
       with N2 = 24 nodes on each interval Z^2 [10^j, 10^(j+1)], j = 0..5 (and on [1, Z^2] if Z > 1);
  T  = int_K^inf Rs dk with Rs = (e ln k + f) k^-3/2 + (g ln k + h) k^-2, its coefficients from a least-squares fit
       of k Rs(k) = (e ln k + f) k^-1/2 + (g ln k + h) k^-1 on k = 10^(m/4) Z^2, m = 16..24, integrated in closed
       form: 2 K^-1/2 (e (ln K + 2) + f) + K^-1 (g (ln K + 1) + h).
  E_L3 = (2/3pi) I3.

u (rule H-E3; terms added linearly, as PREREGISTRATION.md section 2 says for numerical estimates):
  u_basis = 2 |I3(L96) - I3(L72)|, L72 = (72, 0.02 Z, 1.3), the same estimator;
  u_quad  = |I3(N1 = 40, N2 = 24) - I3(N1 = 60, N2 = 36)| on L96;
  u_tail  = the larger of |I3 - I3(K = 10^5.5 Z^2, fit window m = 14..22)| (the tail moved inward by half a decade)
            and |T|/10 (a floor for the model's form);
  u = (2/3pi)(u_basis + u_quad + u_tail).
Guards (the rule's value is reported only if all pass): R(0) within 1e-12 Z^2 of -5 Z^2 on L96; the local slope of
the remainder (k P_L3 - F3 k - A3 - B3/sqrt k) k against ln k between 10^5 and 10^6 Z^2 within 0.1 Z^6 of C3; the
fitted D3 of hyd_pl3.fit_d3 on L96 within 1e-4 Z^6 of the D3 above; |T| < 0.2 Z^6.

Scaling (not part of the rule; not evaluated here): with k = Z^2 kappa, I3(Z) = Z^6 [I3(1) + 2 C3(1) ln^2 Z
- 2 D3(1) ln Z], as for I2 in hyd_el2.py.

Run:  python helium/checks/w3c/hyd_el3.py      (Z = 1; prints the rule's value, u and guards)
"""
import sys

import mpmath as mp

import hyd_el2
import hyd_pl3 as h

L96 = (96, "0.01", "1.22")
L72 = (72, "0.02", "1.3")


def constants(Z):
    ex = h.exact(Z)
    Z = mp.mpf(Z)
    ex["D3"] = Z ** 6 * (-10 + 24 * mp.log(2) + 16 * mp.log(Z))
    return ex


class Rows:
    def __init__(self, Z, lad):
        self.Z = Z
        self.rows = h.Rows(Z, lad)
        self.ex = constants(Z)

    def kr(self, k):
        """k P_L3 - F3 k = k R(k)/10."""
        k = mp.mpf(k)
        return k * self.rows.R(k) / 10

    def Rs(self, k):
        ex = self.ex
        k = mp.mpf(k)
        return self.kr(k) - ex["A3"] - ex["B3"] / mp.sqrt(k) - (ex["C3"] * mp.log(k) + ex["D3"]) / k


def q1(rows, n1):
    x, w = hyd_el2.gl(n1)
    s = 0
    for xi, wi in zip(x, w):
        k = (xi + 1) / 2
        s += wi / 2 * (rows.kr(k) - rows.ex["A3"])
    return s - 2 * rows.ex["B3"]


def q2(rows, n2, logK):
    Z = mp.mpf(rows.Z)
    edges = [mp.mpf(0)]
    if Z > 1:
        edges.append(mp.log(Z ** 2))
    base = mp.log(Z ** 2)
    j = 1
    while base + j * mp.log(10) < logK - mp.mpf(10) ** -20:
        edges.append(base + j * mp.log(10))
        j += 1
    edges.append(logK)
    x, w = hyd_el2.gl(n2)
    s = 0
    for a, b in zip(edges[:-1], edges[1:]):
        for xi, wi in zip(x, w):
            u = (b - a) / 2 * xi + (a + b) / 2
            k = mp.exp(u)
            s += wi * (b - a) / 2 * rows.Rs(k) * k
    return s


def tail(rows, logK, m_lo, m_hi):
    Z = mp.mpf(rows.Z)
    A, b = [], []
    for m in range(m_lo, m_hi + 1):
        k = mp.mpf(10) ** (mp.mpf(m) / 4) * Z ** 2
        L = mp.log(k)
        A.append([L / mp.sqrt(k), 1 / mp.sqrt(k), L / k, 1 / k])
        b.append(k * rows.Rs(k))
    e, f, g, hh = mp.qr_solve(mp.matrix(A), mp.matrix(b))[0]
    K = mp.exp(logK)
    return 2 / mp.sqrt(K) * (e * (logK + 2) + f) + (g * (logK + 1) + hh) / K


def i3(rows, n1=40, n2=24, logK=None, window=(16, 24)):
    Z = mp.mpf(rows.Z)
    if logK is None:
        logK = mp.log(mp.mpf(10) ** 6 * Z ** 2)
    a = q1(rows, n1)
    b = q2(rows, n2, logK)
    t = tail(rows, logK, *window)
    return a + b + t, (a, b, t)


def _job(args):
    """One variant of the estimator (run in its own process, one thread)."""
    mp.mp.dps = h.DPS
    Z, which = args
    Zm = mp.mpf(Z)
    if which == "main":
        r = Rows(Z, L96)
        val, parts = i3(r)
        H = r.rows
        a0, b0 = H.R_parts(0)
        g1 = abs(a0 + b0 + 5 * Zm ** 2) < mp.mpf("1e-12") * Zm ** 2
        e5, e6 = mp.mpf(10) ** 5 * Zm ** 2, mp.mpf(10) ** 6 * Zm ** 2
        rem = lambda k: (r.kr(k) - r.ex["A3"] - r.ex["B3"] / mp.sqrt(k)) * k   # noqa: E731
        sl = (rem(e6) - rem(e5)) / (mp.log(e6) - mp.log(e5))
        g2 = abs(sl - r.ex["C3"]) < mp.mpf("0.1") * Zm ** 6
        d3fit = h.fit_d3(H)[0]
        g3 = abs(d3fit - r.ex["D3"]) < mp.mpf("1e-4") * Zm ** 6
        g4 = abs(parts[2]) < mp.mpf("0.2") * Zm ** 6
        return which, {"I3": val, "parts": parts, "guards": (g1, g2, g3, g4), "slope": sl, "d3fit": d3fit,
                       "R0": a0 + b0}
    if which == "L72":
        return which, {"I3": i3(Rows(Z, L72))[0]}
    if which == "quad":
        return which, {"I3": i3(Rows(Z, L96), n1=60, n2=36)[0]}
    if which == "inward":
        return which, {"I3": i3(Rows(Z, L96), logK=mp.log(mp.mpf(10) ** mp.mpf("5.5") * Zm ** 2),
                                window=(14, 22))[0]}
    raise ValueError(which)


def rule(Z=1, processes=4):
    from multiprocessing import Pool
    with Pool(processes) as pool:
        res = dict(pool.map(_job, [(Z, w) for w in ["main", "L72", "quad", "inward"]]))
    mp.mp.dps = h.DPS
    m = res["main"]
    val = m["I3"]
    u_basis = 2 * abs(val - res["L72"]["I3"])
    u_quad = abs(val - res["quad"]["I3"])
    u_tail = max(abs(val - res["inward"]["I3"]), abs(m["parts"][2]) / 10)
    pref = 2 / (3 * mp.pi)
    return {"Z": Z, "I3": val, "parts": m["parts"], "I3_L72": res["L72"]["I3"], "I3_quad": res["quad"]["I3"],
            "I3_inward": res["inward"]["I3"], "u_terms": (u_basis, u_quad, u_tail), "E_L3": pref * val,
            "u": pref * (u_basis + u_quad + u_tail), "guards": m["guards"], "slope": m["slope"],
            "d3fit": m["d3fit"], "R0": m["R0"]}


def main():
    res = rule(1)
    a, b, t = res["parts"]
    print(f"Z = 1: I3 = {mp.nstr(res['I3'], 14)}  (Q1 = {mp.nstr(a, 12)}, Q2 = {mp.nstr(b, 12)}, T = {mp.nstr(t, 6)})")
    print(f"   L72: {mp.nstr(res['I3_L72'], 14)};  more nodes: {mp.nstr(res['I3_quad'], 14)};  "
          f"tail from 10^5.5: {mp.nstr(res['I3_inward'], 14)}")
    ub, uq, ut = res["u_terms"]
    print(f"   u terms (in I3): basis {mp.nstr(ub, 3)}, quadrature {mp.nstr(uq, 3)}, tail {mp.nstr(ut, 3)}")
    g = res["guards"]
    print(f"   guards: R(0) = {mp.nstr(res['R0'], 16)} {g[0]}; slope 1e5..1e6 {mp.nstr(res['slope'], 8)} {g[1]}; "
          f"fitted D3 {mp.nstr(res['d3fit'], 10)} {g[2]}; |T| {g[3]}")
    if all(g):
        print(f"   E_L3(1s, Z = 1) = {mp.nstr(res['E_L3'], 12)}  u = {mp.nstr(res['u'], 3)}  (alpha^7 m; an estimate)")
    else:
        print("   a guard failed: no value is reported (rule H-E3)")


if __name__ == "__main__":
    sys.exit(main())
