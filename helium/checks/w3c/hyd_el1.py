"""W3c (blind checker), run 3: E_L1 of a hydrogen-like 1s state from hyd_pl1.py's P_L1(k). One electron, Z = 1 only.

THE ESTIMATOR AND ITS u ARE FIXED HERE, BEFORE ANY VALUE OF E_L1 EXISTS (run 3, rule H-E1). Pushed before the first
application; the script's output is stored as hyd_el1_output.txt. Only hyd_pl1.py's printout of P_L1(k) and its
large-k constants (NOTES.md section 9) preceded it; no integral over k had been formed. Disclosed before the push:
this run read JCP05's beta_1 for 1S in jcp05_values.py (typed by run 2) before this rule existed (NOTES.md section 0,
run 3), so this rule was written by someone who knew the reference value; it was not tuned to it (nothing here
depends on a value of the integral).

Definition (YPP18 = arXiv:1808.00806v3, `eqL1`), in units of alpha^7 m (YPP18 drops the prefactor):

    E_L1 = (2/3pi) I1,
    I1 = int_0^inf dk [ k P_L1(k) - A1 - B1/sqrt(k) - (C1 ln k + D1)/k theta(k - 1) ],

for one electron A1 = -2 Z^4, B1 = sqrt(2) Z^5, C1 = Z^6 (hyd_pl1.exact; the rows follow them), and
D1 = Z^6 (-11/2 + 7 ln 2 - 2 ln Z): YPP18 appendix A's final D1 read for one electron with its term
(Z/2) p pi delta(r) p projected onto L = 0 between the p's (zero on 1s). The plain reading, Z^6 (-5 + 7 ln 2 - 2 ln Z),
is 0.5 Z^6 above what the rows give; the projected one is 1.3e-5 below the fit on k = 10^4 .. 10^6.5 (L96), and the
fit approaches it as the window moves out (4.9e-4, 1.6e-4, 5.1e-5, 1.3e-5 for windows starting at 10^2.5 .. 10^4).
k in atomic units, so theta(k - 1) is at k = 1 hartree.

Estimator (rule H-E1):
  I1 = Q1 + Q2 + T on the ladder L96 = (96, 0.01 Z, 1.22) of hyd_pl1, 60 digits, with the second term of P_L1 in
  its direct form (<psi|p^4|psi> = |p^2 psi|^2 on the basis function, hyd_pl1.Rows.parts):
  Q1 = int_0^1 (k P_L1 - A1) dk - 2 B1, Gauss-Legendre with N1 = 40 nodes in k on [0, 1] (no p state lies below 1s,
       so P_L1 has no pole for k >= 0);
  Q2 = int_1^K Rs(k) dk, Rs = k P_L1 - A1 - B1/sqrt(k) - (C1 ln k + D1)/k, K = 10^6 Z^2, in u = ln k, Gauss-Legendre
       with N2 = 24 nodes on each interval Z^2 [10^j, 10^(j+1)], j = 0..5;
  T  = int_K^inf Rs dk with Rs = (e ln k + f) k^-3/2 + (g ln k + h) k^-2, its coefficients from a least-squares fit
       of k Rs(k) on k = 10^(m/4) Z^2, m = 16..24, integrated in closed form:
       2 K^-1/2 (e (ln K + 2) + f) + K^-1 (g (ln K + 1) + h).
  E_L1 = (2/3pi) I1.

u (rule H-E1; terms added linearly, as PREREGISTRATION.md section 2 says for numerical estimates):
  u_basis = 2 |I1(L96) - I1(L120)|, L120 = (120, 0.008 Z, 1.18), the same estimator. (L72, used by rules H-E2 and
            H-E3, is not used: its p^4 term is off by a near-constant 4.6e-8 in k P_L1 up to k = 10^7, hyd_pl1's
            printout, which would put about 0.05 into I1 from the basis of the comparison, not of the estimate.)
  u_quad  = |I1(N1 = 40, N2 = 24) - I1(N1 = 60, N2 = 36)| on L96;
  u_tail  = the larger of |I1 - I1(K = 10^5.5 Z^2, fit window m = 14..22)| and |T|/10 (a floor for the model's form);
  u_form  = |I1 - I1_eom| on L96, where I1_eom is the same estimator with the p^4 term in hyd_pl1's second form
            (Rows.eom_second, exact for the exact psi, different on a finite basis);
  u = (2/3pi)(u_basis + u_quad + u_tail + u_form).
Guards (the rule's value is reported only if all pass): P_L1(0) within 1e-9 Z^2 of -5 Z^2/4 on L96; the local slope
of the remainder (k P_L1 - A1 - B1/sqrt k) k against ln k between 10^5 and 10^6 Z^2 within 0.1 Z^6 of C1; the fitted D1
of hyd_pl1.fit_d1 on L96 with the window m = 16..26 within 1e-4 Z^6 of the D1 above; |T| < 0.2 Z^6.

Run:  python helium/checks/w3c/hyd_el1.py      (Z = 1; prints the rule's value, u and guards)
"""
import sys

import mpmath as mp

import hyd_el2
import hyd_pl1 as h

L96 = (96, "0.01", "1.22")
L120 = (120, "0.008", "1.18")


def constants(Z):
    ex = h.exact(Z)
    ex["D1"] = ex["D1_projected"]
    return ex


class Rows:
    """k P_L1 on one ladder, in both forms of the p^4 term, from one solve per k (cached)."""

    def __init__(self, Z, lad):
        self.Z = Z
        self.rows = h.Rows(Z, lad)
        self.ex = constants(Z)
        self.cache = {}

    def kp(self, k):
        """(k P_L1 direct, k P_L1 eom)."""
        k = mp.mpf(k)
        key = mp.nstr(k, 50)
        if key not in self.cache:
            a, b = self.rows.both(k)
            self.cache[key] = (k * a, k * b)
        return self.cache[key]

    def Rs(self, k):
        ex = self.ex
        k = mp.mpf(k)
        sub = ex["A1"] + ex["B1"] / mp.sqrt(k) + (ex["C1"] * mp.log(k) + ex["D1"]) / k
        a, b = self.kp(k)
        return a - sub, b - sub


def q1(rows, n1):
    x, w = hyd_el2.gl(n1)
    s = [mp.mpf(0), mp.mpf(0)]
    for xi, wi in zip(x, w):
        k = (xi + 1) / 2
        a, b = rows.kp(k)
        s[0] += wi / 2 * (a - rows.ex["A1"])
        s[1] += wi / 2 * (b - rows.ex["A1"])
    return [v - 2 * rows.ex["B1"] for v in s]


def q2(rows, n2, logK):
    edges = [mp.mpf(0)]
    j = 1
    while j * mp.log(10) < logK - mp.mpf(10) ** -20:
        edges.append(j * mp.log(10))
        j += 1
    edges.append(logK)
    x, w = hyd_el2.gl(n2)
    s = [mp.mpf(0), mp.mpf(0)]
    for a, b in zip(edges[:-1], edges[1:]):
        for xi, wi in zip(x, w):
            u = (b - a) / 2 * xi + (a + b) / 2
            k = mp.exp(u)
            ra, rb = rows.Rs(k)
            s[0] += wi * (b - a) / 2 * ra * k
            s[1] += wi * (b - a) / 2 * rb * k
    return s


def tail(rows, logK, m_lo, m_hi):
    out = []
    for form in (0, 1):
        A, b = [], []
        for m in range(m_lo, m_hi + 1):
            k = mp.mpf(10) ** (mp.mpf(m) / 4)
            L = mp.log(k)
            A.append([L / mp.sqrt(k), 1 / mp.sqrt(k), L / k, 1 / k])
            b.append(k * rows.Rs(k)[form])
        e, f, g, hh = mp.qr_solve(mp.matrix(A), mp.matrix(b))[0]
        K = mp.exp(logK)
        out.append(2 / mp.sqrt(K) * (e * (logK + 2) + f) + (g * (logK + 1) + hh) / K)
    return out


def i1(rows, n1=40, n2=24, logK=None, window=(16, 24)):
    """[(I1, (Q1, Q2, T)) for the direct form, the same for the eom form]."""
    if logK is None:
        logK = mp.log(mp.mpf(10) ** 6)
    a = q1(rows, n1)
    b = q2(rows, n2, logK)
    t = tail(rows, logK, *window)
    return [(a[f] + b[f] + t[f], (a[f], b[f], t[f])) for f in (0, 1)]


def _job(which):
    """One variant of the estimator (run in its own process, one thread). Z = 1."""
    mp.mp.dps = h.DPS
    Z = 1
    if which == "main":
        r = Rows(Z, L96)
        res = i1(r)
        H = r.rows
        p0 = H.pl1(0)
        g1 = abs(p0 + mp.mpf(5) / 4) < mp.mpf("1e-9")
        e5, e6 = mp.mpf(10) ** 5, mp.mpf(10) ** 6
        rem = lambda k: (r.kp(k)[0] - r.ex["A1"] - r.ex["B1"] / mp.sqrt(k)) * k   # noqa: E731
        sl = (rem(e6) - rem(e5)) / (mp.log(e6) - mp.log(e5))
        g2 = abs(sl - r.ex["C1"]) < mp.mpf("0.1")
        d1fit = h.fit_d1(H, 16, 26)[0]
        g3 = abs(d1fit - r.ex["D1"]) < mp.mpf("1e-4")
        g4 = abs(res[0][1][2]) < mp.mpf("0.2")
        return which, {"I1": res[0][0], "parts": res[0][1], "I1_eom": res[1][0], "parts_eom": res[1][1],
                       "guards": (g1, g2, g3, g4), "slope": sl, "d1fit": d1fit, "P0": p0}
    if which == "L120":
        return which, {"I1": i1(Rows(Z, L120))[0][0]}
    if which == "quad":
        return which, {"I1": i1(Rows(Z, L96), n1=60, n2=36)[0][0]}
    if which == "inward":
        return which, {"I1": i1(Rows(Z, L96), logK=mp.log(mp.mpf(10) ** mp.mpf("5.5")), window=(14, 22))[0][0]}
    raise ValueError(which)


def rule(processes=4):
    from multiprocessing import Pool
    with Pool(processes) as pool:
        res = dict(pool.map(_job, ["L120", "quad", "main", "inward"]))
    mp.mp.dps = h.DPS
    m = res["main"]
    val = m["I1"]
    u_basis = 2 * abs(val - res["L120"]["I1"])
    u_quad = abs(val - res["quad"]["I1"])
    u_tail = max(abs(val - res["inward"]["I1"]), abs(m["parts"][2]) / 10)
    u_form = abs(val - m["I1_eom"])
    pref = 2 / (3 * mp.pi)
    return {"I1": val, "parts": m["parts"], "I1_eom": m["I1_eom"], "I1_L120": res["L120"]["I1"],
            "I1_quad": res["quad"]["I1"], "I1_inward": res["inward"]["I1"],
            "u_terms": (u_basis, u_quad, u_tail, u_form), "E_L1": pref * val,
            "u": pref * (u_basis + u_quad + u_tail + u_form), "guards": m["guards"], "slope": m["slope"],
            "d1fit": m["d1fit"], "P0": m["P0"]}


def main():
    res = rule()
    a, b, t = res["parts"]
    print(f"Z = 1: I1 = {mp.nstr(res['I1'], 14)}  (Q1 = {mp.nstr(a, 12)}, Q2 = {mp.nstr(b, 12)}, T = {mp.nstr(t, 6)})")
    print(f"   L120: {mp.nstr(res['I1_L120'], 14)};  more nodes: {mp.nstr(res['I1_quad'], 14)};  "
          f"tail from 10^5.5: {mp.nstr(res['I1_inward'], 14)};  eom form: {mp.nstr(res['I1_eom'], 14)}")
    ub, uq, ut, uf = res["u_terms"]
    print(f"   u terms (in I1): basis {mp.nstr(ub, 3)}, quadrature {mp.nstr(uq, 3)}, tail {mp.nstr(ut, 3)}, "
          f"form {mp.nstr(uf, 3)}")
    g = res["guards"]
    print(f"   guards: P_L1(0) = {mp.nstr(res['P0'], 16)} {g[0]}; slope 1e5..1e6 {mp.nstr(res['slope'], 8)} {g[1]}; "
          f"fitted D1 {mp.nstr(res['d1fit'], 10)} {g[2]}; |T| {g[3]}")
    if all(g):
        print(f"   E_L1(1s, Z = 1) = {mp.nstr(res['E_L1'], 12)}  u = {mp.nstr(res['u'], 3)}  (alpha^7 m; an estimate)")
    else:
        print("   a guard failed: no value is reported (rule H-E1)")


if __name__ == "__main__":
    sys.exit(main())
