#!/usr/bin/env python3
"""Task N1c (checker, blind), parts 2-3: T(s) and its averages, from an independent code path.

Run from the repository root (about 3-6 minutes on one core):

    python helium/derivation/n1c/n1c_numerics.py > helium/derivation/n1c/n1c_numerics_output.txt

Writes helium/derivation/n1c/n1c_numerics.json. Exploratory (DEVIATIONS.md D-007). Estimates
(numerical, not interval); the uncertainty of each number is obtained from internal
variations printed in the output (quadrature step, grid range, tail split, basis size).

Independent pieces (nothing from N1's or N3's code):
- 1s dipole response of hydrogen (Z = 1) from exact oscillator strengths:
  discrete f(1s->np) = 2^8 n^5 (n-1)^(2n-4) / (3 (n+1)^(2n+4)), w_n = (1 - 1/n^2)/2;
  continuum df/dE = (2^8/3) exp(-(4/k) atan k) / ((1+k^2)^4 (1 - exp(-2 pi/k))), E = k^2/2, w = 1/2 + E
  (per hartree). Discrete n <= N summed, n > N by moments of delta_n = w_n^2 - 1/4; continuum by
  the trapezoid rule in ln E. The tail sums use Euler-Maclaurin (mpmath nsum method "e"); the
  default Richardson/Shanks method lost 4.7e-10 of the TRK sum here. Checked against sum rules S(0) = 1, S(-1) = 2, S(-2) = 9/2,
  S(-3) = 43/4, S(1) = 2/3, S(2) = 4/3 (exact values for hydrogen 1s; S(-3)/2 = 43/8 is the beta
  printed in arXiv:1007.1440v1 after eq. KSBT-short), and the
  continuity of n^3 f_n with df/dE at threshold. Z scaling: alpha_Z(i xi) = alpha_1(i xi/Z^2)/Z^4.
- Potential (derived in n1c_derivation.py, equal to arXiv:1007.1440v1 eq. ION-ALL):
  E(R) = -(1/(pi R^6)) Int_0^inf dxi alpha(i xi) xi^-2 [exp(-2u) P(u) - 3], u = xi R / c,
  P(u) = u^4 + 2u^3 + 5u^2 + 6u + 3; RV1's mechanism alone (class T):
  E_T(R) = (1/(3 pi c^4 R^2)) Int_0^inf dxi gamma(xi) K_T(xi R/c), gamma = 1 - xi^2 alpha(i xi),
  K_T(y) = 2 exp(-2y) + (3/y^2 - exp(-y)(1 + 3/y + 3/y^2))^2.
- Normalization (RV1 FINDINGS 3.1): energy beyond the alpha^6 term = (4 Z^4/(3 pi^2 R)) T(Z^2 alpha R)
  alpha^7 m. With s = Z^2 alpha R and eta = xi/Z^2 this gives (no Z or alpha left):
  T_tot(s) = -(3 pi/(4 s^5)) Int deta alpha_1(i eta) eta^-2 [g(s eta) - 3]
             - 3 pi^2/(4 s^3) + 7 pi/(8 s^2) - pi^2/(4 s),
  T_T(s)   = (pi/(4 s)) Int deta gamma_1(eta) K_T(s eta) - 3 pi^2/(16 s).
  The subtracted terms are the near-zone alpha^4, alpha^5, alpha^6 terms
  alpha^2 S(-1)/(2R^4) - (7/(6 pi)) alpha^3/R^3 + alpha^4 S(1)/(2 R^2) (S(-1) = 2/Z^2, S(1) = 2Z^2/3);
  class T has only the alpha^6 term (3/8) S(1) alpha^4/R^2. That these are the right subtractions
  is checked numerically below: T(s) - Phi_7(s) -> 0 like sqrt(s).
- alpha^7 truncations: Phi_7,tot(s) = (22 pi/15)[ln s + ln k0 + gamma_E - 193/165],
  Phi_7,T(s) = (4 pi/3)[ln s + ln(k0/2) + (11/10) ln 2 + gamma_E - 17/15] (RV1 FINDINGS 3.1),
  with ln k0 (1s Bethe logarithm, Rydberg units) computed here from the same oscillator strengths.
- Averages: 2^3S and 2^3P from helium/wavefunctions/states.py (H3's solver, cached with
  helium/checks/h5/solve_cache.py), with E = (2Z/(3 pi^2)) <4 pi delta^3(r1) F(Z^2 alpha r2)/r2>,
  <4 pi delta^3(r1) G(r2)/r2> = 8 Int r D(r) G(r) dr / s (states.py docstring); hydrogenic
  outer orbitals (charge 1) with E = (4 Z^4/(3 pi^2)) Int u^2 T(Z^2 alpha rho)/rho drho. Radial
  quadrature: trapezoid rule in ln r (no interpolation of T: T is evaluated at every node).
"""

import json
import math
import pathlib
import sys
import time

import mpmath as mp
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[3]
OUT = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

mp.mp.dps = 50
ALPHA = 1 / mp.mpf("137.035999177")   # CODATA 2022 (arXiv:2409.03787), as in r2_analysis.py
Z = 2
EH_MHZ = mp.mpf("6579683920.502")      # hartree in MHz (CODATA 2022), only for MHz labels

# ----------------------------------------------------------------------------------------------
# 1. The 1s response from oscillator strengths (Z = 1, hartree units)
# ----------------------------------------------------------------------------------------------


def f_disc(n):
    n = mp.mpf(n)
    return mp.mpf(256) * n**5 * (n - 1) ** (2 * n - 4) / (3 * (n + 1) ** (2 * n + 4))


def w_disc(n):
    n = mp.mpf(n)
    return (1 - 1 / n**2) / 2


def dfdE(E):
    k = mp.sqrt(2 * E)
    return mp.mpf(256) / 3 * mp.exp(-4 * mp.atan(k) / k) / ((1 + k * k) ** 4 * (-mp.expm1(-2 * mp.pi / k)))


class Response:
    """alpha_1(i eta) and gamma_1(eta) = sum f w^2/(w^2 + eta^2) for hydrogen 1s."""

    def __init__(self, n_disc=200, n_mom=14, h_c=mp.mpf("0.1"), x_c=(-110, 210)):
        self.N = n_disc
        self.disc = [(f_disc(n), w_disc(n)) for n in range(2, n_disc + 1)]
        # tail n > N: moments M_j = sum f_n delta_n^j, delta_n = w_n^2 - 1/4
        self.mom = []
        for j in range(n_mom + 2):
            self.mom.append(mp.nsum(lambda n, j=j: f_disc(n) * (w_disc(n) ** 2 - mp.mpf(1) / 4) ** j,
                                    [n_disc + 1, mp.inf], method="e"))
        # continuum: trapezoid in x = ln E
        self.cont = []
        x = mp.mpf(x_c[0])
        while x <= x_c[1]:
            E = mp.exp(x)
            W = h_c * E * dfdE(E)
            if W != 0:
                self.cont.append((W, mp.mpf(1) / 2 + E))
            x += h_c
        self.h_c, self.x_c, self.n_mom = h_c, x_c, n_mom

    def _tail(self, eta2, kind):
        a = mp.mpf(1) / 4 + eta2
        tot = mp.mpf(0)
        for j in range(self.n_mom):
            if kind == "alpha":
                num = self.mom[j]
            else:  # f (1/4 + delta)/(a + delta)
                num = self.mom[j] / 4 + self.mom[j + 1]
            tot += (-1) ** j * num / a ** (j + 1)
        return tot

    def alpha(self, eta):
        e2 = mp.mpf(eta) ** 2
        s = mp.fsum(f / (w * w + e2) for f, w in self.disc)
        s += self._tail(e2, "alpha")
        s += mp.fsum(W / (w * w + e2) for W, w in self.cont)
        return s

    def gamma(self, eta):
        e2 = mp.mpf(eta) ** 2
        s = mp.fsum(f * w * w / (w * w + e2) for f, w in self.disc)
        s += self._tail(e2, "gamma")
        s += mp.fsum(W * w * w / (w * w + e2) for W, w in self.cont)
        return s

    def S(self, p):
        """Sum rule S(p) = sum f w^p (discrete tail by nsum directly)."""
        d = mp.fsum(f * w**p for f, w in self.disc)
        d += mp.nsum(lambda n: f_disc(n) * w_disc(n) ** p, [self.N + 1, mp.inf], method="e")
        c = mp.fsum(W * w**p for W, w in self.cont)
        return d + c

    def bethe_log_ry(self):
        """ln k0 of 1s in Rydberg units: sum f w^2 ln w / sum f w^2 (w in hartree) + ln 2."""
        num = mp.fsum(f * w**2 * mp.log(w) for f, w in self.disc)
        num += mp.nsum(lambda n: f_disc(n) * w_disc(n) ** 2 * mp.log(w_disc(n)), [self.N + 1, mp.inf],
                       method="e")
        num += mp.fsum(W * w**2 * mp.log(w) for W, w in self.cont)
        return num / self.S(2) + mp.log(2)


# ----------------------------------------------------------------------------------------------
# 2. Kernels, with exact small-argument series
# ----------------------------------------------------------------------------------------------
_y = sp.symbols("y")
_g3_ser = sp.series(sp.exp(-2 * _y) * (_y**4 + 2 * _y**3 + 5 * _y**2 + 6 * _y + 3) - 3, _y, 0, 16).removeO()
_q_ser = sp.series(3 / _y**2 - sp.exp(-_y) * (1 + 3 / _y + 3 / _y**2), _y, 0, 16).removeO()
G3_COEF = [mp.mpf(sp.Rational(_g3_ser.coeff(_y, k)).p) / sp.Rational(_g3_ser.coeff(_y, k)).q for k in range(16)]
Q_COEF = [mp.mpf(sp.Rational(_q_ser.coeff(_y, k)).p) / sp.Rational(_q_ser.coeff(_y, k)).q for k in range(16)]
SMALL = mp.mpf("1e-3")


def g_minus_3(u):
    if u < SMALL:
        return mp.fsum(c * u**k for k, c in enumerate(G3_COEF))
    return mp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 3


def q_one_photon(y):
    """3/y^2 - exp(-y)(1 + 3/y + 3/y^2)."""
    if y < SMALL:
        return mp.fsum(c * y**k for k, c in enumerate(Q_COEF))
    return 3 / y**2 - mp.exp(-y) * (1 + 3 / y + 3 / y**2)


def K_T(y):
    return 2 * mp.exp(-2 * y) + q_one_photon(y) ** 2


# ----------------------------------------------------------------------------------------------
# 3. T(s): trapezoid rule in x = ln eta on a fixed grid (alpha_1 and gamma_1 precomputed)
# ----------------------------------------------------------------------------------------------
class TFunction:
    def __init__(self, resp, h=mp.mpf("0.1"), x_range=(-45, 40)):
        self.h = h
        self.nodes = []
        x = mp.mpf(x_range[0])
        while x <= x_range[1]:
            eta = mp.exp(x)
            self.nodes.append((eta, resp.alpha(eta), resp.gamma(eta)))
            x += h
        self.x_range = x_range

    def _left_tail(self, f_lo):
        # nodes below the grid: the integrand (in x = ln eta) is f_lo e^(x - x_lo) (1 + O(eta^2)) there,
        # so the omitted trapezoid nodes sum to f_lo / (e^h - 1) (geometric series). Without this the
        # total lost (27 pi/8) eta_lo/s^3 (0.3 at s = 1e-6): its integrand is flat in eta at small eta.
        return f_lo / mp.expm1(self.h)

    def total(self, s):
        s = mp.mpf(s)
        vals = [a / eta * g_minus_3(s * eta) for eta, a, _ in self.nodes]
        I = (mp.fsum(vals) + self._left_tail(vals[0])) * self.h
        return (-(3 * mp.pi / (4 * s**5)) * I - 3 * mp.pi**2 / (4 * s**3) + 7 * mp.pi / (8 * s**2)
                - mp.pi**2 / (4 * s))

    def classT(self, s):
        s = mp.mpf(s)
        vals = [eta * gm * K_T(s * eta) for eta, _, gm in self.nodes]
        I = (mp.fsum(vals) + self._left_tail(vals[0])) * self.h
        return mp.pi / (4 * s) * I - 3 * mp.pi**2 / (16 * s)


def phi7_tot(s, lnk0):
    return 22 * mp.pi / 15 * (mp.log(s) + lnk0 + mp.euler - mp.mpf(193) / 165)


def phi7_T(s, lnk0):
    return 4 * mp.pi / 3 * (mp.log(s) + lnk0 - mp.log(2) + mp.mpf(11) / 10 * mp.log(2) + mp.euler
                            - mp.mpf(17) / 15)


# ----------------------------------------------------------------------------------------------
# 4. Averages
# ----------------------------------------------------------------------------------------------
def hydrogenic_u2(name):
    """u(rho)^2 for charge-1 hydrogenic orbitals, int u^2 drho = 1."""
    if name == "3d":
        return lambda r: (mp.mpf(4) / (81 * mp.sqrt(30))) ** 2 * r**6 * mp.exp(-2 * r / 3)
    if name == "2p":
        return lambda r: (1 / (2 * mp.sqrt(6))) ** 2 * r**4 * mp.exp(-r)
    if name == "2s":
        return lambda r: (1 / mp.sqrt(2)) ** 2 * r**2 * (1 - r / 2) ** 2 * mp.exp(-r)
    raise ValueError(name)


def log_grid(t_lo, t_hi, h):
    out, t = [], mp.mpf(t_lo)
    while t <= t_hi:
        out.append(mp.exp(t))
        t += h
    return out


def main():
    t0 = time.time()
    rep = {}
    print("# N1c parts 2-3 (checker, blind): independent numerics. Exploratory (D-007). Estimates.")
    print(f"mpmath dps = {mp.mp.dps}; alpha^-1 = 137.035999177 (CODATA 2022); Z = {Z}")

    # ---- response and its checks ----
    resp = Response()
    resp2 = Response(n_disc=400, h_c=mp.mpf("0.08"), x_c=(-120, 220))   # variation for error estimates
    print(f"\n## 1. 1s response from oscillator strengths ({time.time()-t0:.0f} s)")
    print(f"discrete n <= {resp.N} summed, tail by {resp.n_mom} moments; continuum: {len(resp.cont)} nodes,"
          f" h = {resp.h_c} in ln E, ln E in {resp.x_c}")
    n_big = 10**6
    print(f"threshold continuity: n^3 f_n at n = 10^6: {mp.nstr(mp.mpf(n_big)**3*f_disc(n_big), 15)};"
          f" df/dE at E = 1e-30: {mp.nstr(dfdE(mp.mpf('1e-30')), 15)}")
    exact = {0: 1, -1: 2, -2: mp.mpf(9) / 2, -3: mp.mpf(43) / 4, 1: mp.mpf(2) / 3, 2: mp.mpf(4) / 3}
    rep["sum_rules"] = {}
    for p, ex in exact.items():
        v, v2 = resp.S(p), resp2.S(p)
        print(f"S({p:2d}) = {mp.nstr(v, 30)}   exact {mp.nstr(mp.mpf(ex), 12)}   diff {mp.nstr(v-ex, 3)}"
              f"   (variant diff {mp.nstr(v2-ex, 3)})")
        rep["sum_rules"][str(p)] = {"value": mp.nstr(v, 30), "minus_exact": mp.nstr(v - ex, 3)}
    lnk0 = resp.bethe_log_ry()
    lnk0_2 = resp2.bethe_log_ry()
    print(f"ln k0(1s) [Ry units] = {mp.nstr(lnk0, 20)} (variant {mp.nstr(lnk0_2, 20)});"
          f" RV1 FINDINGS 3.1 uses 2.98413")
    rep["ln_k0"] = mp.nstr(lnk0, 20)
    for eta in ["0", "0.3", "1", "10", "1e3"]:
        a1, a2 = resp.alpha(mp.mpf(eta)), resp2.alpha(mp.mpf(eta))
        print(f"alpha_1(i*{eta}) = {mp.nstr(a1, 25)}   variant diff {mp.nstr(a1-a2, 3)}")
    print("large-eta tail: eta^(9/2) [alpha_1 - 1/eta^2 + (4/3)/eta^4]  (expect -> a constant):")
    rep["tail"] = {}
    for e in [4, 6, 8, 10, 12]:
        eta = mp.mpf(10) ** e
        a = resp.alpha(eta)
        c = eta ** mp.mpf(4.5) * (a - 1 / eta**2 + mp.mpf(4) / 3 / eta**4)
        print(f"  eta = 1e{e}: {mp.nstr(c, 15)}")
        rep["tail"][f"1e{e}"] = mp.nstr(c, 15)

    # ---- T(s) ----
    print(f"\n## 2. T(s) beyond the alpha^6 term ({time.time()-t0:.0f} s)")
    TF = TFunction(resp)
    TFb = TFunction(resp2, h=mp.mpf("0.08"), x_range=(-50, 45))
    print(f"eta grid: {len(TF.nodes)} nodes, h = {TF.h}, ln eta in {TF.x_range};"
          f" variant: {len(TFb.nodes)} nodes, h = {TFb.h}, ln eta in {TFb.x_range}, variant response")
    rep["T"] = {}
    print(f"{'s':>8} {'T total':>22} {'T class T (RV1)':>22} {'CT+SS = tot - T':>20} {'|var| tot':>9} {'|var| T':>9}")
    # the five values of the N1c task, then 0.1, 1, 3 (printed for RV1's mechanism in claim P-051(c))
    for s in ["0.01", "0.0823", "0.3", "1.2", "10", "0.1", "1", "3"]:
        tt, tT = TF.total(s), TF.classT(s)
        tt2, tT2 = TFb.total(s), TFb.classT(s)
        print(f"{s:>8} {mp.nstr(tt, 16):>22} {mp.nstr(tT, 16):>22} {mp.nstr(tt-tT, 12):>20}"
              f" {mp.nstr(abs(tt-tt2), 2):>9} {mp.nstr(abs(tT-tT2), 2):>9}")
        rep["T"][s] = {"total": mp.nstr(tt, 16), "classT": mp.nstr(tT, 16),
                       "var_total": mp.nstr(abs(tt - tt2), 2), "var_classT": mp.nstr(abs(tT - tT2), 2)}

    # ---- small s: alpha^7 term and the half-power coefficient ----
    print(f"\n## 3. Small s: T - Phi_7 -> 0 like sqrt(s) ({time.time()-t0:.0f} s)")
    a_c_exact = -848 * mp.sqrt(2) * mp.pi ** mp.mpf(1.5) / 231
    print(f"P-056(a)/RV2 half-power coefficient a_c = -848 sqrt(2) pi^(3/2)/231 = {mp.nstr(a_c_exact, 15)}"
          " (compared only in n1c_compare.py; here a_c is fitted)")
    ss = [mp.mpf(10) ** (-k / mp.mpf(2)) for k in range(8, 15)]   # 1e-4 ... 1e-7
    rows = []
    for s in ss:
        dt = TF.total(s) - phi7_tot(s, lnk0)
        dT = TF.classT(s) - phi7_T(s, lnk0)
        rows.append((s, dt, dT))
        print(f"s = {mp.nstr(s, 4):>8}: (T_tot - Phi7)/sqrt(s) = {mp.nstr(dt/mp.sqrt(s), 12):>16};"
              f" (T_T - Phi7_T)/sqrt(s) = {mp.nstr(dT/mp.sqrt(s), 12):>16}")
    # least squares: D(s) = d0 + a sqrt(s) + b s ln s + c s + e s^1.5
    def fit(idx):
        A = mp.matrix([[1, mp.sqrt(s), s * mp.log(s), s, s ** mp.mpf(1.5)] for s, *_ in rows])
        bvec = mp.matrix([r[idx] for r in rows])
        sol = mp.lu_solve(A.T * A, A.T * bvec)
        return sol
    ft, fT = fit(1), fit(2)
    print(f"fit total: d0 = {mp.nstr(ft[0], 3)}, a = {mp.nstr(ft[1], 10)}, b = {mp.nstr(ft[2], 6)}, c = {mp.nstr(ft[3], 6)}")
    print(f"fit T    : d0 = {mp.nstr(fT[0], 3)}, a = {mp.nstr(fT[1], 10)}, b = {mp.nstr(fT[2], 6)}, c = {mp.nstr(fT[3], 6)}")
    rep["small_s"] = {"d0_total": mp.nstr(ft[0], 3), "a_total": mp.nstr(ft[1], 10),
                      "d0_T": mp.nstr(fT[0], 3), "a_T": mp.nstr(fT[1], 10),
                      "rows": [[mp.nstr(s, 6), mp.nstr(a / mp.sqrt(s), 12), mp.nstr(b / mp.sqrt(s), 12)]
                               for s, a, b in rows]}

    # ---- hydrogenic averages ----
    print(f"\n## 4. Hydrogenic outer orbitals, charge 1, Z = 2 core ({time.time()-t0:.0f} s)")
    print("E = (4 Z^4/(3 pi^2)) Int u^2 F(Z^2 alpha rho)/rho drho, alpha^7 m; trapezoid in ln rho")
    pref_h = 4 * mp.mpf(Z) ** 4 / (3 * mp.pi**2)
    rep["hydrogenic"] = {}
    cacheT = {}

    def Tvals(s):
        key = mp.nstr(s, 40)
        if key not in cacheT:
            cacheT[key] = (TF.total(s), TF.classT(s))
        return cacheT[key]

    for name in ["3d", "2p", "2s"]:
        u2 = hydrogenic_u2(name)
        res = {}
        for h in [mp.mpf("0.15"), mp.mpf("0.1")]:
            grid = log_grid(-12, 5.2, h)
            acc = {"tot": 0, "T": 0, "tot7": 0, "T7": 0, "norm": 0}
            for r in grid:
                s = Z**2 * ALPHA * r
                tt, tT = Tvals(s)
                wgt = h * r * u2(r) / r       # dr = r dt
                acc["tot"] += wgt * tt
                acc["T"] += wgt * tT
                acc["tot7"] += wgt * phi7_tot(s, lnk0)
                acc["T7"] += wgt * phi7_T(s, lnk0)
                acc["norm"] += h * r * u2(r)
            res[str(h)] = {k: pref_h * v if k != "norm" else v for k, v in acc.items()}
        r1, r0 = res["0.1"], res["0.15"]
        out = {}
        for k in ["tot", "T"]:
            b6 = r1[k]
            a7 = r1[k + "7"]
            out[k] = {"beyond_a6": mp.nstr(b6, 12), "a7": mp.nstr(a7, 12), "remainder": mp.nstr(b6 - a7, 12),
                      "step_var": mp.nstr(abs(r1[k] - r0[k]), 2)}
        out["CT_plus_SS"] = {"beyond_a6": mp.nstr(r1["tot"] - r1["T"], 12),
                             "a7": mp.nstr(r1["tot7"] - r1["T7"], 12),
                             "remainder": mp.nstr((r1["tot"] - r1["tot7"]) - (r1["T"] - r1["T7"]), 12)}
        out["norm"] = mp.nstr(r1["norm"], 15)
        rep["hydrogenic"][name] = out
        print(f"{name}: norm {mp.nstr(r1['norm'], 12)}; total beyond a6 {out['tot']['beyond_a6']}"
              f" (= {mp.nstr(r1['tot']*ALPHA**5*EH_MHZ, 6)} MHz), a7 {out['tot']['a7']},"
              f" remainder {out['tot']['remainder']} [step var {out['tot']['step_var']}]")
        print(f"    class T (RV1): beyond a6 {out['T']['beyond_a6']}, a7 {out['T']['a7']},"
              f" remainder {out['T']['remainder']}; CT+SS: {out['CT_plus_SS']['beyond_a6']} /"
              f" {out['CT_plus_SS']['a7']} / {out['CT_plus_SS']['remainder']}")

    # ---- project wave functions ----
    print(f"\n## 5. Project wave functions 2^3S, 2^3P (states.py; cache from solve_cache.py) ({time.time()-t0:.0f} s)")
    from states import load_cached_state  # noqa: E402
    import flint  # noqa: E402
    cache = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path("/tmp/n1c_cache")
    pref = 2 * mp.mpf(Z) / (3 * mp.pi**2)
    rep["states"] = {}
    for name, fname in [("2^3S", "23S"), ("2^3P", "23P")]:
        rep["states"][name] = {}
        for omega in [6, 8, 10]:
            st = load_cached_state(cache / f"{fname}_{omega}.json")
            g = st._delta_r1_function()
            terms = [(mp.mpf(c.mid().str(60, radius=False)), n, mp.mpf(int(lam.p)) / int(lam.q))
                     for (n, lam), c in g.terms.items()]
            s_norm = mp.mpf(st.s.mid().str(60, radius=False))
            Q3 = mp.mpf(st.Q3().mid().str(40, radius=False))
            Q52 = mp.mpf(st.Q52().mid().str(40, radius=False))

            def D(r):
                gv = mp.fsum(c * r**n * mp.exp(-lam * r) for c, n, lam in terms)
                return gv * gv if st.sym == "S" else r * r * gv * gv / 3

            res = {}
            for h in [mp.mpf("0.15"), mp.mpf("0.1")]:
                grid = log_grid(-12, 4.8, h)
                acc_rem, acc_q3, acc_rem_T = 0, 0, 0
                for r in grid:
                    s = Z**2 * ALPHA * r
                    tt, tT = Tvals(s)
                    wgt = h * r * r * D(r)            # r D(r) dr with dr = r dt
                    acc_rem += wgt * (tt - phi7_tot(s, lnk0))
                    acc_rem_T += wgt * (tT - phi7_T(s, lnk0))
                    acc_q3 += wgt
                res[str(h)] = (8 * acc_rem / s_norm, 8 * acc_q3 / s_norm, 8 * acc_rem_T / s_norm)
            rem, q3num, remT = res["0.1"]
            rem_b = res["0.15"][0]
            # alpha^7 truncation exactly from Q3 and Q52 (states.py, arb)
            a7 = pref * 22 * mp.pi / 15 * (Q52 + (mp.log(Z**2 * ALPHA) + lnk0 - mp.mpf(193) / 165) * Q3)
            a7T = pref * 4 * mp.pi / 3 * (Q52 + (mp.log(Z**2 * ALPHA) + lnk0 - mp.log(2) + mp.mpf(11) / 10 * mp.log(2)
                                                 - mp.mpf(17) / 15) * Q3)
            E_rem, E_remT = pref * rem, pref * remT
            out = {"Q3_exact": mp.nstr(Q3, 15), "Q3_quadrature": mp.nstr(q3num, 15),
                   "remainder": mp.nstr(E_rem, 12), "a7": mp.nstr(a7, 12), "beyond_a6": mp.nstr(E_rem + a7, 12),
                   "remainder_classT": mp.nstr(E_remT, 12), "a7_classT": mp.nstr(a7T, 12),
                   "beyond_a6_classT": mp.nstr(E_remT + a7T, 12),
                   "step_var_remainder": mp.nstr(abs(pref * (rem - rem_b)), 2),
                   "remainder_MHz": mp.nstr(E_rem * ALPHA**5 * EH_MHZ, 8)}
            rep["states"][name][str(omega)] = out
            print(f"{name} Omega={omega:2d}: Q3 exact {mp.nstr(Q3, 12)} quad {mp.nstr(q3num, 12)};"
                  f" beyond a6 {out['beyond_a6']}, a7 {out['a7']}, remainder {out['remainder']}"
                  f" ({out['remainder_MHz']} MHz) [step var {out['step_var_remainder']}];"
                  f" class T remainder {out['remainder_classT']}")
    rep["seconds"] = round(time.time() - t0, 1)
    (OUT / "n1c_numerics.json").write_text(json.dumps(rep, indent=1))
    print(f"\nwrote n1c_numerics.json ({rep['seconds']} s)")


if __name__ == "__main__":
    main()
