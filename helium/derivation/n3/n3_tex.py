"""N3 (blind checker): T_ex(s), Phi_7(s), the small-s and large-s behaviour, and the
orbital averages of the remainder T_ex - Phi_7. Writes results.json (before any
comparison with RV1's numbers; the comparison is n3_compare.py).

Conventions (from n3_derive.py and n3_kernel.py):
  T_ex(s) = int_0^oo W(t) f(s t) dt,  W(t) = t Re J(it) (hydrogen 1s, velocity form),
  f(x) = (pi/16) (tau(x) - 6)/x,
  tau(x) = 8 e^{-2x}(x^4+2x^3+5x^2+6x+3)/x^4 - 16 e^{-x}(x^2+3x+3)/x^4 + 24/x^4.
  Model energy beyond alpha^6: (4 Z^4/(3 pi^2 rho)) T_ex(Z^2 alpha rho)  [alpha^7 m].
  Phi_7(s) = (4 pi/3) [ln s + ln(k0/2) + (11/10) ln 2 + gamma - 17/15].

Numerics: Gauss-Legendre panels in ln t, one panel per decade from t = 1e-10 to 1e22;
two node counts (16 and 24 per panel) give the quadrature uncertainty u (estimate:
twice the difference, PREREGISTRATION.md section 2). The rho integrals use mpmath's
tanh-sinh quadrature; their error estimate is added to u.

Run: python helium/derivation/n3/n3_tex.py   (a few minutes)
"""
import json
import os
import sys
import time

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from n3_kernel import W  # noqa: E402

mp.mp.dps = 34
X = sp.symbols("x")
TAU = (8 * sp.exp(-2 * X) * (X**4 + 2 * X**3 + 5 * X**2 + 6 * X + 3) / X**4
       - 16 * sp.exp(-X) * (X**2 + 3 * X + 3) / X**4 + 24 / X**4)
_tau_closed = sp.lambdify(X, TAU, "mpmath")
_phi_series = sp.lambdify(X, sp.series((TAU - 6) / X, X, 0, 45).removeO(), "mpmath")


def phi(xv):
    """(tau(x) - 6)/x, cancellation-free."""
    if xv < mp.mpf("0.1"):
        return _phi_series(xv)
    return (_tau_closed(xv) - 6) / xv


def f(xv):
    return mp.pi / 16 * phi(xv)


LNK0_RY = mp.mpf("2.984128555765498")  # recomputed from W in n3_kernel.py (agrees to 4e-16)
C7 = mp.mpf(11) / 10 * mp.log(2) + mp.euler - mp.mpf(17) / 15


def Phi7(s):
    return 4 * mp.pi / 3 * (mp.log(s) + LNK0_RY - mp.log(2) + C7)


class Grid:
    def __init__(self, npan, tmin_exp=-10, tmax_exp=22):
        nodes, weights = gauss_legendre(npan)
        self.t, self.w = [], []
        for d in range(tmin_exp, tmax_exp):
            a, b = mp.log(10) * d, mp.log(10) * (d + 1)
            for xn, wn in zip(nodes, weights):
                lt = (a + b) / 2 + (b - a) / 2 * xn
                tt = mp.exp(lt)
                self.t.append(tt)
                self.w.append(wn * (b - a) / 2 * tt)  # dt = t d(ln t)
        mp.mp.dps = 50
        self.W = [W(tt) for tt in self.t]
        mp.mp.dps = 34
        self.tmax = mp.mpf(10) ** tmax_exp

    def T(self, s):
        s = mp.mpf(s)
        tot = mp.fsum(wi * Wi * f(s * ti) for ti, wi, Wi in zip(self.t, self.w, self.W))
        # tail t > tmax: W ~ 2/t - 4 t^-3/2, f ~ -(3 pi/8)/(s t)  (below 1e-11 for s >= 1e-10)
        tot += -(3 * mp.pi / 4) / (s * self.tmax) + mp.pi / (s * self.tmax ** mp.mpf(1.5))
        return tot


def gauss_legendre(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        xg = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), xg
            for kk in range(2, n + 1):
                p0, p1 = p1, ((2 * kk - 1) * xg * p1 - (kk - 1) * p0) / kk
            dp = n * (xg * p1 - p0) / (xg**2 - 1)
            dx = p1 / dp
            xg -= dx
            if abs(dx) < mp.mpf(10) ** (-mp.mp.dps + 2):
                break
        xs.append(xg)
        ws.append(2 / ((1 - xg**2) * dp**2))
    return xs, ws


def radial_u2(n, l, charge):
    rr = sp.symbols("r", positive=True)
    from sympy.physics.hydrogen import R_nl
    u2 = sp.simplify((rr * R_nl(n, l, rr, charge)) ** 2)
    norm = sp.integrate(u2, (rr, 0, sp.oo))
    assert sp.simplify(norm - 1) == 0
    return sp.lambdify(rr, u2, "mpmath"), u2, rr


_G24 = _G16 = _ALPHA = None


def _orbital_job(job):
    """<(T_ex - Phi7)/rho> over u_nl^2 (charge 1), rho = y^2, Gauss-Legendre panels in y."""
    name, n, l = job
    mp.mp.dps = 24
    Z = 2
    u2f, u2e, rr = radial_u2(n, l, 1)
    mhalf = sp.integrate(u2e * rr ** sp.Rational(-1, 2), (rr, 0, sp.oo))
    vals = {}
    for gname, g in (("g24", _G24), ("g16", _G16)):
        for nn in ((30, 20) if gname == "g24" else (30,)):
            xs, ws = gauss_legendre(nn)
            tot = mp.mpf(0)
            edges = [0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 10, 12, 15]
            for a, b in zip(edges[:-1], edges[1:]):
                for xg, wg in zip(xs, ws):
                    y = (mp.mpf(a) + b) / 2 + (mp.mpf(b) - a) / 2 * xg
                    rho = y * y
                    sv = Z**2 * _ALPHA * rho
                    tot += wg * (mp.mpf(b) - a) / 2 * 2 * y * u2f(rho) * (g.T(sv) - Phi7(sv)) / rho
            vals[f"{gname}_n{nn}"] = tot
    return vals, mhalf


def main():
    t0 = time.time()
    out = {}
    say_lines = []

    def say(*a):
        s = " ".join(str(v) for v in a)
        print(s, flush=True)
        say_lines.append(s)

    g16 = Grid(16)
    g24 = Grid(24)
    say(f"grids built ({len(g16.t)} and {len(g24.t)} nodes), {time.time() - t0:.0f} s")

    def T_u(s):
        a, b = g24.T(s), g16.T(s)
        return a, 2 * abs(a - b)

    # ---------------- T_ex at the five points
    pts = {}
    for s in ["0.1", "0.3", "1", "3", "10"]:
        T, u = T_u(s)
        P7 = Phi7(mp.mpf(s))
        pts[s] = {"T_ex": float(T), "u_T_ex": float(max(u, mp.mpf("1e-18"))), "Phi7": float(P7),
                  "remainder_T_minus_Phi7": float(T - P7), "T_ex_20digits": mp.nstr(T, 20)}
        say(f"s={s}: T_ex = {mp.nstr(T, 16)} (u {mp.nstr(u, 2)}), Phi7 = {mp.nstr(P7, 16)}, T-Phi7 = {mp.nstr(T - P7, 16)}")
    out["T_ex_at_points"] = pts

    # ---------------- small s
    c12 = 16 * mp.pi ** mp.mpf(1.5) * (4 - 53 * mp.sqrt(2)) / 231
    small = {}
    for e in range(2, 11):
        s = mp.mpf(10) ** (-e)
        T, u = T_u(s)
        R = T - Phi7(s)
        small[f"1e-{e}"] = {"T_ex": float(T), "T_minus_Phi7": float(R), "ratio_to_sqrt_s": float(R / mp.sqrt(s)),
                            "u": float(u)}
        say(f"s=1e-{e}: T-Phi7 = {mp.nstr(R, 12)}; (T-Phi7)/sqrt(s) = {mp.nstr(R / mp.sqrt(s), 12)} (limit c_1/2 = {mp.nstr(c12, 12)})")
    out["small_s"] = {"table": small, "c_half_exact": "16 pi^(3/2) (4 - 53 sqrt 2)/231", "c_half": float(c12),
                      "statement": "T_ex(s) - Phi7(s) = c_half sqrt(s) + O(s ln s) as s -> 0"}

    # ---------------- large s series
    sig = {1: mp.mpf(3) / 2, 3: mp.mpf(27) / 4, 4: mp.mpf(129) / 8, 5: mp.mpf(319) / 8}  # sum |p|^2/w^j
    c = {1: -3 * mp.pi**2 / 16, 2: 3 * mp.pi / 8, 4: -135 * mp.pi / 32, 5: 387 * mp.pi**2 / 32,
         6: -13079 * mp.pi / 64}
    exact = {1: "-3 pi^2/16", 2: "3 pi/8", 4: "-135 pi/32", 5: "387 pi^2/32", 6: "-13079 pi/64"}
    large = {}
    for s in ["10", "30", "100", "300", "1000"]:
        sv = mp.mpf(s)
        T, u = T_u(sv)
        ser = sum(c[j] / sv**j for j in c)
        large[s] = {"T_ex": float(T), "series_to_s^-6": float(ser), "difference": float(T - ser), "u": float(u)}
        say(f"s={s}: T_ex = {mp.nstr(T, 15)}; series (1/s..1/s^6) = {mp.nstr(ser, 15)}; diff {mp.nstr(T - ser, 3)}")
    out["large_s"] = {
        "series": "T_ex(s) ~ c1/s + c2/s^2 + c4/s^4 + c5/s^5 + c6/s^6 + O(s^-8) (no s^-3 or s^-7 term; asymptotic)",
        "coefficients_exact": {f"c{j}": exact[j] for j in exact},
        "coefficients": {f"c{j}": float(c[j]) for j in c},
        "origin": {
            "c1": "-(pi/16) tau(0) int S1 dt = -(pi/16)*6*(pi/2): minus the alpha^6 term",
            "c2": "(pi/16) S1(0) int tau du, S1(0) = 3/2 (TRK), int tau = 4: energy alpha^3/(2 pi rho^3) hartree",
            "c4": "(pi/16)(-27/4) int u^2 tau du, int u^2 tau = 10: energy -(5/(4 pi)) alpha alpha_d/rho^5 hartree",
            "c5": "(pi/16)*24*(pi/2)*sum|p|^2/w^4, sum = 129/8",
            "c6": "(pi/16)(319/8) int (u^4 tau - 24) du, integral = -82",
        },
        "table": large,
    }
    say("far-zone energy terms: c2 -> +alpha^3/(2 pi rho^3) hartree; c4 -> -(5/(4 pi)) alpha alpha_d(1s)/rho^5 hartree")

    # ---------------- orbital averages, Z = 2, outer charge 1
    alpha = 1 / mp.mpf("137.035999084")  # CODATA 2018
    Z = 2
    hartree_hz = mp.mpf("6.579683920502e15")  # CODATA 2018
    a7m_mhz = alpha**5 * hartree_hz / mp.mpf(10) ** 6
    avg = {}
    pref = 4 * mp.mpf(Z) ** 4 / (3 * mp.pi**2)
    jobs = [("2s", 2, 0), ("2p", 2, 1), ("3d", 3, 2)]
    global _G24, _G16, _ALPHA
    _G24, _G16, _ALPHA = g24, g16, alpha
    import multiprocessing as mpc
    with mpc.get_context("fork").Pool(3) as pool:
        res = pool.map(_orbital_job, jobs)
    for (name, n, l), (vals, mhalf) in zip(jobs, res):
        A = vals["g24_n30"]
        uA = 2 * max(abs(vals["g24_n30"] - vals["g16_n30"]), abs(vals["g24_n30"] - vals["g24_n20"]))
        E = pref * A
        Elead = pref * c12 * Z * mp.sqrt(alpha) * mp.mpf(str(sp.N(mhalf, 30)))
        avg[name] = {"avg_remainder_over_rho": float(A), "u_avg": float(uA),
                     "E_remainder_alpha7m": float(E), "u_E": float(pref * uA),
                     "E_remainder_MHz": float(E * a7m_mhz),
                     "leading_sqrt_term_alpha7m": float(Elead),
                     "<rho^-1/2>": str(sp.nsimplify(mhalf)),
                     "checks": {k: float(v) for k, v in vals.items()}}
        say(f"{name}: <(T-Phi7)/rho> = {mp.nstr(A, 12)} (u {mp.nstr(uA, 2)}); E_rem = {mp.nstr(E, 10)} alpha^7 m"
            f" = {mp.nstr(E * a7m_mhz, 6)} MHz; leading sqrt(s) term alone {mp.nstr(Elead, 6)}")
    out["orbital_averages_Z2_outer_charge1"] = {
        "definition": "E_rem = (4 Z^4/(3 pi^2)) int u_nl(rho)^2 [T_ex(Z^2 alpha rho) - Phi7(Z^2 alpha rho)]/rho drho, alpha^7 m",
        "alpha": "1/137.035999084 (CODATA 2018)", "alpha7m_in_MHz": float(a7m_mhz), "values": avg}
    out["meta"] = {"task": "N3", "role": "checker (blind)", "written_before_comparison": True,
                   "runtime_s": round(time.time() - t0)}
    out["conventions"] = {
        "t": "imaginary photon energy in units of Z^2 hartree; s = Z^2 alpha rho, rho in bohr",
        "W": "W(t) = t * sum_n |<n|p|1s>|^2 w_n/(w_n^2+t^2) (hydrogen Z = 1, atomic units); W ~ 3t/2 at small t, 2/t - 4 t^(-3/2) at large t",
        "f": "f(x) = (pi/16)(tau(x)-6)/x, tau(x) = 8e^{-2x}(x^4+2x^3+5x^2+6x+3)/x^4 - 16e^{-x}(x^2+3x+3)/x^4 + 24/x^4; f(0) = -2 pi/3, f ~ -(3pi/8)/x at large x",
        "energy": "(4 Z^4/(3 pi^2 rho)) T_ex(s) in alpha^7 m, beyond the alpha^6 term alpha^2<p^2>/(4 rho^2) (Breit seagull)",
        "Phi7": "(4 pi/3)[ln s + ln(k0/2) + (11/10) ln 2 + gamma - 17/15], ln k0 = 2.984128555765498 (Z^2 Ry); derived exactly in n3_derive.py",
    }
    out["W_table"] = {t: float(W(mp.mpf(t))) for t in ["0.01", "0.1", "0.375", "1", "3", "10", "100", "1000"]}
    out["f_table"] = {xv: float(f(mp.mpf(xv))) for xv in ["0", "0.01", "0.1", "1", "3", "10", "100"]}
    with open(os.path.join(HERE, "results.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    with open(os.path.join(HERE, "n3_tex_output.txt"), "w") as fh:
        fh.write("\n".join(say_lines) + "\n")
    say(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
