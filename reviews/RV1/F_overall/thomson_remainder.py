"""RV1 reviewer's model estimate, part 2 (exploratory, D-004): what the alpha^7 truncation of the
'Thomson' three-body mechanism leaves out, in the frozen-core model of thomson_model.py.

Definitions (thomson_model.py, same directory; Z-scaled variable t = k/Z^2, s = Z^2 alpha rho):
  T_ex(s)  = Int_0^inf W1(t) f(s t) dt            exact in s (all orders beyond alpha^6)
  Phi_7(s) = (4 pi/3) [ln s + ln(k0/2) + 3 C_f/(2 pi)]   the alpha^7 truncation (log + constant),
             which thomson_model.py shows equals the published three-body constant (C5)
  Phi(s)   = T_ex(s) - Phi_7(s)                   the remainder (formally alpha^7.5 and higher)
Energy of the core electron's radiative field scattered by an outer electron at distance rho:
  dE(rho) = (4 Z^4 / (3 pi^2 rho)) * T(Z^2 alpha rho)      in units alpha^7 m (= alpha^5 a.u.)

Outputs: Phi(s) on a grid; its small-s behaviour against the predicted leading term
-4 sqrt(2) C_B sqrt(s); averages over hydrogenic outer orbitals for helium (Z = 2) and for the
1/Z limit (both electrons at charge Z), the latter in the units m alpha^2 (Z alpha)^5 of the
all-order cross-check, next to the reviewer's reconstruction of the published all-order
remainder (reviews/RV1/C_allorder/rv1c_reconstruct.json).

Everything is an ESTIMATE within the model M1-M4 of thomson_model.py.  Numerical accuracy of the
quadratures: about 1e-6 (checked by doubling the panel count and the table density).
"""
import importlib.util
import json
import pathlib
import sys

import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("thomson_model", HERE / "thomson_model.py")
tm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tm)

ALPHA = float(tm.ALPHA)
LNK0 = float(tm.LNK0_1S)
F0 = -2 * np.pi / 3


# ---- f(x) in double precision ---------------------------------------------------------------
def make_f():
    # coefficients by a high-precision polynomial fit of the closed form on [0, 1.2] (even in x)
    with mp.workdps(50):
        n = 16
        xs = [mp.mpf(j + 1) * mp.mpf("1.2") / n for j in range(n)]
        A = mp.matrix(n, n); b = mp.matrix(n, 1)
        f0 = tm.f_fn(mp.mpf(0))
        for i, x in enumerate(xs):
            b[i] = tm.f_fn(x) - f0
            for j in range(n):
                A[i, j] = x**(2 * (j + 1))
        c = mp.lu_solve(A, b)
        coeffs = [float(f0)] + [float(ci) for ci in c]

    def f(x):
        x = np.asarray(x, dtype=float)
        out = np.empty_like(x)
        small = x < 1.0
        xs_ = x[small]
        acc = np.zeros_like(xs_)
        for cj in reversed(coeffs[1:]):
            acc = (acc + cj) * xs_**2
        out[small] = coeffs[0] + acc
        xl = x[~small]
        s, c_ = np.sin(xl), np.cos(xl)
        j0 = s / xl
        a = (s - xl * c_) / xl**3
        b_ = (3 / xl**3 - 1 / xl) * s - 3 * c_ / xl**2
        J0 = -np.pi / 2 * c_
        Ja = np.pi / (2 * xl**2) * (1 - c_) - np.pi / (2 * xl) * s
        Jb = 3 * np.pi / (2 * xl**2) * (1 - c_) + np.pi / 2 * c_ - 3 * np.pi / (2 * xl) * s
        out[~small] = j0 * J0 + 3 * a * Ja - a * Jb - b_ * Ja + b_ * Jb
        return out
    return f


# ---- W1(t) table ----------------------------------------------------------------------------
def make_W(n=7000, umin=-16.0, umax=23.0):
    """W1(t) = t P(t) + 1 tabulated in u = ln t; 4-point Lagrange interpolation of t*W1/(1+t)...

    Interpolated quantity: g(u) = W1(t) * (1 + t) (smooth, tends to 1 at t -> 0 and to 2 at
    t -> inf).  Outside the table: W1 = 1 below, asymptotic 2/t - 4 sqrt2/t^1.5 above.
    """
    us = np.linspace(umin, umax, n)
    with mp.workdps(20):
        g = np.array([float(tm.W1(mp.exp(u)) * (1 + mp.exp(u))) for u in us])
    du = us[1] - us[0]

    def W(t):
        t = np.asarray(t, dtype=float)
        out = np.empty_like(t)
        lo = t < np.exp(umin + 2 * du)
        hi = t > np.exp(umax - 2 * du)
        mid = ~(lo | hi)
        out[lo] = 1.0 - 0.0 * t[lo]
        th = t[hi]
        out[hi] = 2 / th - 4 * np.sqrt(2) / th**1.5
        u = np.log(t[mid])
        i = np.clip(((u - umin) / du).astype(int), 1, n - 3)
        x = (u - us[i]) / du
        gm1, g0, g1, g2 = g[i - 1], g[i], g[i + 1], g[i + 2]
        val = (-x * (x - 1) * (x - 2) / 6 * gm1 + (x + 1) * (x - 1) * (x - 2) / 2 * g0
               - (x + 1) * x * (x - 2) / 2 * g1 + (x + 1) * x * (x - 1) / 6 * g2)
        out[mid] = val / (1 + t[mid])
        return out
    return W


GL_X, GL_W = np.polynomial.legendre.leggauss(16)


def T_exact(s, W, f, npanels=1200):
    """Int_0^inf W1(t) f(s t) dt.

    Mesh in t: the union of (a) panels of length pi/4 in x = s t, which resolve the oscillation of
    f, and (b) a geometric mesh from t = 1e-9 with ratio 1.12, which resolves W1 near t = O(1)
    when s is small.  16-point Gauss-Legendre on each interval, to x_max = npanels*pi/4, plus the
    leading analytic tail -pi cos(2 x_max)/(2 x_max^2) (integrand -> (2/t)(-(pi/2) sin(2 s t)/(s t))).
    """
    h = np.pi / 4
    tmax = npanels * h / s
    lin = np.arange(npanels + 1) * h / s
    geo = 1e-9 * 1.12 ** np.arange(0, int(np.log(tmax / 1e-9) / np.log(1.12)) + 1)
    edges = np.unique(np.concatenate([lin, geo[geo < tmax]]))
    tm_ = 0.5 * (edges[:-1] + edges[1:])
    hh = 0.5 * (edges[1:] - edges[:-1])
    t = (tm_[:, None] + hh[:, None] * GL_X[None, :]).ravel()
    w = (hh[:, None] * GL_W[None, :]).ravel()
    val = np.sum(w * W(t) * f(s * t))
    xmax = npanels * h
    tail = -np.pi * np.cos(2 * xmax) / (2 * xmax**2)
    return val + tail


def Phi7(s, cf):
    return 4 * np.pi / 3 * (np.log(s) + LNK0 - np.log(2.0) + 3 * cf / (2 * np.pi))


# ---- hydrogenic outer orbitals --------------------------------------------------------------
def radial_density(n, l, zeff):
    """|u_nl(r)|^2 for a hydrogenic orbital of charge zeff (Int u^2 dr = 1), for (2,0), (2,1), (3,2)."""
    if (n, l) == (2, 0):
        return lambda r: zeff * (zeff * r)**2 * (1 - zeff * r / 2)**2 * np.exp(-zeff * r) / 2
    if (n, l) == (2, 1):
        return lambda r: zeff * (zeff * r)**4 * np.exp(-zeff * r) / 24
    if (n, l) == (3, 2):
        return lambda r: zeff * (2 * zeff * r / 3)**6 * np.exp(-2 * zeff * r / 3) * (2.0 / 3) / 720
    raise ValueError


def radial_average(func, dens, rmax=90.0, n=4000):
    # composite Gauss-Legendre on a graded grid
    edges = rmax * (np.linspace(0, 1, n // 16 + 1))**2
    xm = 0.5 * (edges[:-1] + edges[1:]); hh = 0.5 * (edges[1:] - edges[:-1])
    r = (xm[:, None] + hh[:, None] * GL_X[None, :]).ravel()
    w = (hh[:, None] * GL_W[None, :]).ravel()
    return np.sum(w * dens(r) * func(r))


def main():
    out = []
    w = out.append
    w("RV1 reviewer's model estimate, part 2: remainder of the alpha^7 truncation (exploratory, D-004)")
    w("Model and checks: thomson_model.py.  Every number is an estimate within the model.\n")
    f = make_f()
    W = make_W()
    # accuracy checks of the double-precision pieces
    with mp.workdps(25):
        errf = max(abs(float(tm.f_fn(mp.mpf(x))) - f(np.array([x]))[0]) for x in [0.01, 0.3, 0.99, 1.01, 2.5, 17.0, 300.0])
        errW = max(abs(float(tm.W1(mp.mpf(t))) - W(np.array([t]))[0]) / float(tm.W1(mp.mpf(t)))
                   for t in [1e-5, 0.02, 0.7, 3.0, 55.0, 1.3e3, 4e6])
    w("accuracy: f(x) double vs 25-digit: max abs diff %.2e;  W1 table vs 25-digit: max rel diff %.2e" % (errf, errW))
    with mp.workdps(25):
        cf = float(tm.C_f())
    w("C_f = %.12f ;  ln(k0/2) = %.12f" % (cf, LNK0 - np.log(2.0)))

    # 1. the remainder on a grid of s
    w("\n1. T_ex(s), its alpha^7 truncation Phi_7(s), and the remainder Phi = T_ex - Phi_7")
    w("   (unit of each: (4 Z^4/(3 pi^2 rho)) alpha^7 m;  one unit of the logarithm is 4 pi/3 = 4.18879)")
    w("   s = Z^2 alpha rho     T_ex        Phi_7       Phi      Phi/(4pi/3)   Phi/sqrt(s)   T_ex (2x panels)")
    svals = [0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.0823, 0.1, 0.15, 0.2, 0.3, 0.5, 0.8, 1.2, 2.0, 4.0]
    table = {}
    for s in svals:
        te = T_exact(s, W, f)
        te2 = T_exact(s, W, f, npanels=2400)
        p7 = Phi7(s, cf)
        table[s] = (te, p7)
        w("   %-9g %12.6f %12.6f %10.6f %10.5f %12.5f   %12.6f" % (s, te, p7, te - p7, (te - p7) / (4 * np.pi / 3), (te - p7) / np.sqrt(s), te2))

    # 2. the leading term of the remainder: -4 sqrt2 C_B sqrt(s)
    with mp.workdps(25):
        f0 = tm.f_fn(mp.mpf(0))
        cb = (mp.quad(lambda x: (tm.f_fn(x) - f0) / x**mp.mpf("1.5"), [0, 0.5, 1, 2, 4])
              + mp.quadosc(lambda x: tm.f_fn(x) / x**mp.mpf("1.5"), [4, mp.inf], omega=2)
              - f0 * 2 / mp.sqrt(4))
        cb = float(cb)
    w("\n2. Leading term of the remainder at small s: W1 - 2/t -> -4 sqrt(2)/t^(3/2), so")
    w("   Phi(s) -> -4 sqrt(2) C_B sqrt(s),  C_B = Int_0^inf dx x^(-3/2) [f(x) - f(0)] = %.8f" % cb)
    w("   coefficient -4 sqrt(2) C_B = %.6f ;  numerical Phi/sqrt(s) at s = 0.0005, 0.001, 0.002: %.4f, %.4f, %.4f"
      % (-4 * np.sqrt(2) * cb, *[(table[s][0] - table[s][1]) / np.sqrt(s) for s in (0.0005, 0.001, 0.002)]))
    w("   (the next terms are of relative order sqrt(s) ln s, so the approach is slow)")
    w("   In energy: dE^(7.5) = -(16 sqrt(2)/(3 pi^2)) C_B Z^5 alpha^(1/2) <rho^(-1/2)> alpha^7 m: a term of order")
    w("   m alpha^7.5 (m alpha^2 (Z alpha)^5.5 in the 1/Z expansion), from electron momenta of order sqrt(2 m k).")

    # 3. helium: Z = 2 core, outer orbital of effective charge zeff
    w("\n3. Helium (Z = 2): average over a hydrogenic outer orbital, dE = (4 Z^4/(3 pi^2)) <T(Z^2 alpha rho)/rho>  [alpha^7 m]")
    w("   zeff = 1: full screening.  zeff matched to PYP21 Table 4's Q3 (frozen core: Q3 = 2 Z^3 <1/rho>):")
    w("   2^3S: <1/rho> = 4.648724/16 = 0.290545 -> zeff = 1.16218 (2s);  2^3P: 4.349766/16 = 0.271860 -> zeff = 1.08744 (2p)")
    Z = 2
    pref = 4 * Z**4 / (3 * np.pi**2)
    sgrid = np.exp(np.linspace(np.log(2e-5), np.log(60.0), 700))
    Tgrid = np.array([T_exact(s, W, f, npanels=600) for s in sgrid])

    def Tfun(s):
        return np.interp(np.log(s), np.log(sgrid), Tgrid)

    rows = [("2s, zeff = 1", 2, 0, 1.0), ("2s, zeff = 1.16218", 2, 0, 1.16218),
            ("2p, zeff = 1", 2, 1, 1.0), ("2p, zeff = 1.08744", 2, 1, 1.08744),
            ("3d, zeff = 1", 3, 2, 1.0)]
    w("   outer orbital            <1/rho>  <ln rho>_1/rho   alpha^7 term   exact (model)   remainder    remainder/'unit'")
    res3 = {}
    for label, n, l, zeff in rows:
        dens = radial_density(n, l, zeff)
        inv = radial_average(lambda r: 1 / r, dens)
        lnr = radial_average(lambda r: np.log(r) / r, dens) / inv
        e7 = pref * radial_average(lambda r: Phi7(Z**2 * ALPHA * r, cf) / r, dens)
        eex = pref * radial_average(lambda r: Tfun(Z**2 * ALPHA * r) / r, dens)
        unit = pref * (4 * np.pi / 3) * inv       # alpha^7 m per unit of the logarithm (80/45 share)
        res3[label] = (inv, lnr, e7, eex, eex - e7, (eex - e7) / unit)
        w("   %-22s %8.5f %10.4f %14.4f %14.4f %12.4f %12.4f" % (label, inv, lnr, e7, eex, eex - e7, (eex - e7) / unit))
    w("   For scale: the helium anomaly is -3.505(384) alpha^7 m for 2^3S and about -3.2 to -3.7 for 2^3P;")
    w("   the 3^3D_1 level agrees with a theory that has no two-electron alpha^7 term to about 0.06(27) alpha^7 m (A1).")
    w("   PYP21 Table 4: <ln r2> weighted by delta(r1)/r2 is Q52/Q3 - gamma = 1.1708 (2^3S), 1.1503 (2^3P).")

    # 4. the 1/Z limit: both electrons at charge Z; units m alpha^2 (Z alpha)^5
    w("\n4. The 1/Z limit (core 1s and outer 2s or 2p, both hydrogenic with charge Z; no exchange):")
    w("   remainder in the units of the all-order cross-check, DeltaG(x) = (4/(3 pi^2)) <Phi(x rho')/rho'>, x = Z alpha")
    w("   next to the reviewer's reconstruction of the published all-order remainder G_nlog(Z) - T")
    w("   (reviews/RV1/C_allorder/rv1c_reconstruct.json; T = the alpha-expansion's 1/Z^1 coefficient).")
    try:
        rec = json.loads((HERE.parent / "C_allorder" / "rv1c_reconstruct.json").read_text())
    except Exception as exc:  # pragma: no cover
        rec = None
        w("   (could not read the reconstruction: %s)" % exc)

    def PhiFun(s):
        return Tfun(s) - Phi7(s, cf)

    d2s, d2p = radial_density(2, 0, 1.0), radial_density(2, 1, 1.0)
    w("   Z     x=Z*alpha   model 2s    model 2p   sqrt-term 2s  sqrt-term 2p")
    hs = -(16 * np.sqrt(2) / (3 * np.pi**2)) * cb * radial_average(lambda r: r**-0.5, d2s)
    hp = -(16 * np.sqrt(2) / (3 * np.pi**2)) * cb * radial_average(lambda r: r**-0.5, d2p)
    model = {}
    for Zi in (2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 30, 32, 36, 40):
        x = Zi * ALPHA
        gs = 4 / (3 * np.pi**2) * radial_average(lambda r: PhiFun(x * r) / r, d2s)
        gp = 4 / (3 * np.pi**2) * radial_average(lambda r: PhiFun(x * r) / r, d2p)
        model[Zi] = (gs, gp)
        w("   %-4d  %8.5f  %10.4f  %10.4f  %10.4f  %10.4f" % (Zi, x, gs, gp, hs * np.sqrt(x), hp * np.sqrt(x)))
    w("   leading-term coefficients h (DeltaG -> h sqrt(x)): 2s %.4f, 2p %.4f" % (hs, hp))
    w("   (area C's fits of the all-order data with 1 + sqrt(x) + x gave h = -1.37(15), -1.09(22), -1.14(21)")
    w("    for 2^3S, 2^3P_0, 2^3P_2, with the intercept then consistent with T; rv1c_halfpower_output.txt)")
    if rec is not None:
        w("\n   Published all-order remainder G_nlog(Z) - T (reviewer's reconstruction; u = published point")
        w("   uncertainties added linearly), next to the model (2s for 2^3S, 2p for 2^3P):")
        w("   Z     2^3S: data (u)      model 2s  |  2^3P_0: data (u)    2^3P_2: data (u)    model 2p")
        st = rec["states"]
        rows = {name: {int(r["Z"]): r for r in st[name]["rows"]} for name in st}
        for Zi in sorted(rows["2^3S_1"]):
            vals = []
            for name in ("2^3S_1", "2^3P_0", "2^3P_2"):
                r = rows[name][Zi]
                vals.append((float(r["G_nlog"]) - float(st[name]["T"]), float(r["u_lin"])))
            w("   %-4d  %8.4f (%.4f)  %8.4f  |  %8.4f (%.4f)  %8.4f (%.4f)  %8.4f"
              % (Zi, vals[0][0], vals[0][1], model[Zi][0], vals[1][0], vals[1][1], vals[2][0], vals[2][1], model[Zi][1]))
        w("   The data's remainder contains every higher-order term of the 1/Z^1 coefficient (all of alpha^8 and")
        w("   beyond, radiative and nonradiative); the model contains one mechanism, without exchange. Only the")
        w("   sign, the size and the shape can be compared.")

    (HERE / "thomson_remainder_output.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
