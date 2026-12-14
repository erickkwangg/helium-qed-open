#!/usr/bin/env python3
"""RV1 area F: second, independent computation of the model function T_ex(s) (exploratory, D-004).

thomson_remainder.py computes T_ex(s) = Int_0^oo W1(t) f(s t) dt from third-order time-ordered
perturbation theory: f(x) from the photon angular integrals, W1 from the closed form of the 1s
dipole response.  Until now that was the only code for T_ex(s).

This script computes the same quantity by a different route:
  (a) the Euclidean (imaginary-frequency) transverse photon propagator in coordinate space, the
      formalism of the area-D reviewer's check (../D_exch_derivation/rv1d_thomson_euclid.py);
      the kernel tau(u) is re-derived here from the propagator's definition (SymPy), not copied;
  (b) the 1s dipole response as an explicit sum over the hydrogen spectrum: discrete 1s -> np
      oscillator strengths plus the photoionization continuum (textbook closed forms; the three
      sum rules S(0) = 1, S(1) = 2/3, S(2) = 4/3 are checked numerically below).

Energy of the model (area D's formula, atomic units, core of charge Z, s = Z^2 alpha rho):
    E(rho) = (16 pi^2 alpha^4/3) (1/rho^2) sum_n |p_n|^2 g(alpha a_n rho),
    g(beta) = (1/pi) Int_0^oo du beta/(beta^2 + u^2) tau(u),   g(0) = tau(0)/2,
and the order-alpha^6 term is the g(0) part.  With |p_n|^2 = (3/2) f_n a_n (oscillator strength
f_n, excitation energy a_n) and hydrogenic scaling, the definition of T_ex in thomson_model.py,
E - E_6 = (4 alpha^5 Z^4/(3 pi^2 rho)) T_ex(s), gives

    T_ex(s) = (6 pi^4/s) * Sum_n f_n a_n [g(s a_n) - g(0)]        (Z = 1 spectrum; sum + integral).

Nothing here is imported from thomson_model.py or thomson_remainder.py except, at the end, the
numbers to compare with.

Run:  python3 -B thomson_crosscheck_euclid.py      (about 2 minutes)
All numbers are estimates (quadrature; the target accuracy is 1e-5 relative).
"""
import importlib.util
import pathlib

import mpmath as mp
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent


def kernel():
    """tau(u) = R^2 Tr D(iu/R; R)^2 from D^{ij} = delta^{ij} G + d_i d_j H."""
    r, w, u = sp.symbols("r w u", positive=True)
    G = sp.exp(-w * r) / (4 * sp.pi * r)                 # Fourier transform of 1/(k^2 + w^2)
    H = (1 - sp.exp(-w * r)) / (4 * sp.pi * w**2 * r)    # Fourier transform of 1/(k^2 (k^2 + w^2))
    # for a radial H: d_i d_j H = delta_ij H'/r + Rhat_i Rhat_j (H'' - H'/r)
    a = G + sp.diff(H, r) / r                            # coefficient of delta_ij
    b = sp.diff(H, r, 2) - sp.diff(H, r) / r             # coefficient of Rhat_i Rhat_j
    # transversality (lap H = -G away from the origin) as a check of the decomposition
    assert sp.simplify(sp.diff(H, r, 2) + 2 * sp.diff(H, r) / r + G) == 0
    dxx = a.subs({r: 1, w: u})
    dzz = (a + b).subs({r: 1, w: u})
    tau = sp.expand(2 * dxx**2 + dzz**2)
    ser = sp.series(tau, u, 0, 9).removeO()
    return u, tau, ser


def main():
    out = []
    w = out.append
    w("RV1 area F: T_ex(s) by a second route (Euclidean propagator + explicit hydrogen spectrum)")
    u, tau_sym, ser = kernel()
    tau0 = ser.coeff(u, 0)
    tau1 = ser.coeff(u, 1)
    w("kernel: tau(0) = %s, tau'(0) = %s   (expected 3/(32 pi^2) and -1/(6 pi^2) from the alpha^6 and alpha^7 terms)"
      % (tau0, tau1))
    assert sp.simplify(tau0 - sp.Rational(3, 32) / sp.pi**2) == 0
    assert sp.simplify(tau1 + sp.Rational(1, 6) / sp.pi**2) == 0
    mp.mp.dps = 30
    tau_f = sp.lambdify(u, tau_sym, "mpmath")
    ser_f = sp.lambdify(u, ser, "mpmath")
    t0 = mp.mpf(3) / 32 / mp.pi**2

    def dtau(x):
        # tau(u) - tau(0); series below 0.02 (the closed form cancels like 1/u^4 there)
        return (ser_f(x) if x < mp.mpf("0.02") else tau_f(x)) - t0

    def dg(beta):
        """g(beta) - g(0) = (1/pi) Int_0^oo du beta/(beta^2+u^2) [tau(u) - tau(0)]."""
        beta = mp.mpf(beta)
        pts = sorted(set([mp.mpf(0), beta / 10, beta, 10 * beta, mp.mpf("0.02"), mp.mpf(1), mp.mpf(10), mp.mpf(100),
                          100 * beta + 1000]))
        val = mp.quad(lambda x: beta / (beta**2 + x**2) * dtau(x), pts)
        last = pts[-1]
        # tail: tau -> 3/(8 pi^2 u^4), so dtau -> -tau0 + 3/(8 pi^2 u^4)
        tail = -t0 * (mp.pi / 2 - mp.atan(last / beta)) + mp.quad(
            lambda x: beta / (beta**2 + x**2) * (3 / (8 * mp.pi**2 * x**4)), [last, mp.inf])
        return (val + tail) / mp.pi

    # check against the area-D reviewer's printed values of g at small beta
    for b, ref in ((mp.mpf("1e-2"), mp.mpf("0.004512182408476778")), (mp.mpf("1e-4"), mp.mpf("0.004744590523279536"))):
        w("g(%s) = %s   (area D output: %s)" % (mp.nstr(b, 3), mp.nstr(dg(b) + t0 / 2, 16), mp.nstr(ref, 16)))

    # table of dg on a log grid, then spline in ln(beta)
    lb = np.linspace(np.log(1e-7), np.log(1e9), 481)
    tab = np.array([float(dg(mp.e**mp.mpf(float(x)))) for x in lb])
    h = lb[1] - lb[0]

    def dgf(beta):
        # 4-point Lagrange interpolation in ln(beta) on the uniform grid (no SciPy in the environment)
        x = np.log(np.clip(np.asarray(beta, dtype=float), 1e-7, 1e9))
        t = (x - lb[0]) / h
        i = np.clip(np.floor(t).astype(int), 1, len(lb) - 3)
        d = t - i
        wm1 = -d * (d - 1) * (d - 2) / 6
        w0 = (d + 1) * (d - 1) * (d - 2) / 2
        w1 = -(d + 1) * d * (d - 2) / 2
        w2 = (d + 1) * d * (d - 1) / 6
        return wm1 * tab[i - 1] + w0 * tab[i] + w1 * tab[i + 1] + w2 * tab[i + 2]

    # spot check of the interpolation
    errs = [abs(float(dg(mp.mpf(b))) - float(dgf(b))) / abs(float(dg(mp.mpf(b)))) for b in (3.3e-4, 0.0471, 0.9, 13.7, 2.2e3)]
    w("interpolation of g: largest relative error at 5 test points %.1e" % max(errs))

    # hydrogen 1s spectrum, Z = 1, energies in hartree
    n = np.arange(2, 4001, dtype=float)
    fn = 2.0**8 * n**5 * np.exp((2 * n - 4) * np.log(n - 1) - (2 * n + 4) * np.log(n + 1)) / 3.0
    an = 0.5 * (1 - 1 / n**2)
    N = n[-1]
    ctail = 2.0**8 / (3 * np.exp(4.0)) / (2 * N**2)          # sum_{n>N} f_n, f_n -> 2^8/(3 e^4 n^3)
    # continuum: df/dE = (2^7/3) exp(-(4/k) atan k) / ((1+k^2)^4 ... ) with E = (1+k^2)/2:
    # written per unit E in hartree: df/dE = (2^8/3) e^{-(4/k) atan k} / ((1+k^2)^4 (1 - e^{-2 pi/k}))
    xg, wg = np.polynomial.legendre.leggauss(48)
    edges = np.linspace(np.log(1e-5), np.log(3e4), 241)
    lk = (0.5 * (edges[:-1] + edges[1:])[:, None] + 0.5 * (edges[1:] - edges[:-1])[:, None] * xg[None, :]).ravel()
    wk = (0.5 * (edges[1:] - edges[:-1])[:, None] * wg[None, :]).ravel()
    k = np.exp(lk)
    E = 0.5 * (1 + k**2)
    dfdE = (2.0**8 / 3) * np.exp(-(4 / k) * np.arctan(k)) / ((1 + k**2)**4 * (1 - np.exp(-2 * np.pi / k)))
    wE = wk * k * k                                           # dE = k dk = k^2 d(ln k)
    # the part of the continuum below k = 1e-5 (df/dE is flat there)
    low = (2.0**8 / 3) * np.exp(-4.0) * 0.5 * (1e-5)**2

    def S(power, func=None):
        g_n = 1.0 if func is None else func(an)
        g_c = 1.0 if func is None else func(E)
        g_t = 1.0 if func is None else func(np.array([0.5]))[0]
        return (np.sum(fn * an**power * g_n) + ctail * 0.5**power * g_t
                + np.sum(wE * dfdE * E**power * g_c) + low * 0.5**power * g_t)

    # S(2) converges slowly: beyond k = K the density is (2^7/(3 pi)) k^-7, so the missing parts are
    # Int E^2 df = (2^5/(3 pi))/K and Int E^2 ln E df = (2^5/(3 pi)) (ln(K^2/2) + 2)/K.
    # (T_ex needs no such term: its integrand falls three powers of k faster.)
    K = float(np.exp(edges[-1]))
    tail2 = 2.0**5 / (3 * np.pi) / K
    tail2ln = 2.0**5 / (3 * np.pi) * (np.log(K**2 / 2) + 2) / K
    w("sum rules of the spectrum: S(0) = %.8f (1), S(1) = %.8f (2/3 = 0.66666667), S(2) = %.7f (4/3 = 1.3333333)"
      % (S(0), S(1), S(2) + tail2))
    lnk0 = (S(2, np.log) + tail2ln) / (S(2) + tail2) + np.log(2.0)   # Bethe logarithm, energies in Ry
    w("Bethe logarithm from the same spectrum: ln k0 = %.7f   (2.9841286)" % lnk0)

    spec = importlib.util.spec_from_file_location("thomson_remainder", HERE / "thomson_remainder.py")
    tr = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tr)
    f = tr.make_f()
    W = tr.make_W()
    w("\n   s          T_ex, this script     T_ex, thomson_remainder.py    difference    relative")
    worst = 0.0
    for s in (0.001, 0.01, 0.03, 0.0823, 0.15, 0.3, 0.6, 1.2, 4.0):
        mine = 6 * np.pi**4 / s * S(1, lambda a: dgf(s * a))
        ref = tr.T_exact(s, W, f, npanels=2400)
        worst = max(worst, abs(mine - ref) / abs(ref))
        w("   %-8g %16.7f %24.7f %18.2e %12.1e" % (s, mine, ref, mine - ref, (mine - ref) / abs(ref)))
    w("\nlargest relative difference: %.1e" % worst)
    w("Reading: two formalisms (time-ordered with a closed-form response; Euclidean with an explicit")
    w("spectrum) and two codes give the same function.  What they share is the model itself.")
    (HERE / "thomson_crosscheck_euclid_output.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
