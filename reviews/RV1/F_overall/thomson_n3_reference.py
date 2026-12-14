#!/usr/bin/env python3
"""RV1 area F: reference numbers for the blind check of the reviewer's model (exploratory, D-004).

After the review report the owner queued task N3 in helium/TASKS.md: a blind checker recomputes
the model's function T_ex(s) at s = 0.1, 0.3, 1, 3 and 10, its alpha^7 truncation Phi_7(s), and
the averages of the remainder over hydrogenic 2s, 2p and 3d outer orbitals of charge Z - 1 = 1
for Z = 2, and a script then compares with the reviewers' thomson_*_output.txt files.  Those
files had s = 0.1 and 0.3 but not 1, 3 or 10, and the averages to four decimals through an
interpolation table.  This script prints the reference numbers at exactly those points.

Definitions (thomson_model.py and thomson_remainder.py, same directory):
  energy of the model beyond its order-alpha^6 term, for the outer electron at distance rho (a.u.):
      dE(rho) = (4 Z^4/(3 pi^2 rho)) T_ex(s) alpha^7 m c^2,      s = Z^2 alpha rho;
  alpha^7 truncation (the published three-body logarithm and constant, 80/88 share):
      Phi_7(s) = (4 pi/3) [ln s + ln(k0/2) + 3 C_f/(2 pi)],     ln k0 = 2.984128555765 (1s Bethe
      logarithm, k0 in units of Z^2 Ry), 3 C_f/(2 pi) = (11/10) ln 2 + gamma - 17/15;
  remainder Phi(s) = T_ex(s) - Phi_7(s).  Phi_7 is the SMALL-s form of T_ex (the alpha expansion
  is the expansion in s); at large s the two differ without bound (T_ex -> -(3 pi^2/16)/s).
  Average over an outer orbital with radial function u(rho), Int u^2 d rho = 1:
      dE = (4 Z^4/(3 pi^2)) Int u(rho)^2 T(Z^2 alpha rho)/rho d rho      [alpha^7 m c^2].

Two routes for T_ex(s), as in thomson_crosscheck_euclid.py:
  route 1: thomson_remainder.T_exact (time-ordered perturbation theory, closed-form 1s response);
  route 2: Euclidean photon propagator in coordinate space and an explicit sum over the hydrogen
           spectrum.  The kernel comes from thomson_crosscheck_euclid.kernel(); the rest of that
           script is inside its main(), so the few lines needed are repeated here (the committed
           script and its output are evidence files of claim P-038 and are left unchanged).

Run:  python3 -B thomson_n3_reference.py      (about 4 minutes)
All numbers are estimates within the model; quadrature accuracy is stated in the output.
"""
import importlib.util
import pathlib
import time

import mpmath as mp
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
S_N3 = (0.1, 0.3, 1.0, 3.0, 10.0)


def load(name):
    spec = importlib.util.spec_from_file_location(name, HERE / (name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def euclid_route(kernel):
    """T_ex(s) = (6 pi^4/s) Sum_n f_n a_n [g(s a_n) - g(0)] over the 1s spectrum (Z = 1)."""
    u, tau_sym, ser = kernel()
    mp.mp.dps = 30
    tau_f = sp.lambdify(u, tau_sym, "mpmath")
    ser_f = sp.lambdify(u, ser, "mpmath")
    t0 = mp.mpf(3) / 32 / mp.pi**2

    def dtau(x):
        return (ser_f(x) if x < mp.mpf("0.02") else tau_f(x)) - t0

    def dg(beta):
        beta = mp.mpf(beta)
        pts = sorted(set([mp.mpf(0), beta / 10, beta, 10 * beta, mp.mpf("0.02"), mp.mpf(1), mp.mpf(10),
                          mp.mpf(100), 100 * beta + 1000]))
        val = mp.quad(lambda x: beta / (beta**2 + x**2) * dtau(x), pts)
        last = pts[-1]
        tail = -t0 * (mp.pi / 2 - mp.atan(last / beta)) + mp.quad(
            lambda x: beta / (beta**2 + x**2) * (3 / (8 * mp.pi**2 * x**4)), [last, mp.inf])
        return (val + tail) / mp.pi

    lb = np.linspace(np.log(1e-7), np.log(1e10), 511)
    tab = np.array([float(dg(mp.e**mp.mpf(float(x)))) for x in lb])
    h = lb[1] - lb[0]

    def dgf(beta):
        x = np.log(np.clip(np.asarray(beta, dtype=float), 1e-7, 1e10))
        t = (x - lb[0]) / h
        i = np.clip(np.floor(t).astype(int), 1, len(lb) - 3)
        d = t - i
        return (-d * (d - 1) * (d - 2) / 6 * tab[i - 1] + (d + 1) * (d - 1) * (d - 2) / 2 * tab[i]
                - (d + 1) * d * (d - 2) / 2 * tab[i + 1] + (d + 1) * d * (d - 1) / 6 * tab[i + 2])

    n = np.arange(2, 4001, dtype=float)
    fn = 2.0**8 * n**5 * np.exp((2 * n - 4) * np.log(n - 1) - (2 * n + 4) * np.log(n + 1)) / 3.0
    an = 0.5 * (1 - 1 / n**2)
    ctail = 2.0**8 / (3 * np.exp(4.0)) / (2 * n[-1]**2)
    xg, wg = np.polynomial.legendre.leggauss(48)
    edges = np.linspace(np.log(1e-5), np.log(3e4), 241)
    lk = (0.5 * (edges[:-1] + edges[1:])[:, None] + 0.5 * (edges[1:] - edges[:-1])[:, None] * xg[None, :]).ravel()
    wk = (0.5 * (edges[1:] - edges[:-1])[:, None] * wg[None, :]).ravel()
    k = np.exp(lk)
    E = 0.5 * (1 + k**2)
    dfdE = (2.0**8 / 3) * np.exp(-(4 / k) * np.arctan(k)) / ((1 + k**2)**4 * (1 - np.exp(-2 * np.pi / k)))
    wE = wk * k * k
    low = (2.0**8 / 3) * np.exp(-4.0) * 0.5 * (1e-5)**2

    def S1(func):
        return (np.sum(fn * an * func(an)) + ctail * 0.5 * func(np.array([0.5]))[0]
                + np.sum(wE * dfdE * E * func(E)) + low * 0.5 * func(np.array([0.5]))[0])

    sumrule = S1(lambda a: np.ones_like(a))
    return (lambda s: 6 * np.pi**4 / s * S1(lambda a: dgf(s * a))), sumrule


def main():
    t_start = time.time()
    out = []
    w = out.append
    w("RV1 area F: reference numbers for the blind check N3 (exploratory, D-004)")
    w("Definitions: see the head of thomson_n3_reference.py.  Every number is an estimate within the model.\n")
    tr = load("thomson_remainder")
    ce = load("thomson_crosscheck_euclid")
    f = tr.make_f()
    W = tr.make_W()
    with mp.workdps(25):
        cf = float(tr.tm.C_f())
        const_closed = float(mp.mpf(11) / 10 * mp.log(2) + mp.euler - mp.mpf(17) / 15)
    alpha = tr.ALPHA
    w("constants: alpha = %.13g ;  ln k0 = %.12f ;  ln(k0/2) = %.12f" % (alpha, tr.LNK0, tr.LNK0 - np.log(2.0)))
    w("           3 C_f/(2 pi) = %.12f ;  (11/10) ln 2 + gamma - 17/15 = %.12f" % (3 * cf / (2 * np.pi), const_closed))
    assert abs(3 * cf / (2 * np.pi) - const_closed) < 1e-11

    T2, sumrule = euclid_route(ce.kernel)
    w("route 2: sum rule S(1) of the spectrum = %.8f (2/3 = 0.66666667)" % sumrule)
    assert abs(sumrule - 2.0 / 3) < 1e-7

    w("\n1. T_ex(s) at the points named in task N3, by two routes; Phi_7(s); remainder Phi = T_ex - Phi_7")
    w("   s        T_ex route 1      (2x panels)      T_ex route 2     rel. diff      Phi_7(s)        Phi(s)")
    worst = 0.0
    for s in S_N3:
        a = tr.T_exact(s, W, f, npanels=2400)
        a2 = tr.T_exact(s, W, f, npanels=4800)
        b = T2(s)
        p7 = tr.Phi7(s, cf)
        worst = max(worst, abs(a - b) / abs(a), abs(a - a2) / abs(a))
        w("   %-6g %14.7f %16.7f %16.7f %12.1e %14.7f %14.7f" % (s, a, a2, b, (b - a) / abs(a), p7, a - p7))
    w("   largest relative difference between routes and between panel counts: %.1e" % worst)
    assert worst < 5e-6

    w("\n1b. Large s: T_ex against the far-zone series of farzone_check.py,")
    w("    F3(s) = -(3 pi^2/16)/s + (3 pi/8)/s^2 - (135 pi/32)/s^4   (no 1/s^3 term; the series is asymptotic)")
    w("   s        T_ex route 1     T_ex route 2          F3(s)        (T_ex[route 2] - F3) s^5")
    for s in (10.0, 20.0, 40.0, 80.0, 160.0):
        a = tr.T_exact(s, W, f, npanels=4800)
        b = T2(s)
        f3 = -3 * np.pi**2 / 16 / s + 3 * np.pi / 8 / s**2 - 135 * np.pi / 32 / s**4
        w("   %-6g %14.9f %16.9f %16.9f %18.2f" % (s, a, b, f3, (b - f3) * s**5))
    w("   Reading: a wrong 1/s^4 coefficient would make the last column grow in proportion to s; it")
    w("   flattens instead, so the three terms of F3 are confirmed numerically (the 1/s^4 one to")
    w("   about 1%).  Limits: route 1 carries an error of about 1e-7 absolute at large s, from its")
    w("   oscillating tail, so only route 2 is used in the last column; at s = 160 the difference")
    w("   T_ex - F3 is 1e-9, near the accuracy of route 2, so that entry is rough.")

    w("\n2. Which limit: Phi_7 is the small-s form of T_ex (task N3's text says 'large-s'; it is small s)")
    w("   s          T_ex          Phi_7        Phi = T_ex - Phi_7     Phi/sqrt(s)")
    for s in (1e-5, 1e-4, 1e-3, 1e-2):
        a = tr.T_exact(s, W, f, npanels=2400)
        p7 = tr.Phi7(s, cf)
        w("   %-8g %12.6f %12.6f %14.6f %18.4f" % (s, a, p7, a - p7, (a - p7) / np.sqrt(s)))
    w("   (the difference vanishes as s -> 0, like -27.37 sqrt(s); at s = 10 it is -20.3)")

    w("\n3. Helium, Z = 2: averages over hydrogenic outer orbitals of charge 1 (full screening)")
    w("   dE = (4 Z^4/(3 pi^2)) Int u(rho)^2 X(Z^2 alpha rho)/rho d rho, X = Phi_7, T_ex, Phi   [alpha^7 m c^2]")
    Z = 2
    pref = 4 * Z**4 / (3 * np.pi**2)
    res = {}
    for nrad in (2000, 4000):
        # the nodes of thomson_remainder.radial_average, with T_ex evaluated at every node (no table)
        edges = 90.0 * (np.linspace(0, 1, nrad // 16 + 1))**2
        xm = 0.5 * (edges[:-1] + edges[1:])
        hh = 0.5 * (edges[1:] - edges[:-1])
        r = (xm[:, None] + hh[:, None] * tr.GL_X[None, :]).ravel()
        wr = (hh[:, None] * tr.GL_W[None, :]).ravel()
        Tn = np.array([tr.T_exact(Z**2 * alpha * ri, W, f, npanels=600) for ri in r])
        P7 = tr.Phi7(Z**2 * alpha * r, cf)
        for label, n, l in (("2s", 2, 0), ("2p", 2, 1), ("3d", 3, 2)):
            dens = tr.radial_density(n, l, 1.0)(r)
            norm = np.sum(wr * dens)
            inv = np.sum(wr * dens / r)
            e7 = pref * np.sum(wr * dens * P7 / r)
            eex = pref * np.sum(wr * dens * Tn / r)
            res[(label, nrad)] = (norm, inv, e7, eex, eex - e7)
    w("   orbital   radial nodes    norm        <1/rho>      alpha^7 term     exact (model)    remainder")
    for label in ("2s", "2p", "3d"):
        for nrad in (2000, 4000):
            norm, inv, e7, eex, rem = res[(label, nrad)]
            w("   %-8s %8d %14.10f %12.8f %14.6f %16.6f %14.6f" % (label, nrad, norm, inv, e7, eex, rem))
    conv = max(abs(res[(lab, 2000)][4] - res[(lab, 4000)][4]) for lab in ("2s", "2p", "3d"))
    w("   largest change of a remainder between the two radial meshes: %.1e" % conv)
    w("   thomson_remainder_output.txt (interpolation table, four decimals): remainders -2.8495, -3.0509, -1.8177")
    for lab, ref in (("2s", -2.8495), ("2p", -3.0509), ("3d", -1.8177)):
        assert abs(res[(lab, 4000)][4] - ref) < 2e-4, (lab, res[(lab, 4000)][4])
    w("   in MHz (1 alpha^7 m c^2 = 0.1361544 MHz): remainders %.4f, %.4f, %.4f; exact 3d value %.4f"
      % tuple([res[(lab, 4000)][4] * 0.1361544 for lab in ("2s", "2p", "3d")] + [res[("3d", 4000)][3] * 0.1361544]))
    (HERE / "thomson_n3_reference_output.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))
    print("\nrun time %.0f s (not written to the output file, so that the file is reproducible)" % (time.time() - t_start))


if __name__ == "__main__":
    main()
