#!/usr/bin/env python3
"""RV5, part 4: the retardation function at first order in 1/Z, against the all-order two-photon-exchange
data for 1s2s 3S1 (Z = 10 to 40).  Exploratory (D-013); estimates.

What is mine here: the function.  At first order in 1/Z both electrons are hydrogenic with charge Z, so
  dG(Z) = (1/(2 pi)) Int_0^oo x u(x)^2 Rem(Z alpha x) dx,  u = (1 - x/2) e^{-x/2} - e^{-x}    (2^3S; the e^{-x} is exchange)
  dG(Z) = (1/(24 pi)) Int_0^oo x^3 e^{-x} Rem(Z alpha x) dx                                    (2^3P, any J)
in units of m alpha^2 (Z alpha)^5, with Rem from rv5_spectrum.py (my own spectrum and per-excitation function).
Derivation of the weights: E = (Z/(2 pi)) <4 pi delta^3(r_1) Rem(Z^2 alpha r_2)/r_2> alpha^7 m with the
antisymmetrized product of hydrogenic orbitals; the normalization is checked on Q3 below.

What is NOT mine: the data column y(Z).  It is the all-order two-photon-exchange energy of arXiv:2206.14161v1
(Table 3) minus the terms of the Z alpha expansion through (Z alpha)^4 and minus the (Z alpha)^5 logarithm,
divided by m alpha^2 (Z alpha)^5, as built by the project's tasks H1 and N2b
(helium/derivation/n2b/n2b_group_N_output.txt, read here as a data file).  I did not rebuild that split.
N2's alpha-expansion constant T_N = 0.5424(13) (claim P-047) is also the project's, not checked here.

Run:  python3 reviews/RV5/rv5_ions.py     (about 1 min)
"""
import json
import os
import re
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
from rv5_spectrum import load_grid, ALPHA  # noqa: E402

mp.mp.dps = 25


def gl_nodes(breaks, npts=40):
    x, w = np.polynomial.legendre.leggauss(npts)
    out = []
    for a, b in zip(breaks[:-1], breaks[1:]):
        out += [(mp.mpf(0.5 * (b - a) * xi + 0.5 * (a + b)), mp.mpf(0.5 * (b - a) * wi)) for xi, wi in zip(x, w)]
    return out


NODES = gl_nodes([0, 0.5, 1, 2, 3, 4, 6, 8, 11, 15, 20, 28, 40, 60])


def u_s(x, exchange=True):
    return (1 - x / 2) * mp.exp(-x / 2) - (mp.exp(-x) if exchange else 0)


def dG(Z, Rem, state="S", exchange=True):
    za = Z * ALPHA
    if state == "S":
        return mp.fsum(w * x * u_s(x, exchange)**2 * Rem(za * x) for x, w in NODES) / (2 * mp.pi)
    return mp.fsum(w * x**3 * mp.exp(-x) * Rem(za * x) for x, w in NODES) / (24 * mp.pi)


def read_group_n():
    """The 2^3S_1 group-N block of N2b's output: Z, y, u(y), N2b's dG."""
    txt = open(os.path.join(ROOT, "helium", "derivation", "n2b", "n2b_group_N_output.txt")).read()
    block = txt.split("=== 2^3S_1, group N")[1].split("===")[0]
    rows = []
    for line in block.splitlines():
        m = re.match(r"\s+(\d+)\s+([\d.]+)\s+([+-][\d.]+)\s+\(([\d.]+)\)\s+([+-][\d.]+)", line)
        if m:
            rows.append((int(m.group(1)), float(m.group(3)), float(m.group(4)), float(m.group(5))))
    return rows


def wls(A, y, u):
    W = 1 / u
    coef, *_ = np.linalg.lstsq(A * W[:, None], y * W, rcond=None)
    cov = np.linalg.inv((A * W[:, None]).T @ (A * W[:, None]))
    chi2 = float((((A @ coef - y) / u)**2).sum())
    return coef, np.sqrt(np.diag(cov)), chi2


def main():
    Rem, _, a_half = load_grid()
    out = {}
    # normalization check: with Rem -> 1 the 2^3S weight gives Q3/(2 pi Z^4)... direct term Int x (1-x/2)^2 e^{-x} = 1/2
    q3_direct = mp.fsum(w * x * u_s(x, False)**2 for x, w in NODES)
    q3_full = mp.fsum(w * x * u_s(x, True)**2 for x, w in NODES)
    print(f"weight check: Int x u^2 dx = {mp.nstr(q3_direct, 10)} without exchange (exact 1/2), {mp.nstr(q3_full, 10)} with exchange (exact 1/2 - 8/27 + 1/4 = 49/108 = 0.453704)")
    rows = read_group_n()
    Zs = np.array([r[0] for r in rows], float)
    y = np.array([r[1] for r in rows])
    uy = np.array([r[2] for r in rows])
    mine = np.array([float(dG(int(Z), Rem)) for Z in Zs])
    mine_noex = np.array([float(dG(int(Z), Rem, exchange=False)) for Z in Zs])
    mineP = np.array([float(dG(int(Z), Rem, state="P")) for Z in Zs])
    theirs = np.array([r[3] for r in rows])
    print("\n  Z    y (u)             dG (mine)   dG (N2b)   y - dG(mine)   dG, 2^3P (mine)")
    for i, Z in enumerate(Zs):
        print(f"  {int(Z):2d}  {y[i]:+.4f} ({uy[i]:.4f})   {mine[i]:+.5f}   {theirs[i]:+.4f}    {y[i] - mine[i]:+.4f}        {mineP[i]:+.5f}")
    print(f"  largest difference between my dG and N2b's printed dG: {np.abs(mine - theirs).max():.1e} (N2b prints 4 decimals)")
    x = Zs * float(ALPHA)
    one = np.ones_like(x)
    fits = {}
    for name, A, yy in (("y = b0 + b1 x + b2 x^2 (no function)", np.c_[one, x, x * x], y),
                        ("y = b0 + b1 x (no function)", np.c_[one, x], y),
                        ("y - dG = b0", np.c_[one], y - mine),
                        ("y - dG = b0 + b1 x", np.c_[one, x], y - mine),
                        ("y = b0 + lam dG", np.c_[one, mine], y),
                        ("y = b0 + lam dG (no exchange in the weight)", np.c_[one, mine_noex], y),
                        ("y = b0 + c sqrt(x)   (the half-power law alone)", np.c_[one, np.sqrt(x)], y),
                        ("y = b0 + c sqrt(x) + b1 x", np.c_[one, np.sqrt(x), x], y)):
        c, e, chi2 = wls(A, yy, uy)
        fits[name] = {"coef": [float(v) for v in c], "err": [float(v) for v in e], "chi2": chi2, "dof": len(y) - A.shape[1]}
        print(f"  {name:48s}: " + ", ".join(f"{v:+.4f}({s:.4f})" for v, s in zip(c, e)) + f"   chi2 = {chi2:.2f}/{len(y) - A.shape[1]}")
    # the half-power coefficient the lead predicts for this function: dG -> c_half sqrt(Z alpha) as Z alpha -> 0
    c_half = a_half / (2 * mp.pi) * mp.fsum(w * x**mp.mpf(1.5) * u_s(x)**2 for x, w in NODES)
    print(f"\n  the lead's leading term at small Z alpha: dG -> {mp.nstr(c_half, 6)} sqrt(Z alpha); at Z = 10..40 the full dG is "
          f"{mine[0] / float(c_half * mp.sqrt(Zs[0] * ALPHA)):.3f} .. {mine[-1] / float(c_half * mp.sqrt(Zs[-1] * ALPHA)):.3f} of it")
    print("  T_N (N2, claim P-047; not checked by this review): 0.5424 +- 0.0013")
    out.update({"Z": Zs.tolist(), "y": y.tolist(), "u": uy.tolist(), "dG_mine": mine.tolist(), "dG_noexchange": mine_noex.tolist(),
                "dG_P_mine": mineP.tolist(), "dG_N2b_printed": theirs.tolist(), "fits": fits, "c_half": float(c_half)})
    # helium itself in this first-order form, for scale only
    json.dump(out, open(os.path.join(HERE, "rv5_ions.json"), "w"), indent=1)


def degree_scan():
    """Does the function account for the dependence of the extrapolated constant on the polynomial degree?

    Total of the three groups for 2^3S_1 (R2's G_nlog; data column from N2b's output file, as above) fitted with
    polynomials of degree 1..6 in x = Z alpha, with and without my dG subtracted.  T is the published
    alpha-expansion constant in R2's convention (2.7780 for 2^3S_1, printed in n2b_subtract_output.txt).
    """
    Rem, _, _ = load_grid()
    txt = open(os.path.join(ROOT, "helium", "derivation", "n2b", "n2b_group_N_output.txt")).read()
    block = txt.split("=== 2^3S_1, total of the three groups")[1].split("===")[0]
    rows = []
    for line in block.splitlines():
        m = re.match(r"\s+(\d+)\s+([\d.]+)\s+([+-][\d.]+)\s+\(([\d.]+)\)\s+([+-][\d.]+)", line)
        if m:
            rows.append((int(m.group(1)), float(m.group(3)), float(m.group(4))))
    Zs = np.array([r[0] for r in rows], float)
    y = np.array([r[1] for r in rows])
    uy = np.array([r[2] for r in rows])
    d = np.array([float(dG(int(Z), Rem)) for Z in Zs])
    x = Zs * float(ALPHA)
    T = 2.7780
    print("\nDegree scan, 2^3S_1 total (constant minus the alpha-expansion value T = 2.7780; uncertainty of the fit in brackets):")
    print("  degree   without the function     with my dG subtracted    intercept of a fit to dG alone")
    res = []
    for deg in range(1, 7):
        A = np.vander(x, deg + 1, increasing=True)
        c0, e0, chi0 = wls(A, y, uy)
        c1, e1, chi1 = wls(A, y - d, uy)
        cd, ed, _ = wls(A, d, uy)
        res.append({"degree": deg, "D_without": c0[0] - T, "err": e0[0], "chi2_without": chi0, "D_with": c1[0] - T, "chi2_with": chi1, "bias_of_dG": cd[0]})
        print(f"    {deg}      {c0[0] - T:+.3f} ({e0[0]:.3f}) chi2 {chi0:7.2f}    {c1[0] - T:+.3f} ({e1[0]:.3f}) chi2 {chi1:7.2f}       {cd[0]:+.3f}")
    rec = json.load(open(os.path.join(HERE, "rv5_ions.json")))
    rec["degree_scan_2^3S_total"] = res
    json.dump(rec, open(os.path.join(HERE, "rv5_ions.json"), "w"), indent=1)


def implied_tn():
    """A check of N2's T_N that does not use N2: the published total constant minus the radiative groups' own intercept.

    y_R(Z) = y_TOT(Z) - y_N(Z) is the remainder of the two radiative groups (screened self-energy and vacuum
    polarization; no two-photon exchange, so no retardation function in the lead's picture).  If a polynomial
    describes it, its intercept is T - T_N, with T = 2.7780 the published constant of the total.
    Uncertainties: u_R^2 = u_TOT^2 - u_N^2 (the groups' errors taken as independent; an estimate).
    """
    txt = open(os.path.join(ROOT, "helium", "derivation", "n2b", "n2b_group_N_output.txt")).read()

    def block(title):
        rows = []
        for line in txt.split(title)[1].split("===")[0].splitlines():
            m = re.match(r"\s+(\d+)\s+([\d.]+)\s+([+-][\d.]+)\s+\(([\d.]+)\)\s+([+-][\d.]+)", line)
            if m:
                rows.append((int(m.group(1)), float(m.group(3)), float(m.group(4))))
        return np.array(rows)
    n_ = block("=== 2^3S_1, group N")
    t_ = block("=== 2^3S_1, total of the three groups")
    x = n_[:, 0] * float(ALPHA)
    yR = t_[:, 1] - n_[:, 1]
    uR = np.sqrt(np.maximum(t_[:, 2]**2 - n_[:, 2]**2, 1e-10))
    T = 2.7780
    print("\nImplied T_N(2^3S) = T - (intercept of the radiative groups' remainder), T = 2.7780 published; N2's direct value 0.5424(13);")
    print("  the polynomial intercept of the group-N data themselves is 0.307(7) (quadratic)")
    print("  degree   intercept of y_R     implied T_N        chi2/dof")
    res = []
    for deg in range(1, 5):
        A = np.vander(x, deg + 1, increasing=True)
        c, e, chi = wls(A, yR, uR)
        res.append({"degree": deg, "intercept_R": c[0], "err": e[0], "implied_TN": T - c[0], "chi2": chi})
        print(f"    {deg}      {c[0]:.4f} ({e[0]:.4f})    {T - c[0]:+.4f} ({e[0]:.4f})    {chi:.2f}/{len(x) - deg - 1}")
    rec = json.load(open(os.path.join(HERE, "rv5_ions.json")))
    rec["implied_TN_2^3S"] = res
    json.dump(rec, open(os.path.join(HERE, "rv5_ions.json"), "w"), indent=1)


def model_alpha7_constant():
    """The model's own alpha^7 term at first order in 1/Z, against N2's T_N (a check of T_N that uses no N2 code).

    Per excitation the alpha^7 term is (22/15) f w^2 [ln 2x + gamma - 193/165]; summed over the 1s spectrum,
    (88/45)[ln s + gamma - 193/165 + ln k0], s = (Z alpha) x, x = Z r_2.  With the hydrogenic 1s2s 3S weight this is,
    in units m alpha^2 (Z alpha)^5,
        (88/(90 pi)) { [ln(Z alpha) + gamma - 193/165 + ln k0] W0 + W1 },  W0 = Int x u^2 dx,  W1 = Int x u^2 ln x dx.
    The ln(Z alpha) part is the logarithm; the rest is the constant.  It is the three-body term of E_exch plus the
    cross part of E_L in the long-range form, with fully overlapping orbitals.  N2's T_N is the published formulas
    evaluated at the same order (all operators of E_exch, and the true cross part).
    """
    lnk0 = mp.mpf("2.984128555765498")
    br = [0, 1, 4, 10, 30, mp.inf]
    W0 = mp.quad(lambda x: x * u_s(x)**2, br)
    W1 = mp.quad(lambda x: x * u_s(x)**2 * mp.log(x), br)
    pref = mp.mpf(88) / (90 * mp.pi)
    const = pref * (W0 * (mp.euler - mp.mpf(193) / 165 + lnk0) + W1)
    logc = -pref * W0 / 2
    print("\nThe model's own alpha^7 term at 1/Z^1 for 2^3S (units m alpha^2 (Z alpha)^5):")
    print(f"  W0 = {mp.nstr(W0, 12)} (exact 49/108), W1 = {mp.nstr(W1, 12)}")
    print(f"  constant {mp.nstr(const, 8)}   against N2's T_N = 0.5424(13) and the data's 0.5417(2): difference {mp.nstr(const - mp.mpf('0.5424'), 3)} ({mp.nstr((const / mp.mpf('0.5424') - 1) * 100, 2)}%)")
    print(f"  coefficient of ln (Z alpha)^-2: {mp.nstr(logc, 8)}   against the group's -0.0708894 (N2b, from H2): difference {mp.nstr(logc + mp.mpf('0.0708894205'), 3)}")
    print("  (the differences are what the two-body operators of E_exch and the overlap of the orbitals add; not separated here)")
    rec = json.load(open(os.path.join(HERE, "rv5_ions.json")))
    rec["model_alpha7_constant_2^3S"] = {"constant": mp.nstr(const, 12), "log_coefficient": mp.nstr(logc, 12), "W1": mp.nstr(W1, 15)}
    json.dump(rec, open(os.path.join(HERE, "rv5_ions.json"), "w"), indent=1)


def singlet_prediction():
    """The same function with the singlet weight: a prediction for the (1s2s)_0 column of the all-order table.

    YPP22a Table 3 (helium/allorder-crosscheck/data/YPP22a_table3_two_photon_exchange.csv) also lists 2^1S_0.  The
    project has not analysed it (the alpha^7 constant of a singlet is not published).  If the lead is right, the
    part of that column beyond alpha^7 contains this function; the weight is u = (1 - x/2) e^{-x/2} + e^{-x}.
    """
    Rem, _, _ = load_grid()
    print("\nPrediction, not a test: the remainder for 2^1S_0 at 1/Z^1 (units m alpha^2 (Z alpha)^5), next to 2^3S_1")
    print("   Z    2^1S_0      2^3S_1")
    rows = []
    for Z in (2, 10, 20, 30, 40):
        za = Z * ALPHA
        ds = mp.fsum(w * x * ((1 - x / 2) * mp.exp(-x / 2) + mp.exp(-x))**2 * Rem(za * x) for x, w in NODES) / (2 * mp.pi)
        dt = dG(Z, Rem)
        rows.append({"Z": Z, "singlet": mp.nstr(ds, 8), "triplet": mp.nstr(dt, 8)})
        print(f"  {Z:3d}   {mp.nstr(ds, 6):>9}   {mp.nstr(dt, 6):>9}")
    W0 = mp.quad(lambda x: x * ((1 - x / 2) * mp.exp(-x / 2) + mp.exp(-x))**2, [0, 1, 4, 10, 30, mp.inf])
    print(f"  singlet weight Int x u^2 dx = {mp.nstr(W0, 10)} (exact 1/2 + 8/27 + 1/4 = 113/108 = 1.046296)")
    rec = json.load(open(os.path.join(HERE, "rv5_ions.json")))
    rec["singlet_prediction"] = rows
    json.dump(rec, open(os.path.join(HERE, "rv5_ions.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
    degree_scan()
    implied_tn()
    model_alpha7_constant()
    singlet_prediction()
