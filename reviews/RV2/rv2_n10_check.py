#!/usr/bin/env python3
"""RV2 item 2, extra check (estimates): the complete potential against PUBLISHED NUMBERS, n = 10.

The six limits of rv2_kernel_exact.py test the potential at the two ends.  This script tests the
function in between, against numbers printed in the literature for helium Rydberg states.

Source: Drake and Yan, Phys. Rev. A 46, 2378 (1992), doi:10.1103/PhysRevA.46.2378; open copy in
the University of Windsor repository (scholar.uwindsor.ca, as listed by OpenAlex), read from the
page images.
  eq. (120):  Delta V_ret = (alpha^2/Z^2) <x^-4>_nL - (7 alpha^3/(6 pi)) <x^-3>_nL,
              "the short-range form of the asymptotic expansion for the retardation terms";
  Table XXIII, column "Delta V''_ret" (footnote a: Au and Mesa): the retardation correction that
              remains beyond that short-range form, for the spin-averaged transition frequencies
              among the n = 10 states of helium, in MHz:
                  D-F -0.002397   F-G -0.001223   G-H -0.000714
                  H-I -0.000453   I-K -0.000304   K-L -0.000213

Second source: Drake, J. Phys. B 22, L651 (1989), doi:10.1088/0953-4075/22/23/001; open copy in
the same repository.  Its eq. (6) is the same short-range form, "+ O[alpha^4 (a0/x)^2]"; the text
after its Table 4 gives, in kHz,
  - the two terms of eq. (6) for the transitions: G-H -41.49, F-G -184.1;
  - "the fully retarded values calculated by Babb and Spruch (1988)" (doi:10.1103/PhysRevA.38.13):
    "For the G-H transition, they obtain 20.486 - 62.686 = -42.20 kHz", i.e. the whole retardation
    potential is +62.686 kHz for 10G and +20.486 kHz for 10H;
  - their difference from eq. (6): -0.71 kHz.

In the notation of rv2_kernel_exact.py the potential is
    V = alpha^5 (Z^4/(pi x)) [pi/s^3 - (7/6)/s^2 + (pi/3)/s + (4/(3 pi)) T_c(s)] hartree, s = Z^2 alpha x.
Its first two terms are exactly eq. (120).  The rest,
    V'' = Z^2 alpha^4/(3 x^2) + alpha^5 (4 Z^4/(3 pi^2 x)) T_c(Z^2 alpha x),
is the alpha^6 term plus everything beyond alpha^6: the quantity RV2 uses for 3d (there the
alpha^6 term is already in the published theory, so only the second piece is added).

Here: <V''> for hydrogenic n = 10, L = 2 ... 8 orbitals of charge 1, and the six differences.
T_c is taken from the grid of rv2_complete_potential.json (real-frequency quadrature) with a
6-point polynomial interpolation in ln s; the interpolant is tested off the grid points against
the second route (imaginary frequency) of rv2_complete_potential.py.

Every number is an ESTIMATE.  Not tested here: anything about n = 2 or about distances below
about 20 a.u. (the n = 10 orbitals with L >= 2 live at s = 1 to 8).  Exploratory (D-008).

Run:  python3 reviews/RV2/rv2_n10_check.py     (about 2 minutes)
"""
import importlib.util
import json
import pathlib

import numpy as np
import sympy as sp
from sympy.physics.hydrogen import R_nl

HERE = pathlib.Path(__file__).resolve().parent
ALPHA = 1 / 137.035999084
HARTREE_MHZ = 6579683920.502          # 2 R_infinity c
Z = 2
N = 10
LETTER = {2: "D", 3: "F", 4: "G", 5: "H", 6: "I", 7: "K", 8: "L"}
# Drake and Yan 1992, Table XXIII, column Delta V''_ret, MHz (transition L -> L+1 named by its two letters)
PUBLISHED = {(2, 3): -0.002397, (3, 4): -0.001223, (4, 5): -0.000714, (5, 6): -0.000453, (6, 7): -0.000304, (7, 8): -0.000213}
# same table: experiment minus theory (theory includes Delta V''_ret), MHz, with the uncertainty of the difference
DIFFERENCE_1992 = {(2, 3): (0.001, 0.035), (3, 4): (-0.0143, 0.0023), (4, 5): (-0.00228, 0.00049), (5, 6): (-0.00082, 0.00023),
                   (6, 7): (-0.00052, 0.00020), (7, 8): (-0.00099, 0.00052)}

# Drake 1989 (J. Phys. B 22, L651), text after Table 4, kHz
BABB_SPRUCH_LEVELS = {4: 62.686, 5: 20.486}          # whole retardation potential, 10G and 10H
DRAKE_EQ6 = {(4, 5): -41.49, (3, 4): -184.1}         # the two short-range terms, G-H and F-G
RYDBERG_M_MHZ = 3289391007.0                         # reduced-mass Rydberg used by Drake 1989 (Table 2, footnote)

CP = json.load(open(HERE / "rv2_complete_potential.json"))
SG = np.array(CP["s_grid"])
TC = np.array(CP["T_complete_grid"])
LG = np.log(SG)
H = LG[1] - LG[0]
assert np.allclose(np.diff(LG), H)
out = []


def w(line=""):
    out.append(line)
    print(line, flush=True)


def T_c(s, npt=6):
    """T_c(s) by npt-point Lagrange interpolation in ln s on the (uniform in ln s) grid"""
    x = (np.log(np.atleast_1d(np.asarray(s, dtype=float))) - LG[0]) / H
    i0 = np.clip(np.floor(x).astype(int) - (npt // 2 - 1), 0, len(LG) - npt)
    o = np.zeros_like(x)
    for j in range(npt):
        wj = np.ones_like(x)
        for m in range(npt):
            if m != j:
                wj *= (x - (i0 + m)) / (j - m)
        o += wj * TC[i0 + j]
    return o


X64, W64 = np.polynomial.legendre.leggauss(64)


def quad_nodes(rmin, rmax, nsub=240):
    edges = np.exp(np.linspace(np.log(rmin), np.log(rmax), nsub + 1))
    xm, hh = 0.5 * (edges[:-1] + edges[1:]), 0.5 * (edges[1:] - edges[:-1])
    return (xm[:, None] + hh[:, None] * X64[None, :]).ravel(), (hh[:, None] * W64[None, :]).ravel()


def density(n, l):
    r = sp.symbols("r", positive=True)
    return sp.lambdify(r, sp.expand(R_nl(n, l, r, 1) ** 2 * r**2), "mpmath")


def main():
    w("RV2 extra check: the complete potential against published n = 10 helium numbers (estimates)")
    w("  source: Drake and Yan, Phys. Rev. A 46, 2378 (1992), eq. (120) and Table XXIII (column Delta V''_ret, from Au and Mesa)")
    w()
    w("0. Interpolation of the T_c grid, tested off the grid points against the imaginary-frequency route")
    spec = importlib.util.spec_from_file_location("rv2cp", HERE / "rv2_complete_potential.py")
    cp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cp)
    worst = 0.0
    for s in (0.37, 1.3, 3.3, 4.7, 9.1, 23.0, 47.0):
        ref = float(cp.T_c_imag(s))
        d6, d4, d1 = T_c(s)[0] - ref, T_c(s, 4)[0] - ref, float(np.interp(np.log(s), LG, TC)) - ref
        worst = max(worst, abs(d6))
        w(f"   s = {s:6.2f}: T_c = {ref:+.10f} (imaginary route); grid, 6-point {d6:+.1e}, 4-point {d4:+.1e}, linear {d1:+.1e}")
    assert worst < 5e-7
    w(f"   worst 6-point difference {worst:.1e}: that is the real-frequency quadrature, not the interpolation (4- and 6-point agree).")
    w("   The linear interpolation used by rv2_complete_potential.py and rv2_predictions.py is off by up to 2e-4 in T, with one sign.")
    w("   Its effect on the orbital averages quoted there (complete potential, everything beyond alpha^6, alpha^7 m):")
    r0, w0 = quad_nodes(SG[0] / (Z**2 * ALPHA) * 1.0001, 400.0)
    s0 = Z**2 * ALPHA * r0
    pref = 4 * Z**4 / (3 * np.pi**2)
    bias = {}
    for name, d0 in (("3d", 8.0 / 98415.0 * r0**6 * np.exp(-2 * r0 / 3)), ("2p", r0**4 * np.exp(-r0) / 24.0),
                     ("2s", r0**2 * (1 - r0 / 2) ** 2 * np.exp(-r0) / 2.0)):
        lin = pref * float(np.sum(w0 * d0 * np.interp(np.log(s0), LG, TC) / r0))
        p6 = pref * float(np.sum(w0 * d0 * T_c(s0) / r0))
        bias[name] = (lin, p6)
        w(f"      {name}: linear {lin:.5f}, 6-point {p6:.5f}, difference {lin - p6:+.1e}")
        assert abs(lin - p6) < 1e-4
    w("   All below 1e-4: inside the 2e-4 accuracy stated for those numbers.  The 3d value to five digits is the 6-point one.")

    w()
    w("1. Hydrogenic n = 10 orbitals of charge 1 around a Z = 2 core: <V''> by parts, kHz")
    w("   a5 = -(7 alpha^3/(6 pi)) <x^-3> (in eq. (120), NOT part of V''); a6 = (Z^2 alpha^4/3) <x^-2>;")
    w("   beyond = alpha^5 (4 Z^4/(3 pi^2)) <T_c(Z^2 alpha x)/x>;  V'' = a6 + beyond;  far = (11/(4 pi)) alpha alpha_d <x^-5>")
    w(f"   {'state':>5s} {'<x>':>7s} {'s at <x>':>8s} {'a5':>10s} {'a6':>10s} {'beyond a6':>10s} {'V_ret double prime':>18s} {'far-zone form':>13s}")
    kHz = HARTREE_MHZ * 1e3
    rr, ww = quad_nodes(1e-3, 60.0 / (Z**2 * ALPHA) * 0.999)
    res = {}
    for L in range(2, 9):
        dens = density(N, L)
        d = np.array([float(dens(float(r))) for r in rr])
        norm = float(np.sum(ww * d))
        assert abs(norm - 1) < 1e-10, (L, norm)
        m2, m3, m4, m5 = (float(np.sum(ww * d / rr**k)) for k in (2, 3, 4, 5))
        e2 = 1 / (N**3 * (L + 0.5))
        e3 = 1 / (N**3 * L * (L + 0.5) * (L + 1))
        e4 = (3 * N**2 - L * (L + 1)) / (2 * N**5 * (L - 0.5) * L * (L + 0.5) * (L + 1) * (L + 1.5))
        assert abs(m2 / e2 - 1) < 1e-10 and abs(m3 / e3 - 1) < 1e-10 and abs(m4 / e4 - 1) < 1e-10, (L, m2 / e2, m3 / e3, m4 / e4)
        xmean = float(np.sum(ww * d * rr))
        a5 = -(7 * ALPHA**3 / (6 * np.pi)) * e3 * kHz
        a6 = (Z**2 * ALPHA**4 / 3) * e2 * kHz
        bey = ALPHA**5 * (4 * Z**4 / (3 * np.pi**2)) * float(np.sum(ww * d * T_c(Z**2 * ALPHA * rr) / rr)) * kHz
        bey4 = ALPHA**5 * (4 * Z**4 / (3 * np.pi**2)) * float(np.sum(ww * d * T_c(Z**2 * ALPHA * rr, 4) / rr)) * kHz
        assert abs(bey - bey4) < 1e-6
        win = (rr >= 3.0) & (rr < 15.0)       # the distances that carry 93% of the 3d value (REPORT section 2.5)
        bey_win = ALPHA**5 * (4 * Z**4 / (3 * np.pi**2)) * float(np.sum((ww * d * T_c(Z**2 * ALPHA * rr) / rr)[win])) * kHz
        wt_win = float(np.sum((ww * d)[win]))
        far = (11 / (4 * np.pi)) * ALPHA * (9 / (2 * Z**4)) * m5 * kHz
        a4 = (ALPHA**2 / Z**2) * e4 * kHz
        res[L] = dict(a4=a4, a5=a5, a6=a6, beyond=bey, vpp=a6 + bey, far=far, xmean=xmean, total=a4 + a5 + a6 + bey,
                      beyond_from_3_to_15_au=bey_win, weight_3_to_15_au=wt_win)
        w(f"   {str(N) + LETTER[L]:>5s} {xmean:7.1f} {Z**2*ALPHA*xmean:8.2f} {a5:10.4f} {a6:10.4f} {bey:10.4f} {a6 + bey:18.4f} {far:13.4f}")
    w("   (radial quadrature: norm and <x^-2>, <x^-3>, <x^-4> agree with the closed forms to 1e-10)")

    w()
    w("2. Transition frequencies nu(L -> L+1) = E(L+1) - E(L): the retardation correction beyond eq. (120), kHz")
    w("   'from 3-15 a.u.': the part of 'beyond a6' that comes from rho = 3 ... 15 a.u. (s = 0.09 ... 0.44), where 3d sits")
    w(f"   {'':>5s} {'published':>10s} {'this work':>10s} {'diff (Hz)':>10s} | {'a6 alone':>9s} {'beyond a6':>10s} {'from 3-15 a.u.':>14s} | {'eq.(120) a5 part':>16s} | {'1992 exp - theory':>18s}")
    worst_hz = 0.0
    rows = {}
    for (L1, L2), pub in PUBLISHED.items():
        mine = res[L2]["vpp"] - res[L1]["vpp"]
        a6 = res[L2]["a6"] - res[L1]["a6"]
        bey = res[L2]["beyond"] - res[L1]["beyond"]
        a5 = res[L2]["a5"] - res[L1]["a5"]
        bwin = res[L2]["beyond_from_3_to_15_au"] - res[L1]["beyond_from_3_to_15_au"]
        dif = (mine - pub * 1e3) * 1e3
        worst_hz = max(worst_hz, abs(dif))
        dv, du = DIFFERENCE_1992[(L1, L2)]
        rows[LETTER[L1] + "-" + LETTER[L2]] = dict(published_kHz=pub * 1e3, this_work_kHz=mine, alpha6_kHz=a6, beyond_alpha6_kHz=bey,
                                                   beyond_alpha6_from_3_to_15_au_kHz=bwin,
                                                   alpha5_kHz=a5, exp_minus_theory_1992_kHz=[dv * 1e3, du * 1e3])
        w(f"   {LETTER[L1] + '-' + LETTER[L2]:>5s} {pub*1e3:10.3f} {mine:10.4f} {dif:10.2f} | {a6:9.4f} {bey:10.4f} {bwin:8.4f} ({100*bwin/bey:3.0f}%) | {a5:16.3f} | {dv*1e3:+9.2f} +- {du*1e3:.2f}")
    w(f"   worst difference from the published column: {worst_hz:.2f} Hz (the column is printed to 1 Hz)")
    assert worst_hz < 1.0, worst_hz
    w("   So the potential as transcribed from arXiv:1007.1440v1 and reduced in rv2_kernel_exact.py reproduces the")
    w("   published Au-Mesa values; the terms beyond alpha^6 cancel 16% to 45% of the alpha^6 term in them.")
    w("   This is a test of the FUNCTION, independent of the six limits.  The n = 10 orbitals have about 1% of their weight")
    w("   at rho = 3 ... 15 a.u., but the potential is so much stronger there that this window alone gives")
    w("   " + ", ".join(f"{1e3*rows[k]['beyond_alpha6_from_3_to_15_au_kHz']:+.0f} Hz ({k})" for k in ("D-F", "F-G", "G-H"))
      + " of the 'beyond alpha^6' part (above 100% of the net value where the outer region enters with the other sign).")
    w("   Each value is matched to better than 0.5 Hz, so the published numbers test T_c where 3d sits, to about 1e-3.")
    w("   Level by level, the share of 'beyond a6' from 3-15 a.u.: " + ", ".join(
        f"{N}{LETTER[L]} {100*res[L]['beyond_from_3_to_15_au']/res[L]['beyond']:.0f}%" for L in range(2, 9)))
    w()
    w("2b. The whole potential for 10G and 10H against Babb and Spruch's fully retarded values (as quoted by Drake 1989), kHz")
    w("    a4 = (alpha^2/Z^2) <x^-4>;  whole = a4 + a5 + a6 + beyond.  Two unit conventions: 2 R_infinity c, and the")
    w("    reduced-mass Rydberg 2 R_M that Drake 1989 uses (smaller by 1.37e-4); the source does not say which applies.")
    rm = 2 * RYDBERG_M_MHZ / HARTREE_MHZ
    bs = {}
    for L, pub in BABB_SPRUCH_LEVELS.items():
        t = res[L]["total"]
        bs[str(N) + LETTER[L]] = dict(published_kHz=pub, this_work_kHz=t, this_work_reduced_mass_kHz=t * rm)
        w(f"    {str(N) + LETTER[L]:>4s}: a4 {res[L]['a4']:9.4f}  a5 {res[L]['a5']:9.4f}  a6 {res[L]['a6']:8.4f}  beyond {res[L]['beyond']:8.4f}"
          f"  whole {t:8.4f} ({t*rm:8.4f} with R_M)   published {pub:.3f}   difference {(t - pub)*1e3:+.1f} Hz ({(t*rm - pub)*1e3:+.1f} Hz)")
        assert abs(t - pub) < 1e-3, (L, t, pub)
    w("    With 2 R_infinity c the whole potential agrees with both published values to the last printed digit (1 Hz, 1.5e-5).")
    gh = res[5]["total"] - res[4]["total"]
    w(f"    G-H, whole: {gh:.4f} ({gh*rm:.4f})   published 20.486 - 62.686 = -42.20")
    for (L1, L2), pub in DRAKE_EQ6.items():
        two = (res[L2]["a4"] + res[L2]["a5"]) - (res[L1]["a4"] + res[L1]["a5"])
        w(f"    {LETTER[L1]}-{LETTER[L2]}, the two terms of eq. (6): {two:.3f} ({two*rm:.3f})   published {pub}")
        assert abs(two - pub) < (0.05 if abs(pub) > 100 else 0.006)

    w()
    w("3. For the record (Table XXIII, as printed in 1992): experiment minus theory was larger than the whole")
    w("   Delta V''_ret for F-G, G-H, H-I, I-K and K-L (last column above), and of the same sign as Delta V''_ret.")
    w("   Drake 1989 already says of G-H that the -0.71 kHz 'cannot account for the discrepancy' of 5 +- 2 kHz then seen, and")
    w("   that what experiment had verified 'to +-10% or better' were 'the leading terms' (eq. (6)), not this residual.")
    w("   Later abstracts (doi:10.1103/PhysRevLett.75.3249, doi:10.1103/PhysRevA.52.165, doi:10.1103/PhysRevA.55.967)")
    w("   report a remaining F-G disagreement.  RV2 did not read those papers; how that ended is a question for N5.")

    json.dump({"source": "Drake and Yan, Phys. Rev. A 46, 2378 (1992), Table XXIII and eq. (120); Drake, J. Phys. B 22, L651 (1989), text after Table 4", "levels_kHz": {str(N) + LETTER[L]: v for L, v in res.items()},
               "transitions": rows, "babb_spruch_levels": bs, "worst_difference_Hz": worst_hz, "interpolation_worst": worst,
               "orbital_average_linear_vs_6point_alpha7m": {k: list(v) for k, v in bias.items()}},
              open(HERE / "rv2_n10_check.json", "w"), indent=1, sort_keys=True)
    (HERE / "rv2_n10_check_output.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
