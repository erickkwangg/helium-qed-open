#!/usr/bin/env python3
"""N1, part 5 (estimates): the 3D levels, 3^3D_1 and 3^1D_2, and their comparison with the 3D data.

Exploratory (D-007).  Uses the grid n1_tgrid.json (T(s) beyond alpha^6, by class; same code path as part 2).

A. Hydrogenic 3d (charge 1, Z = 2 core), by class: the complete potential (= AFS), RV1's mechanism T, and the
   Coulomb-transverse exchange CT = total - T.  Everything beyond alpha^6, the alpha^7 term of each class, and the
   remainder beyond alpha^7.  E = (4 Z^4/(3 pi^2)) Int u^2 F(Z^2 alpha rho)/rho drho  [alpha^7 m]  (RV1/RV2's
   normalisation, as in n1_averages.py).  alpha^7 terms by class, in T units (U = (4/(3 pi)) T; part 1 section H):
       total  (22 pi/15)[ln s + ln(k0/2) + ln 2 + gamma - 193/165]
       T      (4 pi/3) [ln s + ln(k0/2) + (11/10) ln 2 + gamma - 17/15]
       CT     (2 pi/15)[ln s + ln(k0/2) + gamma - 23/15]
B. Real 3D states, sized.  In the delta^3(r1) form the weight of a 1s nd state is |Psi(0, r2)|^2; the exchange
   term carries phi_nd(0) = 0, so it vanishes exactly, and 3^3D and 3^1D differ only through their nd radial
   functions.  So the correction to the hydrogenic number is the change of the 3d radial function, measured here by
   its quantum defect.  Model orbitals from a finite-difference radial solver (uniform grid, inverse iteration) in
       M0  V = -1/r                                      (finite-difference reference: the method error cancels)
       M1  V = -1/r - (1/r + 2) e^(-4r)                  (Hartree field of the frozen He+ 1s core: penetration)
       M2  M1 - (alpha_d/(2 r^4)) (1 - e^(-(r/r_c)^6))   (adds the core's dipole polarisation, alpha_d = 9/32)
       M3  M1 - 2 (alpha_d/(2 r^4)) (...)                (twice that, to bracket)
   r_c = 1 a.u.  Each model's quantum defect delta = 3 - 1/sqrt(-2E) is printed; the averages are reported as
   differences from M0 (the same grid), i.e. as corrections to the hydrogenic value of section A.
C. The comparison with the 3D data, with the inputs as printed in reviews/RV2/REPORT.md sections 1.6 and 1.7
   (theory - experiment for E_I(3D) in MHz, sigma = experiment (+) theory).  Not re-derived here and not yet
   blind re-transcribed (RV2 4.5 proposes that).  The potential lowers the level, so it adds -E to E_I(3D).

Run:  python3 helium/derivation/n1/n1_3d.py     (about one minute)
"""
import json
import os
import sys
import time

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


mp.mp.dps = 25
ALPHA = 1 / mp.mpf("137.035999084")
Z = 2
LNK0 = mp.mpf("2.984128555765498")
MHZ = mp.mpf("0.13615439946660043")   # 1 alpha^7 m in MHz (N3's value, CODATA 2018; as n1_averages.py)
A_C = -848 * mp.sqrt(2) * mp.pi**mp.mpf(1.5) / 231

grid = json.load(open(os.path.join(HERE, "n1_tgrid.json")))["grid"]
LS = [mp.log(mp.mpf(r["s"])) for r in grid]
H = LS[1] - LS[0]


def phi7(cls, s):
    L = mp.log(s) + LNK0 - mp.log(2)
    if cls == "total":
        return 22 * mp.pi / 15 * (L + mp.log(2) + mp.euler - mp.mpf(193) / 165)
    if cls == "T":
        return 4 * mp.pi / 3 * (L + mp.mpf(11) / 10 * mp.log(2) + mp.euler - mp.mpf(17) / 15)
    if cls == "CT":
        return 2 * mp.pi / 15 * (L + mp.euler - mp.mpf(23) / 15)
    raise ValueError(cls)


KEY = {"total": "T_total", "T": "T_RV1_mechanism", "CT": "T_CT"}
REM = {c: [mp.mpf(r[KEY[c]]) - phi7(c, mp.mpf(r["s"])) for r in grid] for c in KEY}


def rem(cls, s, npts=6):
    """T_cls(s) - Phi7_cls(s): 6-point Lagrange in ln s on the grid; sqrt(s) below it, 1/s law above it."""
    x = mp.log(s)
    vals = REM[cls]
    if x < LS[0]:
        return vals[0] * mp.sqrt(s / mp.mpf(grid[0]["s"]))
    if x > LS[-1]:
        Tl = mp.mpf(grid[-1][KEY[cls]])
        return Tl * mp.mpf(grid[-1]["s"]) / s - phi7(cls, s)
    j = int((x - LS[0]) / H)
    lo = min(max(j - npts // 2 + 1, 0), len(LS) - npts)
    idx = range(lo, lo + npts)
    tot = 0
    for i in idx:
        w = mp.mpf(1)
        for k in idx:
            if k != i:
                w *= (x - LS[k]) / (LS[i] - LS[k])
        tot += w * vals[i]
    return tot


def T(cls, s, npts=6):
    return rem(cls, s, npts) + phi7(cls, s)


PREF = 4 * Z**4 / (3 * mp.pi**2)
U3D = lambda r: (mp.mpf(4) / (81 * mp.sqrt(30)))**2 * r**6 * mp.exp(-2 * r / 3)
SEG = [0, 1, 3, 6, 10, 15, 25, 40, 80, 200, mp.inf]


def hyd_avg(F):
    return PREF * mp.quad(lambda r: U3D(r) * F(Z**2 * ALPHA * r) / r, SEG)


# ---------------------------------------------------------------- B: finite-difference radial solver
def radial_state(V, l, nodes, h, rmax, guess):
    """Bound state of -u''/2 + (V + l(l+1)/(2r^2)) u = E u on r_i = i h (u(0) = u(rmax) = 0), by inverse
    iteration on the tridiagonal matrix (Thomas algorithm).  Returns r, u (normalised, Int u^2 dr = 1), E."""
    r = h * np.arange(1, int(rmax / h))
    n = len(r)
    diag = 1.0 / h**2 + V(r) + l * (l + 1) / (2 * r**2)
    off = -0.5 / h**2
    x = np.exp(-r / 3) * r**(l + 1)
    E = guess
    for _ in range(60):
        # solve (H - E) y = x, tridiagonal with constant off-diagonal
        a = diag - E
        cp = np.empty(n)
        dp = np.empty(n)
        cp[0] = off / a[0]
        dp[0] = x[0] / a[0]
        for i in range(1, n):
            m = a[i] - off * cp[i - 1]
            cp[i] = off / m
            dp[i] = (x[i] - off * dp[i - 1]) / m
        y = np.empty(n)
        y[-1] = dp[-1]
        for i in range(n - 2, -1, -1):
            y[i] = dp[i] - cp[i] * y[i + 1]
        y /= np.sqrt(np.sum(y**2) * h)
        Hy = diag * y
        Hy[:-1] += off * y[1:]
        Hy[1:] += off * y[:-1]
        Enew = np.sum(y * Hy) * h
        conv = abs(Enew - E) < 1e-14
        E = Enew
        x = y
        if conv:
            break
    sign_changes = int(np.sum(np.abs(np.diff(np.sign(y[np.abs(y) > 1e-12 * np.max(np.abs(y))]))) > 0))
    assert sign_changes == nodes, (sign_changes, nodes)
    if y[np.argmax(np.abs(y))] < 0:
        y = -y
    return r, y, E


ALPHA_D = 9.0 / 32      # dipole polarisability of He+ (1s), 9/(2 Z^4), exact
V_M0 = lambda r: -1.0 / r
V_M1 = lambda r: -1.0 / r - (1.0 / r + 2.0) * np.exp(-4.0 * r)
VPOL = lambda r: -ALPHA_D / (2 * r**4) * (1 - np.exp(-(r / 1.0)**6))
V_M2 = lambda r: V_M1(r) + VPOL(r)
V_M3 = lambda r: V_M1(r) + 2 * VPOL(r)


def fd_averages(r, u, h):
    """beyond alpha^6, alpha^7 term, remainder (total) and the CT remainder, for a radial function u on the grid."""
    s = [Z**2 * ALPHA * mp.mpf(float(x)) for x in r]
    w = u**2 / r * h
    out = {}
    for name, F in (("beyond6", lambda x: T("total", x)), ("a7", lambda x: phi7("total", x)),
                    ("rem", lambda x: rem("total", x)), ("CT6", lambda x: T("CT", x))):
        vals = np.array([float(F(x)) for x in s])
        out[name] = float(PREF) * float(np.sum(w * vals))
    return out


def main():
    t0 = time.time()
    res = {}
    say("N1 part 5: the 3D levels (estimates; exploratory, D-007)")
    say("=" * 96)
    # ------------------------------------------------------------ A
    say("A. Hydrogenic 3d (charge 1), Z = 2 core, in alpha^7 m; 6-point interpolation (4-point - 6-point in brackets)")
    say(f"   {'class':<28} {'beyond alpha^6':>16} {'alpha^7 term':>14} {'remainder beyond a^7':>22}")
    A = {}
    for cls, label in (("total", "complete potential (AFS)"), ("T", "RV1's mechanism T"), ("CT", "Coulomb-transverse CT")):
        b6 = hyd_avg(lambda s: T(cls, s))
        a7 = hyd_avg(lambda s: phi7(cls, s))
        rm = hyd_avg(lambda s: rem(cls, s))
        rm4 = hyd_avg(lambda s: rem(cls, s, 4))
        A[cls] = {"beyond_alpha6": b6, "alpha7_term": a7, "remainder": rm, "interp_4pt_minus_6pt": rm4 - rm}
        say(f"   {label:<28} {mp.nstr(b6, 8):>16} {mp.nstr(a7, 8):>14} {mp.nstr(rm, 8):>14} [{mp.nstr(rm4 - rm, 2)}]")
    chk = json.load(open(os.path.join(HERE, "n1_averages.json")))["3d"]
    for k, kk in (("beyond_alpha6", "beyond_alpha6"), ("alpha7_term", "alpha7_term"), ("remainder", "remainder_beyond_alpha7")):
        assert abs(A["total"][k] - mp.mpf(chk[kk])) < 1e-6, (k, A["total"][k], chk[kk])
    assert abs(A["T"]["beyond_alpha6"] + A["CT"]["beyond_alpha6"] - A["total"]["beyond_alpha6"]) < 1e-12
    say("   check: the total reproduces part 4 (n1_averages.json) to 1e-6; T + CT = total.")
    say(f"   RV2 REPORT 2.3 (model = RV1's mechanism): beyond alpha^6 -0.7363, remainder -1.8177; complete -0.8661, -1.9387.")
    b6 = A["total"]["beyond_alpha6"]
    say(f"   In MHz (1 alpha^7 m = {mp.nstr(MHZ, 8)} MHz): beyond alpha^6 {mp.nstr(b6 * MHZ, 6)}; alpha^7 term "
        f"{mp.nstr(A['total']['alpha7_term'] * MHZ, 6)}; remainder {mp.nstr(A['total']['remainder'] * MHZ, 6)}")
    say(f"   CT share of 'beyond alpha^6': {mp.nstr(A['CT']['beyond_alpha6'] / b6 * 100, 4)} % "
        f"({mp.nstr(A['CT']['beyond_alpha6'] * MHZ * 1000, 4)} kHz); of the remainder: "
        f"{mp.nstr(A['CT']['remainder'] / A['total']['remainder'] * 100, 4)} %")
    res["A_hydrogenic_3d"] = {c: {k: mp.nstr(v, 10) for k, v in d.items()} for c, d in A.items()}
    say()
    # ------------------------------------------------------------ B
    say("B. Real 3D states: the change of the 3d radial function, sized with model orbitals (finite differences)")
    h, rmax = 0.01, 160.0
    models = (("M0", "-1/r (reference)", V_M0), ("M1", "Hartree field of He+ 1s", V_M1),
              ("M2", "M1 + core polarisation", V_M2), ("M3", "M1 + 2 x polarisation", V_M3))
    fd = {}
    for tag, label, V in models:
        r, u, E = radial_state(V, 2, 0, h, rmax, -1.0 / 18)
        delta = 3 - 1 / np.sqrt(-2 * E)
        av = fd_averages(r, u, h)
        fd[tag] = (E, delta, av)
        say(f"   {tag} {label:<26} E = {E:.10f}  quantum defect {delta:+.6f}  beyond a^6 {av['beyond6']:.6f}"
            f"  remainder {av['rem']:.6f}")
    E0, d0, av0 = fd["M0"]
    say(f"   M0 against the exact hydrogenic values of A: E + 1/18 = {E0 + 1 / 18:.2e}; beyond a^6 "
        f"{av0['beyond6'] - float(A['total']['beyond_alpha6']):+.2e}; remainder {av0['rem'] - float(A['total']['remainder']):+.2e}"
        " (finite-difference error; cancels in the differences below)")
    say("   Corrections to the hydrogenic 3d value (model minus M0), in alpha^7 m:")
    corr = {}
    for tag in ("M1", "M2", "M3"):
        E, d, av = fd[tag]
        dd = d - d0
        c6 = av["beyond6"] - av0["beyond6"]
        cr = av["rem"] - av0["rem"]
        corr[tag] = {"quantum_defect": dd, "beyond_alpha6": c6, "remainder": cr,
                     "per_unit_delta_beyond6": c6 / dd if abs(dd) > 1e-9 else None}
        say(f"     {tag}: delta = {dd:+.6f}; beyond alpha^6 {c6:+.6f} ({c6 / float(b6) * 100:+.3f} %); remainder {cr:+.6f}"
            + (f"; per unit delta {c6 / dd:+.3f}" if abs(dd) > 1e-9 else ""))
    slope = corr["M3"]["per_unit_delta_beyond6"]
    say(f"   Slope d(beyond alpha^6)/d(delta) = {slope:+.3f} alpha^7 m (from M3).  For |delta| = 0.003 (RV2 2.7's value for "
        f"3D, not re-checked): {abs(slope) * 0.003:.5f} alpha^7 m = {abs(slope) * 0.003 * float(MHZ) * 1000:.3f} kHz.")
    say("   Singlet vs triplet: exchange drops out of the delta^3(r1) weight exactly (phi_3d(0) = 0), so the two levels")
    say(f"   differ only by their quantum defects; a difference of 0.003 would change the shift by "
        f"{abs(slope) * 0.003 * float(MHZ) * 1000:.3f} kHz.  So 3^1D_2 and 3^3D_1 get the same shift to < 1 kHz.")
    res["B_model_orbitals"] = {"grid_h": h, "rmax": rmax, "models": {t: {"E": fd[t][0], "quantum_defect": fd[t][1],
                               **{k: v for k, v in fd[t][2].items()}} for t in fd},
                               "corrections_vs_M0": corr, "slope_beyond6_per_unit_delta": slope}
    say()
    # ------------------------------------------------------------ C
    shift = -b6 * MHZ          # added to E_I(3D), MHz
    u_shift = abs(slope) * 0.003 * MHZ + mp.mpf("0.05") * abs(shift)
    say("C. Comparison with the 3D data (inputs: RV2 REPORT 1.6 and 1.7, as printed there; MHz; th - exp for E_I(3D))")
    say(f"   N1's shift added to E_I(3D): +{mp.nstr(shift, 5)} MHz; uncertainty used here {mp.nstr(u_shift, 2)} MHz "
        "(the 0.003-quantum-defect term plus 5% for the assumptions of RV2 2.7: a judgment, not computed)")
    rows = [("3^3D_1, route A (Dorrer 1997)", "-0.015", "0.061"),
            ("3^3D_1, route B (Luo 2016, 2024 2S-2P value)", "0.047", "0.037"),
            ("3^3D_1, A and B combined (corr. 0.25)", "0.035", "0.035"),
            ("3^1D_2, C25 - RE18 - HU18", "-0.0955", "0.0238"),
            ("3^1D_2, CL21 - HU18", "-0.027", "0.039"),
            ("3^1D_2, D26 - HU18", "-0.068", "0.031")]
    say(f"   {'route':<46} {'published':>12} {'+ N1 shift':>12} {'tension':>16}")
    C = []
    for name, d, sg in rows:
        d, sg = mp.mpf(d), mp.mpf(sg)
        new = d + shift
        sig = mp.sqrt(sg**2 + u_shift**2)
        C.append({"route": name, "th_minus_exp_published": mp.nstr(d, 4), "sigma": mp.nstr(sg, 3),
                  "th_minus_exp_with_shift": mp.nstr(new, 4), "tension_published": mp.nstr(d / sg, 3),
                  "tension_with_shift": mp.nstr(new / sig, 3)})
        say(f"   {name:<46} {mp.nstr(d, 4):>7} ({mp.nstr(d / sg, 2):>4}s) {mp.nstr(new, 4):>7} ({mp.nstr(new / sig, 3):>4}s)")
    # DO97 quantum-interference shift (arXiv:2103.14365v4, as quoted in RV2 REPORT 1.5): the measured 2^3S_1-3^3D_1
    # frequency is too high by delta_NR = +0.0124(4) MHz at the natural width, 0.027 MHz at 0.151 Torr; lowering it lowers
    # th - exp of route A by the same amount.  The A+B combination uses RV2's GLS weights 0.20 (A) and 0.80 (B).
    say("   Route A with the DO97 interference shift of arXiv:2103.14365v4 (via RV2 1.5) applied, bracketed by two values:")
    for dl, lab in (("0.012", "delta_NR at the natural width"), ("0.027", "at 0.151 Torr")):
        dl = mp.mpf(dl)
        for name, d, sg in (("3^3D_1, route A (Dorrer 1997)", mp.mpf("-0.015") - dl, mp.mpf("0.061")),
                            ("3^3D_1, A and B combined", mp.mpf("0.035") - mp.mpf("0.20") * dl, mp.mpf("0.035"))):
            new_ = d + shift
            sig = mp.sqrt(sg**2 + u_shift**2)
            C.append({"route": f"{name}, DO97 lowered by {mp.nstr(dl, 3)} MHz ({lab})", "th_minus_exp_published": mp.nstr(d, 4),
                      "sigma": mp.nstr(sg, 3), "th_minus_exp_with_shift": mp.nstr(new_, 4),
                      "tension_published": mp.nstr(d / sg, 3), "tension_with_shift": mp.nstr(new_ / sig, 3)})
            say(f"     {name + ', -' + mp.nstr(dl, 3):<44} {mp.nstr(d, 4):>7} ({mp.nstr(d / sg, 2):>4}s) {mp.nstr(new_, 4):>7}"
                f" ({mp.nstr(new_ / sig, 3):>4}s)   [{lab}]")
    say("   3^1D_2 - 3^3D_1 interval: th - exp = +0.142(39) MHz (RV2 1.7), 3.7 sigma, with or without the shift: the")
    say("   shift is the same for both levels to < 1 kHz (B), so the interval cannot test it and is unchanged by it.")
    res["C_comparison"] = {"shift_added_to_EI_MHz": mp.nstr(shift, 6), "shift_uncertainty_MHz": mp.nstr(u_shift, 3), "rows": C,
                           "interval_th_minus_exp_MHz": "+0.142(39)", "source": "reviews/RV2/REPORT.md sections 1.6-1.7"}
    say()
    say(f"runtime {time.time() - t0:.0f} s")
    json.dump(res, open(os.path.join(HERE, "n1_3d.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "n1_3d_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
