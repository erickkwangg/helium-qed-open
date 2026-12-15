#!/usr/bin/env python3
"""RV2 item 1: theory minus experiment for the helium 3D levels, from the original papers.

Written blind: before opening helium/approaches/A1_anatomy.md or the 3^3D_1 text of
reviews/RV1/ (REPORT.md 3.5-3.6, F_overall/FINDINGS.md 3.6).  The only prior knowledge
was the task statement in helium/TASKS.md (which quotes A1's -0.008(37) and -0.015(61) MHz).

Everything here is arithmetic on published numbers (exploratory, DEVIATIONS.md D-008).
All frequencies in MHz.  Ionization energies E_I are positive; level energy E = -E_I.
Uncertainties are the authors' 1-sigma values; this script combines them in quadrature
(sigma) and also prints the linear sum U of PREREGISTRATION.md section 2.

Sources (arXiv versions as served on 2026-12-15; sha256 of each e-print in sources.sha256):
  C25   arXiv:2501.02983v1  Clausen et al., PRA 111, 012817 (2025)
  D26   arXiv:2606.00814v1  Drake et al. (2026), Rydberg theory up to n = 102
  D25   arXiv:2510.17495v2  Drake et al. (2025), Rydberg theory 2 <= n <= 35
  PYP21 arXiv:2103.01037v2  Patkos, Yerokhin, Pachucki, PRA 103, 042809 (2021)
  Y20   arXiv:2006.05115v2  Yerokhin, Patkos, Puchalski, Pachucki, PRA 102, 012807 (2020)
  W19   arXiv:1904.02015v2  Wienczek et al., PRA 99, 052505 (2019)
  H24   arXiv:2411.09958v1  Hefei group, "Post-selection shifts the transition frequency
                            of helium in an atomic beam" (2024)
  CP12  arXiv:1201.1362v2   Cancio Pastor et al., PRL 108, 143001 (2012)
  HU18  arXiv:1710.08659v1  Huang et al., PRA 97, 032516 (2018)
  Z21   arXiv:2103.14365v4  Zalialiutdinov et al., nonresonant effects (2021)
Not on arXiv, not read in the original (paywalled); values taken as quoted by the papers above:
  DO97  Dorrer et al., PRL 78, 3658 (1997)       [quoted in PYP21 tab:transition, Y20 tab:comp,
                                                  Z21 tab1, and OSTI record 544328]
  LU16  Luo et al., PRA 94, 062507 (2016)        [quoted in PYP21 tab:transition, Y20 tab:comp]
  RE18  Rengelink et al., Nat. Phys. 14, 1132 (2018) [quoted in D25 section "results"]
  CL21  Clausen et al., PRL 127, 093001 (2021)   [quoted in C25 tab:2 footnote and D26]
"""
from decimal import Decimal as D, getcontext
from fractions import Fraction
import json
import math
import os

getcontext().prec = 40

# ----------------------------------------------------------------------------- inputs
# (value, 1-sigma, source key, where printed)
X = {
    # --- experiment: ionization energies
    "EI_2S3_C25": (D("1152842742.7082"), D("0.0060"), "C25",
                   "tab:4 and tab:2: 1 152 842 742.7082(55)stat(25)sys; 0.0055 (+) 0.0025 = 0.0060"),
    "EI_2S3_D26_triplet": (D("1152842742.727"), D("0.011"), "D26",
                   "table:results_triplet, 'Average (weighted)': measured 2^3S_1 - n^3P (C25) + Rydberg theory"),
    "EI_2S3_D26_singlet": (D("1152842742.680"), D("0.021"), "D26",
                   "table:results_triplet, 'I(2^1S_0) + nu(2^1S_0 - 2^3S_1)'"),
    "EI_2S3_D26_grand": (D("1152842742.705"), D("0.016"), "D26",
                   "table:results_triplet, 'Grand average (weighted)'"),
    "EI_2S3_D26_8D": (D("1152842742.652"), D("0.054"), "D26",
                   "table:results_triplet, '2^3S_1 - 8^3D_1' (Wu and Wang, PRA 111, 052809 (2025)) + 8^3D_1 theory"),
    "EI_2S1_CL21": (D("960332040.491"), D("0.032"), "CL21",
                   "PRL 127, 093001; C25 tab:2 gives 1 152 842 742.640(32) = this + RE18"),
    "EI_2S1_D26": (D("960332040.532"), D("0.021"), "D26",
                   "table:results_singlet, 'Average (weighted)'"),
    # --- experiment: transitions
    "nu_2S3_3D1_DO97": (D("786823850.002"), D("0.056"), "DO97", "as quoted in PYP21 tab:transition"),
    "nu_2P0_3D1_LU16": (D("510059755.352"), D("0.028"), "LU16", "as quoted in PYP21 tab:transition"),
    "nu_2S3_2P0_H24": (D("276764094.71245"), D("0.00086"), "H24",
                   "abstract and uncertainty table ('Total'); the text also prints ...712.73(86)"),
    "nu_2S3_2Pc_Z17": (D("276736495.6000"), D("0.0014"), "PYP21",
                   "tab:transition (Zheng et al., PRL 119, 263002 (2017)); H24 Table 'centroid' prints 600.0(1.6)"),
    "nu_2S3_2Pc_CP04": (D("276736495.6495"), D("0.0021"), "CP12",
                   "comparison table, 4He centroid (Cancio Pastor et al. 2004 with 2006 erratum); same in H24"),
    "nu_2S3_2Pc_H24": (D("276736495.65521"), D("0.00087"), "H24",
                   "Table 'centroid' (655.21(87) kHz); the text also prints 655.48(87)"),
    "nu_2S1_3D2_HU18": (D("594414291.803"), D("0.013"), "HU18", "abstract: 594 414 291 803(13) kHz"),
    "nu_2S3_2S1_RE18": (D("192510702.14872"), D("0.00020"), "RE18", "as quoted in D25 (192 510 702.14872 MHz)"),
    # --- theory: ionization energies
    "EI_3D1_th": (D("366018892.691"), D("0.023"), "Y20", "tab:energylist, 3^3D_1"),
    "EI_3D2s_th": (D("365917748.661"), D("0.019"), "Y20", "tab:energylist, 3^1D_2"),
    "EI_2S3_th": (D("1152842742.231"), D("0.052"), "PYP21", "tab:5, 2^3S Total"),
    "split_3D_th": (D("101144.029"), D("0.023"), "Y20", "tab:comp, 3^1D - 3^3D_1 present theory"),
}

# 2^3P_0 minus 2^3P centroid, fixed by H24's own pair of numbers (fine structure of
# Zheng et al., PRL 118, 063001 (2017)); used to turn a centroid into nu(2^3S_1 - 2^3P_0).
P0_MINUS_CENTROID = X["nu_2S3_2P0_H24"][0] - X["nu_2S3_2Pc_H24"][0]

# alpha^7 m in MHz, with PYP21's constants (tab:5 caption)
RINF_C = D("3289841960.2508")          # MHz
ALPHA_INV = D("137.035999206")
A7M = 2 * RINF_C / ALPHA_INV ** 5       # 1 alpha^7 m c^2 / h in MHz
# RV1's model shift of the 3^3D_1 level (to be checked in item 2): -0.74 alpha^7 m
MODEL_SHIFT_A7M = D("-0.74")
MODEL_SHIFT_LEVEL = MODEL_SHIFT_A7M * A7M      # level energy shift (negative = more bound)
MODEL_SHIFT_EI = -MODEL_SHIFT_LEVEL            # ionization energy shift


def q(*sig):
    """quadrature sum"""
    return D(math.sqrt(sum(float(s) ** 2 for s in sig)))


def fmt(x, nd=4):
    return f"{float(x):+.{nd}f}"


OUT = []


def p(s=""):
    OUT.append(s)
    print(s)


results = {}

p("RV2 item 1: the helium 3D comparison from the original papers (exploratory; arithmetic on published numbers)")
p("=" * 100)
p(f"1 alpha^7 m = 2 R_inf c alpha^5 = {float(A7M):.6f} MHz (PYP21 constants);"
  f" check: PYP21 tab:ma7 has -1302.348 alpha^7 m = -177.320 MHz -> {float(D('177.320')/D('1302.348')):.6f}")
p(f"model shift of the 3^3D_1 level (RV1): {MODEL_SHIFT_A7M} alpha^7 m = {float(MODEL_SHIFT_LEVEL):+.4f} MHz;"
  f" on the ionization energy: {float(MODEL_SHIFT_EI):+.4f} MHz")
p(f"2^3P_0 - centroid offset (H24's own numbers): {P0_MINUS_CENTROID} MHz")
p()

# ------------------------------------------------------------------ 1. 2^3S_1 - 2^3P_0 choices
nu_sp0 = {
    "H24 (direct, 2024)": (X["nu_2S3_2P0_H24"][0], X["nu_2S3_2P0_H24"][1]),
    "CP04+erratum (centroid + offset)": (X["nu_2S3_2Pc_CP04"][0] + P0_MINUS_CENTROID, X["nu_2S3_2Pc_CP04"][1]),
    "Z17 (centroid + offset; superseded by H24)": (X["nu_2S3_2Pc_Z17"][0] + P0_MINUS_CENTROID, X["nu_2S3_2Pc_Z17"][1]),
}
p("1. The 2^3S_1 - 2^3P_0 interval that ties Luo's 2^3P_0 - 3^3D_1 line to 2^3S_1")
for k, (v, s) in nu_sp0.items():
    p(f"   {k:45s} {v:.5f} ({float(s)*1000:.2f} kHz)   minus H24: {float(v - nu_sp0['H24 (direct, 2024)'][0])*1000:+.2f} kHz")
p()

# ------------------------------------------------------------------ 2. E_I(3^3D_1) by route
EI_th, u_th = X["EI_3D1_th"][:2]
p("2. Experimental ionization energy of 3^3D_1 and theory minus experiment")
p(f"   theory (Y20 tab:energylist): {EI_th} ({float(u_th)*1000:.0f} kHz); its alpha^7 part is the hydrogenic-scaled")
p("   radiative estimate 0.023(23) MHz of W19 eq:ma7, uncertainty 100% (so u_th is all alpha^7).")
p()
hdr = (f"   {'route':62s} {'E_I,exp(3^3D_1)':>18s} {'u_exp':>7s} {'th-exp':>8s} {'sig(exp+th)':>11s} {'U(lin)':>7s}"
       f" {'th+model-exp':>12s} {'n_sig':>6s} {'n_sig(exp only)':>15s}")
p(hdr)
routes = {}


def route(name, EI2S, terms):
    """E_I(3D1) = E_I(2S) - sum(transitions); terms: list of (value, sigma)"""
    val = EI2S[0] - sum(t[0] for t in terms)
    u_exp = q(EI2S[1], *[t[1] for t in terms])
    d = EI_th - val
    sig = q(u_exp, u_th)
    U = u_exp + u_th
    dm = d + MODEL_SHIFT_EI
    routes[name] = dict(EI_exp=str(val), u_exp=float(u_exp), th_minus_exp=float(d), sigma_quad=float(sig),
                        U_linear=float(U), with_model=float(dm), nsig=float(dm / sig), nsig_exp_only=float(dm / u_exp))
    p(f"   {name:62s} {val:18.4f} {float(u_exp):7.4f} {float(d):+8.4f} {float(sig):11.4f} {float(U):7.4f}"
      f" {float(dm):+12.4f} {float(dm/sig):6.2f} {float(dm/u_exp):15.2f}")
    return val, u_exp


C25 = X["EI_2S3_C25"][:2]
A = route("A  C25 - DO97 (2^3S_1 - 3^3D_1, two-photon)", C25, [X["nu_2S3_3D1_DO97"][:2]])
B = route("B  C25 - H24 - LU16 (via 2^3P_0)", C25, [nu_sp0["H24 (direct, 2024)"], X["nu_2P0_3D1_LU16"][:2]])
Bcp = route("B' C25 - CP04 - LU16", C25, [nu_sp0["CP04+erratum (centroid + offset)"], X["nu_2P0_3D1_LU16"][:2]])
Bz = route("B0 C25 - Z17 - LU16 (superseded 2^3S-2^3P value)", C25,
           [nu_sp0["Z17 (centroid + offset; superseded by H24)"], X["nu_2P0_3D1_LU16"][:2]])
p("   -- the same with other determinations of E_I(2^3S_1):")
for key, lab in (("EI_2S3_D26_triplet", "D26 triplet np + Rydberg theory"), ("EI_2S3_D26_grand", "D26 grand average"),
                 ("EI_2S3_D26_singlet", "D26 singlet route"), ("EI_2S3_D26_8D", "D26: 2^3S_1-8^3D_1 + 8^3D_1 theory")):
    route(f"A  [{lab}] - DO97", X[key][:2], [X["nu_2S3_3D1_DO97"][:2]])
    route(f"B  [{lab}] - H24 - LU16", X[key][:2], [nu_sp0["H24 (direct, 2024)"], X["nu_2P0_3D1_LU16"][:2]])
p()
p("   Reading: 'th-exp' is E_I(theory) - E_I(experiment).  The model lowers the level, so it adds")
p(f"   {float(MODEL_SHIFT_EI):+.4f} MHz to E_I(theory).  n_sig uses sigma = exp (+) theory in quadrature.")
p()
results["routes_3D1"] = routes

# ------------------------------------------------------------------ 3. combination with correlations


def gls(xs, cov):
    """generalised least squares mean of two correlated estimates"""
    (a, b), ((caa, cab), (_, cbb)) = xs, cov
    det = caa * cbb - cab * cab
    w_a = (cbb - cab) / det
    w_b = (caa - cab) / det
    mean = (w_a * a + w_b * b) / (w_a + w_b)
    var = 1.0 / (w_a + w_b)
    chi2 = ((a - b) ** 2) / (caa + cbb - 2 * cab)
    return mean, math.sqrt(var), chi2, w_a / (w_a + w_b), w_b / (w_a + w_b)


p("3. Combining routes A and B (shared inputs: E_I(2^3S_1) of C25, 6.0 kHz; and the 3^3D_1 theory, 23 kHz)")
for label, Bsel, name in (("with H24 (current 2^3S_1-2^3P_0)", "B  C25 - H24 - LU16 (via 2^3P_0)", "H24"),
                          ("with Z17 (superseded value, for comparison)", "B0 C25 - Z17 - LU16 (superseded 2^3S-2^3P value)", "Z17")):
    rA = routes["A  C25 - DO97 (2^3S_1 - 3^3D_1, two-photon)"]
    rB = routes[Bsel]
    s_c = float(C25[1])
    for inc_th in (False, True):
        s_t = float(u_th) if inc_th else 0.0
        caa = rA["u_exp"] ** 2 + s_t ** 2
        cbb = rB["u_exp"] ** 2 + s_t ** 2
        cab = s_c ** 2 + s_t ** 2
        m, s, chi2, wa, wb = gls((rA["th_minus_exp"], rB["th_minus_exp"]), ((caa, cab), (cab, cbb)))
        rho = cab / math.sqrt(caa * cbb)
        tag = "exp (+) theory" if inc_th else "experiment only"
        p(f"   {label}; {tag}: correlation rho = {rho:.3f}; weights A {wa:.3f}, B {wb:.3f}")
        p(f"      combined th-exp = {m:+.4f} ({s:.4f}) MHz; A-B consistency chi2 = {chi2:.2f} (1 dof);"
          f" with model: {m + float(MODEL_SHIFT_EI):+.4f} -> {abs(m + float(MODEL_SHIFT_EI))/s:.2f} sigma;"
          f" published theory alone: {abs(m)/s:.2f} sigma")
        results[f"combined_{name}_{'with_th' if inc_th else 'exp_only'}"] = dict(
            rho=rho, mean=m, sigma=s, chi2_AB=chi2, with_model=m + float(MODEL_SHIFT_EI),
            nsig_model=abs(m + float(MODEL_SHIFT_EI)) / s, nsig_published=abs(m) / s)
    # linear rule of the preregistration, for the combined value
    rAe, rBe = rA["u_exp"], rB["u_exp"]
p()

# ------------------------------------------------------------------ 4. shift that the data allow
p("4. What correction to the published 3^3D_1 theory do the data allow?")
p("   (to agree with experiment, E_I(theory) must change by -(th-exp); the LEVEL energy, E = -E_I, by +(th-exp).")
p("    The model moves the level by -0.1008 MHz = -0.74 alpha^7 m, i.e. E_I by +0.1008.)")
p("   [Corrected on 2026-12-15 after stage 1: the first version of this block printed the E_I range under the label 'level shift'.]")
for name in ("H24", "Z17"):
    r = results[f"combined_{name}_with_th"]
    lo, hi = r["mean"] - 2 * r["sigma"], r["mean"] + 2 * r["sigma"]
    p(f"   {name}: level shift asked for by the data: {r['mean']:+.4f} MHz; 2-sigma range [{lo:+.4f}, {hi:+.4f}] MHz"
      f" = [{lo/float(A7M):+.2f}, {hi/float(A7M):+.2f}] alpha^7 m   (as a change of E_I: [{-hi:+.4f}, {-lo:+.4f}] MHz)")
    results[f"allowed_level_shift_2sigma_{name}_MHz"] = [lo, hi]
p()

# ------------------------------------------------------------------ 5. singlet 3^1D_2
p("5. The singlet 3^1D_2 level (theory Y20: {} ({} kHz); alpha^7 estimate 0.019(19) MHz)".format(
    X["EI_3D2s_th"][0], int(X["EI_3D2s_th"][1] * 1000)))
EIs_th, us_th = X["EI_3D2s_th"][:2]
sing = {}
cands = {
    "CL21 E_I(2^1S_0) - HU18": (X["EI_2S1_CL21"][0], X["EI_2S1_CL21"][1]),
    "D26 E_I(2^1S_0) (theory-assisted) - HU18": (X["EI_2S1_D26"][0], X["EI_2S1_D26"][1]),
    "[C25 E_I(2^3S_1) - RE18] - HU18": (X["EI_2S3_C25"][0] - X["nu_2S3_2S1_RE18"][0], q(X["EI_2S3_C25"][1], X["nu_2S3_2S1_RE18"][1])),
    "[D26 triplet E_I(2^3S_1) - RE18] - HU18": (X["EI_2S3_D26_triplet"][0] - X["nu_2S3_2S1_RE18"][0], q(X["EI_2S3_D26_triplet"][1], X["nu_2S3_2S1_RE18"][1])),
}
p(f"   {'route':45s} {'E_I,exp(3^1D_2)':>18s} {'u_exp':>7s} {'th-exp':>8s} {'sig':>7s} {'n_sig(th)':>9s} {'th+0.10-exp':>12s} {'n_sig':>6s}")
for k, (v, s) in cands.items():
    val = v - X["nu_2S1_3D2_HU18"][0]
    ue = q(s, X["nu_2S1_3D2_HU18"][1])
    d = EIs_th - val
    sg = q(ue, us_th)
    dm = d + MODEL_SHIFT_EI
    sing[k] = dict(EI_exp=str(val), u_exp=float(ue), th_minus_exp=float(d), sigma=float(sg), with_model=float(dm))
    p(f"   {k:45s} {val:18.4f} {float(ue):7.4f} {float(d):+8.4f} {float(sg):7.4f} {abs(float(d/sg)):9.2f} {float(dm):+12.4f} {abs(float(dm/sg)):6.2f}")
p("   ('th+0.10-exp' assumes the model shifts 3^1D_2 like 3^3D_1; checked separately in item 2.)")
results["singlet_3D2"] = sing
p()

# ------------------------------------------------------------------ 6. pure 3D interval and closures
p("6. Closure tests that need no ionization energy")
nuA = X["nu_2S3_3D1_DO97"]
sumB = (nu_sp0["H24 (direct, 2024)"][0] + X["nu_2P0_3D1_LU16"][0], q(nu_sp0["H24 (direct, 2024)"][1], X["nu_2P0_3D1_LU16"][1]))
sumB0 = (nu_sp0["Z17 (centroid + offset; superseded by H24)"][0] + X["nu_2P0_3D1_LU16"][0], q(X["nu_2S3_2Pc_Z17"][1], X["nu_2P0_3D1_LU16"][1]))
p(f"   2^3S_1 - 3^3D_1:  DO97 direct {nuA[0]} ({float(nuA[1])*1000:.0f});  H24 + LU16 = {sumB[0]:.4f} ({float(sumB[1])*1000:.0f});"
  f"  difference {float(nuA[0]-sumB[0]):+.4f} ({float(q(nuA[1], sumB[1])):.4f}) = {abs(float((nuA[0]-sumB[0])/q(nuA[1], sumB[1]))):.2f} sigma")
p(f"                     with Z17 instead of H24: {sumB0[0]:.4f}; difference {float(nuA[0]-sumB0[0]):+.4f}")
split_exp_B = X["nu_2S1_3D2_HU18"][0] + X["nu_2S3_2S1_RE18"][0] - sumB[0]
u_split_B = q(X["nu_2S1_3D2_HU18"][1], X["nu_2S3_2S1_RE18"][1], sumB[1])
split_exp_B0 = X["nu_2S1_3D2_HU18"][0] + X["nu_2S3_2S1_RE18"][0] - sumB0[0]
split_exp_A = X["nu_2S1_3D2_HU18"][0] + X["nu_2S3_2S1_RE18"][0] - nuA[0]
u_split_A = q(X["nu_2S1_3D2_HU18"][1], X["nu_2S3_2S1_RE18"][1], nuA[1])
st, ust = X["split_3D_th"][:2]
st2 = X["EI_3D1_th"][0] - X["EI_3D2s_th"][0]
p(f"   3^1D_2 - 3^3D_1 interval: theory {st} ({int(ust*1000)}) [Y20 tab:comp]; from tab:energylist: {st2}")
for lab, v, u in (("HU18 + RE18 - (H24 + LU16)", split_exp_B, u_split_B), ("HU18 + RE18 - (Z17 + LU16) [as printed in Y20: 101 143.943(31)]", split_exp_B0, u_split_B),
                  ("HU18 + RE18 - DO97", split_exp_A, u_split_A)):
    sg = q(u, ust)
    p(f"      exp {lab:62s} {v:12.4f} ({float(u)*1000:.0f});  th-exp = {float(st - v):+.4f} ({float(sg):.4f}) = {abs(float((st - v)/sg)):.2f} sigma")
results["split_3D"] = dict(theory=str(st), exp_H24_LU16=str(split_exp_B), u_exp=float(u_split_B), exp_DO97=str(split_exp_A), u_exp_DO97=float(u_split_A))
p(f"   E_I(2^3S_1): C25 direct {X['EI_2S3_C25'][0]} (6.0);  CL21 + RE18 = {X['EI_2S1_CL21'][0] + X['nu_2S3_2S1_RE18'][0]:.4f} (32);"
  f"  difference {float(X['EI_2S3_C25'][0] - X['EI_2S1_CL21'][0] - X['nu_2S3_2S1_RE18'][0]):+.4f} ({float(q(D('0.006'), D('0.032'))):.4f})")
p()

# ------------------------------------------------------------------ 7. the transition view (PYP21 tab:transition)
p("7. PYP21 tab:transition re-derived (theory - experiment for the transitions; 3^3D_1 theory uncertainty added here)")
th_SD = X["EI_2S3_th"][0] - X["EI_3D1_th"][0]
p(f"   2^3S_1 - 3^3D_1: theory {th_SD} (52 (+) 23 = {float(q(D('0.052'), D('0.023')))*1000:.0f} kHz; PYP21 prints (52));"
  f" exp DO97 {nuA[0]}; diff {float(th_SD - nuA[0]):+.3f} ({float(q(D('0.052'), D('0.023'), nuA[1])):.3f})")
p(f"                    exp H24 + LU16 {sumB[0]:.4f}; diff {float(th_SD - sumB[0]):+.3f} ({float(q(D('0.052'), D('0.023'), sumB[1])):.3f})")
p(f"   The 2^3S anomaly seen through 3^3D_1 theory: {float(nuA[0] - th_SD):.3f} (DO97), {float(sumB[0] - th_SD):.3f} (H24+LU16);"
  f" seen directly (C25): {float(X['EI_2S3_C25'][0] - X['EI_2S3_th'][0]):.3f}")
p()

results["inputs"] = {k: dict(value=str(v[0]), sigma=str(v[1]), source=v[2], where=v[3]) for k, v in X.items()}
results["alpha7m_MHz"] = float(A7M)
results["model_shift_level_MHz"] = float(MODEL_SHIFT_LEVEL)
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "rv2_3d_comparison_results.json"), "w") as fh:
    json.dump(results, fh, indent=1, sort_keys=True)
with open(os.path.join(here, "rv2_3d_comparison_output.txt"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
