#!/usr/bin/env python3
"""RV3 item 2: the photon-recoil structure of a one-photon saturation line, for LU16's
2 3P0 - 3 3D1 transition at 588 nm.

Why.  LU16 is the only one-photon, saturation-type measurement among the 3D inputs (intermodulated
fluorescence in a cell).  DO97, HU18 and WW25 are Doppler-free two-photon lines, where the two
counter-propagating photons carry no net momentum and there is no first-order recoil shift.  For a
one-photon line each absorption costs the recoil energy: the resonance of an atom at rest sits at
nu0 + delta, delta = h nu^2 / (2 M c^2).  A saturation dip is a recoil doublet (Hall, Borde and
Uehara, PRL 37, 1339 (1976)): one component at nu0 + delta from the hole burnt in the lower level,
one at nu0 - delta from the population put in the upper level, weighted by how long each lives.

What is computed.
 1. delta for LU16's line: (a) scaled from the recoil correction the Hefei group prints for the
    1083 nm line (arXiv:2411.09958v1: -42.48 kHz, formula -h nu^2/(2 m c^2)); (b) from constants.
 2. The branching fraction of 3 3D1 back to 2 3P0, exact LS-coupling algebra (SymPy 6j).
 3. A three-component rate-equation MODEL of the unresolved dip (an estimate, my own; it ignores
    coherences, the detection geometry and the discharge): where its centre of gravity lies.
 4. What subtracting such a shift from LU16 would do to the 3D comparison.

Whether LU16 corrects for this was NOT known to this review when it was written: its text is not
open.  The open precursor of the same experiment (arXiv:1504.04968v1) does not contain the word
"recoil".  At the end of the run the project owner recorded a reading of LU16
(reviews/RV4/LU16_reading.md): no recoil correction.  Section 3d evaluates the model for the
procedure described there.  Task RV4 is the proper calculation.

Usage:  python reviews/RV3/rv3_recoil.py
Output: rv3_recoil_output.txt, rv3_recoil.json
"""
import json
import math
import pathlib
from fractions import Fraction

import numpy as np
import sympy as sp
from sympy.physics.wigner import wigner_6j

HERE = pathlib.Path(__file__).resolve().parent
BL = json.loads((HERE / "rv3_inputs_blind.json").read_text())["inputs"]
AN = json.loads((HERE / "rv3_anchors.json").read_text())
lines = []


def out(s=""):
    lines.append(s)
    print(s)


out("RV3 item 2: photon recoil in LU16's one-photon saturation line (kHz unless said otherwise)")
out("=" * 92)

# ---------------------------------------------------------------- 1. the recoil frequency
nu_lu = float(BL["LU16_nu_2_3P0_3_3D1"]["value"])          # MHz
nu_h24 = float(BL["H24_nu_2_3S1_2_3P0"]["value"])          # MHz
REC_H24 = 42.48                                            # kHz, arXiv:2411.09958v1, systematics table and text
delta_a = REC_H24 * (nu_lu / nu_h24) ** 2
# (b) from constants: h and c exact (SI 2019); atomic mass constant CODATA 2018; 4He atomic mass (AME2020).
H = 6.62607015e-34
C = 299792458.0
U = 1.66053906660e-27
M4 = 4.002603254 * U
delta_b = H * (nu_lu * 1e6) ** 2 / (2 * M4 * C**2) / 1e3
out("1. Recoil frequency delta = h nu^2 / (2 M c^2) of the 2 3P0 - 3 3D1 line")
out(f"   (a) scaled from the 1083 nm value printed in arXiv:2411.09958v1 (42.48 kHz): {delta_a:.2f} kHz")
out(f"   (b) from h, c, the atomic mass constant and the 4He mass:                    {delta_b:.2f} kHz")
assert abs(delta_a - delta_b) < 0.05
delta = delta_b
out(f"   LU16's quoted uncertainty is 28 kHz; the anchor-free interval conflict is "
    f"{1e3 * float(AN['interval']['th_minus_exp']):.0f}({1e3 * float(AN['interval']['u']):.0f}) kHz.")
out("   Two-photon lines with counter-propagating photons (DO97, HU18, WW25) have no such shift.")

# ---------------------------------------------------------------- 2. branching of 3 3D1
out("")
out("2. Branching of 3 3D1 -> 2 3P_J in LS coupling (exact): rate ~ (2J'+1) {L J S; J' L' 1}^2, L = 2, L' = 1, S = 1")
rates = {}
for Jp in (0, 1, 2):
    sixj = wigner_6j(2, 1, 1, Jp, 1, 1)
    rates[Jp] = sp.nsimplify((2 * Jp + 1) * sixj**2)
tot = sum(rates.values())
branch = {Jp: sp.Rational(r / tot) for Jp, r in rates.items()}
out("   " + ",  ".join(f"J' = {Jp}: {branch[Jp]}" for Jp in (0, 1, 2)))
assert branch[0] == sp.Rational(5, 9) and sum(branch.values()) == 1
beta = float(branch[0])

# ---------------------------------------------------------------- 3. the dip's centre of gravity
TAU_A = 98e-9                                 # s, 2 3P lifetime, arXiv:2411.09958v1
GAMMA_B_MHZ = 11.26                           # MHz, natural width of 3 3D1 as quoted in arXiv:2103.14365v4
TAU_B = 1 / (2 * math.pi * GAMMA_B_MHZ * 1e6)
out("")
out("3. Centre of gravity of the unresolved dip relative to nu0 (rate-equation MODEL, an estimate)")
out(f"   lifetimes: lower level 2 3P0 {TAU_A * 1e9:.0f} ns (arXiv:2411.09958v1); upper level 3 3D1 "
    f"{TAU_B * 1e9:.2f} ns (natural width {GAMMA_B_MHZ} MHz, arXiv:2103.14365v4)")
out("   components: hole in the lower level at +delta; atoms that decayed back to 2 3P0 at 0 (they refill the hole);")
out("               population of the upper level at -delta.  gamma_c is an extra loss rate from the velocity class")
out("               (collisions, transit), the same for both levels.")


def centre(gamma_c, with_refill=True):
    ga, gb = 1 / TAU_A, 1 / TAU_B
    hole = 1 / (ga + gamma_c)
    upper = 1 / (gb + gamma_c)
    refill = beta * gb / ((gb + gamma_c) * (ga + gamma_c)) if with_refill else 0.0
    return delta * (hole - upper) / (hole - refill + upper)


MODEL = {}
for gc in (0.0, 1e7, 3e7, 1e8, 3e8):
    c1, c2 = centre(gc), centre(gc, with_refill=False)
    MODEL[str(gc)] = [c1, c2]
    out(f"   gamma_c = {gc:8.1e} /s:  centre at {c1:+7.1f} kHz  ({c1 / delta:+.2f} delta);  "
        f"without the refilling term {c2:+7.1f} kHz ({c2 / delta:+.2f} delta)")
out(f"   limits: lower-level hole alone +{delta:.1f} kHz; a symmetric doublet 0.")
out("   The pressure broadening of about 10 MHz at 200 mTorr in the precursor's cell corresponds to gamma_c of order 3e7 /s.")
out("   The model says the sign is positive (the dip sits above nu0) and the size is a good fraction of delta, or more.")

# ---------------------------------------------------------------- 3b. numerical check of the formula
def numeric_centre(gamma_c, half_range=80.0, rate=2.0e4):
    """Centre of the intermodulated-fluorescence dip from a direct steady-state solution of the rate
    equations on a velocity grid, with the recoil kicks put in explicitly (an estimate).

    Unknowns: populations a(x), b(x) of the lower and upper level, x = k v in MHz on a grid of spacing delta.
    Beam + (wave vector +k) couples a(x) <-> b(x + 2 delta) with rate S L(D - x - delta);
    beam - couples a(x) <-> b(x - 2 delta) with rate S L(D + x - delta);  D = nu - nu0.
    These are the energy-momentum conditions of one-photon absorption and stimulated emission.
    b decays at 1/tau_b, a fraction beta of it into a at the same x (the random recoil of the
    spontaneous photon is neglected); a decays at 1/tau_a and is fed at a constant rate.
    The signal is the part of the fluorescence that needs both beams: F(S,S) - F(S,0) - F(0,S)."""
    d = delta / 1e3                                    # MHz
    ga, gb = 1 / TAU_A + gamma_c, 1 / TAU_B + gamma_c
    gb_rad = 1 / TAU_B
    w = (ga + gb) / (2 * math.pi) / 1e6                # homogeneous FWHM, MHz
    n = 2 * int(half_range / d) + 1
    x = (np.arange(n) - n // 2) * d

    def lor(u):
        return (w / 2) ** 2 / (u * u + (w / 2) ** 2)

    def fluor(D, sp_, sm_):
        A = np.zeros((2 * n, 2 * n))
        rhs = np.zeros(2 * n)
        rp = sp_ * lor(D - x - d)                      # beam +, acting on a(x_i) <-> b(x_{i+2})
        rm = sm_ * lor(D + x - d)                      # beam -, acting on a(x_i) <-> b(x_{i-2})
        ia = np.arange(n)
        A[ia, ia] = -ga
        A[ia, n + ia] += beta * gb_rad
        A[n + ia, n + ia] = -gb
        rhs[:n] = -1.0                                 # constant feeding of level a
        for i in range(n):
            if i + 2 < n:
                A[i, i] -= rp[i]
                A[i, n + i + 2] += rp[i]
                A[n + i + 2, i] += rp[i]
                A[n + i + 2, n + i + 2] -= rp[i]
            if i - 2 >= 0:
                A[i, i] -= rm[i]
                A[i, n + i - 2] += rm[i]
                A[n + i - 2, i] += rm[i]
                A[n + i - 2, n + i - 2] -= rm[i]
        sol = np.linalg.solve(A, rhs)
        return gb_rad * sol[n:].sum() * d

    scan = np.array([-0.45, -0.30, -0.15, 0.0, 0.15, 0.30, 0.45, 0.60, 0.75])
    cross = np.array([fluor(D, rate, rate) - fluor(D, rate, 0.0) - fluor(D, 0.0, rate) for D in scan])
    c2, c1, _ = np.polyfit(scan, cross, 2)
    return -c1 / (2 * c2) * 1e3, w                      # kHz, MHz


out("   Check of the three-component formula by a direct numerical solution of the rate equations")
out("   (velocity grid of spacing delta, recoil kicks explicit, weak beams; vertex of the dip by a parabola):")
NUM = {}
for gc in (0.0, 3e7, 1e8):
    cn, w_h = numeric_centre(gc)
    NUM[str(gc)] = cn
    out(f"   gamma_c = {gc:8.1e} /s (homogeneous width {w_h:5.1f} MHz):  numerical {cn:+7.1f} kHz;  formula {centre(gc):+7.1f} kHz")
    assert abs(cn - centre(gc)) < 0.03 * abs(centre(gc)) + 2.0, (gc, cn, centre(gc))
out("   The formula is what the rate equations give.  What the rate equations leave out is listed in the report.")

# ---------------------------------------------------------------- 3c. what a pressure extrapolation would do
out("")
out("3c. The displacement falls with pressure, so a linear extrapolation to zero pressure does not remove it")
RATE_PER_MTORR = 3e7 / 200.0                   # /s per mTorr: 10 MHz of broadening at 200 mTorr (precursor), all taken as loss
P_EXT = (50.0, 100.0, 150.0, 200.0, 250.0, 300.0)     # mTorr; illustrative, LU16's pressures are not known to this review
c_p = [centre(RATE_PER_MTORR * q) for q in P_EXT]
slope_ext, c_ext = np.polyfit(P_EXT, c_p, 1)
out("   pressure (mTorr):       " + "  ".join(f"{q:6.0f}" for q in P_EXT))
out("   dip centre - nu0 (kHz): " + "  ".join(f"{c:+6.1f}" for c in c_p))
out(f"   straight line through these: {c_ext:+.1f} kHz at zero pressure, slope {slope_ext:+.3f} kHz/mTorr "
    f"(the model's true zero-pressure value is {centre(0.0):+.1f}).")
out("   So in this model a measured 'pressure shift' of the dip contains about "
    f"{1e3 * slope_ext / 1e3:+.2f} MHz/Torr that is not a collisional shift,")
out(f"   and the extrapolated frequency is still {c_ext:.0f} kHz above nu0, {c_ext / delta:.2f} delta.")

# ---------------------------------------------------------------- 3d. LU16's own procedure, as read by the owner
# Added at the end of the run.  While this review ran, the project owner read LU16 and recorded what it says in
# reviews/RV4/LU16_reading.md (commit e029917): cells at 100, 150 and 200 mTorr; line centre extrapolated to zero
# light power, then linearly to zero pressure; pressure broadening 48.2(4.8) MHz/Torr; pressure shift of the dip
# 633(173) kHz/Torr; no recoil correction.  That file is a single transcription by the owner; this review cannot
# verify it (the paper is not open).  Task RV4 will compute the shift properly; here the model above is only
# evaluated for those pressures.
out("")
out("3d. The model evaluated for LU16's procedure as the owner read it (reviews/RV4/LU16_reading.md; not verified here)")
P_LU16 = (100.0, 150.0, 200.0)                  # mTorr
BROAD_LU16 = 48.2e3                             # Hz of width (FWHM) per mTorr
RATE_LU16 = math.pi * BROAD_LU16                # loss rate per mTorr if all of the broadening is loss from the velocity class
SHIFT_LU16 = (0.633, 0.173)                     # MHz/Torr, measured pressure shift of the dip centre (the reading gives no sign)
LU16_PROC = {}
out(f"   cells at {', '.join(f'{q:.0f}' for q in P_LU16)} mTorr; loss rate {RATE_LU16:.3g} /s per mTorr from the broadening of 48.2 MHz/Torr")
out("   loss rate taken as      centres at the three pressures (kHz)    straight line to zero pressure    apparent shift (MHz/Torr)")
for label, fac in (("half of that", 0.5), ("all of the broadening", 1.0), ("twice that", 2.0)):
    cs = [centre(fac * RATE_LU16 * q) for q in P_LU16]
    sl, b0 = np.polyfit(P_LU16, cs, 1)
    LU16_PROC[label] = {"factor": fac, "centres_kHz": cs, "b_kHz": float(b0), "slope_MHz_per_Torr": float(sl)}
    out(f"   {label:22s}  " + "  ".join(f"{c:+7.1f}" for c in cs) + f"          {b0:+7.1f} kHz ({b0 / delta:.2f} delta)          {sl:+.2f}")
b_lu16 = LU16_PROC["all of the broadening"]["b_kHz"]
b_lo, b_hi = LU16_PROC["twice that"]["b_kHz"], LU16_PROC["half of that"]["b_kHz"]
sl_mid = LU16_PROC["all of the broadening"]["slope_MHz_per_Torr"]
out(f"   So in this model LU16's printed frequency is high by b = {b_lu16:.0f} kHz ({b_lo:.0f} to {b_hi:.0f} for a loss rate twice or half as large).")
cs_mid = LU16_PROC["all of the broadening"]["centres_kHz"]
curv_mid = cs_mid[1] - 0.5 * (cs_mid[0] + cs_mid[2])
out(f"   LU16's measured pressure shift is {SHIFT_LU16[0]:.3f}({1e3 * SHIFT_LU16[1]:.0f}) MHz/Torr; the reading gives no sign.  The model says {sl_mid:+.2f} MHz/Torr")
out(f"   of the dip's motion with pressure is not a collisional shift ({abs(sl_mid) / SHIFT_LU16[0]:.2f} of the measured size).  The collisional")
out(f"   shift would then be {SHIFT_LU16[0] - sl_mid:+.2f}({SHIFT_LU16[1]:.2f}) MHz/Torr if the measured centre rises with pressure, {-SHIFT_LU16[0] - sl_mid:+.2f}({SHIFT_LU16[1]:.2f}) if it falls.")
out("   For comparison, the two-photon 3D lines have +0.927(92) (HU18, singlet) and 0.4(3) (DO97) MHz/Torr; other")
out(f"   lower levels, so no test.  Three pressures cannot show the model's curvature: the middle point lies {abs(curv_mid):.1f} kHz")
out("   off the straight line through the outer two.")
out("   The model has no coherences and no detection geometry, and treats all broadening as loss.  RV4 does this properly.")
# The same with the loss shared unequally between the two levels.  The measured broadening only fixes the sum of
# the two loss rates plus dephasing: f_a + f_b <= 2 in units of the equal-share rate.  (Impact picture: a collision
# that takes an atom out of its level or velocity class also ends its optical coherence, so it broadens the line.)
def centre2(gc_a, gc_b):
    ga, gb = 1 / TAU_A, 1 / TAU_B
    hole, upper = 1 / (ga + gc_a), 1 / (gb + gc_b)
    refill = beta * gb / ((gb + gc_b) * (ga + gc_a))
    return delta * (hole - upper) / (hole - refill + upper)
assert abs(centre2(3e7, 3e7) - centre(3e7)) < 1e-9
SPLIT = {}
out("   The same with the loss shared unequally (f_a for the lower level, f_b for the upper; equal share = 1, 1):")
out("      f_a   f_b     straight line to zero pressure (kHz)    apparent shift (MHz/Torr)")
for fa, fb in ((1.0, 1.0), (2.0, 0.0), (1.5, 0.5), (0.5, 1.5), (0.0, 2.0), (0.5, 0.5), (0.0, 0.0), (2.0, 2.0), (4.0, 0.0)):
    cs = [centre2(fa * RATE_LU16 * q, fb * RATE_LU16 * q) for q in P_LU16]
    sl, b0 = np.polyfit(P_LU16, cs, 1)
    SPLIT[f"{fa:g},{fb:g}"] = {"b_kHz": float(b0), "slope_MHz_per_Torr": float(sl), "centres_kHz": cs}
    out(f"      {fa:3.1f}   {fb:3.1f}        {b0:+7.1f}   ({b0 / delta:.2f} delta)                    {sl:+.2f}")
in_bound = [v["b_kHz"] for k, v in SPLIT.items() if sum(float(t) for t in k.split(",")) <= 2.0]
out(f"   Within the bound set by the measured broadening (f_a + f_b <= 2) the straight line ends between {min(in_bound):.0f} and {max(in_bound):.0f} kHz.")
out(f"   It stays above {min(v['b_kHz'] for v in SPLIT.values()):.0f} kHz in every row.  The displacement is positive (printed frequency too high) because the lower")
out("   level lives seven times longer than the upper one; collisions that empty the lower level reduce it.")

# What the owner's reading says about the budget: one 26 kHz "statistical" line, no line for the pressure extrapolation.
# A straight line through three equally weighted points at 100, 150, 200 mTorr has
# u(intercept) = u(slope) * sqrt(mean(p^2)); with u(slope) = 173 kHz/Torr this is what the intercept alone costs.
p_arr = np.array(P_LU16)
u_int_lu16 = 1e3 * SHIFT_LU16[1] * 1e-3 * math.sqrt(float(np.mean(p_arr**2)))      # kHz
corr_lu16 = [1e3 * SHIFT_LU16[0] * 1e-3 * q for q in (P_LU16[0], P_LU16[-1])]       # kHz, size of the pressure correction
LU16_BUDGET = {"curvature_mid_kHz": curv_mid, "apparent_slope_over_measured": abs(sl_mid) / SHIFT_LU16[0],
               "u_intercept_from_slope_kHz": u_int_lu16, "pressure_correction_kHz": corr_lu16,
               "statistical_line_kHz": 26.0, "total_kHz": 28.0, "width_zero_MHz": (18.5, 0.8), "natural_width_MHz": 11.2}
out(f"   Budget check.  A straight line through three equal-weight points at these pressures with a slope known to")
out(f"   {1e3 * SHIFT_LU16[1]:.0f} kHz/Torr has an intercept uncertainty of {u_int_lu16:.1f} kHz.  LU16's 'statistical' line is 26 kHz.  So that line")
out(f"   is the statistical error of the pressure extrapolation (the owner reads it the same way).  The correction it")
out(f"   carries is {corr_lu16[0]:.0f} to {corr_lu16[1]:.0f} kHz, {corr_lu16[0] / 28:.1f} to {corr_lu16[1] / 28:.1f} times the total uncertainty of 28 kHz; nothing is budgeted")
out(f"   for the straight-line model, for the power extrapolation or for the line shape.  The width at zero power and")
out(f"   pressure is 18.5(8) MHz against a natural 11.2: {18.5 - 11.2:.1f} MHz ({100 * (18.5 / 11.2 - 1):.0f}%) of the width has no stated cause.")
out(f"   The recoil doublet is {2 * delta / 1e3:.2f} MHz wide and cannot be that cause.  The centre is quoted to about 1/{round(18.5e3 / 28, -1):.0f} of the width.")

# ---------------------------------------------------------------- 4. consequences
out("")
out("4. If LU16's printed frequency were the dip centre with no recoil correction, and the true frequency lower by b")
rowC25 = AN["anchors"]["C25 (direct, QDT extrapolation)"]
x_lu, u_lu = float(rowC25["x_LU16"][0]), float(Fraction(rowC25["x_LU16"][1]))
x_do, u_do = float(rowC25["x_DO97"][0]), float(rowC25["x_DO97"][1])
x_hu, u_hu = float(rowC25["x_HU18"][0]), float(rowC25["x_HU18"][1])
u_c25 = float(rowC25["u"])
# leave the common anchor uncertainty out of the three-way fit
u_lu0 = math.sqrt(max(u_lu**2 - u_c25**2, 0.0))
u_do0 = math.sqrt(max(u_do**2 - u_c25**2, 0.0))
u_hu0 = math.sqrt(max(u_hu**2 - u_c25**2, 0.0))
iv = float(AN["interval"]["th_minus_exp"])
u_iv = float(AN["interval"]["u"])
out(f"   {'b (kHz)':>44s} {'interval th-exp (MHz)':>24s} {'x(LU16) (MHz)':>18s} {'common x, 3 meas.':>22s} {'chi^2 (2 dof)':>14s}")
CONS = {}
for label, b in (("none (as published)", 0.0), ("0.5 delta", 0.5 * delta), ("delta", delta),
                 ("model, gamma_c = 3e7", centre(3e7)), ("model, gamma_c = 0", centre(0.0)),
                 ("extrapolated in pressure", c_ext),
                 ("delta already taken off, 3e7", centre(3e7) - delta),
                 ("delta already taken off, 0", centre(0.0) - delta),
                 ("delta already taken off, extrapolated", c_ext - delta),
                 ("LU16's procedure (owner's reading)", b_lu16),
                 ("same, twice the loss rate", b_lo),
                 ("same, half the loss rate", b_hi)):
    bm = b / 1e3
    xl = x_lu + bm
    w = [1 / u_lu0**2, 1 / u_do0**2, 1 / u_hu0**2]
    xs = [xl, x_do, x_hu]
    xb = sum(a * c for a, c in zip(xs, w)) / sum(w)
    chi2 = sum((a - xb) ** 2 * c for a, c in zip(xs, w))
    CONS[label] = {"b_kHz": b, "interval_th_minus_exp": iv - bm, "x_LU16": xl, "x_common": xb,
                   "u_common": math.sqrt(1 / sum(w)), "chi2": chi2}
    out(f"   {label + f' = {b:.0f}':>44s} {iv - bm:+12.3f} ({u_iv:.3f})     {xl:+.3f} ({u_lu0:.3f})   "
        f"{xb:+.3f} ({math.sqrt(1 / sum(w)):.3f})     {chi2:8.2f}")
out("   (x is the common shift of the 3D theory asked for by the data; published theory x = 0(0.023),")
out("    the lead x = +0.118 or +0.100; the anchor's 0.006 is common to the three and left out.)")
out("   The three rows 'delta already taken off': if LU16 did subtract one full delta, the model says the printed value is off by the")
out("   difference between the dip centre and delta, which can have either sign.  At the precursor's pressure it")
out("   makes the conflict larger; after an extrapolation to zero pressure it is small.  So the recoil structure is a")
out("   systematic of up to 0.2 MHz unless the doublet was modelled; it removes the conflict only if no correction,")
out("   or a partial one, was applied.")
U_Y20 = 0.023                                    # Y20's own uncertainty of the 3D levels, common to the three
LEAD = {"RV1 model (P-038)": (0.100, 0.0), "complete potential (P-056)": (0.118, 0.007)}
SIG = {}
out("   The model's rows for LU16's own procedure, against the three theories (sigma; theory's 0.023 included / left out):")
for label in ("LU16's procedure (owner's reading)", "same, twice the loss rate", "same, half the loss rate"):
    c = CONS[label]
    row = {}
    txt = []
    for name, (xv, ux) in (("published, x = 0", (0.0, 0.0)),) + tuple(LEAD.items()):
        d = c["x_common"] - xv
        s_with = d / math.sqrt(c["u_common"] ** 2 + ux**2 + U_Y20**2)
        s_wo = d / math.sqrt(c["u_common"] ** 2 + ux**2)
        row[name] = {"x": xv, "sigma_with_theory": s_with, "sigma_without_theory": s_wo}
        txt.append(f"x = {xv:+.3f}: {s_with:+.1f} / {s_wo:+.1f}")
    SIG[label] = row
    out(f"     {label:36s} common x {c['x_common']:+.3f}({c['u_common']:.3f}), chi^2 {c['chi2']:.1f}:   " + ";   ".join(txt))
out("   This was a what-if when the table was first written.  The owner has since read LU16: it applies no recoil")
out("   correction (reviews/RV4/LU16_reading.md).  The last three rows of the table are the model for LU16's own procedure.")

# ---------------------------------------------------------------- 5. a test inside LU16's own line list
out("")
out("5. The same model for the other 2 3P_J - 3 3D_J' lines of LU16: the displacement depends on the line")
out("   The refilling term is proportional to the fraction beta of upper-level decays that return to the same lower level")
out("   (exact LS algebra).  So the dip centres of different lines are displaced by different amounts, and intervals")
out("   formed from LU16's own lines would be off by the differences.  The 2 3P intervals are known to about 1 kHz from")
out("   other experiments, the 3 3D intervals to a few kHz from theory.  This can be checked by anyone who has the paper.")


def branching(J, Jp):
    """Fraction of 3 3D_J decays that go to 2 3P_Jp (LS coupling, exact)."""
    tot = sum((2 * q + 1) * wigner_6j(2, J, 1, q, 1, 1) ** 2 for q in (0, 1, 2) if abs(J - q) <= 1)
    return sp.nsimplify((2 * Jp + 1) * wigner_6j(2, J, 1, Jp, 1, 1) ** 2 / tot)


def centre_beta(b, gamma_c):
    ga, gb = 1 / TAU_A, 1 / TAU_B
    hole, upper = 1 / (ga + gamma_c), 1 / (gb + gamma_c)
    refill = float(b) * gb / ((gb + gamma_c) * (ga + gamma_c))
    return delta * (hole - upper) / (hole - refill + upper)


LINE_LIST = [(0, 1), (1, 1), (2, 1), (1, 2), (2, 2), (2, 3)]         # (J of 2 3P, J of 3 3D)
BETA = {ln: branching(ln[1], ln[0]) for ln in LINE_LIST}
assert BETA[(0, 1)] == branch[0] and BETA[(1, 2)] == sp.Rational(3, 4) and BETA[(2, 3)] == 1
assert abs(centre_beta(BETA[(0, 1)], 3e7) - centre(3e7)) < 1e-9
GC = (0.0, 1e7, 3e7, 1e8)
out("   line 2 3P_J - 3 3D_J'    beta     displacement of the dip centre (kHz) for gamma_c = " + ", ".join(f"{g:.0e}" for g in GC) + " /s")
LINES5 = {}
for ln in LINE_LIST:
    cs = [centre_beta(BETA[ln], g) for g in GC]
    LINES5[f"2 3P{ln[0]} - 3 3D{ln[1]}"] = {"beta": str(BETA[ln]), "centre_kHz": cs}
    out(f"        P{ln[0]} - D{ln[1]}           {str(BETA[ln]):>5s}      " + "   ".join(f"{c:+8.1f}" for c in cs))
out("   errors that follow for intervals built from these lines (kHz, same four values of gamma_c):")
INTERVALS5 = {}
for name, la, lb in (("2 3P0 - 2 3P1 from (P0-D1) - (P1-D1)", (0, 1), (1, 1)),
                     ("2 3P1 - 2 3P2 from (P1-D1) - (P2-D1)", (1, 1), (2, 1)),
                     ("2 3P1 - 2 3P2 from (P1-D2) - (P2-D2)", (1, 2), (2, 2)),
                     ("3 3D1 - 3 3D2 from (P1-D1) - (P1-D2)", (1, 1), (1, 2)),
                     ("3 3D1 - 3 3D2 from (P2-D1) - (P2-D2)", (2, 1), (2, 2))):
    ds = [centre_beta(BETA[la], g) - centre_beta(BETA[lb], g) for g in GC]
    INTERVALS5[name] = ds
    out(f"        {name}:   " + "   ".join(f"{d:+7.1f}" for d in ds))
out("   The numbers are model estimates.  The pattern is the point: the two routes to the same interval disagree with")
out("   each other, and the closed line P2 - D3 is displaced most.  If LU16's line list reproduces the known intervals")
out("   to its 28 kHz on every route, the recoil structure was either handled or is smaller than this model says.")

if __name__ == "__main__":
    (HERE / "rv3_recoil_output.txt").write_text("\n".join(lines) + "\n")
    (HERE / "rv3_recoil.json").write_text(json.dumps({
        "delta_kHz": delta, "delta_scaled_from_H24_kHz": delta_a, "branching_3D1_to_2P0": str(branch[0]),
        "tau_lower_ns": TAU_A * 1e9, "tau_upper_ns": TAU_B * 1e9, "model_centre_kHz_by_gamma_c": MODEL,
        "numerical_centre_kHz_by_gamma_c": NUM,
        "what_if": CONS, "pressure_extrapolation": {"pressures_mTorr": list(P_EXT), "centres_kHz": c_p,
                                                    "intercept_kHz": float(c_ext), "slope_kHz_per_mTorr": float(slope_ext)},
        "LU16_procedure_owner_reading": LU16_PROC, "LU16_procedure_split": SPLIT, "LU16_budget_check": LU16_BUDGET,
        "LU16_procedure_significance": SIG,
        "lines": LINES5, "interval_errors_kHz_by_gamma_c": INTERVALS5,
        "gamma_c_values": list(GC)}, indent=1))
