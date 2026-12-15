#!/usr/bin/env python3
"""RV3 items 2, 4 and 5: the 3D comparison across anchors, the anchor-free interval,
the shift each measurement asks for, and the consistency fits.

Arithmetic on published numbers (exact Decimal sums).  Uncertainties are the authors' own,
combined in quadrature: ESTIMATES, as in RV2.  "th - exp" is E_I(theory) - E_I(experiment), MHz.
A common shift x is added to E_I(theory) of both 3D levels: x = 0 is the published theory (Y20),
x = +0.118 is the complete long-range retardation potential (claim P-056, task N1),
x = +0.100 is RV1's model (claim P-038).

Inputs: the blind transcription rv3_inputs_blind.json (item 1), plus the further anchor
values listed in EXTRA below, each with its source.

Usage:  python reviews/RV3/rv3_anchors.py
Output: rv3_anchors_output.txt, rv3_anchors.json
"""
import json
import math
import pathlib
from decimal import Decimal as D

HERE = pathlib.Path(__file__).resolve().parent
BLIND = json.loads((HERE / "rv3_inputs_blind.json").read_text())["inputs"]


def val(key):
    e = BLIND[key]
    if "u" in e and e["u"] is not None:
        u = D(e["u"])
    else:
        u = (D(e["u_stat"]) ** 2 + D(e["u_sys"]) ** 2).sqrt().quantize(D("0.00001"))
    return D(e["value"]), u


C25 = val("C25_EI_2_3S1_exp")
H24 = val("H24_nu_2_3S1_2_3P0")
LU16 = val("LU16_nu_2_3P0_3_3D1")
DO97 = val("DO97_nu_2_3S1_3_3D1")
HU18 = val("HU18_nu_2_1S0_3_1D2")
RE18 = val("RE18_nu_2_3S1_2_1S0")
CL21 = val("CL21_EI_2_1S0_exp")
T3 = val("Y20_EI_3_3D1_theory")
T1 = val("Y20_EI_3_1D2_theory")
IV = val("Y20_interval_3_1D2_3_3D1_theory")


def q(*us):
    return D(math.sqrt(sum(float(u) ** 2 for u in us))).quantize(D("0.0001"))


# Further anchor values.  (value, u, source).  u combines stat and sys in quadrature where both are printed.
EXTRA = {
    # E_I(2 1S0), direct singlet determinations
    "S_CL21_original": ("960332040.491", "0.032", "Clausen 2021, PRL 127, 093001, abstract (as in RV2)"),
    "S_CL21_corrected": ("960332040.501", "0.032",
                         "Clausen, ETH dissertation No. 31047 (doi:10.3929/ethz-b-000738770), Table 3.3 footnote a: "
                         "the 2021 value used the wrong mass-corrected Rydberg constant; also arXiv:2510.17495v2 and "
                         "arXiv:2606.00814v1 print 742.650(32) = this value + RE18"),
    "S_D25_average": ("960332040.547", str(q(D("0.009"), D("0.020"))),
                      "Drake et al., arXiv:2510.17495v2, singlet table, weighted average 960 332 040.547(9); "
                      "the sys 20 kHz is the one printed there for the derived 2 3S1 value"),
    "S_D26_average": ("960332040.532", "0.021", "arXiv:2606.00814v1, table:results_singlet, weighted average"),
    "S_Chi26": ("960332040.533", str(q(D("0.010"), D("0.020"))),
                "Chi et al., arXiv:2606.04768v2, tab:ionization_comparison, weighted average 960 332 040.533(10)stat(20)sys"),
    # E_I(2 3S1), direct triplet determinations
    "T_D25_average": ("1152842742.7247", str(q(D("0.0078"), D("0.0025"))),
                      "arXiv:2510.17495v2, triplet table, weighted average 742.7247(78)stat(25)sys"),
    "T_D26_average": ("1152842742.727", "0.011", "arXiv:2606.00814v1, table:results_triplet, weighted average"),
    "T_Chi26": ("1152842742.7274", str(q(D("0.0053"), D("0.0025"))),
                "arXiv:2606.04768v2, tab:ionization_comparison, weighted average 742.7274(53)stat(25)sys"),
    # E_I(2 3S1) from the n = 8 measurement
    "T_WW25": ("1152842742.652", "0.054",
               "Wu and Wang, PRA 111, 052809 (2025): 2 3S1 - 8 3D1 = 1 101 410 219.422(54) MHz (abstract), plus "
               "Y20's E_I(8 3D1) = 51 432 523.2304(20); the sum is also printed in arXiv:2606.00814v1"),
}
X = {v: (D(a), D(b), c) for v, (a, b, c) in EXTRA.items()}

LEADS = [("published", D("0")), ("RV1 model", D("0.100")), ("complete potential", D("0.118"))]
lines = []


def out(s=""):
    lines.append(s)
    print(s)


def fm(x, nd=4):
    return f"{float(x):+.{nd}f}"


out("RV3: the 3D comparison across anchors (MHz).  Estimates: authors' uncertainties in quadrature.")
out("=" * 96)

# ----------------------------------------------------------------------------------------------
# 1. anchor-free statements
# ----------------------------------------------------------------------------------------------
out("1. Statements that need no ionization-energy anchor")
iv_exp = HU18[0] + RE18[0] - H24[0] - LU16[0]
u_iv = q(HU18[1], RE18[1], H24[1], LU16[1])
iv_exp_do = HU18[0] + RE18[0] - DO97[0]
u_iv_do = q(HU18[1], RE18[1], DO97[1])
U_IV_REVIEW = D("0.011")      # this review's estimate of the interval's theory uncertainty (item 3; a judgment)
out(f"   3 1D2 - 3 3D1 interval, experiment = HU18 + RE18 - H24 - LU16 = {iv_exp} ({u_iv})")
out(f"       theory (Y20) {IV[0]} ({IV[1]});  theory - experiment = {fm(IV[0] - iv_exp)}"
    f"  [{float(IV[0] - iv_exp) / float(q(u_iv, IV[1])):.1f} sigma with Y20's {IV[1]}; "
    f"{float(IV[0] - iv_exp) / float(q(u_iv, U_IV_REVIEW)):.1f} sigma with this review's {U_IV_REVIEW} for the interval; "
    f"{float(IV[0] - iv_exp) / float(u_iv):.1f} sigma on the experimental uncertainty alone]")
out(f"   the same with DO97 in place of H24 + LU16:             = {iv_exp_do} ({u_iv_do});  "
    f"theory - experiment = {fm(IV[0] - iv_exp_do)}  [{float(IV[0] - iv_exp_do) / float(q(u_iv_do, IV[1])):.1f} sigma]")
same = LU16[0] + H24[0] - DO97[0]
u_same = q(LU16[1], H24[1], DO97[1])
out(f"   two routes to the same interval 2 3S1 - 3 3D1:  (LU16 + H24) - DO97 = {fm(same)} ({u_same})  "
    f"[{float(same) / float(u_same):.1f} sigma]")
out("   A shift common to both 3D levels (the lead) cancels in all three lines.")

# ----------------------------------------------------------------------------------------------
# 2. the shift x each measurement asks for, per anchor
# ----------------------------------------------------------------------------------------------
out("")
out("2. The common shift x that each measurement asks for:  x = E_I(experiment) - E_I(published theory)")
out("   (uncertainty: experiment and anchor only; Y20's theory uncertainty, 0.023 and 0.019, is common to a level's routes)")
ANCH_T = [("C25 (direct, QDT extrapolation)", C25[0], C25[1]),
          ("D25 triplet average (ab initio Rydberg nP)", X["T_D25_average"][0], X["T_D25_average"][1]),
          ("D26 triplet average", X["T_D26_average"][0], X["T_D26_average"][1]),
          ("Chi 2026 triplet", X["T_Chi26"][0], X["T_Chi26"][1]),
          ("CL21 corrected + RE18", X["S_CL21_corrected"][0] + RE18[0], q(X["S_CL21_corrected"][1], RE18[1])),
          ("CL21 original + RE18", X["S_CL21_original"][0] + RE18[0], q(X["S_CL21_original"][1], RE18[1])),
          ("D25 singlet average + RE18", X["S_D25_average"][0] + RE18[0], q(X["S_D25_average"][1], RE18[1])),
          ("D26 singlet average + RE18", X["S_D26_average"][0] + RE18[0], q(X["S_D26_average"][1], RE18[1])),
          ("Chi 2026 singlet + RE18", X["S_Chi26"][0] + RE18[0], q(X["S_Chi26"][1], RE18[1])),
          ("WW25 (2 3S1 - 8 3D1 + Y20 8 3D1)", X["T_WW25"][0], X["T_WW25"][1])]
# weighted mean of the two direct experimental determinations, with a Birge factor
w1, w2 = 1 / float(C25[1]) ** 2, 1 / float(ANCH_T[4][2]) ** 2
wm = (float(C25[0] - D("1152842742")) * w1 + float(ANCH_T[4][1] - D("1152842742")) * w2) / (w1 + w2)
chi2_anch = (float(C25[0] - ANCH_T[4][1])) ** 2 / (float(C25[1]) ** 2 + float(ANCH_T[4][2]) ** 2)
u_wm = math.sqrt(1 / (w1 + w2)) * max(1.0, math.sqrt(chi2_anch))
ANCH_T.append(("weighted mean of C25 and CL21corr+RE18, Birge-scaled",
               D("1152842742") + D(wm).quantize(D("0.0001")), D(u_wm).quantize(D("0.0001"))))
out(f"   tension between the two direct determinations of E_I(2 3S1): C25 - (CL21 corrected + RE18) = "
    f"{fm(C25[0] - ANCH_T[4][1])} ({q(C25[1], ANCH_T[4][2])}), chi^2 = {chi2_anch:.2f}")
out("")
hdr = f"   {'anchor for E_I(2 3S1)':52s} {'E_I(2 3S1) - 1152842742':>24s}   {'x(LU16+H24)':>16s} {'x(DO97)':>16s} {'x(HU18+RE18)':>16s}"
out(hdr)
ROWS = {}
for name, a, ua in ANCH_T:
    x_lu = (a - H24[0] - LU16[0]) - T3[0]
    x_do = (a - DO97[0]) - T3[0]
    x_hu = (a - RE18[0] - HU18[0]) - T1[0]
    u_lu, u_do, u_hu = q(ua, H24[1], LU16[1]), q(ua, DO97[1]), q(ua, RE18[1], HU18[1])
    ROWS[name] = {"anchor": str(a), "u": str(ua), "x_LU16": [str(x_lu), str(u_lu)], "x_DO97": [str(x_do), str(u_do)],
                  "x_HU18": [str(x_hu), str(u_hu)]}
    out(f"   {name:52s} {str(a - D('1152842742')):>12s} ({str(ua):>6s})     "
        f"{fm(x_lu)} ({u_lu})  {fm(x_do)} ({u_do})  {fm(x_hu)} ({u_hu})")
out("   For the rows '+ RE18' the HU18 column is the purely singlet comparison E_I(2 1S0) - HU18 against theory.")

# ----------------------------------------------------------------------------------------------
# 3. th - exp and sigma per anchor and per lead
# ----------------------------------------------------------------------------------------------
out("")
out("3. th - exp in sigma (experiment, anchor and Y20's theory uncertainty in quadrature), for x = 0 / +0.100 / +0.118")
out(f"   {'anchor':52s} {'3 3D1 via LU16+H24':>24s} {'3 3D1 via DO97':>24s} {'3 1D2 via HU18':>24s}")
SIG = {}
for name, a, ua in ANCH_T:
    r = ROWS[name]
    cells = []
    SIG[name] = {}
    for key, th_u in (("x_LU16", T3[1]), ("x_DO97", T3[1]), ("x_HU18", T1[1])):
        xv, xu = D(r[key][0]), D(r[key][1])
        tot = q(xu, th_u)
        z = [float(-xv + lead) / float(tot) for _, lead in LEADS]
        SIG[name][key] = {"th_minus_exp_x0": str(-xv), "u_total": str(tot), "z": z}
        cells.append(f"{z[0]:+5.1f} /{z[1]:+5.1f} /{z[2]:+5.1f}")
    out(f"   {name:52s} {cells[0]:>24s} {cells[1]:>24s} {cells[2]:>24s}")

# ----------------------------------------------------------------------------------------------
# 4. consistency fits with the C25 anchor
# ----------------------------------------------------------------------------------------------
out("")
out("4. One common shift x for all three measurements (C25 anchor; the anchor's 6 kHz is common and left out)")
meas = {"LU16+H24": (float(ROWS[ANCH_T[0][0]]["x_LU16"][0]), float(q(H24[1], LU16[1]))),
        "DO97": (float(ROWS[ANCH_T[0][0]]["x_DO97"][0]), float(DO97[1])),
        "HU18+RE18": (float(ROWS[ANCH_T[0][0]]["x_HU18"][0]), float(q(RE18[1], HU18[1])))}


def fit(keys):
    w = {k: 1 / meas[k][1] ** 2 for k in keys}
    xb = sum(meas[k][0] * w[k] for k in keys) / sum(w.values())
    ub = math.sqrt(1 / sum(w.values()))
    chi2 = sum((meas[k][0] - xb) ** 2 * w[k] for k in keys)
    return xb, ub, chi2, len(keys) - 1


FITS = {}
for keys in (["LU16+H24", "DO97", "HU18+RE18"], ["LU16+H24", "DO97"], ["DO97", "HU18+RE18"], ["LU16+H24", "HU18+RE18"]):
    xb, ub, chi2, dof = fit(keys)
    FITS[" & ".join(keys)] = [xb, ub, chi2, dof]
    out(f"   {' & '.join(keys):34s} x = {xb:+.4f} ({ub:.4f}),  chi^2 = {chi2:5.2f} for {dof} dof")
out("   (the published theory allows x = 0 within 0.023; the lead is x = +0.118 or +0.100)")

# what each hypothesis asks of each measurement
out("")
out("5. What each reading asks of each measurement (C25 anchor): the error it must have, in its own sigma")
out(f"   {'reading':34s} {'LU16+H24 (0.028)':>20s} {'DO97 (0.056)':>20s} {'HU18 (0.013)':>20s}")
ASK = {}
for label, lead in LEADS:
    cells = []
    ASK[label] = {}
    for k in ("LU16+H24", "DO97", "HU18+RE18"):
        d = meas[k][0] - float(lead)          # measured x minus true x = error of E_I(exp); frequency error is -d
        ASK[label][k] = [d, d / meas[k][1]]
        cells.append(f"{d:+.3f} = {d / meas[k][1]:+5.1f} s")
    out(f"   {label + ' (x = ' + str(lead) + ')':34s} {cells[0]:>20s} {cells[1]:>20s} {cells[2]:>20s}")
out("   Sign: a negative entry means the measured transition frequency is too high.")
out("   Y20's theory uncertainty (0.023, 0.019; common to all three to a good approximation) is not included here.")

# the quantum-interference correction proposed for DO97
out("")
out("6. DO97 with the quantum-interference correction proposed in arXiv:2103.14365v4 (frequency lowered by 0.009 to 0.027)")
for corr in (D("0.009"), D("0.027")):
    x_do = float(ROWS[ANCH_T[0][0]]["x_DO97"][0]) + float(corr)
    out(f"   correction -{corr} MHz on the frequency: x(DO97) = {x_do:+.3f} (0.056);  "
        f"against x = 0: {x_do / float(q(DO97[1], C25[1], T3[1])):+.1f} sigma;  against x = +0.118: "
        f"{(x_do - 0.118) / float(q(DO97[1], C25[1], T3[1])):+.1f} sigma")

# illustrative odds
out("")
out("7. Illustrative odds from the three 3D measurements alone (a judgment aid, not a result)")
out("   Reading A: x = 0 (theory uncertainty 0.023), LU16 and DO97 sound, HU18 has an unknown extra error.")
out("   Reading B: x = +0.118 (remaining theory uncertainty 0.020), HU18 and DO97 sound, LU16 has an unknown extra error.")
out("   The unknown error is taken as Gaussian with standard deviation s_bad; the anchor's 0.006 is included.")


def gauss(d, s):
    return math.exp(-0.5 * (d / s) ** 2) / (s * math.sqrt(2 * math.pi))


ODDS = {}
for s_bad in (0.10, 0.15, 0.30):
    for do_corr in (0.0, 0.018):
        xl, xd, xh = meas["LU16+H24"][0], meas["DO97"][0] + do_corr, meas["HU18+RE18"][0]
        a = 0.006
        LA = gauss(xl, math.hypot(meas["LU16+H24"][1], math.hypot(a, 0.023))) * \
            gauss(xd, math.hypot(meas["DO97"][1], math.hypot(a, 0.023))) * \
            gauss(xh, math.hypot(s_bad, 0.023))
        LB = gauss(xh - 0.118, math.hypot(meas["HU18+RE18"][1], math.hypot(a, 0.020))) * \
            gauss(xd - 0.118, math.hypot(meas["DO97"][1], math.hypot(a, 0.020))) * \
            gauss(xl - 0.118, math.hypot(s_bad, 0.020))
        ODDS[f"s_bad={s_bad},DO97corr={do_corr}"] = LB / LA
        out(f"   s_bad = {s_bad:.2f}, DO97 correction {do_corr:.3f}:  likelihood(B) / likelihood(A) = {LB / LA:.2f}")
out("   (theory errors are treated as independent between the routes, which slightly overstates both likelihoods alike)")

# ----------------------------------------------------------------------------------------------
# 8. the n = 8 measurement and the sizes quoted in the report
# ----------------------------------------------------------------------------------------------
out("")
out("8. The same laboratory's two-photon measurement at n = 8 (WW25), and sizes quoted in the report")
d_ww = X["T_WW25"][0] - C25[0]
u_ww = q(X["T_WW25"][1], C25[1])
out(f"   E_I(2 3S1) from WW25 minus C25 = {fm(d_ww, 3)} ({u_ww})  [{float(d_ww) / float(u_ww):+.1f} sigma];  "
    f"minus (CL21 corrected + RE18) = {fm(X['T_WW25'][0] - ANCH_T[4][1], 3)} ({q(X['T_WW25'][1], ANCH_T[4][2])})")
for n in (4, 5, 8):
    out(f"   the lead scaled as 1/n^3 from +0.118 at n = 3: n = {n}: {0.118 * 27 / n**3:+.4f} MHz (a rough scaling, not a computed value)")
SIZES = {
    "HU18: its 13 kHz as a fraction of its zero-pressure, zero-power line width 11.21 MHz": 0.013 / 11.21,
    "LU16: its 28 kHz as a fraction of the 33 MHz zero-intensity width of the 2015 precursor (arXiv:1504.04968v1)": 0.028 / 33,
    "DO97: its 56 kHz as a fraction of its zero-pressure width 11.33 MHz": 0.056 / 11.33,
}
for k, v in SIZES.items():
    out(f"   {k}: 1/{1 / v:.0f}")
out("   pressure shifts measured for the other two 3D lines: DO97 0.4(3) MHz/Torr (2 3S1 - 3 3D1), HU18 0.927(92) MHz/Torr (2 1S0 - 3 1D2).")
for coef in (0.4, 0.927):
    for p_ in (0.05, 0.2):
        out(f"      a coefficient of {coef} MHz/Torr at {p_} Torr is a shift of {coef * p_:.3f} MHz")
out("   LU16's own coefficient and pressures are not known to this review (its text is not open).")

if __name__ == "__main__":
    (HERE / "rv3_anchors_output.txt").write_text("\n".join(lines) + "\n")
    (HERE / "rv3_anchors.json").write_text(json.dumps({
        "interval": {"exp_LU16_route": str(iv_exp), "u": str(u_iv), "theory": str(IV[0]), "u_theory": str(IV[1]),
                     "th_minus_exp": str(IV[0] - iv_exp), "exp_DO97_route": str(iv_exp_do), "u_DO97_route": str(u_iv_do),
                     "th_minus_exp_DO97_route": str(IV[0] - iv_exp_do),
                     "LU16_plus_H24_minus_DO97": str(same), "u_same": str(u_same)},
        "anchors": ROWS, "sigmas": SIG, "fits": FITS, "asks": ASK, "odds_B_over_A": ODDS,
        "extra_sources": {k: v[2] for k, v in X.items()}}, indent=1))
