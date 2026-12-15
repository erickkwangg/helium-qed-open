#!/usr/bin/env python3
"""RV2: check the numbers quoted in REPORT.md against the output files of the RV2 scripts.

For each entry: the text as it stands in REPORT.md (it must occur there; line breaks and
indentation are ignored), the value it claims,
the value recomputed here from the JSON and text outputs, and a tolerance set by the rounding of
the quoted text.  Nothing new is computed; this guards the report against transcription slips.

Run:  python3 reviews/RV2/rv2_check_report.py      (a second)
"""
import json
import math
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPORT = (HERE / "REPORT.md").read_text()
REPORT_FLAT = " ".join(REPORT.split())      # line breaks and indentation do not count in the match
CMP = json.load(open(HERE / "rv2_3d_comparison_results.json"))
CP = json.load(open(HERE / "rv2_complete_potential.json"))
PR = json.load(open(HERE / "rv2_predictions.json"))
KX = json.load(open(HERE / "rv2_kernel_exact.json"))
CPTXT = (HERE / "rv2_complete_potential_output.txt").read_text()
A7M = float(CMP["alpha7m_MHz"])
R = {k: {kk: float(vv) for kk, vv in v.items()} for k, v in CMP["routes_3D1"].items()}
S = {k: {kk: float(vv) for kk, vv in v.items()} for k, v in CMP["singlet_3D2"].items()}
X = {k: (float(v["value"]), float(v["sigma"])) for k, v in CMP["inputs"].items()}
T = PR["tension"]
SH = PR["shift_EI_3D_MHz"]
OA = CP["orbital_averages_alpha7m"]

rA = R["A  C25 - DO97 (2^3S_1 - 3^3D_1, two-photon)"]
rB = R["B  C25 - H24 - LU16 (via 2^3P_0)"]
rBp = R["B' C25 - CP04 - LU16"]
rB0 = R["B0 C25 - Z17 - LU16 (superseded 2^3S-2^3P value)"]
cmb = {k: float(v) for k, v in CMP["combined_H24_with_th"].items()}
cmbx = {k: float(v) for k, v in CMP["combined_H24_exp_only"].items()}
q = math.hypot

rows = []


def chk(text, quoted, computed, tol):
    found = " ".join(text.split()) in REPORT_FLAT
    rows.append((text, quoted, computed, tol, found, abs(quoted - computed) <= tol))


# ---- section 1.2 and 1.6
chk("| **−0.0152** | 0.0608 |", -0.0152, rA["th_minus_exp"], 5e-5)
chk("| **−0.0152** | 0.0608 |", 0.0608, rA["sigma_quad"], 5e-5)
# the exact value is 0.04725 (an exact half in the fourth decimal, rounded half-up in the report)
chk("| **+0.0473** | 0.0367 |", 0.0473, rB["th_minus_exp"], 5.001e-5)
chk("| **+0.0473** | 0.0367 |", 0.0367, rB["sigma_quad"], 5e-5)
chk("| +0.0415 | 0.0368 |", 0.0415, rBp["th_minus_exp"], 5e-5)
chk("| −0.0080 | 0.0368 |", -0.0080, rB0["th_minus_exp"], 5e-5)
chk("U = 0.079 (A),\n  0.052 (B)", 0.079, rA["U_linear"], 5e-4)
chk("U = 0.079 (A),\n  0.052 (B)", 0.052, rB["U_linear"], 5e-4)
chk("**Combined th − exp = +0.035(35) MHz**", 0.035, cmb["mean"], 5e-4)
chk("**Combined th − exp = +0.035(35) MHz**", 0.035, cmb["sigma"], 5e-4)
chk("(experiment alone: (26))", 0.026, cmbx["sigma"], 5e-4)
chk("0.022 for the experimental values alone, **0.25** with the theory uncertainty included", 0.022, cmbx["rho"], 5e-4)
chk("0.022 for the experimental values alone, **0.25** with the theory uncertainty included", 0.25, cmb["rho"], 5e-3)
chk("χ² = 0.99 for 1 degree of freedom", 0.99, cmb["chi2_AB"], 5e-3)
lo, hi = [float(v) for v in CMP["allowed_level_shift_2sigma_H24_MHz"]]
chk("2σ range −0.034 to +0.104 MHz\n  = −0.25 to +0.76 α⁷m", -0.034, lo, 5e-4)
chk("2σ range −0.034 to +0.104 MHz\n  = −0.25 to +0.76 α⁷m", 0.104, hi, 5e-4)
chk("2σ range −0.034 to +0.104 MHz\n  = −0.25 to +0.76 α⁷m", -0.25, lo / A7M, 5e-3)
chk("2σ range −0.034 to +0.104 MHz\n  = −0.25 to +0.76 α⁷m", 0.76, hi / A7M, 5e-3)

tA, tB = T["3^3D_1 route A: C25 - DO97"], T["3^3D_1 route B: C25 - H24 - LU16"]
tC, tB0 = T["3^3D_1 A and B combined (correlation 0.25)"], T["3^3D_1 route B0 (superseded Z17; A1's number)"]
chk("| published (Y20) | 0 | −0.2σ | +1.3σ | **+1.0σ** | −0.2σ |", -0.2, tA["nsig_published"], 0.06)
chk("| published (Y20) | 0 | −0.2σ | +1.3σ | **+1.0σ** | −0.2σ |", 1.3, tB["nsig_published"], 0.05)
chk("| published (Y20) | 0 | −0.2σ | +1.3σ | **+1.0σ** | −0.2σ |", 1.0, tC["nsig_published"], 0.05)
chk("| published (Y20) | 0 | −0.2σ | +1.3σ | **+1.0σ** | −0.2σ |", -0.2, tB0["nsig_published"], 0.05)
chk("| + RV1's model | +0.100 | +1.4σ | +4.0σ | **+3.9σ** | +2.5σ |", 0.100, SH["model"], 5e-4)
chk("| + RV1's model | +0.100 | +1.4σ | +4.0σ | **+3.9σ** | +2.5σ |", 1.4, tA["nsig_model"], 0.05)
chk("| + RV1's model | +0.100 | +1.4σ | +4.0σ | **+3.9σ** | +2.5σ |", 4.0, tB["nsig_model"], 0.05)
chk("| + RV1's model | +0.100 | +1.4σ | +4.0σ | **+3.9σ** | +2.5σ |", 3.9, tC["nsig_model"], 0.05)
chk("| + RV1's model | +0.100 | +1.4σ | +4.0σ | **+3.9σ** | +2.5σ |", 2.5, tB0["nsig_model"], 0.05)
chk("| + complete potential (section 2) | +0.118 | +1.7σ | +4.5σ | **+4.4σ** | +3.0σ |", 0.118, SH["complete"], 5e-4)
chk("| + complete potential (section 2) | +0.118 | +1.7σ | +4.5σ | **+4.4σ** | +3.0σ |", 1.7, tA["nsig_complete"], 0.05)
chk("| + complete potential (section 2) | +0.118 | +1.7σ | +4.5σ | **+4.4σ** | +3.0σ |", 4.5, tB["nsig_complete"], 0.05)
chk("| + complete potential (section 2) | +0.118 | +1.7σ | +4.5σ | **+4.4σ** | +3.0σ |", 4.4, tC["nsig_complete"], 0.05)
chk("| + complete potential (section 2) | +0.118 | +1.7σ | +4.5σ | **+4.4σ** | +3.0σ |", 3.0, tB0["nsig_complete"], 0.05)
chk("| + its α⁷ term alone | −0.146 | −2.7σ | −2.7σ | **−3.2σ** | −4.2σ |", -0.146, SH["alpha7_only"], 5e-4)
chk("| + its α⁷ term alone | −0.146 | −2.7σ | −2.7σ | **−3.2σ** | −4.2σ |", -2.7, tA["nsig_a7_only"], 0.06)
chk("| + its α⁷ term alone | −0.146 | −2.7σ | −2.7σ | **−3.2σ** | −4.2σ |", -2.7, tB["nsig_a7_only"], 0.05)
chk("| + its α⁷ term alone | −0.146 | −2.7σ | −2.7σ | **−3.2σ** | −4.2σ |", -3.2, tC["nsig_a7_only"], 0.05)
chk("| + its α⁷ term alone | −0.146 | −2.7σ | −2.7σ | **−3.2σ** | −4.2σ |", -4.2, tB0["nsig_a7_only"], 0.05)
chk("tension with the model is 5.3σ", 5.3, (cmbx["mean"] + SH["model"]) / cmbx["sigma"], 0.06)
Ulin = cmbx["sigma"] + X["EI_3D1_th"][1]
chk("the combined U is 0.049 MHz and the\n  model misses by 2.8 U, the complete potential by 3.1 U", 0.049, Ulin, 5e-4)
chk("the combined U is 0.049 MHz and the\n  model misses by 2.8 U, the complete potential by 3.1 U", 2.8, (cmb["mean"] + SH["model"]) / Ulin, 0.05)
chk("the combined U is 0.049 MHz and the\n  model misses by 2.8 U, the complete potential by 3.1 U", 3.1, (cmb["mean"] + SH["complete"]) / Ulin, 0.05)
alt = [v for k, v in R.items() if k.startswith("B  [")]
chk("route B's th − exp runs from +0.028 to +0.103", 0.028, min(v["th_minus_exp"] for v in alt), 5e-4)
chk("route B's th − exp runs from +0.028 to +0.103", 0.103, max(v["th_minus_exp"] for v in alt), 5e-4)
ns = [(v["th_minus_exp"] + SH["complete"]) / v["sigma_quad"] for v in alt]
chk("potential is 3.4σ to 4.6σ", 3.4, min(ns), 0.05)
chk("potential is 3.4σ to 4.6σ", 4.6, max(ns), 0.05)
chk("moves route A from −0.015 to −0.028, towards the model, by 0.2σ", -0.028, rA["th_minus_exp"] - 0.0124, 5e-4)
chk("moves route A from −0.015 to −0.028, towards the model, by 0.2σ", 0.2, 0.0124 / rA["sigma_quad"], 0.05)
d2S = X["EI_2S3_C25"][0] - (X["EI_2S1_CL21"][0] + X["nu_2S3_2S1_RE18"][0])
chk("lower by 0.069(33)", 0.069, d2S, 6e-4)
chk("lower by 0.069(33)", 0.033, q(q(X["EI_2S3_C25"][1], X["EI_2S1_CL21"][1]), X["nu_2S3_2S1_RE18"][1]), 6e-4)

# ---- section 1.7
s1, s2, s3 = (T["3^1D_2: C25 - RE18 - HU18"], T["3^1D_2: CL21 - HU18"], T["3^1D_2: D26 E_I(2^1S_0) - HU18"])
chk("| C25 − RE18 − HU18 | −0.0955 | 0.0238 | **−4.0σ** | +0.2σ | **+0.9σ** |", -0.0955, s1["th_minus_exp"], 5e-5)
chk("| C25 − RE18 − HU18 | −0.0955 | 0.0238 | **−4.0σ** | +0.2σ | **+0.9σ** |", 0.0238, s1["sigma"], 5e-5)
chk("| C25 − RE18 − HU18 | −0.0955 | 0.0238 | **−4.0σ** | +0.2σ | **+0.9σ** |", -4.0, s1["nsig_published"], 0.05)
chk("| C25 − RE18 − HU18 | −0.0955 | 0.0238 | **−4.0σ** | +0.2σ | **+0.9σ** |", 0.2, s1["nsig_model"], 0.05)
chk("| C25 − RE18 − HU18 | −0.0955 | 0.0238 | **−4.0σ** | +0.2σ | **+0.9σ** |", 0.9, s1["nsig_complete"], 0.05)
chk("| CL21 − HU18 | −0.027 | 0.039 | −0.7σ | +1.9σ | +2.3σ |", -0.027, s2["th_minus_exp"], 5e-4)
chk("| CL21 − HU18 | −0.027 | 0.039 | −0.7σ | +1.9σ | +2.3σ |", 0.039, s2["sigma"], 5e-4)
chk("| CL21 − HU18 | −0.027 | 0.039 | −0.7σ | +1.9σ | +2.3σ |", -0.7, s2["nsig_published"], 0.05)
chk("| CL21 − HU18 | −0.027 | 0.039 | −0.7σ | +1.9σ | +2.3σ |", 1.9, s2["nsig_model"], 0.05)
chk("| CL21 − HU18 | −0.027 | 0.039 | −0.7σ | +1.9σ | +2.3σ |", 2.3, s2["nsig_complete"], 0.05)
chk("| D26's E_I(2¹S₀) − HU18 | −0.068 | 0.031 | −2.2σ | +1.0σ | +1.6σ |", -0.068, s3["th_minus_exp"], 5e-4)
chk("| D26's E_I(2¹S₀) − HU18 | −0.068 | 0.031 | −2.2σ | +1.0σ | +1.6σ |", -2.2, s3["nsig_published"], 0.05)
chk("| D26's E_I(2¹S₀) − HU18 | −0.068 | 0.031 | −2.2σ | +1.0σ | +1.6σ |", 1.0, s3["nsig_model"], 0.05)
chk("| D26's E_I(2¹S₀) − HU18 | −0.068 | 0.031 | −2.2σ | +1.0σ | +1.6σ |", 1.6, s3["nsig_complete"], 0.05)
nuB = X["nu_2S3_2P0_H24"][0] + X["nu_2P0_3D1_LU16"][0]
chk("DO97 direct 850.002(56) against H24 + LU16 = 850.064(28): −0.062(63), 1.0σ", -0.062, X["nu_2S3_3D1_DO97"][0] - nuB, 6e-4)
chk("DO97 direct 850.002(56) against H24 + LU16 = 850.064(28): −0.062(63), 1.0σ", 850.064, nuB - 786823000, 6e-4)
chk("DO97 direct 850.002(56) against H24 + LU16 = 850.064(28): −0.062(63), 1.0σ", 0.028, q(X["nu_2S3_2P0_H24"][1], X["nu_2P0_3D1_LU16"][1]), 6e-4)
u_cl = q(X["nu_2S3_3D1_DO97"][1], q(X["nu_2S3_2P0_H24"][1], X["nu_2P0_3D1_LU16"][1]))
chk("DO97 direct 850.002(56) against H24 + LU16 = 850.064(28): −0.062(63), 1.0σ", 0.063, u_cl, 6e-4)
sp = CMP["split_3D"]
d_int = float(sp["theory"]) - float(sp["exp_H24_LU16"])
u_int = q(float(sp["u_exp"]), X["split_3D_th"][1])
chk("**Theory − experiment = +0.142(39) MHz, 3.7σ.**", 0.142, d_int, 5e-4)
chk("**Theory − experiment = +0.142(39) MHz, 3.7σ.**", 0.039, u_int, 6e-4)
chk("**Theory − experiment = +0.142(39) MHz, 3.7σ.**", 3.7, d_int / u_int, 0.05)
chk("= 101 143.887(31)", 101143.887, float(sp["exp_H24_LU16"]), 5e-4)
chk("DO97 in place of H24 + LU16: +0.079(62)", 0.079, float(sp["theory"]) - float(sp["exp_DO97"]), 6e-4)
chk("DO97 in place of H24 + LU16: +0.079(62)", 0.062, q(float(sp["u_exp_DO97"]), X["split_3D_th"][1]), 6e-4)
chk("about 0.14 MHz (5 of its σ)", 5, d_int / X["nu_2P0_3D1_LU16"][1], 0.5)
chk("about 0.14 MHz (11 of its σ)", 11, d_int / X["nu_2S1_3D2_HU18"][1], 0.5)
chk("(route B: +0.165 − 0.142 = +0.023)", 0.023, rB["th_minus_exp"] + SH["complete"] - d_int, 1e-3)
chk("the triplet asks for E_I(theory) to move\n  by −0.035(35), the singlet (first row) by +0.096(24)".replace("the triplet", "The triplet"), 0.096, -s1["th_minus_exp"], 6e-4)

# ---- section 2.3
Tt = {float(k): v for k, v in CP["T_table"].items()}
for s, tm, tc in ((0.0823, -5.1348, -5.9499), (0.15, -3.8680, -4.5198), (0.3, -2.6638, -3.1498), (0.6, -1.7366, -2.0834),
                  (1.2, -1.0676, -1.3030), (10.0, -0.1739, -0.2246)):
    chk(f"| {tm:.4f} | {tc:.4f} |".replace("-", "−"), tm, Tt[s][0], 6e-5)
    chk(f"| {tm:.4f} | {tc:.4f} |".replace("-", "−"), tc, Tt[s][1], 6e-5)
m3, c3 = OA["3d, zeff = 1"]["model"], OA["3d, zeff = 1"]["complete"]
chk("| 3d | RV1's model | +1.0814 | **−0.7363** | −1.8177 |", 1.0814, m3[0], 6e-5)
chk("| 3d | RV1's model | +1.0814 | **−0.7363** | −1.8177 |", -0.7363, m3[1], 6e-5)
chk("| 3d | RV1's model | +1.0814 | **−0.7363** | −1.8177 |", -1.8177, m3[2], 6e-5)
chk("| 3d | complete | +1.0726 | **−0.8661** | −1.9387 |", 1.0726, c3[0], 6e-5)
chk("| 3d | complete | +1.0726 | **−0.8661** | −1.9387 |", -0.8661, c3[1], 6e-5)
chk("| 3d | complete | +1.0726 | **−0.8661** | −1.9387 |", -1.9387, c3[2], 6e-5)
m2p, c2p = OA["2p, zeff = 1"]["model"], OA["2p, zeff = 1"]["complete"]
m2s, c2s = OA["2s, zeff = 1"]["model"], OA["2s, zeff = 1"]["complete"]
line2p = "| 2p | model / complete | +0.497 / +0.283 | −2.554 / −2.965 | −3.051 / −3.248 |"
line2s = "| 2s | model / complete | −0.258 / −0.547 | −3.107 / −3.580 | −2.850 / −3.034 |"
for line, mm, cc, qv in ((line2p, m2p, c2p, (0.497, 0.283, -2.554, -2.965, -3.051, -3.248)),
                         (line2s, m2s, c2s, (-0.258, -0.547, -3.107, -3.580, -2.850, -3.034))):
    for i in range(3):
        chk(line, qv[2 * i], mm[i], 6e-4)
        chk(line, qv[2 * i + 1], cc[i], 6e-4)
chk("complete, beyond α⁶: **−0.1179**; its α⁷ term alone: +0.1460; its remainder:\n  −0.2640. Model: −0.1002.", -0.1179, c3[1] * A7M, 6e-5)
chk("complete, beyond α⁶: **−0.1179**; its α⁷ term alone: +0.1460; its remainder:\n  −0.2640. Model: −0.1002.", 0.1460, c3[0] * A7M, 6e-5)
chk("complete, beyond α⁶: **−0.1179**; its α⁷ term alone: +0.1460; its remainder:\n  −0.2640. Model: −0.1002.", -0.2640, c3[2] * A7M, 6e-5)
chk("complete, beyond α⁶: **−0.1179**; its α⁷ term alone: +0.1460; its remainder:\n  −0.2640. Model: −0.1002.", -0.1002, m3[1] * A7M, 6e-5)
chk("ratio is 1.18 for \"beyond α⁶\" at 3d and 1.07 for the remainder", 1.18, c3[1] / m3[1], 6e-3)
for mm, cc in ((m3, c3), (m2p, c2p), (m2s, c2s)):
    chk("ratio is 1.18 for \"beyond α⁶\" at 3d and 1.07 for the remainder", 1.07, cc[2] / mm[2], 6e-3)
chk("(T_c/T = 1.16 at s = 0.08, 1.18 at 0.3, 1.22 at 1.2)", 1.16, Tt[0.0823][1] / Tt[0.0823][0], 6e-3)
chk("(T_c/T = 1.16 at s = 0.08, 1.18 at 0.3, 1.22 at 1.2)", 1.18, Tt[0.3][1] / Tt[0.3][0], 6e-3)
chk("(T_c/T = 1.16 at s = 0.08, 1.18 at 0.3, 1.22 at 1.2)", 1.22, Tt[1.2][1] / Tt[1.2][0], 6e-3)
chk("75% of the α⁶ term, 91% of the α⁷ logarithm and 85% of everything\n  beyond α⁶ at 3d", 0.85, m3[1] / c3[1], 6e-3)
chk("75% of the α⁶ term, 91% of the α⁷ logarithm and 85% of everything\n  beyond α⁶ at 3d", 0.91, 80 / 88, 6e-3)
chk("add 18% with the same sign", 0.18, c3[1] / m3[1] - 1, 6e-3)

# ---- section 2.4 (numbers printed by rv2_complete_potential.py from Y20's tables)
c0 = {"1D2": 0.4874, "3D1": 0.4098, "3D2": 0.5320, "3D3": 0.6093}
n3 = {"1D2": 18.3532, "3D1": 14.2110, "3D2": 19.1548, "3D3": 22.5100}
av = lambda d: (5 * d["1D2"] + 3 * d["3D1"] + 5 * d["3D2"] + 7 * d["3D3"]) / 20
chk("| leading 1/n³ coefficient (tab:ass, c₀) | 0.5296 | 0.5333 (+0.7%) | 0.4000 (−24%) |", 0.5296, av(c0), 6e-5)
chk("| leading 1/n³ coefficient (tab:ass, c₀) | 0.5296 | 0.5333 (+0.7%) | 0.4000 (−24%) |", 0.5333, 4 / 3 * 0.4, 6e-5)
chk("| leading 1/n³ coefficient (tab:ass, c₀) | 0.5296 | 0.5333 (+0.7%) | 0.4000 (−24%) |", 0.7, (4 / 3 * 0.4 / av(c0) - 1) * 100, 0.06)
chk("| leading 1/n³ coefficient (tab:ass, c₀) | 0.5296 | 0.5333 (+0.7%) | 0.4000 (−24%) |", -24, (0.4 / av(c0) - 1) * 100, 0.6)
chk("| n = 3 (tab:ma6, 10⁻³ mα⁶) | 19.387 | 19.753 (+1.9%) | 14.815 |", 19.387, av(n3), 6e-4)
chk("| n = 3 (tab:ma6, 10⁻³ mα⁶) | 19.387 | 19.753 (+1.9%) | 14.815 |", 19.753, 4 / 3 * (2 / 135) * 1e3, 6e-4)
chk("| n = 3 (tab:ma6, 10⁻³ mα⁶) | 19.387 | 19.753 (+1.9%) | 14.815 |", 14.815, (2 / 135) * 1e3, 6e-4)
chk("| n = 3 (tab:ma6, 10⁻³ mα⁶) | 19.387 | 19.753 (+1.9%) | 14.815 |", 1.9, (4 / 3 * (2 / 135) * 1e3 / av(n3) - 1) * 100, 0.06)
chk("19.753 × 10⁻³ mα⁶ = +0.369 MHz for 3d", 0.369, 4 / 3 * (2 / 135) * 18.658054, 6e-4)
chk("(0.342 − 0.265 = 0.077 MHz)", 0.342, n3["1D2"] * 1e-3 * 18.658054, 6e-4)
chk("(0.342 − 0.265 = 0.077 MHz)", 0.265, n3["3D1"] * 1e-3 * 18.658054, 6e-4)

# ---- section 2.5: the table of rv2_complete_potential_output.txt, block E
binrows = re.findall(r"^\s+(\d+)-(\d+)\s+([\d.]+)-([\d.]+)\s+([\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s*$", CPTXT, re.M)
assert len(binrows) == 9, len(binrows)
quoted = {"0": (0.005, -0.022, -0.025, -0.005, -0.021), "3": (0.049, -0.108, -0.126, 0.033, -0.158),
          "5": (0.138, -0.175, -0.205, 0.148, -0.354), "7": (0.203, -0.169, -0.199, 0.236, -0.435),
          "9": (0.293, -0.163, -0.192, 0.336, -0.528), "12": (0.183, -0.068, -0.081, 0.198, -0.279),
          "15": (0.109, -0.028, -0.033, 0.108, -0.142), "20": (0.021, -0.003, -0.004, 0.019, -0.023)}
tot_c = sum(float(b[6]) for b in binrows)
in_3_15 = sum(float(b[6]) for b in binrows if 3 <= int(b[0]) < 15)
for b in binrows:
    if b[0] in quoted:
        for j, qv in enumerate(quoted[b[0]]):
            chk(f"| {b[0]}–{b[1]} |", qv, float(b[4 + j]), 6e-4)
chk("93% comes from ρ = 3–15 a.u.", 0.93, in_3_15 / tot_c, 6e-3)
mq = re.search(r"complete : 10%, 50%, 90% of the 3d value is reached at rho = ([\d.]+), ([\d.]+), ([\d.]+) a.u. \(s = ([\d.]+), ([\d.]+), ([\d.]+)\)", CPTXT)
for qv, g in zip((4.2, 7.7, 12.9, 0.12, 0.23, 0.38), mq.groups()):
    chk("reached at ρ = 4.2, 7.7 and 12.9 a.u. (s = 0.12, 0.23,\n  0.38)", qv, float(g), 1e-9)
mf = re.search(r"far zone \(s > 1, rho > ([\d.]+) a.u.\): weight ([\d.e+-]+);", CPTXT)
chk("**Far zone** (s > 1, ρ > 34 a.u.): weight 3.2 × 10⁻⁵", 3.2e-5, float(mf.group(2)), 6e-7)
ALPHA = 1 / 137.035999084
LNK0 = 2.984128555765498
cC = float(KX["c_complete"])
chk("ρ > 3.1 a.u.", 3.1, math.exp(-(LNK0 - math.log(2) + cC)) / (4 * ALPHA), 0.05)
chk("Z²k₀/2 = 39.5 hartree (c/39.5 = 3.5 a.u.)", 39.5, 4 * math.exp(LNK0) / 2, 0.05)
chk("Z²k₀/2 = 39.5 hartree (c/39.5 = 3.5 a.u.)", 3.5, 1 / ALPHA / (4 * math.exp(LNK0) / 2), 0.05)
chk("**a_c = −848√2 π^(3/2)/231 = −28.908**", -28.908, float(KX["a_c_half_power"]), 6e-4)
chk("**a_c = −848√2 π^(3/2)/231 = −28.908**", -28.908, -848 * math.sqrt(2) * math.pi**1.5 / 231, 6e-4)
m105 = re.search(r"rho =\s+10.5 \(s = 0.306\): model T =\s+(-?[\d.]+) \(a7 trunc.\s+(-?[\d.]+)\); complete T_c =\s+(-?[\d.]+) \(a7 trunc.\s+(-?[\d.]+)\); far-zone leading -\(pi\^2/4\)/s =\s+(-?[\d.]+)", CPTXT)
for qv, g in zip((-3.11, 5.57, -8.05), (m105.group(3), m105.group(4), m105.group(5))):
    chk("At ρ = 10.5 a.u. the true T_c is −3.11, its\n  α⁷ truncation +5.57, the far-zone leading term −8.05", qv, float(g), 6e-3)

# ---- section 2.6
w10 = PR["state_2_3S_real_wavefunction"]["10"]
chk("remainder beyond α⁷ is **−3.647 α⁷m = −0.497 MHz**", -3.647, w10["complete"][2], 6e-4)
chk("remainder beyond α⁷ is **−3.647 α⁷m = −0.497 MHz**", -0.497, w10["complete"][2] * A7M, 6e-4)
chk("(model −3.426, reproduced)", -3.426, w10["model"][2], 6e-4)
H = PR["hydrogenic"]
chk("(−23.4/n³ at 3d to −28.5/n³ at\n  10d; −24/n³ at 2p to −34/n³ at 24p)", -23.4, H["3d"]["complete_beyond_alpha6"] * 27, 0.05)
chk("(−23.4/n³ at 3d to −28.5/n³ at\n  10d; −24/n³ at 2p to −34/n³ at 24p)", -28.5, H["10d"]["complete_beyond_alpha6"] * 1000, 0.05)
chk("(−23.4/n³ at 3d to −28.5/n³ at\n  10d; −24/n³ at 2p to −34/n³ at 24p)", -24, H["2p"]["complete_beyond_alpha6"] * 8, 0.5)
chk("(−23.4/n³ at 3d to −28.5/n³ at\n  10d; −24/n³ at 2p to −34/n³ at 24p)", -34, H["24p"]["complete_beyond_alpha6"] * 24**3, 0.5)
chk("8d: −7 kHz", -7, H["8d"]["complete_beyond_alpha6"] * A7M * 1e3, 0.5)
chk("24p: −0.3 kHz", -0.3, H["24p"]["complete_beyond_alpha6"] * A7M * 1e3, 0.05)
chk("**2p, hydrogenic:** −3.25 α⁷m", -3.25, c2p[2], 6e-3)
chk("weight inside 3 a.u. is 0.5% and gives 3% of the value", 0.005, float(binrows[0][4]), 6e-4)
chk("weight inside 3 a.u. is 0.5% and gives 3% of the value", 0.03, float(binrows[0][6]) / tot_c, 6e-3)
ser = -(3 * math.pi**2 / 16) / 10 + (3 * math.pi / 8) / 100 - (135 * math.pi / 32) / 1e4
chk("(−0.17390 against −0.17460 from three terms)", -0.17390, Tt[10.0][0], 6e-6)
chk("(−0.17390 against −0.17460 from three terms)", -0.17460, ser, 6e-6)

# ---- section 2.9 (rv2_n10_check.json) and the note on the interpolation in section 2.3
N10 = json.load(open(HERE / "rv2_n10_check.json"))
LV, TR, BS = N10["levels_kHz"], N10["transitions"], N10["babb_spruch_levels"]
for lev, pub, mine, a6, bey in (("10G", 62.686, 62.6857, 5.528, -3.076), ("10H", 20.486, 20.4863, 4.523, -2.784)):
    line = f"| whole potential, {lev} | {pub:.3f} | {mine:.4f} | {a6:+.3f} / {bey:+.3f} |".replace("-", "−")
    chk(line, pub, BS[lev]["published_kHz"], 1e-9)
    chk(line, mine, BS[lev]["this_work_kHz"], 6e-5)
    chk(line, pub, BS[lev]["this_work_kHz"], 5e-4)          # agreement to the last printed digit
    chk(line, a6, LV[lev]["a6"], 6e-4)
    chk(line, bey, LV[lev]["beyond"], 6e-4)
for tr, pub, mine, a6, bey in (("D-F", -2.397, -2.3973, -2.843, 0.446), ("F-G", -1.223, -1.2234, -1.580, 0.356),
                               ("G-H", -0.714, -0.7135, -1.005, 0.292), ("H-I", -0.453, -0.4525, -0.696, 0.243),
                               ("I-K", -0.304, -0.3042, -0.510, 0.206), ("K-L", -0.213, -0.2134, -0.390, 0.177)):
    line = f"| ΔV″_ret, {tr.replace('-', '–')} | {pub:.3f} | {mine:.4f} | {a6:+.3f} / {bey:+.3f} |".replace("-", "−")
    chk(line, pub, TR[tr]["published_kHz"], 1e-9)
    chk(line, mine, TR[tr]["this_work_kHz"], 6e-5)
    chk(line, pub, TR[tr]["this_work_kHz"], 5e-4)           # agreement to the last printed digit
    chk(line, a6, TR[tr]["alpha6_kHz"], 6e-4)
    chk(line, bey, TR[tr]["beyond_alpha6_kHz"], 6e-4)
for tr, hz in (("D-F", 331), ("F-G", 736), ("G-H", 635)):
    chk("That window alone gives +331, +736 and +635 Hz", hz, TR[tr]["beyond_alpha6_from_3_to_15_au_kHz"] * 1e3, 0.5)
chk("An n = 10 orbital has only 1% of its weight at ρ = 3–15 a.u.", 0.01, max(LV[k]["weight_3_to_15_au"] for k in ("10D", "10F", "10G")), 5e-3)
two_GH = (LV["10H"]["a4"] + LV["10H"]["a5"]) - (LV["10G"]["a4"] + LV["10G"]["a5"])
chk("(the two above; −41.49 kHz for\n  G–H)", -41.49, two_GH, 6e-3)
chk("(1.7% of the\n  total for 10G–H)", 1.7, 100 * TR["G-H"]["this_work_kHz"] / (LV["10H"]["total"] - LV["10G"]["total"]), 0.05)
bz = [TR[k]["beyond_alpha6_kHz"] for k in TR]
chk("change these\n  intervals by 0.18–0.45 kHz", 0.18, min(bz), 5e-3)
chk("change these\n  intervals by 0.18–0.45 kHz", 0.45, max(bz), 5e-3)
for tr, v, u in (("F-G", -14.3, 2.3), ("G-H", -2.28, 0.49), ("H-I", -0.82, 0.23), ("I-K", -0.52, 0.20), ("K-L", -0.99, 0.52)):
    chk("experiment − theory = −14.3(2.3), −2.28(49), −0.82(23),\n  −0.52(20) and −0.99(52) kHz", v, TR[tr]["exp_minus_theory_1992_kHz"][0], 1e-9)
    chk("experiment − theory = −14.3(2.3), −2.28(49), −0.82(23),\n  −0.52(20) and −0.99(52) kHz", u, TR[tr]["exp_minus_theory_1992_kHz"][1], 1e-9)
BI = N10["orbital_average_linear_vs_6point_alpha7m"]
chk("biases them by −3 × 10⁻⁵ (3d) to −6 × 10⁻⁵ α⁷m (2p, 2s)", -3e-5, BI["3d"][0] - BI["3d"][1], 5e-6)
chk("biases them by −3 × 10⁻⁵ (3d) to −6 × 10⁻⁵ α⁷m (2p, 2s)", -6e-5, BI["2p"][0] - BI["2p"][1], 5e-6)
chk("biases them by −3 × 10⁻⁵ (3d) to −6 × 10⁻⁵ α⁷m (2p, 2s)", -6e-5, BI["2s"][0] - BI["2s"][1], 5e-6)
chk("interpolation the 3d value is −0.86602", -0.86602, BI["3d"][1], 6e-6)
chk("**All eight agree to the last printed digit (1 Hz).**", 0.0, max([abs(TR[k]["this_work_kHz"] - TR[k]["published_kHz"]) for k in TR]
    + [abs(BS[k]["this_work_kHz"] - BS[k]["published_kHz"]) for k in BS]), 5e-4)

chk("At n = 10 the rest cancels 16% to 45% of that first term", 16, min(-100 * TR[k]["beyond_alpha6_kHz"] / TR[k]["alpha6_kHz"] for k in TR), 0.5)
chk("At n = 10 the rest cancels 16% to 45% of that first term", 45, max(-100 * TR[k]["beyond_alpha6_kHz"] / TR[k]["alpha6_kHz"] for k in TR), 0.5)
a6_3d_MHz = 4 / 3 * (2 / 135) * 18.658054
chk("gives +0.369 MHz for the α⁶ term and −0.118 MHz for the rest: 32% cancelled", 0.369, a6_3d_MHz, 6e-4)
chk("gives +0.369 MHz for the α⁶ term and −0.118 MHz for the rest: 32% cancelled", -0.118, c3[1] * A7M, 6e-4)
chk("gives +0.369 MHz for the α⁶ term and −0.118 MHz for the rest: 32% cancelled", 32, -100 * c3[1] * A7M / a6_3d_MHz, 0.5)
chk("With the 2021\n   measurement of the singlet ionization energy instead, the two numbers are 0.7σ and 2.3σ", 0.7, -s2["nsig_published"], 0.05)
chk("With the 2021\n   measurement of the singlet ionization energy instead, the two numbers are 0.7σ and 2.3σ", 2.3, s2["nsig_complete"], 0.05)
chk("4.0σ if Clausen 2025 is the anchor (0.7σ with the 2021 singlet value)", 4.0, -s1["nsig_published"], 0.05)

chk("potential's shift at 5d is −29 kHz (section 2.6)", -29, H["5d"]["complete_beyond_alpha6"] * A7M * 1e3, 0.5)

chk("For 10G its average would be 836 kHz; the\n  whole potential gives 62.7 kHz", 836, LV["10G"]["far"], 0.5)
chk("For 10G its average would be 836 kHz; the\n  whole potential gives 62.7 kHz", 62.7, LV["10G"]["total"], 0.05)

bad = [r for r in rows if not (r[4] and r[5])]
lines = [f"RV2: {len(rows)} numbers quoted in REPORT.md checked against the output files; {len(bad)} problem(s)"]
for text, quoted_v, comp, tol, found, ok in rows:
    flag = "ok  " if (found and ok) else ("TEXT NOT FOUND" if not found else "MISMATCH")
    lines.append(f"  {flag}  quoted {quoted_v:>12.6g}  computed {comp:>14.8g}  tol {tol:.0e}   in: {text.splitlines()[0][:70]}")
(HERE / "rv2_check_report_output.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines if bad else lines[:1]))
for r in bad:
    print("PROBLEM:", r)
sys.exit(1 if bad else 0)
