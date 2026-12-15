#!/usr/bin/env python3
"""RV3: check that the numbers printed in REPORT.md are the numbers the scripts produced.

Each check recomputes a value from the JSON outputs of rv3_spin_structure.py, rv3_anchors.py,
rv3_recoil.py and rv3_hu18_refit.py (or from rv3_compare_inputs_output.txt), formats it the way the report prints it,
and looks for that exact string in REPORT.md.  It does not check the reasoning.

Usage:  python reviews/RV3/rv3_check_report.py     (run the four scripts first)
Output: rv3_check_report_output.txt; exit status 1 if any check fails.
"""
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPORT = (HERE / "REPORT.md").read_text()
SP = json.loads((HERE / "rv3_spin_structure.json").read_text())["results"]
AN = json.loads((HERE / "rv3_anchors.json").read_text())
RC = json.loads((HERE / "rv3_recoil.json").read_text())
HU = json.loads((HERE / "rv3_hu18_refit.json").read_text())
CMP = (HERE / "rv3_compare_inputs_output.txt").read_text()

checks = []


def m(x, nd, sign=True):
    """Format with a typographic minus, as in the report."""
    s = f"{x:+.{nd}f}" if sign else f"{x:.{nd}f}"
    return s.replace("-", "−")


def pu(x, u, nd=3, sign=True):
    """value(uncertainty in last digits), e.g. +0.142(31)."""
    return f"{m(x, nd, sign)}({round(abs(u) * 10**nd):d})"


REPORT_N = " ".join(REPORT.split())             # line breaks and indentation of the report do not matter


def add(label, text):
    text = " ".join(text.split())
    checks.append((label, text, text in REPORT_N))


# ---- item 1
add("inputs agree", "**19 of 19**" if "Agree: 19.  Differ or unmatched: 0." in CMP else "<comparison output changed>")

# ---- anchors: interval and x values
iv = AN["interval"]
d_iv, u_iv = float(iv["th_minus_exp"]), float(iv["u"])
add("interval, experiment", f"101 143.{str(iv['exp_LU16_route']).split('.')[1][:3]}({round(u_iv * 1e3)})"
    .replace("143.887(31)", "143.887(31)"))
add("interval conflict", pu(d_iv, u_iv))
add("interval sigma, review's theory error", f"{d_iv / math.hypot(u_iv, 0.011):.1f}σ")
add("interval sigma, Y20's theory error", f"{d_iv / math.hypot(u_iv, 0.023):.1f}σ")
add("LU16 + H24 minus DO97", pu(float(iv["LU16_plus_H24_minus_DO97"]), float(iv["u_same"])))
row = AN["anchors"]["C25 (direct, QDT extrapolation)"]
add("x(LU16)", pu(float(row["x_LU16"][0]), float(row["x_LU16"][1])))
add("x(DO97)", pu(float(row["x_DO97"][0]), float(row["x_DO97"][1])))
add("x(HU18)", pu(float(row["x_HU18"][0]), float(row["x_HU18"][1])))
F = AN["fits"]
add("fit, all three", pu(F["LU16+H24 & DO97 & HU18+RE18"][0], F["LU16+H24 & DO97 & HU18+RE18"][1]))
add("fit, all three, chi2", f"χ² = {F['LU16+H24 & DO97 & HU18+RE18'][2]:.1f}")
add("fit without HU18", pu(F["LU16+H24 & DO97"][0], F["LU16+H24 & DO97"][1]) + f", χ² = {F['LU16+H24 & DO97'][2]:.1f}")
add("fit without LU16", pu(F["DO97 & HU18+RE18"][0], F["DO97 & HU18+RE18"][1]) + f", χ² = {F['DO97 & HU18+RE18'][2]:.1f}")
A = AN["asks"]
add("lead asks of LU16", f"{m(A['complete potential']['LU16+H24'][0], 3)}, **{abs(A['complete potential']['LU16+H24'][1]):.1f}σ**")
add("lead asks of DO97", f"{m(A['complete potential']['DO97'][0], 3)}, {abs(A['complete potential']['DO97'][1]):.1f}σ")
add("lead asks of HU18", f"{m(A['complete potential']['HU18+RE18'][0], 3)}, {abs(A['complete potential']['HU18+RE18'][1]):.1f}σ")
add("published asks of HU18", f"{m(A['published']['HU18+RE18'][0], 3)}, **{abs(A['published']['HU18+RE18'][1]):.1f}σ**")
add("published asks of LU16", f"{m(A['published']['LU16+H24'][0], 3)}, {abs(A['published']['LU16+H24'][1]):.1f} of its σ")
S = AN["sigmas"]


def zrow(name, key):
    z = S[name][key]["z"]
    return " / ".join(m(v, 1) for v in z)


for name, label in (("C25 (direct, QDT extrapolation)", "C25"), ("CL21 corrected + RE18", "CL21 corrected (+ RE18)"),
                    ("WW25 (2 3S1 - 8 3D1 + Y20 8 3D1)", "WW25")):
    add(f"sigma table, {label}",
        f"| {label} | {zrow(name, 'x_LU16')} | {zrow(name, 'x_DO97')} | {zrow(name, 'x_HU18')} |")
odds = list(AN["odds_B_over_A"].values())
add("likelihood ratio range", f"{min(odds):.1f} to {max(odds):.1f}")
anch = AN["anchors"]
add("anchor C25", f"0.7082({round(float(anch['C25 (direct, QDT extrapolation)']['u']) * 1e4)})")
add("anchor CL21 corrected", f"0.650({round(float(anch['CL21 corrected + RE18']['u']) * 1e3)})")
add("anchor weighted mean",
    f"742.{str(anch['weighted mean of C25 and CL21corr+RE18, Birge-scaled']['anchor']).split('.')[1][:3]}"
    f"({round(float(anch['weighted mean of C25 and CL21corr+RE18, Birge-scaled']['u']) * 1e3)})")

# ---- recoil
add("recoil frequency", f"**δ = {RC['delta_kHz']:.1f} kHz**")
add("branching", "5/9" if RC["branching_3D1_to_2P0"] == "5/9" else "<branching changed>")
W = RC["what_if"]
for key, lab in (("delta", "δ = 144 kHz"), ("0.5 delta", "0.5 δ = 72 kHz"), ("model, gamma_c = 0", "model, no collisions = 210 kHz"),
                 ("model, gamma_c = 3e7", "model at the precursor's pressure = 86 kHz")):
    w = W[key]
    xc = pu(w["x_common"], w["u_common"])
    if key == "delta":
        xc = f"**{xc}**"
    add(f"recoil what-if, {key}",
        f"| {lab} | {pu(w['interval_th_minus_exp'], u_iv)} | {pu(w['x_LU16'], 0.028)} | {xc} | {w['chi2']:.1f} |")
MC = RC["model_centre_kHz_by_gamma_c"]
add("recoil model, no collisions", f"1.45δ ({MC['0.0'][0]:.0f} kHz)")
add("recoil model, precursor's cell", f"0.6δ ({MC['30000000.0'][0]:.0f} kHz)")
add("recoil model, three times the rate", f"0.25δ ({MC['100000000.0'][0]:.0f} kHz)")

NUMC = RC["numerical_centre_kHz_by_gamma_c"]
worst = max(abs(NUMC[k] - MC[k][0]) for k in NUMC)
add("recoil model, numerical check", "to 0.2 kHz" if worst <= 0.25 else f"<numerical check differs by {worst:.2f} kHz>")

# ---- spin structure
r3 = SP["3"]
names = ["C1 core g factor", "C2 Dirac fine structure", "C3 Dirac magnetic integrals", "C4 second order"]
for nm in names:
    v = r3["nrad_pieces_rel"][nm]
    cells = ["0.000" if abs(x) < 5e-4 else m(x, 3) for x in v]
    add(f"table, {nm}", f"| {nm} | " + " | ".join(cells) + " |")
v = r3["nrad_model_rel"]
add("table, model", f"| **model** | {m(v[0], 3)} | **{m(v[1], 3)}** | **{m(v[2], 3)}** | **{m(v[3], 3)}** |")
v = r3["nrad_published_rel"]
add("table, Y20", f"| **Y20 (tab:ma6)** | {m(v[0], 3)} | **{m(v[1], 3)}** | **{m(v[2], 3)}** | **{m(v[3], 3)}** |")
v = r3["model_minus_published_kHz"]
add("table, residuals", "| model − Y20, kHz | " + " | ".join(m(x, 1) for x in v) + " |")
for n in ("4", "5", "6"):
    v = SP[n]["model_minus_published_kHz"]
    add(f"residuals n={n}", "(" + ", ".join(m(x, 1) for x in v[1:]) + ")")
add("largest J residual, 3D", f"**{max(abs(x) for x in r3['model_minus_published_kHz'][1:]):.1f} kHz**")
add("ma4 published", "| mα⁴, published | " + " | ".join(m(x, 3) for x in r3["ma4_published_rel"]) + " |")
add("ma4 model", "| mα⁴, model | " + " | ".join(m(x, 3) for x in r3["ma4_model"]) + " |")
add("ma5 published", "| mα⁵, published | " + " | ".join(m(x, 4) for x in r3["ma5_published_rel"]) + " |")
add("ma5 model", "| mα⁵, model | " + " | ".join(m(x, 4) for x in r3["ma5_model"]) + " |")
add("E_MIX model", f"{r3['EMIX_model']:.3f} with it, {r3['EMIX_model_no_amm']:.3f} without, {r3['EMIX_second_order_nr_no_amm']:.3f} in plain")
add("E_off", f"element {r3['E_off_model_MHz']:.1f} against the {r3['E_off_implied_MHz']:.1f}")
s3 = SP["summary_3D"]
add("interval nrad split, published", f"{m(s3['interval_nrad_published_kHz'], 1)} kHz = {m(s3['J_part_published_kHz'], 1)}")
add("interval nrad split, model", f"The model gives {m(s3['J_part_model_kHz'], 1)} and {m(s3['singlet_part_model_kHz'], 1)}")
add("needed value", f"{m(s3['interval_nrad_published_kHz'] - 142, 0)} kHz instead of")
add("density scaling", f"to {s3['short_range_scaling_spread'] * 100:.1f}% over n = 3–6")
add("without C3", f"mismatch would be {abs(s3['J_residual_without_C3_kHz'][0]):.0f} kHz")
add("interval theory uncertainty", f"{s3['interval_theory_uncertainty_estimate_kHz'] / 1e3:.3f}")
mc = SP["morton_check"]["W19_minus_Morton_nrad_residual_MHz"]
add("Morton residuals", ", ".join(m(1e3 * mc[st][2], 1) for st in ("1D2", "3D1", "3D2", "3D3")) + " kHz")
ivr = SP["interval_rows_W19"]
add("interval row E(4,0)", "−1 110.434" if abs(ivr["E(4,0) m alpha^4"] + 1110.434) < 5e-4 else "<changed>")
add("interval row E_MIX", "+24.967(5)" if abs(ivr["E_MIX"] - 24.967) < 5e-4 else "<changed>")
small = sum(ivr[k] for k in ("E(7,0) m alpha^7 estimate", "E(4,1)", "E(2,2+)", "E(5,1)", "E_FNS"))
add("interval small rows", f"{m(small, 3)} together")

# ---- recoil: the two rows for the case that LU16 already subtracted delta
for key, lab in (("delta already taken off, 3e7", "model at the precursor's pressure: "), ("delta already taken off, 0", "model without collisions: "),
                 ("extrapolated in pressure", "to zero pressure: "), ("delta already taken off, extrapolated", "model extrapolated to zero pressure: ")):
    w = RC["what_if"][key]
    bb = f"{w['b_kHz']:.0f}" if key == "extrapolated in pressure" else m(w["b_kHz"], 0)
    add(f"recoil what-if, {key}", f"{lab}{bb} kHz | {pu(w['interval_th_minus_exp'], u_iv)} | "
        f"{pu(w['x_LU16'], 0.028)} | {pu(w['x_common'], w['u_common'])} | {w['chi2']:.1f} |")

gcv = RC["gamma_c_values"]
i0, i3 = gcv.index(0.0), gcv.index(3e7)
c0 = [v["centre_kHz"][i0] for v in RC["lines"].values()]
c3 = [v["centre_kHz"][i3] for v in RC["lines"].values()]
e0 = [abs(v[i0]) for v in RC["interval_errors_kHz_by_gamma_c"].values()]
e3 = [abs(v[i3]) for v in RC["interval_errors_kHz_by_gamma_c"].values()]
add("recoil, six lines at the precursor's pressure", f"sit {min(c3):.0f} to {max(c3):.0f} kHz above the true frequencies")
add("recoil, six lines without collisions", f"collisions {min(c0):.0f} to {max(c0):.0f} kHz")
add("recoil, interval errors", f"{min(e3):.0f} to {max(e3):.0f} kHz at the precursor's pressure and by {min(e0):.0f} to {max(e0):.0f} kHz without collisions")
pe = RC["pressure_extrapolation"]
add("recoil, extrapolated displacement", f"{pe['intercept_kHz']:.0f} kHz, {pe['intercept_kHz'] / RC['delta_kHz']:.2f} δ. The measured")
add("recoil, apparent pressure shift", f"contain {m(pe['slope_kHz_per_mTorr'], 2)} MHz/Torr")
add("recoil, branching fractions", "5/9, 5/12, 1/36" if [v["beta"] for v in RC["lines"].values()] == ["5/9", "5/12", "1/36", "3/4", "1/4", "1"] else "<branching changed>")

# ---- HU18 re-fit
pa, pb, gl = HU["pressure_fit_paper_points"], HU["pressure_fit_my_intercepts"], HU["global"]
pub0 = HU["published_minus_f0_before_SOD"]
add("HU18 printed before Doppler", f"| {m(pub0, 1)}(13) | |")
add("HU18 last step again", f"| {m(pa['F'], 1)}({pa['u_F']:.1f}) | {m(pa['F'] - pub0, 1)} |")
add("HU18 two steps", f"| {m(pb['F'], 1)}({pb['u_F']:.1f}) | {m(pb['F'] - pub0, 1)} |")
add("HU18 one fit", f"| {m(gl['C']['F'], 1)}({gl['C']['u_F']:.1f}) | {m(gl['C']['F'] - pub0, 1)} |")
add("HU18 pressure coefficient", f"{pa['slope']:.3f}({round(1e3 * pa['u_slope'])}) kHz/mTorr")
add("HU18 intercept uncertainties", f"an uncertainty of {min(HU['my_u_intercepts']):.0f} to {max(HU['my_u_intercepts']):.0f} kHz")
add("HU18 bars", f"are {min(HU['fig4_bars']):.1f} to {max(HU['fig4_bars']):.1f} kHz, smaller by a factor {min(HU['u_ratio']):.1f} to {max(HU['u_ratio']):.1f}")
add("HU18 chi2 of model C", f"χ² = {gl['C']['chi2']:.1f} for {gl['C']['dof']} degrees of freedom")
add("HU18 rescaled uncertainty", f"it is {HU['birge_ratio_model_C'] * gl['C']['u_F']:.1f} kHz")
add("HU18 curvature", f"c = {m(gl['C1']['c'], 2)}({round(100 * gl['C1']['u_c'])}) kHz/W² ({abs(gl['C1']['c']) / gl['C1']['u_c']:.1f}σ from")
add("HU18 curvature moves F", f"**{m(gl['C1']['F'] - gl['C']['F'], 0)} kHz, with an uncertainty of {gl['C1']['u_F']:.0f} kHz**")
add("HU18 pressure curvature", f"({abs(gl['C2']['d']) / gl['C2']['u_d']:.1f}σ; uncertainty {gl['C2']['u_F']:.0f} kHz)")
add("HU18 width at 15 W", f"of {HU['width_15W_MHz'][0]:.2f}({round(100 * HU['width_15W_MHz'][1])}) MHz")
add("HU18 broadening", f"at 15 W is {HU['power_broadening_MHz'][0]:.2f}({round(100 * HU['power_broadening_MHz'][1])}) MHz wider, "
    f"{100 * HU['power_broadening_MHz'][0] / HU['width_zero_power_142mTorr_MHz']:.1f}%")
sat = HU["saturation_model"]
e_obs = max(abs(sat["closed_error_at_observed_broadening_kHz"]), abs(sat["open_error_at_observed_broadening_kHz"]))
e_all = max(abs(sat["closed_error_at_allowed_broadening_kHz"]), abs(sat["open_error_at_allowed_broadening_kHz"]))
add("HU18 saturation error", f"**{e_obs:.1f} kHz too low**")
add("HU18 saturation error, upper", f"with {e_all:.1f} kHz")
add("HU18 broadening needed", f"would need the line to be {sat['open_broadening_for_conflict_MHz']:.0f} MHz wider")
add("HU18 correction sizes", f"lie {abs(HU['light_shift_range_kHz'][0]) / 1e3:.2f}–{abs(HU['light_shift_range_kHz'][1]) / 1e3:.2f} MHz below")
add("HU18 pressure shift sizes", f"the zero-power values {HU['pressure_shift_range_kHz'][0] / 1e3:.2f}–{HU['pressure_shift_range_kHz'][1] / 1e3:.2f} MHz above")

# ---- section 8: the model for LU16's own procedure (owner's reading of LU16)
LP, SPL, LB, SG = (RC["LU16_procedure_owner_reading"], RC["LU16_procedure_split"], RC["LU16_budget_check"],
                   RC["LU16_procedure_significance"])
mid, half, twice = LP["all of the broadening"], LP["half of that"], LP["twice that"]
add("LU16 procedure, centres", "{:.1f}, {:.1f} and {:.1f} kHz above the true frequency".format(*mid["centres_kHz"]))
add("LU16 procedure, intercept", f"**{mid['b_kHz']:.0f} kHz above it** ({mid['b_kHz'] / RC['delta_kHz']:.2f} δ)")
add("LU16 procedure, bottom line", f"**too high by {mid['b_kHz'] / 1e3:.3f} MHz**")
add("LU16 procedure, half and twice", f"| {half['b_kHz']:.0f} kHz; {twice['b_kHz']:.0f} kHz |")
add("LU16 procedure, all lower; all upper", f"| {SPL['2,0']['b_kHz']:.0f} kHz; {SPL['0,2']['b_kHz']:.0f} kHz |")
add("LU16 procedure, no loss", f"| {SPL['0,0']['b_kHz']:.0f} kHz |")
add("LU16 procedure, four times", f"| {SPL['4,0']['b_kHz']:.0f} kHz |")
inb = [v["b_kHz"] for k, v in SPL.items() if sum(float(t) for t in k.split(",")) <= 2.0]
add("LU16 procedure, range within the bound", f"the displacement is {min(inb):.0f} to {max(inb):.0f} kHz")
add("LU16 procedure, range in the bottom line", f"({min(inb) / 1e3:.2f} to {max(inb) / 1e3:.2f} for")
add("LU16 procedure, apparent slope", f"In the model {abs(mid['slope_MHz_per_Torr']):.2f} MHz/Torr")
add("LU16 procedure, slope ratio", f"That is {LB['apparent_slope_over_measured']:.2f} of the size")
add("LU16 procedure, curvature", f"lies {abs(LB['curvature_mid_kHz']):.1f} kHz off")
add("LU16 budget, intercept", f"intercept uncertainty of {LB['u_intercept_from_slope_kHz']:.1f} kHz")
pc = LB["pressure_correction_kHz"]
add("LU16 budget, correction", f"is {pc[0]:.0f} to {pc[1]:.0f} kHz, {pc[0] / LB['total_kHz']:.1f}\nto {pc[1] / LB['total_kHz']:.1f} times")
add("LU16 budget, excess width", f"{LB['width_zero_MHz'][0] - LB['natural_width_MHz']:.1f} MHz of the width")
add("LU16 budget, excess width in percent", f"({100 * (LB['width_zero_MHz'][0] / LB['natural_width_MHz'] - 1):.0f}% above natural)")
add("recoil doublet width", f"{2 * RC['delta_kHz'] / 1e3:.2f} MHz wide")
for key, lab in (("LU16's procedure (owner's reading)", "(model, LU16's procedure)"),
                 ("same, twice the loss rate", "(twice the loss rate)"), ("same, half the loss rate", "(half the loss rate)")):
    w = W[key]
    xc = f"**{pu(w['x_common'], w['u_common'])}**" if "owner" in key else pu(w["x_common"], w["u_common"])
    add(f"section 8 table, {key}", f"| {w['b_kHz']:.0f} kHz {lab} | {pu(w['interval_th_minus_exp'], u_iv)} | "
        f"{pu(w['x_LU16'], 0.028)} | {xc} | {w['chi2']:.1f} |")
s0 = SG["LU16's procedure (owner's reading)"]
s2, sh = SG["same, twice the loss rate"], SG["same, half the loss rate"]
pub, rv1, cpl = "published, x = 0", "RV1 model (P-038)", "complete potential (P-056)"
add("section 8, sigma, published", f"published theory is off by {s0[pub]['sigma_with_theory']:.1f}σ ({s0[pub]['sigma_without_theory']:.1f}σ)")
add("section 8, sigma, RV1", f"RV1's +0.100 by {abs(s0[rv1]['sigma_with_theory']):.1f}σ ({abs(s0[rv1]['sigma_without_theory']):.1f}σ)")
add("section 8, sigma, complete potential", f"potential's +0.118 by {abs(s0[cpl]['sigma_with_theory']):.1f}σ ({abs(s0[cpl]['sigma_without_theory']):.1f}σ)")
add("section 8, sigma, other rows", f"published theory is off by {s2[pub]['sigma_with_theory']:.1f}σ\nand {sh[pub]['sigma_with_theory']:.1f}σ")
lo_w = min(abs(v[cpl]["sigma_with_theory"]) for v in SG.values()); hi_w = max(abs(v[cpl]["sigma_with_theory"]) for v in SG.values())
lo_o = min(abs(v[cpl]["sigma_without_theory"]) for v in SG.values()); hi_o = max(abs(v[cpl]["sigma_without_theory"]) for v in SG.values())
add("section 8, complete potential, range", f"is {lo_w:.1f}σ to {hi_w:.1f}σ high ({lo_o:.1f}σ to {hi_o:.1f}σ")
lo_p = min(v[pub]["sigma_with_theory"] for v in SG.values()); hi_p = max(v[pub]["sigma_with_theory"] for v in SG.values())
add("section 8, published, range", f"That is {lo_p:.1f}σ to {hi_p:.1f}σ from published theory")
chis = [W[k]["chi2"] for k in SG]
add("section 8, chi2 range", f"(χ² {min(chis):.1f} to {max(chis):.1f} for 2")
add("bottom line, common x", f"**x = {pu(W[chr(76) + 'U16' + chr(39) + 's procedure (owner' + chr(39) + 's reading)']['x_common'], 0.012)}**")
add("bottom line, sigmas", f"{s0[pub]['sigma_with_theory']:.1f}σ from published theory, {abs(s0[rv1]['sigma_with_theory']):.1f}σ from RV1's +0.100, "
    f"{abs(s0[cpl]['sigma_with_theory']):.1f}σ from +0.118")

lines = []
bad = 0
for label, text, ok in checks:
    lines.append(f"{'PASS' if ok else 'FAIL'}  {label:40s} {text}")
    bad += not ok
lines.append(f"{len(checks) - bad} of {len(checks)} numbers of REPORT.md match the script outputs.")
if __name__ == "__main__":
    print("\n".join(lines))
    (HERE / "rv3_check_report_output.txt").write_text("\n".join(lines) + "\n")
    sys.exit(1 if bad else 0)
