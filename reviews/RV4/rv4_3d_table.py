#!/usr/bin/env python3
"""RV4 item 4: RV3's 3D table redone with LU16's frequency lowered by the recoil offset b.

EXPLORATORY (DEVIATIONS.md D-011).  All numbers are estimates: the authors' standard uncertainties in
quadrature, plus u(b) where b is used with its uncertainty.

Inputs: reviews/RV3/rv3_inputs_blind.json (RV3's blind transcription; sources are cited there) and
reviews/RV4/rv4_lu16.json (b from this review).

Conventions (as RV3): x = E_I(experiment) - E_I(published theory, Y20) for a 3D level, in MHz.
  x(LU16+H24)  = E_I(2 3S1) - nu(2 3S1-2 3P0) - [nu(LU16) - b] - E_I(3 3D1, Y20)
  x(DO97)      = E_I(2 3S1) - nu(2 3S1-3 3D1) - E_I(3 3D1, Y20)
  x(HU18+RE18) = E_I(2 3S1) - nu(2 3S1-2 1S0) - nu(2 1S0-3 1D2) - E_I(3 1D2, Y20)
Published theory says x = 0 (uncertainty 0.023, common to the three to a good approximation); the lead
says x = +0.118 (complete potential) or +0.100 (RV1's model).  The anchor E_I(2 3S1) (C25, 0.006) is
common to the three and is left out of the fit of a common x; it is included where x is compared with
a prediction.

Usage:  python reviews/RV4/rv4_3d_table.py
Output: rv4_3d_table_output.txt, rv4_3d_table.json
"""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
U_Y20 = 0.023          # MHz, Y20's uncertainty of E_I(3 3D1) (arXiv:2006.05115v2 tab:energylist), used as common
U_INTERVAL_RV3 = 0.011  # MHz, RV3's own estimate for the 3 1D2 - 3 3D1 interval (reviews/RV3/REPORT.md)
X_LEAD = {"published theory (x = 0)": 0.0, "RV1 model (x = +0.100)": 0.100, "complete potential (x = +0.118)": 0.118}

lines = []


def out(s=""):
    lines.append(s)
    print(s, flush=True)


def load_inputs():
    d = json.loads((ROOT / "reviews" / "RV3" / "rv3_inputs_blind.json").read_text())["inputs"]

    def val(k):
        return float(d[k]["value"])

    def unc(k):
        e = d[k]
        if "u" in e and e["u"] is not None:
            return float(e["u"])
        return math.hypot(float(e["u_stat"]), float(e["u_sys"]))

    names = ["C25_EI_2_3S1_exp", "H24_nu_2_3S1_2_3P0", "LU16_nu_2_3P0_3_3D1", "DO97_nu_2_3S1_3_3D1", "HU18_nu_2_1S0_3_1D2",
             "RE18_nu_2_3S1_2_1S0", "Y20_EI_3_3D1_theory", "Y20_EI_3_1D2_theory", "Y20_interval_3_1D2_3_3D1_theory"]
    return {n: (val(n), unc(n)) for n in names}


def wmean(xs, us):
    w = [1 / u**2 for u in us]
    m = sum(wi * xi for wi, xi in zip(w, xs)) / sum(w)
    return m, 1 / math.sqrt(sum(w)), sum(wi * (xi - m) ** 2 for wi, xi in zip(w, xs))


def table_row(inp, b, u_b=0.0):
    """Everything RV3's table lists, for LU16 lowered by b (MHz) with uncertainty u_b."""
    EI, uEI = inp["C25_EI_2_3S1_exp"]
    h24, uh24 = inp["H24_nu_2_3S1_2_3P0"]
    lu, ulu = inp["LU16_nu_2_3P0_3_3D1"]
    do, udo = inp["DO97_nu_2_3S1_3_3D1"]
    hu, uhu = inp["HU18_nu_2_1S0_3_1D2"]
    re, ure = inp["RE18_nu_2_3S1_2_1S0"]
    t3, _ = inp["Y20_EI_3_3D1_theory"]
    t1, _ = inp["Y20_EI_3_1D2_theory"]
    tint, utint = inp["Y20_interval_3_1D2_3_3D1_theory"]
    lu0 = lu - b
    ulu0 = math.hypot(ulu, u_b)
    x_lu = EI - h24 - lu0 - t3
    u_lu = math.hypot(ulu0, uh24)
    x_do = EI - do - t3
    x_hu = EI - re - hu - t1
    u_hu = math.hypot(uhu, ure)
    interval_exp = hu + re - h24 - lu0
    u_int = math.sqrt(uhu**2 + ure**2 + uh24**2 + ulu0**2)
    d_int = tint - interval_exp
    closure = (lu0 + h24) - do
    u_clo = math.sqrt(ulu0**2 + uh24**2 + udo**2)
    xm, um, chi2 = wmean([x_lu, x_do, x_hu], [u_lu, udo, u_hu])
    xm2, um2, chi2_2 = wmean([x_lu, x_do], [u_lu, udo])
    tens = {}
    for name, xp in X_LEAD.items():
        tens[name] = {"with_theory": (xm - xp) / math.sqrt(um**2 + uEI**2 + U_Y20**2),
                      "without_theory": (xm - xp) / math.hypot(um, uEI),
                      "LU16_alone_with_theory": (x_lu - xp) / math.sqrt(u_lu**2 + uEI**2 + U_Y20**2)}
    return {"b": b, "u_b": u_b, "interval_th_minus_exp": d_int, "u_interval_exp": u_int,
            "interval_sigma_Y20": d_int / math.hypot(u_int, utint), "interval_sigma_RV3": d_int / math.hypot(u_int, U_INTERVAL_RV3),
            "x_LU16": x_lu, "u_x_LU16": u_lu, "x_DO97": x_do, "u_x_DO97": udo, "x_HU18": x_hu, "u_x_HU18": u_hu,
            "x_common": xm, "u_x_common": um, "chi2": chi2, "x_common_LU16_DO97": xm2, "u_x_common_LU16_DO97": um2,
            "chi2_LU16_DO97": chi2_2, "closure": closure, "u_closure": u_clo, "tension": tens,
            "weight_HU18": (1 / u_hu**2) / (1 / u_lu**2 + 1 / udo**2 + 1 / u_hu**2)}


def chi2_p_2dof(chi2):
    return math.exp(-chi2 / 2)


def main():
    inp = load_inputs()
    bj = json.loads((HERE / "rv4_lu16.json").read_text())
    bk = bj["b_kHz"]
    delta = bj["delta_kHz"]
    res = {"rows": {}}
    out("RV4 item 4: the 3D comparison with LU16's frequency lowered by the recoil offset b   (EXPLORATORY, D-011)")
    out("MHz unless said otherwise.  Estimates: authors' uncertainties in quadrature, plus u(b) where shown.")
    out("=" * 118)
    out(f"b from this review (rv4_lu16.py): {bk['mid']:.0f} +- {bk['u']:.0f} kHz (range {bk['low']:.0f} to {bk['high']:.0f}; central model {bk['central_model']:.0f})")
    out("")
    out("1. RV3's table (section 4 of rv3_recoil_output.txt) with this review's b")
    out("   b (kHz)                                   | interval th-exp     (sigma: Y20 0.023 / RV3 0.011) | x(LU16+H24)      | common x, 3 meas.   chi^2 (2 dof)  p")
    rows = [("none (as published)", 0.0, 0.0),
            ("one recoil, delta", delta, 0.0),
            ("RV3's rate model", 156.4, 0.0),
            ("this review, low end", bk["low"], 0.0),
            ("this review, central model", bk["central_model"], 0.0),
            ("this review, middle", bk["mid"], 0.0),
            ("this review, high end", bk["high"], 0.0),
            ("no collisions (radiative only)", 1e3 * bj["b_no_collisions_over_delta"] * delta / 1e3, 0.0),
            ("all loss in the lower level", 1e3 * bj["strong_grid"]["1.00,0.00"]["b0"] * delta / 1e3, 0.0),
            ("this review, middle +- u", bk["mid"], bk["u"])]
    for name, b, ub in rows:
        r = table_row(inp, b / 1e3, ub / 1e3)
        res["rows"][name] = r
        btxt = f"{b:5.0f}" + (f" +- {ub:.0f}" if ub else "       ")
        out(f"   {name:30s} {btxt} | {r['interval_th_minus_exp']:+.3f} ({r['u_interval_exp']:.3f})       {r['interval_sigma_Y20']:+5.1f} / {r['interval_sigma_RV3']:+5.1f}"
            f"              | {r['x_LU16']:+.3f} ({r['u_x_LU16']:.3f})   | {r['x_common']:+.4f} ({r['u_x_common']:.4f})    {r['chi2']:6.2f}     {chi2_p_2dof(r['chi2']):.3f}")
    out("   The other two measurements do not move: x(DO97) = {:+.4f} ({:.4f}), x(HU18+RE18) = {:+.4f} ({:.4f}).".format(
        res["rows"]["none (as published)"]["x_DO97"], res["rows"]["none (as published)"]["u_x_DO97"],
        res["rows"]["none (as published)"]["x_HU18"], res["rows"]["none (as published)"]["u_x_HU18"]))

    out("")
    out("2. The common shift against the three predictions (sigma; anchor's 0.006 included; Y20's 0.023 included / left out)")
    out("   b                                          | common x           | x = 0            | x = +0.100       | x = +0.118       | LU16 alone vs 0 / +0.100 / +0.118 (with theory)")
    for name, b, ub in rows:
        r = res["rows"][name]
        t = r["tension"]
        cells = "   | ".join(f"{t[k]['with_theory']:+5.1f} / {t[k]['without_theory']:+5.1f}" for k in X_LEAD)
        alone = " / ".join(f"{t[k]['LU16_alone_with_theory']:+.1f}" for k in X_LEAD)
        out(f"   {name:30s} {b:5.0f}{' +- %.0f' % ub if ub else '       '} | {r['x_common']:+.4f} ({r['u_x_common']:.4f})  | {cells}   | {alone}")
    head = res["rows"]["this review, middle +- u"]
    out(f"   Share of HU18 in the common x (row 'middle +- u'): {100 * head['weight_HU18']:.0f}% of the weight.")
    out(f"   Without HU18 (LU16 corrected and DO97 only): x = {head['x_common_LU16_DO97']:+.4f} ({head['u_x_common_LU16_DO97']:.4f}), chi^2 = {head['chi2_LU16_DO97']:.2f} for 1 dof;")
    x2, u2 = head["x_common_LU16_DO97"], head["u_x_common_LU16_DO97"]
    uEI = inp["C25_EI_2_3S1_exp"][1]
    for k, xp in X_LEAD.items():
        out(f"      against {k}: {(x2 - xp) / math.sqrt(u2**2 + uEI**2 + U_Y20**2):+.1f} sigma (theory's 0.023 included)")

    out("")
    out("3. What the data themselves ask of b (no model of the line shape)")
    r0 = res["rows"]["none (as published)"]
    clo, uclo = r0["closure"], r0["u_closure"]
    out(f"   (a) two routes to 2 3S1 - 3 3D1, no theory at all: (LU16 + H24) - DO97 = {clo:+.4f} ({uclo:.4f})  =>  b = {1e3 * clo:.0f} +- {1e3 * uclo:.0f} kHz")
    out("       with DO97 lowered by 9 to 27 kHz (quantum interference, arXiv:2103.14365v4): "
        f"b = {1e3 * clo + 9:.0f} to {1e3 * clo + 27:.0f} +- {1e3 * uclo:.0f} kHz")
    dint, uint = r0["interval_th_minus_exp"], r0["u_interval_exp"]
    out(f"   (b) the 3 1D2 - 3 3D1 interval against theory (a common shift of both levels cancels): b = {1e3 * dint:.0f} +- {1e3 * uint:.0f} (exp) "
        f"+- {1e3 * inp['Y20_interval_3_1D2_3_3D1_theory'][1]:.0f} (theory, Y20) kHz")
    # (c) both together: x common to DO97 and HU18 (interval theory uncertainty on HU18), b = x - x(LU16 as published)
    out("   (c) both together: b = x(DO97 & HU18) - x(LU16 as published), with the interval's theory uncertainty on HU18:")
    comb = {}
    for label, uth in (("Y20's 0.023", inp["Y20_interval_3_1D2_3_3D1_theory"][1]), ("RV3's 0.011", U_INTERVAL_RV3)):
        xm, um, c2 = wmean([r0["x_DO97"], r0["x_HU18"]], [r0["u_x_DO97"], math.hypot(r0["u_x_HU18"], uth)])
        bd = xm - r0["x_LU16"]; ubd = math.hypot(um, r0["u_x_LU16"])
        comb[label] = (bd, ubd)
        zmod = (bk["mid"] / 1e3 - bd) / math.hypot(ubd, bk["u"] / 1e3)
        out(f"       interval uncertainty {label}: b = {1e3 * bd:.0f} +- {1e3 * ubd:.0f} kHz;  this review's {bk['mid']:.0f} +- {bk['u']:.0f} is {zmod:+.1f} sigma away")
    za = (bk["mid"] / 1e3 - clo) / math.hypot(uclo, bk["u"] / 1e3)
    zb = (bk["mid"] / 1e3 - dint) / math.sqrt(uint**2 + inp["Y20_interval_3_1D2_3_3D1_theory"][1] ** 2 + (bk["u"] / 1e3) ** 2)
    out(f"       against (a) alone: {za:+.1f} sigma;  against (b) alone: {zb:+.1f} sigma")
    out(f"   After the correction the theory-free closure (a) reads {head['closure']:+.3f} ({head['u_closure']:.3f}): "
        f"{head['closure'] / head['u_closure']:+.1f} sigma (it was {clo / uclo:+.1f}).")
    res["data_b"] = {"closure_kHz": [1e3 * clo, 1e3 * uclo], "interval_kHz": [1e3 * dint, 1e3 * uint],
                     "combined_kHz": {k: [1e3 * v[0], 1e3 * v[1]] for k, v in comb.items()},
                     "model_vs_closure_sigma": za, "model_vs_interval_sigma": zb}

    out("")
    out("4. How large must b be for each statement (b treated as exact; kHz)")

    def solve(f, lo=0.0, hi=400.0):
        flo = f(lo)
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if (f(mid) > 0) == (flo > 0):
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    b_chi = solve(lambda b: table_row(inp, b / 1e3)["chi2"] - 5.99, 0.0, 140.0)
    b_chi_hi = solve(lambda b: table_row(inp, b / 1e3)["chi2"] - 5.99, 150.0, 400.0)
    b_2s = solve(lambda b: table_row(inp, b / 1e3)["tension"]["published theory (x = 0)"]["LU16_alone_with_theory"] - 2.0)
    b_int2 = solve(lambda b: table_row(inp, b / 1e3)["interval_sigma_Y20"] - 2.0)
    b_int2m = solve(lambda b: table_row(inp, b / 1e3)["interval_sigma_Y20"] + 2.0)
    out(f"   the three measurements agree on one x at the 5% level (chi^2 < 5.99): b between {b_chi:.0f} and {b_chi_hi:.0f}")
    out(f"   the interval agrees with theory within 2 sigma (Y20's 0.023): b between {b_int2:.0f} and {b_int2m:.0f}")
    out(f"   LU16 by itself is 2 sigma or more from published theory (x = 0): b above {b_2s:.0f}")
    res["thresholds_kHz"] = {"chi2_ok_from": b_chi, "chi2_ok_to": b_chi_hi, "interval_ok_from": b_int2, "interval_ok_to": b_int2m,
                             "LU16_2sigma_from_zero": b_2s}

    out("")
    out("5. The same with other values of the anchor E_I(2 3S1) (reviews/RV3/rv3_anchors.json; RV3 REPORT section 4)")
    out("   The anchor is common to the three routes, so it moves every x by the same amount and leaves chi^2 and the")
    out("   interval untouched.  Sigma: anchor's own uncertainty and Y20's 0.023 included.")
    anchors = json.loads((ROOT / "reviews" / "RV3" / "rv3_anchors.json").read_text())["anchors"]
    EI0 = inp["C25_EI_2_3S1_exp"][0]
    res["anchors"] = {}
    out(f"   anchor                                           value - 1 152 842 742   | common x (b = {bk['mid']:.0f} +- {bk['u']:.0f})   | sigma from 0 / +0.100 / +0.118 | as published (b = 0): common x, sigma from 0 / +0.100 / +0.118")
    for aname, a in anchors.items():
        shift = float(a["anchor"]) - EI0
        ua = float(a["u"])
        cells = []
        for row in (head, r0):
            xm, um = row["x_common"] + shift, row["u_x_common"]
            ut = math.sqrt(um**2 + ua**2 + U_Y20**2)
            cells.append((xm, um, [(xm - xp) / ut for xp in X_LEAD.values()]))
        res["anchors"][aname] = {"anchor": float(a["anchor"]), "u_anchor": ua, "x_common_corrected": cells[0][0], "u_x_fit": cells[0][1],
                                 "sigma_corrected": cells[0][2], "x_common_published": cells[1][0], "sigma_published": cells[1][2]}
        out(f"   {aname:48s} {float(a['anchor']) - 1152842742:.4f}({ua:.4f}) | {cells[0][0]:+.4f} ({cells[0][1]:.4f})          |"
            f"  {cells[0][2][0]:+.1f} / {cells[0][2][1]:+.1f} / {cells[0][2][2]:+.1f}            | {cells[1][0]:+.4f}, {cells[1][2][0]:+.1f} / {cells[1][2][1]:+.1f} / {cells[1][2][2]:+.1f}")

    out("")
    out("6. In words")
    t = head["tension"]
    out(f"   With b = {bk['mid']:.0f} +- {bk['u']:.0f} kHz the interval conflict goes from {r0['interval_sigma_Y20']:+.1f} to {head['interval_sigma_Y20']:+.1f} sigma, the three measurements")
    out(f"   agree on one shift (chi^2 {r0['chi2']:.1f} -> {head['chi2']:.1f} for 2 dof), and that shift is x = {head['x_common']:+.3f} ({head['u_x_common']:.3f}):")
    out(f"   {t['published theory (x = 0)']['with_theory']:+.1f} sigma from published theory, {t['RV1 model (x = +0.100)']['with_theory']:+.1f} from +0.100, "
        f"{t['complete potential (x = +0.118)']['with_theory']:+.1f} from +0.118 (theory's 0.023 and the anchor's 0.006 included).")
    out("   Before the correction LU16 was the one measurement against the lead; after it, LU16 no longer contradicts the lead.")
    out("   The size of the common shift rests on HU18 (most of the weight) and on the anchor (section 5).")

    (HERE / "rv4_3d_table.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "rv4_3d_table_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
