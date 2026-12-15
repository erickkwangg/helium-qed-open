#!/usr/bin/env python3
"""RV3 item 1: compare the blind re-transcription (rv3_inputs_blind.json,
committed and pushed as c836fe8 before RV2's values were opened) with the
inputs RV2 actually computed with (the INPUTS dictionary of
reviews/RV2/rv2_3d_comparison.py, read here as text, not imported) and with
the table of RV2 REPORT.md section 1.1.

Exact comparison of decimal strings as numbers (Decimal).  Output:
rv3_compare_inputs_output.txt.

Usage:  python reviews/RV3/rv3_compare_inputs.py
"""
import json
import pathlib
import re
from decimal import Decimal as D

HERE = pathlib.Path(__file__).resolve().parent
RV2 = HERE.parent / "RV2"

blind = json.loads((HERE / "rv3_inputs_blind.json").read_text())
B = blind["inputs"]
O = blind["D26_other_values"]


def quad(a: str, b: str) -> D:
    return (D(a) ** 2 + D(b) ** 2).sqrt()


# my value and uncertainty for each of RV2's script keys
c25_u = quad(B["C25_EI_2_3S1_exp"]["u_stat"], B["C25_EI_2_3S1_exp"]["u_sys"])
MINE = {
    "EI_2S3_C25": (B["C25_EI_2_3S1_exp"]["value"], c25_u),
    "EI_2S3_D26_triplet": (O["EI_2_3S1_weighted_average_triplets"]["value"], O["EI_2_3S1_weighted_average_triplets"]["u"]),
    "EI_2S3_D26_singlet": (O["EI_2_3S1_from_singlet"]["value"], O["EI_2_3S1_from_singlet"]["u"]),
    "EI_2S3_D26_grand": (O["EI_2_3S1_grand_average"]["value"], O["EI_2_3S1_grand_average"]["u"]),
    "EI_2S3_D26_8D": (O["EI_2_3S1_from_2_3S1_8_3D1"]["value"], O["EI_2_3S1_from_2_3S1_8_3D1"]["u"]),
    "EI_2S1_CL21": (B["CL21_EI_2_1S0_exp"]["value"], B["CL21_EI_2_1S0_exp"]["u"]),
    "EI_2S1_D26": (O["EI_2_1S0_weighted_average"]["value"], O["EI_2_1S0_weighted_average"]["u"]),
    "nu_2S3_3D1_DO97": (B["DO97_nu_2_3S1_3_3D1"]["value"], B["DO97_nu_2_3S1_3_3D1"]["u"]),
    "nu_2P0_3D1_LU16": (B["LU16_nu_2_3P0_3_3D1"]["value"], B["LU16_nu_2_3P0_3_3D1"]["u"]),
    "nu_2S3_2P0_H24": (B["H24_nu_2_3S1_2_3P0"]["value"], B["H24_nu_2_3S1_2_3P0"]["u"]),
    "nu_2S3_2Pc_Z17": (B["Z17_centroid_2_3S_2_3P"]["value"], B["Z17_centroid_2_3S_2_3P"]["u"]),
    "nu_2S3_2Pc_CP04": (B["CP12_centroid_2_3S_2_3P"]["value"], B["CP12_centroid_2_3S_2_3P"]["u"]),
    "nu_2S3_2Pc_H24": (B["H24_centroid_2_3S_2_3P"]["value"], B["H24_centroid_2_3S_2_3P"]["u"]),
    "nu_2S1_3D2_HU18": (B["HU18_nu_2_1S0_3_1D2"]["value"], B["HU18_nu_2_1S0_3_1D2"]["u"]),
    "nu_2S3_2S1_RE18": (B["RE18_nu_2_3S1_2_1S0"]["value"], B["RE18_nu_2_3S1_2_1S0"]["u"]),
    "EI_3D1_th": (B["Y20_EI_3_3D1_theory"]["value"], B["Y20_EI_3_3D1_theory"]["u"]),
    "EI_3D2s_th": (B["Y20_EI_3_1D2_theory"]["value"], B["Y20_EI_3_1D2_theory"]["u"]),
    "EI_2S3_th": (B["PYP21_EI_2_3S1_theory"]["value"], B["PYP21_EI_2_3S1_theory"]["u"]),
    "split_3D_th": (B["Y20_interval_3_1D2_3_3D1_theory"]["value"], B["Y20_interval_3_1D2_3_3D1_theory"]["u"]),
}

# RV2's inputs, parsed from the text of its script
src = (RV2 / "rv2_3d_comparison.py").read_text()
pat = re.compile(r'"(\w+)":\s*\(D\("([0-9.]+)"\),\s*D\("([0-9.]+)"\)')
RV2_IN = {m.group(1): (m.group(2), m.group(3)) for m in pat.finditer(src)}

lines = []
out = lines.append
out("RV3 item 1: blind re-transcription against RV2's inputs")
out("=" * 72)
out(f"RV2 script inputs found: {len(RV2_IN)};  blind values mapped: {len(MINE)}")
out("")
out(f"{'key':22s} {'RV2 value':>20s} {'mine':>20s} {'RV2 u':>9s} {'my u':>9s}  verdict")
n_ok = n_bad = 0
for key, (v2, u2) in RV2_IN.items():
    if key not in MINE:
        out(f"{key:22s} {v2:>20s} {'(not in my list)':>20s}")
        n_bad += 1
        continue
    v1, u1 = MINE[key]
    same_v = D(v1) == D(v2)
    # RV2 rounds combined uncertainties to the printed digits
    same_u = abs(D(str(u1)) - D(u2)) <= D("0.00005")
    verdict = "same" if (same_v and same_u) else "DIFFERENT"
    n_ok += verdict == "same"
    n_bad += verdict != "same"
    out(f"{key:22s} {v2:>20s} {str(v1):>20s} {u2:>9s} {str(D(str(u1)).quantize(D(u2))):>9s}  {verdict}")
for key in MINE:
    if key not in RV2_IN:
        out(f"{key:22s} {'(not in RV2 script)':>20s} {MINE[key][0]:>20s}")
        n_bad += 1
out("")
out(f"Agree: {n_ok}.  Differ or unmatched: {n_bad}.")

# the offset and the report table
off_mine = D(B["offset_2_3P0_minus_centroid"]["value"])
off_rv2 = D(RV2_IN["nu_2S3_2P0_H24"][0]) - D(RV2_IN["nu_2S3_2Pc_H24"][0])
out("")
out(f"2^3P_0 - centroid offset: mine {off_mine}, from RV2's two H24 numbers {off_rv2}: "
    f"{'same' if off_mine == off_rv2 else 'DIFFERENT'}")

rep = (RV2 / "REPORT.md").read_text().splitlines()
start = next(i for i, l in enumerate(rep) if l.startswith("### 1.1"))
end = next(i for i in range(start + 1, len(rep)) if rep[i].startswith("#"))
table = {}
for l in rep[start:end]:
    cells = [c.strip() for c in l.strip().strip("|").split("|")]
    if len(cells) >= 3 and re.match(r"^[0-9 ]+\.[0-9 ]+\(\d+\)$", cells[2]):
        val, unc = re.match(r"^([0-9 .]+)\((\d+)\)$", cells[2]).groups()
        table[(cells[0], cells[1])] = (val.replace(" ", ""), unc)
out("")
out("RV2 REPORT.md section 1.1 table against RV2's own script inputs and mine:")
REPORT_MAP = {
    ("C25", "E_I(2³S₁), experiment"): "EI_2S3_C25",
    ("H24", "ν(2³S₁–2³P₀)"): "nu_2S3_2P0_H24",
    ("Z17", "2³P centroid − 2³S₁, 2017"): "nu_2S3_2Pc_Z17",
    ("CP04", "2³P centroid − 2³S₁"): "nu_2S3_2Pc_CP04",
    ("LU16", "ν(2³P₀–3³D₁)"): "nu_2P0_3D1_LU16",
    ("DO97", "ν(2³S₁–3³D₁)"): "nu_2S3_3D1_DO97",
    ("HU18", "ν(2¹S₀–3¹D₂)"): "nu_2S1_3D2_HU18",
    ("RE18", "ν(2³S₁–2¹S₀)"): "nu_2S3_2S1_RE18",
    ("CL21", "E_I(2¹S₀), experiment"): "EI_2S1_CL21",
    ("Y20", "E_I(3³D₁), theory"): "EI_3D1_th",
    ("Y20", "E_I(3¹D₂), theory"): "EI_3D2s_th",
    ("Y20", "3¹D₂–3³D₁ interval, theory"): "split_3D_th",
    ("PYP21", "E_I(2³S₁), theory"): "EI_2S3_th",
}
t_ok = t_bad = 0
for k, (val, unc) in table.items():
    key = REPORT_MAP.get(k)
    if key is None:
        out(f"  {k}: no mapping")
        t_bad += 1
        continue
    v1 = D(MINE[key][0])
    ok = D(val) == v1 == D(RV2_IN[key][0])
    # uncertainty digits: compare as the last printed digits of the value
    scale = D(1).scaleb(D(val).as_tuple().exponent)
    ok_u = abs(D(unc) * scale - D(str(MINE[key][1]))) <= scale / 2
    t_ok += ok and ok_u
    t_bad += not (ok and ok_u)
    out(f"  {k[0]:6s} {k[1]:32s} {val}({unc})  {'same' if ok and ok_u else 'DIFFERENT'}")
out(f"  table rows compared: {t_ok + t_bad}; same: {t_ok}; different: {t_bad}")

out("")
out("Notes found during the blind transcription (not differences in the numbers used):")
out("  1. Z17's uncertainty is printed as 1.4 kHz in arXiv:2103.01037v2 and as 1.6 kHz in")
out("     arXiv:2411.09958v1's comparison table.  Irrelevant: Z17 is superseded.")
out("  2. RE18: RV2 took the value 'as quoted' in arXiv:2510.17495v2, which prints no")
out("     uncertainty.  The original (arXiv:1804.06693v1, uncertainty table) prints")
out("     192 510 702 148.72(20) kHz: RV2's (20) is right.  A 2026 remeasurement")
out("     (arXiv:2601.19444v2) gives 192 510 702 148.649(48) kHz, 0.07 kHz lower.")
out("  3. CL21: the original abstract prints 960 332 040.491(32) MHz (RV2's value).")
out("     arXiv:2606.00814v1 and arXiv:2510.17495v2 print its 'QDT' value as ...040.501(32)")
out("     and ...742.650(32), 10 kHz higher.  RV2 cited 2606.00814v1 as a second source")
out("     for 040.491; that paper does not print 040.491.")
out("  4. H24's second printing differs by 0.28 kHz (712.73 - 712.45) and 0.27 kHz")
out("     (655.48 - 655.21); RV2 says 0.27 for both.  Irrelevant.")
out("  5. HU18's own paper derives the 3^1D_2 - 3^3D_1 interval as 101 143.889(29) MHz")
out("     (its tab:table2, with the 2004/2012 Florence 2^3S-2^3P value), 2 kHz from RV2's")
out("     101 143.887(31) with the 2024 Hefei value.")

text = "\n".join(lines) + "\n"
(HERE / "rv3_compare_inputs_output.txt").write_text(text)
print(text)
