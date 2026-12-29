#!/usr/bin/env python3
"""W5 run 3: compare rule SH1's S_HR of 2^3S (sh1_value.json), or rule SH2's (--value sh2_value.json),
with PYP21 Table 2.

Run only after the value file was pushed. Exploratory parts are marked.

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex, Table 2 (tab:sec:2S1), first row (value at line 495),
and Table 5's E_SE and E_VP for 2^3S (lines 847, 848). The printed values are read from
helium/targets/reference_values.yaml (records named by `location`) with C0's reader. u(ref) is half
a unit of the last printed digit (the project's convention for a printed number without a stated
uncertainty; R3 run 1, still to be confirmed by the owner).

  python helium/w5/compare_sh1.py > helium/w5/compare_sh1_output.txt
  python helium/w5/compare_sh1.py --value sh2_value.json > helium/w5/compare_sh2_output.txt
  python helium/w5/compare_sh1.py --sources DIR      # also check the cited source lines
"""

import argparse
import copy
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import c0_reassemble as c0  # noqa: E402

FRAGMENT = "H_R' \\big|"
SOURCE_LINES = [(495, r"203.050\,945", "Table 2, S_HR"), (333, r"\frac59+\frac23\ln\frac{\alpha^{-2}}{2}", "E_SE^sec"),
                (402, r"-\frac{2}{15\pi}", "E_VP^sec"), (847, r"E^{(7)}_{\rm SE}", "Table 5 E_SE"),
                (848, r"E^{(7)}_{\rm VP}", "Table 5 E_VP")]
ALPHA = 1 / 137.035999206          # PYP21 Table 6 caption (as compare_d8.py)
RYD = 3.2898419602508e15           # Hz, R_inf c, PYP21 Table 6 caption


def check_sources(src):
    text = (Path(src) / "pyp21" / "hea7lamb_v2.tex").read_text().splitlines()
    return [(name, line) for line, frag, name in SOURCE_LINES if frag not in text[line - 1]]


def verdict(diff, U):
    if abs(diff) <= U:
        return "agree"
    if abs(diff) > 3 * U:
        return "disagree (needs W5c and the expert before it is called that)"
    return "in between"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    ap.add_argument("--value", default="sh1_value.json")
    args = ap.parse_args()
    ours = json.loads((HERE / args.value).read_text())
    records = c0.load_records()
    rec = [r for r in c0.pyp21(records, 2) if r["state"] == "2^3S" and FRAGMENT in r["quantity"]]
    assert len(rec) == 1
    printed = rec[0]["value"]
    p, uref = float(printed), float(c0.half_ulp(printed))
    print(f"W5 run 3: rule {ours['rule']}'s S_HR of 2^3S against PYP21 Table 2 (first row)")
    print(f"Ours: helium/w5/{args.value} (pushed before this script was run). Estimates.")
    if args.sources:
        bad = check_sources(args.sources)
        print(f"Source lines checked: {'all fragments found' if not bad else bad}")
    print("")
    if ours["S_HR"] is None:
        print(f"Rule {ours['rule']} gives no value; nothing to compare.")
        return
    o, u = float(ours["S_HR"]), float(ours["u"])
    d = o - p
    U = u + uref
    print("1. S_HR = sum'_n <3S|H_R'|n><n|H_R|3S>/(E_0 - E_n), section 2 rule, u(ref) = half the last digit")
    print(f"   ours     {o:.9f}  u {u:.1e}")
    print(f"   printed  {printed:>13}  u(ref) {uref:.1e}")
    print(f"   ours - printed = {d:+.9f}, U = {U:.1e}: {verdict(d, U)}  (ours/printed = {o / p:.9f})")
    print(f"   plain sum at the value's basis (never used): {ours['plain_at_value_row']:.6f}")
    print("")
    ln = math.log(ALPHA**-2 / 2)
    c_se = (5 / 9 + (2 / 3) * ln) / math.pi
    c_vp = -2 / (15 * math.pi)
    unit_khz = 2 * RYD * ALPHA**5 / 1e3
    print("2. What the difference does, with the paper's coefficients (lines 333 and 402-403; not yet derived here,")
    print(f"   stage D3): E_SE^sec gets (1/pi)(5/9 + (2/3) ln(alpha^-2/2)) S_HR = {c_se:.6f} S_HR, E_VP^sec gets")
    print(f"   -2/(15 pi) S_HR = {c_vp:.6f} S_HR. 1 alpha^7 m = {unit_khz:.4f} kHz (PYP21 Table 6's R_inf c and alpha).")
    print(f"   Delta E_SE = {c_se * d:+.7f} alpha^7 m ({c_se * d * unit_khz:+.4f} kHz), u {c_se * U:.1e}")
    print(f"   Delta E_VP = {c_vp * d:+.7f} alpha^7 m ({c_vp * d * unit_khz:+.4f} kHz), u {abs(c_vp) * U:.1e}")
    print("")
    inp, t5, _ = c0.load_inputs(records)
    inp2 = copy.deepcopy(inp)
    inp2["2^3S"]["S_HR"] = f"{o:.9f}"
    print("3. Exploratory: E_SE and E_VP of 2^3S by C0's code on the printed formulas and Tables 2-4, with the printed")
    print("   S_HR replaced by ours (every other input printed; C0's reading of the spin rows, all counted twice):")
    for name in ("E_SE", "E_VP"):
        e_ours = c0.evaluate_state(inp2, "2^3S", spin_factor=2)[name]
        e_pr = c0.evaluate_state(inp, "2^3S", spin_factor=2)[name]
        t5v = t5[(c0.T5_ROWS[name], "2^3S")]["value"]
        cu = (c_se if name == "E_SE" else abs(c_vp)) * u
        rad = float(e_ours.rad())
        dd = float(e_ours.mid()) - float(t5v)
        UU = cu + rad + float(c0.half_ulp(t5v))
        print(f"   {name}: with our S_HR {float(e_ours.mid()):.6f}, with the printed one {float(e_pr.mid()):.6f}, "
              f"Table 5 {t5v}; ours - Table 5 = {dd:+.6f}, U = {UU:.1e}: {verdict(dd, UU)}")
    print("")
    print("Status: not blind (the printed S_HR was known; the rule pushed first is the protection); not checked by W5c")
    print("or an expert. Our own S_HR did not exist at the registration commit, so this comparison is not excluded")
    print("from H1 (PREREGISTRATION.md section 0); W5's preregistered row is its total. Reading: NOTES.md section 12.")
    if ours["rule"] != "SH1":
        print(f"Rule {ours['rule']} was written after rule SH1's value and its comparison above were seen: its rows were new.")


if __name__ == "__main__":
    main()
