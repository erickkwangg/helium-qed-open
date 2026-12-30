#!/usr/bin/env python3
"""W5 run 44: compare rule PT1's transformed 3P^o (Q_B) and 1P^o (Q_C) spin rows of 2^3P (pt1_value.json) with
rule PS1's plain rows (ps1_value.json) and with PYP21 Table 3, and read M3 with them.

Run only after pt1_value.json was pushed. Estimates.

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex, Table 3 (tab:sec:2P1): the rows 3P^o (Q_B) and 1P^o (Q_C), printed
values at lines 556 and 569, read from helium/targets/reference_values.yaml with C0's reader (as compare_ps1.py
does). u(ref) is half a unit of the last printed digit.

  python helium/w5/compare_pt1.py [--sources DIR] > helium/w5/compare_pt1_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import c0_reassemble as c0  # noqa: E402
import compare_ps1 as cps1  # noqa: E402

ROWS = [row for row in cps1.ROWS if row[0] in ("3Po", "1Po")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    pt1 = json.loads((HERE / "pt1_value.json").read_text())["rows"]
    ps1 = json.loads((HERE / "ps1_value.json").read_text())["rows"]
    records = c0.load_records()
    table3 = [r for r in c0.pyp21(records, 3) if r["state"] == "2^3P"]
    print("W5 run 44: rule PT1's transformed 3P^o and 1P^o spin rows of 2^3P against rule PS1 and PYP21 Table 3")
    print("(alpha^7 m). Ours: helium/w5/pt1_value.json (pushed before this script was run). Estimates.")
    if args.sources:
        bad = [b for b in cps1.check_sources(args.sources) if b[0] in ("3Po", "1Po")]
        print(f"Source lines checked: {'all fragments found' if not bad else bad}")
    print("")
    print("1. PT1 against PS1 (our own plain sums; U = u(PT1) + u(PS1))")
    for key, *_ in ROWS:
        x = pt1[key]
        if x["value"] is None:
            print(f"   {key}: rule PT1 gives no value")
            continue
        o, u = x["value"], x["u"]
        p, up = ps1[key]["value"], ps1[key]["u"]
        d = o - p
        print(f"   {key}: PT1 {o:.9f} (u {u:.1e}, variant '{x['variant']}'), PS1 {p:.9f} (u {up:.1e}): "
              f"PT1 - PS1 = {d:+.9f}, U = {u + up:.1e}: {cps1.verdict(d, u + up)}")
    print("")
    print("2. Against the printed rows, and M3's two readings (section 2 rule):")
    print("   (a) the row is printed as its label states: ours = printed;")
    print("   (b) the row is printed at half its labelled sum: ours = 2 x printed (u(ref) doubles).")
    for key, frag, line, _ in ROWS:
        x = pt1[key]
        if x["value"] is None:
            continue
        rec = [r for r in table3 if frag in r["quantity"]]
        assert len(rec) == 1, key
        printed = rec[0]["value"]
        p = float(printed)
        uref = float(c0.half_ulp(printed))
        o, u = x["value"], x["u"]
        da, db = o - p, o - 2 * p
        print(f"   {key}: ours {o:.9f} (u {u:.1e}), printed {printed} (line {line}), ours/printed {o / p:.4f}")
        print(f"        (a): ours - printed = {da:+.9f}, U = {u + uref:.1e}: {cps1.verdict(da, u + uref)}")
        print(f"        (b): ours - 2 x printed = {db:+.9f}, U = {u + 2 * uref:.1e}: {cps1.verdict(db, u + 2 * uref)}")
    print("")
    print("Reading. See helium/w5/NOTES.md section 53 (written after this output). Not blind; not checked by W5c.")


if __name__ == "__main__":
    main()
