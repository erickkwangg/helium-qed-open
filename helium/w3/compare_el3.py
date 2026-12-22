#!/usr/bin/env python3
"""Task W3, step 3 (2^3S): compare our E_L3 (rule E3a, el3_23S.json) with the published values.

    python helium/w3/compare_el3.py              # rule E3a; writes helium/w3/compare_el3_output.txt
    python helium/w3/compare_el3.py --rule b     # rule E3b (el3_23S_b.json); writes compare_el3b_output.txt (run 7)

Run only after el3_23S.json is committed and pushed (rule R0 of NOTES.md). E_L3 is an intermediate row of the
preregistered E_L (NOTES.md section 2, "What is compared"), not the confirmatory total. The value is a first
estimate: the rule's docstring lists what its u does not cover. When rule E3a was written I had not seen the
published E_L3 (el3_rule.py's docstring).

Rule (PREREGISTRATION.md section 2): U = u(ours) + u(reference); agree if |ours - reference| <= U, disagree if
> 3U, otherwise "in between". u(reference) is the printed uncertainty, or half a unit of the last printed digit
where none is printed (the convention of helium/w2/compare_w2.py). Targets are read from
helium/targets/reference_values.yaml by location: YPP18 = arXiv:1808.00806v3 Table 1 (atomic units) and
PYP21 = arXiv:2103.01037v2 Table 1 (units of alpha^7 m; the same quantity).
"""
import argparse
import json
import pathlib
import sys
from decimal import Decimal

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "w2"))
import compare_w2  # noqa: E402

ROWS = [("E_L3 (2^3S)", "el3_23S.json", "YPP18", "row '$E_{L3}$', column '2^3S'", "2^3S"),
        ("E_L3 (2^3S)", "el3_23S.json", "PYP21", "Table 1 (tab:1), row '$E_{L3}$', column '2^3S'", "2^3S")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rule", choices=("a", "b"), default="a")
    args = ap.parse_args()
    suffix = "" if args.rule == "a" else "_b"
    targets = compare_w2.load_targets()
    lines = ["W3 step 3: E_L3 of 2^3S under rule E3%s against the published values (section 2 rule; estimates)" % args.rule, "",
             "%-12s %-7s %-14s %-9s %-14s %-10s %-11s %-9s %s" % ("quantity", "source", "ours", "u(ours)", "reference",
                                                                "u(ref)", "difference", "U", "verdict")]
    for name, file, key, location, state in ROWS:
        rule = json.loads((HERE / file.replace(".json", suffix + ".json")).read_text())["rule"]
        if rule["value"] is None:
            lines.append("%-12s %-7s the rule gives no value: %s" % (name, key, json.dumps(rule.get("why"))[:300]))
            continue
        rec = compare_w2.find(targets, key, location, state=state)
        uref, how = compare_w2.reference_uncertainty(rec)
        ours, u, ref = Decimal(repr(rule["value"])), Decimal(repr(rule["u"])), Decimal(rec["value"])
        v = compare_w2.verdict(ours, u, ref, uref)
        lines.append("%-12s %-7s %-14.6f %-9.1e %-14s %-10s %-11.2e %-9.1e %s" % (
            name, key, ours, u, rec["value"], ("%.1e" % uref) + (" *" if how != "printed" else ""), ours - ref,
            u + uref, v))
    lines.append("  * no printed uncertainty: half a unit of the last printed digit")
    text = "\n".join(lines) + "\n"
    (HERE / ("compare_el3_output.txt" if args.rule == "a" else "compare_el3b_output.txt")).write_text(text)
    print(text)


if __name__ == "__main__":
    main()
