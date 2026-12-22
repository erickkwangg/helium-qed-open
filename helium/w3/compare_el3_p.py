#!/usr/bin/env python3
"""Task W3, step 4 (2^3P): compare our E_L3 of 2^3P (rule E3P, el3_23P.json) with the published values.

    python helium/w3/compare_el3_p.py      # writes helium/w3/compare_el3_p_output.txt

Run only after el3_23P.json is committed and pushed (rule R0 of NOTES.md). E_L3 is an intermediate row of the
preregistered E_L (NOTES.md section 2, "What is compared"), not the confirmatory total. Not blind: the published
E_L3 of 2^3P was before the lead since run 7; rule E3P (el3_p_rule.py) says what the lead knew. This script was
written in run 23, before el3_23P.json existed; it is compare_el2_p.py with the names changed.

Rule (PREREGISTRATION.md section 2): U = u(ours) + u(reference); agree if |ours - reference| <= U, disagree if
> 3U, otherwise "in between". u(reference) is the printed uncertainty, or half a unit of the last printed digit
where none is printed (the convention of helium/w2/compare_w2.py). Targets are read from
helium/targets/reference_values.yaml by location: YPP18 = arXiv:1808.00806v3 Table 1 (atomic units) and
PYP21 = arXiv:2103.01037v2 Table 1 (units of alpha^7 m; the same quantity).
"""
import json
import pathlib
import sys
from decimal import Decimal

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "w2"))
import compare_w2  # noqa: E402

ROWS = [("E_L3 (2^3P)", "el3_23P.json", "YPP18", "row '$E_{L3}$', column '2^3P'", "2^3P"),
        ("E_L3 (2^3P)", "el3_23P.json", "PYP21", "Table 1 (tab:1), row '$E_{L3}$', column '2^3P'", "2^3P")]


def main():
    targets = compare_w2.load_targets()
    lines = ["W3 step 4: E_L3 of 2^3P under rule E3P against the published values (section 2 rule; estimates)", "",
             "%-12s %-7s %-14s %-9s %-14s %-10s %-11s %-9s %s" % ("quantity", "source", "ours", "u(ours)", "reference",
                                                                "u(ref)", "difference", "U", "verdict")]
    for name, file, key, location, state in ROWS:
        rule = json.loads((HERE / file).read_text())["rule"]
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
    (HERE / "compare_el3_p_output.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
