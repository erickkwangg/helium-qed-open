#!/usr/bin/env python3
"""Task W3, step 4 (2^3P): compare our E_L1 (rule E1P, el1_23P.json) and our total E_L (rule ELP, el_23P.json)
with the published values.

    python helium/w3/compare_el1_p.py            # writes helium/w3/compare_el1_p_output.txt

Run only after el1_23P.json and el_23P.json are committed and pushed (rule R0 of NOTES.md). E_L1 is an
intermediate row of the preregistered E_L; the total E_L of 2^3P is the preregistered, confirmatory row of W3 for
this state (PREREGISTRATION.md section 0). Neither is blind: run 8 printed YPP18's Table 1 (el1_p_rule.py's
docstring says what the lead knew). Written in run 28 before el1_23P.json existed: compare_el1.py with the
names changed.

Rule (PREREGISTRATION.md section 2): U = u(ours) + u(reference); agree if |ours - reference| <= U, disagree if
> 3U, otherwise "in between". Targets are read from helium/targets/reference_values.yaml by location:
YPP18 = arXiv:1808.00806v3 Table 1 (atomic units) and PYP21 = arXiv:2103.01037v2 Table 1 and Table 5 (units of
alpha^7 m; the same quantities).
"""
import json
import pathlib
import sys
from decimal import Decimal

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "w2"))
import compare_w2  # noqa: E402

ROWS = [("E_L1 (2^3P)", "el1_23P.json", "YPP18", "row '$E_{L1}$', column '2^3P'", "2^3P"),
        ("E_L1 (2^3P)", "el1_23P.json", "PYP21", "Table 1 (tab:1), row '$E_{L1}$', column '2^3P'", "2^3P"),
        ("E_L (2^3P)", "el_23P.json", "PYP21", "Table 5 (tab:ma7), row '$E_L^{(7)}$', column '2^3P'", "2^3P")]


def main():
    targets = compare_w2.load_targets()
    lines = ["W3 step 4: E_L1 of 2^3P under rule E1P, and the total E_L of 2^3P under rule ELP, against the published",
             "values (section 2 rule; estimates; the lead was not blind)", "",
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
    (HERE / "compare_el1_p_output.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
