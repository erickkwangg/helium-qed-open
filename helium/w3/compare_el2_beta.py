#!/usr/bin/env python3
"""Task W3, step 3 (2^3S): compare our beta_L2 (rule BL2, el2_beta_23S.json) with YPP22b Table 1.

    python helium/w3/compare_el2_beta.py      # writes helium/w3/compare_el2_beta_output.txt
    python helium/w3/compare_el2_beta.py --rule c   # run 5: el2_beta_23S_c.json -> compare_el2_beta_c_output.txt
(Run 5 added --rule c: beta_L2 from rule E2c's value, to be run only after el2_beta_23S_c.json is pushed.
Without the option the script does what it did in run 4.)

Run only after el2_beta_23S.json is committed and pushed (rule R0 of NOTES.md). beta_L2 is our E_L2 of rule E2b
in the convention of YPP22b = arXiv:2207.04722v1: the same quantity, so this row is reported and not counted as a
second test. It does test the conversion (the constants C_2 and D_2 and the density at the nucleus) and that the
two papers print the same E_L2.

Rule (PREREGISTRATION.md section 2): U = u(ours) + u(reference); agree if |ours - reference| <= U, disagree if
> 3U, otherwise "in between". The target is read from helium/targets/reference_values.yaml by location.
"""
import json
import pathlib
import sys
from decimal import Decimal

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "w2"))
import compare_w2  # noqa: E402


def main():
    rule_c = sys.argv[1:] == ["--rule", "c"]
    if sys.argv[1:] and not rule_c:
        sys.exit("usage: compare_el2_beta.py [--rule c]")
    targets = compare_w2.load_targets()
    lines = ["W3 step 3: beta_L2 of 2^3S (rule BL2: E_L2 of rule %s in YPP22b's convention) against YPP22b Table 1 "
             % ("E2c" if rule_c else "E2b") +
             "(section 2 rule; estimates; the same quantity as E_L2, not a second test)", "",
             "%-14s %-7s %-12s %-9s %-12s %-10s %-11s %-9s %s" % ("quantity", "source", "ours", "u(ours)", "reference",
                                                                "u(ref)", "difference", "U", "verdict")]
    rule = json.loads((HERE / ("el2_beta_23S_c.json" if rule_c else "el2_beta_23S.json")).read_text())["rule"]
    if rule["value"] is None:
        lines.append("beta_L2: the rule gives no value: %s" % rule.get("why"))
    else:
        rec = compare_w2.find(targets, "YPP22b", "Table 1 (tab:S), row '2', column 'beta_L2'", state="2^3S")
        uref, how = compare_w2.reference_uncertainty(rec)
        ours, u, ref = Decimal(repr(rule["value"])), Decimal(repr(rule["u"])), Decimal(rec["value"])
        v = compare_w2.verdict(ours, u, ref, uref)
        lines.append("%-14s %-7s %-12.6f %-9.1e %-12s %-10s %-11.2e %-9.1e %s" % (
            "beta_L2 (2^3S)", "YPP22b", ours, u, rec["value"], ("%.1e" % uref) + (" *" if how != "printed" else ""),
            ours - ref, u + uref, v))
        lines.append("  * no printed uncertainty: half a unit of the last printed digit")
    text = "\n".join(lines) + "\n"
    (HERE / ("compare_el2_beta_c_output.txt" if rule_c else "compare_el2_beta_output.txt")).write_text(text)
    print(text)


if __name__ == "__main__":
    main()
