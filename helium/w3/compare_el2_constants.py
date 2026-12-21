#!/usr/bin/env python3
"""Task W3, step 3 (2^3S, E_L2): compare our large-k constants of P_L2 with YPP18 Table 1.

    python helium/w3/compare_el2_constants.py      # writes helium/w3/compare_el2_constants_output.txt

Run only after el2_a2_23S.json, el2_a2_global_23S.json, el2_d2_23S.json and el2_d2_23P.json are committed and pushed (rule R0 of NOTES.md). A_2 and
D_2 are intermediate rows of the preregistered E_L (NOTES.md section 2, "What is compared"), not the
confirmatory total. B_2 and C_2 are multiples of <delta(r1) + delta(r2)> and have no row in Table 1.

Rule (PREREGISTRATION.md section 2): U = u(ours) + u(reference); agree if |ours - reference| <= U,
disagree if > 3U, otherwise "in between". u(reference) is the printed uncertainty, or half a unit of the last
printed digit where none is printed (the convention of helium/w2/compare_w2.py). The target is read from
helium/targets/reference_values.yaml by its location (YPP18 = arXiv:1808.00806v3, Table 1).
"""
import json
import pathlib
import sys
from decimal import Decimal

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "w2"))
import compare_w2  # noqa: E402

ROWS = [("A_2 (2^3S)", "el2_a2_23S.json", "rule", "row '$A_2$', column '2^3S'", "2^3S"),
        ("A_2, route 2", "el2_a2_global_23S.json", "A2", "row '$A_2$', column '2^3S'", "2^3S"),
        ("D_2 (2^3S)", "el2_d2_23S.json", "D2", "row '$D_2$', column '2^3S'", "2^3S"),
        ("D_2 (2^3P)", "el2_d2_23P.json", "D2", "row '$D_2$', column '2^3P'", "2^3P")]


def table(rows, title, outfile):
    """Compare rows (name, file, key or key path, location in Table 1, state) and write the table."""
    targets = compare_w2.load_targets()
    lines = [title, "",
             "%-12s %-16s %-9s %-16s %-10s %-11s %-9s %s" % ("quantity", "ours", "u(ours)", "reference", "u(ref)",
                                                            "difference", "U", "verdict")]
    for name, file, key, location, state in rows:
        rule = json.loads((HERE / file).read_text())
        for part in (key if isinstance(key, tuple) else (key,)):
            rule = rule[part]
        if rule["value"] is None:
            lines.append("%-12s the rule gives no value: %s" % (name, rule["why"]))
            continue
        rec = compare_w2.find(targets, "YPP18", location, state=state)
        uref, how = compare_w2.reference_uncertainty(rec)
        ours, u, ref = Decimal(repr(rule["value"])), Decimal(repr(rule["u"])), Decimal(rec["value"])
        v = compare_w2.verdict(ours, u, ref, uref)
        lines.append("%-12s %-16.9f %-9.1e %-16s %-10s %-11.2e %-9.1e %s" % (
            name, ours, u, rec["value"], ("%.1e" % uref) + (" *" if how != "printed" else ""), ours - ref, u + uref, v))
    lines.append("  * no printed uncertainty: half a unit of the last printed digit")
    text = "\n".join(lines) + "\n"
    (HERE / outfile).write_text(text)
    print(text)


def main():
    table(ROWS, "W3 step 3: large-k constants of P_L2 against YPP18 Table 1 (section 2 rule; estimates)",
          "compare_el2_constants_output.txt")


if __name__ == "__main__":
    main()
