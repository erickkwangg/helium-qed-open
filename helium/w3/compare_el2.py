#!/usr/bin/env python3
"""Task W3, step 3 (2^3S): compare our E_L2 (rule E2a, el2_23S.json) with the published values.

    python helium/w3/compare_el2.py      # writes helium/w3/compare_el2_output.txt
    python helium/w3/compare_el2.py --rule b      # run 4: rule E2b, el2_23S_b.json -> compare_el2b_output.txt
    python helium/w3/compare_el2.py --rule c      # run 5: rule E2c, el2_23S_c.json -> compare_el2c_output.txt

Run only after el2_23S.json is committed and pushed (rule R0 of NOTES.md). E_L2 is an intermediate row of the
preregistered E_L (NOTES.md section 2, "What is compared"), not the confirmatory total. The value is a
first-milestone estimate: the rule's docstring lists what its u does not cover.
(Run 4 added the option --rule b for rule E2b of el2_rule_b.py, to be run only after el2_23S_b.json is pushed.
The published number was already known when rule E2b was written; its docstring says so. Without the option the
script does what it did in run 3. Run 5 added --rule c for rule E2c of el2_rule_c.py in the same way: to be run
only after el2_23S_c.json is pushed; that rule too was written knowing the published number.)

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

ROWS = [("E_L2 (2^3S)", "el2_23S.json", "YPP18", "row '$E_{L2}$', column '2^3S'", "2^3S"),
        ("E_L2 (2^3S)", "el2_23S.json", "PYP21", "Table 1 (tab:1), row '$E_{L2}$', column '2^3S'", "2^3S")]


def main():
    letter = sys.argv[2] if len(sys.argv) == 3 and sys.argv[1] == "--rule" and sys.argv[2] in ("b", "c") else None
    if sys.argv[1:] and letter is None:
        sys.exit("usage: compare_el2.py [--rule b|c]")
    rows = [(n, "el2_23S_%s.json" % letter if letter else f, k, loc, st) for n, f, k, loc, st in ROWS]
    targets = compare_w2.load_targets()
    lines = ["W3 step 3: E_L2 of 2^3S under rule %s against the published values (section 2 rule; estimates)"
             % ("E2" + (letter or "a")), "",
             "%-12s %-7s %-14s %-9s %-14s %-10s %-11s %-9s %s" % ("quantity", "source", "ours", "u(ours)", "reference",
                                                                "u(ref)", "difference", "U", "verdict")]
    for name, file, key, location, state in rows:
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
    (HERE / ("compare_el2%s_output.txt" % letter if letter else "compare_el2_output.txt")).write_text(text)
    print(text)


if __name__ == "__main__":
    main()
