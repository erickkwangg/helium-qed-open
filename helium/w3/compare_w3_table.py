#!/usr/bin/env python3
"""Task W3: the per-term table of the task's "Done when". Our E_L1, E_L2, E_L3 and E_L for 2^3S and 2^3P, each
with u, under the rules that gave them, against the published values, by the section 2 rule; and E_L of He+(1s)
with the differences He - He+ (step 5; no published row for the differences).

    python helium/w3/compare_w3_table.py         # writes helium/w3/compare_w3_table_output.txt

It makes no new comparison: every row was compared once before by its own script, after its number was pushed
(compare_el2.py --rule c, compare_el3.py --rule b, compare_el1.py, compare_el2_p.py, compare_el3_p.py,
compare_el1_p.py, compare_hydrogen.py). Run it only after el1_23P.json and el_23P.json are pushed (rule R0 of
NOTES.md). Written in run 28, before those two files existed. Every number of ours is an estimate; none of these
comparisons was blind (the rules' docstrings say what the lead knew).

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

# (quantity, rule, file, [(source, location)], state)
ROWS = []
for state, tag, files in (("2^3S", "23S", {"E_L1": ("E1a", "el1_23S.json"), "E_L2": ("E2c", "el2_23S_c.json"),
                                          "E_L3": ("E3b", "el3_23S_b.json"), "E_L": ("ELa", "el_23S.json")}),
                          ("2^3P", "23P", {"E_L1": ("E1P", "el1_23P.json"), "E_L2": ("E2P", "el2_23P.json"),
                                          "E_L3": ("E3P", "el3_23P.json"), "E_L": ("ELP", "el_23P.json")})):
    for part in ("E_L1", "E_L2", "E_L3"):
        tex = "$E_{L%s}$" % part[-1]
        ROWS.append((part, files[part][0], files[part][1],
                     [("YPP18", "row '%s', column '%s'" % (tex, state)),
                      ("PYP21", "Table 1 (tab:1), row '%s', column '%s'" % (tex, state))], state))
    ROWS.append(("E_L", files["E_L"][0], files["E_L"][1],
                 [("PYP21", "Table 5 (tab:ma7), row '$E_L^{(7)}$', column '%s'" % state)], state))


def main():
    targets = compare_w2.load_targets()
    head = "%-6s %-5s %-5s %-7s %-15s %-9s %-16s %-10s %-11s %-9s %s" % (
        "state", "term", "rule", "source", "ours", "u(ours)", "reference", "u(ref)", "difference", "U", "verdict")
    lines = ["W3: E_L1, E_L2, E_L3 and E_L of helium 2^3S and 2^3P under their rules, against the published values",
             "(section 2 rule; alpha^7 m; estimates; no comparison was blind; each row was first compared by its own",
             "script after its number was pushed; E_L is the preregistered row of each state)", "", head]
    for part, rule_name, file, sources, state in ROWS:
        path = HERE / file
        if not path.exists():
            lines.append("%-6s %-5s %-5s no file %s" % (state, part, rule_name, file))
            continue
        rule = json.loads(path.read_text())["rule"]
        if rule.get("value") is None:
            lines.append("%-6s %-5s %-5s the rule gives no value: %s" % (state, part, rule_name, json.dumps(rule.get("why"))[:200]))
            continue
        for key, location in sources:
            rec = compare_w2.find(targets, key, location, state=state)
            uref, how = compare_w2.reference_uncertainty(rec)
            ours, u, ref = Decimal(repr(rule["value"])), Decimal(repr(rule["u"])), Decimal(rec["value"])
            lines.append("%-6s %-5s %-5s %-7s %-15.6f %-9.1e %-16s %-10s %-11.2e %-9.1e %s" % (
                state, part, rule_name, key, ours, u, rec["value"], ("%.1e" % uref) + (" *" if how != "printed" else ""),
                ours - ref, u + uref, compare_w2.verdict(ours, u, ref, uref)))
    lines.append("  * no printed uncertainty: half a unit of the last printed digit")
    lines.append("  The u of E_L(2^3P) holds E_L2's u as 0.2372 (run 15's finding after its comparison), not rule E2P's 0.2061.")
    he = json.loads((HERE / "hydrogen_el_Z2.json").read_text())["E_L"]
    rec = compare_w2.find(targets, "PYP21", "Table 5 (tab:ma7), row '$E_L^{(7)}$', column 'He+(1S)'", state="He+(1S)")
    uref, _how = compare_w2.reference_uncertainty(rec)
    ours, u, ref = Decimal(repr(float(he["value"]))), Decimal(repr(float(he["u"]))), Decimal(rec["value"])
    lines += ["", "Step 5: E_L(He+ 1s) = %.9f (u %.0e, rule H) against PYP21 Table 5's %s: %s" % (
        ours, u, rec["value"], compare_w2.verdict(ours, u, ref, uref))]
    for state, file in (("2^3S", "el_23S.json"), ("2^3P", "el_23P.json")):
        path = HERE / file
        d = json.loads(path.read_text())["rule"].get("minus_He+") if path.exists() else None
        lines.append("        E_L(%s) - E_L(He+ 1s) = %s" % (
            state, "no value" if not d else "%.4f (u %.4f); not compared: no such row is printed" % (d["value"], d["u"])))
    text = "\n".join(lines) + "\n"
    (HERE / "compare_w3_table_output.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
