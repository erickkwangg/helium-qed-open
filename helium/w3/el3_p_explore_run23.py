#!/usr/bin/env python3
"""W3 run 23 (helium 2^3P, E_L3): the steps of the directions that rule E3P (el3_p_rule.py) names, read from the
stored partial rows with the state at Omega = 6. Every number is an **estimate**: the change of one family's
fitted limit between two partial rows (the fit of the DIFFERENCE of the two rows' low integrals). This script
forms no E0(K), fits no single row, gives no value or estimate of E_L3, and compares nothing with a published
number.

    python helium/w3/el3_p_explore_run23.py            # writes helium/w3/el3_p_explore_run23.txt

For each direction: the numbers of functions, the step under three of the rule's forms and grids (LW on G9 is
the one the rule uses; its term in u is twice the absolute step), the noise of the row's source vectors on the
same fitted limit (check 7, where the row has it), and whether both rows pass the rule's guards G1 and G3.
A direction whose row is not stored is listed as such.
"""
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_p_pl3 as drv  # noqa: E402
import el3_p_rule as rule  # noqa: E402

OUT = HERE / "el3_p_explore_run23.txt"
FITS = (("LW", "G9"), ("QW", "G9"), ("LW", "hi"))
# Read in run 23 before the rule was pushed and NOT used by it (the rule's text says why): the smallest 3S^e
# family, every function to a + b + c <= 1 on the rungs, on the ladder with half steps. That family holds 81 per
# cent of the closure of the two source vectors (-3.119 of -3.845; -3.152 with the half steps), against 99.98 per
# cent for the value's family, so its step shows what the family lacks and not what the value's ladder lacks.
ALSO_READ = (("Se: half steps of the ladder on its smallest family (every function to 1 on the rungs)", "Se",
              "S6_Se_r1_half", "S6_O3"),)


def table(rows=None):
    """One entry per direction of the rule's terms (b) and (c)."""
    rows = rule.load_rows() if rows is None else rows
    out = []
    for kind, items, factor in (("(b)", rule.DIRECTIONS, 2.0), ("(c)", rule.ORDER, 1.0), ("not used:", ALSO_READ, 0.0)):
        for label, fam, row, base in items:
            entry = {"term": kind, "label": label, "family": fam, "row": row, "base": base, "stored": row in rows and base in rows}
            if entry["stored"]:
                steps = {f"{form} on {grid}": drv.fitted_step(rows[row], rows[base], form, grid, family=fam) for form, grid in FITS}
                nz = rows[row]["families"][fam].get("noise")
                entry.update(N=(rows[base]["families"][fam]["N"], rows[row]["families"][fam]["N"]), steps=steps,
                             step=steps["LW on G9"], in_u=factor * abs(steps["LW on G9"]),
                             closure_uv=[rows[n]["families"][fam].get("closure", {}).get("uv") for n in (base, row)],
                             noise=None if nz is None else nz["rms"]["fitted_LW_G9"],
                             guards=rule.row_guards(rows[row]) + rule.row_guards(rows[base]))
            out.append(entry)
    return out


def sums(entries):
    """The sum of the stored directions' terms in u, by family and in all (term (b) only)."""
    by = {}
    for e in entries:
        if e["term"] == "(b)" and e["stored"]:
            by[e["family"]] = by.get(e["family"], 0.0) + e["in_u"]
    return by, sum(by.values())


def main():
    entries = table()
    lines = ["W3 run 23: the directions of rule E3P (el3_p_rule.py), from partial rows with the state at Omega = 6.",
             "Estimates. Steps of one family's fitted limit between two rows (alpha^7 m); no E0(K), no fit of a",
             "single row, no value of E_L3; nothing compared with a published number.", "",
             f"{'direction':<82} {'N':>11}  {'LW on G9':>10} {'QW on G9':>10} {'LW on hi':>10}  {'noise':>8}  {'in u':>8}  guards"]
    for e in entries:
        head = f"{e['term']} {e['label']}"
        if not e["stored"]:
            lines.append(f"{head:<82} not stored: {e['row'] if e['row'] not in rule.load_rows() else e['base']}")
            continue
        s = e["steps"]
        noise = "-" if e["noise"] is None else f"{e['noise']:.1e}"
        lines.append(f"{head:<82} {e['N'][0]:>4} ->{e['N'][1]:>5}  {s['LW on G9']:+10.6f} {s['QW on G9']:+10.6f} {s['LW on hi']:+10.6f}"
                     f"  {noise:>8}  {e['in_u']:8.6f}  {'pass' if not e['guards'] else e['guards']}")
    by, total = sums(entries)
    used = [e for e in entries if e["term"] != "not used:"]
    lines += ["", "Term (b), the sum of twice the absolute steps of the stored directions: "
              + ", ".join(f"{fam} {v:.5f}" for fam, v in by.items()) + f"; in all {total:.5f}",
              f"Directions of the rule stored: {sum(e['stored'] for e in used)} of {len(used)}.",
              "Closure of the two source vectors of 3S^e (of -3.84512), base -> row: "
              + "; ".join(f"{e['row']} {e['closure_uv'][0]:.4f} -> {e['closure_uv'][1]:.4f}" for e in entries
                          if e["stored"] and e["family"] == "Se" and None not in e["closure_uv"])]
    text = "\n".join(lines) + "\n"
    OUT.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
