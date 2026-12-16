#!/usr/bin/env python3
"""Task R3 (W2), run 21: how sharp each comparison of R3's table is, and R3's "Done when" list,
for the humans who judge the competence gate.

    python helium/w2/gate_summary.py              # writes helium/w2/gate_summary.txt
    python helium/w2/gate_summary.py --done-when  # prints the "Done when" checks (reads the
                                                  # ledgers as they are now; writes nothing)

THIS SCRIPT COMPUTES NO VALUE OF OURS AND MAKES NO NEW COMPARISON. Every number it prints is read
from the committed per-term table helium/w2/compare_w2_output.txt, which compare_w2.py wrote from
values that were pushed before they were compared (NOTES.md, the "Order of events" of each run).
It marks no gate: PREREGISTRATION.md section 4 leaves the competence gate to the humans.

Why it exists. The rule of PREREGISTRATION.md section 2 says "agree" when |ours - reference| <= U
with U = u(ours) + u(reference). It does not ask how large U is, so "agree" with a wide u(ours) is
a weak statement and "agree" with a small one is a sharp statement, and the table's one word does
not show the difference. For each row this script therefore prints two plain ratios:

    r = |ours - reference| / U      the rule's own measure: agree if r <= 1, disagree if r > 3
    w = U / u(reference)            how many times wider the tolerance of the comparison is than
                                    the reference's own uncertainty. w < 2 means u(ours) <
                                    u(reference): the published digits limit the comparison.
                                    A large w means our own uncertainty limits it.

u(reference) is the printed uncertainty, or half a unit of the last printed digit where the source
prints none (the convention of compare_w2.py; NOTES.md section 2). The ratios are formed from the
numbers as the table prints them (u to two digits), so they are good to a few per cent; r is
recomputed from the full 'ours' and the printed reference, not from the rounded difference.

No classification beyond the rule's three words is introduced. The only split the summary makes
is the one that needs no threshold of mine: u(ours) <= u(reference), or not.

The file gate_summary.txt is a function of compare_w2_output.txt alone. When a later task changes
that table, run this script again (tests/test_w2_gate_summary.py compares the two).
"""

import pathlib
import re
import sys
from decimal import Decimal

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TABLE = HERE / "compare_w2_output.txt"
OUT = HERE / "gate_summary.txt"

# The two quantities PREREGISTRATION.md section 4 names for the competence gate ("m alpha^5 (with
# the Bethe logarithm) and m alpha^6 for 2^3S"), as rows of the table. The recoil rows are there
# because R3's "Do" says "recoil terms as the reference includes them".
GATE_ROWS = {
    "m alpha^5 with the Bethe logarithm": ["ln k0", "E^(5), (m/M)^0", "E^(5), (m/M)^1"],
    "m alpha^6": ["E^(6) total", "E^(6), (m/M)^0", "E^(6), (m/M)^1"],
}
# The terms of the infinite-mass m alpha^6 table (P06 Table II) that "a per-term table" means
PER_TERM = ["E_Q", "E'_A", "E_B", "E_C", "E_D", "E_R1", "E_R2"]


def parse_table(text):
    """Rows of compare_w2_output.txt as dicts. Decimal throughout; nothing is recomputed from
    result files."""
    rows = []
    for line in text.splitlines()[4:]:
        if not line.strip():
            break                                   # the footer follows the first empty line
        if "not computed yet" in line:
            rows.append({"label": line[:line.index("not computed yet")].strip(), "verdict": None})
            continue
        left, bracket = line.split("  [", 1)
        tokens = left.split()
        if tokens[-2:] == ["in", "between"]:
            word, tokens = "in between", tokens[:-2]
        else:
            word, tokens = tokens[-1], tokens[:-1]
        if word not in ("agree", "disagree", "in between"):
            raise ValueError(f"no verdict in: {line}")
        ours, u_ours, printed, u_ref, _, U = tokens[-6:]
        ref = Decimal(re.sub(r"\(.*\)$", "", printed))
        row = {"label": " ".join(tokens[:-6]), "unit": bracket.split(";")[0].strip(),
               "ours": Decimal(ours), "u_ours": Decimal(u_ours), "printed": printed, "ref": ref,
               "u_ref": Decimal(u_ref), "U": Decimal(U), "verdict": word}
        row["diff"] = row["ours"] - ref
        row["r"] = abs(row["diff"]) / row["U"]
        row["w"] = row["U"] / row["u_ref"]
        row["ours_sharper"] = row["u_ours"] <= row["u_ref"]
        # the word must be the one the rule gives for the numbers as printed
        again = "agree" if row["r"] <= 1 else "disagree" if row["r"] > 3 else "in between"
        if again != word and abs(row["r"] - 1) > Decimal("0.05") and abs(row["r"] - 3) > Decimal("0.15"):
            raise ValueError(f"{row['label']}: the table says {word}, its numbers give {again}")
        rows.append(row)
    return rows


def counts(rows):
    valued = [r for r in rows if r["verdict"]]
    out = {"rows": len(rows), "with a value": len(valued)}
    for word in ("agree", "in between", "disagree"):
        out[word] = sum(r["verdict"] == word for r in valued)
    out["agree, u(ours) <= u(ref)"] = sum(r["verdict"] == "agree" and r["ours_sharper"] for r in valued)
    out["agree, u(ours) > u(ref)"] = sum(r["verdict"] == "agree" and not r["ours_sharper"] for r in valued)
    return out


def _sig(x, digits=2):
    return f"{x:.{digits - 1}e}" if (x != 0 and (abs(x) >= 1000 or abs(x) < Decimal("0.01"))) else f"{x:.{digits}g}"


def _line(row):
    return (f"{row['label']:17s} {row['u_ours']:>9.1e} {row['u_ref']:>9.1e} {abs(row['diff']):>10.2e} "
            f"{row['U']:>9.1e} {_sig(row['r']):>8s} {_sig(row['w']):>9s}  "
            f"{'yes' if row['ours_sharper'] else 'no':>3s}  {row['verdict']}")


def summary_text(rows):
    head = (f"{'term':17s} {'u(ours)':>9s} {'u(ref)':>9s} {'|ours-ref|':>10s} {'U':>9s} {'r':>8s} "
            f"{'w':>9s}  {'u(ours)<=u(ref)'}  verdict")
    by_label = {r["label"]: r for r in rows}
    lines = ["R3 (W2), helium 2^3S: how sharp each comparison of compare_w2_output.txt is (gate_summary.py)",
             "NO new value and NO new comparison: every number is read from that table. Estimates; not blind.",
             "This file marks no gate. The competence gate is judged by the humans (PREREGISTRATION.md section 4).",
             "",
             "r = |ours - reference| / U   (the rule: agree if r <= 1, disagree if r > 3)",
             "w = U / u(reference)         (near 1: the published digits limit the comparison; large: our own",
             "                              uncertainty limits it, and 'agree' is a weak statement)",
             "",
             "A. The two quantities the gate names, as rows of the table",
             ""]
    for name, labels in GATE_ROWS.items():
        lines += [f"   {name}", "   " + head]
        for label in labels:
            row = by_label[label]
            lines.append("   " + _line(row))
            if row["unit"] == "MHz":
                lines.append(f"   {'':17s} in kHz: ours - reference = {row['diff'] * 1000:+.3f}, "
                             f"u(ours) = {_sig(row['u_ours'] * 1000)}, U = {_sig(row['U'] * 1000)}")
        lines.append("")
    lines += ["B. Every row, in the order of the table", "", head]
    lines += [_line(r) if r["verdict"] else f"{r['label']:17s} not computed yet" for r in rows]
    c = counts(rows)
    weak = sorted((r for r in rows if r["verdict"] == "agree" and not r["ours_sharper"]),
                  key=lambda r: -r["w"])
    lines += ["",
              "C. Counts",
              "",
              f"rows: {c['rows']}; with a value: {c['with a value']}; agree: {c['agree']}; "
              f"in between: {c['in between']}; disagree (the rule's arithmetic only, unconfirmed): {c['disagree']}",
              f"of the rows that agree: {c['agree, u(ours) <= u(ref)']} have u(ours) <= u(reference), "
              f"{c['agree, u(ours) > u(ref)']} have u(ours) > u(reference)",
              "the latter, widest first (w): " + "; ".join(f"{r['label']} ({_sig(r['w'])})" for r in weak),
              "rows that do not agree: " + "; ".join(f"{r['label']} ({r['verdict']}, r = {_sig(r['r'])})"
                                                   for r in rows if r["verdict"] in ("in between", "disagree")),
              ""]
    return "\n".join(lines)


def done_when(root=ROOT):
    """R3's "Done when" list (helium/TASKS.md), item by item, as (text, holds) pairs. The last item
    of the list, the journal's statement of the outcome, is prose and is not checked here."""
    rows = {r["label"]: r for r in parse_table((root / "helium/w2/compare_w2_output.txt").read_text())}

    def compared(label):
        r = rows.get(label)
        return bool(r and r["verdict"] and r["u_ours"] > 0)

    claims = [line for line in (root / "CLAIMS.md").read_text().splitlines()
              if line.startswith("| P-") and re.match(r"\**Task R3[ ,(]", line.split(" | ")[1])]
    statuses = {line.split(" | ")[0].strip("| "): line.split(" | ")[3].strip() for line in claims}
    tasks = (root / "helium/TASKS.md").read_text()
    return [
        ("m alpha^5 total with our own ln k0, each with u, compared under the section 2 rule",
         all(compared(x) for x in GATE_ROWS["m alpha^5 with the Bethe logarithm"])),
        ("m alpha^6 total, with u, compared under the section 2 rule",
         all(compared(x) for x in GATE_ROWS["m alpha^6"])),
        ("a per-term table (the seven terms of P06 Table II, each compared)",
         all(compared(x) for x in PER_TERM)),
        (f"claims recorded with evidence, none left at 'proposed' ({len(statuses)} rows cite task R3)",
         len(statuses) > 0 and all(s in ("derived", "reproduced", "expert-checked", "refuted")
                                   for s in statuses.values())),
        ("a blind checker task R3c is in helium/TASKS.md",
         re.search(r"^### R3c — .*`checker`", tasks, flags=re.M) is not None),
    ]


def main(argv):
    if "--done-when" in argv:
        for text, holds in done_when():
            print(f"[{'x' if holds else ' '}] {text}")
        print("[ ] (prose, not checked by this script) the journal states the outcome for the humans")
        return
    text = summary_text(parse_table(TABLE.read_text()))
    OUT.write_text(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main(sys.argv[1:])
