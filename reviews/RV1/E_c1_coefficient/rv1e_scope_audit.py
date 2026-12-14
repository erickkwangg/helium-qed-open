"""RV1 area E (reviewer's own code): evidence for the scope question.

(a) Are published c1 values, or Z = 2..12 table values, used as INPUTS in the c1^(7,1) pipeline? Search every
    pipeline script for the published numbers and for fitting calls; print each hit with its line so that a
    reader can see whether it is an input, a comparison or a print statement.
(b) Where do the project's documents state the conclusion drawn from the agreement? Print the sentences.
Usage: python -I rv1e_scope_audit.py <repository root>.  Read-only.
"""
import pathlib
import re
import sys

root = pathlib.Path(sys.argv[1])
d = root / "helium" / "derivation" / "c1-coefficient"
PIPE = ["c1_parts.py", "hydrogenic_lo.py", "first_order_delta.py", "pair_function.py", "gradient_pair_lo.py",
        "c1_first_order.py", "breit_first_order.py", "q51_first_order.py", "qt57_first_order.py", "s_hr_lo.py",
        "s_hr_dl.py", "s_hr_first_order.py", "oo_t3_3p.py", "c1_71_result.py", "fs_log_terms.py", "fs_log_d1.py",
        "fs_log_t3.py", "fs_log_result.py"]
# published numbers: YPP23 Table 2 c1 and c0 rows, Z = 2 and Z = 12 entries, Drake's delta_1, YP10 E4 c1
NUMS = ["48289", "36803", "25568", "0.3211", "1.725409", "1.874482", "1.913246", "1.705367", "1.695420",
        "211484", "085951", "0769352", "3.630381", "2.973959", "1.173"]
FIT = re.compile(r"polyfit|lstsq|curve_fit|least_squares|minimize\(")
print("(a) published numbers and fitting calls in the c1^(7,1) pipeline scripts")
for name in PIPE:
    p = d / name
    if not p.exists():
        print(f"  {name}: MISSING")
        continue
    hits = []
    for i, line in enumerate(p.read_text().splitlines(), 1):
        s = line.replace(" ", "").replace("\\,", "")
        found = [n for n in NUMS if n in s]
        if found or FIT.search(line):
            kind = "print/doc" if (line.lstrip().startswith(("#", "print", '"', "f\"")) or "print(" in line
                                   or '"""' in line) else "CODE"
            hits.append((i, kind, found, line.strip()[:150]))
    print(f"  {name}: {len(hits)} hit(s)")
    for i, kind, found, text in hits:
        print(f"     line {i} [{kind}] {found}: {text}")

print()
print("(b) conclusion sentences in the project's documents (file:line, excerpt)")
PHRASES = ["is right for 2", "cannot come from", "is confirmed by a direct", "confirmed by a direct calculation",
           "fixes it at", "need not be weighed", "is fixed at", "10⁴ times tighter", "correct for 2³S"]
for rel in ("JOURNAL.md", "helium/TASKS.md", "CLAIMS.md", "helium/derivation/c1-coefficient/NOTES.md"):
    for i, line in enumerate((root / rel).read_text().splitlines(), 1):
        for ph in PHRASES:
            for m in re.finditer(re.escape(ph), line):
                a, b = max(0, m.start() - 230), min(len(line), m.end() + 170)
                ctx = line[a:b]
                if not re.search(r"c₁|c1|single log|1/Z", ctx):
                    continue
                print(f"  {rel}:{i} [{ph}] ...{ctx}...")
                print()
