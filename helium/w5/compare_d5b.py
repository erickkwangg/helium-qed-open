#!/usr/bin/env python3
"""W5: stage D5 part 1b (H_M1's constant exactly) compared after its push with PYP21r.

Run after d5_m1_exact.py and its output were pushed (cda65e1). PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex,
transcribed by hand: H_M1 = alpha^3 pi (-1/3 + (4/3) ln 2) q (line 1132); H_M = pi alpha^3 (1/9 + 2/(3 eps)
+ (4/3) ln 2 - (8/3) ln q) q (eq:EM, line 1204), whose finite constant is compared with our exact H_M1 plus part 1's
exact H_M2 constant.

  python helium/w5/compare_d5b.py [--sources DIR] > helium/w5/compare_d5b_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
R = sp.Rational
FRAGMENTS = [
    (1132, r"H_{M1} = \alpha^3\pi\bigg(-\frac13+\frac43\ln2\bigg)\,q."),
    (1204, r"H_M = \pi\alpha^3\,\bigg(\frac19+\frac{2}{3\epsilon}+\frac43\ln2-\frac83\ln q\bigg)\,q\,."),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [line for line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    ours = json.loads((HERE / "d5_m1_exact.json").read_text())
    part1 = json.loads((HERE / "d5_middle_energy.json").read_text())
    h1 = sp.sympify(ours["h1_exact"])
    rows = []
    printed_h1 = -R(1, 3) + R(4, 3) * sp.log(2)
    rows.append(("H_M1 constant, exact", "1132", h1, printed_h1, sp.simplify(sp.expand_log(h1 - printed_h1, force=True)) == 0))
    fin = sp.simplify(h1 + sp.sympify(part1["H_M2"]["h_finite"]))
    printed_fin = R(1, 9) + R(4, 3) * sp.log(2)
    rows.append(("H_M finite constant (exact H_M1 + H_M2)", "1204", fin, printed_fin,
                 sp.simplify(sp.expand_log(fin - printed_fin, force=True)) == 0))
    print("W5 stage D5 part 1b compared with PYP21r (compare_d5b.py)")
    print(f"derivation's own checks all pass: {ours['all_checks_pass']}")
    for name, line, mine, printed, eq in rows:
        print(f"[{'equal' if eq else 'DIFFER'}] {name} (line {line}): ours {mine}; printed {printed}")
    n_eq = sum(r[4] for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal")
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)} fragments on their lines"
              + (f"; missing on lines {bad}" if bad else ""))
    else:
        print("source-line check: skipped (no --sources)")
    (HERE / "compare_d5b.json").write_text(json.dumps(
        {"rows": [{"row": r[0], "line": r[1], "ours": str(r[2]), "printed": str(r[3]), "equal": bool(r[4])} for r in rows],
         "n_equal": n_eq, "n_rows": len(rows)}, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
