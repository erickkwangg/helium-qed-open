#!/usr/bin/env python3
"""W5: compare stage D9 part 2b's row factors with the prefactors printed in PYP21's Tables 2-3.

Run only after d9_row_split.json was pushed (commit 3e6aaa7, before this script existed).

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex: Table 2 (tab:sec:2S1, lines 478-523) and Table 3
(tab:sec:2P1, lines 527-592); each row's prefactor is a \\nicefrac at the line given below.

  python helium/w5/compare_d9b.py [--sources DIR] > helium/w5/compare_d9b_output.txt
"""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

PRINTED = [  # (state, row, printed prefactor times pi, line, fragment)
    ("2^3S", "3P^e (Q_B)", sp.Rational(2, 3), 505, r"$\nicefrac2{3\pi}"),
    ("2^3S", "1P^e (Q_C)", sp.Rational(1, 3), 511, r"$\nicefrac1{3\pi}"),
    ("2^3S", "3D^e (Q_D)", sp.Rational(1, 3), 516, r"$\nicefrac1{3\pi}"),
    ("2^3P", "3P^o (Q_B)", sp.Rational(1, 3), 552, r"$\nicefrac1{3\pi}"),
    ("2^3P", "3D^o (Q_B)", sp.Rational(2, 3), 557, r"$\nicefrac2{3\pi}"),
    ("2^3P", "1P^o (Q_C)", sp.Rational(1, 6), 564, r"$\nicefrac1{6\pi}"),
    ("2^3P", "1D^o (Q_C)", sp.Rational(1, 3), 570, r"$\nicefrac1{3\pi}"),
    ("2^3P", "3P^o (Q_D)", sp.Rational(1, 5), 577, r"$\nicefrac1{5\pi}"),
    ("2^3P", "3D^o (Q_D)", sp.Rational(2, 9), 583, r"$\nicefrac{2}{9\pi}"),
    ("2^3P", "3F^o (Q_D)", sp.Rational(1, 3), 589, r"$\nicefrac{1}{3\pi}"),
]
# the row contractions used in d9_row_split.py, as printed (one fragment per row, the line after the prefactor)
CONTRACTIONS = [
    (506, r"Q^{\prime"), (512, r"\big<^3\!S \big|Q^{\prime i}_C\big|n^1\!P^i\big>"),
    (517, r"\big<n^3\!D^{ij} \big|Q^{ij}_D\big|^3\!S\big>^2"),
    (553, r"i\epsilon^{ijk}Q^{\prime j}_B\big|n^3\!P^k\big>"), (558, r"\big|Q^{\prime j}_B\big|n^3\!D^{ij}\big>"),
    (565, r"i\epsilon^{ijk}Q^{\prime"), (571, r"\big|Q^{\prime j}_C\big|n^1\!D^{ij}\big>"),
    (578, r"\big<n^3\!P^i \big|Q^{ik}_D\big|^3\!P^k\big>^2"),
    (584, r"\big<n^3\!D^{ij} \big|i\epsilon^{ikl} Q^{jk}_D\big|^3\!P^l\big>^2"),
    (590, r"\big<n^3\!F^{ijk} \big|Q^{ij}_D\big|^3\!P^{k}\big>^2"),
    (528, r"Normalization is according to $\langle P^i|P^i\rangle="),
    (529, r"\langle D^{ij}|D^{ij}\rangle=\langle F^{ijk}|F^{ijk}\rangle=1$"),
]


def check_sources(src):
    text = (Path(src) / "pyp21" / "hea7lamb_v2.tex").read_text().splitlines()
    bad = []
    for st, row, _, line, frag in PRINTED:
        if frag.replace(" ", "") not in text[line - 1].replace(" ", ""):
            bad.append((st + " " + row, line))
    for line, frag in CONTRACTIONS:
        if frag.replace(" ", "") not in text[line - 1].replace(" ", ""):
            bad.append(("contraction", line))
    return bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21/hea7lamb_v2.tex, to check the cited lines")
    args = ap.parse_args()
    ours = json.loads((HERE / "d9_row_split.json").read_text())["rows"]
    print("W5 stage D9 part 2b: the factor of each row of Tables 2-3, derived, against the printed prefactor")
    print("Ours: helium/w5/d9_row_split.json (pushed in 3e6aaa7 before this script existed).")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("")
    print("   state  row            ours (x 1/pi)  printed (x 1/pi)  line")
    n_equal = 0
    for (st, row, val, line, _), o in zip(PRINTED, ours):
        assert (st, row) == (o["state"], o["row"])
        ov = sp.Rational(o["derived_prefactor_over_1_over_pi"])
        eq = ov == val
        n_equal += eq
        print(f"   {st}  {row:<13} {str(ov):>8}        {str(val):>8}          {line}  {'equal' if eq else 'differ'}")
    print("")
    print(f"{n_equal} of {len(PRINTED)} prefactors equal.")
    print("Reading. With the normalizations of Table 3's caption, each row's printed prefactor is the factor that")
    print("makes the rows of one term add up to that term of the traced formula (part 1), when the rows are")
    print("the sums their labels state. So the prefactors are not where M3's factor 2 comes from: the Q_B and")
    print("Q_C rows enter once and the Q_D rows twice (Q'_D = 2 Q_D), for 2^3P as for 2^3S. What is left of")
    print("M3 is the size of the printed row values, which only our own second-order sums (task step 3) can test.")


if __name__ == "__main__":
    main()
