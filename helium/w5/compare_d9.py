"""W5: compare stage D9's spin factors with PYP21's traced formula, and read M3 with them.

Run only after d9_spin_traces.json was pushed (commit 3969d55, before this script existed).

1. Our spin factors (d9_spin_traces.json) against the factors printed in PYP21's traced formula
   (arXiv:2103.01037v2, hea7lamb_v2.tex lines 369-382): 2/3 (Q_B), 1/3 (Q_C), 1/3 (Q_D), all
   times 1/pi; and Q'_D = 2 Q_D from H_D's (1 + kappa)^2 (line 352).
2. What that means for the rows of Tables 2-3, as labelled: the Q_B and Q_C rows are labelled
   with Q' x Q and carry the formula's prefactor, so by our derivation they enter once; the Q_D rows
   are labelled with Q_D x Q_D under the prefactor that belongs to Q'_D x Q_D, so they enter twice.
3. E_SE for 2^3S and 2^3P from the printed formulas and Tables 2-4 (C0's code and readings,
   helium/checks/c0/), with the spin rows entering (a) as our derivation says, (b) all once,
   (c) all twice, against Table 5. This is arithmetic on published numbers, like C0's; it uses
   no value of ours. Exploratory (C0 saw (b) and (c) before registration).
4. Stage D9 part 2a's kappa factors of H_B, H_C, H_D (d9_kappa_breit.json, pushed in e145880
   before this part was added) against the printed ones (lines 342-352).

  python helium/w5/compare_d9.py [--sources DIR] > helium/w5/compare_d9_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import c0_reassemble as c0  # noqa: E402

PRINTED = [  # (name, printed factor, line, fragment)
    ("f_B (2^3S)", sp.Rational(2, 3), 370, r"+\frac{2}{3}\,\langle 2^3S|Q'^j_B"),
    ("f_C (2^3S)", sp.Rational(1, 3), 372, r"\frac{1}{3}\,\langle 2^3S|Q'^j_C"),
    ("f_D (2^3S)", sp.Rational(1, 3), 373, r"+\frac{1}{3}\,\langle 2^3S|Q'^{ij}_D"),
    ("f_B (2^3P)", sp.Rational(2, 3), 378, r"\frac{2}{3}\,\langle 2^3P^i| Q'^j_B"),
    ("f_C (2^3P)", sp.Rational(1, 3), 380, r"\frac{1}{3}\,\langle 2^3P^i| Q'^j_C"),
    ("f_D (2^3P)", sp.Rational(1, 3), 381, r"\frac{1}{3}\,\langle 2^3P^i| Q'^{jk}_D"),
]
OVERALL = (369, r"E(2^3S_1)^{\rm sec}_{\rm SE} &=& \frac{1}{\pi}\biggl\{")
HD_LINE = (352, r"\right)\,(1+\kappa)^2")
KAPPA_LINES = [  # the printed kappa factors of H_B, H_C (part 4 of the output)
    ("H_B electron-nucleus", 342, r"\times\vec{ p}_2\biggr)\,(1+2\,\kappa)"),
    ("H_B electron-electron", 343, r"\times(\vec{ p}_1-\vec{ p}_2)\,\biggl(1+\frac{4\,\kappa}{3}\biggr)\bigg]"),
    ("H_C electron-nucleus", 346, r"\times\vec{ p}_2\biggr)\,(1+2\,\kappa)"),
    ("H_C electron-electron", 347, r"+\frac{1}{4}\,\frac{\vec{ r}}{r^3}\times"),
    ("H_C electron-electron, no kappa", 348, r"(\vec{ p}_1+\vec{ p}_2)\bigg]\,\frac{\vec{\sigma}_1-\vec{\sigma}_2}{2}"),
]


def check_sources(src):
    text = (Path(src) / "pyp21" / "hea7lamb_v2.tex").read_text().splitlines()
    bad = []
    for name, _, line, frag in (PRINTED + [("overall", None, *OVERALL), ("H_D", None, *HD_LINE)]
                                + [(n, None, ln, f) for n, ln, f in KAPPA_LINES]):
        if frag.replace(" ", "") not in text[line - 1].replace(" ", ""):
            bad.append((name, line))
    return bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    ours = json.loads((HERE / "d9_spin_traces.json").read_text())
    print("W5 stage D9: spin factors against PYP21's traced formula; M3 read with them")
    print("Ours: helium/w5/d9_spin_traces.json (pushed in 3969d55 before this script existed).")
    if args.sources:
        bad = check_sources(args.sources)
        print(f"Source lines checked: {'all fragments found' if not bad else bad}")
    print("")
    print("1. Factors (each times 1/pi in alpha^7 m units; ours from 2 kappa = alpha/pi and the triplet traces)")
    key = {"B": "f_B", "C": "f_C", "D": "f_D"}
    all_equal = True
    for name, val, line, _ in PRINTED:
        o = sp.Rational(ours[key[name[2]]])
        eq = o == val
        all_equal &= eq
        print(f"   {name:<12} ours {str(o):>4}  printed {str(val):>4}  {'equal' if eq else 'differ'}  (PYP21 line {line})")
    print(f"   Q'_D / Q_D: ours {ours['Qprime_D_over_Q_D']} (from the printed (1 + kappa)^2 of H_D, line 352)")
    print(f"   -> the traced formula of lines 369-382 is what second-order perturbation theory gives: {all_equal}")
    print("")
    print("2. How the rows of Tables 2-3 enter, by our derivation, if each row is the sum its label states:")
    print("   Q_B and Q_C rows (labelled Q' x Q, prefactor 2/(3pi), 1/(3pi), ...): once.")
    print("   Q_D rows (labelled Q_D x Q_D under the prefactor of Q'_D x Q_D): twice, since Q'_D = 2 Q_D.")
    print("")

    records = c0.load_records()
    inp, t5, _ = c0.load_inputs(records)
    print("3. E_SE from the printed formulas and Tables 2-4 (C0's code), against Table 5 (alpha^7 m):")
    print(f"   {'state':<6} {'rows as derived (B,C once; D twice)':>36} {'all rows once':>15} {'all rows twice':>15} {'Table 5':>10}")
    summary = {}
    for st in ("2^3S", "2^3P"):
        derived = c0.evaluate_state(inp, st, variant="D_rows_twice", spin_factor=1)["E_SE"]
        once = c0.evaluate_state(inp, st, spin_factor=1)["E_SE"]
        twice = c0.evaluate_state(inp, st, spin_factor=2)["E_SE"]
        printed = t5[(c0.T5_ROWS["E_SE"], st)]["value"]
        f = lambda b: float(b.mid())
        r = lambda b: float(b.rad())
        bc = sum(float(v) for v in inp[st]["spin_rows"]) - sum(float(v) for v in inp[st]["spin_rows_D"])
        summary[st] = (f(derived), f(once), f(twice), float(printed), bc, r(derived))
        print(f"   {st:<6} {f(derived):>36.6f} {f(once):>15.6f} {f(twice):>15.6f} {printed:>10}")
    print("   (each ours is a ball from the inputs' rounding; its radius is at most "
          f"{max(v[5] for v in summary.values()):.1e}; Table 5 is printed to 0.001)")
    print("")
    for st, (der, once, twice, pr, bc, rad) in summary.items():
        print(f"   {st}: Table 5 - (rows as derived) = {pr - der:+.6f}; the Q_B and Q_C rows sum to {bc:+.6f};"
              f" Table 5 - (all rows twice) = {pr - twice:+.6f}")
    print("")
    print("4. The kappa factors of H_B, H_C, H_D (d9_kappa_breit.json, pushed in e145880 before this part of the")
    print("   script existed) against the printed ones (PYP21 lines 342-352):")
    kb = json.loads((HERE / "d9_kappa_breit.json").read_text())
    kap = sp.Symbol("kappa")
    printed_factors = [
        ("electron-nucleus spin-orbit (H_B, H_C)", 1 + 2 * kap, 342, "electron-nucleus spin-orbit"),
        ("electron-electron part of H_B", 1 + sp.Rational(4, 3) * kap, 343, "H_B electron-electron"),
        ("electron-electron part of H_C", sp.Integer(1), 347, "H_C electron-electron"),
        ("H_D", sp.expand(sp.series((1 + kap) ** 2, kap, 0, 2).removeO()), 352, "H_D"),
    ]
    for label, pr_f, line, k in printed_factors:
        o = sp.sympify(kb["factors_first_order"][k], locals={"kappa": kap})
        print(f"   {label:<42} ours {str(o):<14} printed {str(pr_f):<14} {'equal' if sp.simplify(o - pr_f) == 0 else 'differ'}  (line {line})")
    ratio = sp.sympify(kb["B_ee"], locals={"kappa": kap}).subs(kap, 0) / sp.sympify(kb["C_ee"], locals={"kappa": kap}).subs(kap, 0)
    print(f"   ratio of the electron-electron structures of H_B and H_C at kappa = 0: ours {ratio}, printed (-3/4)/(1/4) = -3:"
          f" {'equal' if ratio == -3 else 'differ'}")
    print("   So Q'_B, Q'_C, Q'_D follow from the derivation: Q'_B = (Z/2)(nuclear part) - r/r^3 x (p1 - p2),")
    print("   Q'_C = (Z/2)(nuclear part) with no electron-electron part, Q'_D = 2 Q_D.")
    print("")
    print("Reading (M3, formula side). The traced formula PYP21 prints is what second-order perturbation")
    print("theory gives. With the rows of Tables 2-3 taken as their labels state, it puts the Q_B and Q_C rows")
    print("in once and the Q_D rows twice. Table 5's E_SE matches instead the printed rows all counted twice;")
    print("the difference from our reading is the Q_B and Q_C rows (within the rounding of the printed inputs).")
    print("So either the Q_B and Q_C rows of Tables 2-3 are printed at half the sums their labels state")
    print("(then Table 5 is right), or Table 5 counts them twice (then E_SE is too negative by the sum of those")
    print("rows). Only our own evaluation of the rows (task step 3) can tell which. Not yet checked by W5c.")


if __name__ == "__main__":
    main()
