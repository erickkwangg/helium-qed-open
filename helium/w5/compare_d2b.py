#!/usr/bin/env python3
"""W5: compare stage D2 part 2 (d2_static_p4.json) with the static, spin-independent part of PYP21r's NRQED Hamiltonian.

Run only after d2_static_p4.json was pushed (commit 138abb8, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex: delta H_1 (eq. trafo3, lines 286-304) and delta H_2 (eq. trafo3b,
lines 306-311). Their terms linear in a static A^0 and independent of the spin, transcribed by hand (m = 1, V = e A^0,
E = -grad A^0, so e div E = -nabla^2 V):
  line 288        e A^0                                      -> V
  lines 291-292   -(e/8)(1 + 2 kappa) div E                  -> (1/8)(1 + 2 kappa) nabla^2 V
  lines 300-301   ((3 + 4 kappa)/64) e {p^2, div E}          -> -((3 + 4 kappa)/64) {p^2, nabla^2 V}
  line 302        (5 i e/128) [p^2, {p, E}]                  -> 0 on the energy shell (<p'|[p^2, X]|p> = (p'^2 - p^2) X)
  line 307        e [F1'(0) Delta + F1''(0) Delta^2/2] A^0   -> F1'(0) nabla^2 V + (F1''(0)/2) nabla^4 V
  line 311        -(e/8)[F1'(0) + 2 F2'(0)] Delta div E      -> (1/8)[F1'(0) + 2 F2'(0)] nabla^4 V
The terms with A, B, the spin, E^2 or p^6 are not linear in a static A^0 without spin, so this part of the comparison
does not test them.

  python helium/w5/compare_d2b.py [--sources DIR] > helium/w5/compare_d2b_output.txt
"""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
F1p, F1pp, F2p, kappa = sp.symbols("F1p F1pp F2p kappa")
R = sp.Rational

PRINTED = {
    "nabla^2 V": R(1, 8) * (1 + 2 * kappa) + F1p,
    "nabla^4 V": F1pp / 2 + R(1, 8) * (F1p + 2 * F2p),
    "{p^2, nabla^2 V}": -(3 + 4 * kappa) / R(64),
}
FRAGMENTS = [
    ("eA^0", 288, r"e A^0 -"),
    ("Darwin with kappa", 291, r"-\frac{e}{8\,m^2}\,(1+2\,\kappa)\,"),
    ("Darwin operator", 292, r"\left[\vec\nabla\cdot\vec E+\sigma^{ij}\,\{E^i,\pi^j\}\right]"),
    ("p^2 Darwin", 300, r"+\frac{3+4\,\kappa}{64\,m^4}e\,"),
    ("p^2 Darwin operator", 301, r"\bigl\{\vec p^{\;2},\,\vec\nabla\cdot\vec E+\sigma^{ij}\,\{E^i,p^j\}\bigr\}"),
    ("commutator term", 302, r"+ \frac{5\,{\rm i}\,e}{128 m^4}\,[p^2, \{\vec{p}\,,\,\vec{E}\}  ]"),
    ("F1 terms", 307, r"e\Big[F'_1(0)\,\Delta + \frac12F''_1(0)\,\Delta^2\Big] A^0"),
    ("F1', F2' Darwin", 311, r"-\frac{e}{8\,m^4}\,\big[F'_1(0)+2\,F'_2(0)\big]\,\Delta\,\vec\nabla\cdot\vec E"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d2_static_p4.json").read_text())
    print("W5 stage D2 part 2: the static spin-independent NRQED Hamiltonian through 1/m^4 on the energy shell,")
    print("ours against PYP21r's delta H_1 + delta H_2 (arXiv:2012.00503v2, eqs. trafo3 and trafo3b)")
    print("Ours: helium/w5/d2_static_p4.json (pushed in 138abb8 before this script existed); its checks pass: "
          f"{ours['all_checks_pass']}.")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("")
    loc = {"F1p": F1p, "F1pp": F1pp, "F2p": F2p, "kappa": kappa}
    rows, n_eq = [], 0
    for op, printed in PRINTED.items():
        o = sp.sympify(ours["general"][op], locals=loc)
        eq = sp.simplify(o - printed) == 0
        n_eq += eq
        rows.append({"operator": op, "ours": str(o), "printed": str(sp.expand(printed)), "equal": bool(eq)})
        print(f"  coefficient of {op:<17}  ours {str(o):<32}  printed {str(sp.expand(printed)):<32}  "
              f"{'equal' if eq else 'DIFFERENT'}")
    print("")
    print(f"{n_eq} of {len(rows)} rows equal (the line-302 commutator term is zero on the energy shell, as ours has no")
    print("other operator).")
    (HERE / "compare_d2b.json").write_text(json.dumps({"rows": rows, "n_equal": int(n_eq), "n_rows": len(rows)},
                                                      indent=1) + "\n")


if __name__ == "__main__":
    main()
