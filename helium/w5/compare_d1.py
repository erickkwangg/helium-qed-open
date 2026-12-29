#!/usr/bin/env python3
"""W5: compare stage D1 (d1_form_factors.json) with PYP21r's one-loop form-factor expansions.

Run only after d1_form_factors.json was pushed (commit 9021a59, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex, Appendix A (app:ffactors): the definition eq. (A1) (lines
2490-2494; F1 and F2 are functions of the Lorentz square q0^2 - q^2, q the outgoing photon momentum, line 2497) and the
small-q expansions in D = 4 - 2 eps (lines 2501-2511), which PYP21r cites to Bonciani, Mastrolia and Remiddi 2003
(line 2474). The printed expressions are transcribed below by hand, term by term; --sources checks that each cited
line contains the quoted LaTeX.

Ours use q = p' - p (the incoming photon momentum); F1 and F2 depend only on q^2, so the sign of q does not matter,
and our F2(0) = +1/2 (alpha/pi) is the physical sign (check 3 of D1).

  python helium/w5/compare_d1.py [--sources DIR] > helium/w5/compare_d1_output.txt
"""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
eps = sp.Symbol("epsilon")
R = sp.Rational

# PYP21r lines 2501-2511, by hand: coefficient of q^(2n) in units of alpha/pi
PRINTED = {
    ("F1", 1): R(-1, 8) - 1 / (6 * eps) - eps / 2,          # lines 2501-2502
    ("F1", 2): R(-11, 240) - 1 / (40 * eps) - R(5, 48) * eps,  # lines 2504-2505
    ("F2", 0): R(1, 2) + 2 * eps,                           # line 2508
    ("F2", 1): R(1, 12) + R(5, 12) * eps,                    # line 2509
    ("F2", 2): R(1, 60) + R(11, 120) * eps,                  # line 2511
}
FRAGMENTS = [
    ("A1: argument q0^2 - q^2", 2492, r"\gamma_\mu + \gamma_\mu\,F_1\big(q_0^2-q^2\big)"),
    ("q outgoing", 2497, r"where $q$ is the outgoing photon momentum."),
    ("D = 4 - 2 eps, Bonciani et al.", 2498, r"$D=4-2\epsilon$ is \cite{bonciani:03}"),
    ("F1 q^2", 2501, r"F_1^{(1)}\big(q^2\big) &=& \frac{\alpha}{\pi}\,\biggl[q^2 \left( - {1 \over 8}"),
    ("F1 q^2 (cont.)", 2502, r"- {1 \over 6\epsilon} - {1 \over 2} \epsilon \right)"),
    ("F1 q^4", 2504, r"+ q^4 \left( - {11 \over 240} - {1 \over 40\epsilon}"),
    ("F1 q^4 (cont.)", 2505, r"- {5 \over 48} \epsilon \right)\biggr]"),
    ("F2", 2507, r"F_2^{(1)}\big(q^2\big) &=&  \frac{\alpha}{\pi}\,\biggl["),
    ("F2 q^0", 2508, r"{1 \over 2} + 2 \epsilon"),
    ("F2 q^2", 2509, r"+ q^2 \left( {1 \over 12} + {5 \over 12} \epsilon  \right)"),
    ("F2 q^4", 2511, r"+ q^4 \left( {1 \over 60} + {11 \over 120} \epsilon  \right)\biggr]"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d1_form_factors.json").read_text())
    print("W5 stage D1: the one-loop form factors, ours against PYP21r Appendix A (arXiv:2012.00503v2, lines 2501-2511)")
    print("Ours: helium/w5/d1_form_factors.json (pushed in 9021a59 before this script existed); its checks pass: "
          f"{ours['all_checks_pass']}.")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("Units alpha/pi; D = 4 - 2 eps; on the per-loop factor, see the note at the end.")
    print("")
    loc = {"epsilon": eps}
    rows, n_eq = [], 0
    for (ff, n), printed in PRINTED.items():
        key = f"Q^{n}"
        o = sp.sympify((ours["F1_minus_F1_0"] if ff == "F1" else ours["F2"])[key], locals=loc)
        eq = sp.simplify(o - printed) == 0
        n_eq += eq
        rows.append((f"{ff}: coefficient of q^{2 * n}", o, printed, eq))
    w = max(len(r[0]) for r in rows)
    print(f"  {'row':<{w}}  {'ours':<36}  {'printed':<36}  result")
    for name, o, p, eq in rows:
        print(f"  {name:<{w}}  {str(sp.expand(o)):<36}  {str(sp.expand(p)):<36}  {'equal' if eq else 'DIFFERENT'}")
    print("")
    print(f"{n_eq} of {len(rows)} rows equal.")
    print("Note: ours pull out (4 pi)^eps Gamma(1 + eps) per loop, with mu = m (NOTES section 0). Another common factor,")
    print("(4 pi)^eps exp(-gamma eps) or (4 pi)^eps/Gamma(1 - eps), differs from it at eps^2, which would change the O(eps)")
    print("term of a row with a 1/eps pole by a multiple of pi^2. The printed rows have no pi^2, which fits our factor.")
    (HERE / "compare_d1.json").write_text(json.dumps({"rows": [{"row": r[0], "ours": str(r[1]), "printed": str(r[2]),
                                                                  "equal": bool(r[3])} for r in rows],
                                                        "n_equal": int(n_eq), "n_rows": len(rows)}, indent=1) + "\n")


if __name__ == "__main__":
    main()
