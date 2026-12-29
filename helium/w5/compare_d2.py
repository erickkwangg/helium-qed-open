#!/usr/bin/env python3
"""W5: compare stage D2 part 1 (d2_h5_se.json) with PYP21r's E_H0^B and H'^(5)_SE.

Run only after d2_h5_se.json was pushed (commit 2d17ffd, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex: eq:30 (E_H0^B, lines 466-467; its spin-independent coefficient
F1'(0) + kappa/4 of nabla_1^2 V), eq:hma5a (lines 478-483: the spin-independent part (alpha/pi)(I_eps - 1/(6 eps)) and
its d -> 3 form (alpha/pi)[5/18 + (1/3) ln(alpha^-2) - (1/3) ln(2 lambda)]). Transcribed below by hand; --sources
checks that each cited line contains the quoted LaTeX. With D1's F1'(0) and kappa = F2(0) the printed eq:30 coefficient
is evaluated here from D1's output, so the second row tests the combination, not D1 again.

  python helium/w5/compare_d2.py [--sources DIR] > helium/w5/compare_d2_output.txt
"""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
eps = sp.Symbol("epsilon")
F1p, kappa = sp.symbols("F1p kappa")
al, lam = sp.symbols("alpha lambda", positive=True)

FRAGMENTS = [
    ("eq:30", 466, r"E_{H0}^B = \Big< \Big[F'_1(0)+\frac{1}{4}\kappa\Big] \nabla^2_1 V"),
    ("eq:hma5a line 1", 479, r"\frac{\alpha}{\pi }\bigg(\mathcal{I}_\epsilon-\frac{1}{6\epsilon}\bigg)"),
    ("eq:hma5a line 1 (operator)", 480, r"\big(\nabla_1^2 V + \nabla_2^2 V\big)"),
    ("eq:hma5a d -> 3", 483, r"\frac{\alpha}{\pi }\bigg[\frac{5}{18}+\frac13\ln(\alpha^{-2})-\frac13\ln(2\lambda)\bigg]"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d2_h5_se.json").read_text())
    d1 = json.loads((HERE / "d1_form_factors.json").read_text())
    print("W5 stage D2 part 1: the spin-independent alpha^5 self-energy operator, ours against PYP21r (arXiv:2012.00503v2)")
    print("Ours: helium/w5/d2_h5_se.json (pushed in 2d17ffd before this script existed); its checks pass: "
          f"{ours['all_checks_pass']}.")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("")
    loc = {"epsilon": eps, "F1p": F1p, "kappa": kappa, "alpha": al, "lambda": lam}
    f1p = sp.sympify(d1["exact_in_eps"]["F1"]["Q^1"], locals=loc)
    k0 = sp.sympify(d1["exact_in_eps"]["F2"]["Q^0"], locals=loc)
    printed_eq30 = F1p + kappa / 4                                   # line 466
    printed_h5_extra = -1 / (6 * eps)                                 # line 479: I_eps - 1/(6 eps)
    printed_d3 = sp.Rational(5, 18) + sp.log(al**-2) / 3 - sp.log(2 * lam) / 3  # line 483
    rows = [
        ("E_H0^B: coefficient of nabla_1^2 V (eq:30, 466)", sp.sympify(ours["radiative"], locals=loc), printed_eq30),
        ("eq:30's coefficient with D1's F1'(0), kappa = -1/(6 eps) of eq:hma5a (479)",
         sp.sympify(ours["E_H0_spin_independent_exact"], locals=loc), sp.simplify(printed_eq30.subs({F1p: f1p, kappa: k0}))),
        ("the same against eq:hma5a's -1/(6 eps), all orders in eps (479)",
         sp.sympify(ours["E_H0_spin_independent_exact"], locals=loc), printed_h5_extra),
        ("H'^(5)_SE at d = 3, Lambda = alpha^2 lambda (483)",
         sp.sympify(ours["d3_limit_at_Lambda_alpha2_lambda"].replace("lambda", "lam"), locals=dict(loc, lam=lam)),
         printed_d3),
    ]
    n_eq = 0
    w = max(len(r[0]) for r in rows)
    print(f"  {'row (PYP21r line)':<{w}}  {'ours':<44}  {'printed':<44}  result")
    out = []
    for name, o, p in rows:
        eq = sp.simplify(sp.expand_log(o - p, force=True)) == 0
        n_eq += eq
        print(f"  {name:<{w}}  {str(o):<44}  {str(p):<44}  {'equal' if eq else 'DIFFERENT'}")
        out.append({"row": name, "ours": str(o), "printed": str(p), "equal": bool(eq)})
    print("")
    print(f"{n_eq} of {len(rows)} rows equal.")
    print("Not compared: the spin-dependent parts of H^(5)_SE (the sigma1.sigma2 delta term of eq:hma5a, E_H0^A of eq:29 and")
    print("H''^(5)_SE of eq:hma5b). The kappa factors of the spin-dependent operators that task step 3 used were derived")
    print("separately (stage D9 part 2a, d9_kappa_breit.py).")
    (HERE / "compare_d2.json").write_text(json.dumps({"rows": out, "n_equal": int(n_eq), "n_rows": len(rows)}, indent=1) + "\n")


if __name__ == "__main__":
    main()
