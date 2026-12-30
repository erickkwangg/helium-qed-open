#!/usr/bin/env python3
"""W5: compare stage D7 part 7 (d7_lambda.json) with PYP21r's appendix app:lambda.

Run only after d7_lambda.json was pushed (commit 3524d6b, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex. Rows:
  A. Our E_SE's ln(lambda) part without delta (d7_lambda.json, 'E_SE_lnlambda_ours_C1_basis') against the paper's
     E_rad^lambda, eq. D1 (lines 2589-2613), operator by operator in coordinate space. The paper's side is task C1's
     transcription (helium/checks/c1/c1_lambda.py, E_rad_lambda_D1(); C1's cite() entries tie it to its lines, and
     FRAGMENTS below checks them again). Both sides go through the same transforms (C1's to_coordinate()). D1 keeps
     [((P1 - P2).q)^2/q^2], which C1's Schroedinger rewrite takes to coordinate space; our blocks had it turned into
     N1.F and pi q by the identity 2ph:to:3ph (stage D4 part 1b), so this row also tests that the two routes agree.
  B. Two statements of the paper, set beside our checks (not numbers):
     - lines 2697-2701: with the identity's delta term dropped, E^lambda + E_Bethe^lambda = 0;
     - lines 1935-1937: combined with the Bethe logarithm, delta's cutoff dependence disappears, so ln(Lambda) may be
       replaced by ln(alpha^2). The paper shows this in the hydrogenic limit only (app:hydr2).
  C. A reading of line 2699, which says to drop "the second term on the right-hand side" of the identity. As printed,
     the second term is -2 Y1 and the third is the delta term. The script computes both readings with our E_SE.

  python helium/w5/compare_d7h.py [--sources DIR] > helium/w5/compare_d7h_output.txt
"""

import argparse
import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c1"))
import c1_lambda as c1  # noqa: E402

sys.path.insert(0, str(HERE))
import d7_lambda as d7l  # noqa: E402

FRAGMENTS = [
    ("D1 label", 2589, r"\begin{eqnarray}\label{D1}"),
    ("D1: second order", 2591, r"&=&\ln\lambda\bigg\{-\frac{2}{3\pi}"),
    ("D1: delta(r1) bracket", 2595, r"-\frac{2}{15}\bigg(-E_0+\frac{1-11Z}{r_2}+\frac{11}{2}p_2^2\bigg)"),
    ("D1: delta(r1) <1/r>", 2596, r"-\frac{2}{3}\bigg\langle\frac{1}{r}\bigg\rangle"),
    ("D1: Z^2/r1^4", 2598, r"&&-\frac{1}{2}\frac{Z^2}{r_1^4}"),
    ("D1: N.F", 2599, r"+\frac{5}{3}\frac{Z\vec r_1}{r_1^3}\cdot\frac{\vec r}{r^3}"),
    ("D1: p delta p", 2600, r"-\frac{11}{15}p_1^i\,\pi Z\delta^{d}(r_1)\,p_1^i"),
    ("D1: u^2 Z/r1", 2601, r"-\frac23\bigg(E_0+\frac{Z}{r_2}-\frac{1}{r}\bigg)^2\frac{Z}{r_1}"),
    ("D1: u Z^2/r1^2", 2602, r"-\frac43\bigg(E_0+\frac{Z}{r_2}-\frac{1}{r}\bigg)\frac{Z^2}{r^2_1}"),
    ("D1: p^2 Z/r p^2, E0 E4", 2604, r"+\frac13\,p_1^2\frac{Z}{r_1}\,p_2^2+\frac43 E_0\,E^{(4)}"),
    ("D1: E4 <1/r>, Y1", 2605, r"-\frac23E^{(4)}\bigg\langle\frac{1}{r}\bigg\rangle +\frac23 Y_1"),
    ("D1: Breit-type term", 2606, r"-\frac23\,p_1^i\,\frac{Z}{r_1\,r}\bigg(\delta^{ij}+\frac{r^i r^j}{r^2}\bigg)\,p_2^j"),
    ("D1: P1.P2, q^2", 2609, r"\frac{8}{3}\vec P_1\cdot\vec P_2-\frac{16}{15} q^2"),
    ("D1: ((P1-P2).q)^2/q^2", 2610, r"-\frac{4}{3}\frac{\big[(\vec P_1-\vec P_2)\cdot\vec q\big]^2}{q^2}"),
    ("D1: sigma q^2, q", 2611, r"-\frac{2q^2}{9}\sigma_1\cdot\sigma_2+\frac{10\pi}{3}q"),
    ("identity", 2697, r"\frac{Z^2}{r_1^4} = -2\frac{Z^3}{r_1^3} -2 Y_1 - 12 Z^3\pi\,\delta^d(r_1)\,,"),
    ("drop the second term", 2699, r"where we should drop the second term on the right-hand side, in accordance with the procedure of"),
    ("delta-like contributions", 2700, r"omitting all the electron-nucleus  $\delta$-like contributions at this stage of the derivation."),
    ("E^lambda + E_Bethe^lambda = 0", 2701, r"Therefore, we find that $E^\lambda+ E_{\rm{Bethe}}^\lambda = 0$."),
    ("cutoff disappears", 1935, r"Next, we check that the cutoff dependence disappears when Eq.~(\ref{eq:150}) is combined together"),
    ("replace ln Lambda", 1937, r"just replace $\ln\Lambda \to \ln \alpha^2$ in the above expression."),
]


def check_sources(src):
    text = (pathlib.Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def symbols_of(*exprs):
    out = set()
    for e in exprs:
        out |= {s for s in sp.expand(e).free_symbols if s != c1.Z}
    return sorted(out, key=str)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args(argv)
    res = json.loads((HERE / "d7_lambda.json").read_text())
    out = []
    w = out.append
    w("W5: stage D7 part 7 (d7_lambda.json, pushed in 3524d6b) compared with PYP21r's appendix app:lambda")
    w("")
    if args.sources:
        missing = check_sources(args.sources)
        w(f"[sources] {len(FRAGMENTS) - len(missing)} of {len(FRAGMENTS)} cited fragments found on their lines"
          + (f"; MISSING {missing}" if missing else ""))
        w("")

    names = dict(c1.NAMES)
    d7, m = d7l.load_inputs()
    ours = d7l.ours_lnlambda(d7)
    same = str(ours) == res["E_SE_lnlambda_ours_C1_basis"]
    w(f"[input] our ln(lambda) part rebuilt from d7_sum.json equals the one stored in d7_lambda.json: {same}")
    w("")
    leftover_syms = sorted({str(s) for s in symbols_of(ours)} - {str(s) for s in symbols_of(c1.E_rad_lambda_D1())})
    ours_c = c1.to_coordinate(ours)
    d1_c = c1.to_coordinate(c1.E_rad_lambda_D1())
    rows = []
    w("[A] ln(lambda) part of E_SE without delta, coordinate space: ours against eq. D1 (lines 2589-2613)")
    w("    | operator | ours | D1 | equal |")
    w("    |---|---|---|---|")
    for s in symbols_of(ours_c, d1_c):
        a, b = sp.simplify(ours_c.coeff(s)), sp.simplify(d1_c.coeff(s))
        eq = sp.simplify(a - b) == 0
        rows.append({"row": f"A: {names.get(s, str(s))}", "ours": str(a), "printed": str(b), "equal": bool(eq)})
        w(f"    | {names.get(s, str(s))} | {a} | {b} | {'yes' if eq else 'NO'} |")
    whole = sp.expand(ours_c - d1_c) == 0
    w(f"    whole expression equal: {whole}; symbols of ours outside D1's (their coefficients are 0): "
      f"{leftover_syms}")
    w("")

    checks = {c["check"]: c["pass"] for c in res["checks"]}
    w("[B] the paper's statements beside our checks (d7_lambda.json)")
    stB = [
        ("B: E^lambda + E_Bethe^lambda = 0 with the identity's delta term dropped (lines 2697-2701)",
         checks["ln(lambda), pure delta dropped as in C1's row 8: 0"]),
        ("B: cutoff dependence of delta disappears with the Bethe logarithm; ln(Lambda) -> ln(alpha^2) (lines 1935-1937)",
         checks["ln(lambda): every operator's coefficient sums to 0, the pure delta term included"]
         and checks["ln^2(lambda): E_L's C_i terms and delta's ln^2(Lambda) term cancel"]
         and checks["ln(alpha) ln(lambda): delta's -4 ln(alpha) ln(Lambda) and its ln^2(Lambda) cancel"]
         and checks["delta at lambda = 1 equals the value d7_matching.json recorded after the substitution "
                    "ln(Lambda) -> ln(alpha^2)"]),
    ]
    for name, ok in stB:
        rows.append({"row": name, "ours": "holds" if ok else "fails", "printed": "stated", "equal": bool(ok)})
        w(f"    {name}: ours {'holds' if ok else 'FAILS'}")
    w("    (The paper shows the second statement in the hydrogenic limit, app:hydr2; ours is for helium's operators.)")
    w("")

    w("[C] a reading of line 2699 ('drop the second term on the right-hand side' of the identity, line 2697)")
    pre = sp.expand(c1.E_bethe_lambda_from_YPP18() + c1.to_coordinate(d7l.ours_lnlambda(d7))
                    + c1.to_coordinate(c1.E_exch_lambda_PYP20()))
    drop_delta = sp.expand(c1.drop_pure_delta(pre.subs(c1.Z2r14, -2 * c1.Z3r13 - 2 * c1.Y1)))
    drop_y1 = sp.expand(c1.drop_pure_delta(pre.subs(c1.Z2r14, -2 * c1.Z3r13 - 12 * c1.Z**2 * c1.dpure)))
    left = [names.get(s, str(s)) for s in symbols_of(drop_y1) if sp.simplify(drop_y1.coeff(s)) != 0]
    w(f"    the delta term dropped (the third term as printed): non-delta sum = {drop_delta}")
    w(f"    -2 Y1 dropped (the second term as printed): {len(left)} operators left: {left}")
    w("    So the step needs the delta term dropped, as C1 and stage D7 part 7 read it; 'second' counts the terms")
    w("    differently from the print. A reading of the wording; no expression of the paper changes.")
    w("")

    n_eq = sum(r["equal"] for r in rows)
    w(f"{n_eq} of {len(rows)} rows equal")
    result = {"compared_with": "PYP21r arXiv:2012.00503v2, app:lambda (eq. D1, lines 2589-2613; lines 2697-2701) "
                               "and lines 1935-1937",
              "paper_side_transcription": "helium/checks/c1/c1_lambda.py E_rad_lambda_D1() (task C1)",
              "rows": rows, "rows_equal": n_eq, "rows_total": len(rows),
              "whole_D1_equal": bool(whole), "input_equals_stored": bool(same),
              "reading_line_2699": {"delta_dropped_sum": str(drop_delta), "Y1_dropped_operators_left": left}}
    (HERE / "compare_d7h.json").write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n")
    print("\n".join(out))
    return 0 if n_eq == len(rows) and whole and same and drop_delta == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
