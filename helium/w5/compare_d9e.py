#!/usr/bin/env python3
"""W5: stage D9 part 4b (d9_ident.json and its output, pushed in 08f25b3 before this script existed) against PYP21's
identity (ident).

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex lines 262-266, transcribed by hand:
    p^i (delta^ij/r^3 - 3 r^i r^j/r^5) p^j = (2 pi/3) p delta^3(r) p + (Z/4)(r1/r1^3 - r2/r2^3).r/r^3 - 1/(2 r^4).
Ours: Q64 = (2 pi/3) D + A/2 with D = <p delta^3(r) p> and A = <F.grad_r V>, solved in code from the commutator
(d9_ident_output.txt, step 5), and F.grad_r V = (Z/2)(r1/r1^3 - r2/r2^3).r/r^3 - 1/r^4 for helium's potential (a
check of d9_ident.json). The left side is Q64's operator (Table 4, line 832), as a principal value.

  python helium/w5/compare_d9e.py [--sources DIR] > helium/w5/compare_d9e_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
FRAGMENTS = [
    ("left side", 263, r"&\ p^i\,\biggl(\frac{\delta^{ij}}{r^3}-3\frac{r^i r^j}{r^5}\biggr)\,p^j"),
    ("p delta p", 264, r"=\frac{2\pi}{3}\,\vec{p}\,\delta^{3}(r)\,\vec{p}"),
    ("Z term", 265, r"+\frac Z4\,\biggl(\frac{\vec{r}_1}{r_1^3}-\frac{\vec{r}_2}{r_2^3}\biggr)"),
    ("1/r^4 term", 266, r"\cdot\frac{\vec{r}}{r^3}-\frac{1}{2\,r^4}\,."),
    ("Table 4: Q64", 832, r"$Q_{64}$ & $p^i (\delta^{ij}r^2-3r^i r^j)/r^5 p^j$"),
]


def check_sources(src):
    squash = lambda s: "".join(s.split())  # noqa: E731
    text = (Path(src) / "pyp21" / "hea7lamb_v2.tex").read_text().splitlines()
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources")
    a = ap.parse_args(argv)
    d = json.loads((HERE / "d9_ident.json").read_text())
    out_lines = (HERE / "d9_ident_output.txt").read_text().splitlines()
    sol = [ln.split("=", 1)[1] for ln in out_lines if ln.strip().startswith("Q64 = ") and "A" in ln and "D" in ln]
    assert len(sol) == 1, sol
    D, A, Z = sp.symbols("D A Z")
    q64 = sp.sympify(sol[0], locals={"D": D, "A": A, "pi": sp.pi})
    helium_ok = [c["pass"] for c in d["checks"] if c["check"].startswith("helium: F.grad_r V")]
    assert helium_ok == [True]
    # A = (Z/2) X - Y with X = (r1/r1^3 - r2/r2^3).r/r^3 and Y = 1/r^4
    Xs, Ys = sp.symbols("X Y")
    ours_full = sp.expand(q64.subs(A, Z / 2 * Xs - Ys))
    ours = {"p delta^3(r) p": ours_full.coeff(D), "(r1/r1^3 - r2/r2^3).r/r^3": ours_full.coeff(Xs),
            "1/r^4": ours_full.coeff(Ys)}
    printed = {"p delta^3(r) p": (2 * sp.pi / 3, 264), "(r1/r1^3 - r2/r2^3).r/r^3": (Z / 4, 265),
               "1/r^4": (-sp.Rational(1, 2), 266)}
    print("W5 stage D9 part 4b (d9_ident.json, pushed in 08f25b3) against PYP21's identity (ident), lines 262-266")
    print(f"Our derivation's own checks: all pass = {d['all_checks_pass']}; solved form Q64 = {q64}")
    print("")
    rows = []
    print(f"{'term':30} {'ours':10} {'printed':10} {'line':5} verdict")
    for k, (p, line) in printed.items():
        eq = sp.simplify(ours[k] - p) == 0
        rows.append({"term": k, "ours": str(ours[k]), "printed": str(p), "line": line,
                     "verdict": "equal" if eq else "DIFFERENT"})
        print(f"{k:30} {str(ours[k]):10} {str(p):10} {line:<5} {'equal' if eq else 'DIFFERENT'}")
    n_eq = sum(r["verdict"] == "equal" for r in rows)
    print("")
    print(f"Rows: {len(rows)}; equal: {n_eq}")
    bad = None
    if a.sources:
        bad = check_sources(a.sources)
        print(f"Cited fragments on their lines: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)}" + (f"; missing {bad}" if bad else ""))
    (HERE / "compare_d9e.json").write_text(json.dumps({"rows": rows, "equal": n_eq, "n_rows": len(rows),
                                                       "source_check_missing": bad}, indent=1) + "\n")
    return 0 if n_eq == len(rows) and not bad else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
