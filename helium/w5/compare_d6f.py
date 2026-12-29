#!/usr/bin/env python3
"""W5: the [Z^2/r1^4]_eps block and the cross-term block of PYP21r's eq:EH against the sum of our rows.

Run after the rows it sums were pushed: H_5 + H_6 and the kappa part of H_12 (d6_e5_e6.json, commit
c61f633). The chi part of H_13 uses the printed chi (line 339), which is not derived here.

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex, eq:EH (lines 1736-1757). Transcribed by hand, inside
(alpha/pi){ ... + (1<->2) } (lines 1738-1740, 1742, 1744, 1748):
   (11/48) [(Z alpha)^2/r1^4]_eps - (11/24 + s1s2/16) [Z alpha r1/r1^3]_eps . [alpha r/r^3]_eps
   + (1/eps)( -(1/3) [(Z alpha)^2/r1^4]_eps + (2/3) [Z alpha r1/r1^3]_eps . [alpha r/r^3]_eps )
By the paper's own rows (Table tab:Ei1, section sec:EH) these two blocks come only from E_12 + E_13 and
E_5 + E_6. Not compared here: the pi alpha^3 q block (line 1749), which also contains E_2. A comparison
of E_2 with the paper waits for the owner's decision (NOTES 21g), so this script leaves that block out.

  python helium/w5/compare_d6f.py [--sources DIR] > helium/w5/compare_d6f_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
EPS = sp.Symbol("epsilon")
R = sp.Rational

FRAGMENTS = [
    ("eq:EH label", 1736, r"\begin{eqnarray}\label{eq:EH}"),
    ("Z^2/r^4 block a", 1738, r"\bigg\langle \frac{\alpha}{\pi}\bigg\{\frac{11}{48}\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon"),
    ("cross block a", 1739, r"-\bigg(\frac{11}{24}+\frac{\sigma_1\cdot\sigma_2}{16}\bigg)"),
    ("cross block b", 1740, r"\bigg[\frac{Z\alpha\,\vec r_1}{r_1^3}\bigg]_\epsilon\cdot\bigg[\frac{\alpha\,\vec r}{r^3}\bigg]_\epsilon"),
    ("Z^2/r^4 block b", 1742, r"+ \frac{1}{\epsilon}\bigg(-\frac{1}{3}\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon"),
    ("cross block c", 1744, r"&&+\frac23\bigg[\frac{Z\alpha\,\vec r_1}{r_1^3}\bigg]_\epsilon\cdot\bigg[\frac{\alpha\,\vec r}{r^3}\bigg]_\epsilon"),
    ("(1<->2)", 1748, r"&&+(1\leftrightarrow2)\bigg\}"),
    ("chi", 339, r"\chi = \frac{\alpha}{\pi}\bigg(\frac16-\frac{1}{3\epsilon}\bigg)\,,"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def laurent(x, order=0):
    return sp.expand(sp.series(sp.together(x), EPS, 0, order + 1).removeO())


def our_blocks():
    """Our coefficients (alpha/pi units, through eps^0) of {[Z^2/r1^4] + (1<->2)}, {cross + (1<->2)} and
    s1s2 {cross + (1<->2)}: H_12 (kappa part) + chi x (grad_1 V)^2's structure + H_5 + H_6."""
    ours = json.loads((HERE / "d6_e5_e6.json").read_text())
    loc = {"epsilon": EPS}
    h12 = ours["H"]["H12 (kappa part)"]
    h56 = ours["H"]["H5+H6"]
    chi = R(1, 6) - 1 / (3 * EPS)                  # printed (line 339), in alpha/pi units
    # (grad_1 V)^2 = N.N - 2 N.F + F.F (d6_e5_e6.json "nabla1V_squared"), so chi adds chi and -2 chi
    assert ours["nabla1V_squared"] == "(grad_1 V)^2 = N_1.N_1 - 2 N_1.F + F.F"
    n2 = sp.sympify(h12["(alpha/pi) {[(Z alpha)^2/r1^4]_eps + (1<->2)}"]["exact"], locals=loc) + chi
    cr = sp.sympify(h12["(alpha/pi) {[Z alpha r1/r1^3]_eps.[alpha r/r^3]_eps + (1<->2)}"]["exact"], locals=loc) - 2 * chi
    ss = sp.sympify(h56["sigma1.sigma2 (alpha/pi) {[Z alpha r1/r1^3]_eps.[alpha r/r^3]_eps + (1<->2)}"]["exact"], locals=loc)
    return laurent(n2), laurent(cr), laurent(ss)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    print("W5: two blocks of PYP21r's eq:EH (arXiv:2012.00503v2) from our E_5 + E_6 and E_12 (chi as printed)")
    bad = None
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)} fragments found on their lines"
              + (f"; missing: {bad}" if bad else ""))
    else:
        print("source-line check: skipped (no --sources)")
    n2, cr, ss = our_blocks()
    printed = {"[Z^2/r1^4]": R(11, 48) - 1 / (3 * EPS), "cross, spin-independent": R(-11, 24) + 2 / (3 * EPS),
               "cross, sigma1.sigma2": R(-1, 16)}
    ours = {"[Z^2/r1^4]": n2, "cross, spin-independent": cr, "cross, sigma1.sigma2": ss}
    rows = []
    for name in printed:
        for n in (-1, 0):
            p = sp.expand(printed[name]).coeff(EPS, n)
            o = sp.expand(ours[name]).coeff(EPS, n)
            ok = sp.simplify(p - o) == 0
            rows.append({"row": f"{name}, eps^{n}", "printed": str(p), "ours": str(o), "result": "equal" if ok else "DIFFERENT"})
            print(f"  {'equal    ' if ok else 'DIFFERENT'} {name}, eps^{n}: printed {p}; ours {o}")
    n_eq = sum(r["result"] == "equal" for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal (x (alpha/pi){{... + (1<->2)}}; chi as printed, line 339)")
    res = {"rows": rows, "n_equal": n_eq, "n_rows": len(rows),
           "source_check_missing": None if bad is None else [list(b) for b in bad],
           "source": "PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex",
           "not_compared": "the pi alpha^3 q block (contains E_2; waits for the owner's decision, NOTES 21g)"}
    (HERE / "compare_d6f.json").write_text(json.dumps(res, indent=1) + "\n")
    if n_eq != len(rows) or (bad is not None and bad):
        sys.exit(1)


if __name__ == "__main__":
    main()
