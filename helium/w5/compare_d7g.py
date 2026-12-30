#!/usr/bin/env python3
"""W5: stage D7 part 6 (d7_coord.json, pushed in 64bd17a before this script existed) against PYP21r's SE:coord.

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex. Transcribed by hand, SE:coord (lines 2024-2031), with the
overall factor alpha^7 pulled out (line 2023):
  p delta^3(r) p:                           -(2108/675 + (196/45) ln(alpha^-2/2))
  P^i P^j (delta^ij r^2 - 3 r^i r^j)/r^5:    -1/(60 pi)
  p^i (delta^ij r^2 - 3 r^i r^j)/r^5 p^j:    +1/(15 pi)
  1/r^4: (1/(3 pi)) (... + 6 ln(alpha^-2/2) - 2 ln 2 - 4 gamma - 4 ln r)   (line 2029).
Not compared: the rational and ln 2 parts of the 1/r^4 coefficient. They contain E_2 (our h2), whose comparison with
the paper waits for the owner (NOTES 21g). Compared instead: the 1/r^4 coefficient's ln(alpha^-2) and gamma parts,
and the ln r/r^4 coefficient, none of which E_2 can reach (h2 is a pure number entering as -h2/pi, d7_coord.json).
lambda -> 1 as in the paper (line 1787), after the check that ln(lambda) enters only through lnLambda_eps.
The source-line check also finds the kernel identities and triplet rules used (lines 2003-2018) and the transforms of
Appendix app:Fourier (lines 2823-2848).

  python helium/w5/compare_d7g.py [--sources DIR] > helium/w5/compare_d7g_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
R = sp.Rational
L, LNLAM, LNA, H2, GAMMA, LA2 = sp.symbols("L lnlambda lnalpha h2 gamma_E lnalpham2")
ln2 = sp.log(2)

FRAGMENTS = [
    ("lambda -> 1", 1787, r"Therefore, we can just set $\lambda \to 1$ everywhere."),
    ("(P1-P2)^2", 2005, r"&=&q^2+4\, \vec p\cdot\vec p \,{}'\,,"),
    ("P1.P2", 2008, r"= \frac14\Big(P^2-q^2-4\, \vec p\cdot\vec p \,{}'\Big)\,,"),
    ("(P1.q)(P2.q)/q^2 a", 2012, r"&=&\Big(\frac14P^iP^j-p^i p'^j\Big)\frac{q^i q^j-\frac{\delta^{ij}}{3}q^2}{q^2}"),
    ("(P1.q)(P2.q)/q^2 b", 2013, r"-\frac14q^2+\frac{1}{12}P^2-\frac13\,\vec p\cdot\vec p \,{}'\,."),
    ("sigma1.sigma2 = 2", 2015, r"we employ the relation $\sigma_1\cdot\sigma_2 =2$ valid in $d = 3$"),
    ("triplet rule", 2016, r"the operators $P^2\,\delta^3(r)$ and  $p^2\,\delta^3(r)$ vanish for triplet states."),
    ("q^2 rule", 2017, r"we perform the replacement $ q^2\rightarrow-2\,\vec p\cdot\vec p \,{}' $"),
    ("alpha^7", 2023, r"$\alpha^7$ pulled out),"),
    ("SE:coord label", 2024, r"\begin{eqnarray}\label{SE:coord}"),
    ("SE:coord pdp", 2026, r"-\bigg(\frac{2108}{675}+\frac{196}{45}\ln\frac{\alpha^{-2}}{2} \bigg)"),
    ("SE:coord pdp operator", 2027, r"\vec p\,\delta^3(r)\,\vec p"),
    ("SE:coord tensors", 2028, r"-\frac{1}{60\pi}P^iP^j\frac{(\delta^{ij}r^2-3r^i r^j)}{r^5}+\frac{1}{15\pi}p^i\frac{(\delta^{ij}r^2-3r^i r^j)}{r^5}p^j"),
    ("SE:coord 1/r^4 (logs, gamma, ln r only)", 2029, r"+6\ln\frac{\alpha^{-2}}{2}-2\ln2-4\gamma-4\ln r"),
    ("SE:coord 1/r^4 prefactor", 2029, r"&&+\frac{1}{3\pi\,r^4}\bigg("),
    ("1/r^4 transform", 2833, r"-\pi^2\,q\,."),
    ("ln r/r^4 transform label", 2837, r"\begin{eqnarray}\label{eq:G6}"),
    ("ln r/r^4 transform", 2847, r"\pi^2\bigg(-\frac32+\gamma+\ln q\bigg)\,q\,."),
    ("1/r^4 subtraction", 2828, r"4\pi \delta^3(r)\,\frac{1}{\varepsilon}\bigg]"),
    ("ln r/r^4 subtraction", 2842, r"4\pi \delta^3(r)\,\frac{1+\ln\varepsilon}{\varepsilon}\bigg]"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None, help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    print("W5 stage D7 part 6 against PYP21r's SE:coord (lines 2024-2031), E_2-free coefficients only")
    bad = None
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)} fragments found"
              + (f"; missing: {bad}" if bad else ""))
    else:
        print("source-line check: skipped (no --sources)")
    ours = json.loads((HERE / "d7_coord.json").read_text())
    assert ours["all_checks_pass"]
    loc = {"L": L, "lnlambda": LNLAM, "lnalpha": LNA, "h2": H2, "gamma_E": GAMMA}
    op = {k: sp.sympify(v, locals=loc) for k, v in ours["operators"].items()}
    for k, v in op.items():
        assert sp.expand(v.coeff(LNLAM) + 2 * v.coeff(L)) == 0, k
    print("lambda: our ln(lambda) coefficients are -2 times the L coefficients, so lambda -> 1 (line 1787) is "
          "lnLambda_eps -> L")
    # lambda -> 1; L = 2 ln(alpha^-2) - 2 ln 2; ln(alpha) = -ln(alpha^-2)/2
    to_paper = {LNLAM: 0, L: 2 * LA2 - 2 * ln2, LNA: -LA2 / 2}
    o = {k: sp.expand(v.subs(to_paper)) for k, v in op.items()}
    lnh = LA2 - ln2          # ln(alpha^-2/2)
    rows = []

    def row(what, ov, pv, note=""):
        ok = sp.simplify(sp.expand(ov - pv)) == 0
        rows.append({"row": what, "ours": str(ov), "printed": str(pv), "result": "equal" if ok else "DIFFERENT",
                     "note": note})
        print(f"  {'equal    ' if ok else 'DIFFERENT'} {what}: ours {ov}; printed {pv}" + (f"  ({note})" if note else ""))

    row("p delta^3(r) p", o["p delta^3(r) p"], -(R(2108, 675) + R(196, 45) * lnh), "line 2026")
    row("P^i P^j (delta^ij r^2 - 3 r^i r^j)/r^5", o["P^i P^j (delta^ij r^2 - 3 r^i r^j)/r^5"], -1 / (60 * sp.pi),
        "line 2028")
    row("p^i (delta^ij r^2 - 3 r^i r^j)/r^5 p^j", o["p^i (delta^ij r^2 - 3 r^i r^j)/r^5 p^j"], 1 / (15 * sp.pi),
        "line 2028")
    row("ln r/r^4", o["ln r/r^4"], -4 / (3 * sp.pi), "line 2029")
    r4 = o["1/r^4"]
    printed_r4_logs = sp.expand((6 * lnh - 2 * ln2 - 4 * GAMMA) / (3 * sp.pi))   # line 2029 without its rational part
    row("1/r^4: the ln(alpha^-2) coefficient", r4.coeff(LA2), printed_r4_logs.coeff(LA2),
        "line 2029; E_2 cannot reach it")
    row("1/r^4: the gamma coefficient", r4.coeff(GAMMA), printed_r4_logs.coeff(GAMMA),
        "line 2029; from the transform of q ln q (line 2847)")
    n_eq = sum(r["result"] == "equal" for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal")
    print("not compared: the rational and ln 2 parts of the 1/r^4 coefficient (they contain E_2; NOTES 21g)")
    res = {"rows": rows, "n_equal": n_eq, "n_rows": len(rows),
           "not_compared": "the rational and ln 2 parts of the 1/r^4 coefficient (they contain E_2, whose comparison "
                           "waits for the owner, NOTES 21g)",
           "source_check_missing": None if bad is None else [list(b) for b in bad],
           "source": "PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex"}
    (HERE / "compare_d7g.json").write_text(json.dumps(res, indent=1) + "\n")
    if n_eq != len(rows) or (bad is not None and bad):
        sys.exit(1)


if __name__ == "__main__":
    main()
