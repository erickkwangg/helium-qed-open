#!/usr/bin/env python3
"""W5: stage D7 part 5 (d7_matching.json, pushed in 77b68df before this script existed) against PYP21r.

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex. Transcribed by hand:
  chi (line 339): chi = (alpha/pi)(1/6 - 1/(3 eps)), so chi0 = 1/6;
  F_H, eq. annals (lines 1900-1905): -121/60 + (5/2) zeta(3) - (5/18) pi^2 - (61/90) ln 2 - 3 ln^2 2
      + ln(Z alpha)(163/30 - 4 ln 2 - 4 ln Lambda) - (5/3) ln Lambda - (22/3) ln 2 ln Lambda + ln^2 Lambda;
  eq. 1S (lines 1919-1922): (pi/Z^6) E(hydr, 1S) = -7271/1800 + (221/30) ln 2 - 4 ln^2 2
      + ln Lambda (29/15 - 4 ln 2 - 4 ln Z) + ln Z (163/30 - 4 ln 2) + delta;
  eq:150 (lines 1930-1932): delta = 3641/1800 - (362/45) ln 2 + ln^2 2 + (5/2) zeta(3) - (5/18) pi^2
      + ln alpha (163/30 - 4 ln 2) + ln Lambda (-18/5 - 4 ln alpha - (10/3) ln 2) + ln^2 Lambda;
  eq:151 (lines 1939-1945): delta = 3641/1800 - (362/45) ln 2 + ln^2 2 + (5/2) zeta(3) - (5/18) pi^2
      + ln(alpha^-2)(53/60 + (16/3) ln 2) - ln^2(alpha^-2).
eq:151 follows from eq:150 by the paper's replacement ln Lambda -> ln alpha^2 (lines 1935-1937, from its
Appendix app:hydr2), which is not derived here; that row compares our delta after the same replacement.
The first row checks that C8's imported F_H (from PYP21's He+ formula) equals PYP21r's eq. annals.

  python helium/w5/compare_d7f.py [--sources DIR] > helium/w5/compare_d7f_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
R = sp.Rational
Z = sp.Symbol("Z", positive=True)
LNA, LNBIG = sp.symbols("lnalpha lnLambda")
ln2 = sp.log(2)

FRAGMENTS = [
    ("chi", 339, r"\chi = \frac{\alpha}{\pi}\bigg(\frac16-\frac{1}{3\epsilon}\bigg)\,,"),
    ("annals label", 1900, r"\begin{equation}\label{annals}"),
    ("annals a", 1901, r"F_H  =-\frac{121}{60} + \frac52\zeta(3) - \frac{5}{18}\pi^2 - \frac{61}{90}\ln2 - 3\ln^22"),
    ("annals b", 1902, r"+\ln(Z\alpha)\bigg(\frac{163}{30} - 4 \ln2 - 4\ln\Lambda\bigg)"),
    ("annals c", 1905, r"- \frac{5}{3}\ln\Lambda-\frac{22}{3}\ln2\ln\Lambda + \ln^2\Lambda\,."),
    ("L'", 1915, r"=-2\ln\Lambda-2\ln2\,."),
    ("1S label", 1919, r"\begin{equation}\label{1S}"),
    ("1S a", 1920, r"\frac{\pi}{Z^6} E^{(7)}_{\rm SE}({\rm hydr},1S) =-\frac{7271}{1800}+\frac{221}{30}\ln2-4\ln^22+\ln\Lambda"),
    ("1S b", 1921, r"\bigg(\frac{29}{15}-4\ln2-4\ln Z\bigg)"),
    ("1S c", 1922, r"+\ln Z\bigg(\frac{163}{30}-4\ln2\bigg) + \delta\,."),
    ("150 label", 1930, r"\label{eq:150}"),
    ("150 a", 1931, r"\delta = \frac{3641}{1800}-\frac{362}{45}\ln2+\ln^22+\frac52\zeta(3)-\frac{5}{18}\pi^2"),
    ("150 b", 1932, r"+\ln\alpha\Big(\frac{163}{30}-4\ln2\Big)+\ln\Lambda\Big(-\frac{18}{5}-4\ln\alpha-\frac{10}{3}\ln2\Big)+\ln^2\Lambda\,."),
    ("replacement", 1937, r"just replace $\ln\Lambda \to \ln \alpha^2$ in the above expression."),
    ("151 label", 1939, r"\begin{eqnarray}\label{eq:151}"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    bad = [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]
    # eq:151's body, lines 1940-1946, as one squashed block
    block = "".join("".join(text[k - 1].split()) for k in range(1940, 1947))
    for frag in (r"\frac{3641}{1800}-\frac{362}{45}\ln2+\ln^22+\frac52\zeta(3)-\frac{5}{18}\pi^2",
                 r"+\ln\alpha^{-2}\bigg(\frac{53}{60}+\frac{16}{3}\ln2\bigg)", r"-\ln^2\alpha^{-2}"):
        if "".join(frag.split()) not in block:
            bad.append(("eq:151 body", frag))
    return bad


def logs(x):
    return sp.expand(sp.expand_log(sp.expand(x), force=True))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None, help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    print("W5 stage D7 part 5 against PYP21r's chi (line 339), eq. annals, eq. 1S, eq:150 and eq:151")
    bad = None
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) + 3 - len(bad)} of {len(FRAGMENTS) + 3} fragments found"
              + (f"; missing: {bad}" if bad else ""))
    else:
        print("source-line check: skipped (no --sources)")
    ours = json.loads((HERE / "d7_matching.json").read_text())
    assert ours["all_checks_pass"]
    loc = {"Z": Z, "lnalpha": LNA, "lnLambda": LNBIG}
    rows = []

    def row(what, o, p, note=""):
        ok = sp.simplify(logs(o) - logs(p)) == 0
        rows.append({"row": what, "ours": str(o), "printed": str(p), "result": "equal" if ok else "DIFFERENT", "note": note})
        print(f"  {'equal    ' if ok else 'DIFFERENT'} {what}: ours {o}; printed {p}" + (f"  ({note})" if note else ""))

    lnza = sp.log(Z) + LNA
    annals = (R(-121, 60) + R(5, 2) * sp.zeta(3) - R(5, 18) * sp.pi ** 2 - R(61, 90) * ln2 - 3 * ln2 ** 2
              + lnza * (R(163, 30) - 4 * ln2 - 4 * LNBIG) - R(5, 3) * LNBIG - R(22, 3) * ln2 * LNBIG + LNBIG ** 2)
    row("input: C8's F_H (PYP21 lines 679-684) = PYP21r's eq. annals", sp.sympify(ours["F_H"], locals=loc), annals)
    row("chi0 from delta's independence of Z", sp.sympify(ours["chi0"]), R(1, 6), "printed chi, line 339")
    one_s = (R(-7271, 1800) + R(221, 30) * ln2 - 4 * ln2 ** 2 + LNBIG * (R(29, 15) - 4 * ln2 - 4 * sp.log(Z))
             + sp.log(Z) * (R(163, 30) - 4 * ln2))
    row("eq. 1S without delta", sp.sympify(ours["E1S_without_delta_cutoff_form"], locals=loc), one_s)
    d150 = (R(3641, 1800) - R(362, 45) * ln2 + ln2 ** 2 + R(5, 2) * sp.zeta(3) - R(5, 18) * sp.pi ** 2
            + LNA * (R(163, 30) - 4 * ln2) + LNBIG * (R(-18, 5) - 4 * LNA - R(10, 3) * ln2) + LNBIG ** 2)
    row("delta, eq:150", sp.sympify(ours["delta"], locals=loc), d150)
    lam2 = -2 * LNA          # ln(alpha^-2)
    d151 = (R(3641, 1800) - R(362, 45) * ln2 + ln2 ** 2 + R(5, 2) * sp.zeta(3) - R(5, 18) * sp.pi ** 2
            + lam2 * (R(53, 60) + R(16, 3) * ln2) - lam2 ** 2)
    row("delta, eq:151, after the paper's ln Lambda -> ln alpha^2",
        sp.sympify(ours["delta_after_the_papers_substitution_lnLambda_to_2_lnalpha (not derived)"], locals=loc), d151,
        "the replacement is the paper's (app:hydr2), not derived here")
    n_eq = sum(r["result"] == "equal" for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal")
    res = {"rows": rows, "n_equal": n_eq, "n_rows": len(rows),
           "source_check_missing": None if bad is None else [list(b) for b in bad],
           "source": "PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex"}
    (HERE / "compare_d7f.json").write_text(json.dumps(res, indent=1) + "\n")
    if n_eq != len(rows) or (bad is not None and bad):
        sys.exit(1)


if __name__ == "__main__":
    main()
