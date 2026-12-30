#!/usr/bin/env python3
"""W5: stage D7 part 4 (d7_hydrogen_diff.json, pushed in 02f3d96 before this script existed) against PYP21r's
hydrogenic limit, eq. (hydrogen), and its normalized difference, eq. (hydrogen:diff).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex. Transcribed by hand (alpha^7 m, atomic units):
  eq. hydrogen (lines 1863-1876):
    E(hydr, nS) = (1/pi)(5/9 + L/3) S_HR + < (1/pi){ (163/240 + L/4) Z^2/r^4
                   + (5/9 + L/3)(-2 E0^3 + E0 Z^2/r^2 + (1/2) p (Z^2/r^2) p - 4 E0 E^(4))
                   + (779/1800 + 11 L/30) p pi Z delta(r) p + E0 pi Z delta(r)(491/900 - L/15) } + delta Z^3 delta(r) >
  eq. hydrogen:diff (lines 1880-1888):
    (pi/Z^6)[n^3 E(nS) - E(1S)] = -16087/5400 + 263/(60 n) - 7583/(5400 n^2) + (163/30)[gamma + Psi(n) - ln n]
                   + ln(alpha^-2/2){ -103/45 + 4/n - 77/(45 n^2) + 4[gamma + Psi(n) - ln n] }
  with L = 2 ln(alpha^-2) - 2 ln 2 = 2 ln(alpha^-2/2) (line 1841), gamma + Psi(n) = H_(n-1), and chi0 = 1/6 (line 339).

Our one-electron operator has no p pi Z delta p term because <p pi Z delta^d(r) p> = 0 for nS in dimensional
regularization (D7 part 2a; PYP21r line 2786 says the same); the printed term is compared through that value.
The rows that need chi's finite part use the printed chi0 = 1/6, which is not derived here; they say so.
The paper says eq. hydrogen:diff agrees with eq. (3.43) of Jentschura, Czarnecki and Pachucki 2005 (lines
1889-1894); that source is not read here.

  python helium/w5/compare_d7d.py [--sources DIR] > helium/w5/compare_d7d_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
R = sp.Rational
L, LNLAM, CHI0 = sp.symbols("L lnlambda chi0")
CHI0_PRINTED = R(1, 6)

FRAGMENTS = [
    ("chi", 339, r"\chi = \frac{\alpha}{\pi}\bigg(\frac16-\frac{1}{3\epsilon}\bigg)\,,"),
    ("L defined", 1841, r"$\mathcal{L} = 2\ln(\alpha^{-2})-2\ln2\,$."),
    ("hydrogen label", 1863, r"\begin{eqnarray}\label{hydrogen}"),
    ("hydrogen S_HR", 1865, r"\frac1\pi\bigg(\frac59+\frac{1}{3}\mathcal{L}\bigg)"),
    ("hydrogen NN", 1867, r"+\bigg\langle\frac{1}{\pi}\bigg\{\bigg(\frac{163}{240}+\frac14\mathcal{L}\bigg)\frac{Z^2}{r^4}"),
    ("hydrogen bracket", 1868, r"+ \bigg(\frac59+\frac13\mathcal{L}\bigg) \bigg(-2 E_0^3+E_0\frac{Z^2}{r^2}"),
    ("hydrogen pZp", 1870, r"+\frac12\vec p\,\frac{Z^2}{r^2}\,\vec p"),
    ("hydrogen E4, pdp", 1871, r"- 4\,E_0 E^{(4)}\bigg)+ \bigg(\frac{779}{1800}+\frac{11}{30}\mathcal{L}\bigg)\,\vec p\,\pi Z\delta^3(r)\,\vec p"),
    ("hydrogen E0 delta", 1872, r"+E_0\,\pi Z\delta^3(r)\bigg(\frac{491}{900} -\frac{1}{15}\mathcal{L}\bigg)\bigg\}"),
    ("diff label", 1880, r"\begin{eqnarray}\label{hydrogen:diff}"),
    ("diff a", 1882, r"&=& -\frac{16087}{5400} + \frac{263}{60n} - \frac{7583}{5400n^2}"),
    ("diff b", 1883, r"+ \frac{163}{30}\big[\gamma+\Psi(n)-\ln n\big]"),
    ("diff c", 1886, r"+\ln\frac{\alpha^{-2}}{2} \bigg\{-\frac{103}{45}+\frac{4}{n}"),
    ("diff d", 1887, r"-\frac{77}{45n^2}+4\big[\gamma+\Psi(n)-\ln n\big]\bigg\}\,."),
    ("p delta p = 0", 2786, r"&\vec p\,\pi Z\delta^d(r)\,\vec p =0\,,"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def printed_diff(n):
    """eq. hydrogen:diff, as (constant, L part); ln(alpha^-2/2) = L/2."""
    bracket = sp.harmonic(n - 1) - sp.log(n)
    const = R(-16087, 5400) + R(263, 60) / n - R(7583, 5400) / n ** 2 + R(163, 30) * bracket
    lpart = (R(-103, 45) + R(4) / n - R(77, 45) / n ** 2 + 4 * bracket) / 2
    return sp.expand(sp.expand_log(const, force=True)), sp.expand(sp.expand_log(lpart, force=True))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None, help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    print("W5 stage D7 part 4 against PYP21r's eq. hydrogen and eq. hydrogen:diff (arXiv:2012.00503v2)")
    bad = None
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)} fragments found on their lines"
              + (f"; missing: {bad}" if bad else ""))
    else:
        print("source-line check: skipped (no --sources)")
    ours = json.loads((HERE / "d7_hydrogen_diff.json").read_text())
    assert ours["all_checks_pass"]
    rows = []

    def row(what, o, p, note=""):
        ok = sp.simplify(o - p) == 0
        rows.append({"row": what, "ours": str(o), "printed": str(p), "result": "equal" if ok else "DIFFERENT",
                     "note": note})
        print(f"  {'equal    ' if ok else 'DIFFERENT'} {what}: ours {o}; printed {p}" + (f"  ({note})" if note else ""))

    # eq. hydrogen, operator by operator, at lambda = 1 (the paper's lambda -> 1)
    E0, Zr, Zr2, pZp, Zr4, dl, shr, e4 = sp.symbols("E0 Z_r Z2_r2 pZ2p Z2_r4 piZdelta S_HR E4")
    op = sp.sympify(ours["one_electron_operator_times_pi"],
                    locals={"E0": E0, "Z_r": Zr, "Z2_r2": Zr2, "pZ2p": pZp, "Z2_r4": Zr4, "piZdelta": dl,
                            "S_HR": shr, "E4": e4, "L": L, "lnlambda": LNLAM, "chi0": CHI0})
    op = sp.expand(op.subs({Zr: -2 * E0, LNLAM: 0}))       # <Z/r> = -2 E0 (virial), as the paper writes -2 E0^3
    c59 = R(5, 9) + L / 3
    printed_op = sp.expand(c59 * shr + (R(163, 240) + L / 4) * Zr4
                           + c59 * (-2 * E0 ** 3 + E0 * Zr2 + pZp / 2 - 4 * E0 * e4)
                           + E0 * dl * (R(491, 900) - L / 15))   # (779/1800 + 11L/30) <p pi Z delta p> = 0
    for name, mon in (("S_HR", shr), ("Z^2/r^4", Zr4), ("E0^3", E0 ** 3), ("E0 Z^2/r^2", E0 * Zr2),
                      ("p (Z^2/r^2) p", pZp), ("E0 E4", E0 * e4), ("E0 pi Z delta(r)", E0 * dl)):
        o = sp.Poly(op, shr, Zr4, E0, Zr2, pZp, e4, dl).coeff_monomial(mon)
        p = sp.Poly(printed_op, shr, Zr4, E0, Zr2, pZp, e4, dl).coeff_monomial(mon)
        note = ""
        if sp.sympify(o).has(CHI0):
            o = sp.expand(o.subs(CHI0, CHI0_PRINTED))
            note = "chi0 = 1/6 as printed (line 339), not derived here"
        for part, f in (("constant", lambda x: sp.expand(x).subs(L, 0)), ("L", lambda x: sp.expand(x).coeff(L))):
            row(f"eq. hydrogen, {name}, {part}", f(o), f(p), note if part == "constant" else "")
    rest = sp.expand(op.subs(CHI0, CHI0_PRINTED) - printed_op)
    row("eq. hydrogen: nothing else in either (p pi Z delta p through <p pi Z delta^d p> = 0, line 2786)", rest, 0)
    # eq. hydrogen:diff, n = 2 to 5
    for n in range(2, 6):
        d = ours["normalized_difference"][f"{n}s"]
        oc = sp.expand(sp.expand_log(sp.sympify(d["constant"]) + sp.sympify(d["chi0"]) * CHI0_PRINTED, force=True))
        ol = sp.expand(sp.expand_log(sp.sympify(d["L"]), force=True))
        pc, pl = printed_diff(n)
        row(f"eq. hydrogen:diff, n = {n}, constant", oc, pc, "chi0 = 1/6 as printed (line 339), not derived here")
        row(f"eq. hydrogen:diff, n = {n}, L coefficient (half the printed ln(alpha^-2/2) bracket)", ol, pl)
    n_eq = sum(r["result"] == "equal" for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal")
    res = {"rows": rows, "n_equal": n_eq, "n_rows": len(rows),
           "source_check_missing": None if bad is None else [list(b) for b in bad],
           "source": "PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex",
           "not_read": "Jentschura, Czarnecki and Pachucki 2005, eq. (3.43), which the paper cites as agreeing"}
    (HERE / "compare_d7d.json").write_text(json.dumps(res, indent=1) + "\n")
    if n_eq != len(rows) or (bad is not None and bad):
        sys.exit(1)


if __name__ == "__main__":
    main()
