#!/usr/bin/env python3
"""W5: stage D7 part 3 (d7_sum.json, pushed in e34febd before this script existed) against PYP21r's
eq:setot:1 and eq:setot:2.

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex. Transcribed by hand (atomic units, alpha^7 pulled out,
lambda -> 1, L = 2 ln(alpha^-2) - 2 ln 2 (line 1841)):
  eq:setot:1 (lines 1789-1825):
    E_SE^A = 2<H''(5) G' H''(4)> + (1/pi)(5/9 + L/3) <H_R' G' H_R>
      + < (1/pi){ (163/240) Z^2/r1^4 - (589/360 + 7 s1s2/96) Z r1.r/(r1^3 r^3)
                 + (5/9)[ u1^2 Z/r1 + 2 u1 Z^2/r1^2 - (1/2) p1^2 (Z/r1) p2^2 - (E0 + Z/r2 - 1/r - p2^2/2) Z^2/r1^2
                          + (1/2) p1 (Z^2/r1^2) p1 + p1^i (Z/(r1 r))(delta^ij + r^i r^j/r^2) p2^j ]
                 + (779/1800) p1 pi Z delta(r1) p1
                 + L( (1/4) Z^2/r1^4 + (1/3)[ the same bracket ] - (2/3) Z r1.r/(r1^3 r^3) + (11/30) p1 pi Z delta(r1) p1 )
                 + pi Z delta(r1)[ (491/900) E0 - 491/(900 r2) - (509/900) Z/r2 + (509/1800) p2^2 + (5/9)<1/r>
                                   + L( -E0/15 + 1/(15 r2) - (11/15) Z/r2 + (11/30) p2^2 + (1/3)<1/r> ) ]
                 + (1<->2) }
        + (2 E^(4)/pi)(5/9 + L/3)(<1/r> - 2 E0) > + delta Z^3 <delta(r1) + delta(r2)>,    u1 = E0 + Z/r2 - 1/r
  eq:setot:2 (lines 1826-1835):
    E_SE^B = < -(2/5)(P1 - P2)^2 + (919/1800) q^2 + (83/90) P1.P2 - (4/15)(P1.q)(P2.q)/q^2 + L((8/15) q^2 + (4/3) P1.P2)
               + s1s2((1/24)(P1 - P2)^2 + (1/6) P1.P2 + (43/216 + L/9) q^2)
               + pi(-799/360 - 7 s1s2/48 - (4/3) L - (4/3) ln q - (4/3) ln alpha) q >
  chi (line 339): chi = (alpha/pi)(1/6 - 1/(3 eps)); "all terms proportional to 1/eps cancel" (lines 1779-1780).

In our basis the bracket's -(E0 + Z/r2 - 1/r - p2^2/2) Z^2/r1^2 + (1/2) p1 (Z^2/r1^2) p1 is -Y1, and the
E^(4) term is (1/pi)(5/9 + L/3) E4 (2<1/r> - 4 E0).

Not compared: the spin-independent constant of E_SE^B's q block (-799/360). It contains E_2, and the
comparison of E_2 with the paper waits for the owner (NOTES 21g). Also not compared: delta (D7's next
part) and the spin-dependent second-order term (D9, SO1, PS1, PS2). The rows that use chi's finite part
use the printed chi0 = 1/6, which is not derived here; they say so.

  python helium/w5/compare_d7c.py [--sources DIR] > helium/w5/compare_d7c_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
R = sp.Rational
CHI0 = sp.Symbol("chi0")
H2 = sp.Symbol("h2")
LNQ = sp.Symbol("lnq")
CHI0_PRINTED = R(1, 6)   # line 339

FRAGMENTS = [
    ("chi", 339, r"\chi = \frac{\alpha}{\pi}\bigg(\frac16-\frac{1}{3\epsilon}\bigg)\,,"),
    ("poles cancel", 1780, r"1/\epsilon$ cancel each other in the sum, so we can make the transition $d\to 3$."),
    ("lambda -> 1", 1787, r"Therefore, we can just set $\lambda \to 1$ everywhere."),
    ("setot:1 label", 1789, r"\begin{eqnarray}\label{eq:setot:1}"),
    ("S_HR", 1792, r"+\frac1\pi\bigg(\frac59+\frac{1}{3}\mathcal{L}\bigg)"),
    ("NN", 1794, r"+\bigg\langle\frac{1}{\pi}\bigg\{\frac{163}{240}\frac{Z^2}{r_1^4}"),
    ("NF", 1795, r"- \bigg(\frac{589}{360}+\frac{7\sigma_1\cdot\sigma_2}{96}\bigg)\frac{Z\vec r_1}{r_1^3}\cdot\frac{\vec r}{r^3}"),
    ("bracket 5/9", 1797, r"+ \frac59 \bigg["),
    ("u1^2", 1798, r"\bigg(E_0+\frac{Z}{r_2}-\frac{1}{r}\bigg)^2\frac{Z}{r_1}"),
    ("u1", 1799, r"+2\bigg(E_0+\frac{Z}{r_2}-\frac{1}{r}\bigg)\frac{Z^2}{r^2_1}"),
    ("p1^2 p2^2, Y1 a", 1800, r"-\frac12\,p_1^2\frac{Z}{r_1}\,p_2^2 - \bigg(E_0+\frac{Z}{r_2}-\frac{1}{r}-\frac{p_2^2}{2}\bigg)\frac{Z^2}{r_1^2}"),
    ("Y1 b", 1801, r"+ \frac12\,\vec p_1\,\frac{Z^2}{r_1^2}\,\vec p_1"),
    ("X term", 1803, r"&&+p_1^i\,\frac{Z}{r_1\,r}\bigg(\delta^{ij}+\frac{r^i r^j}{r^2}\bigg)\,p_2^j"),
    ("pdp", 1805, r"+ \frac{779}{1800}\,\vec p_1\,\pi Z\delta^3(r_1)\,\vec p_1"),
    ("L NN, L bracket", 1806, r"+\mathcal{L}\bigg(\frac14\frac{Z^2}{r_1^4} + \frac13 \bigg["),
    ("L u1^2", 1807, r"\bigg(E_0+\frac{Z}{r_2}-\frac{1}{r}\bigg)^2\frac{Z}{r_1}"),
    ("L u1", 1808, r"+2\bigg(E_0+\frac{Z}{r_2}-\frac{1}{r}\bigg)\frac{Z^2}{r^2_1}"),
    ("L p1^2 p2^2, Y1 a", 1811, r"-\frac12\,p_1^2\frac{Z}{r_1}\,p_2^2 - \bigg(E_0+\frac{Z}{r_2}-\frac{1}{r}-\frac{p_2^2}{2}\bigg)\frac{Z^2}{r_1^2}"),
    ("L Y1 b", 1812, r"+ \frac12\,\vec p_1\,\frac{Z^2}{r_1^2}\,\vec p_1"),
    ("L X term", 1813, r"+p_1^i\,\frac{Z}{r_1\,r}\bigg(\delta^{ij}+\frac{r^i r^j}{r^2}\bigg)\,p_2^j\bigg]"),
    ("L NF", 1814, r"- \frac23\frac{Z\vec r_1}{r_1^3}\cdot\frac{\vec r}{r^3}"),
    ("L pdp", 1815, r"+ \frac{11}{30}\,\vec p_1\,\pi Z\delta^3(r_1)\,\vec p_1\bigg)"),
    ("delta a", 1817, r"&&+\pi Z\delta^3(r_1)\bigg[\frac{491}{900} E_0-\frac{491}{900\,r_2} -\frac{509}{900} \frac{Z}{r_2}"),
    ("delta b", 1818, r"+ \frac{509}{1800}p_2^2"),
    ("delta c", 1819, r"+ \frac59\bigg\langle\frac{1}{r}\bigg\rangle"),
    ("delta L", 1820, r"+\mathcal{L}\bigg(-\frac{E_0}{15}+\frac{1}{15\,r_2}-\frac{11}{15}\frac{Z}{r_2}+\frac{11}{30}p_2^2"),
    ("delta L b", 1821, r"+ \frac13\bigg\langle\frac{1}{r}\bigg\rangle\bigg) \bigg]"),
    ("(1<->2)", 1822, r"+(1\leftrightarrow2)\bigg\}\nonumber\\"),
    ("E4", 1823, r"&&+\frac{2E^{(4)}}{\pi}\bigg(\frac59+\frac13\mathcal{L}\bigg)\bigg(\bigg\langle\frac{1}{r}\bigg\rangle-2 E_0"),
    ("B a", 1827, r"-\frac{2}{5}(\vec P_1-\vec P_2)^2 + \frac{919}{1800}q^2 + \frac{83}{90}\vec P_1\cdot\vec P_2"),
    ("B b", 1828, r"-\frac{4}{15}\frac{(\vec P_1\cdot\vec q)(\vec P_2\cdot\vec q)}{q^2}"),
    ("B c", 1829, r"+ \mathcal{L}\bigg(\frac{8}{15}q^2"),
    ("B d", 1830, r"+\frac43\vec P_1\cdot\vec P_2\bigg)"),
    ("B e", 1831, r"+\sigma_1\cdot\sigma_2\bigg(\frac{1}{24}(\vec P_1-\vec P_2)^2\nonumber\\"),
    ("B f", 1832, r"&&+\frac16\vec P_1\cdot\vec P_2+\bigg(\frac{43}{216}+\frac19\mathcal{L}\bigg)q^2"),
    ("B q", 1834, r"+\pi\bigg(-\frac{799}{360}-\frac{7\sigma_1\cdot\sigma_2}{48}-\frac43\mathcal{L}-\frac{4}{3}\ln q-\frac{4}{3}\ln\alpha\bigg)q\bigg\rangle"),
    ("L defined", 1841, r"$\mathcal{L} = 2\ln(\alpha^{-2})-2\ln2\,$."),
]

# printed coefficients in our block names: (constant, L); chi0 enters only where marked
PRINTED_A = {
    "pi Z delta(r1) E0": (R(491, 900), R(-1, 15)),
    "pi Z delta(r1) <1/r>": (R(5, 9), R(1, 3)),
    "pi Z delta(r1)/r2": (R(-491, 900), R(1, 15)),
    "u1^2 Z/r1": (R(5, 9), R(1, 3)),
    "u1 Z^2/r1^2": (2 * R(5, 9), 2 * R(1, 3)),
    "Z^2/r1^4": (R(163, 240), R(1, 4)),
    "Y1": (-R(5, 9), -R(1, 3)),
    "p1^2 (Z/r1) p2^2": (-R(5, 18), -R(1, 6)),
    "p1^i (Z/r1) X^ij p2^j": (R(5, 9), R(1, 3)),
    "S_HR = <H_R' G' H_R> (total)": (R(5, 9), R(1, 3)),
    "E4 (2<1/r> - 4 E0) (total)": (R(5, 9), R(1, 3)),
    "N1.F": (R(-589, 360), R(-2, 3)),
    "p1 pi Z delta(r1) p1": (R(779, 1800), R(11, 30)),
    "s1s2 N1.F": (R(-7, 96), 0),
    "pi Z delta(r1) Z/r2": (R(-509, 900), R(-11, 15)),
    "pi Z delta(r1) p2^2": (R(509, 1800), R(11, 30)),
}
PRINTED_B = {
    "(P1-P2)^2": (R(-2, 5), 0),
    "q^2": (R(919, 1800), R(8, 15)),
    "P1.P2": (R(83, 90), R(4, 3)),
    "(P1.q)(P2.q)/q^2": (R(-4, 15), 0),
    "s1s2 q^2": (R(43, 216), R(1, 9)),
    "s1s2 (P1-P2)^2": (R(1, 24), 0),
    "s1s2 P1.P2": (R(1, 6), 0),
    "s1s2 piq": (R(-7, 48), 0),
    "piq": (None, R(-4, 3)),          # constant -799/360 not compared (contains E_2)
}
PRINTED_Q_LOGS = {"piq": {"lnq": R(-4, 3), "lnalpha": R(-4, 3)}, "s1s2 piq": {"lnq": 0, "lnalpha": 0}}


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def S(x):
    return sp.sympify(x, locals={"chi0": CHI0, "h2": H2, "lnq": LNQ})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None, help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    print("W5 stage D7 part 3 against PYP21r's eq:setot:1 and eq:setot:2 (arXiv:2012.00503v2)")
    bad = None
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)} fragments found on their lines"
              + (f"; missing: {bad}" if bad else ""))
    else:
        print("source-line check: skipped (no --sources)")
    ours = json.loads((HERE / "d7_sum.json").read_text())
    assert ours["all_checks_pass"]
    rows = []

    def row(what, o, p, note=""):
        ok = sp.simplify(sp.nsimplify(o) - p) == 0 if not isinstance(o, str) else o == p
        rows.append({"row": what, "ours": str(o), "printed": str(p), "result": "equal" if ok else "DIFFERENT",
                     "note": note})
        print(f"  {'equal    ' if ok else 'DIFFERENT'} {what}: ours {o}; printed {p}" + (f"  ({note})" if note else ""))

    # chi's pole, from the cancellation in each of the three blocks that contain it
    for blk, sol in ours["chi_m1_from_each_block"].items():
        row(f"chi's pole required by the cancellation in {blk}", S(sol[0]), R(-1, 3), "printed chi, line 339")
    nonzero = [k for k, v in ours["poles_by_block_before_chi"].items()
               if sp.expand(S(v).subs(sp.Symbol("chi_m1"), R(-1, 3))) != 0]
    row("every 1/eps cancels in the sum (lines 1779-1780)", "yes" if not nonzero else f"no: {nonzero}", "yes")
    # E_SE^A
    A = ours["E_SE_A"]
    row("E_SE^A: our operators = the printed ones", ", ".join(sorted(A)), ", ".join(sorted(PRINTED_A)))
    for blk, (pc, pl) in PRINTED_A.items():
        oc = S(A[blk]["constant"])
        note = ""
        if oc.has(CHI0):
            oc = sp.expand(oc.subs(CHI0, CHI0_PRINTED))
            note = "chi0 = 1/6 as printed (line 339), not derived here"
        row(f"E_SE^A {blk}, constant", oc, pc, note)
        row(f"E_SE^A {blk}, L", S(A[blk]["L"]), pl)
        assert sp.expand(S(A[blk]["lnlambda"]) + 2 * S(A[blk]["L"])) == 0
    # E_SE^B
    B = ours["E_SE_B"]
    row("E_SE^B: our operators = the printed ones", ", ".join(sorted(B)), ", ".join(sorted(PRINTED_B)))
    for blk, (pc, pl) in PRINTED_B.items():
        if pc is not None:
            row(f"E_SE^B {blk}, constant", S(B[blk]["constant"]), pc)
        row(f"E_SE^B {blk}, L", S(B[blk]["L"]), pl)
        for k, pv in PRINTED_Q_LOGS.get(blk, {}).items():
            row(f"E_SE^B {blk}, {k}", S(B[blk][k]), pv)
        assert sp.expand(S(B[blk]["lnlambda"]) + 2 * S(B[blk]["L"])) == 0
    n_eq = sum(r["result"] == "equal" for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal")
    print("not compared: E_SE^B's q-block constant (-799/360; contains E_2, which waits for the owner, NOTES 21g); "
          "delta; the spin-dependent second-order term")
    print("lambda: our ln(lambda) coefficients are -2 times the L coefficients, so lambda -> 1 (line 1787) is "
          "lnLambda_eps -> L (lines 1840-1841) after the poles cancel")
    res = {"rows": rows, "n_equal": n_eq, "n_rows": len(rows),
           "source_check_missing": None if bad is None else [list(b) for b in bad],
           "source": "PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex",
           "not_compared": ["E_SE^B's q-block constant (contains E_2; waits for the owner, NOTES 21g)",
                            "delta (D7's next part)", "the spin-dependent second-order term"]}
    (HERE / "compare_d7c.json").write_text(json.dumps(res, indent=1) + "\n")
    if n_eq != len(rows) or (bad is not None and bad):
        sys.exit(1)


if __name__ == "__main__":
    main()
