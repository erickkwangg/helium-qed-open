#!/usr/bin/env python3
"""W5: compare stage D9 part 4 (d9_se_qbasis.json) with PYP21's E_SE in the Q basis.

Run only after d9_se_qbasis.json was pushed (commit a1aab40, before this script existed).

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex: E_SE^(7)'s first-order part (lines 297-326) and the S_HR coefficient
of E_SE^sec (line 333); the operators Q_k are those of Table 4 (lines 754-832). The printed formula is in the
operator set that the identity (ident) (lines 262-266) gives (line 330: "with help of the identity (ident)"), so it
is compared with our form "paper basis" at lambda -> 1 (PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex line
1787). Transcribed by hand below (PRINTED); the transcription is also checked against task C0's transcription of
the same lines (helium/checks/c0/formulas.py, SE_FIRST and SE_SEC, which C0 checked mechanically and C0c re-assembled
blind): the two must be identical.

Each coefficient is compared in its parts: the constant, the LP part and the LP^2 part (LP = ln(alpha^-2/2)).
Not compared: Q10's constant (its rational and ln 2 parts). In our form it contains -h2, E_2's coefficient, whose
comparison with the paper waits for the owner (NOTES 21g); h2's value is not used here. Q10's LP part is compared:
E_2 cannot reach it (h2 is a pure number; d9_se_qbasis.json's check "h2 enters only Q10's coefficient, as -h2").

  python helium/w5/compare_d9d.py [--sources DIR] > helium/w5/compare_d9d_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

FRAGMENTS = [
    ("E_SE first line", 297, r"E_\textrm{SE}^{(7)} &=&\frac{1}{\pi}\bigg\{"),
    ("E0 E4, Q1 (constant) a", 298, r"-\frac{20}{9} E_0 E^{(4)} + \bigg(\frac{491}{1800}E_0 + \frac{3641}{3600} Z^2"
                                    r"-\frac{1289}{360}Z^2\ln2 -\frac{5}{36} \pi^2Z^2"),
    ("Q1 (constant) b", 299, r"+\frac{8}{3}Z^2\ln^2 2+ \frac{5}{18} Q_7  + \frac54Z^2\,\zeta(3)\bigg) Z\, Q_1"),
    ("Q3", 301, r"&&- \frac{491+509Z}{1800}Z\, Q_3"),
    ("Q4, Q6T", 302, r"+ \frac{509}{3600}Z\,Q_4  - \frac{1039}{1350} Q_{6T}"),
    ("E4 Q7", 303, r"+\frac{10}{9} E^{(4)} Q_7"),
    ("Q10 (not compared: its constant)", 304, r"+ \bigg(\frac{403}{90}-\frac23\ln2\bigg)Q_{10}"),
    ("Q11", 305, r"+ \frac{10}{9} E_0 Z^2\,Q_{11}"),
    ("Q12, Q13", 306, r"&&  + \frac{20}{9} E_0 Z^2 \,Q_{12} - \frac{20}{9} E_0 Z \,Q_{13}"),
    ("Q14", 307, r"-\frac{20}{9} Z^2 \,Q_{14}"),
    ("Q15, Q16, Q17", 308, r"+ \frac{20}{9} Z^3 \,Q_{15}- \frac{10}{9} Z^2 \,Q_{16} + \frac{10}{9} Z \, Q_{17}"),
    ("Q18", 309, r"- \frac{1271}{360} Z\, Q_{18}"),
    ("Q21, Q22", 311, r"+ \frac{5}{9} Z^2\, Q_{21}  + \frac59 Z^2\, Q_{22}"),
    ("Q24, Q25, Q28", 312, r"+ \frac{10}{9} Z\,Q_{24}+ \frac{1}{60} Q_{25} - \frac{5}{9}Z\,Q_{28}"),
    ("Q51, Q53, Q54", 313, r"+ \frac{779}{3600} Z\, Q_{51}+\frac{10}{9} E_0^2 Z \,Q_{53}-\frac43 Q_{54}"),
    ("Q57", 315, r"+ \frac{163}{120} Z^2\, Q_{57}"),
    ("LP: E0 E4, Q1", 316, r"+ \ln\frac{\alpha^{-2}}{2}\bigg[-\frac83 E_0 E^{(4)}+\bigg(-\frac{E_0}{15} + \frac{53}{120}Z^2"
                           r" + \frac53 Z^2\ln2"),
    ("LP: Q1, Q3", 317, r"+\frac13 Q_7\bigg)Z\,Q_1 +\frac{1-11Z}{15}Z\,Q_3"),
    ("LP: Q4, Q6T", 318, r"&& + \frac{11}{30}Z\,Q_4  - \frac{49}{45} Q_{6T}"),
    ("LP: E4 Q7, Q10", 319, r"+ \frac43 E^{(4)} Q_7  + 2\, Q_{10}"),
    ("LP: Q11 .. Q14", 320, r"+\frac43 E_0 Z^2\,Q_{11} + \frac83 E_0 Z^2\, Q_{12} - \frac83 E_0 Z\,Q_{13}-\frac83 Z^2 \, Q_{14}"),
    ("LP: Q15 .. Q17", 322, r"+ \frac83 Z^3 \, Q_{15} - \frac43 Z^2 \,Q_{16} + \frac43 Z\,Q_{17}"),
    ("LP: Q18 .. Q28", 323, r"- \frac83 Z\,Q_{18} + \frac23 Z^2\,Q_{21} + \frac23 Z^2 \,Q_{22} + \frac43 Z\,Q_{24}"
                            r"- \frac23 Z\,Q_{28}"),
    ("LP: Q51, Q53, Q57", 325, r"+ \frac{11}{30} Z\,Q_{51}+ \frac43 E_0^2 Z\,Q_{53}+Z^2 \,Q_{57}\bigg]"),
    ("LP^2: Q1", 326, r"-\frac12\ln^2\frac{\alpha^{-2}}{2} Z^3\,Q_1\bigg\} + E_\textrm{SE}^{\rm sec}\,,"),
    ("simplified with (ident)", 330, r"help of the identity (\ref{ident})."),
    ("E_SE^sec: S_HR coefficient", 333, r"+\frac1\pi\bigg(\frac59+\frac23\ln\frac{\alpha^{-2}}{2}\bigg)\,"),
    ("E_SE^sec: S_HR", 334, r"\bigg\langle H_R'\frac{1}{(E_0-H_0)'}H_R\bigg\rangle\,."),
    ("identity (ident), left side", 263, r"&\ p^i\,\biggl(\frac{\delta^{ij}}{r^3}-3\frac{r^i r^j}{r^5}\biggr)\,p^j"),
    ("identity (ident), p delta p", 264, r"=\frac{2\pi}{3}\,\vec{p}\,\delta^{3}(r)\,\vec{p}"),
    ("identity (ident), Z term", 265, r"+\frac Z4\,\biggl(\frac{\vec{r}_1}{r_1^3}-\frac{\vec{r}_2}{r_2^3}\biggr)"),
    ("identity (ident), 1/r^4", 266, r"\cdot\frac{\vec{r}}{r^3}-\frac{1}{2\,r^4}\,."),
    ("Table 4: Q6T", 759, r"$Q_{6T} $ & $4 \pi\,\vec{p}\,\delta^3(r)\,\vec{p} $"),
    ("Table 4: Q10", 763, r"$Q_{10}$ & $1/r^4$"),
    ("Table 4: Q18", 771, r"$Q_{18}$ & $(\vec{r}_1\cdot\vec r)/(r_1^3 r^3)$"),
    ("Table 4: Q25", 778, r"$Q_{25}$ & $P^i\, (3 r^i r^j-\delta^{ij} r^2)/r^5\, P^j$"),
    ("Table 4: Q54", 821, r"$Q_{54}$ & $1/r^4 (\ln r+\gamma)$"),
    ("Table 4: Q57", 824, r"$Q_{57}$ & $1/r_1^4$"),
    ("Table 4: Q64", 832, r"$Q_{64}$ & $p^i (\delta^{ij}r^2-3r^i r^j)/r^5 p^j$"),
]
FRAGMENTS_R = [("lambda -> 1", 1787, r"Therefore, we can just set $\lambda \to 1$ everywhere.")]


def check_sources(src):
    squash = lambda s: "".join(s.split())  # noqa: E731
    bad = []
    text = (Path(src) / "pyp21" / "hea7lamb_v2.tex").read_text().splitlines()
    bad += [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]
    text_r = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    bad += [(name, line) for name, line, frag in FRAGMENTS_R if squash(frag) not in squash(text_r[line - 1])]
    return bad


R = sp.Rational
Z, E0, E4, Q7, LP, H2 = sp.symbols("Z E0 E4 Q7 LP h2")
ln2 = sp.log(2)
# PYP21 lines 297-326, transcribed by hand: the coefficient of each key inside (1/pi){...}, with LP = ln(alpha^-2/2)
PRINTED = {
    "E0 E4": (-R(20, 9) - R(8, 3) * LP, (298, 316)),
    "Q1": ((R(491, 1800) * E0 + R(3641, 3600) * Z**2 - R(1289, 360) * Z**2 * ln2 - R(5, 36) * sp.pi**2 * Z**2
            + R(8, 3) * Z**2 * ln2**2 + R(5, 18) * Q7 + R(5, 4) * Z**2 * sp.zeta(3)) * Z
           + LP * (-E0 / 15 + R(53, 120) * Z**2 + R(5, 3) * Z**2 * ln2 + R(1, 3) * Q7) * Z
           - R(1, 2) * LP**2 * Z**3, (298, 299, 316, 317, 326)),
    "Q3": (-(491 + 509 * Z) / R(1800) * Z + LP * (1 - 11 * Z) / 15 * Z, (301, 317)),
    "Q4": (R(509, 3600) * Z + LP * R(11, 30) * Z, (302, 318)),
    "Q6T": (-R(1039, 1350) - LP * R(49, 45), (302, 318)),
    "E4 Q7": (R(10, 9) + LP * R(4, 3), (303, 319)),
    "Q10": (R(403, 90) - R(2, 3) * ln2 + 2 * LP, (304, 319)),
    "Q11": (R(10, 9) * E0 * Z**2 + LP * R(4, 3) * E0 * Z**2, (305, 320)),
    "Q12": (R(20, 9) * E0 * Z**2 + LP * R(8, 3) * E0 * Z**2, (306, 320)),
    "Q13": (-R(20, 9) * E0 * Z - LP * R(8, 3) * E0 * Z, (306, 320)),
    "Q14": (-R(20, 9) * Z**2 - LP * R(8, 3) * Z**2, (307, 320)),
    "Q15": (R(20, 9) * Z**3 + LP * R(8, 3) * Z**3, (308, 322)),
    "Q16": (-R(10, 9) * Z**2 - LP * R(4, 3) * Z**2, (308, 322)),
    "Q17": (R(10, 9) * Z + LP * R(4, 3) * Z, (308, 322)),
    "Q18": (-R(1271, 360) * Z - LP * R(8, 3) * Z, (309, 323)),
    "Q21": (R(5, 9) * Z**2 + LP * R(2, 3) * Z**2, (311, 323)),
    "Q22": (R(5, 9) * Z**2 + LP * R(2, 3) * Z**2, (311, 323)),
    "Q24": (R(10, 9) * Z + LP * R(4, 3) * Z, (312, 323)),
    "Q25": (R(1, 60), (312,)),
    "Q28": (-R(5, 9) * Z - LP * R(2, 3) * Z, (312, 323)),
    "Q51": (R(779, 3600) * Z + LP * R(11, 30) * Z, (313, 325)),
    "Q53": (R(10, 9) * E0**2 * Z + LP * R(4, 3) * E0**2 * Z, (313, 325)),
    "Q54": (-R(4, 3), (313,)),
    "Q57": (R(163, 120) * Z**2 + LP * Z**2, (315, 325)),
}
PRINTED_SHR = (R(5, 9) + R(2, 3) * LP, (333,))
NOT_COMPARED = {("Q10", "constant"): "contains E_2 (our -h2): its comparison waits for the owner (NOTES 21g)"}


def parts(expr):
    """{'constant': ..., 'LP': ..., 'LP^2': ...} of a coefficient polynomial in LP."""
    p = sp.Poly(sp.expand(expr), LP)
    out = {}
    for (a,), coef in p.terms():
        out[{0: "constant", 1: "LP", 2: "LP^2"}[a]] = sp.expand(coef)
    return out


def check_against_c0():
    """The hand transcription above against C0's checked transcription of the same lines (identical expressions)."""
    sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
    import formulas as f0  # noqa: E402
    sub = {f0.Z: Z, f0.E0: E0, f0.E4: E4, f0.L: LP}
    qs = {name: sp.Symbol(name) for name in f0.Q_NAMES}
    sub.update({f0.Q[name]: qs[name] for name in f0.Q_NAMES})
    c0_first = sp.expand(f0.SE_FIRST.subs(sub) * sp.pi)
    ours = 0
    for k, (v, _) in PRINTED.items():
        if k == "E0 E4":
            ours += v * E0 * E4
        elif k == "E4 Q7":
            ours += v * E4 * qs["Q7"]
        else:
            ours += v.subs(Q7, qs["Q7"]) * qs[k]
    d_first = sp.simplify(sp.expand(ours.subs(Q7, qs["Q7"])) - c0_first)
    c0_sec = sp.expand(f0.SE_SEC.subs(sub).subs({f0.S_SPIN: 0}) * sp.pi)
    d_sec = sp.simplify(sp.expand(PRINTED_SHR[0] * sp.Symbol("S_HR")) - c0_sec.subs(f0.S_HR, sp.Symbol("S_HR")))
    return d_first == 0, d_sec == 0


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="folder with pyp21/hea7lamb_v2.tex and pyp21r/hela7rad_corrected2.tex")
    a = ap.parse_args(argv)
    d = json.loads((HERE / "d9_se_qbasis.json").read_text())
    loc = {"Z": Z, "E0": E0, "Q7": Q7, "LP": LP, "h2": H2, "pi": sp.pi, "log": sp.log, "zeta": sp.zeta}
    ours = {k: sp.sympify(v, locals=loc) for k, v in d["coefficients_paper_basis_lambda_to_1"].items()}
    shr = sp.sympify(d["c_SHR_lambda_to_1"], locals=loc)
    print("W5 stage D9 part 4 (d9_se_qbasis.json, pushed in a1aab40) against PYP21's E_SE (hea7lamb_v2.tex lines 297-334)")
    print("Our form 'paper basis' (Q64 by PYP21's identity (ident), lines 262-266) at lambda -> 1 (PYP21r line 1787).")
    print(f"Our derivation's own checks: all pass = {d['all_checks_pass']}")
    t_first, t_sec = check_against_c0()
    print(f"Hand transcription identical to C0's (SE_FIRST, lines 297-326): {t_first}; S_HR coefficient (SE_SEC): {t_sec}")
    print()
    rows = []
    same_keys = set(ours) == set(PRINTED)
    print(f"Same operator set on both sides: {same_keys}" + ("" if same_keys else f" {sorted(set(ours) ^ set(PRINTED))}"))
    print()
    print(f"{'key':7} {'part':9} {'ours':58} {'printed':58} {'lines':14} verdict")
    for k in PRINTED:
        po, pp = parts(ours.get(k, 0)), parts(PRINTED[k][0])
        for part in sorted(set(po) | set(pp), key=["constant", "LP", "LP^2"].index):
            o, p = po.get(part, 0), pp.get(part, 0)
            lines = ",".join(str(x) for x in PRINTED[k][1])
            if (k, part) in NOT_COMPARED:
                verdict = "not compared (" + NOT_COMPARED[(k, part)] + ")"
                rows.append({"key": k, "part": part, "ours": "(contains h2; not compared)", "printed": "(not compared)",
                             "lines": lines,
                             "verdict": "not compared", "why": NOT_COMPARED[(k, part)]})
                print(f"{k:7} {part:9} {'(contains h2; not shown here)':58} {'(not compared)':58} {lines:14} {verdict}")
                continue
            eq = sp.simplify(sp.expand(o - p)) == 0
            verdict = "equal" if eq else "DIFFERENT"
            rows.append({"key": k, "part": part, "ours": str(o), "printed": str(p), "lines": lines, "verdict": verdict})
            print(f"{k:7} {part:9} {str(o):58} {str(p):58} {lines:14} {verdict}")
    for part in ("constant", "LP"):
        o, p = parts(shr).get(part, 0), parts(PRINTED_SHR[0]).get(part, 0)
        eq = sp.simplify(o - p) == 0
        rows.append({"key": "S_HR", "part": part, "ours": str(o), "printed": str(p), "lines": "333",
                     "verdict": "equal" if eq else "DIFFERENT"})
        print(f"{'S_HR':7} {part:9} {str(o):58} {str(p):58} {'333':14} {'equal' if eq else 'DIFFERENT'}")
    compared = [r for r in rows if r["verdict"] != "not compared"]
    n_eq = sum(r["verdict"] == "equal" for r in compared)
    print()
    print(f"Compared rows: {len(compared)}; equal: {n_eq}; different: {len(compared) - n_eq}; not compared: "
          f"{len(rows) - len(compared)} (Q10's constant, which contains E_2)")
    bad = None
    if a.sources:
        bad = check_sources(a.sources)
        print(f"Cited fragments on their lines: {len(FRAGMENTS) + len(FRAGMENTS_R) - len(bad)} of "
              f"{len(FRAGMENTS) + len(FRAGMENTS_R)}" + (f"; missing: {bad}" if bad else ""))
    out = {"compared": len(compared), "equal": n_eq, "rows": rows, "same_operator_set": same_keys,
           "transcription_equals_C0": {"SE_FIRST": t_first, "SE_SEC S_HR coefficient": t_sec},
           "source_check": (None if bad is None else {"missing": bad,
                                                      "n_fragments": len(FRAGMENTS) + len(FRAGMENTS_R)})}
    (HERE / "compare_d9d.json").write_text(json.dumps(out, indent=1) + "\n")
    return 0 if (n_eq == len(compared) and same_keys and t_first and t_sec and not bad) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
