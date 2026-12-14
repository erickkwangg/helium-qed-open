"""H2 run 5: YPP23 eq:4 (E^(7,0), the non-logarithmic part) transcribed, read mechanically, and power-counted.

Exploratory (D-003). First step towards c1^(7,0) (NOTES.md section 6 (c)). Source: YPP23 = arXiv:2211.17062v1,
helike_ma7_4.tex (SHA-256 961cd108...70b4, the file runs 1-4 used): eq:4 on lines 236-289; the ln Z-free operators
Q~ on lines 298-307; E_sec on lines 315-321 (H_R and H_R' as in eq:3, lines 323-336). Operators Q_i: PYP21 Table 4
(arXiv:2103.01037v2, label oprsQ1, lines 748-840).

What this script does:
  1. Hand transcription of eq:4 and of E_sec (with three second-order symbols, below).
  2. Mechanical reading of the same lines with C0's LaTeX converter (helium/checks/c0/check_formula_transcription.py)
     after YPP23-specific pre-substitutions (Q~_i -> Qt_i, E_4, beta_L, C_40, E_sec, the three matrix elements); the
     difference with the hand transcription must vanish identically. Needs --source helike_ma7_4.tex.
  3. Power counting: each expectation value scales as Z^k at leading order (lengths 1/Z, momenta Z, delta^3 ~ Z^3;
     the Q~ are ln Z-free; beta_L ~ Z^0; E_sec's three parts as stated below), so every monomial of E^(7,0) scales as
     Z^p. p = 6 terms need first-order 1/Z corrections for c1^(7,0); p = 5 terms need leading-order values only;
     p <= 4 terms do not enter c1.
Second-order symbols: S_HR = <H_R' R H_R> (as in eq:3; runs 3-4), S_FS = <H_fs^(5) R H_fs^(4)> (spin-dependent; generic
power Z^6, an upper bound: for 2^3S the one-body spin-orbit part vanishes on 1s2s), S_R3 = <r^-3 R H_R> (Z^5).
Nothing here is a numerical result; the output is a map of what c1^(7,0) needs.
"""

import argparse
import hashlib
import pathlib
import sys

import sympy as sp
from sympy import Rational as R, log, pi, zeta

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import check_formula_transcription as cft  # noqa: E402

YPP23_TEX_SHA256 = "961cd1082f1ecd49824807a1f94d658a5f898d98b93f052644aa236963f470b4"

Z, E0, E4 = sp.symbols("Z E0 E4")
names = ["Q1", "Q3", "Q4", "Q6T", "Q7", "Q9", "Q10", "Q11", "Q12", "Q13", "Q14", "Q15", "Q16", "Q17", "Q18", "Q21",
         "Q22", "Q24", "Q25", "Q28", "Q51", "Q53", "Q59", "Q61", "Q62",
         "Qt52", "Qt54", "Qt55", "Qt57", "Qt58", "Qt60", "Qt63", "betaL", "B50", "C40", "Esec", "S_HR", "S_FS", "S_R3"]
S = {n: sp.Symbol(n) for n in names}
globals().update(S)
L2 = 19 - 30 * log(2)

# ---------------------------------------------------------------- YPP23 eq:4, lines 236-289, hand transcription
E70 = (1 / (90 * pi)) * (
    -8 * E0 * E4 * L2
    + Z * (-R(53183, 420) - R(2003, 140) * Z + 82 * log(2) + 66 * Z * log(2)) * Q3
    + Z * (R(2003, 280) - 33 * log(2)) * Q4
    + (R(14971, 70) + 36 * log(2)) * Q6T
    + (76 * E4 - 120 * E4 * log(2) - 105 * Q9) * Q7
    + (R(9543, 20) - 264 * log(2)) * Q10
    + 4 * E0 * Z**2 * L2 * Q11 + 8 * E0 * Z**2 * L2 * Q12
    - 8 * E0 * Z * L2 * Q13 - 8 * Z**2 * L2 * Q14 + 8 * Z**3 * L2 * Q15
    - 4 * Z**2 * L2 * Q16 + 4 * Z * L2 * Q17 + Z * (-R(2757, 10) + 288 * log(2)) * Q18
    + 2 * Z**2 * L2 * Q21 + 2 * Z**2 * L2 * Q22 + 4 * Z * L2 * Q24 + R(105, 8) * Q25
    - 2 * Z * L2 * Q28 + Z * (R(3893, 280) - 33 * log(2)) * Q51
    + Z * (76 * E0**2 - 120 * E0**2 * log(2) + 105 * Q9) * Q53
    - 105 * Z * Q59 + R(105, 4) * Q61 + 4 * Z * (R(7, 5) + 3 * log(2)) * Q62
    + 88 * Z * Qt52 - 72 * Qt54 - 297 * Qt55
    + Z**2 * (R(513, 4) - 90 * log(2)) * Qt57 - 24 * Z * Qt58 - 63 * Qt60 + 12 * Z * Qt63
    + Z * (R(3317, 140) * E0 + R(5755, 56) * Z**2 - R(85, 6) * pi**2 * Z**2 + 6 * E0 * log(2) - 362 * Z**2 * log(2)
           + 45 * Z**2 * log(2)**2 + L2 * Q7 + R(225, 2) * Z**2 * zeta(3)) * Q1
) + Z**3 / (2 * pi) * betaL * Q1 + Z**2 / (2 * pi**2) * B50 * Q1 + Z / (2 * pi**3) * C40 * Q1 + Esec

# ---------------------------------------------------------------- E_sec, lines 315-321
ESEC = 2 * S_FS + (1 / pi) * (R(19, 45) - R(2, 3) * log(2)) * S_HR - R(7, 3) / pi * S_R3

DIM = {E0: 2, E4: 4, Q1: 3, Q3: 4, Q4: 5, Q6T: 5, Q7: 1, Q9: 3, Q10: 4, Q11: 2, Q12: 2, Q13: 2, Q14: 3, Q15: 3,
       Q16: 3, Q17: 3, Q18: 4, Q21: 4, Q22: 4, Q24: 4, Q25: 5, Q28: 5, Q51: 5, Q53: 1, Q59: 4, Q61: 5, Q62: 4,
       Qt52: 4, Qt54: 4, Qt55: 5, Qt57: 4, Qt58: 4, Qt60: 5, Qt63: 4, betaL: 0, B50: 0, C40: 0,
       S_HR: 6, S_FS: 6, S_R3: 5}
SYMS = list(DIM)


def terms_by_power(expr):
    poly = sp.Poly(sp.expand(expr), Z, *SYMS)
    out = {}
    for monom, coef in poly.terms():
        p = monom[0] + sum(e * DIM[s] for e, s in zip(monom[1:], SYMS))
        mono = sp.Mul(*[g**e for g, e in zip([Z] + SYMS, monom)])
        out.setdefault(p, []).append((mono, sp.nsimplify(coef)))
    return out


def mechanical_reading(path):
    data = pathlib.Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest() != YPP23_TEX_SHA256:
        raise SystemExit("helike_ma7_4.tex: SHA-256 mismatch")
    lines = data.decode("utf-8").splitlines()

    def conv(a, b, extra):
        tex = "\n".join(lines[a - 1:b])
        for old, new in extra:
            tex = tex.replace(old, new)
        tex = tex.replace(r"\begin{align}", "").replace(r"\end{align}", "").replace(r"\label{eq:4}", "")
        py = cft.to_python(cft.strip_lhs(tex))
        loc = dict(cft.LOCALS)
        loc.update({n: S[n] for n in names})
        return sp.sympify(py, locals=loc)

    pre = [(r"\widetilde{Q}_{" + n[2:] + "}", f" {n} ") for n in names if n.startswith("Qt")]
    pre += [("E_4", " E4 "), (r"\beta_L", " betaL "), ("C_{40}", " C40 "), (r"E_{\rm sec}", " Esec ")]
    e70 = conv(236, 289, pre)
    msec = [(r"\Big< H_{\rm fs}^{(5)}\frac{1}{(E_0-H_0)'}H_{\rm fs}^{(4)}\Big>", " S_FS "),
            (r"\Big< H_R'\frac{1}{(E_0-H_0)'}H_R\Big>", " S_HR "),
            (r"\Big< \frac1{r^3} \frac{1}{(E_0-H_0)'}H_R\Big>", " S_R3 ")]
    esec = conv(315, 321, msec)
    return e70, esec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", help="path to YPP23 helike_ma7_4.tex (arXiv:2211.17062v1) for the mechanical reading")
    args = ap.parse_args()
    print("H2 run 5: YPP23 eq:4 (E^(7,0)) transcribed and power-counted. Exploratory (D-003). No numerical result.")
    if args.source:
        e70, esec = mechanical_reading(args.source)
        d1 = sp.simplify(sp.expand(e70 - E70))
        d2 = sp.simplify(sp.expand(esec - ESEC))
        print(f"1. mechanical reading (C0's converter) minus hand transcription: eq:4 {d1}; E_sec {d2}")
    else:
        print("1. mechanical reading skipped (pass --source helike_ma7_4.tex)")
    full = sp.expand(E70.subs(Esec, ESEC))
    tb = terms_by_power(full)
    print("2. power counting of E^(7,0) with E_sec inserted (monomial: coefficient), Z^p at leading order")
    for p in sorted(tb, reverse=True):
        need = {6: "first-order 1/Z corrections (c1 needs them)", 5: "leading-order values only"}.get(p, "not in c1")
        print(f"  p = {p} ({len(tb[p])} terms; {need}):")
        for mono, coef in sorted(tb[p], key=lambda t: str(t[0])):
            print(f"    {mono}: {coef}  [= {float(coef):.6f}]")


if __name__ == "__main__":
    main()
