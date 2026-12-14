"""RV1 area E (reviewer's own code): YPP23 eq:3 read MECHANICALLY from the LaTeX by the reviewer's own
converter, then the Z^5 coefficient c1^(7,1)(2^3S) assembled from the PROJECT's per-operator values.

What this tests: the project's transcription of eq:3 (helium/derivation/c1-coefficient/c1_parts.py, E71),
its power counting and its assembly arithmetic. What it does NOT test: the per-operator input values
(typed below from the project's committed outputs) and the formula eq:3 itself.

Usage: python -I rv1e_eq3_assembly.py /tmp/rv1_src/2211.17062v1/x/helike_ma7_4.tex
Source: arXiv:2211.17062v1, helike_ma7_4.tex, lines 213-232 (eq:3).
All inputs labelled 'project' are copied from the project's output files (named in the comments).
First-order inputs are ESTIMATES (the project's); leading-order inputs are exact (the project's closed forms).
"""
import re
import sys
import sympy as sp
from sympy import Rational as R, log, pi, sqrt

tex_path = sys.argv[1]
lines = open(tex_path, encoding="utf-8").read().splitlines()
i0 = next(i for i, l in enumerate(lines) if r"\label{eq:3}" in l)
i1 = next(i for i in range(i0, len(lines)) if r"\end{align}" in lines[i])
print(f"eq:3 found at lines {i0 + 1}-{i1 + 1} of the LaTeX file")
raw = "\n".join(lines[i0:i1 + 1])


def read_group(s, i):
    """s[i] is the first char of a \\frac argument: return (text, next index)."""
    while s[i].isspace():
        i += 1
    if s[i] == "{":
        depth, j = 1, i + 1
        while depth:
            depth += {"{": 1, "}": -1}.get(s[j], 0)
            j += 1
        return s[i + 1:j - 1], j
    return s[i], i + 1


def fracs(s):
    while True:
        k = s.find(r"\frac")
        if k < 0:
            return s
        a, j = read_group(s, k + 5)
        b, j = read_group(s, j)
        s = s[:k] + f"(({fracs(a)})/({fracs(b)}))" + s[j:]


def convert(tex):
    s = tex
    s = s[s.index("=", s.index("E^{(7,1)}")) + 1:]               # drop the left-hand side
    s = s[:s.index(r"\end{align}")]
    s = re.sub(r"\\bigg\\langle.*?\\bigg\\rangle", " SHR ", s, flags=re.S)   # the second-order term
    s = s.replace(r"\widetilde{Q}_{57}", " Qt57 ")
    s = re.sub(r"Q_\{(\w+)\}", r" Q\1 ", s)
    s = s.replace("E_0", " E0 ").replace("E_4", " E4 ")
    s = s.replace(r"\ln 2", " LOG2 ").replace(r"\pi", " PI ")
    for m in (r"\nonumber", r"\\", "&", r"\,", r"\ ", r"\Bigg", r"\Big", r"\bigg", r"\big"):
        s = s.replace(m, " ")
    s = s.replace("[", "(").replace("]", ")")
    s = fracs(s)
    s = s.replace("^", "**")
    s = s.strip().rstrip(",").strip()
    assert "\\" not in s and "{" not in s and "}" not in s, s
    toks = re.findall(r"\*\*|[A-Za-z_][A-Za-z_0-9]*|\d+|[()+\-/]", s)
    assert "".join(toks) == re.sub(r"\s+", "", s), "tokenizer lost characters"
    out = []
    for t in toks:
        if out:
            left, right = out[-1], t
            left_val = left == ")" or left[0].isalnum()
            right_val = right == "(" or right[0].isalnum()
            if left_val and right_val:
                out.append("*")
        out.append(t)
    return " ".join(out)


py = convert(raw)
names = sorted(set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", py)))
sym = {n: sp.Symbol(n) for n in names}
sym["LOG2"], sym["PI"] = log(2), pi
E71 = sp.sympify(py, locals=sym)
print("Mechanical reading of eq:3 (reviewer's converter), symbols found:")
print("  ", ", ".join(n for n in names if n not in ("LOG2", "PI")))
nterms = len(sp.Add.make_args(sp.expand(E71 * 3 * pi)))
print(f"   number of monomials in 3 pi E^(7,1): {nterms}")

# Reviewer's own scaling dimensions: <X>(Z) = Z^k (X_0 + X_1/Z + ...); lengths ~ 1/Z, momenta ~ Z, delta^3 ~ Z^3.
DIM = dict(E0=2, E4=4, Q1=3, Q3=4, Q4=5, Q6T=5, Q7=1, Q10=4, Q11=2, Q12=2, Q13=2, Q14=3, Q15=3, Q16=3, Q17=3,
           Q18=4, Q21=4, Q22=4, Q24=4, Q28=5, Q51=5, Q53=1, Q62=4, Qt57=4, SHR=6)
used = [n for n in names if n not in ("LOG2", "PI", "Z")]
assert set(used) == set(DIM), (set(used) ^ set(DIM))
Z = sym["Z"]
x0 = {n: sp.Symbol(n + "_0") for n in DIM}
x1 = {n: sp.Symbol(n + "_1") for n in DIM}
expanded = sp.expand(E71.subs({sym[n]: Z**DIM[n] * (x0[n] + x1[n] / Z) for n in DIM}, simultaneous=True))
assert sp.Poly(expanded, Z).degree() == 6
c0_expr = expanded.coeff(Z, 6)
c1_expr = expanded.coeff(Z, 5)

# ---- PROJECT inputs for 2^3S (Z = 1 scaled, per-electron convention of YPP23 Table oprsQ) -----------------
# exact leading-order values: c1_parts_output.txt ("Leading-order inputs (exact)"), pair_function_output.txt (A_0),
# NOTES 4c (Q51_0 = 0, Qt57_0 = 4 ln 2 - 67/16), NOTES 4b (Q24_0 = 0), NOTES 4d (S_HR_0 = 169379/46656)
V0 = dict(E0=R(-5, 8), E4=R(-21, 128), Q1=R(9, 4), Q3=R(49, 108), Q4=R(17, 108), Q6T=R(1, 162), Q7=R(137, 729),
          Q10=sp.Symbol("Q10_0"), Q11=R(9, 8), Q12=R(601, 2916), Q13=R(721, 5832), Q14=R(23, 486),
          Q15=R(473, 1944), Q16=R(-1673, 1944) + log(9 * 3**R(1, 4) / 4), Q17=sp.Symbol("Q17_0"),
          Q18=log(16 * sqrt(3) / 243) + R(176, 81), Q21=R(217, 1944), Q22=R(37, 32), Q24=0, Q28=R(2843, 23328),
          Q51=0, Q53=R(5, 8), Q62=-1731 * log(3) / 8 + R(15319, 162) + 5576 * log(2) / 27,
          Qt57=4 * log(2) - R(67, 16), SHR=R(169379, 46656))
# first-order values: E1 exact; Q53_1 exact (Hellmann-Feynman); the rest are the project's ESTIMATES
# (pair_function_output.txt 'estimate'; breit_first_order_output.txt; qt57_first_order_output.txt;
#  q51_first_order_output.txt; s_hr_first_order_output.txt)
V1 = dict(E0=R(137, 729), E4=0.07693531, Q1=-0.4229669419, Q3=-0.3317900253, Q4=-0.2123466940,
          Q11=-0.1909074942, Q12=-0.1232547057, Q15=-0.1756238298, Q21=-0.1492935006, Q22=-0.2752380901,
          Q28=-0.1697620130, Q51=0, Q53=R(-137, 1458), Qt57=0.332534, SHR=-1.173118338)

s0 = {x0[n]: V0[n] for n in DIM}
c0 = sp.simplify(c0_expr.subs(s0))
print()
print("c0^(7,1)(2^3S) from eq:3 with the project's exact leading values:")
print("    value:", sp.N(c0, 15))
# hydrogen theory, YPP23 eq:27: c0 = (1/pi)[A61(1s) + A61(2s)/8]; A61(nS) includes the vacuum-polarization -2/15
A61_1s = R(28, 3) * log(2) - R(21, 20) - R(2, 15)
A61_2s = R(16, 3) * log(2) + R(67, 30) - R(2, 15)
c0_h = (A61_1s + A61_2s / 8) / pi
print("    hydrogen theory (1/pi)[A61(1s) + A61(2s)/8] =", sp.N(c0_h, 15), "; difference:", sp.simplify(c0 - c0_h))
print("    YPP23 Table 2 prints 1.913246")

# which first-order symbols does the Z^5 coefficient need?
need1 = sorted(str(s) for s in c1_expr.free_symbols if str(s).endswith("_1"))
print()
print("first-order inputs the Z^5 coefficient needs:", ", ".join(need1))
missing = [n for n in need1 if n[:-2] not in V1]
assert not missing, missing
c1_sub = c1_expr.subs(s0)
print("leading-order symbols left in the Z^5 coefficient after substitution (must be none):",
      sorted(str(s) for s in c1_sub.free_symbols if str(s).endswith("_0")))
c1 = c1_sub.subs({x1[n]: V1[n] for n in V1})
c1v = float(c1)
print()
print(f"c1^(7,1)(2^3S), reviewer's reading of eq:3 + project's inputs: {c1v:.9f}")
print("project (c1_71_result_output.txt): -0.482877 ; YPP23 Table 2 (a fit over Z = 2..12): -0.48289(4)")

print()
print("Breakdown of c1^(7,1)(2^3S) (contribution of each input; ESTIMATES where first order):")
rows = []
for n in V1:
    d = sp.diff(c1_sub, x1[n])
    if d != 0:
        rows.append((f"first order of {n}", float(d), float(V1[n]), float(d) * float(V1[n])))
lo_part = float(c1_sub.subs({x1[n]: 0 for n in DIM}))
for name, d, v, c in sorted(rows, key=lambda r: -abs(r[3])):
    print(f"   {name:22s} coefficient {d:+.6f} x value {v:+.9f} = {c:+.9f}")
print(f"   {'all leading-order (p = 5) terms':22s} {'':34s} = {lo_part:+.9f}")
print(f"   sum = {lo_part + sum(r[3] for r in rows):+.9f}")

# ---- the same assembly with the REVIEWER's first-order values where the reviewer computed them ------------
# (rv1e_first_order_pair_output.txt, pseudo-state sum, values at N = 80; ESTIMATES). Not recomputed by the reviewer and kept
# from the project: Q28_1, S_HR_1 (variant: the project's helper-agent value -1.17311797, NOTES 4d), Q51_1 = 0.
REV = dict(V1, Q1=-0.4229672607, Q3=-0.3317900564, Q4=-0.2123466902, Q11=-0.1909074987, Q12=-0.1232547054,
           Q15=-0.1756238289, Q21=-0.1492934979, Q22=-0.275238404, Qt57=0.332505678, E4=0.076935231)
print()
print("Same formula with the reviewer's first-order values (rv1e_first_order_pair.py) where available:")
tot = 0.0
for n in sorted(REV):
    d = float(sp.diff(c1_sub, x1[n]))
    shift = d * (float(REV[n]) - float(V1[n]))
    tot += shift
    if REV[n] != V1[n]:
        print(f"   {n:5s} reviewer {float(REV[n]):+.10f}  project {float(V1[n]):+.10f}  shift of c1 {shift:+.2e}")
c1_rev = float(c1_sub.subs({x1[n]: REV[n] for n in REV}))
print(f"   c1^(7,1)(2^3S) with the reviewer's values: {c1_rev:.7f}   (project inputs: {c1v:.7f}; total shift {tot:+.2e})")
REV2 = dict(REV, SHR=-1.17311797)
print(f"   ... and with S_HR_1 = -1.17311797 (the project's helper-agent value): {float(c1_sub.subs({x1[n]: REV2[n] for n in REV2})):.7f}")
print("   YPP23 Table 2: -0.48289(4).  Largest single shift: Qt57_1 (the project's 0.332534, u 2.8e-5, is 1.0 u high).")

# ---- S_HR_1 implied by YPP23's fitted c1, given every other input (reviewer's values where available) ------
rest = float(c1_sub.subs({x1[n]: REV[n] for n in REV if n != "SHR"}).subs(x1["SHR"], 0))
coef_shr = float(sp.diff(c1_sub, x1["SHR"]))
print()
print(f"S_HR_1 implied by YPP23's c1 = -0.48289(4) and all other inputs: {(-0.48289 - rest) / coef_shr:.5f} +- {4e-5 / coef_shr:.5f}")
print("   project: -1.173118338 (u 6.9e-7); the project's helper agent: -1.17311797.  (S_HR_1 was NOT recomputed by the reviewer.)")
