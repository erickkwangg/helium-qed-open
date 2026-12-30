#!/usr/bin/env python3
"""W5 stage D9, part 4: E_SE's first-order part for helium triplet states, from our own pieces, written in the
operator basis Q_1 ... Q_64 of PYP21's Table 4.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, D9: "conversion to PYP21's Q basis"; NOTES 26j,
"Next"). Exact (SymPy), except one numerical check of an identity (an estimate, labelled below). No printed
coefficient is used; compare_d9d.py compares the result with PYP21 (lines 297-334) after this output is pushed.

E_SE = (1/pi) {sum_k c_k Q_k + c_E0E4 E0 E4 + c_E4Q7 E4 Q7} + (1/pi) c_SHR S_HR + 2 <H''(5) G' H''(4)>, in units of
alpha^7 m, atomic units. The last term (the spin-dependent second-order rows of Tables 2-3) is not part of this
stage: it is rule SO1's (2^3S) and run 6's (2^3P) business (NOTES 11 and 15). Our pieces:
  - E_SE^A (d7_sum.json, stage D7 part 3, NOTES 26b): the electron-nucleus operators, "(1/pi) x operator, per
    electron with (1<->2) unless '(total)'", each coefficient as constant + L (L = 2 ln(alpha^-2) - 2 ln 2) +
    ln(lambda), with chi0 a symbol;
  - chi0 = 1/6 (d7_matching.json, stage D7 part 5, NOTES 26i: fixed by delta's independence of Z, given F_H);
  - E_SE^B in coordinate space for triplet states (d7_coord.json, stage D7 part 6, NOTES 26j), with h2 a symbol:
    E_2 enters as H_2 = pi alpha^3 h2 q; its value is not used, and the owner's decision on its comparison with the
    paper is still open (NOTES 21g);
  - delta (d7_matching.json): E_delta = delta Z^3 <delta^3(r1) + delta^3(r2)> (the matching condition
    F_H = (pi/Z^6) E_SE^A(1S) + delta), written with ln(Lambda) and ln(alpha); Lambda = alpha^2 lambda.
The cutoff lambda: every coefficient is given with ln(lambda) kept, and in the form lambda -> 1, PYP21r's convention
(hela7rad_corrected2.tex line 1787). For delta, lambda -> 1 is the substitution ln(Lambda) -> ln(alpha^2) that
d7_matching.json records as the paper's step (not derived here). That lambda cancels against E_L (W3) and E_exch (W4)
is C1's row 8, not done here.
The conversion uses only the definitions of Table 4 (PYP21 lines 754-826, as named in Q_DEFS below), the symmetry of
|psi|^2 under 1 <-> 2 (so <O(1,2)> = <O(2,1)> on 2^3S and 2^3P), sigma1^ij sigma2^ij = 2 on triplets at d = 3 (the
convention of d6_e5_e6.py), and, for the second form only, one identity:
  Form "own": our operator set, with Q_64 = p^i (delta^ij r^2 - 3 r^i r^j)/r^5 p^j kept. This form uses no identity.
  Form "paper basis": Q_64 replaced by PYP21's expectation-value identity eq. (ident) (hea7lamb_v2.tex lines
    262-266): Q_64 = Q_6T/6 + (Z/2) Q_18 - Q_10/2 (the (Z/4)(r1/r1^3 - r2/r2^3).r/r^3 term is (Z/2) Q_18 by 1 <-> 2
    symmetry). Not derived here; checked numerically with our own expectation values (H3 and H5, an estimate), and
    used only to put our coefficients in the operator set that PYP21's printed formula uses.

Output: helium/w5/d9_se_qbasis.json and d9_se_qbasis_output.txt.
Run:  python helium/w5/d9_se_qbasis.py   (a few seconds)
"""

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

R = sp.Rational
Z, E0, E4 = sp.symbols("Z E0 E4")
Q7 = sp.Symbol("Q7")                      # <1/r> as a number (it multiplies a delta term)
LP, LNLAM, H2, GAM, LNA, LNLAMBDA = sp.symbols("LP lnlambda h2 gamma_E lnalpha lnLambda")
CHI0, L = sp.symbols("chi0 L")
s1, s2, s12 = sp.symbols("s1 s2 s12")     # 1/r1, 1/r2, 1/r
ln2 = sp.log(2)
S1S2_TRIPLET = 2                          # sigma1^ij sigma2^ij on a triplet at d = 3 (d6_e5_e6.py's convention)

# L = 2 ln(alpha^-2) - 2 ln 2 = 2 LP with LP = ln(alpha^-2/2), PYP21's logarithm; ln(alpha) = -(LP + ln 2)/2
TO_LP = {L: 2 * LP, LNA: -(LP + ln2) / 2}

# Table 4's operators used here (PYP21 lines 754-826)
Q_DEFS = {
    "Q1": "4 pi delta^3(r1)", "Q3": "4 pi delta^3(r1)/r2", "Q4": "4 pi delta^3(r1) p2^2",
    "Q6T": "4 pi p delta^3(r) p", "Q7": "1/r", "Q10": "1/r^4", "Q11": "1/r1^2", "Q12": "1/(r1 r2)",
    "Q13": "1/(r1 r)", "Q14": "1/(r1 r2 r)", "Q15": "1/(r1^2 r2)", "Q16": "1/(r1^2 r)", "Q17": "1/(r1 r^2)",
    "Q18": "(r1.r)/(r1^3 r^3)", "Q21": "p2^2/r1^2", "Q22": "p1 (1/r1^2) p1",
    "Q24": "p1^i (r^i r^j + delta^ij r^2)/(r1 r^3) p2^j", "Q25": "P^i (3 r^i r^j - delta^ij r^2)/r^5 P^j",
    "Q28": "p1^2 (1/r1) p2^2", "Q51": "4 pi p1 delta^3(r1) p1", "Q53": "1/r1", "Q54": "1/r^4 (ln r + gamma)",
    "Q57": "1/r1^4", "Q64": "p^i (delta^ij r^2 - 3 r^i r^j)/r^5 p^j",
}
TABLE4_LINES = {"Q1": 754, "Q3": 756, "Q4": 757, "Q6T": 759, "Q7": 760, "Q10": 763, "Q11": 764, "Q12": 765,
                "Q13": 766, "Q14": 767, "Q15": 768, "Q16": 769, "Q17": 770, "Q18": 771, "Q21": 774, "Q22": 775,
                "Q24": 777, "Q25": 778, "Q28": 783, "Q51": 818, "Q53": 820, "Q54": 821, "Q57": 824, "Q64": 832}
# monomials s1^a s2^b s12^c -> Q (with 1 <-> 2 symmetry: a and b may be swapped)
MONO = {(1, 0, 0): "Q53", (0, 0, 1): "Q7", (2, 0, 0): "Q11", (1, 1, 0): "Q12", (1, 0, 1): "Q13", (1, 1, 1): "Q14",
        (2, 1, 0): "Q15", (2, 0, 1): "Q16", (1, 0, 2): "Q17", (4, 0, 0): "Q57"}
ORDER = ["E0 E4", "Q1", "Q3", "Q4", "Q6T", "E4 Q7", "Q10", "Q11", "Q12", "Q13", "Q14", "Q15", "Q16", "Q17", "Q18",
         "Q21", "Q22", "Q24", "Q25", "Q28", "Q51", "Q53", "Q54", "Q57", "Q64"]


def mono_to_Q(expr):
    """A polynomial in s1, s2, s12 (coefficients free of them) -> {Q: coefficient}, using <f(1,2)> = <f(2,1)>."""
    out = {}
    poly = sp.Poly(sp.expand(expr), s1, s2, s12)
    for (a, b, c), coef in poly.terms():
        key = (a, b, c) if (a, b, c) in MONO else (b, a, c)
        if key not in MONO:
            raise KeyError(f"no Table 4 operator for 1/(r1^{a} r2^{b} r^{c})")
        out[MONO[key]] = sp.expand(out.get(MONO[key], 0) + coef)
    return out


def addto(acc, d, factor=1):
    for k, v in d.items():
        acc[k] = sp.expand(acc.get(k, 0) + factor * v)


def block_coefficient(entry, chi0):
    """constant + L x (L coefficient) + ln(lambda) x (its coefficient), chi0 substituted, L -> 2 LP."""
    loc = {"chi0": CHI0}
    c = (sp.sympify(entry["constant"], locals=loc) + sp.sympify(entry["L"]) * L
         + sp.sympify(entry["lnlambda"]) * LNLAM)
    return sp.expand(c.subs(CHI0, chi0).subs(TO_LP))


def main():
    lines = []

    def log(s=""):
        print(s)
        lines.append(s)
        sys.stdout.flush()

    checks = []

    def check(name, ok, detail=""):
        checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})
        log(f"  [{'pass' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))

    ssum = json.loads((HERE / "d7_sum.json").read_text())
    coord = json.loads((HERE / "d7_coord.json").read_text())
    match = json.loads((HERE / "d7_matching.json").read_text())
    chi0 = sp.Rational(match["chi0"])
    log("W5 stage D9 part 4: E_SE's first-order part of helium triplet states from our own pieces, in PYP21's Q basis")
    log("Exact (SymPy); one identity check is numerical (an estimate). Nothing here is compared with a printed")
    log("coefficient; compare_d9d.py does that after this output is pushed.")
    log(f"Inputs: d7_sum.json (E_SE^A), d7_coord.json (E_SE^B, coordinate form; chi0 used there: {coord['chi0_used']}),")
    log(f"        d7_matching.json (delta; chi0 = {chi0}). h2 (E_2) is a symbol; its value is not used.")
    log("Form: E_SE = (1/pi){sum_k c_k Q_k + ...} + (1/pi) c_SHR S_HR + 2<H''(5) G' H''(4)> (the last term not here).")
    log("LP = ln(alpha^-2/2) (PYP21's logarithm); lnlambda = ln(lambda), lambda the cutoff of Lambda = alpha^2 lambda.")
    log()
    assert sp.Rational(coord["chi0_used"]) == chi0, "d7_coord.json used another chi0"

    A = ssum["E_SE_A"]
    known = {"pi Z delta(r1) E0", "pi Z delta(r1) <1/r>", "pi Z delta(r1)/r2", "pi Z delta(r1) Z/r2",
             "pi Z delta(r1) p2^2", "p1 pi Z delta(r1) p1", "u1^2 Z/r1", "u1 Z^2/r1^2", "Y1", "p1^2 (Z/r1) p2^2",
             "p1^i (Z/r1) X^ij p2^j", "Z^2/r1^4", "N1.F", "s1s2 N1.F", "S_HR = <H_R' G' H_R> (total)",
             "E4 (2<1/r> - 4 E0) (total)"}
    check("E_SE^A holds exactly the 16 blocks this conversion knows", set(A) == known, sorted(set(A) ^ known))
    c = {k: block_coefficient(v, chi0) for k, v in A.items()}
    log("1. E_SE^A (electron-nucleus), each per-electron block doubled (1 <-> 2):")
    B = {}            # (1/pi){...}: Q -> coefficient
    contrib = {}      # where each Q coefficient comes from, for the record

    def put(src, d, factor=1):
        addto(B, d, factor)
        for k in d:
            contrib.setdefault(k, []).append(src)

    q = Z / 4         # pi Z delta^3(r1) = (Z/4) Q1-type operator
    put("A: pi Z delta(r1) E0", {"Q1": 2 * c["pi Z delta(r1) E0"] * q * E0})
    put("A: pi Z delta(r1) <1/r>", {"Q1": 2 * c["pi Z delta(r1) <1/r>"] * q * Q7})
    put("A: pi Z delta(r1)/r2", {"Q3": 2 * c["pi Z delta(r1)/r2"] * q})
    put("A: pi Z delta(r1) Z/r2", {"Q3": 2 * c["pi Z delta(r1) Z/r2"] * q * Z})
    put("A: pi Z delta(r1) p2^2", {"Q4": 2 * c["pi Z delta(r1) p2^2"] * q})
    put("A: p1 pi Z delta(r1) p1", {"Q51": 2 * c["p1 pi Z delta(r1) p1"] * q})
    u1 = E0 + Z * s2 - s12
    put("A: u1^2 Z/r1", mono_to_Q(2 * c["u1^2 Z/r1"] * u1**2 * Z * s1))
    put("A: u1 Z^2/r1^2", mono_to_Q(2 * c["u1 Z^2/r1^2"] * u1 * Z**2 * s1**2))
    # Y1 = (E0 + Z/r2 - 1/r - p2^2/2) Z^2/r1^2 - (1/2) p1 (Z^2/r1^2) p1; p2^2 commutes with 1/r1^2
    put("A: Y1", mono_to_Q(2 * c["Y1"] * u1 * Z**2 * s1**2))
    put("A: Y1", {"Q21": 2 * c["Y1"] * (-R(1, 2)) * Z**2, "Q22": 2 * c["Y1"] * (-R(1, 2)) * Z**2})
    put("A: p1^2 (Z/r1) p2^2", {"Q28": 2 * c["p1^2 (Z/r1) p2^2"] * Z})
    # (Z/r1) X^ij = Z (delta^ij r^2 + r^i r^j)/(r1 r^3): Q24's kernel
    put("A: p1^i (Z/r1) X^ij p2^j", {"Q24": 2 * c["p1^i (Z/r1) X^ij p2^j"] * Z})
    put("A: Z^2/r1^4", {"Q57": 2 * c["Z^2/r1^4"] * Z**2})
    # N1.F = Z r1.r/(r1^3 r^3) = Z x Q18's operator
    put("A: N1.F", {"Q18": 2 * c["N1.F"] * Z})
    put("A: s1s2 N1.F", {"Q18": 2 * c["s1s2 N1.F"] * S1S2_TRIPLET * Z})
    # totals (not doubled)
    cE = c["E4 (2<1/r> - 4 E0) (total)"]
    put("A: E4 (2<1/r> - 4 E0)", {"E0 E4": -4 * cE, "E4 Q7": 2 * cE})
    c_shr = c["S_HR = <H_R' G' H_R> (total)"]
    for k in ("u1^2 Z/r1", "Z^2/r1^4", "N1.F", "s1s2 N1.F", "S_HR = <H_R' G' H_R> (total)"):
        log(f"   {k:32} {c[k]}")
    log("   (all 16 blocks in d9_se_qbasis.json)")
    log()

    log("2. E_SE^B (electron-electron, coordinate form for triplet states), alpha^7 m x coefficient x operator:")
    ops = coord["operators"]
    loc = {"L": L, "lnlambda": LNLAM, "h2": H2, "gamma_E": GAM, "lnalpha": LNA, "pi": sp.pi}
    cb = {k: sp.expand(sp.sympify(v, locals=loc).subs(TO_LP)) for k, v in ops.items()}
    knownB = {"p delta^3(r) p", "P^i P^j (delta^ij r^2 - 3 r^i r^j)/r^5", "p^i (delta^ij r^2 - 3 r^i r^j)/r^5 p^j",
              "1/r^4", "ln r/r^4"}
    check("E_SE^B (coordinate form) holds exactly the 5 operators this conversion knows", set(cb) == knownB,
          sorted(set(cb) ^ knownB))
    for k, v in cb.items():
        log(f"   {k:42} {v}")
    # energy = cb x <op>; in (1/pi){...}: p delta p = Q6T/(4 pi); the others carry their 1/pi already
    put("B: p delta p", {"Q6T": cb["p delta^3(r) p"] / 4})
    # P^i P^j (delta^ij r^2 - 3 r^i r^j)/r^5 = -Q25's operator (P commutes with functions of r)
    put("B: P P tensor", {"Q25": -sp.pi * cb["P^i P^j (delta^ij r^2 - 3 r^i r^j)/r^5"]})
    put("B: p p tensor", {"Q64": sp.pi * cb["p^i (delta^ij r^2 - 3 r^i r^j)/r^5 p^j"]})
    put("B: 1/r^4", {"Q10": sp.pi * cb["1/r^4"]})
    # ln r/r^4 = Q54 - gamma Q10 (Q54 = (ln r + gamma)/r^4)
    put("B: ln r/r^4", {"Q54": sp.pi * cb["ln r/r^4"], "Q10": -GAM * sp.pi * cb["ln r/r^4"]})
    log()

    log("3. delta: E_delta = delta Z^3 <delta^3(r1) + delta^3(r2)> = (1/pi) (delta Z^3/2) Q1 (1 <-> 2 symmetry).")
    dl = sp.sympify(match["delta"], locals={"lnLambda": LNLAMBDA, "lnalpha": LNA, "zeta": sp.zeta})
    dl_lam = sp.expand(dl.subs(LNLAMBDA, 2 * LNA + LNLAM).subs(TO_LP))      # Lambda = alpha^2 lambda
    log(f"   delta with Lambda = alpha^2 lambda, in LP and ln(lambda): {dl_lam}")
    rec = sp.sympify(match["delta_after_the_papers_substitution_lnLambda_to_2_lnalpha (not derived)"],
                     locals={"lnalpha": LNA, "zeta": sp.zeta})
    check("delta at lambda -> 1 equals d7_matching.json's recorded substitution ln(Lambda) -> 2 ln(alpha)",
          sp.simplify(dl_lam.subs(LNLAM, 0) - sp.expand(rec.subs(TO_LP))) == 0)
    put("delta", {"Q1": dl_lam * Z**3 / 2})
    log()

    # --- checks on the assembled coefficients (none uses a printed coefficient)
    log("4. Checks:")
    allc = {k: sp.expand(v) for k, v in B.items() if sp.expand(v) != 0}
    check("h2 enters only Q10's coefficient, as -h2", all(H2 not in v.free_symbols for k, v in allc.items()
                                                          if k != "Q10")
          and sp.expand(allc["Q10"]).coeff(H2) == -1)
    check("gamma cancels between 1/r^4 and ln r/r^4 (Q10 has no gamma)", GAM not in allc["Q10"].free_symbols)
    check("no ln(alpha), chi0 or L left (only LP)", all(not ({LNA, CHI0, L, LNLAMBDA} & v.free_symbols)
                                                       for v in allc.values()))
    check("the operator set is the expected one", set(allc) == set(ORDER), sorted(set(allc) ^ set(ORDER)))
    # E_SE^A's and E_SE^B's ln(lambda) enters only through ln Lambda_eps = 1/eps + L - 2 ln lambda
    lamA = all(sp.expand(sp.sympify(v["lnlambda"]) + 2 * sp.sympify(v["L"])) == 0 for v in A.values())
    lamB = all(sp.expand(sp.diff(sp.sympify(v, locals=loc), LNLAM) + 2 * sp.diff(sp.sympify(v, locals=loc), L)) == 0
               for v in ops.values())
    check("in E_SE^A and E_SE^B, ln(lambda) enters only as L - 2 ln(lambda)", lamA and lamB)
    # the whole first-order part, apart from delta, is a function of L - 2 ln(lambda) = -2 ln Lambda - 2 ln 2 and
    # of the explicit ln(alpha) of the 1/r^4 term; delta brings its own ln(lambda) (from Lambda): record it
    lam_part = {k: sp.expand(sp.diff(v, LNLAM)) for k, v in allc.items() if sp.diff(v, LNLAM) != 0}
    log("   ln(lambda) parts (d/d ln lambda of each coefficient): " + "; ".join(f"{k}: {v}" for k, v in lam_part.items()))
    # numerical check of PYP21's identity (ident) with our own expectation values (an estimate)
    h5 = json.loads((ROOT / "helium" / "checks" / "h5" / "assemble_h5.json").read_text())
    ident = {}
    for st in ("2^3S", "2^3P"):
        o = h5[st]["operators"]
        v = {k: float(o[k]["ours"]) for k in ("Q6T", "Q18", "Q10", "Q64")}
        u = {k: float(o[k]["u"]) for k in ("Q6T", "Q18", "Q10", "Q64")}
        rhs = v["Q6T"] / 6 + 2 / 2 * v["Q18"] - v["Q10"] / 2
        diff = v["Q64"] - rhs
        usum = u["Q64"] + u["Q6T"] / 6 + u["Q18"] + u["Q10"] / 2
        ident[st] = {"Q64": v["Q64"], "Q6T/6 + (Z/2) Q18 - Q10/2": rhs, "difference": diff, "u_sum": usum,
                     "ratio": abs(diff) / usum}
        check(f"identity (ident) on our {st} values (estimate): |Q64 - (Q6T/6 + (Z/2)Q18 - Q10/2)| <= sum of u",
              abs(diff) <= usum, f"difference {diff:.2e}, u sum {usum:.2e}")
    log()

    # --- the two forms, lambda kept and lambda -> 1
    own = {k: allc[k] for k in ORDER if k in allc}
    paper = dict(own)
    c64 = paper.pop("Q64")
    addto(paper, {"Q6T": c64 / 6, "Q18": c64 * Z / 2, "Q10": -c64 / 2})
    paper = {k: sp.expand(paper[k]) for k in ORDER if k in paper and sp.expand(paper[k]) != 0}
    own1 = {k: sp.expand(v.subs(LNLAM, 0)) for k, v in own.items()}
    paper1 = {k: sp.expand(v.subs(LNLAM, 0)) for k, v in paper.items()}
    c_shr1 = sp.expand(c_shr.subs(LNLAM, 0))

    log("5. Result, lambda -> 1 (PYP21r line 1787), form 'paper basis' (Q64 by the identity (ident)):")
    log("   E_SE = (1/pi){ sum of the terms below } + (1/pi) c_SHR S_HR + 2<H''(5) G' H''(4)>")
    for k in ORDER:
        if k in paper1:
            log(f"   {k:6} {str(paper1[k]):<90}  ({Q_DEFS[k] if ' ' not in k else 'product of expectation values'})")
    log(f"   c_SHR = {c_shr1}")
    log("   Form 'own' differs only in: " + ", ".join(f"{k}: {own1.get(k, 0)}" for k in ("Q6T", "Q10", "Q18", "Q64")))
    log()
    log("6. The Q1 coefficient over Z, grouped: " + str(sp.collect(sp.expand(paper1["Q1"] / Z), [E0, Q7, LP])))
    log()
    ok = all(x["pass"] for x in checks)
    log(f"All {len(checks)} checks pass: {ok}")

    def strs(d):
        return {k: str(v) for k, v in d.items()}

    res = {
        "stage": "W5 D9 part 4: E_SE's first-order part in PYP21's Q basis (triplet states)",
        "units": "alpha^7 m, atomic units; E_SE = (1/pi){sum_k c_k Q_k + c[E0 E4] E0 E4 + c[E4 Q7] E4 Q7} + (1/pi) "
                 "c_SHR S_HR + 2<H''(5) G' H''(4)> (the last term not in this file). LP = ln(alpha^-2/2); lnlambda = "
                 "ln(lambda), Lambda = alpha^2 lambda; h2: H_2 = pi alpha^3 h2 q (E_2, a symbol, value not used); Q7 "
                 "and E0, E4 as numbers where they multiply another operator.",
        "Q_definitions": Q_DEFS, "Table4_lines_hea7lamb_v2": TABLE4_LINES,
        "chi0": str(chi0), "sigma1ij_sigma2ij_triplet": S1S2_TRIPLET,
        "coefficients_own_form": strs(own), "coefficients_own_form_lambda_to_1": strs(own1),
        "coefficients_paper_basis": strs(paper), "coefficients_paper_basis_lambda_to_1": strs(paper1),
        "c_SHR": str(c_shr), "c_SHR_lambda_to_1": str(c_shr1),
        "identity_ident": {"statement": "Q64 = Q6T/6 + (Z/2) Q18 - Q10/2 (PYP21 eq. ident, hea7lamb_v2.tex lines "
                                        "262-266; not derived here)",
                           "numerical_check_estimate": ident},
        "contributions": {k: sorted(set(v)) for k, v in contrib.items()},
        "block_coefficients_E_SE_A": strs(c), "coordinate_coefficients_E_SE_B": strs(cb),
        "delta_lambda_kept": str(dl_lam),
        "lambda_dependence": strs(lam_part),
        "not_included": ["2<H''(5) G' H''(4)>: the spin-dependent second-order rows (SO1 for 2^3S, run 6 for 2^3P)",
                         "the values: a later rule (step 5)"],
        "checks": checks, "all_checks_pass": ok,
        "inputs": ["d7_sum.json", "d7_coord.json", "d7_matching.json",
                   "helium/checks/h5/assemble_h5.json (only for the identity's numerical check)"],
    }
    (HERE / "d9_se_qbasis.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "d9_se_qbasis_output.txt").write_text("\n".join(lines) + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
