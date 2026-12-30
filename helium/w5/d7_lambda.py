#!/usr/bin/env python3
"""W5 stage D7 part 7: the cutoff lambda cancels with our own E_SE coefficients (C1's row 8, with the pure delta terms).

What is checked. PYP21r (arXiv:2012.00503v2) splits the radiative photon's momentum at Lambda = alpha^2 lambda
(line 393). E_SE, the relativistic Bethe logarithm E_L and the nonradiative E_exch each depend on lambda; their sum
must not. Task C1 checked this with the three papers' printed formulas (helium/checks/c1/REPORT.md, row 8). Here the
E_SE side is ours:
  - the ln(lambda) coefficient of every block of E_SE^A and E_SE^B (stage D7 part 3, d7_sum.json). It collects D3's
    second-order leftover, under c_sec = 5/9 + (2/3) ln(alpha^-2) - (2/3) ln(2 lambda), and D4's H_L^Lambda, through
    lnLambda_eps = 1/eps + L - 2 ln(lambda). D5 and D6 carry no lambda.
  - the coefficient delta of the pure electron-nucleus delta term (stage D7 part 5, d7_matching.json). It carries
    ln(Lambda) and ln^2(Lambda), with Lambda = alpha^2 lambda.
The other two parts are C1's transcriptions, imported unchanged from helium/checks/c1/c1_lambda.py; C1's cite()
entries tie each to its LaTeX line (151 of 151 found with the sources):
  - E_L's dropped terms (YPP18, arXiv:1808.00806v3): (2/3pi) D1 + (4/3pi) D2 + (2/3pi) D3 at ln(lambda), with their pure
    delta parts, and sum_i pref_i C_i/2 at ln^2(lambda);
  - E_exch's ln(2 lambda) terms (PYP20, arXiv:2004.12728v2, the momentum-space total).
W3 and W4 did not derive these terms. Nothing of PYP21r's E_SE is used here (compare_d7h.py compares with it afterwards).

Steps, all in code, exact SymPy:
  1. Our blocks go into C1's operator basis (MAP_A and MAP_B below). The conventions are d7_sum.json's 'units' and
     C1's docstring: a symbol with an electron label stands for X(1) + X(2), and E_SE^A carries 1/pi. Our u1 is C1's W,
     our N1.F is C1's Zr1r, and our s1s2 = sigma1^ij sigma2^ij is the papers' sigma1.sigma2 (PYP21r line 1950, PYP20
     line 1760).
  2. Momentum space goes to coordinate space with C1's transforms (triplet states, d = 3): q -> c(1)/r^4, the triplet
     rules for q^2 and (P1 - P2)^2, and the Fourier transforms of E_exch's B12 and B3 structures. Our blocks contain no
     [((P1 - P2).q)^2/q^2]: stage D7 part 3 already turned it into N1.F and pi q with the identity 2ph:to:3ph.
  3. PYP21r's identity Z^2/r1^4 = -2 Z^3/r1^3 - 2 Y1 - 12 Z^3 pi delta(r1) (line 2697; C1's apply_Z2r14_identity),
     with its delta term kept. PYP21r's appendix app:lambda and C1's row 8 drop it and leave the pure delta terms out.
  4. delta's lambda dependence: ln(Lambda) = 2 ln(alpha) + ln(lambda), and
     E_delta = delta Z^3 <delta(r1) + delta(r2)> = (Z^2/pi) delta x <pi Z delta(r1) + (1<->2)> (C1's symbol piZd1).
  5. The sum at ln(lambda), at ln^2(lambda) and at ln(alpha) ln(lambda). Every coefficient must be 0.
If all are 0, the total does not depend on lambda, so lambda may be set to 1 in every part. For delta that is the
paper's replacement ln(Lambda) -> ln(alpha^2) (PYP21r lines 1935-1937, eq:151), which stage D7 part 5 recorded only as
a substitution. The script also checks that delta at lambda = 1 is the value d7_matching.json recorded after that
substitution.

Not checked: the power-law terms in lambda (lambda, sqrt(lambda), lambda^2, lambda^3) that E_L drops. PYP21r and PYP20
print none on their side (C1's REPORT). The 1/eps poles were checked in stage D7 part 3.

Negative controls, in code: one of our ln(lambda) coefficients changed leaves exactly one operator; delta's ln^2
coefficient changed leaves the ln^2(lambda) and ln(alpha) ln(lambda) rows; the identity without its delta term leaves
the pure delta row.

  python helium/w5/d7_lambda.py > helium/w5/d7_lambda_output.txt     (writes d7_lambda.json; a few seconds)
"""

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c1"))
import c1_lambda as c1  # noqa: E402

R = sp.Rational
pi = sp.pi
Z = c1.Z
LNLAM = sp.Symbol("lnlambda")      # ln(lambda)
LNALPHA = sp.Symbol("lnalpha")     # ln(alpha)
LNBIG = sp.Symbol("lnLambda")      # ln(Lambda), Lambda = alpha^2 lambda

# Our blocks with no counterpart in C1's basis. Nothing else carries them, so their ln(lambda) coefficient must be 0.
S1S2_NF = sp.Symbol("s1s2 N1.F")
S1S2_PMP2 = sp.Symbol("[s1s2 (P1-P2)^2]")
S1S2_PP = sp.Symbol("[s1s2 P1.P2]")
S1S2_PIQ = sp.Symbol("[s1s2 pi q]")

MAP_A = {  # E_SE^A: (1/pi) x operator, + (1<->2) unless '(total)'; C1's symbols stand for <X(1) + X(2)>
    "pi Z delta(r1) E0": c1.dE,
    "pi Z delta(r1) <1/r>": c1.dir_,
    "pi Z delta(r1)/r2": c1.dr2,
    "u1^2 Z/r1": c1.W2Zr1,                 # u1 = E0 + Z/r2 - 1/r = C1's W
    "u1 Z^2/r1^2": c1.WZ2r12,
    "Z^2/r1^4": c1.Z2r14,
    "Y1": c1.Y1,                           # W Z^2/r1^2 - (1/2) p2^2 Z^2/r1^2 - (1/2) p1 Z^2/r1^2 p1, in both
    "p1^2 (Z/r1) p2^2": c1.p1Zp2,
    "p1^i (Z/r1) X^ij p2^j": c1.p1Zrp2,    # X^ij = (delta^ij + r^i r^j/r^2)/r, in both
    "S_HR = <H_R' G' H_R> (total)": c1.SO,
    "E4 (2<1/r> - 4 E0) (total)": 2 * c1.E4ir - 4 * c1.E0E4,
    "N1.F": c1.Zr1r,                       # Z r1.r/(r1^3 r^3), symmetrized as C1's Zr1r
    "p1 pi Z delta(r1) p1": c1.p1dp1,
    "s1s2 N1.F": S1S2_NF,
    "pi Z delta(r1) Z/r2": Z * c1.dr2,
    "pi Z delta(r1) p2^2": c1.dp22,
}
MAP_B = {  # E_SE^B: momentum-space kernels, no 1/pi; 'piq' = pi |q|
    "(P1-P2)^2": c1.PmP2,
    "q^2": c1.q2,
    "P1.P2": c1.PP,
    "(P1.q)(P2.q)/q^2": c1.P1qP2q,
    "s1s2 q^2": c1.sq2,
    "piq": pi * c1.qabs,
    "s1s2 (P1-P2)^2": S1S2_PMP2,
    "s1s2 P1.P2": S1S2_PP,
    "s1s2 piq": S1S2_PIQ,
}

OUT = []
CHECKS = []


def log(s=""):
    OUT.append(s)


def check(name, ok):
    CHECKS.append({"check": name, "pass": bool(ok)})
    log(f"  [{'pass' if ok else 'FAIL'}] {name}")
    return bool(ok)


def load_inputs():
    d7 = json.loads((HERE / "d7_sum.json").read_text())
    m = json.loads((HERE / "d7_matching.json").read_text())
    return d7, m


def ours_lnlambda(d7, shift=None):
    """ln(lambda) coefficient of our E_SE^A + E_SE^B in C1's basis. shift = (block, amount) changes one coefficient
    (a negative control)."""
    expr = sp.Integer(0)
    for part, table, pref in (("E_SE_A", MAP_A, 1 / pi), ("E_SE_B", MAP_B, sp.Integer(1))):
        for blk, rec in d7[part].items():
            c = sp.sympify(rec["lnlambda"])
            if shift and shift[0] == blk:
                c += shift[1]
            expr += c * pref * table[blk]
    return sp.expand(expr)


def delta_lambda(m, ln2_coeff=None):
    """delta (d7_matching.json) with ln(Lambda) = 2 ln(alpha) + ln(lambda): its ln^2(lambda), ln(lambda) and
    lambda-free parts. ln2_coeff replaces delta's ln^2(Lambda) coefficient (a negative control)."""
    delta = sp.sympify(m["delta"], locals={"lnLambda": LNBIG, "lnalpha": LNALPHA})
    if ln2_coeff is not None:
        delta = sp.expand(delta - delta.coeff(LNBIG, 2) * LNBIG**2 + ln2_coeff * LNBIG**2)
    lam = sp.expand(delta.subs(LNBIG, 2 * LNALPHA + LNLAM))
    return (sp.expand(lam.coeff(LNLAM, 2)), sp.expand(lam.coeff(LNLAM, 1)), sp.expand(lam.coeff(LNLAM, 0)))


def assemble(d7, m, shift=None, ln2_coeff=None, keep_identity_delta=True):
    """The three parts and the sum, at ln(lambda) and ln^2(lambda), in coordinate space."""
    ours = ours_lnlambda(d7, shift)
    d2, d1, _ = delta_lambda(m, ln2_coeff)
    unit = Z**2 / pi * c1.dpure                         # Z^3 <delta(r1) + delta(r2)> in C1's basis
    parts = {
        "E_L (YPP18)": sp.expand(c1.E_bethe_lambda_from_YPP18()),
        "E_SE (ours, without delta)": c1.to_coordinate(ours),
        "E_exch (PYP20)": c1.to_coordinate(c1.E_exch_lambda_PYP20()),
    }
    pre = sp.expand(sum(parts.values()))
    after = c1.apply_Z2r14_identity(pre, keep_delta=keep_identity_delta)
    parts["Z^2/r1^4 identity"] = sp.expand(after - pre)
    parts["E_SE: delta (ours)"] = sp.expand(d1 * unit)
    total = sp.expand(after + d1 * unit)
    ln2 = {"E_L (YPP18)": sp.expand(c1.ln2_lambda_coefficient() * Z**2 * c1.dpure),
           "E_SE: delta (ours)": sp.expand(d2 * unit)}
    return parts, total, ln2, sp.expand(sum(ln2.values())), ours, (d2, d1)


def operator_symbols(exprs):
    syms = set()
    for e in exprs:
        syms |= {s for s in sp.expand(e).free_symbols if s != Z}
    return sorted(syms, key=lambda s: str(s))


def fmt(v):
    """Display form: logs expanded (SymPy would otherwise print 25 ln 2 as log(33554432))."""
    return sp.expand(sp.expand_log(sp.simplify(v), force=True))


def nonzero_rows(total):
    total = sp.expand(total)
    return sorted([str(s) for s in operator_symbols([total]) if sp.simplify(total.coeff(s)) != 0])


def main():
    d7, m = load_inputs()
    log("W5 stage D7 part 7: the cutoff lambda cancels, with our own E_SE coefficients (C1's row 8 and the pure delta terms)")
    log("E_SE: ours (d7_sum.json; delta from d7_matching.json). E_L (YPP18) and E_exch (PYP20): C1's transcriptions.")
    log("Coordinate space, triplet states, d = 3; atomic units, alpha^7 m pulled out; C1's symbols stand for X(1) + X(2).")
    log("")

    log("Inputs")
    check("every block of d7_sum.json's E_SE^A and E_SE^B is mapped",
          set(d7["E_SE_A"]) == set(MAP_A) and set(d7["E_SE_B"]) == set(MAP_B))
    lam_coeffs = [sp.sympify(rec["lnlambda"]) for part in ("E_SE_A", "E_SE_B") for rec in d7[part].values()]
    check("our ln(lambda) coefficients are rational numbers (no ln(alpha), no ln 2, no symbol)",
          all(c.is_Rational for c in lam_coeffs))
    check("d7_sum.json and d7_matching.json passed their own checks", d7["all_checks_pass"] and m["all_checks_pass"])
    check("C1's imported E_exch: its ln(2 lambda) part equals the printed pairs of PYP20's total (C1's [12])",
          c1.exch_total_cutoff_pairing()[1] == 0)
    ok_rw, _ = c1.schroedinger_rewrite_PmPq()
    check("C1's Schroedinger rewrite holds at its exact points (used for no block of ours, only as C1's test)", ok_rw)
    log("")

    parts, total, ln2, ln2_total, ours, (d2, d1) = assemble(d7, m)

    log("[1] ln(lambda): coefficient of each operator in each part, and their sum")
    syms = operator_symbols(list(parts.values()))
    names = dict((s, n) for s, n in c1.NAMES)
    names[c1.dpure] = "pi Z delta(r1) (pure electron-nucleus delta)"
    cols = list(parts)
    log("    | operator | " + " | ".join(cols) + " | sum |")
    log("    |---|" + "---|" * (len(cols) + 1))
    table = []
    for s in syms:
        row = [fmt(parts[c].coeff(s)) for c in cols]
        tot = fmt(sum(row))
        table.append({"operator": names.get(s, str(s)), **{c: str(v) for c, v in zip(cols, row)}, "sum": str(tot)})
        log(f"    | {names.get(s, str(s))} | " + " | ".join(str(v) for v in row) + f" | {tot} |")
    leftover = sp.expand(total - sum(total.coeff(s) * s for s in operator_symbols([total])))
    log("")
    check("ln(lambda): every operator's coefficient sums to 0, the pure delta term included", nonzero_rows(total) == [])
    check("ln(lambda): nothing is left outside the operator list", leftover == 0)
    nondelta = sp.expand(total.subs(c1.dpure, 0))
    check("ln(lambda), pure delta dropped as in C1's row 8: 0", nondelta == 0)
    pure_parts = {c: fmt(parts[c].coeff(c1.dpure)) for c in cols}
    log("    pure delta row, by part (coefficient of pi Z delta(r1) + (1<->2)): "
        + "; ".join(f"{c}: {v}" for c, v in pure_parts.items()))
    log("")

    log("[2] ln^2(lambda): only pure delta terms carry it")
    for c, v in ln2.items():
        log(f"    {c}: {fmt(v.coeff(c1.dpure))} x pi Z delta(r1) + (1<->2)")
    check("ln^2(lambda): E_L's C_i terms and delta's ln^2(Lambda) term cancel", sp.simplify(ln2_total) == 0)
    log("")

    log("[3] ln(alpha) ln(lambda): from delta only (E_L and E_exch are in atomic units; our blocks' ln(lambda) "
        "coefficients carry no ln(alpha))")
    log(f"    delta's ln(lambda) coefficient, with ln(Lambda) = 2 ln(alpha) + ln(lambda): {d1}")
    check("ln(alpha) ln(lambda): delta's -4 ln(alpha) ln(Lambda) and its ln^2(Lambda) cancel", d1.coeff(LNALPHA) == 0)
    log("")

    log("[4] lambda -> 1")
    _, _, d0 = delta_lambda(m)
    recorded = sp.sympify(m["delta_after_the_papers_substitution_lnLambda_to_2_lnalpha (not derived)"],
                          locals={"lnalpha": LNALPHA})
    log(f"    delta at lambda = 1: {d0}")
    check("delta at lambda = 1 equals the value d7_matching.json recorded after the substitution ln(Lambda) -> ln(alpha^2)",
          sp.simplify(d0 - recorded) == 0)
    log("    So, given the cancellation above, the substitution is the choice lambda = 1, which the total does not feel.")
    log("")

    log("[5] negative controls")
    _, t_a, _, _, _, _ = assemble(d7, m, shift=("N1.F", R(1, 3)))
    check("our N1.F ln(lambda) coefficient + 1/3 leaves exactly one operator, Z r1.r/(r1^3 r^3)",
          nonzero_rows(t_a) == [str(c1.Zr1r)])
    _, _, _, ln2_b, _, (_, d1_b) = assemble(d7, m, ln2_coeff=2)
    check("delta's ln^2(Lambda) coefficient 1 -> 2 leaves the ln^2(lambda) row and the ln(alpha) ln(lambda) row",
          sp.simplify(ln2_b) != 0 and d1_b.coeff(LNALPHA) != 0)
    _, t_c, _, _, _, _ = assemble(d7, m, keep_identity_delta=False)
    check("the identity without its delta term leaves only the pure delta row", nonzero_rows(t_c) == [str(c1.dpure)])
    log(f"    (that row is then {fmt(sp.expand(t_c).coeff(c1.dpure))} x pi Z delta(r1) + (1<->2))")
    _, t_d, _, _, _, _ = assemble(d7, m, shift=("q^2", R(1, 15)))
    check("our q^2 ln(lambda) coefficient + 1/15 leaves exactly one operator, p delta^3(r) p",
          nonzero_rows(t_d) == [str(c1.pdp)])
    log("")

    allpass = all(c["pass"] for c in CHECKS)
    log(f"{sum(c['pass'] for c in CHECKS)} of {len(CHECKS)} checks pass")
    res = {
        "stage": "W5 D7 part 7: lambda cancellation with our own E_SE coefficients (C1 row 8, with the pure delta terms)",
        "inputs": {"E_SE": "d7_sum.json (ln(lambda) parts of E_SE^A, E_SE^B), d7_matching.json (delta)",
                   "E_L": "helium/checks/c1/c1_lambda.py: E_bethe_lambda_from_YPP18(), ln2_lambda_coefficient() (YPP18)",
                   "E_exch": "helium/checks/c1/c1_lambda.py: E_exch_lambda_PYP20() (PYP20)",
                   "transforms": "c1_lambda.py: to_coordinate(), apply_Z2r14_identity(keep_delta=True)"},
        "units": "atomic units, alpha^7 m pulled out; symbols as in c1_lambda.py (X(1) + X(2) for labelled operators)",
        "E_SE_lnlambda_ours_C1_basis": str(ours),
        "E_SE_lnlambda_ours_coordinate": str(c1.to_coordinate(ours)),
        "lnlambda_table": table,
        "lnlambda_pure_delta_by_part": {c: str(v) for c, v in pure_parts.items()},
        "ln2lambda_by_part": {c: str(fmt(v.coeff(c1.dpure))) for c, v in ln2.items()},
        "delta_lnlambda_coefficient": str(d1),
        "delta_ln2lambda_coefficient": str(d2),
        "delta_at_lambda_1": str(d0),
        "lnlambda_total": str(total),
        "ln2lambda_total": str(ln2_total),
        "not_checked": "power-law terms in lambda (E_L drops them; PYP21r and PYP20 print none)",
        "checks": CHECKS,
        "all_checks_pass": allpass,
    }
    (HERE / "d7_lambda.json").write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n")
    print("\n".join(OUT))
    return 0 if allpass else 1


if __name__ == "__main__":
    sys.exit(main())
