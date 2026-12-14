"""H2: bookkeeping for the 1/Z^1 coefficients of E^(7) and the first exact pieces (exploratory, D-003).

Source: YPP23 = Yerokhin, Patkos & Pachucki, Phys. Rev. A 107, 012810 (2023), arXiv:2211.17062v1,
file helike_ma7_4.tex (SHA-256 961cd108...70b4; e-print 7c735565...2df8, the file R2c and H1 read).
YPP23 writes E^(7) = E^(7,2) ln^2[(Z alpha)^-2] + E^(7,1) ln[(Z alpha)^-2] + E^(7,0) (eq:1, line 204),
gives E^(7,2) (line 209), E^(7,1) (eq:3, lines 213-232) and E^(7,0) (eq:4, lines 236-289), and expands
E^(7,i) = Z^6 (c0 + c1/Z + c2/Z^2 + ...) (eq:18, line 506). Its Table 2 (tab:ma7) prints c0, c1, c2;
c1 and c2 come from a fit to Z = 2...12 (lines 515-520), so a direct computation is an independent check.

What this script does (all exact, SymPy):
  1. Hand transcription of eq:3, checked (a) against a mechanical reading of the same LaTeX lines with
     C0's converter (helium/checks/c0/check_formula_transcription.py), when the source is given, and
     (b) term by term against the ln(alpha^-2/2) coefficients of PYP21's E_exch, E_SE and E_VP
     (C0's checked transcription, helium/checks/c0/formulas.py), for every term those papers share.
  2. Power counting: every term of eq:3 by its scaling Z^p at leading order. p = 6 terms feed c0 and
     need first-order 1/Z corrections for c1; p = 5 terms feed c1 at leading order; p <= 4 feed c2+.
  3. Exact pieces available after run 1: c0^(7,2) (check against Table 2), the two-loop part of c1^(7,0)
     (check against YPP23's formula, line 537), the leading-order values of the p = 5 terms of eq:3 that
     need only multiplicative operators and Q6T, and the Z^5 coefficient of ln(alpha^-2/2) in PYP21's
     E_exch (the "two-photon" candidate for H1's c71,N, with the caveats in NOTES.md).

Run from the repository root (about 2 minutes):
    python helium/derivation/c1-coefficient/c1_parts.py [--source /path/to/helike_ma7_4.tex]
Output committed as c1_parts_output.txt (run without --source gives the same output except the
mechanical-reading line).
"""

import argparse
import hashlib
import pathlib
import sys

import sympy as sp
from sympy import Rational as R, pi, log

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import hydrogenic_lo as h  # noqa: E402
import formulas as fm  # noqa: E402
import check_formula_transcription as cft  # noqa: E402

YPP23_TEX_SHA256 = "961cd1082f1ecd49824807a1f94d658a5f898d98b93f052644aa236963f470b4"

Z, E0, E4, L, La = fm.Z, fm.E0, fm.E4, fm.L, fm.La
S_HR = fm.S_HR
Qt57 = sp.Symbol("Qt57")  # \widetilde{Q}_{57}, YPP23 line 304
q = {name: sp.Symbol(name) for name in fm.Q_NAMES}
Q1, Q3, Q4, Q6T, Q7, Q10 = (q[n] for n in ("Q1", "Q3", "Q4", "Q6T", "Q7", "Q10"))
Q11, Q12, Q13, Q14, Q15, Q16, Q17, Q18 = (q[n] for n in ("Q11", "Q12", "Q13", "Q14", "Q15", "Q16", "Q17", "Q18"))
Q21, Q22, Q24, Q28, Q51, Q53, Q62 = (q[n] for n in ("Q21", "Q22", "Q24", "Q28", "Q51", "Q53", "Q62"))

# ---------------------------------------------------------------------------------------------
# YPP23 line 209 and eq:3 (lines 213-232), hand transcription, term by term in printed order.
E72 = -Z**3 * Q1 / (2 * pi)
E71 = (1 / (3 * pi)) * (
    -8 * E0 * E4
    - Z / 5 * (R(19, 3) + 11 * Z) * Q3
    + R(11, 10) * Z * Q4
    - R(39, 10) * Q6T
    + 4 * E4 * Q7
    + Z * (-E0 / 5 + R(9, 8) * Z**2 + 8 * Z**2 * log(2) + Q7) * Q1
    + R(26, 5) * Q10 + 4 * E0 * Z**2 * Q11 + 8 * E0 * Z**2 * Q12 - 8 * E0 * Z * Q13
    - 8 * Z**2 * Q14
    + 8 * Z**3 * Q15 - 4 * Z**2 * Q16 + 4 * Z * Q17 - R(38, 5) * Z * Q18
    + 2 * Z**2 * Q21 + 2 * Z**2 * Q22 + 4 * Z * Q24 - 2 * Z * Q28
    + R(11, 10) * Z * Q51 + 4 * E0**2 * Z * Q53 - Z / 5 * Q62 + 3 * Z**2 * Qt57
    + 2 * S_HR
)

# Scaling dimension k of each expectation value at leading order: <Q>(Z) = Z^k <Q>_0 + O(Z^(k-1)).
# Lengths scale as 1/Z, momenta as Z; delta^3 as Z^3; ln r terms are excluded (Qt57 is ln-free).
# S_HR = <H_R' (E0-H0)'^-1 H_R>: H_R' ~ Z * Z^3, H_R ~ Z^4, resolvent ~ Z^-2 -> Z^6.
DIM = {E0: 2, E4: 4, Q1: 3, Q3: 4, Q4: 5, Q6T: 5, Q7: 1, Q10: 4, Q11: 2, Q12: 2, Q13: 2, Q14: 3,
       Q15: 3, Q16: 3, Q17: 3, Q18: 4, Q21: 4, Q22: 4, Q24: 4, Q28: 5, Q51: 5, Q53: 1, Q62: 4,
       Qt57: 4, S_HR: 6}
SYMS = list(DIM)


def terms_by_power(expr):
    """Split expr (polynomial in Z and the DIM symbols) into {power: [(monomial, coefficient)]}."""
    poly = sp.Poly(sp.expand(expr), Z, *SYMS)
    out = {}
    for monom, coef in poly.terms():
        p = monom[0] + sum(e * DIM[s] for e, s in zip(monom[1:], SYMS))
        mono = sp.Mul(*[g**e for g, e in zip([Z] + SYMS, monom)])
        out.setdefault(p, []).append((mono, sp.nsimplify(coef) if coef.is_Float else coef))
    return out


def mechanical_reading(path):
    """C0's LaTeX converter on YPP23 lines 213-232, with three YPP23-specific pre-substitutions."""
    data = pathlib.Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest() != YPP23_TEX_SHA256:
        raise SystemExit("helike_ma7_4.tex: SHA-256 mismatch")
    tex = "\n".join(data.decode("utf-8").splitlines()[212:232])
    tex = tex.replace(r"\widetilde{Q}_{57}", " Qt57 ").replace("E_4", " E4 ")
    tex = tex.replace(r"\begin{align}", "").replace(r"\end{align}", "")
    py = cft.to_python(cft.strip_lhs(tex))
    loc = dict(cft.LOCALS)
    loc["Qt57"] = Qt57
    return sp.sympify(py, locals=loc)


def pyp21_log_coefficients():
    """Coefficient of ln(alpha^-2/2) (L) in PYP21's E_exch + E_SE (first order and sec), plus the
    ln(alpha^-2) (La) coefficient of E_VP: the PYP21 counterpart of YPP23's E^(7,1) for every term
    that E_L and the L^2 -> ln^2(Z alpha) conversion do not touch."""
    tot = sp.expand(fm.EXCH_FIRST + fm.SE_FIRST + fm.SE_SEC.subs(fm.S_SPIN, 0) + fm.VP_FIRST)
    lin = tot.coeff(L, 1) + tot.coeff(La, 1)
    return sp.expand(lin)


def leading_values():
    """Exact leading-order values (Z = 1) from hydrogenic_lo."""
    vals = {}
    for st in ("S", "P"):
        v = {}
        for name in ("Q7", "Q11", "Q12", "Q13", "Q14", "Q15", "Q16", "Q18", "Q53", "Q62"):
            op, _ = h.MULTIPLICATIVE[name]
            v[q[name]] = h.expect(st, op)
        v[Q1] = h.expect_delta_r1(st, 1)
        v[Q3] = h.expect_delta_r1(st, 1 / h.r2)
        v[Q6T] = h.q6t(st)
        v[E0] = R(-5, 8)
        # one-electron Dirac alpha^4 energies: 1s -1/8; 2s -5/128; 2p J-centroid -7/384 (spin-orbit
        # averages to zero over the triplet J centroid): -p^4/8 + (pi Z/2) delta^3(r)
        v[E4] = R(-1, 8) + (R(-5, 128) if st == "S" else R(-7, 384))
        vals[st] = v
    return vals


def main(source=None):
    print("H2 run 1: bookkeeping for c1 of E^(7) (YPP23 eq:3) and first exact pieces. Exploratory (D-003).")
    print()
    # 1a. mechanical reading
    if source:
        diff = sp.simplify(sp.expand(mechanical_reading(source) - E71))
        print(f"1a. eq:3, hand transcription minus mechanical reading of lines 213-232: {diff}")
    else:
        print("1a. eq:3 mechanical reading: skipped (no --source given)")
    # 1b. cross-paper check
    ypp = sp.expand(E71 * pi)
    pyp = sp.expand(pyp21_log_coefficients() * pi)
    print("1b. eq:3 against PYP21's log coefficients (E_exch + E_SE + E_VP), times pi, term by term:")
    poly_y = sp.Poly(ypp, Z, *SYMS)
    poly_p = sp.Poly(pyp.subs(fm.Q["Q57"], Qt57), Z, *SYMS)
    terms_y = dict(poly_y.terms())
    terms_p = dict(poly_p.terms())
    same, differ = 0, []
    for monom in sorted(set(terms_y) | set(terms_p)):
        cy = sp.nsimplify(terms_y.get(monom, 0))
        cp = sp.nsimplify(terms_p.get(monom, 0))
        mono = sp.Mul(*[g**e for g, e in zip([Z] + SYMS, monom)])
        if sp.simplify(cy - cp) == 0:
            same += 1
        else:
            differ.append((mono, cy, cp))
    print(f"    {same} monomials have the same coefficient in both papers.")
    for mono, cy, cp in differ:
        print(f"    differs: {sp.sstr(mono):18s} YPP23 {sp.sstr(cy):22s} PYP21 {sp.sstr(cp)}")
    # the cross term of -(1/2) L^2 Z^3 Q1 / pi (PYP21 line 326) with L = ln[(Z alpha)^-2] + ln Z^2 - ln 2:
    # it adds +ln 2 * Z^3 Q1 / pi to the ln[(Z alpha)^-2] coefficient (the ln Z^2 part combines with E_L)
    cross = sp.expand(-R(1, 2) * (sp.Symbol("ell") - log(2))**2).coeff(sp.Symbol("ell"), 1)
    rest = [(m, cy, cp) for m, cy, cp in differ
            if sp.simplify(cy - cp - (cross if m == Z**3 * Q1 else 0)) != 0]
    print(f"    The Z^3 Q1 difference minus the L^2 cross term ({sp.sstr(cross)}) is zero: "
          f"{all(sp.simplify(cy - cp - cross) == 0 for m, cy, cp in differ if m == Z**3 * Q1)}; "
          f"other differences: {len(rest)}")
    print()

    # 2. power counting
    groups = terms_by_power(E71 * 3 * pi)
    print("2. Power counting of 3 pi E^(7,1) (YPP23 eq:3): terms by leading scaling Z^p")
    for p in sorted(groups, reverse=True):
        role = {6: "feeds c0; c1 needs the first-order 1/Z correction of each factor",
                5: "feeds c1 at leading order (hydrogenic values)",
                4: "feeds c2 (not needed for c1)"}.get(p, "feeds c3 or beyond")
        print(f"   p = {p}: {role}")
        for mono, coef in groups[p]:
            print(f"      {sp.sstr(coef):>22s} * {sp.sstr(mono)}")
    print()

    vals = leading_values()
    # 3a. c0^(7,2) and the two-loop c1
    print("3a. Exact checks of conventions against YPP23")
    for st, printed_c0, label in (("S", "-0.358099", "2^3S"), ("P", "-0.318310", "2^3P")):
        c0_72 = -vals[st][Q1] / (2 * pi)
        print(f"    {label}: c0^(7,2) = -Q1_0/(2 pi) = {sp.sstr(sp.nsimplify(c0_72))} = {sp.N(c0_72, 12)}"
              f"   (Table 2 prints {printed_c0})")
        b50 = sp.Symbol("B50")
        two_loop_ours = sp.nsimplify(vals[st][Q1] / (2 * pi**2)) * b50
        two_loop_ypp = b50 / pi**2 * (1 + (R(1, 8) if st == "S" else 0))
        print(f"          Z^5 part of E_rad2 = Z^2 B50 Q1/(2 pi^2): {sp.sstr(two_loop_ours)};"
              f" YPP23 line 537: {sp.sstr(two_loop_ypp)}; equal: {sp.simplify(two_loop_ours - two_loop_ypp) == 0}")
    print()

    # 3b. leading-order values of the p = 5 terms of eq:3 that are available
    print("3b. p = 5 terms of E^(7,1): leading-order values (Z = 1 scaled), exact; '?' = not computed yet")
    p5 = groups[5]
    for st, label in (("S", "2^3S"), ("P", "2^3P")):
        print(f"    {label}:")
        known = 0
        missing = []
        for mono, coef in p5:
            free = [s for s in mono.free_symbols if s != Z]
            if all(s in vals[st] for s in free):
                val = sp.nsimplify(coef / (3 * pi)) * mono.subs(Z, 1).subs(vals[st])
                known += val
                print(f"      {sp.sstr(coef):>10s}/(3 pi) * {sp.sstr(mono):14s} = {sp.N(val, 15)}")
            else:
                missing.append(sp.sstr(mono))
                print(f"      {sp.sstr(coef):>10s}/(3 pi) * {sp.sstr(mono):14s} = ?")
        print(f"      sum of the computed p = 5 terms: {sp.N(known, 15)}  (incomplete: missing {', '.join(missing)})")
    print("    c1^(7,1) also needs the first-order 1/Z corrections of every p = 6 term (not computed yet).")
    print("    Published total for comparison only when complete: c1^(7,1) = -0.48289(4) (2^3S),")
    print("    -0.36803(5) (2^3P_0), -0.25568(5) (2^3P_2) (Table 2; the J dependence is not in eq:3).")
    print()

    # 3c. E_exch's Z^5 coefficient of ln(alpha^-2/2) (PYP21 lines 245-248)
    print("3c. PYP21 E_exch: Z^5 coefficient of ln(alpha^-2/2) = (1/pi)[-(22/45) q3 - (19/90) q6T + (2/15) q18 - (1/15) q62]")
    lcoef = sp.expand(fm.EXCH_FIRST).coeff(L, 1)
    lgroups = terms_by_power(lcoef)
    for st, label, h1 in (("S", "2^3S", "-0.10 +- 0.06"), ("P", "2^3P", "+0.15 +- 0.05 (2^3P_0), +0.14 +- 0.09 (2^3P_2)")):
        val = sum(coef * mono.subs(Z, 1).subs(vals[st]) for mono, coef in lgroups[5])
        exact = sp.expand(sp.expand_log(sp.expand(val), force=True))
        print(f"    {label}: {sp.sstr(exact)}")
        print(f"          = {sp.N(val, 15)}   (H1 joint-fit estimate of c71,N: {h1}; see NOTES.md for why"
              f" the two need not be the same quantity)")
    print(f"    Its Z^4 term (-(4/15) Q10/pi) feeds c2 only. Leading-order inputs used: q3, q6T, q18, q62 above.")
    print()

    # 3d. Do E_exch's own logarithms combine into ln[(Z alpha)^-2]?
    # YPP23 lines 298-307: Q52 = Qt52 - ln Z Q3, Q54 = Qt54 - ln Z Q10, Q55 = Qt55 - (1/3) ln Z Q6T,
    # Q58 = Qt58 - ln Z Q18, Q60 = Qt60 - ln Z Q6T, Q63 = Qt63 - ln Z Q62  [(1/2) ln Z^-2 = -ln Z].
    lnZ = sp.Symbol("lnZ")
    conv = {q["Q52"]: -lnZ * Q3, q["Q54"]: -lnZ * Q10, q["Q55"]: -lnZ * Q6T / 3,
            q["Q58"]: -lnZ * Q18, q["Q60"]: -lnZ * Q6T, q["Q63"]: -lnZ * Q62}
    print("3d. Logarithms inside PYP21's E_exch (first order), per operator: coefficient a of ln(alpha^-2)")
    print("    [from L = ln(alpha^-2) - ln 2] and coefficient b of ln Z [from the Q -> Qt split, YPP23 lines")
    print("    298-307]. A ln[(Z alpha)^-2] structure needs b = -2a; b = +2a means ln(alpha^-2 Z^2).")
    ex = sp.expand(fm.EXCH_FIRST * pi)
    a_part = sp.expand(ex.coeff(L, 1))
    b_part = sp.expand(sum(ex.coeff(k, 1) * v for k, v in conv.items()).coeff(lnZ, 1))
    for op_ in (Q3, Q6T, Q10, Q18, Q62):
        a_ = sp.expand(a_part).coeff(op_, 1).subs(Z, 1)
        b_ = sp.expand(b_part).coeff(op_, 1).subs(Z, 1)
        kind = "ln[(Z alpha)^-2]" if sp.simplify(b_ + 2 * a_) == 0 else (
            "ln(alpha^-2 Z^2)" if sp.simplify(b_ - 2 * a_) == 0 else "neither")
        print(f"    {sp.sstr(op_):4s}: a = {sp.sstr(a_):7s} b = {sp.sstr(b_):6s} -> {kind}")
    # b ln Z + a ln(alpha^-2) = a ln[(Z alpha)^-2] + (b + 2a) ln Z: the leftover (b + 2a) ln Z, summed at Z^5
    rem = sp.expand(b_part + 2 * a_part)
    print("    Leftover ln Z coefficient, sum over the Z^5 terms (ZQ3, Q6T, ZQ18, ZQ62) at leading order, exact:")
    for st, label in (("S", "2^3S"), ("P", "2^3P")):
        tot = 0
        for op_ in (Q3, Q6T, Q18, Q62):
            c_ = rem.coeff(op_, 1)
            assert sp.degree(c_, Z) + DIM[op_] == 5
            tot += c_.subs(Z, 1) * vals[st][op_]
        tot = sp.expand(tot / pi)
        print(f"    {label}: sum of (b + 2a) q / pi = {sp.N(tot, 12)}  (not zero, so no cancellation in the sum)")
    print("    So E_exch alone is not a ln(Z alpha)-consistent subset: the compensating ln Z terms come from")
    print("    other parts of E^(7) (YPP23 states that the total factorizes, line 196-199). See NOTES.md 5.")
    print()
    print("Leading-order inputs (exact):")
    for st, label in (("S", "2^3S"), ("P", "2^3P")):
        for s_, v_ in vals[st].items():
            print(f"    {label} {sp.sstr(s_):5s} {sp.sstr(v_)}  =  {sp.N(v_, 18)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", default=None, help="path to helike_ma7_4.tex (YPP23 arXiv:2211.17062v1)")
    main(ap.parse_args().source)
