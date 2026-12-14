"""RV1 reviewer check: distant-electron (frozen-core) 1/n^2 test of the printed alpha^7 formulas.

Exploratory (DEVIATIONS.md D-004). No result or claim of another task is changed.

Idea.  Put one electron in the He+ 1s state (nuclear charge Z) and the other in a Rydberg state
(n, l) with n -> infinity.  To order 1/n^2 the wave function is the product state: the outer
electron sees the charge Z' = Z - 1, and every correction to the product state (penetration,
exchange, polarization of the core) is of order 1/n^3 or smaller.  In this limit every expectation
value Q_i of PYP21 Table 4 is known in closed form to order eps = 1/n^2.  A local
(delta-function-like) radiative correction on the core electron cannot depend on a constant
potential shift, so the 1/n^2 part of a correct radiative formula must vanish: this is a
consistency test of about a dozen printed coefficients of E_SE and of E_VP each, which uses no
number from the paper.  The same substitution in E_exch isolates its only long-range piece.

Source of the formulas: arXiv:2103.01037v2 (PYP21), LaTeX file main.tex of the e-print
(SHA-256 of the e-print in reviews/RV1/sources.sha256):
  E_exch  lines 245-256,  E_SE  lines 295-320,  E_VP  lines 389-396.
They are typed in below by the reviewer and compared, symbol by symbol, with the project's own
transcription (helium/checks/c0/formulas.py, imported read-only).

Frozen-core values to order eps (expectation values in the two-electron state, PYP21 convention:
each Q_i is the expectation value of the operator as printed, with electron label 1 fixed, in
the antisymmetrized state, i.e. the average over the two assignments of the labels):
  one-electron facts used (hydrogenic, exact):
    1s, charge Z:   <1/r> = Z, <1/r^2> = 2 Z^2, <p^2> = Z^2, 4 pi |psi(0)|^2 = 4 Z^3,
                    <p (1/r^2) p> = Z^2 <1/r^2> = 2 Z^4,  <p^2 (1/r)> = 2<(E + Z/r)/r> = 3 Z^3,
                    E = -Z^2/2,  Breit-Pauli energy <H^(4)> = -Z^4/8
    (n,l), charge Z': <1/r> = Z' eps, <p^2> = Z'^2 eps, E = -Z'^2 eps/2;
                    <1/r^k> (k >= 2), |psi(0)|^2, <H^(4)> are O(n^-3): dropped.
  The script computes these hydrogenic facts itself (function hydrogen_facts) instead of
  quoting them.

Assumptions, stated plainly (they are what "frozen core" means; they are not proved here):
  A1. Operators that need the two electrons close together, or a 1/r^k (k >= 2) moment or the
      density at the nucleus of the outer electron, have no 1/n^2 part: Q6T, Q9, Q10, Q14, Q17,
      Q18, Q24, Q25, Q51, Q54, Q55, Q58, Q59, Q60, Q61, Q62, Q63 -> 0 at this order, and Q57
      (regularized 1/r1^4) and Q22 keep only their core value.
  A2. The second-order sums (S_HR and the spin-dependent rows) have no 1/n^2 part: their
      operators act on the core electron or need the outer electron at short distance.
"""
import importlib.util
import pathlib
import sympy as sp
from sympy import Rational as R, pi, log, zeta

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]

Z, E0, E4, L, La = sp.symbols("Z E0 E4 L La")
names = ["Q1", "Q3", "Q4", "Q6T", "Q7", "Q9", "Q10", "Q11", "Q12", "Q13", "Q14", "Q15", "Q16",
         "Q17", "Q18", "Q21", "Q22", "Q24", "Q25", "Q28", "Q51", "Q52", "Q53", "Q54", "Q55",
         "Q57", "Q58", "Q59", "Q60", "Q61", "Q62", "Q63"]
Q = {n: sp.Symbol(n) for n in names}
Q1, Q3, Q4, Q6T, Q7, Q9, Q10, Q11, Q12, Q13, Q14, Q15, Q16, Q17, Q18, Q21, Q22, Q24, Q25, Q28, \
    Q51, Q52, Q53, Q54, Q55, Q57, Q58, Q59, Q60, Q61, Q62, Q63 = [Q[n] for n in names]
ln2 = log(2)

# ---- reviewer's transcription (PYP21 main.tex) -------------------------------------------------
# lines 245-256, first-order part of E_exch (L = ln(alpha^-2/2))
EXCH = (1 / pi) * (
    L * (-R(22, 45) * Z * Q3 - R(19, 90) * Q6T - R(4, 15) * Q10 + R(2, 15) * Z * Q18 - R(1, 15) * Z * Q62)
    + (-R(772, 675) + R(22, 45) * ln2) * Z * Q3
    + (R(7937, 2700) - R(9, 10) * ln2) * Q6T
    + (-R(617, 1800) - R(8, 15) * ln2) * Q10
    + (R(841, 1800) + R(2, 3) * ln2) * Z * Q18
    + R(31, 240) * Q25 + R(44, 45) * Z * Q52
    + R(8, 15) * Q54 - R(33, 10) * Q55
    - R(4, 15) * Z * Q58 - R(7, 10) * Q60 + R(7, 24) * Q61
    + (R(14, 225) + R(1, 15) * ln2) * Z * Q62 + R(2, 15) * Z * Q63)

# lines 295-320, first-order part of E_SE
SE = (1 / pi) * (
    -R(20, 9) * E0 * E4
    + (R(491, 1800) * E0 + R(3641, 3600) * Z**2 - R(1289, 360) * Z**2 * ln2 - R(5, 36) * pi**2 * Z**2
       + R(8, 3) * Z**2 * ln2**2 + R(5, 18) * Q7 + R(5, 4) * Z**2 * zeta(3)) * Z * Q1
    - R(1, 1800) * (491 + 509 * Z) * Z * Q3
    + R(509, 3600) * Z * Q4 - R(1039, 1350) * Q6T
    + R(10, 9) * E4 * Q7
    + (R(403, 90) - R(2, 3) * ln2) * Q10
    + R(10, 9) * E0 * Z**2 * Q11
    + R(20, 9) * E0 * Z**2 * Q12 - R(20, 9) * E0 * Z * Q13
    - R(20, 9) * Z**2 * Q14
    + R(20, 9) * Z**3 * Q15 - R(10, 9) * Z**2 * Q16 + R(10, 9) * Z * Q17
    - R(1271, 360) * Z * Q18
    + R(5, 9) * Z**2 * Q21 + R(5, 9) * Z**2 * Q22
    + R(10, 9) * Z * Q24 + R(1, 60) * Q25 - R(5, 9) * Z * Q28
    + R(779, 3600) * Z * Q51 + R(10, 9) * E0**2 * Z * Q53 - R(4, 3) * Q54
    + R(163, 120) * Z**2 * Q57
    + L * (-R(8, 3) * E0 * E4
           + (-R(1, 15) * E0 + R(53, 120) * Z**2 + R(5, 3) * Z**2 * ln2 + R(1, 3) * Q7) * Z * Q1
           + R(1, 15) * (1 - 11 * Z) * Z * Q3
           + R(11, 30) * Z * Q4 - R(49, 45) * Q6T
           + R(4, 3) * E4 * Q7 + 2 * Q10
           + R(4, 3) * E0 * Z**2 * Q11 + R(8, 3) * E0 * Z**2 * Q12 - R(8, 3) * E0 * Z * Q13
           - R(8, 3) * Z**2 * Q14
           + R(8, 3) * Z**3 * Q15 - R(4, 3) * Z**2 * Q16 + R(4, 3) * Z * Q17
           - R(8, 3) * Z * Q18 + R(2, 3) * Z**2 * Q21 + R(2, 3) * Z**2 * Q22 + R(4, 3) * Z * Q24
           - R(2, 3) * Z * Q28
           + R(11, 30) * Z * Q51 + R(4, 3) * E0**2 * Z * Q53 + Z**2 * Q57)
    - R(1, 2) * L**2 * Z**3 * Q1)

# lines 389-396, first-order part of E_VP (La = ln(alpha^-2))
VP = (1 / pi) * (
    R(8, 15) * E0 * E4
    + (-R(1, 105) * E0 + R(137, 1050) * Z**2 - pi**2 / 54 * Z**2 - R(1, 15) * Q7
       - R(1, 15) * Z**2 * La) * Z * Q1
    + R(1, 105) * (1 + 13 * Z) * Z * Q3 - R(13, 210) * Z * Q4
    + R(13, 63) * Q6T - R(4, 15) * E4 * Q7 - R(4, 15) * E0 * Z**2 * Q11 - R(8, 15) * E0 * Z**2 * Q12
    + R(8, 15) * E0 * Z * Q13 + R(8, 15) * Z**2 * Q14 - R(8, 15) * Z**3 * Q15 + R(4, 15) * Z**2 * Q16
    - R(4, 15) * Z * Q17 - R(2, 15) * Z**2 * Q21
    - R(2, 15) * Z**2 * Q22 - R(4, 15) * Z * Q24 + R(2, 15) * Z * Q28
    - R(13, 210) * Z * Q51 - R(4, 15) * E0**2 * Z * Q53 + R(1, 15) * Z**2 * Q57)


def compare_with_c0():
    """Reviewer's typing against the project's (C0) typing of the same printed formulas."""
    spec = importlib.util.spec_from_file_location("c0_formulas", REPO / "helium/checks/c0/formulas.py")
    c0 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(c0)
    ren = {getattr(c0, n): Q[n] for n in names}
    ren.update({c0.Z: Z, c0.E0: E0, c0.E4: E4, c0.L: L, c0.La: La})
    out = {}
    for label, mine, theirs in (("E_exch", EXCH, c0.EXCH_FIRST), ("E_SE", SE, c0.SE_FIRST),
                                ("E_VP", VP, c0.VP_FIRST)):
        out[label] = sp.simplify(sp.expand(mine - theirs.xreplace(ren))) == 0
    return out


def hydrogen_facts():
    """Hydrogenic facts used in the substitution, computed here (exact, SymPy integrals)."""
    r, z = sp.symbols("r z", positive=True)
    psi = sp.sqrt(z**3 / pi) * sp.exp(-z * r)          # 1s, charge z
    vol = lambda f: sp.integrate(sp.simplify(4 * pi * r**2 * f), (r, 0, sp.oo))
    facts = {
        "norm": vol(psi**2),
        "<1/r>": vol(psi**2 / r),
        "<1/r^2>": vol(psi**2 / r**2),
        "<p^2>": vol(sp.diff(psi, r)**2),
        "4pi|psi(0)|^2": sp.simplify(4 * pi * psi.subs(r, 0)**2),
        "<p (1/r^2) p>": vol(sp.diff(psi, r)**2 / r**2),
        # <p^2 (1/r)> with p^2 psi = 2 (E + z/r) psi, E = -z^2/2
        "<p^2 (1/r)>": vol(2 * (-z**2 / 2 + z / r) * psi**2 / r),
    }
    # Breit-Pauli energy of 1s: -<p^4>/8 + (pi z/2) |psi(0)|^2, with <p^4> = <(2(E + z/r))^2>
    p4 = vol((2 * (-z**2 / 2 + z / r))**2 * psi**2)
    facts["<H4> 1s"] = sp.simplify(-p4 / 8 + pi * z / 2 * psi.subs(r, 0)**2)
    return facts, z


def main():
    print("RV1 frozen-core (distant-electron) 1/n^2 test of PYP21's E_SE, E_VP and E_exch formulas")
    print("Source: arXiv:2103.01037v2, main.tex lines 245-256 (E_exch), 295-320 (E_SE), 389-396 (E_VP)\n")

    print("1. Reviewer's transcription equals the project's C0 transcription (helium/checks/c0/formulas.py):")
    for k, v in compare_with_c0().items():
        print(f"   {k}: {'identical' if v else 'DIFFERENT'}")

    facts, z = hydrogen_facts()
    print("\n2. Hydrogenic 1s facts (charge z), computed by SymPy integration:")
    for k, v in facts.items():
        print(f"   {k} = {sp.simplify(v)}")
    assert sp.simplify(facts["norm"] - 1) == 0
    assert sp.simplify(facts["<1/r>"] - z) == 0
    assert sp.simplify(facts["<1/r^2>"] - 2 * z**2) == 0
    assert sp.simplify(facts["<p^2>"] - z**2) == 0
    assert sp.simplify(facts["4pi|psi(0)|^2"] - 4 * z**3) == 0
    assert sp.simplify(facts["<p (1/r^2) p>"] - 2 * z**4) == 0
    assert sp.simplify(facts["<p^2 (1/r)>"] - 3 * z**3) == 0
    assert sp.simplify(facts["<H4> 1s"] + z**4 / 8) == 0

    eps, lam, C57 = sp.symbols("eps lam C57")
    g = sp.EulerGamma
    Zp = Z - 1
    half = R(1, 2)
    # frozen-core values to O(eps); label 1 = core (first term) or outer (second term), averaged
    fc = {
        Q1: half * (4 * Z**3),
        Q3: half * (4 * Z**3 * Zp * eps),
        Q4: half * (4 * Z**3 * Zp**2 * eps),
        Q7: Zp * eps,
        Q11: half * (2 * Z**2),
        Q12: Z * Zp * eps,
        Q13: half * (Z * Zp * eps),
        Q15: half * (2 * Z**2 * Zp * eps),
        Q16: half * (2 * Z**2 * Zp * eps),
        Q21: half * (2 * Z**2 * Zp**2 * eps),
        Q22: half * (2 * Z**4),
        Q28: half * (3 * Z**3 * Zp**2 * eps),
        Q53: half * (Z + Zp * eps),
        Q57: C57,                      # regularized core value, no eps part (assumption A1)
        Q52: half * (4 * Z**3 * Zp * eps * (lam + g)),   # lam = <ln r / r> / <1/r> of the outer electron
        E0: -Z**2 / 2 - Zp**2 * eps / 2,
        E4: -Z**4 / 8,
    }
    for name in ["Q6T", "Q9", "Q10", "Q14", "Q17", "Q18", "Q24", "Q25", "Q51", "Q54", "Q55", "Q58",
                 "Q59", "Q60", "Q61", "Q62", "Q63"]:
        fc[Q[name]] = 0

    def eps_coefficient(expr):
        e = sp.expand(expr.xreplace(fc))
        return sp.factor(sp.simplify(e.coeff(eps, 1)))

    print("\n3. Coefficient of eps = 1/n^2 after the frozen-core substitution (times pi):")
    se1 = sp.expand(pi * SE)
    res = {}
    for label, part in (("E_SE, ln^2 part", se1.coeff(L, 2)), ("E_SE, ln part", se1.coeff(L, 1)),
                        ("E_SE, non-log part", se1.coeff(L, 0))):
        res[label] = eps_coefficient(part)
        print(f"   {label:22s}: {res[label]}")
    vp1 = sp.expand(pi * VP)
    for label, part in (("E_VP, ln part", vp1.coeff(La, 1)), ("E_VP, non-log part", vp1.coeff(La, 0))):
        res[label] = eps_coefficient(part)
        print(f"   {label:22s}: {res[label]}")
    ex1 = sp.expand(pi * EXCH)
    for label, part in (("E_exch, ln part", ex1.coeff(L, 1)), ("E_exch, non-log part", ex1.coeff(L, 0))):
        res[label] = eps_coefficient(part)
        print(f"   {label:22s}: {res[label]}")

    ok = all(res[k] == 0 for k in res if not k.startswith("E_exch"))
    print(f"\n   E_SE and E_VP: all 1/n^2 coefficients vanish identically in Z: {ok}")

    # the E_exch remainder written in PYP20's form
    alpha = sp.Symbol("alpha", positive=True)
    total = sp.expand((res["E_exch, ln part"] * log(1 / (2 * alpha**2)) + res["E_exch, non-log part"]))
    target = R(88, 45) * Z**4 * Zp * (log(2 * alpha) + lam + g - R(193, 165))
    print("   E_exch: pi * (1/n^2 coefficient) - (88/45) Z^4 (Z-1) [ln(2 alpha) + lam + gamma - 193/165] =",
          sp.simplify(sp.expand_log(total - target, force=True)))

    # sensitivity: how many printed coefficients does the E_SE / E_VP test constrain?
    print("\n4. Sensitivity of the test: perturb one printed coefficient at a time by a factor (1 + t)")
    t = sp.Symbol("t")
    probes = [("SE ln: (1-11Z)/15 Z Q3", SE, R(1, 15) * (1 - 11 * Z) * Z * Q3 * L / pi),
              ("SE ln: 11/30 Z Q4", SE, R(11, 30) * Z * Q4 * L / pi),
              ("SE ln: 4/3 E0^2 Z Q53", SE, R(4, 3) * E0**2 * Z * Q53 * L / pi),
              ("SE ln: -2/3 Z Q28", SE, -R(2, 3) * Z * Q28 * L / pi),
              ("SE nonlog: -(491+509Z)/1800 Z Q3", SE, -R(1, 1800) * (491 + 509 * Z) * Z * Q3 / pi),
              ("SE nonlog: 509/3600 Z Q4", SE, R(509, 3600) * Z * Q4 / pi),
              ("VP: (1+13Z)/105 Z Q3", VP, R(1, 105) * (1 + 13 * Z) * Z * Q3 / pi),
              ("VP: -13/210 Z Q4", VP, -R(13, 210) * Z * Q4 / pi)]
    for label, formula, term in probes:
        shifted = sp.expand(pi * (formula + t * term))
        c = sp.factor(sp.simplify(sp.expand(shifted.xreplace(fc)).coeff(eps, 1).subs({L: 1, La: 1})))
        print(f"   {label:36s}: 1/n^2 coefficient becomes {c}")


if __name__ == "__main__":
    main()
