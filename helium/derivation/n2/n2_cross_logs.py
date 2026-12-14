"""N2, run 2: the large-k constant D of the cross terms of E_L, and the test it must pass.

Exploratory (DEVIATIONS.md D-007). Task N2 in helium/TASKS.md. Exact computer algebra (SymPy). No number from
here is compared with a published value except through the identities stated below.

Question (NOTES.md section 3, step 1). The N group of the all-order data is E_exch + E_L,cross. E_L,cross must
cancel the ln Z terms that E_exch leaves (n2_groups.py section 2). Which terms of E_L are "cross"?

1. Convention. PYP21 (arXiv:2103.01037v2, hea7lamb_v2.tex lines 221-223) defines E_exch by excluding "all diagrams
   with photons emitted and absorbed by the same electron". The matching split of E_L labels each term by the
   electrons at which the soft photon is emitted and absorbed: P = sum_b p_b at one vertex and the current of
   electron a at the other, where electron a's current is i[H, r_a] (RBL22 eq:10, YPP18 eq:deltaj):
       delta j_a = -(1/2) p_a p_a^2 - (1/2) O_ab p_b ,   O^ij = delta^ij/r + r^i r^j/r^3,  r = r_a - r_b.
   A term is cross when a != b. Under this "vertex label" the two-body current paired with p_b,
   -(1/2) <O_ab p_b G p_b>, is cross although both momenta act on electron b. The alternative ("momentum label")
   would count it as direct. Section 4 gives a test that tells the two apart.

2. Derivation (this script, exact). For each pair (a, b), the 1/k coefficient of k P(k) is
   <A (H - E) B> = (1/2) <[A, [H, B]]> for Hermitian, time-even-paired A, B (real psi). With RBL22's
   normalisation P_L2 = 2 <delta j G P>, the cross part of D_2 is
       D_2,cross = sum_{a != b} <[delta j_a^i, [V, p_b^i]]>.
   - one-body current: [p_a p_a^2, [V, p_b]] involves only the e-e part of V (the nuclear part of V at b commutes
     with p_a); no Z.
   - two-body current: [O_ab^ij p_b^j, [V, p_b^i]] = O^ij d_b^i d_b^j V (checked on a generic V and test function).
     With d^i d^j (1/r) = (3 r^i r^j - delta^ij r^2)/r^5 - (4 pi/3) delta^ij delta^3(r) (the contact term is checked
     by a Gaussian test integral) the nuclear part gives -Z Q62 - (4/3) Z Q3 after summing (a, b) = (1, 2), (2, 1),
     and the e-e part gives -2 Q10 plus (8 pi/3) <delta^3(r)/r> per pair, which is 0 for a triplet.
   - E_L1's cross part: <[p_1, [H_Breit, p_2]]> + 2 <H_Breit G' [p_1, [V, p_2]]>; the second term is
     8 pi <H_Breit G' delta^3(r12)> = 0 for a triplet, and the first has no Z (every Z-dependent part of H_Breit is a
     function of r_a alone, which commutes with p_b).
   So among E_L1 and E_L2 the only Z-dependent cross constant in raw commutator form is the two-body current's
   (eigenstate identities can still turn e-e operators into Z-dependent ones, e.g. YPP18's identity for
   p (delta/r^3 - 3 r r/r^5) p gives a Z Q18-type term): -Z Q62 - (4/3) Z Q3. This is
   twice YPP18's D_2b^L (arXiv:1808.00806v3, bethe_rel_v4.tex lines 808-812, transcribed below): all of D_2b^L is
   cross under the vertex label. Its partner with p_a, -(1/2) <O_ab p_b G p_a>, gives +2 Q10 and no Z, which is why
   the total D_2b^L of YPP18 (with P = p_1 + p_2) has no Q10.

3. The relation D_cross = 3 pi c_L(E_exch). For a soft photon passing from one electron to the other, the
   dipole approximation fails at k ~ 1/(alpha r_ab), not at k ~ m. So the ln-lambda term (2/(3 pi)) D_cross ln k of
   E_L,cross is cut off at 1/(alpha r), and E_exch carries (2/(3 pi)) D_cross ln(1/(alpha r)) = (D_cross/(3 pi)) L
   + (terms with ln r), L = ln(alpha^-2/2) up to a constant. *Judgment*: then D_cross = 3 pi c_L(E_exch) operator by
   operator, and E_exch's implicit ln Z (in Q52, Q54, Q58, Q63) must be 2 c_L ln Z, so that E_exch's leftover
   4 c_L ln Z is cancelled by E_L,cross's -(4/(3 pi)) D_cross ln Z (RBL22's beta_L conversion). The script checks the
   second statement exactly: it holds for Z Q3, Q10, Z Q18 and Z Q62, and fails for Q6T (a contact term at r12 = 0,
   whose logarithm comes from photon energies ~ m; not used here).

4. The test. D_cross for Z Q3, Z Q62, Z Q18 is the two-body current's part (section 2) plus E_L3's cross part.
   So E_L3's cross constant must be
       vertex label:   D_3,cross = -(2/15) Z Q3 + (4/5) Z Q62 + (2/5) Z Q18 + (Q6T, Q10 terms)
       momentum label: D_3,cross = -(22/15) Z Q3 - (1/5) Z Q62 + (2/5) Z Q18 + (...)
   The Z Q3 coefficient (-2/15 against -22/15) decides between the labels. Assumption: after reduction to PYP21's
   operator basis, E_L1's and the one-body current's cross parts add no Z Q3, Z Q62 or Z Q18; only the Z Q3 row is
   firm (PYP20's split, RV1 claim P-037: the H1 + E_L3 chain carries 8/45 of 88/45, i.e. the vertex label). Under the vertex label the two-body current
   carries 20/22 = 10/11 of the three-body logarithm; this is RV1's "80/88" (claim P-037), now derived.

Run: python helium/derivation/n2/n2_cross_logs.py   (about 1 minute)
"""

import pathlib
import sys

import sympy as sp
from sympy import Rational as R, pi

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "c1-coefficient"))
import n2_groups as ng  # noqa: E402  (E_exch in YPP23 variables, lnZ bookkeeping)
import c1_parts as cp  # noqa: E402  (leading-order values, H2)

S = ng.S
Zs = ng.Z
x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
R1 = sp.Matrix([x1, y1, z1])
R2 = sp.Matrix([x2, y2, z2])
RV = R1 - R2
VARS1 = (x1, y1, z1)
VARS2 = (x2, y2, z2)


def norm(v):
    return sp.sqrt(v.dot(v))


r, r1, r2 = norm(RV), norm(R1), norm(R2)


def O(i, j):
    """Breit tensor O^ij = delta^ij/r + r^i r^j/r^3, r = r1 - r2."""
    return sp.KroneckerDelta(i, j) / r + RV[i] * RV[j] / r**3


def regular_hessian(f, vars_):
    """d^i d^j f for r != 0 (no contact term)."""
    return sp.Matrix(3, 3, lambda i, j: sp.diff(f, vars_[i], vars_[j]))


def check_commutator():
    """[O^ij p_2^j, [V, p_2^i]] f = O^ij (d_2^i d_2^j V) f for generic V and f (p = -i grad); d^i O^ij = 0."""
    V = sp.Function("V")(x1, y1, z1, x2, y2, z2)
    f = sp.Function("f")(x1, y1, z1, x2, y2, z2)

    def p2(k, g):
        return -sp.I * sp.diff(g, VARS2[k])

    total = 0
    for i in range(3):
        comm_V = lambda g, i=i: V * p2(i, g) - p2(i, V * g)  # [V, p_2^i] g
        for j in range(3):
            A = lambda g, i=i, j=j: O(i, j) * p2(j, g)  # O^ij p_2^j g
            total += A(comm_V(f)) - comm_V(A(f))
    target = sum(O(i, j) * sp.diff(V, VARS2[i], VARS2[j]) for i in range(3) for j in range(3)) * f
    ok1 = sp.simplify(sp.expand(total - target)) == 0
    div = [sp.simplify(sum(sp.diff(O(i, j), VARS1[i]) for i in range(3))) for j in range(3)]
    ok2 = all(d == 0 for d in div)
    return ok1, ok2


def check_contact_term():
    """int d^3r [d_z^2 (1/r)] g = int (1/r) d_z^2 g for g = exp(-r^2); the regular part integrates to 0 over angles,
    so the integral is the contact term -(4 pi/3) g(0)."""
    x, y, z = sp.symbols("x y z", real=True)
    rho, th = sp.symbols("rho theta", positive=True)
    g = sp.exp(-(x**2 + y**2 + z**2))
    integrand = sp.diff(g, z, 2)  # (1/r) d_z^2 g after integration by parts twice
    sph = integrand.subs({x: rho * sp.sin(th), y: 0, z: rho * sp.cos(th)})  # azimuth-independent
    val = sp.integrate(sp.integrate(sph / rho * rho**2 * sp.sin(th), (th, 0, pi)) * 2 * pi, (rho, 0, sp.oo))
    reg = sp.integrate((3 * sp.cos(th) ** 2 - 1) * sp.sin(th), (th, 0, pi))  # angular part of the regular term
    return sp.simplify(val), sp.simplify(reg)


def two_body_current_cross():
    """Contraction -(1/2) O^ij d_2^i d_2^j V for V = -Z/r2 (nuclear) and V = 1/r (e-e), pair (a, b) = (1, 2)."""
    Zc = sp.Symbol("Z", positive=True)
    H_nuc = regular_hessian(-Zc / r2, VARS2)
    H_ee = regular_hessian(1 / r, VARS2)
    nuc_reg = sp.simplify(-R(1, 2) * sum(O(i, j) * H_nuc[i, j] for i in range(3) for j in range(3)))
    ee_reg = sp.simplify(-R(1, 2) * sum(O(i, j) * H_ee[i, j] for i in range(3) for j in range(3)))
    trace_O = sp.simplify(sum(O(i, i) for i in range(3)))
    # Q62 operator for electron 2: r^i r^j (delta^ij r2^2 - 3 r2^i r2^j)/(r2^5 r^3)
    q62_op2 = (RV.dot(RV) * R2.dot(R2) - 3 * RV.dot(R2) ** 2) / (r2**5 * r**3)
    nuc_vs_q62 = sp.simplify(nuc_reg - (-Zc / 2) * q62_op2)
    return nuc_reg, ee_reg, trace_O, nuc_vs_q62


def exch_log_pattern():
    """c_L of E_exch, its lnZ leftover (n2_groups.py), the implicit part (leftover - 2 c_L) and, per operator,
    (c_L, implicit) for Z Q3, Q10, Z Q18, Z Q62 and Q6T."""
    Q3, Q6T, Q10, Q18, Q62 = (S[n] for n in ("Q3", "Q6T", "Q10", "Q18", "Q62"))
    ex = ng.GROUPS["exch"]
    cL = sp.expand(sp.expand(ng.fm.EXCH_FIRST).coeff(ng.fm.L, 1))  # c_L in PYP21 symbols
    cL = sp.expand(cL.subs({ng.fm.Q[n]: S[n] for n in ("Q3", "Q6T", "Q10", "Q18", "Q62")}))
    left = ng.collect_lnz(ex).get(1, 0)
    hidden = sp.expand(left - 2 * cL)
    ratio = {}
    for key, sym, zf in (("Q3*Z", Q3, True), ("Q10", Q10, False), ("Q18*Z", Q18, True), ("Q62*Z", Q62, True),
                         ("Q6T", Q6T, False)):
        c_l = sp.expand(cL).coeff(sym, 1)
        c_h = sp.expand(hidden).coeff(sym, 1)
        if zf:
            c_l, c_h = c_l.coeff(Zs, 1), c_h.coeff(Zs, 1)
        ratio[key] = (c_l, c_h)
    return cL, left, hidden, ratio


def main():
    out = []
    w = out.append
    w("N2 run 2: the large-k constant of E_L's cross terms. Exploratory (D-007). Exact (SymPy).")
    w("")
    ok1, ok2 = check_commutator()
    w("1. Operator algebra (generic V, test function f; p = -i grad):")
    w(f"   [O^ij p_2^j, [V, p_2^i]] = O^ij d_2^i d_2^j V : {ok1}")
    w(f"   d^i O^ij = 0 (so O^ij p_b^j is Hermitian and the delta j_a ... p_b terms are real and symmetric): {ok2}")
    assert ok1 and ok2
    val, reg = check_contact_term()
    w(f"   contact term: int [d_z^2 (1/r)] exp(-r^2) d^3r = {val} (expected -4 pi/3); angular integral of the")
    w(f"   regular part (3 cos^2 - 1) = {reg}. So d^i d^j (1/r) = (3 r^i r^j - delta^ij r^2)/r^5 - (4 pi/3) delta^ij delta^3(r).")
    assert sp.simplify(val + 4 * pi / 3) == 0 and reg == 0
    nuc_reg, ee_reg, trace_O, diff62 = two_body_current_cross()
    w("")
    w("2. Two-body current, cross pair (a, b) = (1, 2): -(1/2) O^ij d_2^i d_2^j V")
    w(f"   nuclear V = -Z/r2, regular part + (Z/2) Q62op(2) = {diff62}  (so regular part = -(Z/2) Q62op(2))")
    w(f"   trace O^ii = {trace_O}; contact part -(1/2)(-Z)(-(4 pi/3)) O^ii delta^3(r2) = -(2/3) Z [4 pi delta^3(r2)/r1]")
    w(f"   e-e V = 1/r, regular part + 1/r^4 = {sp.simplify(ee_reg + 1 / r**4)}; contact part (8 pi/3) delta^3(r)/r: 0 for a triplet")
    assert diff62 == 0 and sp.simplify(trace_O - 4 / r) == 0 and sp.simplify(ee_reg + 1 / r**4) == 0
    Q3, Q6T, Q10, Q18, Q62 = (S[n] for n in ("Q3", "Q6T", "Q10", "Q18", "Q62"))
    # sum over (1,2) and (2,1); by exchange symmetry each operator for electron 2 has the same mean as for electron 1
    D2b_cross = sp.expand(2 * (-(Zs / 2) * Q62 - R(2, 3) * Zs * Q3 - 1 / sp.Integer(1) * Q10))
    w(f"   D_2b,cross (RBL22 normalisation, both pairs) = {D2b_cross}")
    # YPP18 D_2b^L, bethe_rel_v4.tex lines 808-812 (transcribed): < (Z/4) O^ij (3 r1^i r1^j - delta^ij r1^2)/r1^5
    #   - (4 pi/3)(Z/r2) delta^3(r1) + (1<->2) >  =  2 [ (Z/4)(-Q62) - (1/3) Z Q3 ]
    ypp18_D2b = sp.expand(2 * (Zs / 4 * (-Q62) - R(1, 3) * Zs * Q3))
    w(f"   YPP18's D_2b^L (lines 808-812) in Q's = {ypp18_D2b}; times 2 (RBL22's P_L2 is twice YPP18's) = {2 * ypp18_D2b}")
    nuc_part = sp.expand(D2b_cross + 2 * Q10)
    w(f"   nuclear part of D_2b,cross - 2 x YPP18's D_2b^L = {sp.expand(nuc_part - 2 * ypp18_D2b)}  (all of D_2b^L is cross)")
    assert sp.expand(nuc_part - 2 * ypp18_D2b) == 0
    w("   Direct partner -(1/2)<O_ab p_b G p_a>: O^ij d_b^j d_a^i V = -O^ij d^i d^j (1/r) -> +2 Q10, no Z (cancels the -2 Q10).")
    w("")
    # ---------------------------------------------------------------- 3. relation with E_exch
    cL, left, hidden, ratio = exch_log_pattern()
    w("3. E_exch (PYP21 lines 245-258): c_L = coefficient of L = ln(alpha^-2/2):")
    w(f"   c_L = {cL}")
    w(f"   lnZ leftover after L -> Lz + 2 lnZ - ln2 and the YPP23 operators (n2_groups.py) = {sp.simplify(left)}")
    w(f"   implicit part (leftover - 2 c_L)                                        = {sp.simplify(hidden)}")
    for key, (c_l, c_h) in ratio.items():
        w(f"   {key:6s}: c_L = {sp.nsimplify(c_l * pi)}/pi, implicit = {sp.nsimplify(c_h * pi)}/pi, "
          f"implicit = 2 c_L: {sp.simplify(c_h - 2 * c_l) == 0}")
    for k in ("Q3*Z", "Q10", "Q18*Z", "Q62*Z"):
        assert sp.simplify(ratio[k][1] - 2 * ratio[k][0]) == 0, k
    assert sp.simplify(ratio["Q6T"][1] - 2 * ratio["Q6T"][0]) != 0
    w("   Reading: for Z Q3, Q10, Z Q18, Z Q62 the implicit lnZ is exactly 2 c_L, i.e. E_exch contains")
    w("   c_L [L - 2 ln(Z-scaled length)] = c_L ln(1/(alpha r)^2): a logarithm cut off at k ~ 1/(alpha r). With")
    w("   D_cross = 3 pi c_L, E_L,cross's -(4/(3 pi)) D_cross lnZ = -4 c_L lnZ cancels E_exch's 2 c_L + 2 c_L. Q6T does")
    w("   not follow this pattern (contact term; its log is not of this kind) and is left open.")
    D_needed = {k: 3 * pi * v[0] for k, v in ratio.items() if k != "Q6T"}
    w("")
    w("4. The test (D_cross = D_2b,cross + D_3,cross for the Z-dependent operators):")
    D2b = {"Q3*Z": R(-4, 3), "Q62*Z": R(-1), "Q18*Z": R(0)}
    for k in ("Q3*Z", "Q62*Z", "Q18*Z"):
        need = sp.nsimplify(D_needed[k])
        w(f"   {k:6s}: D_cross needed = 3 pi c_L = {need};  D_2b,cross = {D2b[k]};  so D_3,cross = {need - D2b[k]} "
          f"(vertex label) or {need} (momentum label)")
    w("   Assumes E_L1's and the one-body current's cross parts add no Z Q3, Z Q62, Z Q18 after reduction to PYP21's basis")
    w("   (raw forms have no Z; identities can create Z Q18-type terms). Only the Z Q3 row is firm.")
    w(f"   Share of the three-body log (Z Q3) carried by the two-body current (vertex label): "
      f"{sp.nsimplify(D2b['Q3*Z'] / D_needed['Q3*Z'])}  (RV1's P-037: 80/88 = {R(80, 88)})")
    assert sp.nsimplify(D2b["Q3*Z"] / D_needed["Q3*Z"]) == R(10, 11)
    w("")
    # ---------------------------------------------------------------- 5. sizes at leading order, 2^3S
    lo = cp.leading_values()["S"]
    q3, q62, q18, q6t = (lo[S[n]] for n in ("Q3", "Q62", "Q18", "Q6T"))
    w("5. Sizes for 2^3S at leading order (Z^5 coefficients; H2's exact leading values):")
    w(f"   Q3_0 = {q3} = {float(q3):.6f}; Q62_0 = {float(q62):.3e}; Q18_0 = {float(q18):.3e}; Q6T_0 = {q6t}")
    cl0 = float((-R(22, 45) * q3 - R(19, 90) * q6t + R(2, 15) * q18 - R(1, 15) * q62) / pi)
    w(f"   c_L(E_exch) at Z^5 = {cl0:+.7f} (n2_groups.py: -0.0708894); Z Q3 share {float(-R(22, 45) * q3 / pi):+.7f}")
    d2b0 = float(-R(4, 3) * q3 - q62)
    w(f"   D_2b,cross at Z^5 = {d2b0:+.6f}; 3 pi c_L (Z Q3, Q62, Q18 part) = "
      f"{float(3 * (-R(22, 45) * q3 + R(2, 15) * q18 - R(1, 15) * q62)):+.6f}")
    w(f"   D_3,cross needed (vertex label, same operators) = "
      f"{float(3 * (-R(22, 45) * q3 + R(2, 15) * q18 - R(1, 15) * q62) - (-R(4, 3) * q3 - q62)):+.6f}")
    w("   These fix only logarithms; T_N needs the finite part beta_L1,cross (not computed here).")
    text = "\n".join(out) + "\n"
    (HERE / "n2_cross_logs_output.txt").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
