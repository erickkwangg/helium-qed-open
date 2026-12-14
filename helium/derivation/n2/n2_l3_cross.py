"""N2, run 3: the Z-dependent part of E_L3's cross constant D_3,cross, derived from its definition. Exact (SymPy).

Exploratory (DEVIATIONS.md D-007). Task N2 in helium/TASKS.md; NOTES.md section 5.

Question (NOTES.md section 4.6, item 1). Run 2 (n2_cross_logs.py) found that E_L,cross is ln Z-free together with
E_exch only if, for the three-body operator Z Q3 = Z 4 pi delta^3(r1)/r2, the cross constant of the retardation term
E_L3 is -2/15 (vertex label) or -22/15 (momentum label). In E_L3 the photon couples to p_a exp(i k.r_a): the electron
that emits or absorbs is the electron whose momentum appears, so the two labels define the same E_L3 cross part:
the a != b terms. This script computes the Z-dependent part of that constant.

1. Definition. RBL22 (arXiv:2207.04722v1, bethelog_helike3.tex eq:14) and YPP18 (arXiv:1808.00806v3,
   bethe_rel_v4.tex eq:PL3:0/PL3b) define P_L3 with the same normalisation (RBL22 line 601 notes a factor 2 only
   for P_L2). Expanding 1/(E - H - k) = -1/k + (H-E)/k^2 - (H-E)^2/k^3 + (H-E)^3/k^4 - ... gives the 1/k
   coefficient of k P_L3 (YPP18 eq:L3a). Its a != b part is
       D_3,cross = (3/2) sum_{a != b} int dOmega/(4 pi) (delta^ij - k^i k^j) delta'_{k^2} < p_a^i e^{-ik.r_a} (H-E)^3 p_b^j e^{ik.r_b} >
                 = (3/4) < [[A, H], [H, [H, B]]] > + (1<->2),   A = p_1^i e^{-ik.r_1},  B = p_2^j e^{ik.r_2}
   (eigenstate identity <A (H-E)^3 B> = <[A,H] [H,[H,B]]>; the commutator form adds the k -> -k, i <-> j partner).
   With H = K1 + K2 + V this is (3/4) sum_m T_m, m = 1..8 (YPP18 eq:C12), one term per choice of K or V in
   each of the three slots.

2. Which terms carry Z (exact structure, checked below). V = V_N + V_ee, V_N = -Z/r1 - Z/r2 is a sum of
   one-electron terms. A acts on electron 1 and B on electron 2. In T_1, T_3 the inner [V, [V, B]] = 0. In T_5, T_6,
   T_7 (one V slot) and in the V_N V_N part of T_2, T_4, replacing V by V_N leaves a commutator of an electron-1
   operator with an electron-2 operator, which is 0; T_8 has no V. So the Z-dependent part of D_3,cross is
   (3/4) [T_2 + T_4] with exactly one V slot equal to V_N and the other equal to V_ee = 1/r. Both T_2 and T_4 are
   multiplicative operators (a commutator of a function with a first-order operator), so they are computed on f = 1:
   T_2 by direct composition, T_4 as grad L . grad R (section 3). The code checks the vanishing statements at a
   test point (40 digits), with the phases replaced by generic polynomials phi1(r_1), phi2(r_2), since the argument
   uses only which electron each operator acts on.
   Exactness: e^{-ik.r_1}, e^{ik.r_2} are truncated after k^2 (coordinate derivatives do not lower the power of k,
   so the k^2 coefficient is exact). The regular parts are evaluated exactly at configurations with integer |r1|,
   |r2|, |r1 - r2| (no square roots remain), fitted to Q18 and Q62 at two points, and checked at the others.

3. Contact terms. Only second derivatives of Z/r_a give delta^3(r_a). They occur only in T_4, which is
   grad L . grad R with L = [A, V] = -i (d_1 V) e^{-ik.r_1} and R = [V, B] = i (d_2 V) e^{ik.r_2}
   (identity [f, [K, g]] = grad f . grad g, checked below). With d^i d^j (1/r) = PV (3 r^i r^j - delta^ij r^2)/r^5
   - (4 pi/3) delta^ij delta^3(r) (run 2 checked the contact term by a Gaussian integral), the regular parts below
   are spherical principal values, the convention of PYP21's Q62. Contact terms delta^3(r12) x (function regular at
   r12 = 0) vanish for triplet states and are dropped.

Result (section 6 of the output): Z part of D_3,cross = -(2/15) Z Q3 + (4/5) Z Q62 + (7/5) Z Q18 in raw form.
The Z Q3 row of run 2's test passes for the vertex label (-2/15) and fails for the momentum label (-22/15).
Our T_2 and T_4 (Z parts, contact term, and the e-e 1/r^4 terms) agree with YPP18's printed T_2, T_4 (appendix C).

Run: python helium/derivation/n2/n2_l3_cross.py   (about 4 minutes; writes n2_l3_cross_output.txt)
"""

import itertools
import pathlib
import sys

import sympy as sp
from sympy import I, Rational as R, pi

HERE = pathlib.Path(__file__).resolve().parent

x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
tt = sp.Symbol("t", real=True)  # k = t n
n1, n2, n3 = sp.symbols("n1 n2 n3", real=True)
Zs = sp.Symbol("Z", positive=True)
X1, X2, NV = (x1, y1, z1), (x2, y2, z2), (n1, n2, n3)
R1v, R2v = sp.Matrix(X1), sp.Matrix(X2)
RV = R1v - R2v


def norm(v):
    return sp.sqrt(v.dot(v))


r1, r2, r12 = norm(R1v), norm(R2v), norm(RV)
V_N = -Zs / r1 - Zs / r2
V_EE = 1 / r12
# e^{-ik.r_1} and e^{+ik.r_2} with k = t n, truncated after t^2. Coordinate derivatives do not lower the power of t,
# so every t^2 coefficient below is exact.
KR1 = tt * sum(NV[m] * X1[m] for m in range(3))
KR2 = tt * sum(NV[m] * X2[m] for m in range(3))
E1 = 1 - I * KR1 - KR1**2 / 2
E2 = 1 + I * KR2 - KR2**2 / 2
SWAP = {x1: x2, y1: y2, z1: z2, x2: x1, y2: y1, z2: z1}


# ---------------------------------------------------------------- operators acting on expressions (p = -i grad)
def A(i, phi=None):
    phi = E1 if phi is None else phi
    return lambda g: -I * sp.diff(phi * g, X1[i])  # p_1^i e^{-ik.r_1}


def B(j, phi=None):
    phi = E2 if phi is None else phi
    return lambda g: -I * sp.diff(phi * g, X2[j])  # p_2^j e^{ik.r_2}


def mult(f):
    return lambda g: f * g


def K1(g):
    return -sum(sp.diff(g, v, 2) for v in X1) / 2


def K2(g):
    return -sum(sp.diff(g, v, 2) for v in X2) / 2


def K(g):
    return K1(g) + K2(g)


def comm(P, Q):
    return lambda g: P(Q(g)) - Q(P(g))


def T_term(i, j, s1, s2, s3, phi1=None, phi2=None):
    """[[A^i, s1], [s2, [s3, B^j]]] as an operator."""
    return comm(comm(A(i, phi1), s1), comm(s2, comm(s3, B(j, phi2))))


# ---------------------------------------------------------------- angular average of the k^2 coefficient
def k2_angular(F, point=None):
    """F[(i, j)] -> int dOmega/(4 pi) (delta^ij - k^i k^j) [k^2 coefficient of F^ij(k)], k = t n.

    The t^2 coefficient is X^ij_mn n^m n^n; int dOmega/(4 pi) (delta^ij - k^i k^j) k^m k^n
    = (4 delta^ij delta^mn - delta^im delta^jn - delta^in delta^jm)/15 (YPP18 appendix C, d = 3).
    If point is given, coordinates are substituted first (exact: the check points have integer distances).
    """
    def X(i, j, m, n):
        f = F[(i, j)] if point is None else at(F[(i, j)], point, simplify=False)
        c2 = sp.expand(f).coeff(tt, 2)
        return sp.diff(c2, NV[m], NV[n]) / 2

    tot = 0
    for i in range(3):
        for m in range(3):
            tot += 4 * X(i, i, m, m)
    for i, j in itertools.product(range(3), repeat=2):
        tot -= X(i, j, i, j) + X(i, j, j, i)
    return sp.expand(tot / 15)


# ---------------------------------------------------------------- operator basis (PYP21 Table 4 definitions)
def q18op(a):
    """Q18 = (r1 . r)/(r1^3 r^3), r = r1 - r2; a = 2 gives the electron-swapped operator."""
    e = R1v.dot(RV) / (r1**3 * r12**3)
    return e if a == 1 else e.xreplace(SWAP)


def q62op(a):
    """Q62 = r^i r^j (delta^ij r1^2 - 3 r1^i r1^j)/(r1^5 r^3)."""
    e = (RV.dot(RV) * r1**2 - 3 * R1v.dot(RV) ** 2) / (r1**5 * r12**3)
    return e if a == 1 else e.xreplace(SWAP)


def pythagorean_points(count):
    """Integer configurations with |r1|, |r2|, |r1 - r2| all integers and the three vectors not collinear.

    Exact rational evaluation at such points (no square roots left) is used to check identities exactly.
    """
    vecs = [v for v in itertools.product(range(-12, 13), repeat=3)
            if v != (0, 0, 0) and sp.sqrt(sum(c * c for c in v)).is_integer]
    pts = []
    for a in vecs[::7]:
        for b in vecs[::-5]:
            d = tuple(a[m] - b[m] for m in range(3))
            if d == (0, 0, 0) or not sp.sqrt(sum(c * c for c in d)).is_integer:
                continue
            cross = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
            if cross == (0, 0, 0):
                continue
            pts.append((a, b))  # one pair per first vector, so r1 varies between the points
            break
        if len(pts) >= count:
            break
    return pts


def at(expr, pt, simplify=True):
    a, b = pt
    e = expr.xreplace({x1: a[0], y1: a[1], z1: a[2], x2: b[0], y2: b[1], z2: b[2]})
    return sp.simplify(e) if simplify else e


# ---------------------------------------------------------------- checks of the structure (section 2 of the docstring)
def check_identity_fKg():
    """[f, [K, g]] = grad f . grad g for multiplicative f, g (generic functions, test function h)."""
    f = sp.Function("f")(*X1, *X2)
    g = sp.Function("g")(*X1, *X2)
    h = sp.Function("h")(*X1, *X2)
    lhs = comm(mult(f), comm(K, mult(g)))(h)
    rhs = sum(sp.diff(f, v) * sp.diff(g, v) for v in X1 + X2) * h
    return sp.simplify(sp.expand(lhs - rhs)) == 0


def check_z_free_terms(components=((0, 0), (0, 2), (2, 1))):
    """With V -> V_N, T_1, T_3, T_5, T_6, T_7 and the V_N V_N parts of T_2, T_4 vanish on a test function.

    The argument uses only that A acts on electron 1 and B on electron 2, so the phases e^{-ik.r_1}, e^{ik.r_2} are
    replaced by generic polynomials phi1(r_1), phi2(r_2); test function h is a polynomial. Evaluated at one point
    to 40 digits, for the listed (i, j).
    """
    phi1 = 1 + 2 * x1 - y1 * z1 + x1**2
    phi2 = 1 - x2 + 3 * y2 * z2 + z2**2
    h = 1 + x1 * y2 + z1 * z2**2 + y1 + x2 * y1**2
    vn = mult(V_N)
    combos = {
        "T1 (V,V,V)": (vn, vn, vn), "T2 (V_N,V_N,K2)": (vn, vn, K2), "T3 (K1,V,V)": (K1, vn, vn),
        "T4 (V_N,K,V_N)": (vn, K, vn), "T5 (K1,V,K2)": (K1, vn, K2), "T6 (V,K2,K2)": (vn, K2, K2),
        "T7 (K1,K,V)": (K1, K, vn),
    }
    pt = {x1: R(3, 10), y1: R(-1, 2), z1: R(2, 5), x2: R(-7, 10), y2: R(1, 5), z2: R(9, 10), Zs: R(2)}
    out = {}
    for name, (s1, s2, s3) in combos.items():
        worst = 0
        for i, j in components:
            val = sp.N(T_term(i, j, s1, s2, s3, phi1, phi2)(h).xreplace(pt), 40)
            worst = max(worst, abs(complex(val)))
        out[name] = worst
    return out


# ---------------------------------------------------------------- the Z-linear parts of T_2 and T_4
def t4_matrix(Va, Vb):
    """T_4^ij = [[A^i, Va], [K, [Vb, B^j]]] 1 = grad L^i . grad R^j (identity above), orientation (1,2)."""
    F = {}
    for i in range(3):
        L = comm(A(i), mult(Va))(sp.Integer(1))  # = -i (d_1^i Va) e^{-ik.r_1}
        for j in range(3):
            Rj = comm(mult(Vb), B(j))(sp.Integer(1))  # = i (d_2^j Vb) e^{ik.r_2}
            F[(i, j)] = sum(sp.diff(L, v) * sp.diff(Rj, v) for v in X1 + X2)
    return F


def t2_matrix(Va, Vb):
    """T_2^ij = [[A^i, Va], [Vb, [K2, B^j]]] 1 (multiplicative), orientation (1,2), by direct composition."""
    return {(i, j): T_term(i, j, mult(Va), mult(Vb), K2)(sp.Integer(1)) for i in range(3) for j in range(3)}


def value_both_orientations(F, pt):
    """Angular-averaged k^2 coefficient at pt, plus the (2,1) orientation (= the (1,2) value at the swapped point)."""
    return k2_angular(F, pt) + k2_angular(F, (pt[1], pt[0]))


def t2_t4_values(pts):
    """Exact values at the check points of the regular parts, split by which V slot carries V_N."""
    mats = {
        "T2 Z": [t2_matrix(V_N, V_EE), t2_matrix(V_EE, V_N)],
        "T4 Z": [t4_matrix(V_N, V_EE), t4_matrix(V_EE, V_N)],
        "T2 ee": [t2_matrix(V_EE, V_EE)],
        "T4 ee": [t4_matrix(V_EE, V_EE)],
    }
    return {name: [sp.simplify(sum(value_both_orientations(F, p) for F in Fs).subs(Zs, 1)) for p in pts]
            for name, Fs in mats.items()}


def t4_contact():
    """Coefficient function of Z 4 pi delta^3(r_1) in T_4 (both orientations), from the contact part of
    d_1^m d_1^i (-Z/r1) = +(4 pi/3) Z delta^mi delta^3(r1) + regular, inside grad L . grad R.

    Orientation (1,2), electron-1 gradient: L^i contact = -i (4 pi/3) Z delta^mi delta^3(r1) e^{-ik.r1};
    times d_1^m R^j with R^j = i (d_2^j V_ee) e^{ik.r2}. Evaluated at r1 = 0. The electron-2 gradient gives the
    same with 1 <-> 2 (the delta^3(r2) term) and the orientation (2,1) doubles both (symmetry).
    """
    F = {}
    for i in range(3):
        for j in range(3):
            Rj = comm(mult(V_EE), B(j))(sp.Integer(1))
            F[(i, j)] = (-I) * R(1, 3) * sp.diff(Rj, X1[i]) * E1  # times 4 pi Z delta^3(r1)
    F = {key: val.subs({x1: 0, y1: 0, z1: 0}) for key, val in F.items()}
    c = sp.simplify(k2_angular(F))
    # orientation (1,2) gives this for delta^3(r1) and (by symmetry) the same for delta^3(r2); orientation (2,1)
    # gives both again. Per operator 4 pi Z delta^3(r1)/r2 + (1<->2): coefficient 2 c r2.
    return c, sp.simplify(2 * c * r2)


# ---------------------------------------------------------------- YPP18's printed T_2, T_4 (appendix C), transcribed
def ypp18_printed():
    """YPP18 (arXiv:1808.00806v3, bethe_rel_v4.tex, appendix C, the T_2 and T_4 equations after eq:C12).

    T_2 = (2/15) [ (Z r1/r1^3 - Z r2/r2^3) . r/r^3 - 2/r^4 ]
    T_4 = (4/15) ( 2/r^4 + [ 2 Z (delta^ij/r1^3 - 3 r1^i r1^j/r1^5) r^i r^j/r^3 + 3 Z r1 . r/(r1^3 r^3)
                            - (1/(3 r2)) 4 pi Z delta^3(r1) + (1<->2) ] )
    (Unchecked transcription by this run; used only as a comparison, not as an input.)
    """
    t2_z = R(2, 15) * Zs * (q18op(1) + q18op(2))
    t2_ee = R(2, 15) * (-2 / r12**4)
    t4_z_reg = R(4, 15) * Zs * (2 * q62op(1) + 3 * q18op(1) + 2 * q62op(2) + 3 * q18op(2))
    t4_ee = R(4, 15) * 2 / r12**4
    t4_contact_coeff = R(4, 15) * R(-1, 3)  # of [4 pi Z delta^3(r1)/r2 + (1<->2)]
    return t2_z, t2_ee, t4_z_reg, t4_ee, t4_contact_coeff


def basis_values(pts):
    """Values at the points (Z = 1) of Z[Q18(1) + Q18(2)] and Z[Q62(1) + Q62(2)]."""
    return ([at(q18op(1) + q18op(2), p) for p in pts], [at(q62op(1) + q62op(2), p) for p in pts])


def fit_basis(vals, pts):
    """Fit vals = a Z [Q18(1) + Q18(2)] + b Z [Q62(1) + Q62(2)] exactly at the first two points; return a, b and
    the exact residuals at the other points."""
    a, b = sp.symbols("a b")
    q18v, q62v = basis_values(pts)
    sol = sp.solve([sp.Eq(vals[n], a * q18v[n] + b * q62v[n]) for n in range(2)], [a, b], dict=True)[0]
    res = [sp.simplify(vals[n] - sol[a] * q18v[n] - sol[b] * q62v[n]) for n in range(2, len(pts))]
    return sol[a], sol[b], res


def main(out=print):
    w = out
    w("N2 run 3: the Z-dependent part of E_L3's cross constant D_3,cross. Exploratory (D-007). Exact (SymPy).")
    w("")
    w("1. Structure checks")
    w(f"   [f, [K, g]] = grad f . grad g (generic f, g, h): {check_identity_fKg()}")
    zf = check_z_free_terms()
    for name, val in zf.items():
        w(f"   {name:18s} with V -> V_N, max |value| over (i,j) at a test point: {val:.1e}")
    w("   (T_8 has no V. So the Z part of D_3,cross is (3/4)(T_2 + T_4) with one V_N slot and one V_ee slot.)")
    w("")

    pts = pythagorean_points(7)
    w("2. Exact check points (integer |r1|, |r2|, |r1 - r2|): " + "; ".join(f"r1={p[0]}, r2={p[1]}" for p in pts))
    w("")

    vals = t2_t4_values(pts)
    t2_z, t2_ee, t4_z, t4_ee, t4_cc = ypp18_printed()
    w("3. T_2 and T_4, regular parts (both orientations), against YPP18's printed T_2, T_4 (appendix C),")
    w("   exact values at the check points (Z = 1):")
    for name, theirs in (("T2 Z", t2_z), ("T4 Z", t4_z), ("T2 ee", t2_ee), ("T4 ee", t4_ee)):
        diffs = [sp.simplify(vals[name][n] - at(theirs, p).subs(Zs, 1)) for n, p in enumerate(pts)]
        w(f"   {name:6s}: ours = {vals[name][:3]} ...;  ours - YPP18 = {sorted(set(diffs))}")
    w("")

    a2, b2, res2 = fit_basis(vals["T2 Z"], pts)
    a4, b4, res4 = fit_basis(vals["T4 Z"], pts)
    w("4. Z parts in PYP21's operators (fit at 2 points, exact residuals at the other 5):")
    w(f"   T_2: {a2} Z[Q18(1)+Q18(2)] + {b2} Z[Q62(1)+Q62(2)]   residuals {sorted(set(res2))}")
    w(f"   T_4: {a4} Z[Q18(1)+Q18(2)] + {b4} Z[Q62(1)+Q62(2)]   residuals {sorted(set(res4))}")
    w("")

    c_fun, c_coef = t4_contact()
    w("5. T_4 contact term (from d_1 d_1 (-Z/r1) and d_2 d_2 (-Z/r2)):")
    w(f"   orientation (1,2), electron-1 gradient: coefficient of 4 pi Z delta^3(r1) = {c_fun}")
    w(f"   T_4 contact = {c_coef} [4 pi Z delta^3(r1)/r2 + (1<->2)];  YPP18 printed: {t4_cc}  "
      f"(agree: {sp.simplify(c_coef - t4_cc) == 0})")
    w("")

    # For a symmetric (or antisymmetric) spatial state <op(1) + op(2)> = 2 <op(1)>.
    D18 = R(3, 4) * 2 * (a2 + a4)
    D62 = R(3, 4) * 2 * (b2 + b4)
    D3 = R(3, 4) * 2 * c_coef
    w("6. Result: Z part of D_3,cross = (3/4)(T_2 + T_4), <op(1) + op(2)> = 2 <op(1)>:")
    w(f"   D_3,cross = {D3} Z Q3 + {D62} Z Q62 + {D18} Z Q18   (raw form; plus Z-free e-e operators)")
    w("")
    w("7. Run 2's test (n2_cross_logs.py section 4; D_cross needed = 3 pi c_L(E_exch)):")
    need = {"Q3": R(-22, 15), "Q62": R(-1, 5), "Q18": R(2, 5)}
    two_body = {"Q3": R(-4, 3), "Q62": R(-1), "Q18": R(0)}
    got = {"Q3": D3, "Q62": D62, "Q18": D18}
    for op_ in ("Q3", "Q62", "Q18"):
        vert = two_body[op_] + got[op_]
        mom = got[op_]
        w(f"   Z {op_:3s}: needed {need[op_]};  vertex label: two-body current {two_body[op_]} + E_L3 {got[op_]} = {vert} "
          f"({'equal' if vert == need[op_] else 'differs by ' + str(vert - need[op_])});  "
          f"momentum label: {mom} ({'equal' if mom == need[op_] else 'differs by ' + str(mom - need[op_])})")
    w("   The Z Q3 row is the firm one (run 2): it passes for the vertex label and fails for the momentum label.")
    w("   Z Q62 also agrees under the vertex label in raw form. Z Q18 differs by +1 in raw form; E_L1's e-e")
    w("   Breit terms and the e-e operator p (delta/r^3 - 3 r r/r^5) p (which YPP18's identity turns into Z Q18")
    w("   terms) must still be reduced to PYP21's basis before that row can be judged (NOTES.md section 5).")
    w("")
    # ---------------------------------------------------------------- 8. size at leading order, 2^3S
    sys.path.insert(0, str(HERE))
    sys.path.insert(0, str(HERE.parents[1] / "derivation" / "c1-coefficient"))
    import c1_parts as cp  # noqa: E402  (H2's exact leading-order values)
    import n2_groups as ng  # noqa: E402

    lo = cp.leading_values()["S"]
    q3, q62, q18 = (lo[ng.S[n]] for n in ("Q3", "Q62", "Q18"))
    d3_0 = D3 * q3 + D62 * q62 + D18 * q18
    need_0 = R(-2, 15) * q3 + R(4, 5) * q62 + R(2, 5) * q18
    w("8. Size for 2^3S at leading order (Z^5 coefficient; H2's exact leading values Q3_0 = "
      f"{q3}, Q62_0 = {float(q62):.6e}, Q18_0 = {float(q18):.6e}):")
    w(f"   Z part of D_3,cross = {float(d3_0):+.6f}  (Z Q3 alone {float(D3 * q3):+.6f}); run 2's target with the")
    w(f"   vertex-label rows (-2/15, 4/5, 2/5) = {float(need_0):+.6f}. The Z Q18 difference is {float((D18 - R(2, 5)) * q18):+.6f}.")
    w("   These are log constants only; E_L3's cross finite part is not computed here.")
    return {"D3": D3, "D62": D62, "D18": D18, "T2": (a2, b2, res2), "T4": (a4, b4, res4), "contact": c_coef,
            "d3_0": d3_0}


if __name__ == "__main__":
    lines = []

    def _w(s):
        lines.append(s)
        print(s, flush=True)

    main(_w)
    (HERE / "n2_l3_cross_output.txt").write_text("\n".join(lines) + "\n")
