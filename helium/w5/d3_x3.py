"""W5 stage D3, part 2b: X3 = -<H'^(4) Q'> in code, the identity that trades [Z/r]^3_eps for [Z^2/r^4]_eps (Y1),
and the whole first-order leftover of the second-order terms of E_SE and E_VP, for helium and for one electron.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 17h, "Next"). Exact (SymPy). No printed helium
coefficient is used; compare_d3c.py compares the output with PYP21r after this output is pushed.

Where it sits. Stage D3 part 1 (d3_second_order.py) rewrote the second-order term as
    <[P,[V,P]] G' H'^(4)> = S_HR + <H_R (<Q'> - Q')> + <(<Q> - Q) [P,[V,P]]>,
with <H_R (<Q'> - Q')> = X1 + X2 + X3, X1 = E^(4) <Q'>, X2 = (1/2) sum_a nabla_a Q . nabla_a Q' (both derived there)
and X3 = -<H'^(4) Q'> left as a definition. Q = -(1/4)[Z/r1 + Z/r2]_eps + 1/(2r), Q' = 2 [Z/r1 + Z/r2]_eps.
Stage D3 part 2a (d3_ddim_r4.py) wrote [Z^2/r^4]_eps = [nabla(Z/r)]^2_eps as the cutoff operator plus delta terms
and took the total coefficient of [Z^2/r_1^4]_eps, -1/4, partly from reading. This script derives X3 and that
coefficient. Atomic units, alpha pulled out; triplet states (delta^3(r) terms of H'^(4) and the spin-spin contact
term vanish on them). H'^(4) = -(p1^4 + p2^4)/8 + (pi Z/2)(delta(r1) + delta(r2)) - (1/2) p1^i X^ij p2^j,
X^ij = delta^ij/r + r^i r^j/r^3, as in D3 part 1.

The steps, each checked:
  A. The p^4 term. With A = p1^2 + p2^2 (Hermitian), p1^4 + p2^4 = A^2 - 2 p1^2 p2^2 and, on an eigenstate,
     A phi = 2 (E0 - V) phi. So <A^2 Q'> = <A phi | A (Q' phi)> = 4 <(E0 - V)^2 Q'> + 2 int (E0 - V) phi [A, Q'] phi,
     and the last integrand equals -2 sum_a nabla_a V . nabla_a Q' phi^2 plus a divergence (checked pointwise, exactly,
     on a generic function f at points where r1, r2, r are rational; the delta terms of nabla^2 Q' appear on both
     sides identically, so they cancel as distributions). <p1^2 p2^2 Q'> = <p1^2 phi | Q' | p2^2 phi> for a real
     state. Hence (1/8)<(p1^4 + p2^4) Q'> = (1/2)<(E0 - V)^2 Q'> - (1/4)<sum_a nabla_a V . nabla_a Q'>
     - (1/4)<p1^2 Q' p2^2>. Then (E0 - V)^2 Q'/2 is expanded in u_a = E0 + Z/r_b - 1/r (an algebraic identity of the
     d-dimensional functions [1/r_a]_eps, [1/r]_eps) and sum_a nabla_a V . nabla_a Q' is fitted on the basis
     (Z^2/r1^4 + Z^2/r2^4, Z (r1/r1^3 - r2/r2^3).r/r^3) at exact points, as D3 part 1 did for X2.
  B. The Darwin term: -(pi Z/2) <(delta^d(r1) + delta^d(r2)) Q'>, with delta^d(r)[1/r]_eps = 0.
  C. The Breit term: (1/2)<p1^i X^ij p2^j Q'> = (1/2) int (d1_i phi) Q' X^ij (d2_j phi): the integrand difference is
     a divergence, given d1_i X^ij = 0 and d1_i d2_j Q' = 0 (checked pointwise, exactly; X's Fourier transform is
     transverse, so d_i X^ij = 0 also at r = 0).
  D. The identity <[Z^2/r1^4]_eps> = <-2 [Z/r1]^3_eps - 2 Y1>, Y1 = (E0 + Z/r2 - 1/r - p2^2/2) Z^2/r1^2
     - (1/2) p1 (Z^2/r1^2) p1: from nabla1^2 [Z/r1]^2_eps = 2 [Z^2/r1^4]_eps + 2 [Z/r1]_eps nabla1^2 [Z/r1]_eps (the
     last term is delta^d(r1)[1/r1]_eps = 0) and p1^2 phi = 2 (E0 - V) phi - p2^2 phi; checked pointwise as
     "integrand = divergence + (term linear in rho = (H0 - E0) f)", with negative controls.
  E. The assembly X1 + X2 + X3 + third term, by linear algebra on named operators, with X1, X2 and the third term
     read from d3_second_order.json (stage D3 part 1): the coefficient of every operator of the leftover, the total
     coefficient of [Z^2/r_1^4]_eps, and the cancellation of the electron-electron gradient terms.
  F. The leftover in 3D for E_VP: [Z^2/r^4]_eps converted with d3_ddim_r4.json (stage D3 part 2a: the pole, the
     constant with two loop factors pulled out, and the 8 ln alpha of the change of units).
  G. The one-electron (hydrogen-like) limit: the same steps for one electron (V = -Z/r, Q = -(1/4) Z/r, Q' = 2 Z/r),
     and the check that it equals the helium result with electron 2 and the electron-electron terms dropped.

Output: helium/w5/d3_x3.json and d3_x3_output.txt (exact strings).
Run:  python helium/w5/d3_x3.py   (about a minute)

This script compares nothing with a printed formula; compare_d3c.py does that, after this output is pushed.
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d3_second_order as d3  # noqa: E402  (the generic function f, the exact points, the pointwise test)

f, COORDS, C1, C2 = d3.f, d3.COORDS, d3.C1, d3.C2
r1, r2, r12, rv, V, Z, E0 = d3.r1, d3.r2, d3.r12, d3.rv, d3.V, d3.Z, d3.E0
R1V, R2V = C1, C2   # position vectors (x1, y1, z1), (x2, y2, z2)
rho = d3.H0mE0(f)   # (H0 - E0) f, zero on the eigenstate

# named operators of the leftover (electron 1; "+ (1<->2)" implied for each), and the scalar X1 term
OPS = [
    "pi Z delta(r1)",                       # pi Z delta^3(r1)
    "pi Z delta(r1)/r2",                    # pi Z delta^3(r1)/r2
    "u1^2 Z/r1",                            # (E0 + Z/r2 - 1/r)^2 Z/r1
    "u1 Z^2/r1^2",                          # (E0 + Z/r2 - 1/r) Z^2/r1^2
    "[Z/r1]^3_eps",                         # Z^3/r1^3 in d dimensions
    "[Z^2/r1^4]_eps",                       # [nabla1 (Z/r1)]^2 in d dimensions
    "Y1",                                   # (E0 + Z/r2 - 1/r - p2^2/2) Z^2/r1^2 - (1/2) p1 (Z^2/r1^2) p1
    "Z r1.r/(r1^3 r^3)",                    # electron-electron gradient term; its (1<->2) partner is -Z r2.r/(r2^3 r^3)
    "p1^2 (Z/r1) p2^2",                     # <p1^2 phi| Z/r1 |p2^2 phi>
    "p1^i (Z/r1) X^ij p2^j",                # X^ij = (delta^ij + r^i r^j/r^2)/r
]
E4, Ev_inv_r, eps, alpha = sp.symbols("E4 Ev_inv_r epsilon alpha")


def add(*terms):
    out = {}
    for t in terms:
        for k, v in t.items():
            out[k] = sp.expand(out.get(k, 0) + v)
    return {k: v for k, v in out.items() if v != 0}


def scale(c, t):
    return {k: sp.expand(c * v) for k, v in t.items()}


def quad_vanishes(expr, points):
    """expr is a polynomial in f and its derivatives (quadratic here): every coefficient must vanish at each point."""
    derivs = sorted(expr.atoms(sp.Derivative), key=sp.default_sort_key)
    rep = {dd: sp.Symbol(f"D{k}") for k, dd in enumerate(derivs)}
    e = expr.xreplace(rep).xreplace({f: sp.Symbol("F")})
    return all(sp.expand(e.subs(p)) == 0 for p in points), len(derivs)


def div(J):
    return sum(sp.diff(Jc, c) for Jc, c in zip(J, COORDS))


def part_a(points, log):
    """X3's p^4 term."""
    Qp = 2 * Z * (1 / r1 + 1 / r2)

    def Aop(g):
        return -(d3.lap(g, C1) + d3.lap(g, C2))

    ok0 = sp.expand(Aop(f) - 2 * (E0 - V) * f - 2 * rho) == 0
    log(f"A1. A f = 2 (E0 - V) f + 2 rho, A = p1^2 + p2^2, rho = (H0 - E0) f: {ok0}")
    commAQ = Aop(Qp * f) - Qp * Aop(f)
    gQ = [sp.diff(Qp, c) for c in COORDS]
    gV = [sp.diff(V, c) for c in COORDS]
    gVgQ = sum(a * b for a, b in zip(gV, gQ))
    J = [-2 * (E0 - V) * f**2 * g for g in gQ]
    c_vq = sp.Symbol("c_vq")
    expr = 2 * (E0 - V) * f * commAQ - div(J) - c_vq * gVgQ * f**2
    # solve for c_vq from one point, then require the whole expression to vanish at every point
    okA = None
    sols = set()
    for p in points:
        derivs = sorted(expr.atoms(sp.Derivative), key=sp.default_sort_key)
        rep = {dd: sp.Symbol(f"D{k}") for k, dd in enumerate(derivs)}
        e = sp.expand(expr.xreplace(rep).xreplace({f: sp.Symbol("F")}).subs(p))
        coeffs = sp.Poly(e, *[sp.Symbol(f"D{k}") for k in range(len(derivs))], sp.Symbol("F")).coeffs()
        s = sp.solve(coeffs, c_vq, dict=True)
        sols.update(tuple(sorted(x.items())) for x in s)
    assert len(sols) == 1, sols
    cvq = dict(next(iter(sols)))[c_vq]
    okA, nd = quad_vanishes(expr.subs(c_vq, cvq), points)
    okA_neg, _ = quad_vanishes(expr.subs(c_vq, cvq + 1), points)
    log(f"A2. 2 (E0 - V) f [A, Q'] f = ({cvq}) sum_a nabla_a V . nabla_a Q' f^2 + div(-2 (E0 - V) f^2 nabla Q'):"
        f" {'holds' if okA else 'FAILS'} at {len(points)} exact points ({nd} derivatives of f);"
        f" with ({cvq + 1}) instead: {'fails, as it must' if not okA_neg else 'PASSES (vacuous)'}")
    # so <A^2 Q'> = 4 <(E0 - V)^2 Q'> + cvq <sum nabla V . nabla Q'>; (1/8)<(p1^4 + p2^4) Q'> = (1/8)<A^2 Q'> - (1/4)<p1^2 Q' p2^2>
    c_EV2 = sp.Rational(1, 8) * 4      # coefficient of <(E0 - V)^2 Q'>
    c_gVgQ = sp.Rational(1, 8) * cvq   # coefficient of <sum_a nabla_a V . nabla_a Q'>
    c_p2p2 = -sp.Rational(2, 8)        # coefficient of <p1^2 Q' p2^2>
    log(f"    (1/8)<(p1^4 + p2^4) Q'> = ({c_EV2}) <(E0 - V)^2 Q'> + ({c_gVgQ}) <sum_a nabla_a V . nabla_a Q'>"
        f" + ({c_p2p2}) <p1^2 Q' p2^2>")
    # the fit of sum_a nabla_a V . nabla_a Q' (as D3 part 1's X2)
    basis = [Z**2 / r1**4 + Z**2 / r2**4,
             Z * (d3.dot(R1V, rv) / r1**3 - d3.dot(R2V, rv) / r2**3) / r12**3]
    k = sp.symbols("k1 k2")
    ans = k[0] * basis[0] + k[1] * basis[1]
    sol = sp.solve([sp.expand((gVgQ - ans).subs(p)) for p in points], k, dict=True)
    assert len(sol) == 1
    extra = dict(zip(COORDS, [sp.Rational(c, 4) for c in (-9, -2, 6, 3, -2, 6)]))
    okfit = all(sp.expand((gVgQ - ans).subs(sol[0]).subs(p)) == 0 for p in points + [extra])
    k1, k2 = sol[0][k[0]], sol[0][k[1]]
    log(f"A3. sum_a nabla_a V . nabla_a Q' = ({k1})(Z^2/r1^4 + Z^2/r2^4) + ({k2}) Z (r1/r1^3 - r2/r2^3).r/r^3:"
        f" {'holds' if okfit else 'FAILS'} at {len(points) + 1} exact points")
    # (E0 - V)^2 Q'/2 expanded in u1 = E0 + Z/r2 - 1/r, as an identity of the d-dimensional functions s_a = [1/r_a]_eps
    s1, s2, s12 = sp.symbols("s1 s2 s12")   # [1/r1]_eps, [1/r2]_eps, [1/r]_eps
    Vs = -Z * s1 - Z * s2 + s12
    Qps = 2 * Z * (s1 + s2)
    u1, u2 = E0 + Z * s2 - s12, E0 + Z * s1 - s12
    target = c_EV2 * (E0 - Vs) ** 2 * Qps
    cs = sp.symbols("m1 m2 m3")
    ansatz = sum(c * t for c, t in zip(cs, (u1**2 * Z * s1, u1 * Z**2 * s1**2, Z**3 * s1**3))) \
        + sum(c * t for c, t in zip(cs, (u2**2 * Z * s2, u2 * Z**2 * s2**2, Z**3 * s2**3)))
    poly = sp.Poly(sp.expand(target - ansatz), s1, s2, s12, E0, Z)
    solm = sp.solve(poly.coeffs(), cs, dict=True)
    assert len(solm) == 1
    m = [solm[0][c] for c in cs]
    log(f"A4. ({c_EV2})(E0 - V)^2 Q' = sum_a [({m[0]}) u_a^2 Z/r_a + ({m[1]}) u_a Z^2/r_a^2 + ({m[2]}) [Z/r_a]^3],"
        f" u1 = E0 + Z/r2 - 1/r (an identity of the d-dimensional functions; unique)")
    # p1^2 Q' p2^2 = 2 [p1^2 (Z/r1) p2^2 + p1^2 (Z/r2) p2^2]; with "+(1<->2)" per electron: <p1^2 (Z/r2) p2^2> =
    # <p2^2 (Z/r2) p1^2> (real state), which is the (1<->2) partner of p1^2 (Z/r1) p2^2
    X3a = {"u1^2 Z/r1": m[0], "u1 Z^2/r1^2": m[1], "[Z/r1]^3_eps": m[2],
           "[Z^2/r1^4]_eps": c_gVgQ * k1, "Z r1.r/(r1^3 r^3)": c_gVgQ * k2,
           "p1^2 (Z/r1) p2^2": c_p2p2 * 2}
    log(f"    X3's p^4 part, per electron (+(1<->2)): {X3a}")
    assert ok0 and okA and not okA_neg and okfit
    return X3a, {"A1": ok0, "A2": okA, "A2_negative_control_fails": not okA_neg, "A3_fit": okfit,
                 "c_nablaV_nablaQp": str(cvq), "fit": [str(k1), str(k2)], "expansion": [str(x) for x in m]}


def part_b(log):
    """X3's Darwin term: -(pi Z/2) delta^d(r1) Q' with delta^d(r1) [1/r1]_eps = 0, at r1 = 0."""
    s1, s2 = sp.symbols("s1 s2")
    Qps = 2 * Z * (s1 + s2)
    at0 = Qps.subs(s1, 0)          # delta^d(r1)[1/r1]_eps = 0
    c = sp.expand(-sp.Rational(1, 2) * at0 / s2)   # coefficient of pi Z delta(r1)/r2
    log(f"B.  -(pi Z/2) delta(r1) Q' = ({c}) pi Z delta(r1)/r2  (delta^d(r1)[1/r1]_eps = 0), and (1<->2)")
    return {"pi Z delta(r1)/r2": c}


def part_c(points, log):
    """X3's Breit term: (1/2)<p1^i X^ij p2^j Q'> = (1/2) int (d1_i phi) Q' X^ij (d2_j phi)."""
    Qp = 2 * Z * (1 / r1 + 1 / r2)
    X = [[sp.KroneckerDelta(i, j) / r12 + rv[i] * rv[j] / r12**3 for j in range(3)] for i in range(3)]
    divX = [sp.simplify(sum(sp.diff(X[i][j], C1[i]) for i in range(3))) for j in range(3)]
    d12Q = [sp.simplify(sp.diff(Qp, C1[i], C2[j])) for i in range(3) for j in range(3)]
    lhs = 0
    for i in range(3):
        for j in range(3):
            # <phi| p1^i X^ij p2^j Q' |phi> = -int phi d1_i (X^ij d2_j (Q' phi)); bilinear form int (d1_i phi) Q' X^ij (d2_j phi)
            lhs += -f * sp.diff(X[i][j] * sp.diff(Qp * f, C2[j]), C1[i]) - sp.diff(f, C1[i]) * Qp * X[i][j] * sp.diff(f, C2[j])
    Jfull = [sum(-f * X[i][j] * sp.diff(Qp * f, C2[j]) + X[i][j] * sp.diff(Qp, C2[j]) * f**2 / 2 for j in range(3))
             for i in range(3)]
    Jbad = [sum(-f * X[i][j] * sp.diff(Qp * f, C2[j]) for j in range(3)) for i in range(3)]
    div1 = lambda J: sum(sp.diff(J[i], C1[i]) for i in range(3))  # noqa: E731
    ok, nd = quad_vanishes(lhs - div1(Jfull), points)
    okbad, _ = quad_vanishes(lhs - div1(Jbad), points)
    log(f"C.  d1_i X^ij = 0: {all(x == 0 for x in divX)};  d1_i d2_j Q' = 0: {all(x == 0 for x in d12Q)};"
        f"  <p1 X p2 Q'> - int (d1 phi) Q' X (d2 phi) = a divergence: {'holds' if ok else 'FAILS'}"
        f" at {len(points)} exact points ({nd} derivatives of f); without the f^2 part of the current:"
        f" {'fails, as it must' if not okbad else 'PASSES (vacuous)'}")
    # -H'^(4) contains +(1/2) p1 X p2, so X3 contains (1/2) int (d1 phi) Q' X (d2 phi) = sum_a p1 (Z/r_a) X p2
    coef = sp.Rational(1, 2) * 2   # (1/2) times Q' = 2 Z (1/r1 + 1/r2)
    log(f"    X3's Breit part: ({coef}) p1^i (Z/r1 + Z/r2) X^ij p2^j = ({coef}) p1^i (Z/r1) X^ij p2^j + (1<->2)")
    assert ok and not okbad and all(x == 0 for x in divX) and all(x == 0 for x in d12Q)
    return {"p1^i (Z/r1) X^ij p2^j": coef}, {"divX_zero": True, "d1d2Qp_zero": True, "divergence_identity": ok,
                                               "negative_control_fails": not okbad}


def part_d(points, log):
    """<[Z^2/r1^4]_eps> = <-2 [Z/r1]^3_eps - 2 Y1>, pointwise as 'integrand = divergence + c f F rho'."""
    F = Z**2 / r1**2
    lapF = sp.simplify(d3.lap(F, C1))
    ok_lap = sp.simplify(lapF - 2 * Z**2 / r1**4) == 0
    g1 = [sp.diff(f, c) for c in C1]
    g2 = [sp.diff(f, c) for c in C2]
    sq1 = sum(x**2 for x in g1)
    sq2 = sum(x**2 for x in g2)
    Y1_int = (E0 + Z / r2 - 1 / r12) * F * f**2 - sq2 * F / 2 - sq1 * F / 2   # <Y1> integrand, after integration by parts
    k_r3, k_Y = sp.symbols("k_r3 k_Y")
    lhs = f**2 * Z**2 / r1**4 - k_r3 * f**2 * Z**3 / r1**3 - k_Y * Y1_int
    c1, c2, c3, cr = sp.symbols("c1 c2 c3 cr")
    J1 = [c1 * f * F * x + c2 * f**2 * sp.diff(F, c) for x, c in zip(g1, C1)]
    J2 = [c3 * F * f * x for x in g2]
    expr = lhs - sum(sp.diff(J1[i], C1[i]) for i in range(3)) - sum(sp.diff(J2[i], C2[i]) for i in range(3)) - cr * F * f * rho
    unknowns = [k_r3, k_Y, c1, c2, c3, cr]
    eqs = []
    for p in points:
        derivs = sorted(expr.atoms(sp.Derivative), key=sp.default_sort_key)
        rep = {dd: sp.Symbol(f"D{k}") for k, dd in enumerate(derivs)}
        e = sp.expand(expr.xreplace(rep).xreplace({f: sp.Symbol("F")}).subs(p))
        eqs += sp.Poly(e, *[sp.Symbol(f"D{k}") for k in range(len(derivs))], sp.Symbol("F"), E0).coeffs()
    sol = sp.solve(eqs, unknowns, dict=True)
    assert len(sol) == 1 and all(u in sol[0] for u in unknowns), sol
    s = sol[0]
    extra = dict(zip(COORDS, [sp.Rational(c, 4) for c in (-9, -2, 6, 3, -2, 6)]))
    ok, nd = quad_vanishes(expr.subs(s), points + [extra])
    # negative control: the identity with -1 instead of -2 in front of Y1 cannot be closed by any divergence
    s_bad = {u: sp.Symbol(f"b_{u}") for u in (c1, c2, c3, cr)}
    expr_bad = expr.subs({k_r3: s[k_r3], k_Y: s[k_Y] / 2}).subs(s_bad)
    eqs_bad = []
    for p in points:
        derivs = sorted(expr_bad.atoms(sp.Derivative), key=sp.default_sort_key)
        rep = {dd: sp.Symbol(f"D{k}") for k, dd in enumerate(derivs)}
        e = sp.expand(expr_bad.xreplace(rep).xreplace({f: sp.Symbol("F")}).subs(p))
        eqs_bad += sp.Poly(e, *[sp.Symbol(f"D{k}") for k in range(len(derivs))], sp.Symbol("F"), E0).coeffs()
    bad_solvable = bool(sp.solve(eqs_bad, list(s_bad.values()), dict=True))
    log(f"D.  nabla1^2 (Z^2/r1^2) = 2 Z^2/r1^4 pointwise: {ok_lap}; in d dimensions nabla1^2 [Z/r1]^2_eps ="
        f" 2 [Z^2/r1^4]_eps + 2 [Z/r1]_eps nabla1^2 [Z/r1]_eps, and the last term is -8 pi Z delta^d(r1)[Z/r1]_eps = 0")
    log(f"    <[Z^2/r1^4]_eps> = ({s[k_r3]}) <[Z/r1]^3_eps> + ({s[k_Y]}) <Y1>: the unique solution, {'holds' if ok else 'FAILS'}"
        f" at {len(points) + 1} exact points ({nd} derivatives of f); currents c1 = {s[c1]}, c2 = {s[c2]}, c3 = {s[c3]};"
        f" residual ({s[cr]}) (Z^2/r1^2) f rho")
    log(f"    negative control, ({s[k_Y] / 2}) in front of Y1: {'no divergence closes it, as it must' if not bad_solvable else 'CLOSES (vacuous)'}")
    assert ok and ok_lap and not bad_solvable
    return {"k_r3": s[k_r3], "k_Y": s[k_Y]}, {"lap_F": ok_lap, "identity": ok, "negative_control_fails": not bad_solvable,
                                             "currents": [str(s[c1]), str(s[c2]), str(s[c3])], "rho_term": str(s[cr])}


def assemble(d3json, X3a, X3b, X3c, ident, log, one_electron=False):
    """X1 + X2 + X3 + third term as named operators (per electron, +(1<->2) implied)."""
    C = d3json["C_first_order_leftovers"]
    # X1 = E4 <Q'>; <Q'> from D3 part 1 (virial theorem): -4 E0 + 2 <1/r>
    expQp = sp.sympify(C["expect_Qprime"], locals={"E0": E0, "Ev_inv_r": Ev_inv_r})
    scalar = sp.expand(E4 * expQp)
    # third term: (E0/2 + <1/r>/4 + Z/(4 r2) - 1/(2 r2)) 4 pi Z delta(r1): split into pi Z delta(r1) and pi Z delta(r1)/r2
    r2s = sp.Symbol("r2")
    third = sp.expand(4 * sp.sympify("E0/2 + Ev_inv_r/4 + Z/(4*r2) - 1/(2*r2)",
                                     locals={"E0": E0, "Ev_inv_r": Ev_inv_r, "Z": Z, "r2": r2s}))
    # check the transcription of D3 part 1's string
    third_d3 = C["third_term"]
    assert "E0/2 + Ev_inv_r/4 + Z/(4*r2) - 1/(2*r2)" in third_d3, third_d3
    T = {"pi Z delta(r1)": sp.expand(third - third.coeff(r2s, -1) / r2s), "pi Z delta(r1)/r2": third.coeff(r2s, -1)}
    X2 = {"[Z^2/r1^4]_eps": sp.Rational(C["X2"]["Z^2/r1^4 + Z^2/r2^4"]),
          "Z r1.r/(r1^3 r^3)": sp.Rational(C["X2"]["Z (r1/r1^3 - r2/r2^3).r/r^3"])}
    X3 = add(X3a, X3b, X3c)
    # trade [Z/r1]^3_eps: [Z/r1]^3 = (1/k_r3) ([Z^2/r1^4] - k_Y Y1)
    c3 = X3.pop("[Z/r1]^3_eps", 0)
    X3 = add(X3, {"[Z^2/r1^4]_eps": c3 / ident["k_r3"], "Y1": -c3 * ident["k_Y"] / ident["k_r3"]})
    total = add(T, X2, X3)
    if one_electron:
        scalar = scalar.subs(Ev_inv_r, 0)
        total = {k: sp.expand(v.subs(Ev_inv_r, 0)) for k, v in total.items()}
    return scalar, X3, total


def one_electron(log):
    """The same steps for one electron (V = -Z/r, Q = -(1/4) Z/r, Q' = 2 Z/r), done symbolically.
    Named operators: pi Z delta(r), E0^2 Z/r, E0 Z^2/r^2, [Z/r]^3, [Z^2/r^4], Y1(1e) = E0 Z^2/r^2 - (1/2) p Z^2/r^2 p."""
    s = sp.Symbol("s")  # [1/r]_eps
    Vs, Qs, Qps = -Z * s, -Z * s / 4, 2 * Z * s
    # <Q>, <Q'> by the virial theorem <V> = 2 E0, i.e. <Z/r> = -2 E0
    expQ, expQp = sp.Rational(-1, 4) * (-2 * E0), 2 * (-2 * E0)
    X1 = E4 * expQp
    third = {"pi Z delta(r)": 4 * (expQ - Qs.subs(s, 0))}          # (<Q> - Q) 4 pi Z delta, delta [1/r] = 0
    # X2 = (1/2) nabla Q . nabla Q' = (1/2)(-1/4)(2) [nabla(Z/r)]^2
    X2 = {"[Z^2/r^4]": sp.Rational(1, 2) * sp.Rational(-1, 4) * 2}
    # X3 = (1/8)<p^4 Q'> - (pi Z/2)<delta Q'>: (1/8)(4 <(E0 - V)^2 Q'> - 2 <nabla V . nabla Q'>), no p1^2 p2^2 term
    ev = sp.expand(sp.Rational(4, 8) * (E0 - Vs) ** 2 * Qps)
    X3 = {"E0^2 Z/r": ev.coeff(s, 1) / (E0**2 * Z), "E0 Z^2/r^2": ev.coeff(s, 2) / (E0 * Z**2),
          "[Z/r]^3": ev.coeff(s, 3) / Z**3}
    # nabla V . nabla Q' = (Z r/r^3).(-2 Z r/r^3) = -2 [Z^2/r^4]
    X3["[Z^2/r^4]"] = sp.Rational(-2, 8) * (-2)
    darwin = sp.Rational(-1, 2) * Qps.subs(s, 0)                    # -(pi Z/2) delta Q' = 0
    assert darwin == 0
    # [Z/r]^3 = -(1/2)[Z^2/r^4] - Y1(1e) (part D with electron 2 absent)
    c3 = X3.pop("[Z/r]^3")
    X3["[Z^2/r^4]"] += -c3 / 2
    X3["Y1(1e)"] = -c3
    tot = dict(third)
    for k, v in list(X2.items()) + list(X3.items()):
        tot[k] = tot.get(k, 0) + v
    # Y1(1e) = E0 Z^2/r^2 - (1/2) p Z^2/r^2 p, expanded
    y = tot.pop("Y1(1e)")
    tot["E0 Z^2/r^2"] = tot.get("E0 Z^2/r^2", 0) + y
    tot["p Z^2/r^2 p"] = y * sp.Rational(-1, 2)
    tot = {k: sp.expand(v) for k, v in tot.items() if sp.expand(v) != 0}
    log(f"G.  one electron, done separately: X1 = {X1}; leftover {tot}")
    return X1, tot


def main():
    t0 = time.time()
    lines = []

    def log(s):
        print(s)
        lines.append(s)
        sys.stdout.flush()

    log("W5 stage D3, part 2b: X3, the Y1 identity, and the first-order leftover of the second-order terms (exact, SymPy)")
    log("Nothing here is compared with a printed helium coefficient; compare_d3c.py does that after this output is pushed.")
    log("")
    pts = d3.exact_points()
    d3json = json.loads((HERE / "d3_second_order.json").read_text())
    r4json = json.loads((HERE / "d3_ddim_r4.json").read_text())
    X3a, chk_a = part_a(pts, log)
    X3b = part_b(log)
    X3c, chk_c = part_c(pts, log)
    ident, chk_d = part_d(pts, log)
    log("")
    scalar, X3, total = assemble(d3json, X3a, X3b, X3c, ident, log)
    log(f"E.  X3 per electron (+(1<->2)), with [Z/r1]^3_eps traded by part D: {X3}")
    log(f"    X1 = {scalar}  (from D3 part 1)")
    log(f"    X1 + X2 + X3 + third term, per electron (+(1<->2)):")
    for k in OPS:
        if k in total:
            log(f"      {str(total[k]):<22} {k}")
    ee = total.get("Z r1.r/(r1^3 r^3)", 0)
    log(f"    electron-electron gradient terms (X2's and X3's): sum {ee}; [Z/r1]^3_eps left: {total.get('[Z/r1]^3_eps', 0)}")
    cR4 = total["[Z^2/r1^4]_eps"]
    log(f"    total coefficient of [Z^2/r1^4]_eps: {cR4} (X2: {d3json['C_first_order_leftovers']['X2']['Z^2/r1^4 + Z^2/r2^4']},"
        f" X3: {X3.get('[Z^2/r1^4]_eps', 0)})")
    # F. conversion for E_VP with D3 part 2a: [Z^2/r^4]_eps = Z^2/r^4 + (D_pole/eps + X_L[2]) Z^2 pi Z delta, + shift ln alpha
    D_pole = sp.Rational(r4json["D_pole"])
    X_L2 = sp.Rational(r4json["X_L"]["2"])
    shift = sp.Rational(r4json["unit_change_shift"].split()[0])
    assert r4json["L_without_ln4pi_and_gamma"] == [2]
    dcoef = sp.expand(cR4 * (D_pole / eps + X_L2 + shift * sp.log(alpha)))
    vp3d = dict(total)
    vp3d.pop("[Z^2/r1^4]_eps")
    vp3d["Z^2/r1^4 (cutoff)"] = cR4
    vp3d["Z^2 pi Z delta(r1)"] = dcoef
    log(f"F.  for E_VP, [Z^2/r1^4]_eps -> Z^2/r1^4 (cutoff) + (({D_pole})/eps + {X_L2} + {shift} ln alpha) Z^2 pi Z delta(r1)"
        f" (d3_ddim_r4.json, two loop factors): the delta coefficient gains Z^2 ({dcoef}); compare the d3_ddim_r4 value"
        f" with c_X2 read: {r4json['E_sec_delta_coefficient_from_cX2']}")
    same = sp.simplify(dcoef - sp.sympify(r4json["E_sec_delta_coefficient_from_cX2"], locals={"epsilon": eps, "alpha": alpha})) == 0
    log(f"    equal to part 2a's value, which had used the coefficient -1/4 partly from reading: {same}")
    log("")
    # G. one electron
    X1_1e, tot_1e = one_electron(log)
    # the helium result with electron 2 and the electron-electron terms dropped
    red = {}
    for k, v in total.items():
        v1 = sp.expand(v.subs(Ev_inv_r, 0))
        if k == "pi Z delta(r1)":
            red["pi Z delta(r)"] = v1
        elif k == "u1^2 Z/r1":
            red["E0^2 Z/r"] = red.get("E0^2 Z/r", 0) + v1          # u1 -> E0
        elif k == "u1 Z^2/r1^2":
            red["E0 Z^2/r^2"] = red.get("E0 Z^2/r^2", 0) + v1
        elif k == "Y1":                                             # Y1 -> E0 Z^2/r^2 - (1/2) p Z^2/r^2 p
            red["E0 Z^2/r^2"] = red.get("E0 Z^2/r^2", 0) + v1
            red["p Z^2/r^2 p"] = red.get("p Z^2/r^2 p", 0) - v1 / 2
        elif k == "[Z^2/r1^4]_eps":
            red["[Z^2/r^4]"] = v1
        # pi Z delta(r1)/r2, p1^2 (Z/r1) p2^2, the Breit term and the gradient term involve electron 2: dropped
    red = {k: sp.expand(v) for k, v in red.items() if sp.expand(v) != 0}
    same_1e = set(red) == set(tot_1e) and all(sp.expand(red[k] - tot_1e[k]) == 0 for k in red) \
        and sp.expand(scalar.subs(Ev_inv_r, 0) - X1_1e) == 0
    log(f"    the helium leftover with electron 2 and the electron-electron terms dropped: {red}; equal: {same_1e}")
    assert same and same_1e and ee == 0
    log("")
    log(f"Runtime {time.time() - t0:.0f} s; sympy {sp.__version__}")
    res = {
        "stage": "D3 part 2b",
        "notation": "per electron, '+ (1<->2)' implied; u1 = E0 + Z/r2 - 1/r; Y1 = (E0 + Z/r2 - 1/r - p2^2/2) Z^2/r1^2"
                    " - (1/2) p1 (Z^2/r1^2) p1; X^ij = (delta^ij + r^i r^j/r^2)/r; Ev_inv_r = <1/r>, E4 = E^(4);"
                    " atomic units, alpha pulled out; triplet states",
        "X3": {k: str(v) for k, v in X3.items()},
        "Y1_identity": {"[Z/r1]^3_eps coefficient": str(ident["k_r3"]), "Y1 coefficient": str(ident["k_Y"]),
                        "form": "<[Z^2/r1^4]_eps> = k_r3 <[Z/r1]^3_eps> + k_Y <Y1>"},
        "X1": str(scalar),
        "leftover_d_dim": {k: str(total[k]) for k in OPS if k in total},
        "coefficient_of_Z2_r4_eps": str(cR4),
        "leftover_3d_VP": {k: str(v) for k, v in vp3d.items()},
        "VP_delta_coefficient_from_Z2_r4": str(dcoef),
        "one_electron": {"X1": str(X1_1e), "leftover_d_dim": {k: str(v) for k, v in tot_1e.items()},
                         "equals_helium_reduced": same_1e,
                         "notation": "pi Z delta(r), E0^2 Z/r, E0 Z^2/r^2, p Z^2/r^2 p, [Z^2/r^4] (d-dimensional)"},
        "checks": {"part_A": chk_a, "part_C": chk_c, "part_D": chk_d, "ee_gradient_sum": str(ee),
                   "delta_coefficient_equals_part_2a": same, "exact_points": len(pts) + 1},
    }
    (HERE / "d3_x3.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
    (HERE / "d3_x3_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
