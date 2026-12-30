"""W5 stage D10, part 3: the bound-state form of the dressed Coulomb line's q0^2 (E_VP, electron-electron).

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D10; NOTES 29f item 2).

The question. Stage D10 part 1 (d10_vp_gauge.py, NOTES 29b-29c) found that E_VP's electron-electron
kernel in Coulomb gauge equals stage D8's Feynman-gauge kernel identically when the dressed Coulomb
line's q0^2 is the product q01 q02 of the energies exchanged at the two vertices (its prescription
(c)), and that it differs off the energy shell with the other three prescriptions. Part 1 did not
derive which form a bound state gives. This script derives it with time-ordered (old-fashioned)
perturbation theory in Coulomb gauge, with the atomic Hamiltonian H0 in the intermediate states.

What is derived here, in exact arithmetic (SymPy), with no printed coefficient:

  1. The two time orderings of the dressed Coulomb line are the Kallen-Lehmann representation.
     In Coulomb gauge the Coulomb interaction is instantaneous. Its vacuum-polarization correction
     is second order in it, with a pair state in between, created at one electron's Coulomb vertex
     and absorbed at the other's, in either order. For pair states of total momentum q and
     invariant mass squared s (energy E_s = sqrt(|q|^2 + s)), with weight w_s, the two orderings
     give w_s [1/(nu_1 - E_s) + 1/(nu_2 - E_s)], where nu is the initial energy minus the
     electrons' energy in between. For free on-shell electrons nu_1 = -q0 and nu_2 = +q0.
     Checks: with w_s = |q|^2 rho(s)/(2 E_s) the sum is |q|^2 rho(s)/(t - s), t = q0^2 - |q|^2,
     the integrand of Pi^00 = |q|^2 Pihat(t) with Pihat(t) = int ds rho(s)/(t - s) (unsubtracted;
     the subtraction constant does not depend on q0); it is even in q0; its q0^2 coefficient is
     -2 w_s/E_s^3. With D8's one-loop spectral function (rho = (alpha/pi) u, D8's u and moments)
     the q0^2 coefficient of D_00 Pi^00 D_00 = Pi^00/|q|^4 is (alpha/pi)(-m1/|q|^2 + 2 m2 + O(|q|^2)),
     which is what part 1's Coulomb form F(t)(1 - q0^2/|q|^2) gives.
  2. In the bound state the electrons between the two vertices evolve with H0. So 1/(nu - E_s)
     becomes the resolvent R_s = (E0 - H0 - E_s)^(-1) between the vertices V1 = exp(i q.r1) and
     V2 = exp(-i q.r2), in the expectation value in an eigenstate psi of H0 (H0 psi = E0 psi):
     ordering 1 gives <V2 R_s V1>, ordering 2 gives <V1 R_s V2>. R_s is expanded in (E0 - H0)/E_s:
     R_s = -1/E_s - (E0 - H0)/E_s^2 - (E0 - H0)^2/E_s^3 - ... . Exact identities of the expectation
     value (noncommutative algebra; H0 next to psi on either side is replaced by E0):
       (I1) <V2 (E0 - H0) V1> + <V1 (E0 - H0) V2> = -<[V2, [H0, V1]]>;
       (I2) <V2 (E0 - H0)^2 V1> = -<[H0, V2] [H0, V1]>;
       (I3) <V1 (E0 - H0)^2 V2> = -<[H0, V1] [H0, V2]>.
  3. The operators, on a generic function of r1 and r2, for H0 = (p1^2 + p2^2)/2 + W(r1, r2) with
     W any multiplicative potential (the nucleus and the electron-electron Coulomb potential):
       [V2, [H0, V1]] = 0 identically, so the first-order (odd) term vanishes. This term is not
       small: it is of the same order as the leading Uehling term after charge renormalization
       (|q|^2 nu against |q|^4, with nu ~ |q|^2 in atomic counting), so its exact cancellation
       between the two orderings matters;
       [H0, V1] = V1 (q.p1 + q^2/2) and [H0, V2] = -V2 (q.p2 - q^2/2), because W commutes with V1
       and V2: the commutators are the free kinetic ones. On plane waves they are q01 V1 and
       -q02 V2, with q01 = (p1 + q)^2/2 - p1^2/2 (gained by electron 1) and
       q02 = p2^2/2 - (p2 - q)^2/2 (lost by electron 2): part 1's q01 and q02 at their leading
       order, which is all that enters its q0^2 term (checked with part 1's own function).
     So the bound-state second-order term is -(w_s/E_s^3) 2 q01 q02, the covariant -(w_s/E_s^3) 2 q0^2
     with q0^2 -> q01 q02: prescription (c), exactly, at this order.
     Not prescription (a): the bound-state double commutator [H0, [H0, V1]] is the free one plus a
     force term i V1 q.grad_1 W, so a free kernel q01^2 would miss it (checked).
     The momentum-dependent parts of the vertices (the spin-orbit term of the charge density,
     modelled as V_a = exp(+-i q.r_a)(1 + b_a c_a.p_a)) give [V2, [H0, V1]] =
     b1 b2 exp(i q.(r1 - r2)) (c1.grad_1)(c2.grad_2) W: both vertices' small coefficients at once,
     relative order alpha^4 or smaller against the terms kept (a counting, not a computation).
     The third order in (E0 - H0)/E_s is odd and the fourth is q0^4: both beyond this order.
  4. With part 1's stored result: prescription (c) makes the Coulomb-gauge kernel equal to D8's
     Feynman-gauge kernel identically (d10_vp_gauge.json), so the triplet coefficient of
     <p delta^3(r) p> from a bound-state treatment in Coulomb gauge is part 1's 26/63.

Scope and limits: the Coulomb line's q0 dependence only. The transverse part of the dressed
propagator is already of relative order alpha^2, and its local form is part 1's; retardation
corrections to it are of relative order alpha^4. The pair's own Coulomb interactions with the
nucleus and the electrons are higher order in Z alpha (Wichmann-Kroll type) and are not included.
E_9 (part 2) is not covered: its q0 dependence sits in a hard loop at one vertex, not on the line,
so the same argument does not apply directly (NOTES 30).

Negative controls: (i) without the eigenstate rule the identities (I1) to (I3) fail; (ii) a
momentum-dependent term in H0 (the negative control of part 1) makes [V2, [H0, V1]] nonzero;
(iii) the free kernels q01^2 and ((q01 + q02)/2)^2 differ from q01 q02 off the shell.

Units: m = 1. Output: helium/w5/d10_vp_boundstate.json and d10_vp_boundstate_output.txt.
Run: python helium/w5/d10_vp_boundstate.py
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import d8_vp_lowenergy as d8  # noqa: E402
import d10_vp_gauge as d10  # noqa: E402

CHECKS = []


def check(name, ok):
    CHECKS.append((name, bool(ok)))
    if not ok:
        raise AssertionError(f"check failed: {name}")


# ------------------------------------------------------------------------------------------------
# 1. Time orderings and the Kallen-Lehmann representation


def spectral_part():
    w, E, q0, s, Q, rho = sp.symbols("w E q0 s Q rho", positive=True)
    nu = sp.Symbol("nu")
    g = w / (nu - E)
    pair_sum = g.subs(nu, -q0) + g.subs(nu, q0)
    covariant = Q ** 2 * rho / (q0 ** 2 - Q ** 2 - s)
    sub = {w: Q ** 2 * rho / (2 * E)}
    ok_kl = sp.simplify(pair_sum.subs(sub).subs(E, sp.sqrt(Q ** 2 + s)) - covariant) == 0
    check("two time orderings = Kallen-Lehmann integrand of Pi^00 = |q|^2 Pihat(t)", ok_kl)
    ser = sp.series(pair_sum, q0, 0, 5).removeO()
    c = [sp.simplify(ser.coeff(q0, k)) for k in range(5)]
    check("pair sum is even in q0 (q0^1, q0^3 coefficients 0)", c[1] == 0 and c[3] == 0)
    check("q0^0 coefficient -2 w/E", sp.simplify(c[0] + 2 * w / E) == 0)
    check("q0^2 coefficient -2 w/E^3", sp.simplify(c[2] + 2 * w / E ** 3) == 0)
    gser = sp.series(g, nu, 0, 3).removeO()
    gk = [sp.simplify(gser.coeff(nu, k)) for k in range(3)]
    check("g(nu) = w/(nu - E): g0 = -w/E, g1 = -w/E^2, g2 = -w/E^3",
          [sp.simplify(gk[k] + w / E ** (k + 1)) for k in range(3)] == [0, 0, 0])
    # resolvent expansion used in part 2 (commutative in nu): (nu - E) * (-sum nu^n/E^(n+1)) = 1 - (nu/E)^3
    trunc = -sum(nu ** n / E ** (n + 1) for n in range(3))
    check("resolvent series: (nu - E)(-1/E - nu/E^2 - nu^2/E^3) = 1 - (nu/E)^3",
          sp.expand((nu - E) * trunc - 1 + (nu / E) ** 3) == 0)
    # tie to D8's spectral function: q0^2 coefficient of Pi^00/|q|^4, per unit (alpha/pi)
    m1, m2 = d8.uehling_moments(2)
    st = sp.symbols("t", positive=True)
    u = sp.Rational(1, 3) * sp.sqrt(1 - 4 / st) * (1 + 2 / st)
    # [q0^2] of Pi^00 = |q|^2 int ds rho/(q0^2 - |q|^2 - s)  is  -|q|^2 int ds rho/(|q|^2 + s)^2;
    # expand 1/(Q^2 + s)^2 = 1/s^2 - 2 Q^2/s^3 + O(Q^4) under the integral (termwise moments)
    mom = [sp.nsimplify(sp.integrate(u / st ** (n + 2), (st, 4, sp.oo))) for n in range(2)]
    check("D8 moments from the same u: int u/s^2 = m1, int u/s^3 = m2", mom == [m1, m2])
    coeff_spectral = sp.expand(-(mom[0] - 2 * Q ** 2 * mom[1]) / Q ** 2)       # Pi^00/|q|^4, [q0^2]
    # part 1's Coulomb form: F(t)(1 - q0^2/|q|^2), F = m1 + m2 t (per alpha/pi), its [q0^2] at q0 -> 0
    t = q0 ** 2 - Q ** 2
    form = sp.expand((m1 + m2 * t) * (1 - q0 ** 2 / Q ** 2))
    coeff_part1 = sp.expand(form.coeff(q0, 2))
    check("[q0^2] of the dressed Coulomb line: spectral form = part 1's F(t)(1 - q0^2/|q|^2) through |q|^0",
          sp.expand(coeff_spectral - coeff_part1) == 0)
    return dict(pair_sum_q0_coefficients=[str(x) for x in c], g_coefficients=[str(x) for x in gk],
                q0sq_coefficient_coulomb_line_per_alpha_over_pi=str(coeff_part1),
                uehling_moments=[str(m1), str(m2)])


# ------------------------------------------------------------------------------------------------
# 2. Expectation-value identities (noncommutative algebra)

H, V1, V2 = sp.symbols("H V1 V2", commutative=False)
E0 = sp.Symbol("E0")


def comm(a, b):
    return a * b - b * a


def ev(expr):
    """<psi| expr |psi> for H psi = E0 psi: in each monomial, H next to psi (at either end) -> E0."""
    expr = sp.expand(expr)
    out = sp.Integer(0)
    for term in sp.Add.make_args(expr):
        c, nc = term.args_cnc()
        coeff = sp.Mul(*c)
        flat = []
        for f in nc:
            if isinstance(f, sp.Pow) and f.exp.is_Integer and f.exp > 0:
                flat += [f.base] * int(f.exp)
            else:
                flat.append(f)
        while flat and flat[0] == H:
            coeff *= E0
            flat.pop(0)
        while flat and flat[-1] == H:
            coeff *= E0
            flat.pop()
        out += coeff * sp.Mul(*flat)
    return sp.expand(out)


def algebra_part():
    nu = E0 - H
    I1 = sp.expand(ev(V2 * nu * V1 + V1 * nu * V2) - ev(-comm(V2, comm(H, V1))))
    I2 = sp.expand(ev(V2 * nu ** 2 * V1) - ev(-comm(H, V2) * comm(H, V1)))
    I3 = sp.expand(ev(V1 * nu ** 2 * V2) - ev(-comm(H, V1) * comm(H, V2)))
    check("(I1) <V2 (E0-H) V1> + <V1 (E0-H) V2> = -<[V2,[H,V1]]>", I1 == 0)
    check("(I2) <V2 (E0-H)^2 V1> = -<[H,V2][H,V1]>", I2 == 0)
    check("(I3) <V1 (E0-H)^2 V2> = -<[H,V1][H,V2]>", I3 == 0)
    # negative control: without the eigenstate rule the operator identities do not hold
    raw = sp.expand(V2 * nu ** 2 * V1 + comm(H, V2) * comm(H, V1))
    check("negative control: (I2) fails as an operator identity (needs H psi = E0 psi)", raw != 0)
    raw1 = sp.expand(V2 * nu * V1 + V1 * nu * V2 + comm(V2, comm(H, V1)))
    check("negative control: (I1) fails as an operator identity", raw1 != 0)
    # also: <V2 (E0-H)^2 V1> = <V2 [H,[H,V1]]> (the double commutator at one vertex)
    I4 = sp.expand(ev(V2 * nu ** 2 * V1) - ev(V2 * comm(H, comm(H, V1))))
    check("<V2 (E0-H)^2 V1> = <V2 [H,[H,V1]]>", I4 == 0)
    return dict(I1="<V2 (E0-H0) V1> + <V1 (E0-H0) V2> = -<[V2,[H0,V1]]>",
                I2="<V2 (E0-H0)^2 V1> = -<[H0,V2][H0,V1]>",
                I3="<V1 (E0-H0)^2 V2> = -<[H0,V1][H0,V2]>",
                I4="<V2 (E0-H0)^2 V1> = <V2 [H0,[H0,V1]]>")


# ------------------------------------------------------------------------------------------------
# 3. The operators on a generic function

X1 = sp.symbols("x1 y1 z1", real=True)
X2 = sp.symbols("x2 y2 z2", real=True)
QV = sp.symbols("kx ky kz", real=True)
PHI = sp.Function("Phi")(*X1, *X2)
W = sp.Function("W")(*X1, *X2)
E1 = sp.exp(sp.I * sum(QV[k] * X1[k] for k in range(3)))
E2 = sp.exp(-sp.I * sum(QV[k] * X2[k] for k in range(3)))
Q2 = sum(c ** 2 for c in QV)


def grad(f, X):
    return [sp.diff(f, c) for c in X]


def H0(g, momentum_dependent=False):
    lap = sum(sp.diff(g, c, 2) for c in X1 + X2)
    extra = 0
    if momentum_dependent:   # negative control only: a p1.p2 term with a position-dependent factor
        extra = -W * sum(sp.diff(g, X1[k], X2[k]) for k in range(3))
    return -lap / 2 + W * g + extra


def vertex(sign, b=0, c=None, X=X1):
    """V = exp(sign i q.r)(1 + b c.p) as an operator on g (p = -i grad over X)."""
    e = E1 if sign > 0 else E2

    def V(g):
        out = g
        if b != 0:
            out = out + b * sum(c[k] * (-sp.I) * sp.diff(g, X[k]) for k in range(3))
        return e * out
    return V


def commH(V, momentum_dependent=False):
    return lambda g: H0(V(g), momentum_dependent) - V(H0(g, momentum_dependent))


def zero(expr):
    return sp.simplify(sp.expand(expr)) == 0


def operator_part():
    V1op, V2op = vertex(+1), vertex(-1, X=X2)
    C1, C2 = commH(V1op), commH(V2op)
    dc = V2op(C1(PHI)) - C1(V2op(PHI))
    check("[V2, [H0, V1]] = 0 for any multiplicative W", zero(dc))
    dc2 = V1op(C2(PHI)) - C2(V1op(PHI))
    check("[V1, [H0, V2]] = 0 for any multiplicative W", zero(dc2))
    p1q = sum(QV[k] * (-sp.I) * sp.diff(PHI, X1[k]) for k in range(3))
    p2q = sum(QV[k] * (-sp.I) * sp.diff(PHI, X2[k]) for k in range(3))
    check("[H0, V1] = V1 (q.p1 + q^2/2): the free kinetic commutator", zero(C1(PHI) - E1 * (p1q + Q2 / 2 * PHI)))
    check("[H0, V2] = -V2 (q.p2 - q^2/2): the free kinetic commutator", zero(C2(PHI) + E2 * (p2q - Q2 / 2 * PHI)))
    check("[H0, V1] and [H0, V2] commute", zero(C2(C1(PHI)) - C1(C2(PHI))))
    # negative control (ii): a momentum-dependent term in H0 breaks the double-commutator identity
    C1m = commH(V1op, momentum_dependent=True)
    dcm = V2op(C1m(PHI)) - C1m(V2op(PHI))
    check("negative control: a momentum-dependent H0 term makes [V2, [H0, V1]] nonzero", not zero(dcm))
    # the double commutator at one vertex is the free one plus a force term
    T = lambda g: -sum(sp.diff(g, cc, 2) for cc in X1 + X2) / 2        # noqa: E731
    CT1 = lambda g: T(V1op(g)) - V1op(T(g))                              # noqa: E731
    dd_bound = H0(C1(PHI)) - C1(H0(PHI))                                 # [H0,[H0,V1]] acting on PHI
    dd_free = T(CT1(PHI)) - CT1(T(PHI))
    force = sp.I * E1 * sum(QV[k] * sp.diff(W, X1[k]) for k in range(3)) * PHI
    check("[H0,[H0,V1]] = [T,[T,V1]] + i V1 q.grad_1 W (a force term: not the free q01^2)",
          zero(dd_bound - dd_free - force))
    check("the force term is not zero for a generic W", not zero(force))
    # plane waves (W = 0): the commutators are q01 V1 and -q02 V2
    P1 = sp.symbols("p1x p1y p1z", real=True)
    P2 = sp.symbols("p2x p2y p2z", real=True)
    pw = sp.exp(sp.I * sum(P1[k] * X1[k] + P2[k] * X2[k] for k in range(3)))
    q01 = (sum((P1[k] + QV[k]) ** 2 for k in range(3)) - sum(P1[k] ** 2 for k in range(3))) / 2
    q02 = (sum(P2[k] ** 2 for k in range(3)) - sum((P2[k] - QV[k]) ** 2 for k in range(3))) / 2

    def on_pw(op):
        return sp.simplify(sp.expand(op(pw).subs(W, 0).doit() / (E1 * E2 * pw)))
    prod21 = on_pw(lambda g: C2(C1(g)))
    prod12 = on_pw(lambda g: C1(C2(g)))
    check("plane waves: [H0,V2][H0,V1] -> -q01 q02 V1 V2", sp.expand(prod21 + q01 * q02) == 0)
    check("plane waves: [H0,V1][H0,V2] -> -q01 q02 V1 V2", sp.expand(prod12 + q01 * q02) == 0)
    # part 1's q01, q02 (from d10_vp_gauge.energies, on-shell E(p) = sqrt(1 + p^2)) at leading order
    p1, p2, p1f = d8.vec("p1"), d8.vec("p2"), d8.vec("p1f")
    p2f = [p1[k] + p2[k] - p1f[k] for k in range(3)]
    q01_p1 = sp.expand(d10.energies(p1f, 4) - d10.energies(p1, 4)).coeff(d10.ETA, 2)
    q02_p1 = sp.expand(d10.energies(p2, 4) - d10.energies(p2f, 4)).coeff(d10.ETA, 2)
    sub = {P1[k]: p1[k] for k in range(3)}
    sub.update({P2[k]: p2[k] for k in range(3)})
    sub.update({QV[k]: p1f[k] - p1[k] for k in range(3)})
    check("q01 here = part 1's q01 at its leading order (eta^2)", sp.expand(q01.subs(sub) - q01_p1) == 0)
    check("q02 here = part 1's q02 at its leading order (eta^2)", sp.expand(q02.subs(sub) - q02_p1) == 0)
    check("part 1's q01 q02 starts at eta^4 (only the leading orders enter its q0^2 term)",
          sp.expand(d10.trunc((d10.energies(p1f, 4) - d10.energies(p1, 4))
                              * (d10.energies(p2, 4) - d10.energies(p2f, 4)), 3)) == 0)
    # momentum-dependent vertices: the double commutator needs both small coefficients
    b1, b2 = sp.symbols("b1 b2")
    c1 = sp.symbols("c1x c1y c1z")
    c2 = sp.symbols("c2x c2y c2z")
    V1b, V2b = vertex(+1, b1, c1, X1), vertex(-1, b2, c2, X2)
    C1b = commH(V1b)
    dcb = sp.expand(V2b(C1b(PHI)) - C1b(V2b(PHI)))
    want = b1 * b2 * E1 * E2 * sum(c1[i] * c2[j] * sp.diff(W, X1[i], X2[j])
                                   for i in range(3) for j in range(3)) * PHI
    check("momentum-dependent vertices: [V2,[H0,V1]] = b1 b2 e^{iq.(r1-r2)} (c1.grad1)(c2.grad2) W",
          zero(dcb - want))
    check("... which vanishes when either vertex is multiplicative (b1 = 0 or b2 = 0)",
          zero(dcb.subs(b1, 0)) and zero(dcb.subs(b2, 0)))
    dc_pw = on_pw(lambda g: V2op(C1(g)) - C1(V2op(g)))                  # kernel of [V2,[H0,V1]]
    return dict(q01=str(sp.expand(q01)), q02=str(sp.expand(q02)),
                plane_wave_H0V2_H0V1=str(sp.factor(prod21)),
                double_commutator_momentum_dependent_vertices="b1 b2 exp(i q.(r1 - r2)) (c1.grad_1)(c2.grad_2) W",
                force_term="[H0,[H0,V1]] - [T,[T,V1]] = i V1 q.grad_1 W"), \
        dict(q01=q01, q02=q02, prod21=prod21, prod12=prod12, dc=dc_pw)


# ------------------------------------------------------------------------------------------------
# 4. Assembly: the bound-state Coulomb line against the covariant one


def assembly(k):
    """Per spectral line, R = -1/E - nu/E^2 - nu^2/E^3 with nu = E0 - H0, both orderings; each order
    through the identities (I1) to (I3) and the plane-wave kernels computed in operator_part (factor
    V1 V2 taken out): order 1 = -(w/E^2)(-[V2,[H0,V1]]), order 2 = -(w/E^3)(-[H0,V2][H0,V1] - [H0,V1][H0,V2])."""
    q01, q02 = k["q01"], k["q02"]
    w, E, q0 = sp.symbols("w E q0", positive=True)
    order0 = -(w / E) * 2                                   # <V2 V1> + <V1 V2>
    order1 = -(w / E ** 2) * (-k["dc"])                     # (I1)
    order2 = -(w / E ** 3) * (-k["prod21"] - k["prod12"])   # (I2) + (I3)
    check("first order of the two orderings: kernel 0", sp.simplify(order1) == 0)
    bound = sp.expand(order0 + order1 + order2)
    covariant = (-2 * w / E) + (-2 * w / E ** 3) * q0 ** 2
    check("bound state = covariant with q0^2 -> q01 q02 (prescription (c))",
          sp.expand(bound - covariant.subs(q0 ** 2, q01 * q02)) == 0)
    # negative control (iii): other prescriptions as free kernels differ off the shell
    for name, v in (("(a) q01^2", q01 ** 2), ("(b) q02^2", q02 ** 2), ("(d) ((q01+q02)/2)^2", ((q01 + q02) / 2) ** 2)):
        d = sp.expand(covariant.subs(q0 ** 2, v) - bound)
        check(f"negative control: prescription {name} as a free kernel differs from the bound state off the shell",
              d != 0)
        # ... but agrees on the shell, q01 = q02
        P1s = sp.symbols("p1x p1y p1z", real=True)
        P2s = sp.symbols("p2x p2y p2z", real=True)
        on_shell = sp.solve(sp.expand(q01 - q02), P1s[0], dict=True)
        ok = all(sp.simplify(d.subs(sol)) == 0 for sol in on_shell) and len(on_shell) > 0
        check(f"... and agrees on the energy shell q01 = q02 ({name})", ok)
    X = sp.expand((bound + 2 * w / E) * E ** 3 / (-2 * w))
    check("bound state = -2 w/E - 2 (w/E^3) X with X = q01 q02", sp.expand(X - q01 * q02) == 0)
    return dict(bound_state_kernel_per_line="-2*w/E - 2*w*X/E**3 with X = q01*q02 (checked)",
                covariant_per_line=str(covariant))


# ------------------------------------------------------------------------------------------------
# 5. With part 1's stored result


def with_part1():
    res = json.loads((HERE / "d10_vp_gauge.json").read_text())
    check("part 1 defines prescription (c) as q0^2 = q01 q02",
          res["prescriptions"]["c"] == "q0^2 = (E(p1') - E(p1)) (E(p2) - E(p2'))")
    check("part 1: with (c) the Coulomb-gauge kernel equals FD identically",
          res["differences_from_FD_at_eta2_times_q2"]["c"]["C"] == "0 identically (off the shell too)")
    check("part 1: Coulomb-gauge triplet coefficient 26/63 = D8's Feynman-gauge one",
          res["coulomb_gauge_pdp_coefficient_alpha2"] == "26/63" == res["feynman_gauge_pdp_coefficient_alpha2_d8"]
          and res["equal"] is True)
    d8res = json.loads((HERE / "d8_vp_lowenergy.json").read_text())
    check("D8's stored Feynman-gauge coefficient is 26/63", d8res["ee_pdp_coefficient_alpha2_total"] == "26/63")
    return dict(coulomb_gauge_bound_state_pdp_coefficient_alpha2=res["coulomb_gauge_pdp_coefficient_alpha2"])


def main(outdir=HERE):
    t0 = time.time()
    lines = []

    def out(x=""):
        print(x)
        lines.append(x)

    out("W5 stage D10 part 3: the bound-state form of the dressed Coulomb line's q0^2 (E_VP, e-e)")
    out("")
    s1 = spectral_part()
    out("1. Time orderings = Kallen-Lehmann representation (per pair state of mass^2 s, weight w, energy E):")
    out("   w [1/(-q0 - E) + 1/(q0 - E)] = |q|^2 rho(s)/(q0^2 - |q|^2 - s) with w = |q|^2 rho/(2E), E^2 = |q|^2 + s")
    out(f"   q0^k coefficients, k = 0..4: {s1['pair_sum_q0_coefficients']}")
    out(f"   g(nu) = w/(nu - E): g0, g1, g2 = {s1['g_coefficients']}")
    out(f"   [q0^2] of Pi^00/|q|^4 per alpha/pi, with D8's u: {s1['q0sq_coefficient_coulomb_line_per_alpha_over_pi']}"
        f" (part 1's F(t)(1 - q0^2/|q|^2); m1, m2 = {s1['uehling_moments']})")
    out("")
    s2 = algebra_part()
    out("2. Expectation-value identities in an eigenstate of H0 (exact, noncommutative algebra):")
    for k in ("I1", "I2", "I3", "I4"):
        out(f"   ({k}) {s2[k]}")
    out("")
    s3, kern = operator_part()
    out("3. The operators (H0 = (p1^2 + p2^2)/2 + W, W multiplicative; V1 = exp(i q.r1), V2 = exp(-i q.r2)):")
    out("   [V2, [H0, V1]] = 0: the first-order term of the two orderings cancels exactly")
    out("   [H0, V1] = V1 (q.p1 + q^2/2), [H0, V2] = -V2 (q.p2 - q^2/2): free kinetic commutators")
    out(f"   on plane waves [H0,V2][H0,V1] = ({s3['plane_wave_H0V2_H0V1']}) V1 V2, with")
    out(f"     q01 = {s3['q01']}")
    out(f"     q02 = {s3['q02']}")
    out(f"   {s3['force_term']}  (so a free q01^2 kernel is not the bound-state value)")
    out(f"   momentum-dependent vertices: [V2,[H0,V1]] = {s3['double_commutator_momentum_dependent_vertices']}")
    out("")
    s4 = assembly(kern)
    out("4. Per pair state, through second order in (E0 - H0)/E:")
    out(f"   bound state: {s4['bound_state_kernel_per_line']}")
    out(f"   covariant:   {s4['covariant_per_line']}")
    out("   equal with q0^2 -> q01 q02 (prescription (c)); (a), (b), (d) as free kernels differ off the shell")
    out("")
    s5 = with_part1()
    out("5. With part 1 (d10_vp_gauge.json): (c) makes the Coulomb-gauge kernel equal to D8's Feynman-gauge one,")
    out(f"   so the bound-state Coulomb-gauge coefficient of alpha^2 <p delta^3(r) p> (triplets) is "
        f"{s5['coulomb_gauge_bound_state_pdp_coefficient_alpha2']}.")
    out("")
    out(f"{len(CHECKS)} checks, all pass.")
    for name, ok in CHECKS:
        out(f"   [{'pass' if ok else 'FAIL'}] {name}")
    out("")
    out(f"time {time.time() - t0:.1f} s")
    result = {
        "stage": "W5 D10 part 3: bound-state form of the dressed Coulomb line's q0^2 (E_VP electron-electron)",
        "time_orderings": s1,
        "identities": s2,
        "operators": s3,
        "assembly": s4,
        "prescription_from_bound_state": "c: q0^2 = q01 q02 (energy gained by electron 1 times energy lost by electron 2)",
        "with_part1": s5,
        "checks": CHECKS,
        "notes": "Exact. Time-ordered perturbation theory in Coulomb gauge, H0 in the intermediate states, "
                 "through second order in (E0 - H0)/E_pair; leading (multiplicative) vertices for the q0-dependent "
                 "terms. Internal: no printed value used or compared.",
    }
    outdir = Path(outdir)
    (outdir / "d10_vp_boundstate.json").write_text(json.dumps(result, indent=1) + "\n")
    (outdir / "d10_vp_boundstate_output.txt").write_text("\n".join(lines[:-1]) + "\n")
    return result


if __name__ == "__main__":
    main()
