"""W5 stage D10, part 4: E_9's photon energy in a bound state (E_SE, the gauge switch of A2's row SE8).

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D10; NOTES 30c and 30f item 2).

The question. Stage D10 part 2 (d10_e9_gauge.py, NOTES 29c2) found that E_9, the exchange of one
photon between the electrons with the form-factor slopes at one vertex, differs between Coulomb and
Feynman gauge by -2 F1p (omega1 omega2 - q0^2)/|q|^2 (both diagrams, J^0 -> 1), with omega1 = P1.q
the energy gained by electron 1 and omega2 = P2.q the energy lost by electron 2 at leading order,
and q0 the photon energy in the slope vertex's t = q0^2 - |q|^2. As free kernels this is 0 only
for q0^2 = q01 q02 (prescription (c)). Part 3 (d10_vp_boundstate.py) showed that a bound state
gives (c) for the vacuum-polarization-dressed Coulomb line. For E_9 the q0 sits in the hard loop
at one vertex, so part 3's argument does not carry over (NOTES 30c). This script settles it for
E_9's first-order energy.

What is derived here, in exact arithmetic (SymPy), with no printed coefficient:

  1. What q0 is at the slope vertex. The hard loop is short-lived on the atomic time scale, so its
     q0 dependence is a time-derivative expansion of the field it absorbs: F1(t) - 1 = F1p t with
     t = q0^2 - |q|^2 means F1p times -(d/dt)^2 + Laplacian (minus the d'Alembertian) of the field
     at the vertex.
     With the slopes at electron 1, the field is electron 2's Coulomb field at a fixed point x,
     A(x) ~ exp(i q.(x - r2))/|q|^2. In the atom its time derivatives are Heisenberg derivatives
     with the atomic H0 = (p1^2 + p2^2)/2 + W (W any multiplicative potential): -d^2/dt^2 A(x) =
     [H0, [H0, A(x)]], so q0^2 V2 -> [H0, [H0, V2]] (V2 = exp(-i q.r2), V1 = exp(i q.r1); checked
     on a generic function: only electron 2's kinetic term acts in the first commutator, and the
     second carries the force on electron 2, -i V2 q.grad_2 W). With the slopes on electron 2,
     q0^2 V1 -> [H0, [H0, V1]].
     The current factors are exact bound-state operators (part 3): omega1 V1 -> [H0, V1] =
     (1/2){q.p1, V1} and omega2 V2 -> -[H0, V2]; so omega1 omega2 V1 V2 -> -[H0, V1][H0, V2].
  2. So Coulomb minus Feynman for E_9, in the atom, is F1p/|q|^2 times
       diagram 1:  V1 [H0, [H0, V2]] + [H0, V1][H0, V2] = [H0, V1 [H0, V2]],
       diagram 2:  [H0, [H0, V1]] V2 + [H0, V1][H0, V2] = [H0, [H0, V1] V2],
     each a commutator with H0 (the Leibniz rule; checked as operators on a generic function).
     The expectation value of a commutator with H0 vanishes in any eigenstate of H0 (exact
     noncommutative algebra, with H0 next to the state replaced by E0). So E_9's first-order energy
     is the same in both gauges, off the energy shell too, and F1p's 1/eps pole multiplies zero.
     In words: the difference is F1p times the total time derivative, along electron 1's motion,
     of the rate of change of electron 2's Coulomb field at electron 1; a stationary state has no
     such average.
  3. The same holds for each of part 2's four prescriptions once its energies are Heisenberg
     derivatives: (a) [H0,[H0,V1]] V2, (b) V1 [H0,[H0,V2]], (c) -[H0,V1][H0,V2] and
     (d) the mean of (a), (b) and twice (c) all have the same expectation value in an eigenstate.
     On plane waves they reduce to part 2's free kernels omega1^2, omega2^2, omega1 omega2 and
     ((omega1 + omega2)/2)^2, and part 2's stored off-shell differences are exactly 2 F1p/|q|^2
     times the plane-wave kernels of [H0, [H0, V1] V2], [H0, V1 [H0, V2]] and
     (1/4)[H0, [H0, V1 V2]] (checked against d10_e9_gauge.json in d = 3 and 4). Their factor
     omega1 - omega2 is the energy that free scattering would fail to conserve.
  4. Why free kernels differ off the shell. A single commutator [H0, V_a] is the free kinetic one
     (W drops out), so (c) is the same as a free kernel and as a Heisenberg form. A double
     commutator is not: [H0, [H0, V2]] = [T, [T, V2]] - i V2 q.grad_2 W. Used as a free kernel in a
     bound state, omega2^2 misses the force term, and its expectation value differs from (c).
  5. An exactly solvable check: two particles in one dimension with W = (x1^2 + x2^2)/2 +
     (3/4)(x1 - x2)^2 (a harmonic "atom" with a harmonic repulsion-like coupling, so W acts between
     the particles and the force on particle 2 depends on particle 1). Its states
     psi_S = exp(-(x1 + x2)^2/4 - (x1 - x2)^2/2) (E0 = 3/2) and the antisymmetric
     psi_A = (x1 - x2) psi_S (E0 = 7/2, the analogue of a spatial triplet) are exact eigenstates.
     For V1 = exp(i q x1), V2 = exp(-i q x2), Gaussian integrals in closed form give, as functions
     of q: <(a)> = <(b)> = <(d)> = <(c)>, nonzero; the free kernel's <V1 [T,[T,V2]]> differs from
     them; in a state that is not an eigenstate the equalities fail (negative control).

Scope and limits: E_9's first-order energy (E_9 is of order m alpha^7 and enters only at first
order). The slope vertex is the local time-derivative expansion of the field (point 1): the
standard NRQED form of a hard loop, taken as the method, not derived here from the off-shell vertex
function; the off-shell parts of that function proportional to the Dirac equation are not computed.
Leading currents J^0 -> 1 and the convection current, as in part 2 (the Pauli-term current has
q.T = 0 and drops out there). The expectation value of each commutator's operator must exist; it
does for these operators (a gradient of a Coulomb-like kernel times a momentum), and in the model.

Units: m = 1. Output: helium/w5/d10_e9_boundstate.json and d10_e9_boundstate_output.txt.
Run: python helium/w5/d10_e9_boundstate.py   (under a minute)
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import d10_vp_boundstate as b3  # noqa: E402  (part 3: the noncommutative algebra and the generic-function operators)

CHECKS = []


def check(name, ok):
    CHECKS.append((name, bool(ok)))
    if not ok:
        raise AssertionError(f"check failed: {name}")


H, V1, V2, comm, ev = b3.H, b3.V1, b3.V2, b3.comm, b3.ev
E0 = b3.E0


# ------------------------------------------------------------------------------------------------
# 1. Expectation values of commutators, and the four prescriptions as Heisenberg forms


def forms_nc():
    """The four prescriptions' q0^2 V1 V2 as Heisenberg forms (noncommutative symbols)."""
    a = comm(H, comm(H, V1)) * V2
    b = V1 * comm(H, comm(H, V2))
    c = -comm(H, V1) * comm(H, V2)
    d = (a + b + 2 * c) / 4
    return dict(a=a, b=b, c=c, d=d)


def algebra_part():
    f = forms_nc()
    cval = ev(f["c"])
    for k in ("a", "b", "d"):
        check(f"<({k})> = <(c)> in an eigenstate of H0 (Heisenberg forms)", sp.expand(ev(f[k]) - cval) == 0)
        check(f"negative control: ({k}) - (c) is not zero as an operator", sp.expand(f[k] - f["c"]) != 0)
    # the differences are commutators with H0 (Leibniz rule; operator identities, no eigenstate rule)
    Ya = comm(H, V1) * V2
    Yb = V1 * comm(H, V2)
    check("(a) - (c) = [H0, [H0,V1] V2] as an operator", sp.expand(f["a"] - f["c"] - comm(H, Ya)) == 0)
    check("(b) - (c) = [H0, V1 [H0,V2]] as an operator", sp.expand(f["b"] - f["c"] - comm(H, Yb)) == 0)
    check("(d) - (c) = (1/4)[H0, [H0, V1 V2]] as an operator",
          sp.expand(f["d"] - f["c"] - comm(H, comm(H, V1 * V2)) / 4) == 0)
    # the eigenstate rule: <[H0, Y]> = 0 for the Y that occur, and for a generic word in H, V1, V2
    for name, Y in (("[H0,V1] V2", Ya), ("V1 [H0,V2]", Yb), ("V1 V2", V1 * V2), ("V1 H0 V2 H0 V1", V1 * H * V2 * H * V1)):
        check(f"<[H0, Y]> = 0 for Y = {name}", ev(comm(H, Y)) == 0)
    check("negative control: [H0, V1 V2] is not zero as an operator", sp.expand(comm(H, V1 * V2)) != 0)
    # the E_9 difference, both diagrams, in the atom: diagram 1 uses (b) (the field is electron 2's),
    # diagram 2 uses (a) (the field is electron 1's); omega1 omega2 V1 V2 -> (c)
    diff_atom = (f["b"] - f["c"]) + (f["a"] - f["c"])
    check("E_9: Coulomb - Feynman in the atom = F1p/|q|^2 [H0, [H0, V1 V2]] (both diagrams)",
          sp.expand(diff_atom - comm(H, comm(H, V1 * V2))) == 0)
    check("E_9: its expectation value in an eigenstate is 0", ev(diff_atom) == 0)
    return dict(
        forms={"a": "[H0,[H0,V1]] V2", "b": "V1 [H0,[H0,V2]]", "c": "-[H0,V1][H0,V2]",
               "d": "((a) + (b) + 2 (c))/4"},
        differences_from_c={"a": "[H0, [H0,V1] V2]", "b": "[H0, V1 [H0,V2]]", "d": "(1/4)[H0, [H0, V1 V2]]"},
        e9_coulomb_minus_feynman_in_the_atom="F1p/|q|^2 [H0, [H0, V1 V2]] (diagram 1: (b) - (c); diagram 2: (a) - (c))",
        expectation_value_in_an_eigenstate="0 for every form's difference from (c)",
    )


# ------------------------------------------------------------------------------------------------
# 2. The operators on a generic function (part 3's apparatus)

X1, X2, QV, PHI, W, EX1, EX2, Q2 = b3.X1, b3.X2, b3.QV, b3.PHI, b3.W, b3.E1, b3.E2, b3.Q2
H0, vertex, commH, zero = b3.H0, b3.vertex, b3.commH, b3.zero
XC = sp.symbols("xc yc zc", real=True)      # a fixed (c-number) point x


def T(g):
    return -sum(sp.diff(g, c, 2) for c in X1 + X2) / 2


def T1(g):
    return -sum(sp.diff(g, c, 2) for c in X1) / 2


def operator_part():
    V1op, V2op = vertex(+1), vertex(-1, X=X2)
    C1, C2 = commH(V1op), commH(V2op)
    # (O1) electron 2's Coulomb mode at a fixed point x: A(x) = exp(i q.x) V2. Its Heisenberg
    # derivative at fixed x is exp(i q.x) [H0, V2]; electron 1's kinetic term does not act on it.
    ax = sp.exp(sp.I * sum(QV[k] * XC[k] for k in range(3)))
    A = lambda g: ax * V2op(g)                                            # noqa: E731
    cA = H0(A(PHI)) - A(H0(PHI))
    check("[H0, A(x)] = exp(i q.x) [H0, V2] at a fixed point x", zero(cA - ax * C2(PHI)))
    check("[p1^2/2, A(x)] = 0 at a fixed point x (only electron 2's motion moves its field there)",
          zero(T1(A(PHI)) - A(T1(PHI))))
    # (O2) the double commutator at vertex 2 carries the force on electron 2
    dd_bound = H0(C2(PHI)) - C2(H0(PHI))
    CT2 = lambda g: T(V2op(g)) - V2op(T(g))                               # noqa: E731
    dd_free = T(CT2(PHI)) - CT2(T(PHI))
    force2 = -sp.I * EX2 * sum(QV[k] * sp.diff(W, X2[k]) for k in range(3)) * PHI
    check("[H0,[H0,V2]] = [T,[T,V2]] - i V2 q.grad_2 W (the force on electron 2)", zero(dd_bound - dd_free - force2))
    check("the force term on electron 2 is not zero for a generic W", not zero(force2))
    # (O3) the current factor at vertex 1 is the Weyl-ordered longitudinal current
    qp1 = lambda g: sum(QV[k] * (-sp.I) * sp.diff(g, X1[k]) for k in range(3))   # noqa: E731
    weyl = (qp1(V1op(PHI)) + V1op(qp1(PHI))) / 2
    check("[H0, V1] = (1/2){q.p1, V1} (the symmetrized convection current along q)", zero(C1(PHI) - weyl))
    # (O4) the Leibniz split of [H0, V1 [H0,V2]]: electron 1's current term and the field's own derivative
    Yb = lambda g: V1op(C2(g))                                            # noqa: E731
    lhs = H0(Yb(PHI)) - Yb(H0(PHI))
    term_current = C1(C2(PHI))
    term_field = V1op(dd_bound)
    check("[H0, V1 [H0,V2]] = [H0,V1][H0,V2] + V1 [H0,[H0,V2]] on a generic function", zero(lhs - term_current - term_field))
    # the electron-1 part of that commutator is only the current term: [p1^2/2, V1 [H0,V2]] = [H0,V1][H0,V2]
    check("... where [p1^2/2, V1 [H0,V2]] = [H0,V1][H0,V2] (the motion of electron 1 along the field)",
          zero(T1(Yb(PHI)) - Yb(T1(PHI)) - term_current))
    Ya = lambda g: C1(V2op(g))                                            # noqa: E731
    lhs_a = H0(Ya(PHI)) - Ya(H0(PHI))
    dd1 = H0(C1(PHI)) - C1(H0(PHI))
    check("[H0, [H0,V1] V2] = [H0,[H0,V1]] V2 + [H0,V1][H0,V2] on a generic function",
          zero(lhs_a - V2op(dd1) - C1(C2(PHI))))
    # (O5) plane waves (W = 0): the four forms' kernels are part 2's free kernels
    P1 = sp.symbols("p1x p1y p1z", real=True)
    P2 = sp.symbols("p2x p2y p2z", real=True)
    pw = sp.exp(sp.I * sum(P1[k] * X1[k] + P2[k] * X2[k] for k in range(3)))
    om1 = sum(P1[k] * QV[k] for k in range(3)) + Q2 / 2       # (p1 + q)^2/2 - p1^2/2 = P1.q
    om2 = sum(P2[k] * QV[k] for k in range(3)) - Q2 / 2       # p2^2/2 - (p2 - q)^2/2 = P2.q

    def on_pw(op):
        return sp.expand(sp.simplify(op(pw).subs(W, 0).doit() / (EX1 * EX2 * pw)))
    ka = on_pw(lambda g: V2op(H0(C1(g)) - C1(H0(g))))           # V2 commutes with [H0,[H0,V1]] (multiplicative W)
    kb = on_pw(lambda g: V1op(H0(C2(g)) - C2(H0(g))))
    kc = on_pw(lambda g: -C1(C2(g)))
    kd = sp.expand((ka + kb + 2 * kc) / 4)
    check("plane waves: (a) -> omega1^2", sp.expand(ka - om1 ** 2) == 0)
    check("plane waves: (b) -> omega2^2", sp.expand(kb - om2 ** 2) == 0)
    check("plane waves: (c) -> omega1 omega2", sp.expand(kc - om1 * om2) == 0)
    check("plane waves: (d) -> ((omega1 + omega2)/2)^2", sp.expand(kd - ((om1 + om2) / 2) ** 2) == 0)
    # [H0, Y] on plane waves = (E_final - E_initial) Y, with E_final - E_initial = omega1 - omega2
    kYa = on_pw(lambda g: C1(V2op(g)))
    kcomm_a = on_pw(lambda g: H0(C1(V2op(g))) - C1(V2op(H0(g))))
    check("plane waves: [H0, Y] = (omega1 - omega2) Y for Y = [H0,V1] V2 (the energy free scattering fails to conserve)",
          sp.expand(kcomm_a - (om1 - om2) * kYa) == 0)
    # check that V2 commutes with [H0,[H0,V1]] (used above for (a)'s ordering)
    check("V2 commutes with [H0,[H0,V1]] for multiplicative W",
          zero(V2op(H0(C1(PHI)) - C1(H0(PHI))) - (H0(C1(V2op(PHI))) - C1(H0(V2op(PHI))))))
    return dict(
        heisenberg_field_derivative="[H0, A(x)] = exp(i q.x) [H0, V2]; [p1^2/2, A(x)] = 0",
        force_term_vertex2="[H0,[H0,V2]] - [T,[T,V2]] = -i V2 q.grad_2 W",
        current_vertex1="[H0, V1] = (1/2){q.p1, V1}",
        leibniz="[H0, V1 [H0,V2]] = [H0,V1][H0,V2] + V1 [H0,[H0,V2]]",
        plane_wave_kernels={"a": "omega1^2", "b": "omega2^2", "c": "omega1 omega2", "d": "((omega1 + omega2)/2)^2"},
        omega1=str(om1), omega2=str(om2),
    ), dict(om1=om1, om2=om2, P1=P1, P2=P2)


# ------------------------------------------------------------------------------------------------
# 3. Part 2's stored differences are plane-wave kernels of commutators with H0


def with_part2(k):
    res = json.loads((HERE / "d10_e9_gauge.json").read_text())
    check("part 2 defines (a) q0 = q01, (b) q0 = q02, (c) q0^2 = q01 q02, (d) the mean",
          res["prescriptions"]["a"] == "q0 = E(p1') - E(p1)" and res["prescriptions"]["b"] == "q0 = E(p2) - E(p2')"
          and res["prescriptions"]["c"] == "q0^2 = (E(p1') - E(p1)) (E(p2) - E(p2'))")
    out = {}
    F1p = sp.Symbol("F1p")
    for dstr in ("3", "4"):
        dd = int(dstr)
        rows = res["coulomb_minus_feynman_times_q2_at_eta2"][dstr]
        check(f"part 2, d = {dd}: (c) is 0 identically", rows["c"].startswith("0 identically"))
        P1 = sp.symbols(" ".join(f"P1_{i}" for i in range(dd)))
        P2 = sp.symbols(" ".join(f"P2_{i}" for i in range(dd)))
        qs = sp.symbols(" ".join(f"q{i}" for i in range(dd)))
        loc = {str(s): s for s in (*P1, *P2, *qs)}
        loc["F1p"] = F1p
        w1 = sum(P1[i] * qs[i] for i in range(dd))
        w2 = sum(P2[i] * qs[i] for i in range(dd))
        # kernels of Y, of [H0, Y] on plane waves ((omega1 - omega2) Y), per form
        comm_kernels = {"a": (w1 - w2) * w1,                # [H0, [H0,V1] V2]
                        "b": (w1 - w2) * (-w2),             # [H0, V1 [H0,V2]]
                        "d": (w1 - w2) * (w1 - w2) / 4}     # (1/4)[H0, [H0, V1 V2]]
        rowout = {}
        for p in ("a", "b", "d"):
            expr_s = rows[p].split(" / |q|^2")[0]
            stored = sp.sympify(expr_s, locals=loc)
            # part 2: Coulomb - Feynman = -2 F1p (omega1 omega2 - q0^2)/|q|^2 -> 2 F1p ((form) - (c))
            ok = sp.expand(stored - 2 * F1p * comm_kernels[p]) == 0
            check(f"part 2, d = {dd}, ({p}): stored difference = 2 F1p x plane-wave kernel of a commutator with H0", ok)
            rowout[p] = "2 F1p/|q|^2 x kernel of " + {"a": "[H0, [H0,V1] V2]", "b": "[H0, V1 [H0,V2]]",
                                                       "d": "(1/4)[H0, [H0, V1 V2]]"}[p]
        out[dstr] = rowout
    # the leading-order omegas of part 2's variables are this script's (P1 = p1 + q/2, P2 = p2 - q/2)
    om1, om2, P1s, P2s = k["om1"], k["om2"], k["P1"], k["P2"]
    Pv1 = [P1s[i] + QV[i] / 2 for i in range(3)]
    Pv2 = [P2s[i] - QV[i] / 2 for i in range(3)]
    check("omega1 = (p1 + q/2).q and omega2 = (p2 - q/2).q: part 2's P1.q and P2.q",
          sp.expand(om1 - sum(Pv1[i] * QV[i] for i in range(3))) == 0
          and sp.expand(om2 - sum(Pv2[i] * QV[i] for i in range(3))) == 0)
    return out


# ------------------------------------------------------------------------------------------------
# 4. An exactly solvable model: two particles in one dimension with a two-body harmonic W

x1, x2, q = sp.symbols("x1 x2 q", real=True)
J1, J2 = sp.symbols("J1 J2")
WM = (x1 ** 2 + x2 ** 2) / 2 + sp.Rational(3, 4) * (x1 - x2) ** 2
GAUSS = sp.exp(-(x1 + x2) ** 2 / 4 - (x1 - x2) ** 2 / 2)


def Hm(g, w=WM):
    return -(sp.diff(g, x1, 2) + sp.diff(g, x2, 2)) / 2 + w * g


def Tm(g):
    return -(sp.diff(g, x1, 2) + sp.diff(g, x2, 2)) / 2


V1m = lambda g: sp.exp(sp.I * q * x1) * g          # noqa: E731
V2m = lambda g: sp.exp(-sp.I * q * x2) * g         # noqa: E731


def cm(Hop, V):
    return lambda g: Hop(V(g)) - V(Hop(g))


def gaussian_ev(poly_psi, op, gauss=GAUSS):
    """<psi|op|psi>/<psi|psi> for psi = poly_psi * gauss (real), op containing exp(i q (x1 - x2)) once.

    The integrand is a polynomial times exp(-x.A.x + J.x) with J = (i q, -i q); the integral of
    x1^a x2^b exp(-x.A.x + J.x) is d^a/dJ1^a d^b/dJ2^b of pi/sqrt(det A) exp(J.A^-1.J/4)."""
    psi = poly_psi * gauss
    phase = sp.exp(sp.I * q * (x1 - x2))
    opsi = op(psi)
    ratio = sp.expand(sp.simplify(opsi / (gauss * phase)))
    integrand_poly = sp.expand(poly_psi * ratio)
    check_poly = sp.Poly(integrand_poly, x1, x2)
    # quadratic form of gauss^2: exp(-x.A.x)
    expo = sp.expand(-2 * sp.log(gauss).expand(force=True))
    A = sp.Matrix([[expo.coeff(x1, 2), expo.coeff(x1, 1).coeff(x2, 1) / 2],
                   [expo.coeff(x1, 1).coeff(x2, 1) / 2, expo.coeff(x2, 2)]])
    Ainv = A.inv()
    Jv = sp.Matrix([J1, J2])
    gen = sp.pi / sp.sqrt(A.det()) * sp.exp((Jv.T * Ainv * Jv)[0, 0] / 4)

    def moment(gfun, poly):
        tot = 0
        for (a, b), c in poly.terms():
            tot += c * sp.diff(gfun, J1, a, J2, b)
        return tot
    num = moment(gen, check_poly).subs({J1: sp.I * q, J2: -sp.I * q})
    den = moment(gen, sp.Poly(sp.expand(poly_psi ** 2), x1, x2)).subs({J1: 0, J2: 0})
    return sp.simplify(sp.expand(num / den))


def model_part():
    out = {}
    states = (("psi_S (symmetric, E0 = 3/2)", sp.Integer(1), sp.Rational(3, 2)),
              ("psi_A = (x1 - x2) psi_S (antisymmetric, E0 = 7/2)", x1 - x2, sp.Rational(7, 2)))
    C1m, C2m = cm(Hm, V1m), cm(Hm, V2m)
    DD1 = lambda g: Hm(C1m(g)) - C1m(Hm(g))            # noqa: E731
    DD2 = lambda g: Hm(C2m(g)) - C2m(Hm(g))            # noqa: E731
    CT2 = cm(Tm, V2m)
    DT2 = lambda g: Tm(CT2(g)) - CT2(Tm(g))            # noqa: E731
    forms = {
        "a": lambda g: V2m(DD1(g)),
        "b": lambda g: V1m(DD2(g)),
        "c": lambda g: -C1m(C2m(g)),
    }
    for label, poly, Eexp in states:
        psi = poly * GAUSS
        check(f"model: {label} is an eigenstate", sp.simplify(Hm(psi) - Eexp * psi) == 0)
        vals = {k: gaussian_ev(poly, f) for k, f in forms.items()}
        vals["d"] = sp.simplify((vals["a"] + vals["b"] + 2 * vals["c"]) / 4)
        for k in ("a", "b", "d"):
            check(f"model, {label}: <({k})> = <(c)> exactly, as functions of q", sp.simplify(vals[k] - vals["c"]) == 0)
        check(f"model, {label}: <(c)> is not zero", sp.simplify(vals["c"]) != 0)
        free_b = gaussian_ev(poly, lambda g: V1m(DT2(g)))
        check(f"model, {label}: the free kernel <V1 [T,[T,V2]]> differs from <(c)> (the force term)",
              sp.simplify(free_b - vals["c"]) != 0)
        out[label] = {"<(c)> = <(a)> = <(b)> = <(d)>": str(sp.factor(vals["c"])),
                      "free kernel <V1 [T,[T,V2]]>": str(sp.factor(free_b)),
                      "free minus bound": str(sp.factor(sp.simplify(free_b - vals["c"])))}
    # negative control: (1 + x1) psi_S mixes eigenstates of different energies, so it is not one.
    # (A product Gaussian exp(-x1^2 - x2^2) was tried first: it is not an eigenstate either, but its
    # symmetry makes these particular commutators average to zero, so it does not test the rule.)
    poly_ne = 1 + x1
    psi_ne = poly_ne * GAUSS
    check("model: (1 + x1) psi_S is not an eigenstate", sp.simplify(Hm(psi_ne) / psi_ne).free_symbols != set())
    va = gaussian_ev(poly_ne, forms["b"])
    vc = gaussian_ev(poly_ne, forms["c"])
    check("negative control: in a non-eigenstate <(b)> differs from <(c)>", sp.simplify(va - vc) != 0)
    out["negative control, (1 + x1) psi_S (not an eigenstate)"] = {"<(b)> - <(c)>": str(sp.factor(sp.simplify(va - vc)))}
    return out


# ------------------------------------------------------------------------------------------------


def main(outdir=HERE):
    t0 = time.time()
    lines = []

    def out(x=""):
        print(x)
        lines.append(x)

    out("W5 stage D10 part 4: E_9's photon energy in a bound state (the gauge switch of SE8)")
    out("")
    s1 = algebra_part()
    out("1. The four prescriptions as Heisenberg forms of q0^2 V1 V2 (V1 = exp(i q.r1), V2 = exp(-i q.r2)):")
    for kk, v in s1["forms"].items():
        out(f"   ({kk}) {v}")
    out("   differences from (c), as operators (Leibniz rule):")
    for kk, v in s1["differences_from_c"].items():
        out(f"   ({kk}) - (c) = {v}")
    out(f"   E_9, Coulomb - Feynman in the atom: {s1['e9_coulomb_minus_feynman_in_the_atom']}")
    out(f"   in an eigenstate of H0: {s1['expectation_value_in_an_eigenstate']}")
    out("")
    s2, kern = operator_part()
    out("2. On a generic function (H0 = (p1^2 + p2^2)/2 + W, W multiplicative):")
    for kk in ("heisenberg_field_derivative", "force_term_vertex2", "current_vertex1", "leibniz"):
        out(f"   {s2[kk]}")
    out(f"   plane waves: {s2['plane_wave_kernels']}, with")
    out(f"     omega1 = {s2['omega1']}")
    out(f"     omega2 = {s2['omega2']}")
    out("")
    s3 = with_part2(kern)
    out("3. Part 2's stored off-shell differences (d10_e9_gauge.json), Coulomb - Feynman times |q|^2:")
    for dstr, rows in s3.items():
        for p, v in rows.items():
            out(f"   d = {dstr}, ({p}): {v}")
    out("   so each is a commutator with H0 in the atom, with zero expectation value in an eigenstate")
    out("")
    s4 = model_part()
    out("4. Exactly solvable model: W = (x1^2 + x2^2)/2 + (3/4)(x1 - x2)^2, V1 = exp(i q x1), V2 = exp(-i q x2):")
    for label, vals in s4.items():
        out(f"   {label}:")
        for kk, v in vals.items():
            out(f"     {kk}: {v}")
    out("")
    out("Conclusion: in an eigenstate of the atomic H0, E_9's first-order energy is the same in Coulomb and")
    out("Feynman gauge; the difference is F1p/|q|^2 times <[H0, [H0, V1 V2]]> = 0, so F1p's 1/eps pole")
    out("multiplies zero. H_9 (d6_e9_e11.py) stands in both gauges for the atom, not only on the energy shell.")
    out("")
    out(f"{len(CHECKS)} checks, all pass.")
    for name, ok in CHECKS:
        out(f"   [{'pass' if ok else 'FAIL'}] {name}")
    out("")
    out(f"time {time.time() - t0:.1f} s")
    result = {
        "stage": "W5 D10 part 4: E_9's photon energy in a bound state (Coulomb vs Feynman gauge, off the shell)",
        "algebra": s1,
        "operators": s2,
        "part2_differences_as_commutators": s3,
        "model": s4,
        "conclusion": "In an eigenstate of H0, Coulomb - Feynman for E_9 = F1p/|q|^2 <[H0,[H0,V1 V2]]> = 0: "
                      "E_9's first-order energy is gauge independent off the energy shell; H_9 stands.",
        "checks": CHECKS,
        "notes": "Exact. The slope vertex's q0^2 is the second Heisenberg time derivative of the absorbed field "
                 "(the NRQED derivative expansion of a hard loop, taken as the method); leading currents. "
                 "Internal: no printed value used or compared.",
    }
    outdir = Path(outdir)
    (outdir / "d10_e9_boundstate.json").write_text(json.dumps(result, indent=1) + "\n")
    (outdir / "d10_e9_boundstate_output.txt").write_text("\n".join(lines[:-1]) + "\n")
    return result


if __name__ == "__main__":
    main()
