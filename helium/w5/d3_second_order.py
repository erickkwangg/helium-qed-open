"""W5 stage D3, part 1: the second-order rewriting of E_SE and E_VP, and the two coefficients that
carry S_HR = <H_R' G' H_R> into E_SE and E_VP.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D3). Exact (SymPy), with no
printed helium coefficient used. compare_d3.py compares the output with PYP21r and PYP21, after this
output is pushed.

What the alpha^7 m second-order terms are (PYP21r eq:1): 2<H^(4) G' H^(5)_rad>, G' = (E0 - H0)'^-1.
Their spin-independent parts are 2 c <H'^(4) G' [P,[V,P]]>, where c [P,[V,P]] is the spin-independent
electron-nucleus part of the alpha^5 Hamiltonian (P = p1 + p2; on triplet states the delta^3(r) terms
vanish). This script derives, in order:

  A. The identities that make the second-order sum finite (PYP21r's trans:1 and trans:2):
       H'^(4) = {H0 - E0, Q} + H_R,      [P,[V,P]] = {H0 - E0, Q'} + H_R',
     with Q = a Z (1/r1 + 1/r2) + b/r and Q' = a' Z (1/r1 + 1/r2) + b'/r. For any a, b the remainder
     H_R is derived as a differential operator; the code checks, exactly and pointwise on a generic
     function f (not an eigenstate), that H'^(4) f - {H0 - E0, Q} f - H_R f equals a residual that is
     linear in rho = (H0 - E0) f and so vanishes on the eigenstate. The pointwise checks are exact:
     at points where r1, r2 and r = |r1 - r2| are all rational, every coefficient of every derivative
     of f must vanish. The delta-function terms, which a pointwise check cannot see, are booked
     separately from the distributional Laplacian nabla^2 (1/r) = -4 pi delta^3(r). Then a, b, a', b'
     follow from conditions: H_R and H_R' contain no delta^3(r_a) (so the sums are finite at the
     nuclei), H_R has no electron-electron gradient term (r/r^3).(nabla1 - nabla2), and H_R' has no
     electron-electron term at all.
  B. The rewriting of the matrix element (PYP21r eq. (113)):
       <A G' B> = <H_R' G' H_R> + <H_R (<Q'> - Q')> + <(<Q> - Q) A>,
     A = [P,[V,P]] on the bra, B = H'^(4) on the ket, checked in exact rational arithmetic on a finite
     model (an exactly diagonalized rational matrix H0, arbitrary rational Q, Q' and arbitrary,
     non-symmetric H_R and H_R' acting on kets).
  C. The first-order leftovers that need no regularization here: the third term of B with delta(r1) Q
     (using delta^d(r)[1/r]_eps = 0), X1 = E^(4) <Q'> (the virial theorem <V> = 2 E0), X2 =
     (1/2) sum_a nabla_a Q . nabla_a Q' (from <Q'[T, Q]> = (1/2)<nabla Q . nabla Q'> for a real state,
     checked pointwise as a divergence identity), and X3 = -<H'^(4) Q'> as a definition. X3's further
     rewriting and Y1 need d dimensions and are part 2 (not done here).
  D. The coefficients c:
     - SE. The 3D low-energy part E_L^(5) with the photon cutoff Lambda = alpha^2 lambda, from its k
       integral; then c0, the d -> 3 limit of the coefficient of [P,[V,P]] in H'^(5)_SE, by matching
       E_L^(5) + c0 <nabla^2 V> to the hydrogen-like alpha (Z alpha)^4 self-energy of nS states
       (CODATA 2022, arXiv:2409.03787v1, submission.tex, eqs. selfen and sepow, lines 1398-1419:
       A41 = 4/3, A40 = -(4/3) ln k0 + 10/9 for l = 0, ln k0 with energies in units of Z^2 Ry; that
       unit is confirmed by this project's own ln k0(1s) = 2.984 128 556, helium/w2/hydrogen_bethe.py,
       which equals CODATA's Table tab:bethe entry). The operator is universal (NRQED), so the hydrogen
       match fixes it. A second route: I_eps, the k > Lambda tail of the dipole self-energy in
       d = 3 - 2 eps (its closed form, then its Laurent series with (4 pi)^eps Gamma(1 + eps) pulled
       out). Its finite part equals c0 pi/alpha; so the high-energy part F1'(0) + kappa/4 must have no
       finite part in this convention (a consequence for stage D1, which has not derived it yet).
     - VP. c = -(alpha/pi) m1 with m1 = 1/15 the Uehling moment and the electron-nucleus kernel
       -(4 Z/15) alpha^2 of stage D8 (d8_vp_lowenergy.json); checked against CODATA 2022's
       one-loop vacuum polarization of nS states, V40 = -4/15 (eq. vacpol, line 1497; read by compare_d3.py).
     The factor 2 of second-order perturbation theory then gives the coefficients of S_HR:
       E_SE^sec contains (1/pi) [2 c0 pi/alpha]_(lambda = 1) S_HR,   E_VP^sec contains (1/pi)(-2 m1) S_HR,
     in units of alpha^7 m with S_HR in atomic units. lambda is set to 1 as in PYP21r: the ln(lambda)
     part of this coefficient cancels against the same part of E_L (C1's row 8 checks that bookkeeping).

Units: m = 1. In part A, atomic units (V = -Z/r1 - Z/r2 + 1/r, H'^(4) = -(p1^4 + p2^4)/8 +
(pi Z/2)(delta(r1) + delta(r2)) - pi delta(r) - (1/2) p1^i (delta^ij/r + r^i r^j/r^3) p2^j plus the
spin-spin contact term), with alpha pulled out.

Output: helium/w5/d3_second_order.json and d3_second_order_output.txt (exact strings).
Run:  python helium/w5/d3_second_order.py   (about a minute)
"""

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

# ------------------------------------------------------------------------------------------------
# Part A: the identities, pointwise on a generic function, and the delta-function bookkeeping

x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
C1, C2 = (x1, y1, z1), (x2, y2, z2)
COORDS = C1 + C2
Z, E0 = sp.symbols("Z E0")
f = sp.Function("f")(*COORDS)
r1 = sp.sqrt(x1**2 + y1**2 + z1**2)
r2 = sp.sqrt(x2**2 + y2**2 + z2**2)
rv = (x1 - x2, y1 - y2, z1 - z2)
r12 = sp.sqrt(sum(c**2 for c in rv))
V = -Z / r1 - Z / r2 + 1 / r12


def lap(g, C):
    return sum(sp.diff(g, c, 2) for c in C)


def T(g):
    return -(lap(g, C1) + lap(g, C2)) / 2


def H0mE0(g):
    return T(g) + V * g - E0 * g


def grad(g, C):
    return [sp.diff(g, c) for c in C]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def breit_ee(g):
    """-(1/2) p1^i X^ij p2^j g = (1/2) d1_i (X^ij d2_j g), X^ij = delta^ij/r + r^i r^j/r^3."""
    out = 0
    for i in range(3):
        for j in range(3):
            X = (sp.KroneckerDelta(i, j) / r12 + rv[i] * rv[j] / r12**3)
            out += sp.diff(X * sp.diff(g, C2[j]), C1[i])
    return out / 2


def H4p_pointwise(g):
    """H'^(4) g away from the singular points (its delta terms are booked in delta_bookkeeping)."""
    return -(lap(lap(g, C1), C1) + lap(lap(g, C2), C2)) / 8 + breit_ee(g)


def radial_grad(g):
    """sum_a r_a . nabla_a g / r_a^3"""
    return dot((x1, y1, z1), grad(g, C1)) / r1**3 + dot((x2, y2, z2), grad(g, C2)) / r2**3


def ee_grad(g):
    """(r/r^3) . (nabla1 - nabla2) g"""
    g1, g2 = grad(g, C1), grad(g, C2)
    return dot(rv, [u - v for u, v in zip(g1, g2)]) / r12**3


def H_R_form(g, a, b):
    """The remainder H'^(4) - {H0 - E0, Q} on an eigenstate, for Q = a Z (1/r1 + 1/r2) + b/r, as derived:
    -(1/2)(E0 - V)^2 - (Z/2 + a Z) sum_a r_a.nabla_a/r_a^3 + (1/2 - b)(r/r^3).(nabla1 - nabla2)
    + (1/4) nabla1^2 nabla2^2 + (1/2) d1_i X^ij d2_j   (plus delta terms, booked separately)."""
    return (-(E0 - V) ** 2 * g / 2 - (Z / 2 + a * Z) * radial_grad(g) + (sp.Rational(1, 2) - b) * ee_grad(g)
            + lap(lap(g, C2), C1) / 4 + breit_ee(g))


def H_Rp_form(g, ap, bp):
    """The remainder [P,[V,P]] - {H0 - E0, Q'} on an eigenstate: nabla Q' . nabla, i.e.
    -a' Z sum_a r_a.nabla_a/r_a^3 - b' (r/r^3).(nabla1 - nabla2)   (plus delta terms)."""
    return -ap * Z * radial_grad(g) - bp * ee_grad(g)


def anticomm(Qf, g):
    return H0mE0(Qf * g) + Qf * H0mE0(g)


def exact_points():
    """Three configurations with r1, r2 and |r1 - r2| rational and different shapes (found by search)."""
    pts = [((-7, -6, -6), (1, -2, 2), 5), ((-7, -6, 6), (-2, 4, -4), 7), ((-9, -6, 2), (-3, 6, -2), 6)]
    out = []
    for a, b, s in pts:
        vals = [sp.Rational(c, s) for c in a + b]
        sub = dict(zip(COORDS, vals))
        for e in (r1, r2, r12):
            assert e.subs(sub).is_rational, (a, b)
        out.append(sub)
    return out


def vanishes_pointwise(expr, points):
    """expr is linear in f and its derivatives: replace them by symbols, then every coefficient
    must vanish at each exact point (Z and E0 stay symbolic)."""
    derivs = sorted(expr.atoms(sp.Derivative), key=sp.default_sort_key)
    rep = {d: sp.Symbol(f"D{k}") for k, d in enumerate(derivs)}
    rep_f = {f: sp.Symbol("F")}
    e = expr.xreplace(rep).xreplace(rep_f)
    for sub in points:
        val = sp.expand(e.subs(sub))
        if val != 0:
            return False, len(derivs)
    return True, len(derivs)


def part_a(points, log):
    a, b, ap, bp = sp.symbols("a b ap bp")
    Q = a * Z * (1 / r1 + 1 / r2) + b / r12
    Qp = ap * Z * (1 / r1 + 1 / r2) + bp / r12
    rho = H0mE0(f)
    # trans:1, pointwise, for every a and b: the residual is -(1/2)(H0-E0) rho - (E0 - V) rho - 2 Q rho
    lhs1 = H4p_pointwise(f) - anticomm(Q, f) - H_R_form(f, a, b)
    resid1 = -H0mE0(rho) / 2 - (E0 - V) * rho - 2 * Q * rho
    ok1, nd1 = vanishes_pointwise(lhs1 - resid1, points)
    log(f"A1. trans:1 pointwise on a generic f (a, b symbolic), residual linear in rho: {'holds' if ok1 else 'FAILS'}"
        f" at {len(points)} exact points ({nd1} distinct derivatives of f)")
    # trans:2: [P,[V,P]] f vanishes pointwise ((nabla1 + nabla2)^2 V = 0 away from the nuclei); residual -2 Q' rho
    PVP_pointwise = sum(sp.diff(V, c1, 2) + 2 * sp.diff(sp.diff(V, c1), c2) + sp.diff(V, c2, 2)
                        for c1, c2 in zip(C1, C2)) * f
    lhs2 = PVP_pointwise - anticomm(Qp, f) - H_Rp_form(f, ap, bp)
    ok2, nd2 = vanishes_pointwise(lhs2 - (-2 * Qp * rho), points)
    log(f"A2. trans:2 pointwise on a generic f (a', b' symbolic), residual -2 Q' rho: {'holds' if ok2 else 'FAILS'}"
        f" at {len(points)} exact points ({nd2} distinct derivatives of f)")
    # (nabla1 + nabla2)^2 (1/r) = 0 identically, so [P,[V,P]] has no electron-electron part
    ee_zero = sp.simplify(sum(sp.diff(1 / r12, c1, 2) + 2 * sp.diff(sp.diff(1 / r12, c1), c2) + sp.diff(1 / r12, c2, 2)
                              for c1, c2 in zip(C1, C2))) == 0
    # d_i X^ij = 0 away from r = 0 (and the Fourier transform of X is transverse, so also as a distribution)
    divX = [sp.simplify(sum(sp.diff(sp.KroneckerDelta(i, j) / r12 + rv[i] * rv[j] / r12**3, C1[i]) for i in range(3)))
            for j in range(3)]
    log(f"    (nabla1 + nabla2)^2 (1/r) = 0: {ee_zero};  d1_i X^ij = 0 pointwise: {all(d == 0 for d in divX)}")
    # negative controls: the same test must fail for slightly wrong operators (so it is not vacuous)
    controls = {
        "H_R with 1/5 instead of 1/4 in front of nabla1^2 nabla2^2":
            lhs1 - resid1 - lap(lap(f, C2), C1) * (sp.Rational(1, 5) - sp.Rational(1, 4)),
        "H_R with -(1/3)(E0 - V)^2 instead of -(1/2)": lhs1 - resid1 + (E0 - V) ** 2 * f * (sp.Rational(1, 2) - sp.Rational(1, 3)),
        "H_R without its electron-electron Breit term": lhs1 - resid1 + breit_ee(f),
        "trans:1 residual without its -2 Q rho": lhs1 - resid1 - 2 * Q * rho,
        "H_R' with -a' Z replaced by -(a' + 1) Z": lhs2 + 2 * Qp * rho + Z * radial_grad(f),
    }
    nfail = 0
    for name, e in controls.items():
        okc, _ = vanishes_pointwise(e, points)
        nfail += not okc
        log(f"    negative control, {name}: {'fails, as it must' if not okc else 'PASSES (the test is vacuous)'}")
    assert nfail == len(controls)

    # delta bookkeeping on the eigenstate (distributions; D1, D2, D12 = delta^3(r1), delta^3(r2), delta^3(r))
    D1, D2, D12, sig = sp.symbols("D1 D2 D12 Sss")  # Sss: the spin-spin contact operator's spin factor
    pi = sp.pi

    def lap_delta(c1, c2, c12, total=True):
        """delta content of the Laplacian of c1/r1 + c2/r2 + c12/r: total nabla1^2 + nabla2^2 (1/r counts
        twice) or (nabla1 + nabla2)^2 (1/r does not count)."""
        return -4 * pi * (c1 * D1 + c2 * D2 + (2 if total else 0) * c12 * D12)

    lapV = lap_delta(-Z, -Z, 1)
    # H'^(4) phi: the explicit Darwin and electron-electron delta terms, plus -(1/2) T^2 phi's -(1/4)(nabla^2 V) phi
    h4_delta = (pi * Z / 2) * (D1 + D2) - pi * D12 - pi * sig * D12 - lapV / 4
    # {H0 - E0, Q} phi = [T, Q] phi on the eigenstate: -(1/2)(nabla^2 Q) phi
    anti_delta = -lap_delta(a * Z, a * Z, b) / 2
    hr_delta = sp.expand(h4_delta - anti_delta)
    # [P,[V,P]] phi = ((nabla1 + nabla2)^2 V) phi
    pvp_delta = lap_delta(-Z, -Z, 1, total=False)
    hrp_delta = sp.expand(pvp_delta - (-lap_delta(ap * Z, ap * Z, bp) / 2))
    sol_a = sp.solve(sp.Eq(hr_delta.coeff(D1), 0), a)
    sol_ap = sp.solve(sp.Eq(hrp_delta.coeff(D1), 0), ap)
    # electron-electron gradient term of H_R: coefficient (1/2 - b); H_R' electron-electron terms: -b'
    sol_b = sp.solve(sp.Eq(sp.Rational(1, 2) - b, 0), b)
    sol_bp = sp.solve(sp.Eq(-bp, 0), bp)
    assert len(sol_a) == len(sol_ap) == len(sol_b) == len(sol_bp) == 1
    A, B, Ap, Bp = sol_a[0], sol_b[0], sol_ap[0], sol_bp[0]
    assert sp.expand(hr_delta.coeff(D2).subs(a, A)) == 0 and sp.expand(hrp_delta.coeff(D2).subs(ap, Ap)) == 0
    hr_d12 = sp.expand(hr_delta.subs({a: A, b: B}))
    hrp_d12 = sp.expand(hrp_delta.subs({ap: Ap, bp: Bp}))
    log(f"A3. delta^3(r_a) in H_R: ({sp.factor(hr_delta.coeff(D1))}) per nucleus -> a = {A};"
        f" in H_R': ({sp.factor(hrp_delta.coeff(D1))}) -> a' = {Ap}")
    log(f"    no electron-electron gradient term in H_R -> b = {B}; no electron-electron term in H_R' -> b' = {Bp}")
    log(f"    left in H_R: {hr_d12} ; in H_R': {hrp_d12}  (delta^3(r) terms: zero on triplet states)")
    # the final operators, pointwise once more with the solved coefficients (and a direct form)
    QQ = A * Z * (1 / r1 + 1 / r2) + B / r12
    QQp = Ap * Z * (1 / r1 + 1 / r2) + Bp / r12
    HR_final = (-(E0 - V) ** 2 * f / 2 - (Z / 4) * radial_grad(f) + lap(lap(f, C2), C1) / 4 + breit_ee(f))
    ok3, _ = vanishes_pointwise(H_R_form(f, A, B) - HR_final, points)
    ok4, _ = vanishes_pointwise(H_Rp_form(f, Ap, Bp) - (-2 * Z * radial_grad(f)), points)
    log(f"    H_R = -(1/2)(E0 - V)^2 - (Z/4) sum_a r_a.nabla_a/r_a^3 + (1/4) nabla1^2 nabla2^2 + (1/2) d1_i X^ij d2_j: {ok3}")
    log(f"    H_R' = -2 Z sum_a r_a.nabla_a/r_a^3: {ok4}")
    assert ok1 and ok2 and ok3 and ok4 and ee_zero and all(d == 0 for d in divX)
    return {
        "Q": {"a": str(A), "b": str(B), "form": f"{A}*Z*(1/r1 + 1/r2) + {B}/r"},
        "Qprime": {"a": str(Ap), "b": str(Bp), "form": f"{Ap}*Z*(1/r1 + 1/r2)"},
        "H_R_on_ket": "-(1/2)(E0 - V)^2 - (Z/4)(r1.nabla1/r1^3 + r2.nabla2/r2^3) + (1/4) nabla1^2 nabla2^2"
                      " + nabla1^i (1/(2r))(delta^ij + r^i r^j/r^2) nabla2^j",
        "H_Rprime_on_ket": "-2 Z (r1.nabla1/r1^3 + r2.nabla2/r2^3)",
        "H_R_delta_terms_left": str(hr_d12),
        "H_Rprime_delta_terms_left": str(hrp_d12),
        "residual_trans1": "-(1/2)(H0 - E0) rho - (E0 - V) rho - 2 Q rho, rho = (H0 - E0) f",
        "residual_trans2": "-2 Q' rho",
        "pointwise_checks": {"trans1_general_ab": ok1, "trans2_general_ab": ok2, "H_R_final": ok3, "H_Rprime_final": ok4,
                             "exact_points": len(points), "negative_controls_failing": f"{nfail} of {len(controls)}"},
    }


# ------------------------------------------------------------------------------------------------
# Part B: the matrix-element rewriting, exactly, on a finite model


def part_b(log, n=6, seed=7):
    import random
    rnd = random.Random(seed)

    def rq():
        return sp.Rational(rnd.randint(-9, 9), rnd.randint(1, 5))

    S = sp.zeros(n, n)
    for i in range(n):
        for j in range(i + 1, n):
            S[i, j] = rq()
            S[j, i] = -S[i, j]
    U = (sp.eye(n) - S) * (sp.eye(n) + S).inv()          # exact rational orthogonal (Cayley transform)
    assert sp.simplify(U.T * U - sp.eye(n)) == sp.zeros(n, n)
    evals = [sp.Rational(-3, 1)] + [sp.Rational(k, 2) - 2 for k in range(1, n)]   # E0 = -3 is not degenerate
    H0 = U * sp.diag(*evals) * U.T
    phi = U[:, 0]
    E00 = evals[0]
    Gp = sp.zeros(n, n)
    for k in range(1, n):
        Gp += U[:, k] * U[:, k].T / (E00 - evals[k])

    def sym():
        M = sp.zeros(n, n)
        for i in range(n):
            for j in range(i, n):
                M[i, j] = M[j, i] = rq()
        return M

    def gen():
        return sp.Matrix(n, n, lambda i, j: rq())

    Q, Qp = sym(), sym()                 # multiplicative operators: symmetric
    HR, HRp = gen(), gen()               # act on kets only: arbitrary
    I = sp.eye(n)
    A_ket = ((H0 - E00 * I) * Qp + Qp * (H0 - E00 * I)) * phi + HRp * phi     # [P,[V,P]] phi by trans:2
    B_ket = ((H0 - E00 * I) * Q + Q * (H0 - E00 * I)) * phi + HR * phi        # H'^(4) phi by trans:1
    ev = lambda M: (phi.T * M * phi)[0]
    lhs = (A_ket.T * Gp * B_ket)[0]
    term1 = ((HRp * phi).T * Gp * (HR * phi))[0]
    term2 = ev(Qp) * (phi.T * HR * phi)[0] - ((Qp * phi).T * (HR * phi))[0]      # <H_R (<Q'> - Q')>
    term3 = ev(Q) * (phi.T * A_ket)[0] - ((Q * phi).T * A_ket)[0]                # <(<Q> - Q) A>
    diff = sp.nsimplify(lhs - term1 - term2 - term3)
    ok = diff == 0
    log(f"B.  <A G' B> = <H_R' G' H_R> + <H_R(<Q'> - Q')> + <(<Q> - Q) A> on an exact {n} x {n} rational model:"
        f" difference {diff} ({'holds' if ok else 'FAILS'}); LHS = {sp.nsimplify(lhs)}")
    assert ok
    return {"identity": "<A G' B> = <H_R' G' H_R> + <H_R (<Q'> - Q')> + <(<Q> - Q) A>", "exact_model_size": n,
            "exact_model_difference": str(diff)}


# ------------------------------------------------------------------------------------------------
# Part C: the first-order leftovers that need no regularization at this step


def part_c(points, log):
    A_, B_ = sp.Rational(-1, 4), sp.Rational(1, 2)
    Q = A_ * Z * (1 / r1 + 1 / r2) + B_ / r12
    Qp = 2 * Z * (1 / r1 + 1 / r2)
    Vs, inv_r, E4, Ev_inv_r = sp.symbols("Vs inv_r E4 Ev_inv_r")
    # Q and Q' in terms of V and 1/r: solve Q = u V + w / r
    u, w = sp.symbols("u w")
    sol = sp.solve([sp.Eq(-u * Z, A_ * Z), sp.Eq(u + w, B_)], [u, w], dict=True)[0]
    solp = sp.solve([sp.Eq(-u * Z, 2 * Z), sp.Eq(u + w, 0)], [u, w], dict=True)[0]
    expQ = sol[u] * 2 * E0 + sol[w] * Ev_inv_r          # <V> = 2 E0 (virial theorem)
    expQp = solp[u] * 2 * E0 + solp[w] * Ev_inv_r
    log(f"C1. Q = ({sol[u]}) V + ({sol[w]})/r, so <Q> = {expQ};  Q' = ({solp[u]}) V + ({solp[w]})/r, so <Q'> = {expQp}"
        f"  (virial theorem <V> = 2 E0)")
    X1 = sp.expand(E4 * expQp)
    log(f"    X1 = E^(4) <Q'> = {X1}")
    # third term: (<Q> - Q) [P,[V,P]] with [P,[V,P]] = 4 pi Z (delta(r1) + delta(r2)); at r1 = 0, r -> r2 and
    # delta^d(r1) [1/r1]_eps = 0 (dimensional regularization)
    q_at_r1_0 = sp.expand(expQ - (B_ / sp.Symbol("r2") + A_ * Z / sp.Symbol("r2")))
    log(f"    third term: < ({q_at_r1_0}) 4 pi Z delta^3(r1) + (1<->2) >   (delta(r1)/r1 dropped, r -> r2)")
    # X2 = (1/2) sum_a nabla_a Q . nabla_a Q', reduced to a basis
    X2 = sp.Rational(1, 2) * (dot(grad(Q, C1), grad(Qp, C1)) + dot(grad(Q, C2), grad(Qp, C2)))
    basis = {
        "Z^2/r1^4 + Z^2/r2^4": Z**2 / r1**4 + Z**2 / r2**4,
        "Z (r1/r1^3 - r2/r2^3).r/r^3": Z * (dot((x1, y1, z1), rv) / r1**3 - dot((x2, y2, z2), rv) / r2**3) / r12**3,
    }
    cs = sp.symbols("k1 k2")
    ansatz = cs[0] * basis["Z^2/r1^4 + Z^2/r2^4"] + cs[1] * basis["Z (r1/r1^3 - r2/r2^3).r/r^3"]
    eqs = [sp.expand((X2 - ansatz).subs(p)) for p in points]
    solx = sp.solve(eqs, cs, dict=True)
    assert len(solx) == 1
    k1, k2 = solx[0][cs[0]], solx[0][cs[1]]
    okx = all(sp.expand((X2 - ansatz).subs(solx[0]).subs(p)) == 0 for p in points)
    # one more random exact point that was not used to solve
    extra = dict(zip(COORDS, [sp.Rational(c, 4) for c in (-9, -2, 6, 3, -2, 6)]))
    okx = okx and sp.expand((X2 - ansatz).subs(solx[0]).subs(extra)) == 0
    log(f"    X2 = (1/2) sum_a nabla_a Q . nabla_a Q' = ({k1}) (Z^2/r1^4 + Z^2/r2^4) + ({k2}) Z (r1/r1^3 - r2/r2^3).r/r^3:"
        f" {'holds' if okx else 'FAILS'} at {len(points) + 1} exact points")
    # <Q'[T,Q]> = (1/2) <nabla Q . nabla Q'> for a real state: phi Q'[T,Q]phi - (1/2) phi^2 nabla Q.nabla Q' is a divergence
    g = f
    TQ = T(Q * g) - Q * T(g)
    lhs = g * Qp * TQ - sp.Rational(1, 2) * g**2 * (dot(grad(Q, C1), grad(Qp, C1)) + dot(grad(Q, C2), grad(Qp, C2)))
    div = -sp.Rational(1, 2) * (sum(sp.diff(g**2 * Qp * sp.diff(Q, c), c) for c in COORDS))
    expr = sp.expand(lhs - div)
    # expr is quadratic in f; replace f and its derivatives by symbols and test the exact points
    derivs = sorted(expr.atoms(sp.Derivative), key=sp.default_sort_key)
    rep = {d: sp.Symbol(f"D{k}") for k, d in enumerate(derivs)}
    e = expr.xreplace(rep).xreplace({f: sp.Symbol("F")})
    okd = all(sp.expand(e.subs(p)) == 0 for p in points)
    log(f"    phi Q'[T,Q] phi - (1/2) phi^2 nabla Q.nabla Q' = -(1/2) div(phi^2 Q' nabla Q): {'holds' if okd else 'FAILS'}"
        f"  (so <H_R(<Q'> - Q')> = X1 + X2 + X3 with X3 = -<H'^(4) Q'>)")
    log("    (X2 and X3 are d-dimensional expectation values: in 3D <Z^2/r_a^4> diverges for an s electron, and so does the"
        " surface term of the divergence; dimensional regularization drops it)")
    assert okx and okd
    return {
        "expect_Q": str(expQ), "expect_Qprime": str(expQp), "X1": f"E4*({expQp})",
        "third_term": f"< ({q_at_r1_0}) * 4*pi*Z*delta^3(r1) + (1<->2) >",
        "X2": {"Z^2/r1^4 + Z^2/r2^4": str(k1), "Z (r1/r1^3 - r2/r2^3).r/r^3": str(k2)},
        "X3": "-<H'^(4) Q'> (its d-dimensional rewriting and Y1: part 2, not done)",
        "notation": "Ev_inv_r = <1/r>, E4 = E^(4) = <H^(4)>",
    }


# ------------------------------------------------------------------------------------------------
# Part D: the coefficients


def part_d(log):
    out = {}
    k, w, Lam = sp.symbols("k w Lambda", positive=True)
    # D1. the 3D low-energy dipole integral per unit <p_a (H - E) ... p_a>: (2 alpha/(3 pi)) int_0^Lambda k dk/(E - H - k)
    pref = sp.simplify(sp.Rational(2, 3) * 4 * sp.pi * 4 * sp.pi / ((2 * sp.pi) ** 3 * 2))   # (2 e^2/3) Omega_3/((2pi)^3 2), e^2 = 4 pi alpha
    integ = sp.integrate(k / (-w - k), (k, 0, Lam))
    asym = sp.series(integ, Lam, sp.oo, n=1).removeO()
    asym = sp.expand(sp.expand_log(asym, force=True))
    mass_term = asym.coeff(Lam)
    rest = sp.expand(asym - mass_term * Lam)
    log(f"D1. (2 e^2/3) int d^3k/((2 pi)^3 2k) = ({pref}) alpha int k dk;  int_0^Lambda k dk/(E - H - k) -> {asym}"
        f"  (w = H - E; the term {mass_term}*Lambda is mass renormalization)")
    # so E_L^(5) = (2 alpha/(3 pi)) [ ln(Lambda) <p w p> - <p w ln w p> ] with <p w p> = (1/2)<[p,[V,p]]>
    assert sp.simplify(rest - (w * sp.log(Lam) - w * sp.log(w))) == 0
    # [p^i, [V, p^i]] = nabla^2 V on a generic function (one electron)
    X, Y, Zc = sp.symbols("X Y Zc", real=True)
    g = sp.Function("g")(X, Y, Zc)
    Vf = sp.Function("Vf")(X, Y, Zc)
    p = lambda h, c: -sp.I * sp.diff(h, c)
    comm = sum(p(Vf * p(g, c) - p(Vf * g, c), c) - (Vf * p(p(g, c), c) - p(Vf * p(g, c), c)) for c in (X, Y, Zc))
    ok_comm = sp.simplify(comm - sum(sp.diff(Vf, c, 2) for c in (X, Y, Zc)) * g) == 0
    log(f"    [p^i,[V,p^i]] = nabla^2 V on a generic function: {ok_comm}; so <p (H - E) p> = (1/2) <nabla^2 V> on an eigenstate")
    assert ok_comm
    # D2. c0 by matching the hydrogen-like nS self-energy (CODATA 2022, eqs. selfen, sepow; A41, A40)
    al, Zs, n, lnk0, lam = sp.symbols("alpha Z n lnk0 lambda", positive=True)
    gam = sp.Symbol("gamma")
    lap_V = 4 * (Zs * al) ** 4 / n**3                       # <nabla^2 V> = 4 pi Z alpha <delta^3(r)> = 4 (Z alpha)^4/n^3 (m = 1)
    # E_L^(5) = -(2 alpha/(3 pi)) <p w ln(w/alpha^2) p> + (alpha ln(lambda)/(3 pi)) <nabla^2 V>, Lambda = alpha^2 lambda;
    # <p w ln(w/alpha^2) p> = <p w p> [ln k0 + ln(Z^2/2)] with k0 in units of Z^2 Ry = Z^2 alpha^2/2
    EL5 = -(2 * al / (3 * sp.pi)) * (lap_V / 2) * (lnk0 + sp.log(Zs**2 / 2)) + (al * sp.log(lam) / (3 * sp.pi)) * lap_V
    E_codata = (al / sp.pi) * (Zs * al) ** 4 / n**3 * (sp.Rational(4, 3) * sp.log((Zs * al) ** -2) - sp.Rational(4, 3) * lnk0
                                                         + sp.Rational(10, 9))
    sol = sp.solve(sp.Eq(EL5 + (al / sp.pi) * gam * lap_V, E_codata), gam)
    assert len(sol) == 1
    gam0 = sp.expand(sp.expand_log(sol[0], force=True))
    target = sp.Rational(5, 18) + sp.log(al**-2) / 3 - sp.log(2 * lam) / 3
    log(f"D2. matching to hydrogen nS: c0 = (alpha/pi) gamma, gamma = {gam0}")
    log(f"    = 5/18 + (1/3) ln(alpha^-2) - (1/3) ln(2 lambda): {sp.simplify(sp.expand_log(gam0 - target, force=True)) == 0}")
    out["c0_SE_over_alpha_over_pi"] = "5/18 + (1/3)*ln(alpha^-2) - (1/3)*ln(2*lambda)"
    assert sp.simplify(sp.expand_log(gam0 - target, force=True)) == 0
    # D3. I_eps: pi^2 (d-1)/d int_Lambda^oo d^dk/((2 pi)^d k^3), closed form and Laurent series
    d, eps = sp.symbols("d epsilon")
    Omega = 2 * sp.pi ** (d / 2) / sp.gamma(d / 2)
    tail = -Lam ** (d - 3) / (d - 3)                       # int_Lambda^oo k^(d-4) dk for d < 3
    I_closed = sp.pi**2 * (d - 1) / d * Omega / (2 * sp.pi) ** d * tail
    I_closed = sp.simplify(sp.gammasimp(I_closed))
    I_eps = I_closed.subs(d, 3 - 2 * eps) / ((4 * sp.pi) ** eps * sp.gamma(1 + eps))
    ser = sp.series(I_eps, eps, 0, 1).removeO()
    ser = sp.expand(sp.expand_log(sp.simplify(ser), force=True))
    pole = sp.simplify(ser.coeff(eps, -1))
    finite = sp.simplify(sp.expand(ser - pole / eps))
    finite_al = sp.expand(sp.expand_log(finite.subs(Lam, al**2 * lam), force=True))
    log(f"D3. I_eps closed form: {I_closed}")
    log(f"    with (4 pi)^eps Gamma(1 + eps) pulled out, d = 3 - 2 eps: pole {pole}/eps, finite part {finite}")
    same = sp.simplify(sp.expand_log(finite_al - target, force=True)) == 0
    log(f"    finite part at Lambda = alpha^2 lambda equals gamma (D2): {same}"
        f"  -> so F1'(0) + kappa/4 has no finite part in this convention (a consequence; stage D1 has not derived it)")
    assert same and pole == sp.Rational(1, 6)
    out["I_eps_closed"] = str(I_closed)
    out["I_eps_pole"] = str(pole)
    out["I_eps_finite"] = str(finite)
    # D4. VP: from D8's electron-nucleus kernel -(4 Z/15) alpha^2 (constant in q, so delta^3(r_a) per electron)
    d8 = json.loads((HERE / "d8_vp_lowenergy.json").read_text())
    kern = sp.sympify(d8["en_leading_kernel_alpha2"], locals={"Z": Zs})
    m1 = sp.Rational(d8["uehling_moments"][0])
    # c [P,[V,P]] with [P,[V,P]] = 4 pi Z alpha (delta(r1) + delta(r2)): c = kern alpha^2 / (4 pi Z alpha)
    c_vp_over = sp.simplify(kern / (4 * sp.pi * Zs) * sp.pi)    # c / (alpha/pi)
    log(f"D4. VP: D8's electron-nucleus kernel {kern} alpha^2 = c [P,[V,P]] with c = ({c_vp_over}) alpha/pi; -m1 = {-m1}:"
        f" {c_vp_over == -m1}")
    # hydrogen nS check: <c [P,[V,P]]> = c 4 (Z alpha)^4/n^3 -> H40 = 4 c/(alpha/pi)
    H40 = 4 * c_vp_over
    log(f"    hydrogen nS: <H_VP^(5)> = (alpha/pi)(Z alpha)^4/n^3 x ({H40})  (compare_d3.py checks CODATA's H40)")
    assert c_vp_over == -m1
    # D5. the coefficients of S_HR (factor 2 of second-order perturbation theory), lambda = 1
    coef_se = sp.expand(2 * target.subs(lam, 1))
    coef_vp = 2 * c_vp_over
    log(f"D5. E_SE^sec contains (1/pi) [{coef_se}] S_HR = (1/pi)(5/9 + (2/3) ln(alpha^-2/2)) S_HR"
        f": {sp.simplify(sp.expand_log(coef_se - (sp.Rational(5, 9) + sp.Rational(2, 3) * sp.log(al**-2 / 2)), force=True)) == 0}")
    log(f"    E_VP^sec contains (1/pi) ({coef_vp}) S_HR")
    out["SHR_coefficient_SE_times_pi"] = "5/9 + (2/3)*ln(alpha^-2/2)"
    out["SHR_coefficient_SE_times_pi_lambda"] = "5/9 + (2/3)*ln(alpha^-2) - (2/3)*ln(2*lambda)"
    out["SHR_coefficient_VP_times_pi"] = str(coef_vp)
    out["c_VP_over_alpha_over_pi"] = str(c_vp_over)
    out["hydrogen_H40_VP_from_ours"] = str(H40)
    out["inputs"] = {
        "hydrogen_SE": "CODATA 2022, arXiv:2409.03787v1 submission.tex, eq. selfen (line 1398) and sepow (1405-1412),"
                       " A41 = 4/3 (line 1416), A40 = -(4/3) ln k0 + 10/9 for l = 0 (line 1418)",
        "bethe_log_unit": "Z^2 Ry: helium/w2/hydrogen_bethe.py gives ln k0(1s) = 2.984 128 555 765 498 with energies in Z^2 Ry;"
                          " CODATA 2022 Table tab:bethe prints 2.984 128 556",
        "uehling": "helium/w5/d8_vp_lowenergy.json (stage D8 part 1)",
    }
    return out


def main():
    t0 = time.time()
    lines = []

    def log(s):
        print(s)
        lines.append(s)
        sys.stdout.flush()

    log("W5 stage D3, part 1: the second-order rewriting and the coefficients of S_HR in E_SE and E_VP (exact, SymPy)")
    log("Nothing here is compared with a printed helium coefficient; compare_d3.py does that after this output is pushed.")
    log("")
    pts = exact_points()
    res = {"stage": "D3 part 1"}
    res["A_identities"] = part_a(pts, log)
    log("")
    res["B_rewriting"] = part_b(log)
    log("")
    res["C_first_order_leftovers"] = part_c(pts, log)
    log("")
    res["D_coefficients"] = part_d(log)
    log("")
    log(f"Runtime {time.time() - t0:.0f} s; sympy {sp.__version__}")
    (HERE / "d3_second_order.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "d3_second_order_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
