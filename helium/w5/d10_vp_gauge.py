"""W5 stage D10, part 1: the electron-electron vacuum-polarization operator in a second gauge.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D10: A2's check C3, the
two-electron contact operators in a second gauge, compared through scheme-independent
combinations). This part does it for E_VP's electron-electron operator, which stage D8 part 1
(d8_vp_lowenergy.py) derived in Feynman gauge: (26/63) alpha^2 <p delta^3(r) p> on triplet states.

What is derived here, in exact arithmetic (SymPy), with no printed helium coefficient:

  1. The vacuum-polarization-dressed photon propagator D Pi D in three forms, from the 4x4 matrices
     themselves (metric diag(1, -1, -1, -1); Pi^{mu nu} = (q^mu q^nu - t g^{mu nu}) Pihat(t),
     t = q0^2 - |q|^2, F(t) = -Pihat(t)/t = (alpha/pi)(m1 + m2 t + ...) as in D8):
       FD  Feynman gauge with the q_mu q_nu term dropped (D8's form):  F g_{mu nu};
       FK  Feynman gauge with every term kept:                         F (g_{mu nu} - q_mu q_nu / t);
       C   Coulomb gauge (D_00 = 1/|q|^2, D_ij = (delta_ij - q_i q_j/|q|^2)/t), every term kept:
           00: F (1 - q0^2/|q|^2),  0i: 0,  ij: -F (delta_ij - q_i q_j/|q|^2).
     Checks: the Coulomb-minus-Feynman propagator has the gauge form q_mu f_nu + f_mu q_nu, and the
     dressed forms follow from the matrix products (not typed in).
  2. The one-photon exchange kernel between the two electrons with that insertion, with D8's free
     Dirac spinors (u^dagger u = 1) expanded to second order in the momenta (bookkeeping eta), in
     each form. The photon energy q0 is not a free symbol: four prescriptions are written in terms
     of the electrons' on-shell energies E(p) = sqrt(1 + p^2) (m = 1):
       q01 = E(p1') - E(p1) (gained by electron 1), q02 = E(p2) - E(p2') (lost by electron 2);
       (a) q0 = q01; (b) q0 = q02; (c) q0^2 = q01 q02; (d) q0 = (q01 + q02)/2.
     On the energy shell, E(p1') + E(p2') = E(p1) + E(p2), all four coincide.
  3. Checks of current conservation for the expanded spinors: q01 J1^0 - q.J1 = 0 and
     q02 J2^0 - q.J2 = 0 (q = p1' - p1 = p2 - p2'), order by order to eta^4. And its bound-state
     form: [H0, exp(i q.r1)] = q.J1 for H0 = p1^2/2 + p2^2/2 + V with any multiplicative V, on a
     generic function (a momentum-dependent term in H0, the negative control, breaks it). So a
     photon energy represented at a vertex by the commutator with H0 makes q_mu J^mu = 0 there as
     an operator, and FK's extra term, a product of the two vertices' q_mu J^mu, then vanishes.
  4. The differences of each gauge form from FD, at orders eta^0, eta^1 and eta^2. Each must
     vanish on the energy shell. In relative momenta (p = (p1 - p2)/2, p' = (p1' - p2')/2) the
     shell is |p'| = |p| at this order, so "vanishes on the shell" is tested as divisibility by
     (p'^2 - p^2).
  5. The Coulomb-gauge kernel built directly from its own two parts (the dressed Coulomb line and
     the dressed transverse photon, prescription (c)): its 1/|q|^2 terms must cancel, so that it
     is local; then D8's triplet-centroid reduction gives its coefficient of <p delta^3(r) p>.
     That coefficient is compared with D8's stored Feynman-gauge coefficient (our own value; no
     printed value is used or compared).

Negative control: a Coulomb line dressed without its transverse partner (the q_i q_j/|q|^2 part of
the transverse propagator left out) must give a kernel that does not vanish on the energy shell.

Not derived here (written in NOTES 29): which prescription for the Coulomb line's q0^2 a
bound-state treatment gives. With (c) the Coulomb-gauge kernel equals FD identically, off the
energy shell too. With (a), (b) or (d) the difference is a nonlocal operator times (p'^2 - p^2),
which vanishes for free scattering on the shell but whose bound-state expectation value is not
zero by itself.

Units and conventions as D8: m = 1, e^2 = 4 pi alpha, kernels divided by alpha^2; the m1 and m2
Uehling moments are D8's (1/15 and 1/140, recomputed by D8's function).

Output: helium/w5/d10_vp_gauge.json and d10_vp_gauge_output.txt. Run: python helium/w5/d10_vp_gauge.py
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import d8_vp_lowenergy as d8  # noqa: E402

ETA = d8.ETA
CHECKS = []


def check(name, ok):
    CHECKS.append((name, bool(ok)))
    if not ok:
        raise AssertionError(f"check failed: {name}")


# ------------------------------------------------------------------------------------------------
# 1. The dressed propagator from the matrices


def propagator_forms():
    """Return the three dressed forms S_{mu nu} (lower indices) with D Pi D = F S, and the checks."""
    g = sp.diag(1, -1, -1, -1)
    q0 = sp.Symbol("q0", real=True)
    qv = list(sp.symbols("qx qy qz", real=True))
    Q2 = sum(c ** 2 for c in qv)
    t = q0 ** 2 - Q2
    Pih = sp.Symbol("Pihat")
    qup = sp.Matrix([q0] + qv)
    qdn = g * qup
    Pi_up = (qup * qup.T - t * g) * Pih          # g^{mu nu} = diag(1, -1, -1, -1) as a matrix
    DF = -g / t
    DC = sp.zeros(4)
    DC[0, 0] = 1 / Q2
    for i in range(3):
        for j in range(3):
            DC[i + 1, j + 1] = (sp.KroneckerDelta(i, j) - qv[i] * qv[j] / Q2) / t
    # gauge form of the difference: DC - DF = q_mu f_nu + f_mu q_nu
    f = sp.Matrix([-q0 / (2 * Q2 * (Q2 - q0 ** 2))] + [-qdn[k + 1] / (2 * Q2 * t) for k in range(3)])
    gauge_ok = (DC - DF - (qdn * f.T + f * qdn.T)).applyfunc(sp.simplify) == sp.zeros(4)
    check("Coulomb minus Feynman propagator = q_mu f_nu + f_mu q_nu", gauge_ok)
    dF = (DF * Pi_up * DF).applyfunc(sp.simplify)
    dC = (DC * Pi_up * DC).applyfunc(sp.simplify)
    F = -Pih / t
    S_FK = (dF / F).applyfunc(sp.simplify)
    S_C = (dC / F).applyfunc(sp.simplify)
    want_FK = g - qdn * qdn.T / t
    check("Feynman D Pi D = F (g - q q / t)", (S_FK - want_FK).applyfunc(sp.simplify) == sp.zeros(4))
    want_C = sp.zeros(4)
    want_C[0, 0] = 1 - q0 ** 2 / Q2
    for i in range(3):
        for j in range(3):
            want_C[i + 1, j + 1] = -(sp.KroneckerDelta(i, j) - qv[i] * qv[j] / Q2)
    check("Coulomb D Pi D = F diag-form (00: 1 - q0^2/|q|^2; 0i: 0; ij: -(delta - qq/|q|^2))",
          (S_C - want_C).applyfunc(sp.simplify) == sp.zeros(4))
    # the gauge difference of the dressed forms is again of the form q_mu h_nu + h_mu q_nu
    diff = (S_C - g).applyfunc(sp.simplify)
    h = sp.Matrix([-q0 / (2 * Q2)] + [qdn[k + 1] / (2 * Q2) for k in range(3)])
    check("dressed Coulomb minus F g = q_mu h_nu + h_mu q_nu",
          (diff - (qdn * h.T + h * qdn.T)).applyfunc(sp.simplify) == sp.zeros(4))
    return {"S_FK": str(want_FK), "S_C": str(want_C)}


# ------------------------------------------------------------------------------------------------
# 2. Currents and photon energies


def energies(p, order):
    p2 = sum((ETA * c) ** 2 for c in p)
    return sp.series(sp.sqrt(1 + p2), ETA, 0, order + 1).removeO()


def setup(order=2):
    p1, p2, p1f = d8.vec("p1"), d8.vec("p2"), d8.vec("p1f")
    p2f = [p1[k] + p2[k] - p1f[k] for k in range(3)]
    q = [p1f[k] - p1[k] for k in range(3)]          # unscaled; the physical momentum is eta q
    G1 = d8.vertex(p1f, p1, order)
    G2 = d8.vertex(p2f, p2, order)
    eo = order + 2
    q01 = sp.expand(energies(p1f, eo) - energies(p1, eo))
    q02 = sp.expand(energies(p2, eo) - energies(p2f, eo))
    return dict(p1=p1, p2=p2, p1f=p1f, p2f=p2f, q=q, G1=G1, G2=G2, q01=q01, q02=q02)


def trunc(x, order):
    """Keep the terms of a polynomial in ETA up to ETA^order."""
    x = sp.expand(x)
    return sp.Add(*[x.coeff(ETA, k) * ETA ** k for k in range(order + 1)])


def current_conservation(s, order):
    """q01 J1^0 - eta q.J1 and q02 J2^0 - eta q.J2, each truncated at eta^(order + 1)."""
    out = []
    for G, q0 in ((s["G1"], s["q01"]), (s["G2"], s["q02"])):
        X = q0 * G[0] - ETA * sum((s["q"][k] * G[k + 1] for k in range(3)), sp.zeros(2))
        out.append(X.applyfunc(lambda x: trunc(x, order + 1)))
    return out


def q0_squared(s, pres):
    """q0^2 under prescription pres, as a series in eta through eta^4."""
    q01, q02 = s["q01"], s["q02"]
    if pres == "a":
        v = q01 ** 2
    elif pres == "b":
        v = q02 ** 2
    elif pres == "c":
        v = q01 * q02
    elif pres == "d":
        v = ((q01 + q02) / 2) ** 2
    else:
        raise ValueError(pres)
    return trunc(v, 4)


def bound_state_continuity(momentum_dependent=False):
    """[H0, exp(i q.r1)] f = (1/2)(q.p1 e + e q.p1) f for H0 = p1^2/2 + p2^2/2 + V, V any function of
    the coordinates (multiplicative), on a generic f: the charge density's commutator with the full
    H0 is q.J1 (convection part; the spin current is transverse and drops from q.J). So a photon
    energy represented at vertex 1 by the commutator with H0 makes q_mu J1^mu = 0 as an operator."""
    x1 = sp.symbols("x1 y1 z1", real=True)
    x2 = sp.symbols("x2 y2 z2", real=True)
    qv = sp.symbols("kx ky kz", real=True)
    f = sp.Function("f")(*x1, *x2)
    V = sp.Function("V")(*x1, *x2)
    e = sp.exp(sp.I * sum(qv[k] * x1[k] for k in range(3)))

    def H0(g):
        lap = sum(sp.diff(g, c, 2) for c in x1 + x2)
        extra = -sp.I * V * sp.diff(g, x1[0]) if momentum_dependent else 0   # negative control only
        return -lap / 2 + V * g + extra

    def qp1(g):
        return sum(qv[k] * (-sp.I) * sp.diff(g, x1[k]) for k in range(3))

    lhs = H0(e * f) - e * H0(f)
    rhs = (qp1(e * f) + e * qp1(f)) / 2
    return sp.simplify(sp.expand(lhs - rhs)) == 0


# ------------------------------------------------------------------------------------------------
# 3. Kernels at second order


def kernels(s, m1, m2, pres, transverse_partner=True):
    """Return (K_FD, K_FK, K_C) as 4x4 spin matrices / alpha^2, through eta^2, times |q|^2 for K_C
    and K_FK (so that every entry is a polynomial): returns K_FD, Q2*K_FK, Q2*K_C and Q2."""
    q = s["q"]
    Q2 = sp.expand(sum(c ** 2 for c in q))
    G1, G2 = s["G1"], s["G2"]
    kron = d8.kron
    J00 = kron(G1[0], G2[0])
    JJ = sum((kron(G1[k + 1], G2[k + 1]) for k in range(3)), sp.zeros(4))
    qJ1 = sum((q[k] * G1[k + 1] for k in range(3)), sp.zeros(2))   # q.J1 with unscaled q
    qJ2 = sum((q[k] * G2[k + 1] for k in range(3)), sp.zeros(2))
    q0sq = q0_squared(s, pres)
    # F(t) with t = q0^2 - eta^2 |q|^2; q0^2 is O(eta^4), so through eta^2: m1 - m2 eta^2 |q|^2
    Fq = m1 - m2 * ETA ** 2 * Q2
    # FD: 4 F (J1^0 J2^0 - J1.J2)
    K_FD = (4 * Fq * (J00 - JJ)).applyfunc(lambda x: trunc(x, 2))
    # FK: FD - 4 F (q.J1)(q.J2)/t; with t = -eta^2 |q|^2 (1 - q0^2/(eta^2 |q|^2)), through eta^2
    # the extra term is 4 m1 X1 X2 / (eta^2 |q|^2) with X_a = q0 J_a^0 - eta q.J_a = O(eta^2).
    if pres in ("a", "b"):
        q0 = s["q01"] if pres == "a" else s["q02"]
    elif pres == "d":
        q0 = (s["q01"] + s["q02"]) / 2
    else:
        q0 = None   # (c) fixes q0^2 only; FK needs q0 itself, so FK is not formed for (c)
    if q0 is not None:
        X1 = (q0 * G1[0] - ETA * qJ1).applyfunc(lambda x: trunc(x, 2))
        X2 = (q0 * G2[0] - ETA * qJ2).applyfunc(lambda x: trunc(x, 2))
        for X in (X1, X2):
            check(f"FK ({pres}): q.J has no eta^0 or eta^1 part",
                  all(sp.expand(x).coeff(ETA, 0) == 0 and sp.expand(x).coeff(ETA, 1) == 0 for x in X))
        x1 = X1.applyfunc(lambda x: sp.expand(x).coeff(ETA, 2))
        x2 = X2.applyfunc(lambda x: sp.expand(x).coeff(ETA, 2))
        Q2K_FK = (Q2 * K_FD + ETA ** 2 * 4 * m1 * kron(x1, x2)).applyfunc(sp.expand)
    else:
        Q2K_FK = None
    # C: 4 F [J1^0 J2^0 (1 - q0^2/(eta^2|q|^2)) - J1.J2 + (eta q.J1)(eta q.J2)/(eta^2 |q|^2)]
    # (the m2 part of F times the q0^2 and qq terms is O(eta^4) and dropped)
    lead00 = J00.applyfunc(lambda x: sp.expand(x).coeff(ETA, 0))
    w2 = sp.expand(q0sq).coeff(ETA, 4)          # q0^2/(eta^2) through eta^2 is eta^2 w2
    check(f"q0^2 ({pres}) starts at eta^4", all(sp.expand(q0sq).coeff(ETA, k) == 0 for k in range(4)))
    y1 = qJ1.applyfunc(lambda x: sp.expand(x).coeff(ETA, 1))
    y2 = qJ2.applyfunc(lambda x: sp.expand(x).coeff(ETA, 1))
    coul_line = (Q2 * 4 * Fq * J00 - ETA ** 2 * 4 * m1 * w2 * lead00).applyfunc(lambda x: trunc(x, 2))
    transverse = (-Q2 * 4 * Fq * JJ).applyfunc(lambda x: trunc(x, 2))
    if transverse_partner:
        transverse = (transverse + ETA ** 2 * 4 * m1 * kron(y1, y2)).applyfunc(sp.expand)
    Q2K_C = (coul_line + transverse).applyfunc(sp.expand)
    return K_FD, Q2K_FK, Q2K_C, Q2, dict(coul_line=coul_line, transverse=transverse, w2=w2, y1=y1, y2=y2)


def relative(expr, s):
    rel, (P, pr, prf) = d8.to_relative(expr, s["p1"], s["p2"], s["p1f"])
    return rel, (P, pr, prf)


def shell_factor(P, pr, prf):
    return sp.expand(sum(c ** 2 for c in prf) - sum(c ** 2 for c in pr))


def divisible_by_shell(expr, s):
    """True if expr (a polynomial in the momenta) vanishes on |p'| = |p|, i.e. is divisible by p'^2 - p^2."""
    rel, (P, pr, prf) = relative(expr, s)
    if rel == 0:
        return True, sp.Integer(0)
    gens = P + pr + prf
    quo, rem = sp.div(sp.Poly(rel, *gens), sp.Poly(shell_factor(P, pr, prf), *gens))
    return rem.is_zero, quo.as_expr()


# ------------------------------------------------------------------------------------------------


def main(outdir=HERE):
    t0 = time.time()
    lines = []

    def out(x=""):
        print(x)
        lines.append(x)

    out("W5 stage D10 part 1: the electron-electron vacuum-polarization operator in a second gauge")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    out("Internal: compares our Coulomb-gauge result with our own Feynman-gauge result (D8 part 1).")
    out("No printed helium coefficient is used or compared.")
    out("")
    forms = propagator_forms()
    out("1. Dressed propagator D Pi D = F S, S from the 4x4 matrix products (lower indices):")
    out("   Feynman, all terms (FK): S = g - q q / t")
    out("   Coulomb (C): S_00 = 1 - q0^2/|q|^2, S_0i = 0, S_ij = -(delta_ij - q_i q_j/|q|^2)")
    out("   Feynman, q_mu q_nu dropped (FD, D8's form): S = g")
    for name, ok in CHECKS:
        out(f"   [{'pass' if ok else 'FAIL'}] {name}")
    out("")

    m1, m2, _ = d8.uehling_moments(3)
    s = setup(order=3)
    out("2. Current conservation of the expanded spinors (order 3 spinors, energies to eta^5):")
    X1, X2 = current_conservation(s, 3)
    ok1 = X1.applyfunc(sp.expand) == sp.zeros(2)
    ok2 = X2.applyfunc(sp.expand) == sp.zeros(2)
    check("q01 J1^0 - q.J1 = 0 through eta^4", ok1)
    check("q02 J2^0 - q.J2 = 0 through eta^4", ok2)
    out(f"   [pass] q01 J1^0 - q.J1 = 0 through eta^4: {ok1}")
    out(f"   [pass] q02 J2^0 - q.J2 = 0 through eta^4: {ok2}")
    okb = bound_state_continuity()
    check("bound state: [H0, exp(i q.r1)] = q.J1 for any multiplicative V", okb)
    out(f"   [pass] bound state: [H0, exp(i q.r1)] = q.J1 (convection current) for any multiplicative V,")
    out("          on a generic function: {okb}".format(okb=okb))
    out("")

    s2 = setup(order=2)
    PT, _ = d8.triplet_projector()
    results = {}
    out("3. Kernels through eta^2; differences from FD (D8's form), times |q|^2:")
    K_FD_ref = None
    for pres in ("a", "b", "c", "d"):
        K_FD, Q2K_FK, Q2K_C, Q2, parts = kernels(s2, m1, m2, pres)
        if K_FD_ref is None:
            K_FD_ref = K_FD
            Kd8, _ = d8.ee_kernel(m1, m2)
            check("FD equals D8's ee_kernel exactly", (K_FD - Kd8).applyfunc(sp.expand) == sp.zeros(4))
            out("   [pass] FD here equals D8's ee_kernel (same spinors, same truncation)")
        row = {}
        for gname, M in (("FK", Q2K_FK), ("C", Q2K_C)):
            if M is None:
                row[gname] = "not formed (prescription (c) fixes q0^2 only)"
                continue
            D = (M - Q2 * K_FD).applyfunc(sp.expand)
            lo = [D.applyfunc(lambda x: sp.expand(x).coeff(ETA, k)) for k in (0, 1, 2)]
            check(f"{gname} ({pres}): no difference at eta^0 and eta^1",
                  lo[0] == sp.zeros(4) and lo[1] == sp.zeros(4))
            d2 = lo[2]
            # the difference must be proportional to the unit spin matrix (spin currents are transverse)
            scal = sp.expand(d2[0, 0])
            check(f"{gname} ({pres}): eta^2 difference is spin-independent",
                  (d2 - scal * sp.eye(4)).applyfunc(sp.expand) == sp.zeros(4))
            ok, quo = divisible_by_shell(scal, s2)
            check(f"{gname} ({pres}): eta^2 difference vanishes on the energy shell", ok)
            if scal == 0:
                desc = "0 identically (off the shell too)"
            else:
                desc = f"(p'^2 - p^2) x [{sp.factor(quo)}] / |q|^2   (nonzero off the shell)"
            row[gname] = desc
            out(f"   ({pres}) {gname} - FD = {desc}")
        results[pres] = row
    out("")

    # 4. Coulomb gauge kernel from its own two parts, prescription (c): local, then triplet reduction
    out("4. Coulomb gauge built from its own parts (dressed Coulomb line + dressed transverse photon), q0^2 = q01 q02:")
    K_FD, _, Q2K_C, Q2, parts = kernels(s2, m1, m2, "c")
    o2 = Q2K_C.applyfunc(lambda x: sp.expand(x).coeff(ETA, 2))
    o0 = Q2K_C.applyfunc(lambda x: sp.expand(x).coeff(ETA, 0))
    # divide by |q|^2: must be a polynomial (the 1/|q|^2 terms of the two parts cancel)
    gens = s2["p1"] + s2["p2"] + s2["p1f"]
    Kc2 = sp.zeros(4)
    local = True
    for i in range(4):
        for j in range(4):
            if o2[i, j] == 0:
                continue
            quo, rem = sp.div(sp.Poly(o2[i, j], *gens), sp.Poly(Q2, *gens))
            local = local and rem.is_zero
            Kc2[i, j] = quo.as_expr()
    check("Coulomb kernel: the 1/|q|^2 terms of its two parts cancel (local)", local)
    out(f"   [pass] the 1/|q|^2 terms of the Coulomb line and the transverse photon cancel: the kernel is local")
    # the two parts separately are not local
    cl2 = parts["coul_line"].applyfunc(lambda x: sp.expand(x).coeff(ETA, 2))
    _, remc = sp.div(sp.Poly(sp.expand(cl2[0, 0]), *gens), sp.Poly(Q2, *gens))
    check("the dressed Coulomb line alone is not local", not remc.is_zero)
    out("   [pass] each part alone is not local (the Coulomb line keeps a q0^2/|q|^2 term)")
    lead_tr = sp.simplify((PT * (o0 / Q2).applyfunc(sp.simplify)).trace() / 3)
    check("leading term: 4 m1 delta^3(r), once", sp.simplify(lead_tr - 4 * m1) == 0)
    out(f"   leading term (triplet average): {lead_tr} = 4 m1: the (4/15) alpha^2 delta^3(r) term, once")
    tr2 = sp.expand((PT * Kc2).trace() / 3)
    rel, (P, pr, prf) = relative(tr2, s2)
    c_C, dropped = d8.triplet_centroid_pdp(rel, P, pr, prf)
    check("dropped terms are of the kinds that vanish on triplets", not d8.check_dropped_vanish(dropped, P, pr, prf))
    stored = json.loads((HERE / "d8_vp_lowenergy.json").read_text())
    c_F = sp.Rational(stored["ee_pdp_coefficient_alpha2_total"])
    out(f"   triplet centroid, Coulomb gauge: H_VP^ee = {c_C} alpha^2 <p delta^3(r) p>")
    out(f"   D8 part 1, Feynman gauge (stored d8_vp_lowenergy.json): {c_F}")
    check("Coulomb-gauge coefficient equals the Feynman-gauge coefficient", c_C == c_F)
    out(f"   [pass] equal: {c_C == c_F}")
    # split of the Coulomb gauge result by moment (m1 and m2 parts)
    split = {}
    for name, (a1, a2) in (("m1", (m1, 0)), ("m2", (0, m2))):
        _, _, Q2Kp, _, _ = kernels(s2, a1, a2, "c")
        o2p = Q2Kp.applyfunc(lambda x: sp.expand(x).coeff(ETA, 2))
        Kp = o2p.applyfunc(lambda x: sp.div(sp.Poly(x, *gens), sp.Poly(Q2, *gens))[0].as_expr() if x != 0 else 0)
        relp, _ = relative(sp.expand((PT * Kp).trace() / 3), s2)
        cp, dp = d8.triplet_centroid_pdp(relp, P, pr, prf)
        check(f"{name} part: dropped terms vanish on triplets", not d8.check_dropped_vanish(dp, P, pr, prf))
        split[name] = cp
    out(f"   by moment: m1 part {split['m1']}, m2 part {split['m2']} (D8: "
        f"{', '.join(f'{k.split()[0]} {v}' for k, v in stored['ee_pdp_coefficient_parts'].items())})")
    check("split by moment equals D8's", split == {k.split()[0]: sp.Rational(v) for k, v in stored["ee_pdp_coefficient_parts"].items()})
    out("")

    # 5. Negative control
    out("5. Negative control: the Coulomb line dressed, the transverse photon without its q_i q_j/|q|^2 part:")
    _, _, Q2K_bad, Q2b, _ = kernels(s2, m1, m2, "c", transverse_partner=False)
    db = (Q2K_bad - Q2b * K_FD).applyfunc(lambda x: sp.expand(x).coeff(ETA, 2))
    okb, _ = divisible_by_shell(sp.expand(db[0, 0]), s2)
    check("negative control: the incomplete Coulomb gauge does not vanish on the shell", not okb)
    out(f"   difference from FD vanishes on the shell: {okb} (expected False) -> [pass]")
    out("")
    out(f"checks: {len(CHECKS)} passed, 0 failed")
    out(f"runtime {time.time() - t0:.1f} s")

    res = {
        "stage": "W5 D10 part 1: E_VP electron-electron operator in a second gauge",
        "dressed_propagator_forms": forms,
        "prescriptions": {
            "a": "q0 = E(p1') - E(p1)",
            "b": "q0 = E(p2) - E(p2')",
            "c": "q0^2 = (E(p1') - E(p1)) (E(p2) - E(p2'))",
            "d": "q0 = average of (a) and (b)",
        },
        "differences_from_FD_at_eta2_times_q2": results,
        "coulomb_gauge_pdp_coefficient_alpha2": str(c_C),
        "coulomb_gauge_pdp_parts": {k: str(v) for k, v in split.items()},
        "feynman_gauge_pdp_coefficient_alpha2_d8": str(c_F),
        "equal": bool(c_C == c_F),
        "checks": [[n, ok] for n, ok in CHECKS],
        "notes": ("Exact. On the energy shell every gauge form and prescription gives D8's kernel; with "
                  "q0^2 = q01 q02 the Coulomb-gauge kernel equals it identically. Triplet centroid, d = 3. "
                  "Units: alpha^2 times the operator, m = 1. Internal check: no printed value used."),
    }
    outdir = Path(outdir)
    (outdir / "d10_vp_gauge.json").write_text(json.dumps(res, indent=2) + "\n")
    (outdir / "d10_vp_gauge_output.txt").write_text("\n".join(lines) + "\n")
    return res


if __name__ == "__main__":
    main()
