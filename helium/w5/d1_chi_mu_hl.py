#!/usr/bin/env python3
"""W5 stage D1 part 2, step 3d, part 2b (NOTES 51g item 2): H_L's dipole class and the mirror of T^(1)'s
subtraction in the one-electron two-Coulomb amplitude, in d = 3 - 2 eps with the massive photon.

    python helium/w5/d1_chi_mu_hl.py      # writes d1_chi_mu_hl.json and d1_chi_mu_hl_output.txt

Pushed before its output. No printed value is read. Inputs, all our own: step 3a's engine (d1_chi_mu_engine.py:
form_factor_components, the on-shell vertex at photon mass with its hard (k ~ m) and soft (k ~ mu, carrying
Mm = mu^(-2 eps)) components kept apart), D1's committed d-dimensional form factors (d1_form_factors.json, exact in
eps), step 3a's committed photon-mass form factors (d1_chi_mu_engine.json), step 3d part 1's committed dipole unit,
word A and soft region (d1_chi_mu_regions.json), and step 3d part 2a's code and committed results
(d1_chi_mu_words4.py: dot, O_vertex, numerator_identity, split_q2, symmetrize_and_basis; d1_chi_mu_words4.json: the
four-p classes, F4, and the part left for H_L and the subtraction's mirror). Units as in parts 1 and 2a: alpha/pi,
m = 1, the Feynman-gauge photon of mass mu, (4 pi)^eps Gamma(1 + eps) pulled out, per Mm; one unit of S = Mm/(6 eps);
the dipole unit (per unit <v.Xv>) is Mm/(3 eps) (run 41).

Why (51c, 51g). Run 41: the amplitude's soft region at mu^0 is word A plus R = -Mm/(6 eps) s12. Run 42: the four-p
words give F4 = (+1, -1, 0) units of S in (s12, Q4, E), so H_L's relativistic parts and the mirror of T^(1)'s
subtraction must give (-2, +1, 0) units, with no constant. This part derives both.

Definitions.
  - H = p^2/2 + V + H4, H4 = -p^4/8 + D, D = (1/8) nabla^2 V (the spin-independent Breit-Pauli terms at m = 1; the
    spin-orbit term is linear in sigma and drops from the spin-averaged amplitude). v = i[H, r] = p + dj, with
    dj = i[H4, r] = dH4/dp = -(1/2) p^2 p (D commutes with r). H_L1 + H_L2 is the first-order part in H4 of
    <v.(H - E)v> (37c), times the dipole unit (transverse and LS together, run 41).
  - On exact eigenstates of H (degenerate scattering states of energy E included), <v.Xv> = (1/2)<[v_i, [H, v_i]]>.
    Functions of p commute, so [v_i, [H, v_i]] = [v_i, [V + D, v_i]], a single-potential operator with vertex
    <p'|[A, [U, B]]|p> = -(A(p') - A(p)).(B(p') - B(p)) U(p' - p) (as in part 2a). At first order in H4 the dipole
    class's vertex is O0 + Odj + OD per unit V(q):
        O0  = -(1/2)(p' - p)^2,
        Odj = -(p' - p).(dj(p') - dj(p)),   dj(p) = g(p^2) p, g = 2 dH4/d(p^2),
        OD  = -(1/2)(p' - p)^2 x (-(p' - p)^2/8)   (D's Fourier factor, nabla^2 -> -q^2).
  - The states are scattering states of H: the Born term is O G_FW V_FW, with G_FW(p2) = 1/(E_FW - T(p2)),
    T(p) = p^2/2 - p^4/8, E_FW = T(p1), and V_FW(q) = V(q)(1 - q^2/8). To first order in H4, G_FW = G0 (1 + c1), and
    V_FW's Darwin factor sits at the vertex that is not O's.
  - The QED side of the single-potential vertex: the soft region of the on-shell vertex, (F1(q^2) - 1)_soft gamma_0
    + F2_soft (Pauli term), between Dirac spinors normalized to u^+ u = 1 (the normalization of <p'|delta H|p>). Its
    spin-independent part is (F1 - 1)_soft x S(q, E), S the spin-averaged u^+(p') u(p) at |p'| = |p| (built here from
    explicit Dirac spinors and Pauli matrices), if F2_soft = 0.
  - The mirror of T^(1)'s subtraction (45b): T^(1) subtracts (F1(q1^2) - 1) T^(0) + (F1(q2^2) - 1) T^(0) (and the F2
    terms). T^(0) = (1/8) Tr[(p1slash + 1) gamma_0 (p2slash + 1) gamma_0 (p3slash + 1)]/(p2^2 - 1), p2^0 = p1^0 =
    sqrt(1 + p1vec^2) (computed here with explicit 4 x 4 Dirac matrices). In the soft region, the subtraction is
    (F1 - 1)_soft T^(0); T^(1)'s soft region is then (the low-energy theory's full amplitude) - (that mirror).
  - The split into nonlocal and local parts is part 2a's q^2 convention (split_q2, symmetrize_and_basis): kernel N G0,
    G0 = 1/(E - u/2), nonlocal N at u = 2E, local L = (N - N0)/(E - u/2), symmetrized under p2 -> p1 + p3 - p2, basis
    s12 = q1.q2, Q4 = q1^2 + q2^2 (4-vectors) and E. lam counts momenta: E, u, z, Q1, Q2 (and Qv, the vertex's
    q-vector squared) are O(lam^2); the local lam^2 part is the part of L of degree 2.

What reaches the local lam^2 part (per dipole unit unless stated):
  (a) dj: Odj in the Born term O G0 V; Odj is O(lam^4), so G0 is enough.
  (b) OD: a function of q^2 alone, so it is all nonlocal (a check).
  (c) the relativistic Born series: O0 G0 c1 V (c1 from G_FW, derived here) and O0 G0 V (-q^2/8) (V_FW; nonlocal).
  (d) -p^4/8 inside the double commutator: zero (functions of p commute).
  (m) the mirror: (F1 - 1)_soft T^(0) with F1's soft slope from the engine (not from the dipole unit); only T^(0)'s
      local part (exactly -1/2 in this convention) times F1'_soft q^2 reaches lam^2.
Word A and the four-p words have no lam^2 term in the mirror (their single-potential vertices are O(lam^4) or zero).

Checks (all must pass; the JSON records each):
  1. the velocities from the definition: i[H0, x_j] f = p_j f and i[H4, x_j] f = -(1/2) p^2 p_j f on a generic test
     function in position space (p = -i nabla), i[H(p), r_j] = dH/dp_j in momentum space (r = i d/dp), g = -p^2/2,
     and nabla^2 e^(i q.r) = -q^2 e^(i q.r);
  2. the engine's vertex per region: every mu^0 component is hard (Mm^0) or soft (Mm^1); the hard components of
     F1 (q^2, q^4) and F2 (q^0, q^2, q^4) equal D1's committed d-dimensional forms exactly in eps; hard + soft through
     eps^0 equal step 3a's committed photon-mass F1 and F2;
  3. F2's soft components vanish at q^0, q^2 and q^4, exactly;
  4. the single-potential matching, exactly in eps: the low-energy theory's on-shell vertex (the dipole class with
     O0 + Odj + OD times the dipole unit, plus the four-p words' vertices times part 2a's committed classes) equals
     (F1 - 1)_soft x S through Qv^2, and has no E-dependence; and S = 1 - Qv/8 + O(lam^4);
  5. the tree from its trace: (1/8) Tr[...] = 2 + 3E + (x + y - z)/2 with p2^2 - 1 = 2E - u (both exact, given
     E_rel^2 = 1 + 2E); its q^2-convention local part is exactly -1/2;
  6. the kernels: (a) Odj's kernel equals -1/2 times part 2a's W kernel exactly, and its local part is -1/2 of the
     committed W coefficients; (b) and (c)'s V_FW part have no local part; c1 is a polynomial (exact division) and
     equals (2E + u)/4; every split divides exactly;
  7. the result: rest = dip x [(a) + (b) + (c)] - (m) equals part 2a's committed "left for H_L and the subtraction's
     mirror" exactly in eps in s12, Q4 and E; and word A + F4 + rest equals run 41's soft region in s12 with nothing
     in Q4 or E;
  8. negative controls, each must fail: dj with the wrong sign (check 7); the mirror left out (check 7); G_FW's
     correction left out (check 7); S without its Darwin term (check 4); the four-p words left out of the vertex
     (check 4).

Not covered: the magnetic coupling and the charge density's corrections (49d), the spin-dependent terms, words with
six p's (lam^4), the LS kernel's first part beyond 37c's argument; the LS kernel is taken in d dimensions unchanged
(50d). The overall normalization of the Dirac amplitude against the low-energy one multiplies nonlocal terms only at
this order (its lam^0 part is all nonlocal and is removed by the subtraction on both sides); it is not computed.
"""

import json
import pathlib
import sys
import time

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d1_chi_mu_engine as e3a  # noqa: E402  (step 3a: form_factor_components, per region)
import d1_chi_mu_words4 as w4  # noqa: E402  (step 3d part 2a: dot, O_vertex, split_q2, symmetrize_and_basis)

eps = e3a.eps
E, u, z, Q1, Q2, x, y = w4.E, w4.u, w4.z, w4.Q1, w4.Q2, w4.x, w4.y
s12, Q4 = w4.s12, w4.Q4
Qv = sp.Symbol("Qv")      # q-vector squared at one vertex (= -q^2, Lorentz)
beta = sp.Symbol("beta")  # bookkeeping: first order in the relativistic kinetic term
lam = sp.Symbol("lam_count")
INVARIANTS = (E, u, z, Q1, Q2, x, y, Qv)


# ---------------------------------------------------------------------------------------------------------------
# check 1: the velocities from the definition
# ---------------------------------------------------------------------------------------------------------------

def velocity_checks():
    X = sp.symbols("X1 X2 X3", real=True)
    f = sp.Function("f")(*X)

    def p_op(h, j):
        return -sp.I * sp.diff(h, X[j])

    def p2(h):
        return sum(p_op(p_op(h, j), j) for j in range(3))

    def H0(h):
        return p2(h) / 2

    def H4(h):
        return -p2(p2(h)) / 8

    ok = True
    for j in range(3):
        v0 = sp.I * (H0(X[j] * f) - X[j] * H0(f))
        ok = ok and sp.simplify(sp.expand(v0 - p_op(f, j))) == 0
        v4 = sp.I * (H4(X[j] * f) - X[j] * H4(f))
        ok = ok and sp.simplify(sp.expand(v4 + sp.Rational(1, 2) * p2(p_op(f, j)))) == 0
    P = sp.symbols("P1 P2 P3", real=True)
    psq = sum(c ** 2 for c in P)
    g = sp.Function("g")(*P)
    for Hp in (psq / 2, -psq ** 2 / 8):
        for j in range(3):
            comm = sp.I * (Hp * sp.I * sp.diff(g, P[j]) - sp.I * sp.diff(Hp * g, P[j]))
            ok = ok and sp.simplify(sp.expand(comm - sp.diff(Hp, P[j]) * g)) == 0
    qv = sp.symbols("k1 k2 k3", real=True)
    pw = sp.exp(sp.I * sum(a * b for a, b in zip(qv, X)))
    lap = sum(sp.diff(pw, X[j], 2) for j in range(3))
    ok = ok and sp.simplify(lap / pw + sum(c ** 2 for c in qv)) == 0
    return bool(ok)


def g_of_H4():
    """dj(p) = g(p^2) p with g = 2 dH4/d(p^2), H4 = -(p^2)^2/8."""
    s_ = sp.Symbol("s_")
    g = sp.expand(2 * sp.diff(-s_ ** 2 / 8, s_))
    return sp.Lambda(s_, g), g


# ---------------------------------------------------------------------------------------------------------------
# single-potential vertices in part 2a's invariants (labels 1, 2, 3; dot(1, 3) = z, dot(1, 1) = dot(3, 3) = 2E)
# ---------------------------------------------------------------------------------------------------------------

def qsq(Pp, P):
    d = w4.dot
    return d(Pp, Pp) - 2 * d(Pp, P) + d(P, P)


def O_dip0(Pp, P):
    return -sp.Rational(1, 2) * qsq(Pp, P)


def O_dj(Pp, P, gfun, sign=1):
    d = w4.dot
    gp, g0 = sign * gfun(d(Pp, Pp)), sign * gfun(d(P, P))
    return -(gp * d(Pp, Pp) - g0 * d(Pp, P) - gp * d(P, Pp) + g0 * d(P, P))


def O_darwin(Pp, P):
    return -sp.Rational(1, 2) * qsq(Pp, P) * (-qsq(Pp, P) / 8)


def O_word(name, Pp, P):
    """Part 2a's single-potential vertices of the four-p words (identity route)."""
    if name in ("S1", "S2"):
        return sp.Rational(1, 2) * w4.O_vertex(name, Pp, P)
    if name == "W":
        return w4.O_vertex("W1", Pp, P)
    raise ValueError(name)


def on_shell(expr):
    """Between p1 and p3 (labels 1, 3): z = p1.p3 = 2E - Qv/2."""
    return sp.expand(expr.subs(z, 2 * E - Qv / 2))


def degree_part(expr, n):
    """The part of a polynomial in the O(lam^2) invariants of degree n (lam^(2n))."""
    e = sp.expand(expr.subs({v: lam ** 2 * v for v in INVARIANTS}, simultaneous=True))
    return sp.expand(e.coeff(lam, 2 * n))


# ---------------------------------------------------------------------------------------------------------------
# Dirac matrices: the spinor factor S and the tree T^(0)
# ---------------------------------------------------------------------------------------------------------------

def pauli():
    return [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]


def spinor_factor():
    """Spin-averaged u^+(p') u(p), Dirac spinors with u^+ u = 1, |p'| = |p|, as a function of E = p^2/2 and Qv, through
    lam^2; and the exact form."""
    sig = pauli()
    a = sp.symbols("a1:4", real=True)
    b = sp.symbols("b1:4", real=True)
    Er = sp.Symbol("Er", positive=True)
    sa = sum((ai * s for ai, s in zip(a, sig)), sp.zeros(2))
    sb = sum((bi * s for bi, s in zip(b, sig)), sp.zeros(2))
    # u(p) = sqrt((Er + 1)/(2 Er)) (chi, sigma.p chi/(Er + 1)); u'^+ u = (Er + 1)/(2 Er) [1 + (sigma.p')(sigma.p)/(Er + 1)^2]
    M = (Er + 1) / (2 * Er) * (sp.eye(2) + sa * sb / (Er + 1) ** 2)
    avg = M.trace() / 2
    adotb = sum(ai * bi for ai, bi in zip(a, b))
    pp = sp.Symbol("pp")
    exact = (Er + 1) / (2 * Er) * (1 + pp / (Er + 1) ** 2)
    ok_form = sp.simplify(avg - exact.subs(pp, adotb)) == 0
    S = exact.subs({Er: sp.sqrt(1 + 2 * lam ** 2 * E), pp: lam ** 2 * (2 * E - Qv / 2)})
    ser = sp.expand(sp.series(S, lam, 0, 4).removeO())
    S2 = sp.expand(ser.subs(lam, 1))
    return S2, bool(ok_form), str(adotb)


def dirac():
    I2, Z2 = sp.eye(2), sp.zeros(2)
    g0 = sp.Matrix(sp.BlockMatrix([[I2, Z2], [Z2, -I2]]))
    gs = [sp.Matrix(sp.BlockMatrix([[Z2, s], [-s, Z2]])) for s in pauli()]
    return g0, gs


def tree_trace():
    """(1/8) Tr[(p1slash + 1) g0 (p2slash + 1) g0 (p3slash + 1)] with p^0 = Er for all three, explicit matrices."""
    g0, gs = dirac()
    Er = sp.Symbol("Er", positive=True)
    A = sp.symbols("A1:4", real=True)
    B = sp.symbols("B1:4", real=True)
    C = sp.symbols("C1:4", real=True)

    def slash(vec):
        return g0 * Er - sum((c * g for c, g in zip(vec, gs)), sp.zeros(4))

    one = sp.eye(4)
    T = sp.expand(((slash(A) + one) * g0 * (slash(B) + one) * g0 * (slash(C) + one)).trace() / 8)
    dAB = sum(a * b for a, b in zip(A, B))
    dBC = sum(a * b for a, b in zip(B, C))
    dAC = sum(a * b for a, b in zip(A, C))
    xd, yd, zd = sp.symbols("xd yd zd")
    cand = sp.Rational(1, 2) * (1 + 3 * Er ** 2 + xd + yd - zd)
    ok_comp = sp.expand(T - cand.subs({xd: dAB, yd: dBC, zd: dAC}, simultaneous=True)) == 0
    # with Er^2 = 1 + 2E (= 1 + p1vec^2), x = p1.p2, y = p2.p3, z = p1.p3 (3-vectors)
    N_tree = sp.expand(cand.subs({Er: sp.sqrt(1 + 2 * E), xd: x, yd: y, zd: z}, simultaneous=True))
    # p2^2 - 1 with p2 = (Er, p2vec): Er^2 - u - 1
    den = sp.expand((Er ** 2 - u - 1).subs(Er, sp.sqrt(1 + 2 * E)))
    return N_tree, den, bool(ok_comp)


# ---------------------------------------------------------------------------------------------------------------

def basis(N):
    """part 2a's q^2 split and basis for a kernel N G0; returns (coefficients, rest, remainder, local L)."""
    N0, L, r = w4.split_q2(N)
    _, c, rest = w4.symmetrize_and_basis(L)
    return {k: sp.expand(v) for k, v in c.items()}, sp.expand(rest), sp.expand(r), L


def basis_deg2(N):
    """As basis(), keeping the local part's degree-2 (lam^2) terms only."""
    N0, L, r = w4.split_q2(N)
    L2 = degree_part(L, 1)
    _, c, rest = w4.symmetrize_and_basis(L2)
    return {k: sp.expand(v) for k, v in c.items()}, sp.expand(rest), sp.expand(r), L


def main(outdir=HERE):
    t0 = time.time()
    ff_d = json.loads((HERE / "d1_form_factors.json").read_text())["exact_in_eps"]
    ff_mu = json.loads((HERE / "d1_chi_mu_engine.json").read_text())
    regions = json.loads((HERE / "d1_chi_mu_regions.json").read_text())["results"]["mu0"]
    words4 = json.loads((HERE / "d1_chi_mu_words4.json").read_text())["results"]
    loc = {"epsilon": eps, "ln_mu": e3a.L}
    dip = sp.sympify(regions["dipole_unit_d_dim_per_Mm"]["sum"], locals=loc)
    wordA = sp.sympify(regions["word_A_d_dim_per_Mm"]["sum"], locals=loc)
    soft41 = sp.sympify(regions["soft_component_chi_per_Mm"], locals=loc)
    cls = {w: sp.sympify(words4["d_dim_classes_per_Mm"][w]["sum"], locals=loc) for w in ("S1", "S2", "W")}
    F4 = {k: sp.sympify(v, locals=loc) for k, v in words4["F4_four_p_words_per_Mm"].items()}
    left = {k: sp.sympify(v, locals=loc) for k, v in words4["left_for_H_L_and_subtraction_mirror_per_Mm"].items()}
    Wc = {k: sp.sympify(v) for k, v in words4["kernels"]["W"]["basis_s12_Q4_E"].items()}

    checks, res = {}, {}

    # 1. velocities
    checks["1_velocities_and_Darwin_factor_from_the_definitions"] = velocity_checks()
    gfun, gexpr = g_of_H4()
    s_chk = sp.Symbol("s_")
    checks["1_velocities_and_Darwin_factor_from_the_definitions"] = bool(
        checks["1_velocities_and_Darwin_factor_from_the_definitions"]
        and sp.expand(gexpr + s_chk / 2) == 0)
    res["dj_g(p^2)"] = str(gexpr)

    # 2. the engine's vertex per region
    comps, nQ, flags = e3a.form_factor_components(6)
    keys0 = sorted(k for k in comps if k[0] == 0)
    hard = comps.get((0, 0, 0), ([0] * (nQ + 1), [0] * (nQ + 1)))
    soft = comps.get((0, 1, 0), ([0] * (nQ + 1), [0] * (nQ + 1)))
    F1h = [sp.cancel(v) for v in hard[0]]
    F2h = [sp.cancel(v) for v in hard[1]]
    F1s = [sp.cancel(v) for v in soft[0]]
    F2s = [sp.cancel(v) for v in soft[1]]
    ok2 = set(keys0) <= {(0, 0, 0), (0, 1, 0)} and all(flags.values())
    rows2 = {}
    for nm, ours, key in (("F1_Q^1", F1h[1], ("F1", "Q^1")), ("F1_Q^2", F1h[2], ("F1", "Q^2")),
                          ("F2_Q^0", F2h[0], ("F2", "Q^0")), ("F2_Q^1", F2h[1], ("F2", "Q^1")),
                          ("F2_Q^2", F2h[2], ("F2", "Q^2"))):
        theirs = sp.sympify(ff_d[key[0]][key[1]], locals=loc)
        eq = sp.cancel(ours - theirs) == 0
        rows2[nm] = {"hard_component": str(ours), "D1_committed": str(theirs), "equal": bool(eq)}
        ok2 = ok2 and eq
    mu_rows = {}
    for m in range(nQ + 1):
        for which, nm in ((0, "F1"), (1, "F2")):
            comp = e3a.assemble(comps, m, which)
            val = e3a.mu0_laurent(comp)
            theirs = sp.sympify(ff_mu[f"{nm}_mu_through_eps0"][f"Q^{m}"], locals=loc)
            eq = sp.simplify(val - theirs) == 0
            mu_rows[f"{nm}_Q^{m}"] = {"hard_plus_soft_through_eps0": str(val), "committed": str(theirs),
                                      "equal": bool(eq)}
            ok2 = ok2 and eq
    checks["2_engine_regions_hard_equals_D1_and_sum_equals_committed_photon_mass"] = bool(ok2)
    res["mu0_component_keys"] = [list(k) for k in keys0]
    res["hard_vs_D1"] = rows2
    res["hard_plus_soft_vs_step3a"] = mu_rows
    res["soft_per_Mm"] = {"F1_Q^0_unrenormalized": str(F1s[0]), "F1_Q^1": str(F1s[1]), "F1_Q^2": str(F1s[2]),
                          "F2_Q^0": str(F2s[0]), "F2_Q^1": str(F2s[1]), "F2_Q^2": str(F2s[2])}
    res["soft_F1_Q^1_over_dipole_unit"] = str(sp.cancel(F1s[1] / dip))

    # 3. F2's soft components
    checks["3_F2_soft_components_vanish"] = all(v == 0 for v in F2s)

    # 4. the single-potential matching
    S2, ok_form, _ = spinor_factor()
    S_ok = ok_form and sp.expand(S2 - (1 - Qv / 8)) == 0
    res["spinor_factor_S_through_lam2"] = str(S2)

    def nr_vertex(with_words=True, sign_dj=1):
        v = dip * (O_dip0(1, 3) + O_dj(1, 3, gfun, sign_dj) + O_darwin(1, 3))
        if with_words:
            v += sum(cls[w] * O_word(w, 1, 3) for w in ("S1", "S2", "W"))
        return on_shell(v)

    def qed_vertex(S):
        # (F1(q^2) - 1)_soft with q^2 = -Qv (Lorentz), times S, through Qv^2 (lam^4)
        F = F1s[1] * (-Qv) + F1s[2] * Qv ** 2
        return degree_part(sp.expand(F * S), 1) + degree_part(sp.expand(F * S), 2)

    nrv = sp.expand(nr_vertex())
    qv = sp.expand(qed_vertex(S2))
    nr_E_free = sp.cancel(sp.diff(nrv, E)) == 0
    diffv = sp.expand(nrv - qv)
    ok4 = S_ok and nr_E_free and sp.cancel(diffv) == 0
    checks["4_single_potential_matching_exact_in_eps_no_E_dependence"] = bool(ok4)
    res["nr_on_shell_vertex_per_Mm"] = {f"Qv^{k}": str(sp.cancel(nrv.coeff(Qv, k))) for k in (1, 2)}
    res["qed_soft_vertex_times_S_per_Mm"] = {f"Qv^{k}": str(sp.cancel(qv.coeff(Qv, k))) for k in (1, 2)}
    res["nr_vertex_pieces_per_unit"] = {
        "O0": str(on_shell(O_dip0(1, 3))), "Odj": str(on_shell(O_dj(1, 3, gfun))), "OD": str(on_shell(O_darwin(1, 3))),
        **{f"O_{w}": str(on_shell(O_word(w, 1, 3))) for w in ("S1", "S2", "W")}}

    # 5. the tree
    N_tree, den, ok_comp = tree_trace()
    cT, restT, rT, LT = basis(sp.expand(N_tree / 2))
    ok5 = ok_comp and sp.expand(den - (2 * E - u)) == 0 and rT == 0 and sp.expand(LT + sp.Rational(1, 2)) == 0
    checks["5_tree_from_its_trace_and_its_local_part"] = bool(ok5)
    res["tree_numerator_N_tree"] = str(N_tree)
    res["tree_local_part_q2_convention"] = str(LT)

    # 6. the kernels, per dipole unit
    Na = sp.expand(O_dj(1, 2, gfun) + O_dj(2, 3, gfun))
    ca, resta, ra, _ = basis(Na)
    Nb = sp.expand(O_darwin(1, 2) + O_darwin(2, 3))
    cb, restb, rb, Lb = basis(Nb)
    # G_FW from the relativistic kinetic energy, first order in beta
    T = sp.Lambda(sp.Symbol("t_"), sp.Symbol("t_") / 2 - beta * sp.Symbol("t_") ** 2 / 8)
    ratio = (E - u / 2) / (T(2 * E) - T(u))
    c1 = sp.cancel(sp.diff(ratio, beta).subs(beta, 0))
    c1_poly = sp.denom(sp.cancel(c1)) == 1 or sp.Poly(sp.denom(sp.cancel(c1)), u, E).is_ground
    Nc = sp.expand((O_dip0(1, 2) + O_dip0(2, 3)) * c1)
    cc, restc, rc, _ = basis(Nc)
    Nc2 = sp.expand(O_dip0(1, 2) * (-qsq(2, 3) / 8) + (-qsq(1, 2) / 8) * O_dip0(2, 3))
    cc2, restc2, rc2, Lc2 = basis(Nc2)
    # recorded, not a check: the Breit-Pauli tree V_FW G_FW V_FW to first order against the Dirac tree T^(0)
    N_fw = sp.expand((1 + c1) * (1 - qsq(1, 2) / 8) * (1 - qsq(2, 3) / 8))
    N_fw1 = degree_part(N_fw, 0) + degree_part(N_fw, 1)
    N0fw, Lfw, rfw = w4.split_q2(N_fw1)
    N0T, _, _ = w4.split_q2(sp.expand(N_tree / 2))
    ratio_nl = sp.expand(degree_part(sp.expand(N0T - N0fw), 1))
    res["tree_breit_pauli_vs_dirac"] = {
        "breit_pauli_local_part_degree0": str(degree_part(Lfw, 0)),
        "dirac_minus_breit_pauli_nonlocal_numerator_degree1": str(ratio_nl),
        "that_difference_free_of_u_Q1_Q2": bool(all(sp.diff(ratio_nl, v_) == 0 for v_ in (u, Q1, Q2))),
        "exact_division": bool(rfw == 0)}
    ok6 = (sp.expand(Na + sp.Rational(1, 2) * w4.numerator_identity("W")) == 0
           and all(sp.expand(ca[k] + sp.Rational(1, 2) * Wc[k]) == 0 for k in ca)
           and sp.expand(Lb) == 0 and sp.expand(Lc2) == 0 and bool(c1_poly)
           and sp.expand(c1 - (2 * E + u) / 4) == 0
           and all(r == 0 for r in (ra, rb, rc, rc2)) and all(r == 0 for r in (resta, restb, restc, restc2)))
    checks["6_kernels_dj_Darwin_relativistic_Born_series"] = bool(ok6)
    res["kernels_per_dipole_unit"] = {
        "a_dj": {k: str(v) for k, v in ca.items()}, "b_Darwin_in_commutator": {k: str(v) for k, v in cb.items()},
        "c_G_FW": {k: str(v) for k, v in cc.items()}, "c_V_FW_Darwin": {k: str(v) for k, v in cc2.items()},
        "c1": str(c1)}

    # the mirror: (F1(q1^2) - 1)_soft T^(0) + (F1(q2^2) - 1)_soft T^(0), local lam^2 part
    def F1soft(Qvec):
        return F1s[1] * (-Qvec) + F1s[2] * Qvec ** 2

    Nm = sp.expand((F1soft(Q1) + F1soft(Q2)) * N_tree / 2)
    cm, restm, rm, _ = basis_deg2(Nm)
    res["mirror_local_lam2_per_Mm"] = {k: str(sp.cancel(v)) for k, v in cm.items()}

    def total(sign_dj=1, mirror=True, gfw=True):
        cad = ca
        if sign_dj != 1:
            Na_ = sp.expand(O_dj(1, 2, gfun, sign_dj) + O_dj(2, 3, gfun, sign_dj))
            cad, _, _, _ = basis(Na_)
        out = {}
        for k in ("s12", "Q4", "E"):
            val = dip * (cad[k] + cb[k] + (cc[k] if gfw else 0) + cc2[k])
            if mirror:
                val -= cm[k]
            out[k] = sp.cancel(val)
        return out

    rest = total()
    ok7 = all(sp.cancel(rest[k] - left[k]) == 0 for k in rest) and rm == 0 and restm == 0
    tot = {k: sp.cancel((wordA if k == "s12" else 0) + F4[k] + rest[k]) for k in rest}
    ok7 = ok7 and sp.cancel(tot["s12"] - soft41) == 0 and tot["Q4"] == 0 and tot["E"] == 0
    checks["7_rest_equals_left_and_words_give_the_soft_region"] = bool(ok7)
    res["rest_per_Mm"] = {k: str(v) for k, v in rest.items()}
    res["rest_in_units_of_S"] = {k: str(sp.cancel(v * 6 * eps)) for k, v in rest.items()}
    res["left_part2a_per_Mm"] = {k: str(v) for k, v in left.items()}
    res["wordA_plus_F4_plus_rest_per_Mm"] = {k: str(v) for k, v in tot.items()}
    res["soft_region_run41_per_Mm"] = str(soft41)
    res["pieces_in_units_of_S"] = {
        "a_dj": {k: str(sp.cancel(dip * ca[k] * 6 * eps)) for k in ca},
        "c_G_FW": {k: str(sp.cancel(dip * cc[k] * 6 * eps)) for k in cc},
        "minus_mirror": {k: str(sp.cancel(-cm[k] * 6 * eps)) for k in cm}}

    # 8. negative controls
    ctl = {}
    for nm, kw in (("dj_wrong_sign", {"sign_dj": -1}), ("mirror_left_out", {"mirror": False}),
                   ("G_FW_correction_left_out", {"gfw": False})):
        r_ = total(**kw)
        ctl[nm] = {"rest": {k: str(v) for k, v in r_.items()},
                   "equals_left": bool(all(sp.cancel(r_[k] - left[k]) == 0 for k in r_))}
    qv_noD = sp.expand(qed_vertex(sp.Integer(1)))
    ctl["S_without_Darwin_term_matches"] = bool(sp.expand(nrv - qv_noD) == 0)
    nrv_now = sp.expand(nr_vertex(with_words=False))
    ctl["vertex_without_four_p_words_matches"] = bool(sp.expand(nrv_now - qv) == 0)
    ctl["vertex_without_four_p_words_E_dependence"] = str(sp.cancel(sp.expand(sp.diff(nrv_now, E))))
    res["negative_controls"] = ctl
    checks["8_negative_controls_fail"] = not (ctl["dj_wrong_sign"]["equals_left"] or ctl["mirror_left_out"]["equals_left"]
                                              or ctl["G_FW_correction_left_out"]["equals_left"]
                                              or ctl["S_without_Darwin_term_matches"]
                                              or ctl["vertex_without_four_p_words_matches"])

    out = {
        "stage": "W5 D1 part 2, step 3d part 2b (NOTES 51g item 2): H_L's dipole class and the mirror of T^(1)'s "
                 "subtraction in the two-Coulomb amplitude, d = 3 - 2 eps, massive photon",
        "units": "alpha/pi; m = 1; Feynman-gauge photon of mass mu; (4 pi)^eps Gamma(1 + eps) pulled out; per Mm = "
                 "mu^(-2 eps); one unit of S = Mm/(6 eps); dipole unit Mm/(3 eps); s12 = q1.q2, Q4 = q1^2 + q2^2 "
                 "(4-vectors), E = p1^2/2; Qv = q-vector squared at one vertex",
        "checks": checks, "all_checks_pass": all(checks.values()), "results": res,
        "inputs": ["helium/w5/d1_chi_mu_engine.py (form_factor_components) and .json (F1, F2 at photon mass)",
                   "helium/w5/d1_form_factors.json (exact_in_eps)",
                   "helium/w5/d1_chi_mu_regions.json (mu0: dipole unit, word A, soft region)",
                   "helium/w5/d1_chi_mu_words4.py (dot, O_vertex, numerator_identity, split_q2, symmetrize_and_basis)"
                   " and .json (classes, F4, left, W kernel)"],
        "seconds": round(time.time() - t0, 1)}
    (outdir / "d1_chi_mu_hl.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")

    lines = ["W5 D1 part 2, step 3d part 2b: H_L's dipole class and the mirror of the subtraction",
             f"(units: {out['units']})", ""]
    lines.append(f"Soft vertex from step 3a's engine (per Mm): {res['soft_per_Mm']}")
    lines.append(f"  F1 soft slope over the dipole unit: {res['soft_F1_Q^1_over_dipole_unit']}")
    lines.append(f"Spinor factor S through lam^2: {res['spinor_factor_S_through_lam2']}")
    lines.append(f"Low-energy on-shell vertex (per Mm): {res['nr_on_shell_vertex_per_Mm']}")
    lines.append(f"QED soft vertex times S (per Mm):   {res['qed_soft_vertex_times_S_per_Mm']}")
    lines.append(f"Tree numerator: {res['tree_numerator_N_tree']}; local part: {res['tree_local_part_q2_convention']}")
    lines.append("Two-Coulomb local parts per dipole unit (s12, Q4, E):")
    for k, v in res["kernels_per_dipole_unit"].items():
        lines.append(f"  {k}: {v}")
    lines.append(f"Mirror's local lam^2 part (per Mm): {res['mirror_local_lam2_per_Mm']}")
    lines.append(f"Pieces in units of S: {res['pieces_in_units_of_S']}")
    lines.append(f"Rest = dip x (a + b + c) - mirror (per Mm): {res['rest_per_Mm']}; units of S: "
                 f"{res['rest_in_units_of_S']}")
    lines.append(f"Part 2a's left for H_L and the mirror (per Mm): {res['left_part2a_per_Mm']}")
    lines.append(f"Word A + F4 + rest (per Mm): {res['wordA_plus_F4_plus_rest_per_Mm']}; run 41's soft region: "
                 f"{res['soft_region_run41_per_Mm']}")
    lines.append("Negative controls: " + json.dumps({k: (v["equals_left"] if isinstance(v, dict) else v)
                                                      for k, v in ctl.items()}))
    lines.append("")
    for k, v in checks.items():
        lines.append(f"check {k}: {'pass' if v else 'FAIL'}")
    lines.append(f"all checks pass: {out['all_checks_pass']}  ({out['seconds']} s)")
    (outdir / "d1_chi_mu_hl_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return out


if __name__ == "__main__":
    main()
