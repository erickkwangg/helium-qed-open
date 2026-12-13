"""Task H4, item (iv), step 2: Feynman gauge and Coulomb gauge as one exact operator identity
(exploratory, DEVIATIONS.md D-003).

Step 1 (h4_gauge.py) showed, in X1's kernel engine, that the longitudinal and scalar parts of ONE
photon cancel down to the instantaneous Coulomb potential at every retardation order. Its plan for
step 2 was to build the two-photon classes (a longitudinal or scalar photon in flight together
with a transverse one) time ordering by time ordering. This script replaces that enumeration by
one exact operator identity, from which every time ordering at every order in e follows.

Setup (standard NRQED at the level of the minimal coupling; nothing taken from PYP20). Two
electrons at r_1, r_2 in d = 3, mass m, charge e, p_a = -i grad_a. Photon modes in the Bargmann
(Fock) representation: annihilation = d/du, creation = u (so [a, a+] = 1). Feynman gauge for one
pair of modes q = +k, -k (k = kappa z^; the pair is needed, see control (d)), each with a
longitudinal component (polarization q^, variable u_q) and a scalar component (variable v_q,
indefinite metric: a_S = -d/dv, a_S+ = v, so [a_S, a_S+] = -1, and free energy -omega a_S+ a_S =
+omega v d/dv >= 0). One transverse mode (k2, polarization e2, variable w) stands for any set of
transverse photons (Coulomb gauge's photons; e2.k2 = 0 is not even needed). V(r_1, r_2) is an
arbitrary multiplicative potential (nucleus, and anything else that commutes with positions).

  A_L(r)  = sum_q c q^ (a_Lq e^{iq.r} + a_Lq+ e^{-iq.r}),   A0(r) = sum_q c (a_Sq e^{iq.r} + h.c.)
  A_T(r)  = c2 e2 (a_2 e^{ik2.r} + a_2+ e^{-ik2.r})
  H_F = sum_a (p_a - e A_T(r_a) - e A_L(r_a))^2/2m + V + e sum_a A0(r_a)
        + nu a_2+ a_2 + omega sum_q (a_Lq+ a_Lq - a_Sq+ a_Sq)                       (Feynman gauge)
  H_C = sum_a (p_a - e A_T(r_a))^2/2m + V + V_C + nu a_2+ a_2,
        V_C = (e^2 c^2/omega) sum_q rho_q rhobar_q,  rho_q = sum_a e^{iq.r_a}         (Coulomb gauge)

V_C is the instantaneous Coulomb potential carried by the mode pair (its electron-1/electron-2
cross terms are the e-e Coulomb potential once summed over k; its diagonal terms are constants).
The longitudinal field is a gradient, A_L(r_a) = grad_a Chi, with
  Chi = sum_a sum_q (c/(i kappa)) (a_Lq e^{iq.r_a} - a_Lq+ e^{-iq.r_a}),
and U = exp(i e Chi). What is checked (exact, SymPy, on a generic test function
F(r_1, r_2, u_+, u_-, v_+, v_-, w), so as an identity between differential operators):

 1. The frame change is exact at second order. Route A (two electrons): since U+ (XY) U =
    (U+ X U)(U+ Y U), transform the pieces of H_F. For each kinetic momentum Pi_a^j = p_a^j -
    e A_T^j(r_a) - e A_L^j(r_a): ad_Chi^2(Pi) F = 0 and U+ Pi U = p_a^j - e A_T^j(r_a) exactly, so
    U+ sum_a Pi_a^2/2m U = sum_a (p_a - e A_T)^2/2m (the A^2 seagull included). For the free fields:
    ad_Chi^3(H_rad) F = 0, so U+ H_rad U = H_rad - ie[Chi, H_rad] + (-ie)^2/2 [Chi, [Chi, H_rad]]
    exactly. V and A0 commute with Chi. Route B (one electron, a second route): the same series
    on the whole H_F, with ad_Chi^3(H_F) F = 0 computed.
 2. The identity, for omega = kappa:
        U+ H_F U = H_C + H_null,
        H_null = omega sum_q (a_Lq+ a_Lq - a_Sq+ a_Sq) - e c sum_q (rho_q b_q + rhobar_q b_q+),
        b_q = a_Lq - a_Sq.
    So after the unitary change of frame the longitudinal and scalar photons couple to the
    electrons only through b_q, and the Coulomb potential V_C appears in the Hamiltonian.
 3. b_q is a null mode: [b_q, b_q+] = 0. In the variables beta = u - v, delta = (u + v)/2 one has
    b = d/d delta, b+ = beta, and the free part is omega (beta d/d beta + delta d/d delta). Checked
    on the monomials beta^n delta^l (n, l <= 3): H_null never raises the delta degree, and on
    delta-independent functions it only raises the beta degree (creation, b+ = beta) or keeps it
    (free energy n omega). So U+ H_F U is block-triangular: its eigenvalues are those of
    H_C + (n + l) omega, n, l >= 0, and the eigenvalue that continues from the unperturbed level
    E_0 is H_C's own, to all orders in e.
 4. Controls (each must fail): (a) half the seagull (e^2/4m instead of e^2/2m in front of A^2);
    (b) a scalar photon with the positive metric (b is then not null and H_null mixes the
    sectors); (c) omega != kappa (the photon energy must equal |k|); (d) only the mode +k, without
    its partner -k (then [Chi(r), grad Chi(r')] != 0: ad_Chi^2(Pi_a^z) = (c^2/kappa)(2 + 2 cos
    kappa(z1 - z2)), and U+ Pi U keeps an e^2 term, a constant one-body shift plus a two-body
    term).

Consequence (the standard gauge-invariance theorem, here in code; the last step is the linear
algebra of item 3): the Rayleigh-Schroedinger energy of the reference state |psi, 0> is the same
in Feynman gauge and in Coulomb gauge (V_ee in H), order by order in e, for every photon momentum
(away from the resonant momenta of an excited level, where single terms have poles that cancel in
the sum; NOTES.md 5j, limit 5) and any set of transverse photons (product over commuting pairs). At order e^4 this is the statement step 1 left as a judgment:
the sum over all time orderings with one longitudinal or scalar photon and one transverse photon
(single vertices on either electron, the seagull with a longitudinal leg, the reducible orderings
with the reference state in between, and the second-order (wave-function) terms) is exactly what
Coulomb gauge gets by having V_ee in H. With V_ee also put into H_F, the counterterm -V_ee of the
plan cancels the V_C produced here. Limits: minimal coupling only (p.A, A^2, rho A0); the spin
vertex sigma.B is unaffected (curl of a gradient is zero, and U commutes with sigma and A_T), but
the higher NRQED vertices (the E_7-E_11 analogues, with E fields) are not covered; one pair of
gauge modes at a time (pairs commute, so U is a product over pairs).

Run:  python3 h4_gauge_allorders.py   (writes h4_gauge_allorders_output.txt)
"""

import pathlib
import time

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
I = sp.I

kap, om, nu, m, e, c, c2 = sp.symbols("kappa omega nu m e c c2", positive=True)
K2 = sp.symbols("k2x k2y k2z", real=True)
E2 = sp.symbols("e2x e2y e2z", real=True)
R = (sp.symbols("x1 y1 z1", real=True), sp.symbols("x2 y2 z2", real=True))
U_ = {+1: sp.Symbol("u_p"), -1: sp.Symbol("u_m")}   # longitudinal modes q = +k, -k
V_ = {+1: sp.Symbol("v_p"), -1: sp.Symbol("v_m")}   # scalar modes
W = sp.Symbol("w")                                   # transverse mode
POT = sp.Function("V")(*R[0], *R[1])


class Model:
    """The operators for one choice of conventions. Defaults are the physical ones; the keyword
    arguments switch on the controls of item 4."""

    def __init__(self, electrons=(0, 1), modes=(+1, -1), seagull=sp.Integer(1), metric=-1,
                 omega=None):
        self.electrons = electrons
        self.modes = modes
        self.seagull = seagull          # 1: (e^2/2m) A^2 from (p - eA)^2/2m
        self.metric = metric            # -1: [a_S, a_S+] = -1 (Feynman gauge)
        self.omega = kap if omega is None else omega
        self.vars = [x for a in electrons for x in R[a]] + [U_[q] for q in modes] \
            + [V_[q] for q in modes] + [W]
        self.F = sp.Function("F")(*self.vars)

    # plane waves
    def ph(self, a, q):
        return sp.exp(I * q * kap * R[a][2])

    def ph2(self, a, s):
        return sp.exp(I * s * sum(K2[j] * R[a][j] for j in range(3)))

    def rho(self, q):
        return sum(self.ph(a, q) for a in self.electrons)

    # photon operators (Bargmann representation)
    def aL(self, q, f):
        return sp.diff(f, U_[q])

    def aLd(self, q, f):
        return U_[q] * f

    def aS(self, q, f):
        # metric -1: a_S = -d/dv, so [a_S, a_S+] = -1 (Feynman gauge); metric +1: a_S = d/dv
        return self.metric * sp.diff(f, V_[q])

    def aSd(self, q, f):
        return V_[q] * f

    def a2(self, f):
        return sp.diff(f, W)

    def a2d(self, f):
        return W * f

    # fields at electron a, component j
    def A_L(self, a, j, f):
        if j != 2:
            return sp.Integer(0)
        return sum(c * q * (self.ph(a, q) * self.aL(q, f) + self.ph(a, -q) * self.aLd(q, f))
                   for q in self.modes)

    def A_T(self, a, j, f):
        return c2 * E2[j] * (self.ph2(a, +1) * self.a2(f) + self.ph2(a, -1) * self.a2d(f))

    def A0(self, a, f):
        return sum(c * (self.ph(a, q) * self.aS(q, f) + self.ph(a, -q) * self.aSd(q, f))
                   for q in self.modes)

    # kinetic term (p - eA)^2/2m with the seagull coefficient as a parameter
    def kinetic(self, f, longitudinal=True):
        tot = sp.Integer(0)
        for a in self.electrons:
            for j in range(3):
                def A(g, a=a, j=j):
                    out = self.A_T(a, j, g)
                    if longitudinal:
                        out += self.A_L(a, j, g)
                    return out

                def p(g, a=a, j=j):
                    return -I * sp.diff(g, R[a][j])

                pp = p(p(f))
                pa = p(A(f)) + A(p(f))
                aa = A(A(f))
                tot += (pp - e * pa + self.seagull * e**2 * aa) / (2 * m)
        return tot

    def free(self, f):
        out = nu * self.a2d(self.a2(f))
        for q in self.modes:
            out += self.omega * self.aLd(q, self.aL(q, f)) + self._free_scalar(q, f)
        return out

    def _free_scalar(self, q, f):
        # indefinite metric: H = -omega a_S+ a_S = omega v d/dv; positive metric: omega a_S+ a_S
        if self.metric == -1:
            return -self.omega * self.aSd(q, self.aS(q, f))
        return self.omega * self.aSd(q, self.aS(q, f))

    def H_F(self, f):
        out = self.kinetic(f) + POT * f + self.free(f)
        for a in self.electrons:
            out += e * self.A0(a, f)
        return out

    def chi(self, f):
        return sum((c / (I * kap)) * (self.ph(a, q) * self.aL(q, f) - self.ph(a, -q) * self.aLd(q, f))
                   for a in self.electrons for q in self.modes)

    def ad_chi(self, op):
        return lambda f: self.chi(op(f)) - op(self.chi(f))

    def b(self, q, f):
        return self.aL(q, f) - self.aS(q, f)

    def bd(self, q, f):
        return self.aLd(q, f) - self.aSd(q, f)

    def H_null(self, f):
        out = sp.Integer(0)
        for q in self.modes:
            out += self.omega * self.aLd(q, self.aL(q, f)) + self._free_scalar(q, f)
            out += -e * c * (self.rho(q) * self.b(q, f) + self.rho(-q) * self.bd(q, f))
        return out

    def V_C(self):
        return sum(e**2 * c**2 / kap * self.rho(q) * self.rho(-q) for q in self.modes)

    def H_C(self, f):
        return self.kinetic(f, longitudinal=False) + POT * f + self.V_C() * f + nu * self.a2d(self.a2(f))


def canon(expr):
    """Canonical form for comparing: combine the plane waves, expand."""
    return sp.expand(sp.powsimp(sp.expand(expr), combine="exp"))


def frame_change(model, check_termination=True):
    """U+ H_F U F from the BCH series, and the termination check of item 1: ad_Chi^3(H_F) F."""
    F = model.F
    ad1 = model.ad_chi(model.H_F)
    ad2 = model.ad_chi(ad1)
    h = model.H_F(F)
    a1 = ad1(F)
    a2 = ad2(F)
    a3 = canon(model.ad_chi(ad2)(F)) if check_termination else None
    lhs = h - I * e * a1 + (-I * e) ** 2 / 2 * a2
    return lhs, a3


def identity_residual(model, check_termination=True):
    """U+ H_F U F - (H_C + H_null) F in canonical form (zero for the physical model), and
    ad_Chi^3(H_F) F (zero when the BCH series terminates; None if not computed)."""
    lhs, a3 = frame_change(model, check_termination)
    rhs = model.H_C(model.F) + model.H_null(model.F)
    return canon(lhs - rhs), a3


# ------------------------------------------------------------------ items 1-2 piece by piece
# U+ (X Y) U = (U+ X U)(U+ Y U). With H_F = sum_{a,j} (Pi_a^j)^2/2m + V + e sum_a A0(r_a) + H_rad and
# the kinetic momenta Pi_a^j = p_a^j - e A_T^j(r_a) - e A_L^j(r_a), it is therefore enough to
# transform each Pi_a^j and H_rad, and to check that V and A0 commute with Chi. This is the route
# used for two electrons (cheap); the brute-force route on the whole H_F (identity_residual) is
# run for one electron as a second route.

def bch(model, op, order=2):
    """sum_{n <= order} (-ie)^n/n! ad_Chi^n(op) F, and the list [ad_Chi^n(op) F, n = 0..order+1];
    the last entry must vanish for the series U+ op U to end at that order."""
    F = model.F
    terms, cur = [], op
    for n in range(order + 2):
        terms.append(canon(cur(F)))
        cur = model.ad_chi(cur)
    lhs = sum((-I * e) ** n / sp.factorial(n) * terms[n] for n in range(order + 1))
    return canon(lhs), terms


def kinetic_momentum(model, a, j):
    def Pi(f):
        return -I * sp.diff(f, R[a][j]) - e * (model.A_T(a, j, f) + model.A_L(a, j, f))
    return Pi


def check_kinetic_momenta(model):
    """Rows (a, j, residual, ad^2, ad^3): residual = U+ Pi_a^j U F - (p_a^j - e A_T^j(r_a)) F with
    the series to second order. For the pair +k, -k: ad_Chi^2(Pi) F = 0, so U+ Pi U = Pi + e grad Chi
    exactly and the residual is zero."""
    rows = []
    for a in model.electrons:
        for j in range(3):
            lhs, terms = bch(model, kinetic_momentum(model, a, j), order=2)
            target = -I * sp.diff(model.F, R[a][j]) - e * model.A_T(a, j, model.F)
            rows.append((a, j, canon(lhs - target), terms[2], terms[3]))
    return rows


def check_free_fields(model):
    """U+ H_rad U F (series to second order) plus e sum_a A0(r_a) F, minus
    (nu a2+ a2 + H_null + V_C) F; and ad_Chi^3(H_rad) F (zero: the series ends)."""
    lhs, terms = bch(model, model.free, order=2)
    a0 = sum(e * model.A0(a, model.F) for a in model.electrons)
    target = nu * model.a2d(model.a2(model.F)) + model.H_null(model.F) + model.V_C() * model.F
    return canon(lhs + a0 - target), terms[3]


def check_commuting(model):
    """[Chi, V] F and [Chi, A0(r_a)] F (both zero: U leaves V and A0 unchanged)."""
    F = model.F
    pot = canon(model.chi(POT * F) - POT * model.chi(F))
    a0 = [canon(model.ad_chi(lambda f, a=a: model.A0(a, f))(F)) for a in model.electrons]
    return pot, a0


# ------------------------------------------------------------------ item 3: the null mode

BETA, DELTA = sp.symbols("beta delta")


def null_mode_check(metric=-1, nmax=3):
    """Act with H_null (one mode q = +k, one electron's plane waves kept symbolic as rho, rhob)
    on beta^n delta^l, u = delta + beta/2, v = delta - beta/2, and return, for every (n, l), the
    result as a polynomial in beta, delta. The physical (metric -1) result must be
    (n + l) omega beta^n delta^l - e c (rho l beta^n delta^(l-1) + rhob beta^(n+1) delta^l)."""
    u, v = U_[+1], V_[+1]
    rho_, rhob = sp.symbols("rho rhob")
    om_ = kap

    def aS(f):
        return sp.diff(f, v) if metric == +1 else -sp.diff(f, v)

    def Hn(f):
        free = om_ * u * sp.diff(f, u) + (-om_ * v * aS(f) if metric == -1 else om_ * v * aS(f))
        bf = sp.diff(f, u) - aS(f)
        bdf = u * f - v * f
        return free - e * c * (rho_ * bf + rhob * bdf)

    rows = {}
    for n in range(nmax + 1):
        for l in range(nmax + 1):
            mono = (u - v) ** n * ((u + v) / 2) ** l
            res = sp.expand(Hn(mono))
            # rewrite in beta, delta
            res_bd = sp.expand(res.subs({u: DELTA + BETA / 2, v: DELTA - BETA / 2},
                                        simultaneous=True))
            expected = sp.expand((n + l) * om_ * BETA**n * DELTA**l
                                 - e * c * (rho_ * l * BETA**n * DELTA**(l - 1)
                                            + rhob * BETA**(n + 1) * DELTA**l))
            rows[(n, l)] = (res_bd, sp.expand(res_bd - expected) == 0)
    return rows


def commutator_b_bdag(metric=-1):
    """[b, b+] on a test function of (u, v): 0 for the indefinite metric, 2 for the positive one."""
    u, v = U_[+1], V_[+1]
    f = sp.Function("f")(u, v)

    def aS(g):
        return sp.diff(g, v) if metric == +1 else -sp.diff(g, v)

    def b(g):
        return sp.diff(g, u) - aS(g)

    def bd(g):
        return u * g - v * g

    return sp.simplify(sp.expand(b(bd(f)) - bd(b(f))) / f)


# ------------------------------------------------------------------ main

def main(path=None):
    lines = []

    def out(x=""):
        print(x, flush=True)
        lines.append(str(x))

    t0 = time.time()
    out("Task H4, item (iv), step 2: Feynman gauge = Coulomb gauge as one operator identity "
        "(h4_gauge_allorders.py)")
    out("Exploratory (DEVIATIONS.md D-003). Exact (SymPy), differential operators on a generic "
        "test function F.")
    out()
    phys = Model()
    out("1.-2. Physical model: two electrons in d = 3, gauge mode pair q = +k, -k (longitudinal + "
        "scalar, metric -1),")
    out("      one transverse mode (k2, e2 generic), V(r1, r2) arbitrary, omega = kappa = |k|")
    out("   Route A (piece by piece; U+ (XY) U = (U+ X U)(U+ Y U)):")
    rows = check_kinetic_momenta(phys)
    out(f"   kinetic momenta Pi_a^j = p_a^j - e A_T^j - e A_L^j, a = 1, 2, j = x, y, z ({len(rows)} rows):")
    out(f"      ad_Chi^2(Pi) F = 0 for all: {all(r[3] == 0 for r in rows)};  "
        f"U+ Pi U F = (p - e A_T) F for all: {all(r[2] == 0 for r in rows)}")
    out("      so U+ sum_a (p_a - e A_T - e A_L)^2/2m U = sum_a (p_a - e A_T)^2/2m exactly "
        "(the seagull's (e^2/2m) A^2 included)")
    res_free, a3_free = check_free_fields(phys)
    out(f"   free fields: ad_Chi^3(H_rad) F = {a3_free};  U+ H_rad U F + e sum_a A0 F - "
        f"(nu a2+ a2 + H_null + V_C) F = {res_free}")
    pot, a0 = check_commuting(phys)
    out(f"   [Chi, V] F = {pot};  [Chi, A0(r_a)] F = {a0}")
    out("   => U+ H_F U = H_C + H_null exactly, with")
    out(f"      V_C = {canon(phys.V_C())}")
    out(f"   ({time.time() - t0:.0f} s)")
    t1 = time.time()
    out("   Route B (brute force on the whole H_F, one electron):")
    res, a3 = identity_residual(Model(electrons=(0,)))
    out(f"      ad_Chi^3(H_F) F = {a3};  U+ H_F U F - (H_C + H_null) F = {res}")
    out(f"   ({time.time() - t1:.0f} s)")
    out()
    out("3. The null mode b = a_L - a_S (one mode; beta = u - v, delta = (u + v)/2)")
    out(f"   [b, b+] with the indefinite metric (Feynman gauge): {commutator_b_bdag(-1)}")
    rows = null_mode_check(-1)
    out("   H_null beta^n delta^l = (n + l) omega beta^n delta^l - e c (rho l beta^n delta^(l-1) "
        "+ rhob beta^(n+1) delta^l),")
    out(f"   n, l = 0..3: {all(ok for _, ok in rows.values())} ({len(rows)} monomials)")
    out("   So the delta degree never rises, delta-independent functions stay delta-independent, and "
        "on them")
    out("   H_null only creates (b+ = beta) or counts (n omega): U+ H_F U is block-triangular, its "
        "eigenvalues are")
    out("   those of H_C + (n + l) omega, and the level that continues from E_0 is H_C's own, to all "
        "orders in e.")
    out()
    out("4. Controls (each must give a nonzero residual or fail the null-mode test)")
    t1 = time.time()
    r_a, _ = identity_residual(Model(electrons=(0,), seagull=sp.Rational(1, 2)), False)
    out(f"   (a) half the seagull (route B, one electron): residual zero? {r_a == 0}")
    out(f"       residual = {sp.factor(r_a) if r_a != 0 else 0}"[:400])
    out(f"   (b) positive metric for the scalar photon: [b, b+] = {commutator_b_bdag(+1)}; "
        f"null-mode form holds for all monomials? "
        f"{all(ok for _, ok in null_mode_check(+1).values())}")
    r_c, _ = check_free_fields(Model(electrons=(0,), omega=om))
    out(f"   (c) photon energy omega != |k| = kappa (free fields, one electron): residual zero? "
        f"{r_c == 0}")
    out(f"       residual = {sp.factor(r_c) if r_c != 0 else 0}"[:400])
    out(f"       ... and at omega = kappa: {canon(r_c.subs(om, kap))}")
    r_c2, _ = identity_residual(Model(electrons=(0,), omega=om), False)
    out(f"       route B with omega != kappa: residual zero? {r_c2 == 0}; at omega = kappa: "
        f"{canon(r_c2.subs(om, kap))}")
    single = Model(modes=(+1,))
    rows_d = check_kinetic_momenta(single)
    out("   (d) the mode +k alone, without -k (two electrons, kinetic momenta):")
    for a, j, res_d, ad2_d, ad3_d in rows_d:
        if j == 2:
            g_d = sp.simplify(canon(ad2_d / single.F))
            out(f"       electron {a + 1}, z: ad_Chi^2(Pi) = g F with g = {g_d}; ad_Chi^3(Pi) F = {ad3_d}")
            out(f"          U+ Pi U F - (p - e A_T) F = {sp.simplify(res_d / single.F)} * F")
    out(f"       x, y components: residual zero? {all(r[2] == 0 for r in rows_d if r[1] != 2)}")
    out("       (one travelling wave: [Chi(r), grad Chi(r')] != 0, so U+ Pi_a U keeps the e^2 term "
        "(e^2 c^2/kappa) z^ sum_b cos k.(r_a - r_b):")
    out("        a constant one-body shift (b = a) plus a two-body term (b != a); the pair +k, -k "
        "cancels both)")
    out(f"   ({time.time() - t1:.0f} s)")
    out()
    out("Conclusion: for the minimal-coupling NRQED Hamiltonian, Feynman gauge is unitarily "
        "equivalent to Coulomb")
    out("gauge (V_ee in H) plus a decoupled null mode, exactly (one transverse mode here; any set "
        "by the same argument).")
    out("So the exact reference-state energy agrees order by order in e: at e^4 the time orderings "
        "with one longitudinal")
    out("or scalar photon and one transverse photon (seagull legs, reducible orderings, "
        "second-order terms and the")
    out("counterterm -V_ee included) add up to zero, as in Coulomb gauge. The controls show that the "
        "identity needs the")
    out("factor 2 of the seagull, the indefinite metric, omega = |k|, and the k, -k pairing. This is "
        "a statement about")
    out("exact energies, not about any implementation's time orderings.")
    text = "\n".join(lines) + "\n"
    if path is None:
        path = HERE / "h4_gauge_allorders_output.txt"
    pathlib.Path(path).write_text(text)
    return text


if __name__ == "__main__":
    main()
