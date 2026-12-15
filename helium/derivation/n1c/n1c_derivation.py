#!/usr/bin/env python3
"""Task N1c (checker, blind), part 1: the two-photon exchange between one core oscillator and a
static outer electron, derived class by class, and its identity with the printed potential.

Exploratory (DEVIATIONS.md D-007). Written without reading N1's or N3's code or notes.

Run from the repository root:

    python helium/derivation/n1c/n1c_derivation.py > helium/derivation/n1c/n1c_derivation_output.txt

Conventions: Gaussian atomic units, e = m = hbar = 1, c = 1/alpha. Coulomb gauge. One core
oscillator: ground state 0, a p level n (three sublevels) at excitation energy w, dipole strength
d^2 = sum_m |<n m|r|0>|^2, oscillator strength f = (2/3) w d^2, and p_n0 = i w r_n0 (from
p = i[H, r]). Any core response is a positive sum of such oscillators (TRK: sum f = 1 per electron),
so every step below is per oscillator. Dipole approximation for the core (A evaluated at 0).
The outer electron is static at R (a real wave packet g; intermediate states of the outer electron
cost no energy, so they are summed by closure), and enters to first order in 1/m through
p.A and A^2/2. For a transverse photon (eps.k = 0) and a real function V(x):
    <g| (eps.p) e^{ik.x} V |g> = -(i/2) e^{ik.R} eps.grad V(R)   (V acts first)
    <g| V (eps.p) e^{ik.x} |g> = +(i/2) e^{ik.R} eps.grad V(R)   (p.A acts first)
The Coulomb interaction of the outer electron with the core dipole is V_C = r_1 . E(x),
E(x) = x/|x|^3.

Classes:
    T : core p.A twice, outer seagull once (the reviewer RV1's mechanism),
    SS: core seagull and outer seagull,
    CT: Coulomb dipole C, core p.A (P), outer p.A (O).

Printed potential: arXiv:1007.1440v1 (J. F. Babb, review), eq. (ION-ALL) with F(k) just below it
and I(x) defined after eq. (CP-trig):
    V(r) = (e^2/pi) lambda_C lim_{mu->0} int_0^inf dk e^{-mu k} k^4 F(k) I(kr),
    F(k) = sum_u f_u / [E_u0 (E_u0 + E_k)],  E_k = c k,  lambda_C = 1/c,
    I(x) = sin(2x)(x^-2 - 5x^-4 + 3x^-6) + cos(2x)(2x^-3 - 6x^-5).
"""

import itertools
import json
import pathlib
import time

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT_JSON = HERE / "n1c_derivation.json"

RESULTS = {}

# Symbols shared by the exact parts.
w, om, omp = sp.symbols("w omega omega_p", positive=True)
f, c, R = sp.symbols("f c R", positive=True)
y, xs, eps = sp.symbols("y x epsilon", positive=True)
xi = sp.symbols("xi", positive=True)

# Kernels in the imaginary-frequency form (y = xi R / c).
Pe = sp.exp(-y) * (1 + 3 / y + 3 / y**2)          # e^{-y}(1 + 3/y + 3/y^2)
Ppoly = y**4 + 2 * y**3 + 5 * y**2 + 6 * y + 3    # P(y) of the printed / Casimir-Polder form
K_CT = Pe - 3 / y**2                               # CT:   E = -(2/(pi c^2 R^4)) int dxi alpha K_CT
K_TSS = (y**2 / 3) * (2 * sp.exp(-2 * y) + (3 / y**2 - Pe) ** 2)   # T+SS: -(1/(pi c^2 R^4)) ...
K_SSy = 2 * sp.exp(-2 * y) + (3 / y**2 - Pe) ** 2  # SS:   -(1/(3 pi c^3 R^3)) int dy K_SSy
K_TOT = (sp.exp(-2 * y) * Ppoly - 3) / y**2        # total: -(1/(pi c^2 R^4)) int dxi alpha K_TOT


def say(*a):
    print(*a, flush=True)


def header(title):
    say()
    say("=" * 100)
    say(title)
    say("=" * 100)


# =================================================================================================
# 1. Time orderings
# =================================================================================================
def ct_orderings():
    """All 3! orderings of C, P, O. Returns rows and the sum of phase_P*phase_O/(E1 E2)."""
    rows, total = [], sp.Integer(0)
    for perm in itertools.permutations("CPO"):
        core, photon, energies = 0, 0, []
        phase_p = phase_o = None
        for i, v in enumerate(perm):
            if v == "C":
                core ^= 1
            elif v == "P":
                # <n|p|0> = +i w <n|r|0> (core goes up); <0|p|n> = -i w <0|r|n> (core goes down)
                phase_p = sp.I * w if core == 0 else -sp.I * w
                core ^= 1
                photon ^= 1          # first of {P, O} creates the photon, the second absorbs it
            else:
                # O later in time than C: operator order O.C -> -(i/2); O earlier: +(i/2)
                phase_o = -sp.I / 2 if i > perm.index("C") else sp.I / 2
                photon ^= 1
            if i < 2:
                energies.append(w * core + om * photon)
        # third order: V V V / ((E0 - E_J)(E0 - E_I)) = V V V / (E_I E_J)
        term = phase_p * phase_o / (energies[0] * energies[1])
        rows.append(("".join(perm), energies, sp.simplify(term)))
        total += term
    return rows, sp.factor(sp.simplify(total))


def t_orderings():
    """The three distinct orderings of {P, P, S}. Photon a hangs on the first P in time, photon b
    on the second; the seagull S touches both. Returns rows and sum of (core phase)/(E1 E2)."""
    rows, total = [], sp.Integer(0)
    for perm in sorted(set(itertools.permutations("PPS"))):
        core, photons, energies, phase, seen = 0, set(), [], sp.Integer(1), 0
        for i, v in enumerate(perm):
            if v == "P":
                lab = "a" if seen == 0 else "b"
                seen += 1
                phase *= sp.I * w if core == 0 else -sp.I * w
                core ^= 1
                photons ^= {lab}
            else:
                photons ^= {"a", "b"}
            if i < 2:
                energies.append(w * core + (om if "a" in photons else 0) + (omp if "b" in photons else 0))
        term = phase / (energies[0] * energies[1])
        rows.append(("".join(perm), energies, sp.simplify(term)))
        total += term
    return rows, sp.factor(sp.simplify(total))


def ss_orderings():
    """Core seagull S1 and outer seagull S2: two orderings, intermediate state = the photon pair.
    Second order: V V/(E0 - E_I). The pair is an unordered intermediate state: (1/2) x ordered sum."""
    rows, total = [], sp.Integer(0)
    for perm in itertools.permutations(["S1", "S2"]):
        term = sp.Rational(1, 2) * (-1 / (om + omp))
        rows.append(("".join(perm), [om + omp], term))
        total += term
    return rows, sp.simplify(total)


def part1():
    header("1. Time orderings (code walks every ordering; per ordered photon pair / per photon mode)")
    rows, s_ct = ct_orderings()
    say("CT class: vertices C (Coulomb dipole), P (core p.A), O (outer p.A)")
    for name, en, term in rows:
        say(f"  {name}: E1, E2 = {en[0]}, {en[1]}; phase_P*phase_O/(E1 E2) = {term}")
    say(f"  sum = {s_ct}")
    ok_ct = sp.simplify(s_ct + 2 / (w + om)) == 0
    # times the core sublevel sum d^2/3 = f/(2w)
    ct_mode = sp.simplify(f / (2 * w) * s_ct)
    say(f"  times d^2/3 = f/(2w): {ct_mode}   [expected -f/(w(w+omega))]: {ok_ct}")

    rows, s_t = t_orderings()
    say("T class: core p.A twice, outer seagull (A^2/2 matrix element (1/c^2) N N' (eps.eps') e^{...})")
    for name, en, term in rows:
        say(f"  {name}: E1, E2 = {en[0]}, {en[1]}; (core phase)/(E1 E2) = {term}")
    t_bracket = sp.factor(sp.simplify(f / (2 * w) * s_t))
    expect_t = f * w * (w + om + omp) / ((w + om) * (w + omp) * (om + omp))
    ok_t = sp.simplify(t_bracket - expect_t) == 0
    say(f"  sum x d^2/3 = {t_bracket}; equals f w (w+om+om')/((w+om)(w+om')(om+om')): {ok_t}")

    rows, s_ss = ss_orderings()
    say("SS class: core seagull e^2 A(0)^2/2, outer seagull e^2 A(R)^2/2")
    for name, en, term in rows:
        say(f"  {name}: E = {en[0]}; (1/2) x 1/(E0 - E) = {term}")
    say(f"  sum = {s_ss} per electron; assigned to the oscillators with weight f (TRK sum f = 1)")
    tss = sp.factor(sp.simplify(t_bracket + f * s_ss))
    expect_tss = -f * om * omp / ((w + om) * (w + omp) * (om + omp))
    ok_tss = sp.simplify(tss - expect_tss) == 0
    say(f"  T + SS = {tss}; equals -f om om'/((w+om)(w+om')(om+om')) (length form): {ok_tss}")
    RESULTS["time_orderings"] = {
        "CT_sum_phases": str(s_ct), "CT_mode_factor": str(ct_mode), "CT_ok": bool(ok_ct),
        "T_bracket": str(t_bracket), "T_ok": bool(ok_t), "SS_sum": str(s_ss),
        "T_plus_SS": str(tss), "T_plus_SS_ok": bool(ok_tss), "n_orderings": {"CT": 6, "T": 3, "SS": 2},
    }
    return ok_ct and ok_t and ok_tss


# =================================================================================================
# 2. Photon sums
# =================================================================================================
def j0s(z):
    return sp.sin(z) / z


def j2s(z):
    return (3 / z**3 - 1 / z) * sp.sin(z) - 3 * sp.cos(z) / z**2


def part2():
    header("2. Photon sums: polarizations and angles")
    k = sp.symbols("k1:4", real=True)
    q = sp.symbols("q1:4", real=True)
    d = lambda a, b: 1 if a == b else 0
    pol = sum((d(a, b) - k[a] * k[b]) * (d(a, b) - q[a] * q[b]) for a in range(3) for b in range(3))
    kk = sum(v**2 for v in k)
    qq = sum(v**2 for v in q)
    kq = sum(k[a] * q[a] for a in range(3))
    ok_pol = sp.expand(pol - (3 - kk - qq + kq**2)) == 0
    say(f"sum_{{lam,lam'}} (eps.eps')^2 = 3 - |k|^2 - |q|^2 + (k.q)^2 -> 1 + (k^.q^)^2 for unit vectors: {ok_pol}")

    # M_ab(x) = int dOmega (delta_ab - k_a k_b) e^{i x k.n}, n = z: compute M_xx and M_zz exactly
    mu = sp.symbols("mu", real=True)
    x = xs
    I0 = sp.integrate(sp.exp(sp.I * x * mu), (mu, -1, 1))
    I2 = sp.integrate(mu**2 * sp.exp(sp.I * x * mu), (mu, -1, 1))
    Mxx = 2 * sp.pi * I0 - sp.pi * (I0 - I2)          # int dphi cos^2 phi = pi, (1 - mu^2)
    Mzz = 2 * sp.pi * I0 - 2 * sp.pi * I2
    Mxx_exp = sp.Rational(4, 3) * sp.pi * (2 * j0s(x) - j2s(x))
    Mzz_exp = sp.Rational(4, 3) * sp.pi * (2 * j0s(x) + 2 * j2s(x))
    ok_m = (sp.simplify(sp.expand_complex(sp.expand(Mxx - Mxx_exp)).rewrite(sp.exp)) == 0
            and sp.simplify(sp.expand_complex(sp.expand(Mzz - Mzz_exp)).rewrite(sp.exp)) == 0)
    say(f"M_ab = (4 pi/3)[2 j0 delta_ab + j2 (3 n_a n_b - delta_ab)] (xx and zz components, exact): {ok_m}")
    # numerical spot check of one component by 2D quadrature
    mp.mp.dps = 30
    xv = mp.mpf("2.7")
    num_xx = mp.quad(lambda m_, ph: (1 - (1 - m_**2) * mp.cos(ph) ** 2) * mp.cos(xv * m_), [-1, 1], [0, 2 * mp.pi])
    j0v = mp.sin(xv) / xv
    j2v = (3 / xv**3 - 1 / xv) * mp.sin(xv) - 3 * mp.cos(xv) / xv**2
    exp_xx = 4 * mp.pi / 3 * (2 * j0v - j2v)
    say(f"  numerical M_xx(2.7) by 2D quadrature: {mp.nstr(num_xx, 20)} vs {mp.nstr(exp_xx, 20)}")
    x1, x2 = sp.symbols("x1 x2", positive=True)
    contr = 2 * Mxx_exp.subs(x, x1) * Mxx_exp.subs(x, x2) + Mzz_exp.subs(x, x1) * Mzz_exp.subs(x, x2)
    target = sp.Rational(32, 3) * sp.pi**2 * (2 * j0s(x1) * j0s(x2) + j2s(x1) * j2s(x2))
    ok_contr = sp.simplify(sp.expand(contr - target)) == 0
    say(f"sum_ab M_ab(kR) M_ab(k'R) = (32 pi^2/3)[2 j0 j0' + j2 j2']: {ok_contr}")

    # CT contraction
    X = sp.symbols("X1:4", real=True)
    r = sp.sqrt(sum(v**2 for v in X))
    E = [X[a] / r**3 for a in range(3)]
    dE = [[sp.diff(E[a], X[b]) for b in range(3)] for a in range(3)]
    con = sum((d(a, b) - k[a] * k[b]) * dE[a][b] for a in range(3) for b in range(3))
    kX = sum(k[a] * X[a] for a in range(3))
    con_exp = -(kk - 3 * kX**2 / r**2) / r**3     # = -(1 - 3 (k^.R^)^2)/R^3 for |k| = 1
    ok_con = sp.simplify(con - con_exp) == 0
    say(f"(delta_ab - k_a k_b) d_b E_a = -(1 - 3 (k^.R^)^2)/R^3 (E = x/|x|^3, |k| = 1): {ok_con}")
    Ict = sp.integrate((1 - 3 * mu**2) * sp.exp(sp.I * x * mu), (mu, -1, 1))
    ok_ict = sp.simplify(sp.expand_complex(sp.expand(Ict - 4 * j2s(x))).rewrite(sp.exp)) == 0
    say(f"int_-1^1 (1 - 3 mu^2) e^(i x mu) dmu = 4 j2(x)  -> angular factor 8 pi j2(kR): {ok_ict}")

    # Assemble the constants. (1/V) sum_k -> int d^3k/(2pi)^3; (1/c^2) N_k^2 = 2 pi/omega.
    kk_, kp_ = sp.symbols("k kp", positive=True)
    j2k = sp.Function("j2")(kk_ * R)
    ct_k = (2 * sp.pi / (c * kk_)) * (-f / (w * (w + c * kk_))) * (-1 / R**3) / (2 * sp.pi) ** 3 * kk_**2 * 8 * sp.pi * j2k
    # change of variable k = omega/c, dk = domega/c
    ct_om = sp.simplify(ct_k.subs(kk_, om / c) / c)
    ct_om_exp = 2 * f / (sp.pi * w * c**3 * R**3) * om * sp.Function("j2")(om * R / c) / (w + om)
    ok_ct_pref = sp.simplify(ct_om - ct_om_exp) == 0
    say(f"E_CT = (2f/(pi w c^3 R^3)) int_0^inf domega omega j2(omega R/c)/(w + omega): {ok_ct_pref}")
    # T + SS: -(4 pi^2 f) (1/(2pi)^6) (32 pi^2/3) k^2 k'^2 [..] / ((w+ck)(w+ck')(ck+ck'))
    tss_pref = sp.simplify(-4 * sp.pi**2 * f / (2 * sp.pi) ** 6 * sp.Rational(32, 3) * sp.pi**2)
    ok_tss_pref = sp.simplify(tss_pref + 2 * f / (3 * sp.pi**2)) == 0
    say(f"E_T+SS = -(2f/(3 pi^2)) int int dk dk' k^2 k'^2 [2 j0 j0' + j2 j2'] / ((w+ck)(w+ck')(ck+ck')): {ok_tss_pref}")
    say("E_SS   = -(2/(3 pi^2 c^3 R^3)) int int dx dx' x x' [2 j0 j0' + j2 j2'] / (x + x')  (same, f -> 1, w -> 0 bracket)")
    RESULTS["photon_sums"] = {"polarization": bool(ok_pol), "M_tensor": bool(ok_m), "contraction": bool(ok_contr),
                              "CT_contraction": bool(ok_con), "CT_angular": bool(ok_ict),
                              "CT_prefactor": bool(ok_ct_pref), "TSS_prefactor": bool(ok_tss_pref),
                              "M_xx_numeric_dev": float(abs(num_xx - exp_xx))}
    return all([ok_pol, ok_m, ok_contr, ok_con, ok_ict, ok_ct_pref, ok_tss_pref])


# =================================================================================================
# 3. Imaginary-frequency identities
# =================================================================================================
def xi_identity(poles, numer_power):
    """(2/pi) int_0^inf dxi xi^(2 numer_power) / prod (xi^2 + p^2) by partial fractions in t = xi^2."""
    t = sp.symbols("t", positive=True)
    expr = t**numer_power / sp.Mul(*[(t + p**2) for p in poles])
    coeffs = []
    for i, p in enumerate(poles):
        ci = (-p**2) ** numer_power / sp.Mul(*[(pj**2 - p**2) for j, pj in enumerate(poles) if j != i])
        coeffs.append(ci)
    pf_ok = sp.simplify(sum(ci / (t + p**2) for ci, p in zip(coeffs, poles)) - expr) == 0
    value = sp.simplify(sum(ci / p for ci, p in zip(coeffs, poles)))   # (2/pi) * C pi/(2p)
    return pf_ok, sp.factor(value)


def part3():
    header("3. Imaginary-frequency identities (partial fractions in xi^2; no sympy.integrate)")
    pf1, v1 = xi_identity([w, om, omp], 1)
    ok1 = sp.simplify(v1 - 1 / ((w + om) * (w + omp) * (om + omp))) == 0
    say(f"(2/pi) int dxi xi^2/((w^2+xi^2)(om^2+xi^2)(om'^2+xi^2)) = {v1}  [partial fractions ok: {pf1}]")
    say(f"   = 1/((w+om)(w+om')(om+om')): {ok1}")
    pf2, v2 = xi_identity([om, omp], 0)
    ok2 = sp.simplify(v2 - 1 / (om * omp * (om + omp))) == 0
    say(f"(2/pi) int dxi 1/((om^2+xi^2)(om'^2+xi^2)) = {v2} = 1/(om om' (om+om')): {ok2}  [pf ok: {pf2}]")
    pf3, v3 = xi_identity([w, om, omp], 0)
    say(f"(2/pi) int dxi w om om'/((w^2+xi^2)(om^2+xi^2)(om'^2+xi^2)) = {sp.factor(w * om * omp * v3)}"
        f"  (the T bracket / w), check: {sp.simplify(w*om*omp*v3 - (w+om+omp)/((w+om)*(w+omp)*(om+omp))) == 0}")
    # numerical spot check
    mp.mp.dps = 30
    W, A, B = mp.mpf("0.37"), mp.mpf("1.9"), mp.mpf("0.21")
    num = 2 / mp.pi * mp.quad(lambda s: s**2 / ((W**2 + s**2) * (A**2 + s**2) * (B**2 + s**2)), [0, mp.inf])
    exact = 1 / ((W + A) * (W + B) * (A + B))
    say(f"  numeric check (w, om, om') = (0.37, 1.9, 0.21): {mp.nstr(num, 25)} vs {mp.nstr(exact, 25)}")
    say("Hence, per oscillator, 1/((w+ck)(w+ck')(ck+ck')) = (2/pi) int dxi [xi^2/(w^2+xi^2)] / ((c^2k^2+xi^2)(c^2k'^2+xi^2)),")
    say("and summing f xi^2/(w^2+xi^2) over oscillators gives xi^2 alpha(i xi), alpha(i xi) = sum f/(w^2 + xi^2).")
    RESULTS["xi_identities"] = {"three_factor": bool(ok1 and pf1), "two_factor": bool(ok2 and pf2),
                                "numeric_dev": float(abs(num - exact))}
    return ok1 and ok2 and pf1 and pf2


# =================================================================================================
# 4. Radial photon integrals
# =================================================================================================
def part4():
    header("4. Radial integrals A_l = int_0^inf dk k^2 j_l(kR)/(c^2 k^2 + xi^2) = (1/(c^2 R)) int dx x^2 j_l(x)/(x^2 + y^2)")
    x = xs
    s1 = sp.integrate(x * sp.sin(x) / (x**2 + y**2), (x, 0, sp.oo))
    s2 = sp.integrate(sp.sin(x) / (x * (x**2 + y**2)), (x, 0, sp.oo))
    s3 = sp.integrate(sp.cos(x) / (x**2 + y**2), (x, 0, sp.oo))
    say(f"standard integrals (SymPy): int x sin x/(x^2+y^2) = {s1}; int sin x/(x(x^2+y^2)) = {s2}; int cos x/(x^2+y^2) = {s3}")
    a0 = s1                                           # x^2 j0 = x sin x
    a2 = 3 * s2 - s1 - 3 * s3                         # x^2 j2 = (3/x - x) sin x - 3 cos x
    ok_a0 = sp.simplify((a0 - sp.pi / 2 * sp.exp(-y)).rewrite(sp.exp)) == 0
    ok_a2 = sp.simplify(sp.expand((a2 - sp.pi / 2 * (3 / y**2 - Pe)).rewrite(sp.exp))) == 0
    say(f"int x^2 j0/(x^2+y^2) = (pi/2) e^-y: {ok_a0};  int x^2 j2/(x^2+y^2) = (pi/2)[3/y^2 - e^-y(1+3/y+3/y^2)]: {ok_a2}")
    mp.mp.dps = 30
    devs = []
    for yv in ["0.3", "2", "7"]:
        Y = mp.mpf(yv)
        j0f = lambda t: mp.sin(t) / t
        j2f = lambda t: mp.sqrt(mp.pi / (2 * t)) * mp.besselj(mp.mpf(5) / 2, t)
        n0 = mp.quadosc(lambda t: t**2 * j0f(t) / (t**2 + Y**2), [0, mp.inf], omega=1)
        n2 = mp.quadosc(lambda t: t**2 * j2f(t) / (t**2 + Y**2), [0, mp.inf], omega=1)
        e0 = mp.pi / 2 * mp.exp(-Y)
        e2 = mp.pi / 2 * (3 / Y**2 - mp.exp(-Y) * (1 + 3 / Y + 3 / Y**2))
        devs += [abs(n0 / e0 - 1), abs(n2 / e2 - 1)]
        say(f"  y = {yv}: quadosc {mp.nstr(n0, 22)}, {mp.nstr(n2, 22)}; closed form {mp.nstr(e0, 22)}, {mp.nstr(e2, 22)}")
    say(f"  max relative deviation {mp.nstr(max(devs), 3)}")
    RESULTS["radial"] = {"A0": bool(ok_a0), "A2": bool(ok_a2), "max_rel_dev_numeric": float(max(devs))}
    return ok_a0 and ok_a2 and max(devs) < 1e-15


# =================================================================================================
# 5. CT: Wick rotation
# =================================================================================================
def part5():
    header("5. CT class: rotation of the omega integral to imaginary frequency")
    b = sp.symbols("b", positive=True)
    wv = sp.symbols("omega_c")   # complex omega
    z = sp.symbols("z")
    h2 = sp.exp(sp.I * z) * (sp.I / z - 3 / z**2 - 3 * sp.I / z**3)    # spherical Hankel h2^(1)
    # check Re h2^(1) = j2 on the real axis
    xr = sp.symbols("xr", positive=True)
    ok_h = sp.simplify(sp.re(sp.expand_complex(h2.subs(z, xr))) - j2s(xr)) == 0
    ser = sp.series(wv * h2.subs(z, wv * b), wv, 0, 2).removeO()
    cm2 = sp.simplify(ser.coeff(wv, -2))
    cm1 = sp.simplify(ser.coeff(wv, -1))
    say(f"Re h2^(1)(x) = j2(x) for real x: {ok_h}")
    say(f"omega h2^(1)(omega b) = ({cm2})/omega^2 + ({cm1})/omega + O(1)")
    # on the imaginary axis omega = i xi: omega h(omega b) d omega = -(1/b) e^-y (1 + 3/y + 3/y^2) dxi
    axis = sp.simplify((sp.I * xi) * h2.subs(z, sp.I * xi * b) * sp.I)
    ok_axis = sp.simplify(axis + (1 / b) * Pe.subs(y, xi * b)) == 0
    say(f"omega = i xi: omega h(omega b) d(omega) = -(1/b) e^-y (1+3/y+3/y^2) dxi (y = xi b): {ok_axis}")
    beta = f / (w * (w + wv))
    re_beta = sp.simplify(sp.re(sp.expand_complex(beta.subs(wv, sp.I * xi))))
    ok_rebeta = sp.simplify(re_beta - f / (w**2 + xi**2)) == 0
    say(f"beta(omega) = f/(w(w+omega)) [= F(k) of the printed formula]: Re beta(i xi) = alpha(i xi): {ok_rebeta}")
    beta0 = beta.subs(wv, 0)
    beta1 = sp.diff(beta, wv).subs(wv, 0)
    # small quarter arc from eps to i eps (counterclockwise): int (cm2/omega^2)(beta0 + beta1 omega) d omega
    arc = cm2 * beta0 * (-1 / (sp.I * eps) + 1 / eps) + (cm2 * beta1 + cm1 * beta0) * sp.I * sp.pi / 2
    arc_re = sp.simplify(sp.re(sp.expand_complex(arc)))
    say(f"Re(small arc) = {arc_re}")
    S_m3 = f / w**3
    ok_arc = sp.simplify(arc_re - (3 * beta0 / (b**3 * eps) - 3 * sp.pi / (2 * b**3) * S_m3)) == 0
    say(f"   = 3 alpha(0)/(b^3 eps) - (3 pi/(2 b^3)) S(-3): {ok_arc}  (the 1/eps cancels the axis divergence -int_eps 3 alpha(0)/(b^3 xi^2))")
    sub = sp.integrate((f / w**2 - f / (w**2 + xi**2)) / xi**2, (xi, 0, sp.oo))
    ok_sub = sp.simplify(sub - sp.pi / 2 * S_m3) == 0
    say(f"int_0^inf [alpha(0) - alpha(i xi)]/xi^2 dxi = {sp.simplify(sub)} = (pi/2) S(-3): {ok_sub}")
    say("Hence int_0^inf domega omega j2(omega b) beta(omega) = -(1/b) int_0^inf dxi alpha(i xi) [e^-y(1+3/y+3/y^2) - 3/y^2]:")
    say("the S(-3) arc term and the alpha(0) subtraction cancel exactly, and")
    say("E_CT = -(2/(pi c^2 R^4)) int_0^inf dxi alpha(i xi) K_CT(xi R/c),  K_CT(y) = e^-y(1+3/y+3/y^2) - 3/y^2.")

    # numerical check, one oscillator f = w = c = 1, rho = w R / c
    mp.mp.dps = 30
    devs = []
    rows = []
    for rv in ["0.01", "0.1", "1", "10", "100"]:
        rho = mp.mpf(rv)
        real = 2 / (mp.pi * rho**3) * mp.quadosc(
            lambda t: t * mp.sqrt(mp.pi / (2 * t * rho)) * mp.besselj(mp.mpf(5) / 2, t * rho) / (1 + t),
            [0, mp.inf], omega=rho)
        imag = ct_imag(rho)
        devs.append(abs(real / imag - 1))
        rows.append((rv, real, imag))
        say(f"  wR/c = {rv:>5}: real-omega form {mp.nstr(real, 22)}   imaginary form {mp.nstr(imag, 22)}")
    say(f"  max relative deviation {mp.nstr(max(devs), 3)}")
    RESULTS["CT_rotation"] = {"h2_real_part": bool(ok_h), "axis": bool(ok_axis), "Re_beta": bool(ok_rebeta),
                              "arc": bool(ok_arc), "S_m3_subtraction": bool(ok_sub),
                              "laurent_cm2": str(cm2), "laurent_cm1": str(cm1),
                              "max_rel_dev_numeric": float(max(devs))}
    return all([ok_h, ok_axis, ok_rebeta, ok_arc, ok_sub]) and max(devs) < 1e-15


# Numerical kernels (mpmath) with series near y = 0 -------------------------------------------------
_SER = {}


def _series_coeffs(expr, order=14):
    if expr not in _SER:
        s = sp.series(expr, y, 0, order).removeO()
        _SER[expr] = [(int(t.as_coeff_exponent(y)[1]), mp.mpf(sp.Rational(t.as_coeff_exponent(y)[0])))
                      for t in sp.Add.make_args(sp.expand(s))]
    return _SER[expr]


def kernel_num(name, Y):
    """K(y) for name in CT, TSS, TOT, SSY (mpmath, series for small y)."""
    expr = {"CT": K_CT, "TSS": K_TSS, "TOT": K_TOT, "SSY": K_SSy}[name]
    if Y < mp.mpf("0.02"):
        return sum(cf * Y**p for p, cf in _series_coeffs(expr))
    e1 = mp.exp(-Y)
    pe = e1 * (1 + 3 / Y + 3 / Y**2)
    if name == "CT":
        return pe - 3 / Y**2
    if name == "TSS":
        return Y**2 / 3 * (2 * e1**2 + (3 / Y**2 - pe) ** 2)
    if name == "SSY":
        return 2 * e1**2 + (3 / Y**2 - pe) ** 2
    return (e1**2 * (Y**4 + 2 * Y**3 + 5 * Y**2 + 6 * Y + 3) - 3) / Y**2


def _xi_quad(name, rho):
    """int_0^inf dxi alpha(i xi) K(xi rho), one oscillator f = w = 1, c = 1."""
    pts = sorted({mp.mpf(0), mp.mpf(1), 1 / rho, mp.mpf(10) / rho, mp.inf} - {mp.inf}) + [mp.inf]
    return mp.quad(lambda s: kernel_num(name, s * rho) / (1 + s**2), pts)


def ct_imag(rho):
    return -2 / (mp.pi * rho**4) * _xi_quad("CT", rho)


def tss_imag(rho):
    return -1 / (mp.pi * rho**4) * _xi_quad("TSS", rho)


def tot_imag(rho):
    return -1 / (mp.pi * rho**4) * _xi_quad("TOT", rho)


# =================================================================================================
# 6. Combination
# =================================================================================================
def part6():
    header("6. T + SS and the sum of all classes in the imaginary-frequency form")
    # T+SS: -(2f/(3pi^2)) (2/pi) int dxi xi^2/(w^2+xi^2) [2 A0^2 + A2^2], A_l = (pi/(2 c^2 R)) a_l(y)
    a0 = sp.exp(-y)
    a2 = 3 / y**2 - Pe
    pref = sp.simplify(-2 * f / (3 * sp.pi**2) * 2 / sp.pi * (sp.pi / (2 * c**2 * R)) ** 2)
    say(f"E_T+SS = {pref} * int dxi [xi^2/(w^2+xi^2)] (2 a0^2 + a2^2),  a0 = e^-y, a2 = 3/y^2 - e^-y(1+3/y+3/y^2)")
    ok_pref = sp.simplify(pref + f / (3 * sp.pi * c**4 * R**2)) == 0
    say(f"   = -(1/(3 pi c^4 R^2)) int dxi xi^2 alpha(i xi)[...] = -(1/(pi c^2 R^4)) int dxi alpha(i xi) K_TSS(y): {ok_pref}")
    ok_k = sp.simplify(K_TSS - y**2 / 3 * (2 * a0**2 + a2**2)) == 0
    # SS: same with xi^2 alpha -> 1 (f/(w^2+xi^2) xi^2 -> f, i.e. the w -> 0 bracket per unit f)
    jss = sp.integrate(2 * sp.exp(-2 * y), (y, 0, sp.oo))
    Q = sp.expand((3 / y**2 - Pe) ** 2)
    Fq = sp.integrate(Q, (y, eps, sp.oo))
    jq = sp.limit(Fq, eps, 0)
    J_SS = sp.simplify(jss + jq)
    ok_ss = J_SS == sp.Rational(3, 2)
    say(f"SS: int_0^inf dy [2 e^-2y + (3/y^2 - e^-y(1+3/y+3/y^2))^2] = {jss} + {jq} = {J_SS}  (exact)")
    say(f"   E_SS = -(1/(3 pi c^3 R^3)) * {J_SS} = -alpha^3/(2 pi R^3) at every R: {ok_ss}")
    ident = sp.simplify(sp.expand(K_TSS + 2 * K_CT - K_TOT))
    ok_id = ident == 0
    say(f"K_TSS + 2 K_CT - [e^-2y P(y) - 3]/y^2 = {ident}  -> the one-photon e^-y terms cancel: {ok_id}")
    say("So E_T + E_SS + E_CT = -(1/(pi c^2 R^4)) int dxi alpha(i xi) [e^-2y P(y) - 3]/y^2")
    say("                     = -(1/(pi R^6)) int_0^inf dxi alpha(i xi) xi^-2 [e^-2u P(u) - 3],  u = xi R/c.")
    RESULTS["combination"] = {"TSS_prefactor": bool(ok_pref), "TSS_kernel": bool(ok_k), "J_SS": str(J_SS),
                              "E_SS": "-alpha^3/(2 pi R^3)", "integrand_identity": bool(ok_id)}
    return ok_pref and ok_k and ok_ss and ok_id


# =================================================================================================
# 7. The printed potential
# =================================================================================================
_I_SERIES = None


def I_printed_num(X):
    global _I_SERIES
    if _I_SERIES is None:
        x = xs
        expr = sp.sin(2 * x) * (x**-2 - 5 * x**-4 + 3 * x**-6) + sp.cos(2 * x) * (2 * x**-3 - 6 * x**-5)
        s = sp.series(expr, x, 0, 30).removeO()
        _I_SERIES = [(int(t.as_coeff_exponent(x)[1]), mp.mpf(sp.Rational(t.as_coeff_exponent(x)[0])))
                     for t in sp.Add.make_args(sp.expand(s))]
    if abs(X) < mp.mpf("0.3"):
        return sum(cf * X**p for p, cf in _I_SERIES)
    s2, c2 = mp.sin(2 * X), mp.cos(2 * X)
    return s2 * (X**-2 - 5 * X**-4 + 3 * X**-6) + c2 * (2 * X**-3 - 6 * X**-5)


def printed_real_k(rho):
    """(1/pi) Abel-int_0^inf dk k^4 F(k) I(k rho), one oscillator f = w = c = 1 (F = 1/(1+k)).
    The growing large-k part k sin(2k rho)/rho^2 - sin(2k rho)/rho^2 + 2 cos(2k rho)/rho^3 is subtracted
    and its Abel value (0 - 1/(2 rho^3) + 0) added back; the rest is O(1/k) and oscillatory."""
    def rem(k):
        s2, c2 = mp.sin(2 * k * rho), mp.cos(2 * k * rho)
        return k**4 * I_printed_num(k * rho) / (1 + k) - (k * s2 / rho**2 - s2 / rho**2 + 2 * c2 / rho**3)
    K0 = mp.mpf(6)
    period = mp.pi / rho
    n = max(4, int(mp.ceil(K0 / period * 2)))
    nodes = [K0 * i / n for i in range(n + 1)]
    head = mp.quad(rem, nodes)
    # Tail k > K0 > 1, term by term: k^4/(1+k) = sum_m (-1)^m k^(3-m) times the five terms of I(k rho);
    # after the subtraction the remainder is sum_j [A_j sin(2 rho k) + B_j cos(2 rho k)] k^-j, j >= 1, and
    # int_K0^inf e^(2 i rho k) k^-j dk = K0^(1-j) E_j(-2 i rho K0). (mpmath quadosc is unreliable here
    # for rho >~ 300 with this start point.)
    tail = mp.mpf(0)
    for j in range(1, 90):
        A = (-1) ** (j + 1) / rho**2
        if j >= 1:
            A += -5 * (-1) ** (j - 1) / rho**4
        if j >= 3:
            A += 3 * (-1) ** (j - 3) / rho**6
        B = 2 * (-1) ** j / rho**3
        if j >= 2:
            B += -6 * (-1) ** (j - 2) / rho**5
        e = K0 ** (1 - j) * mp.expint(j, -2j * rho * K0)
        term = A * mp.im(e) + B * mp.re(e)
        tail += term
        if j > 10 and abs(term) < mp.mpf(10) ** (-mp.mp.dps) * (abs(head) + abs(tail) + mp.mpf(10) ** -60):
            break
    return (head + tail - 1 / (2 * rho**3)) / mp.pi


def part7():
    header("7. The printed potential, arXiv:1007.1440v1 eq. (ION-ALL), rotated to imaginary k")
    x = xs
    A = x**-2 - 5 * x**-4 + 3 * x**-6
    B = 2 * x**-3 - 6 * x**-5
    I_pr = sp.sin(2 * x) * A + sp.cos(2 * x) * B
    ok_im = sp.simplify(sp.im(sp.expand_complex(sp.exp(2 * sp.I * x) * (A + sp.I * B))) - I_pr) == 0
    say(f"I(x) = Im[e^(2ix)(A + iB)] for real x, A = x^-2 - 5x^-4 + 3x^-6, B = 2x^-3 - 6x^-5: {ok_im}")
    at_iy = sp.simplify((sp.exp(2 * sp.I * x) * (A + sp.I * B)).subs(x, sp.I * y) + sp.exp(-2 * y) * Ppoly / y**6)
    ok_iy = at_iy == 0
    say(f"at x = i y: e^(2ix)(A + iB) = -e^(-2y) P(y)/y^6, P = y^4+2y^3+5y^2+6y+3: {ok_iy}")
    k = sp.symbols("k")
    Fk = f / (w * (w + c * k))
    Phi = k**4 * Fk * (sp.exp(2 * sp.I * x) * (A + sp.I * B)).subs(x, k * R)
    ser = sp.series(Phi, k, 0, 1).removeO()
    cm2 = sp.simplify(ser.coeff(k, -2))
    cm1 = sp.simplify(ser.coeff(k, -1))
    F0 = Fk.subs(k, 0)
    F1 = sp.diff(Fk, k).subs(k, 0)
    ok_c = sp.simplify(cm2 - 3 * F0 / R**6) == 0 and sp.simplify(cm1 - 3 * F1 / R**6) == 0
    say(f"Phi(k) = k^4 F(k) e^(2ikR)(A+iB)(kR) = ({cm2})/k^2 + ({cm1})/k + O(1): = 3F(0)/(R^6 k^2) + 3F'(0)/(R^6 k): {ok_c}")
    arc = cm2 * (-1 / (sp.I * eps) + 1 / eps) + cm1 * sp.I * sp.pi / 2
    arc_im = sp.simplify(sp.im(sp.expand_complex(arc)))
    ok_arc = sp.simplify(arc_im - (cm2 / eps - sp.Rational(3, 2) * sp.pi * c * (f / w**3) / R**6)) == 0
    say(f"Im(small arc eps -> i eps) = {arc_im} = 3F(0)/(R^6 eps) - (3 pi/2) c S(-3)/R^6: {ok_arc}")
    kap = sp.symbols("kappa", positive=True)
    reF = sp.simplify(sp.re(sp.expand_complex(Fk.subs(k, sp.I * kap))))
    ok_reF = sp.simplify(reF - f / (w**2 + c**2 * kap**2)) == 0
    say(f"Re F(i kappa) = alpha(i c kappa): {ok_reF}")
    ax = sp.simplify(sp.im(sp.expand_complex(kap**4 * (f / (w**2 + c**2 * kap**2)) * (-sp.exp(-2 * kap * R) * Ppoly.subs(y, kap * R) / (kap * R) ** 6) * sp.I)))
    ok_ax = sp.simplify(ax + f / (w**2 + c**2 * kap**2) * sp.exp(-2 * kap * R) * Ppoly.subs(y, kap * R) / (kap**2 * R**6)) == 0
    say(f"Im[Phi(i kappa) i] = -alpha(i c kappa) e^(-2 kappa R) P(kappa R)/(kappa^2 R^6) on the axis: {ok_ax}")
    sub = sp.simplify(sp.integrate((f / (w**2 + c**2 * kap**2) - f / w**2) / kap**2, (kap, 0, sp.oo)))
    ok_sub = sp.simplify(sub + sp.pi * c / 2 * f / w**3) == 0
    say(f"int_0^inf [alpha(i c kappa) - alpha(0)]/kappa^2 dkappa = {sub} = -(pi c/2) S(-3): {ok_sub}")
    say("Axis + arc: -(1/R^6) int dkappa kappa^-2 [alpha(i c kappa) e^-2kR P - 3 alpha(0)] - (3 pi/2) c S(-3)/R^6")
    say("          = -(1/R^6) int dkappa alpha(i c kappa) kappa^-2 [e^-2kR P - 3]  (the S(-3) terms cancel).")
    say("With e^(-mu k) the big arc in the first quadrant vanishes (Jordan), so the Abel limit equals the rotated integral.")
    say("V(R) = (1/(pi c)) x that, and with xi = c kappa: V(R) = -(1/(pi R^6)) int_0^inf dxi alpha(i xi) xi^-2 [e^-2u P(u) - 3],")
    say("exactly the T + SS + CT of section 6, for every R and every oscillator (hence for any core).")

    mp.mp.dps = 40
    rows, devs_p, devs_c = [], [], []
    for rv in ["0.01", "0.1", "1", "10", "100", "1000"]:
        rho = mp.mpf(rv)
        t0 = time.time()
        vp = printed_real_k(rho)
        vi = tot_imag(rho)
        # sum of the classes: CT from the real-omega form (independent of the rotation in 5), T+SS from 6
        ct_real = 2 / (mp.pi * rho**3) * mp.quadosc(
            lambda t: t * mp.sqrt(mp.pi / (2 * t * rho)) * mp.besselj(mp.mpf(5) / 2, t * rho) / (1 + t),
            [0, mp.inf], omega=rho)
        vc = tss_imag(rho) + ct_real
        devs_p.append(abs(vp / vi - 1))
        devs_c.append(abs(vc / vi - 1))
        rows.append({"wR_over_c": rv, "printed_real_k": mp.nstr(vp, 25), "imaginary_form": mp.nstr(vi, 25),
                     "classes_sum": mp.nstr(vc, 25)})
        say(f"  wR/c = {rv:>6}: printed (real k, Abel) {mp.nstr(vp, 20)}  imaginary form {mp.nstr(vi, 20)}"
            f"  T+SS (xi) + CT (real omega) {mp.nstr(vc, 20)}   [{time.time() - t0:.1f} s]")
    say(f"  max |printed/imaginary - 1| = {mp.nstr(max(devs_p), 3)};  max |classes/imaginary - 1| = {mp.nstr(max(devs_c), 3)}")
    RESULTS["printed"] = {"I_is_Im": bool(ok_im), "at_iy": bool(ok_iy), "laurent": bool(ok_c), "arc": bool(ok_arc),
                          "Re_F": bool(ok_reF), "axis": bool(ok_ax), "S_m3_subtraction": bool(ok_sub),
                          "numeric_rows": rows, "max_rel_dev_printed": float(max(devs_p)),
                          "max_rel_dev_classes": float(max(devs_c))}
    return all([ok_im, ok_iy, ok_c, ok_arc, ok_reF, ok_ax, ok_sub]) and max(devs_p) < 1e-12 and max(devs_c) < 1e-12


# =================================================================================================
# 8. Limits by class
# =================================================================================================
def mellin_exact(expr):
    Fx = sp.integrate(sp.expand(expr), (y, eps, sp.oo))
    return sp.nsimplify(sp.simplify(sp.limit(Fx, eps, 0)))


def part8():
    header("8. Limits by class (Mellin: J(b) = int dxi alpha(i xi) K(xi b), b = R/c)")
    say("Near zone (b -> 0): J = (pi/2) K0 S(-1) + Ktilde(-1) b S(0) - (pi/2) K2 S(1) b^2 + O(b^3 ln b),")
    say("  Ktilde(-1) = int_0^inf [K(y) - K0]/y^2 dy (K has no y^1 term); far zone (b -> inf): J = alpha(0) Ktilde(1)/b + ...,")
    say("  Ktilde(1) = int_0^inf K dy. E_class = -(p/(pi c^2 R^4)) J with p = 2 (CT), 1 (T+SS, total).")
    out = {}
    for name, K, p in [("CT", K_CT, 2), ("TSS", K_TSS, 1), ("TOT", K_TOT, 1)]:
        s = sp.series(K, y, 0, 4).removeO()
        K0, K1, K2, K3 = [s.coeff(y, n) if n else s.subs(y, 0) for n in range(4)]
        K0 = sp.limit(K, y, 0)
        km1 = mellin_exact((K - K0) / y**2)
        kp1 = mellin_exact(K)
        a2 = -sp.Rational(p, 2) * K0          # x S(-1)
        a3 = -p * km1 / sp.pi                 # x S(0) alpha^3/R^3
        a4 = sp.Rational(p, 2) * K2           # x S(1) alpha^4/R^2
        far = -p * kp1 / sp.pi                # x alpha alpha_d / R^5
        out[name] = {"K0": str(K0), "K1": str(K1), "K2": str(K2), "K3": str(K3), "Ktilde(-1)": str(km1),
                     "Ktilde(1)": str(kp1), "alpha2_R4_per_S(-1)": str(a2), "alpha3_R3": str(a3),
                     "alpha4_R2_per_S(1)": str(a4), "far_alpha_alphad_R5": str(far), "log_weight_pK3": str(p * K3)}
        say(f"{name:>4}: K0={K0}, K1={K1}, K2={K2}, K3={K3}; Ktilde(-1)={km1}, Ktilde(1)={kp1}")
        say(f"      alpha^2/R^4: {a2} S(-1);  alpha^3/R^3: {a3};  alpha^4/R^2: {a4} S(1);  far zone alpha alpha_d/R^5: {far}")
    a3_ct, a3_tss = sp.sympify(out["CT"]["alpha3_R3"]), sp.sympify(out["TSS"]["alpha3_R3"])
    a3_ss = -1 / (2 * sp.pi)
    a3_t = sp.simplify(a3_tss - a3_ss)
    say(f"SS (exact at all R): alpha^3/R^3 coefficient -1/(2 pi); no other term.")
    say(f"T = (T+SS) - SS: alpha^3/R^3 near zone {a3_t}; alpha^4/R^2 {out['TSS']['alpha4_R2_per_S(1)']} S(1); "
        f"far zone alpha alpha_d/R^5 {out['TSS']['far_alpha_alphad_R5']}, plus the far-zone tail +alpha^3/(2 pi R^3)")
    say("      (T+SS has no 1/R^3 term in the far zone: J has only b^-1, b^-2, ... there).")
    tot3 = sp.simplify(a3_ct + a3_tss)
    say(f"Total alpha^3/R^3: {tot3}; split T / SS / CT = {a3_t} / {a3_ss} / {a3_ct}")
    lw_ct, lw_tss = sp.sympify(out["CT"]["log_weight_pK3"]), sp.sympify(out["TSS"]["log_weight_pK3"])
    say(f"alpha^7 log (double pole at s = -3, weight p K3 x the core's S(2)-type moment): CT {lw_ct}, T+SS {lw_tss}, "
        f"shares CT {sp.nsimplify(lw_ct/(lw_ct+lw_tss))} = {sp.nsimplify(lw_ct/(lw_ct+lw_tss))*88}/88, "
        f"T {sp.nsimplify(lw_tss/(lw_ct+lw_tss))} = {sp.nsimplify(lw_tss/(lw_ct+lw_tss))*88}/88 (SS has no log)")
    say("For the hydrogenic 1s core: S(-1) = 2/Z^2, S(0) = 1, S(1) = 2Z^2/3. Hence total near zone")
    say("  alpha^2/(Z^2 R^4) + (" + str(tot3) + ") alpha^3/R^3 + Z^2 alpha^4/(3 R^2) + ...; T gets 3/4 and CT 1/4 of the alpha^4 term.")
    say(f"Far-zone tail of the total beyond 1/R^5 (pole of Ktilde at s = 2, K -> -3/y^2): -(3/2) S(-3)/R^6 (no c).")

    # numerical confirmation, one oscillator f = w = c = 1
    mp.mp.dps = 30
    rho = mp.mpf("1e-4")
    ct = ct_imag(rho)
    n2 = ct * rho**4
    n3 = (ct - mp.mpf(1) / (2 * rho**4)) * rho**3
    say(f"  numeric CT, wR/c = 1e-4: E rho^4 = {mp.nstr(n2, 12)} (exact 1/2); (E - 1/(2 rho^4)) rho^3 = {mp.nstr(n3, 10)}"
        f" (expected {mp.nstr(-2/(3*mp.pi), 10)} + O(rho))")
    tss = tss_imag(rho)
    n3t = tss * rho**3
    say(f"  numeric T+SS, wR/c = 1e-4: E rho^3 = {mp.nstr(n3t, 10)} (expected {mp.nstr(-1/(2*mp.pi), 10)} + O(rho))")
    rho = mp.mpf("1e4")
    say(f"  numeric far zone wR/c = 1e4: CT rho^5 = {mp.nstr(ct_imag(rho)*rho**5, 10)} (4/pi = {mp.nstr(4/mp.pi, 10)}); "
        f"T+SS rho^5 = {mp.nstr(tss_imag(rho)*rho**5, 10)} (-5/(4pi) = {mp.nstr(-5/(4*mp.pi), 10)}); "
        f"total rho^5 = {mp.nstr(tot_imag(rho)*rho**5, 10)} (11/(4pi) = {mp.nstr(11/(4*mp.pi), 10)})")
    RESULTS["limits"] = out
    RESULTS["limits"]["T_alpha3_R3_near"] = str(a3_t)
    RESULTS["limits"]["SS_alpha3_R3"] = "-1/(2*pi)"
    RESULTS["limits"]["total_alpha3_R3"] = str(tot3)
    ok = (sp.simplify(tot3 + sp.Rational(7, 6) / sp.pi) == 0 and a3_t == 0
          and sp.sympify(out["CT"]["far_alpha_alphad_R5"]) == 4 / sp.pi
          and sp.simplify(sp.sympify(out["TSS"]["far_alpha_alphad_R5"]) + sp.Rational(5, 4) / sp.pi) == 0)
    return ok


def main():
    t0 = time.time()
    say("Task N1c, part 1 (checker, blind): derivation of T + SS + CT and identity with arXiv:1007.1440v1 eq. (ION-ALL).")
    say("Exploratory (DEVIATIONS.md D-007). Exact steps in SymPy " + sp.__version__ + "; numerics in mpmath " + mp.__version__ + ".")
    status = {}
    for name, fn in [("1_time_orderings", part1), ("2_photon_sums", part2), ("3_xi_identities", part3),
                     ("4_radial", part4), ("5_CT_rotation", part5), ("6_combination", part6),
                     ("7_printed", part7), ("8_limits", part8)]:
        status[name] = bool(fn())
        say(f"--> section {name}: {'PASS' if status[name] else 'FAIL'}")
    RESULTS["status"] = status
    RESULTS["all_pass"] = all(status.values())
    header("Summary")
    for k_, v_ in status.items():
        say(f"  {k_}: {'PASS' if v_ else 'FAIL'}")
    say(f"  all: {'PASS' if RESULTS['all_pass'] else 'FAIL'}   ({time.time() - t0:.0f} s)")
    OUT_JSON.write_text(json.dumps(RESULTS, indent=1) + "\n")


if __name__ == "__main__":
    main()
