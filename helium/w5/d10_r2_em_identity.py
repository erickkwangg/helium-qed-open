#!/usr/bin/env python3
"""W5 stage D10 part 5, step 5b part 2b'': the operator identity between D5's dropped term and D4's E_L2^C (NOTES
43g item 2, the limit of 43h). Internal: no printed value is read.

    python helium/w5/d10_r2_em_identity.py   # writes d10_r2_em_identity.json and _output.txt (seconds)

Part 2b' (43h) matched one number: the dropped term's ln(2K/mu) coefficient in R2 (-4/3, from D5's word algebra)
against c0/3 of D4's E_L2^C. This script tests whether the two are the same operator with the same radiative-photon
integrand, in symbolic d, each side built from its own stage's code. If so, 43h's match follows from an identity,
and the two differ only in the radiative photon's region: k > Lambda in E_L, all k2 in E_M.

Rule, fixed before the output existed:
  1. D5's side. (a) D5's word algebra (d5._expand_word and d5._canon through d10_r2_em_dropped.dropped_by_power) on
     the six orderings of D5's B1: the dropped terms must equal the committed d10_r2_em_dropped.json, and the one
     k2^-2 term is A S X B with -4/k1. Its operator is (1/2) x D5's B3 operator (d1^n d2^m V) e^{i k1.r}: that file's
     checks 2a-2c (read as flags). (b) Per unit of the B3 operator the dropped weight w_D = (-4/k1)(1/2)/k2^2
     factorizes into an exchange factor w_x(k1) and the radiative factor 1/k2^2; the kept weight -2/(k1^2 (k1 + k2))
     (D5's B2) does not (control: d^2 ln w/dk1 dk2). (c) With D5's measure e^4/(4 k1 k2) = [e^2/(2k1)][e^2/(2k2)]:
     the exchange factor e^2/(2k1) w_x is -(4 pi alpha/k1^2), minus the kernel of (alpha/2) W^{nm} (with
     delta_perp(k1); D4's convention for H^(4)'s orbit-orbit term); the radiative factor e^2/(2k2) k2^-2 (d-1)/d
     integrates to D4's prefactor c_L2 (alpha/pi) I_eps with c_L2 = d4_low_energy.prefactors()[1], I_eps = pi^2 (d-1)/d
     int d^dk/((2pi)^d k^3) (checked against D4's closed form for k > Lambda, d4_low_energy.I_eps_closed).
  2. The operators, pointwise in d = 3 on a generic test function g, a generic V(r1, r2) and a generic symmetric W
     (W stands to the left of p, as in D4, so it is never differentiated): D4's E_L2^C has, per electron a,
     [dj_a^m, [V, p_a^m]] with dj_2 = -(alpha/2) W^{mi} p_1^i and dj_1 = -(alpha/2) W^{ij} p_2^j. Each must equal
     item 1(c)'s operator, the exchange factor's coefficient (-1) x (alpha/2) W^{nm} (d_1^n d_2^m V).
     Control: the p^4 part of the current, -(1/2) p_2^m p_2^2, in place of dj_2 gives a different operator.
  3. Momentum space, symbolic d. (a) D4's I_C numerator l^2 - (k.l)^2/k^2 (l = q - k) equals D5's B5 numerator
     delta_perp^{mn}(k) q^m q^n (explicit vectors in d = 3, 4, 5). (b) The recipe for a weight w: (1<->2) x
     [e^2/(2k1)][e^2/(2k2)] x w x (d-1)/d x (4 pi alpha) (the transform of d_1^m d_2^n [alpha/r] = -d^m d^n [alpha/r],
     +q^m q^n 4 pi alpha/q^2, shifted by e^{i k1.r}). With the kept weight it must give D5's committed exact H_M2
     (d5_middle_energy.json, compared through d5.C_d and d5.k1_integral at d = 27/10 and 33/10, 30 digits): this
     fixes the recipe's measure, (1<->2) and signs on D5's own result. (c) With w_D it gives P_D [int d^dk2/((2pi)^d
     k2^3)] I_C(q) alpha^3. D4's E_L2^C is c_L2 (alpha/pi) I_eps x (conv) alpha^2 I_C(q) = P_C [int ...] I_C(q)
     alpha^3, with conv = coordinate_route_d3's coefficient / I_C(3) (D4's own code; -32 pi^2 expected) and, as a
     second route, -2 (4 pi)^2 from the two kernels. Check P_D = P_C in symbolic d.
  4. Consequences, beside committed values: (a) with D4's radiative region (k > Lambda), D4's pipeline
     (d4_l2c.reduce_IC, trunc1, d4_low_energy.expand_with_I) run with P_D in place of D4's prefactor must give the
     committed E_L2^C of d4_l2c.json, finite part and ln Lambda_eps part (this can only fail by a slip, since
     P_D = P_C; it shows the identity carries the O(eps) parts); (b) D5's region (all k2) makes the radiative integral
     scaleless in d, which is why D5 dropped the term (a statement, not a computation); (c) in R2 (d = 3, transverse
     modes, photon mass mu, cutoff K) the radiative integral is int d^3k/((2pi)^3 omega^3) = [ln(2K/mu) - 1]/(2 pi^2);
     with P_D(3) and D4's I_C(3) it must give the committed dropped_term_at_photon_mass of d10_r2_em_ls.json exactly.
  Negative controls: the operator ratio 1 in place of 1/2 fails 3(c) and 4(c); item 2's p^4 current; item 1(b)'s
  kept weight.
Not covered: the longitudinal and scalar modes (part 2b's 1/6 rule is used as committed, not redone); the other
dropped terms beyond their power counting (42h); that E_L2^C is the only low-energy piece with this overlap.
"""

import json
import pathlib
import sys

import mpmath
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d4_low_energy as d4  # noqa: E402
import d4_l2c as d4b  # noqa: E402
import d5_middle_energy as d5  # noqa: E402
import d10_r2_em_dropped as drp  # noqa: E402

D, EPS, ALPHA = d4.D, d4.EPS, d4.ALPHA
K1, K2 = d5.K1s, d5.K2s


def load(name):
    return json.loads((HERE / name).read_text())


def six_orderings():
    """D5's B1 orderings, three relabelled so that k2 is radiative (as in d5.retardation_algebra)."""
    K = K1 + K2
    R_ = lambda k: ("R", k)  # noqa: E731
    return [["A", R_(K1), "S", R_(K2), "B"], ["B", R_(K2), "S", R_(K1), "A"],
            ["A", R_(K1), "B", R_(K), "S"], ["S", R_(K), "A", R_(K2), "B"],
            ["B", R_(K2), "A", R_(K), "S"], ["S", R_(K), "B", R_(K1), "A"]]


def pointwise_operators(n=3):
    """Item 2. Returns (electron 2 equals D5's operator, electron 1 equals it, the p^4 control differs)."""
    xs, ys = d4.coords(n)
    allc = (*xs, *ys)
    V = sp.Function("V")(*allc)
    g = sp.Function("g")(*allc)
    W = [[sp.Function(f"W{min(i, j)}{max(i, j)}")(*allc) for j in range(n)] for i in range(n)]
    p1 = [d4.p_op(xs, i) for i in range(n)]
    p2 = [d4.p_op(ys, i) for i in range(n)]

    def comm_V(pa, m):  # f -> [V, p_a^m] f
        return lambda f: V * pa[m](f) - pa[m](V * f)

    def dj2(m):
        return lambda f: -ALPHA / 2 * sum(W[m][i] * p1[i](f) for i in range(n))

    def dj1(i):
        return lambda f: -ALPHA / 2 * sum(W[i][j] * p2[j](f) for j in range(n))

    def dj2_p4(m):
        return lambda f: -sp.Rational(1, 2) * p2[m](sum(p2[l](p2[l](f)) for l in range(n)))

    def dcomm(dj, pa):
        return sum(dj(m)(comm_V(pa, m)(g)) - comm_V(pa, m)(dj(m)(g)) for m in range(n))

    # D5's operator after the k1 integral: (exchange coefficient -1) x (alpha/2) W^{nm} d_1^n d_2^m V
    d5_op = -1 * ALPHA / 2 * sum(W[a][b] * sp.diff(V, xs[a], ys[b]) for a in range(n) for b in range(n)) * g
    e2_ok = sp.expand(dcomm(dj2, p2) - d5_op) == 0
    e1_ok = sp.expand(dcomm(dj1, p1) - d5_op) == 0
    ctrl_differs = sp.expand(dcomm(dj2_p4, p2) - d5_op) != 0
    return e2_ok, e1_ok, ctrl_differs


def numerator_identity():
    ok = True
    for d in (3, 4, 5):
        k = sp.Matrix(sp.symbols(f"k0:{d}", real=True))
        q = sp.Matrix(sp.symbols(f"q0:{d}", real=True))
        kk = (k.T * k)[0]
        l = q - k
        lhs = (l.T * l)[0] - ((k.T * l)[0]) ** 2 / kk
        rhs = (q.T * (sp.eye(d) - k * k.T / kk) * q)[0]
        ok = ok and sp.simplify(lhs - rhs) == 0
    return ok


def recipe(w, ratio=1):
    """Item 3(b): the kernel integrand per N = delta_perp^{mn}(k1) q^m q^n/|q - k1|^2, without the two measures."""
    e2 = 4 * sp.pi * ALPHA
    return 2 * (e2 / (2 * K1)) * (e2 / (2 * K2)) * w * ratio * (D - 1) / D * (4 * sp.pi * ALPHA)


def main(outdir=HERE):
    chk = {}
    lnK, lnmu, lnq = sp.symbols("ln_K ln_mu lnq")
    loc = {"ln_K": lnK, "ln_mu": lnmu, "lnq": lnq}
    dropj = load("d10_r2_em_dropped.json")
    l2c = load("d4_l2c.json")
    lsj = load("d10_r2_em_ls.json")
    d5j = load("d5_middle_energy.json")
    assert l2c["all_checks_pass"] and lsj["all_checks_pass"] and d5j["all_checks_pass"]
    # d10_r2_em_dropped.json has one failed check by design (1b, the origin; 42h); the ones used here must pass
    used = ["1a_one_log_term_ASXB_-4/k1", "2a_[H0,p2]_is_i_d2V", "2b_psi_d(g_psi)_is_half_psi^2_dg_plus_a_derivative",
            "2c_delta_perp_k_is_0"]
    assert all(dropj["checks"][c] for c in used)

    # 1(a). the word algebra rerun
    dall = drp.dropped_by_power(six_orderings())
    committed = {(x["word"], x["k2_power"]): sp.sympify(x["coefficient"], locals={"k1": K1})
                 for x in dropj["dropped_all"]}
    chk["1a_word_algebra_rerun_equals_committed_dropped_terms"] = (
        set(dall) == set(committed) and all(sp.simplify(dall[k] - committed[k]) == 0 for k in dall))
    c_log = dall[("ASXB", -2)]
    chk["1a_the_k2^-2_term_is_ASXB_-4/k1"] = sp.simplify(c_log + 4 / K1) == 0
    ratio = sp.Rational(dropj["operator_ratio_dropped_to_kept"])
    chk["1a_operator_ratio_is_1/2"] = ratio == sp.Rational(1, 2)
    # 1(b). factorization
    w_D = c_log * ratio / K2**2
    w_kept = -2 / (K1**2 * (K1 + K2))
    mixed = lambda w: sp.simplify(sp.diff(sp.log(w.subs({K1: sp.Symbol("u", positive=True), K2: sp.Symbol(  # noqa
        "v", positive=True)})), sp.Symbol("u", positive=True), sp.Symbol("v", positive=True)))
    chk["1b_dropped_weight_factorizes"] = mixed(-w_D) == 0
    chk["1b_control_kept_weight_does_not"] = mixed(-w_kept) != 0
    w_x = sp.simplify(w_D * K2**2)               # the k1 factor, per unit of the B3 operator
    # 1(c). exchange and radiative factors
    e2 = 4 * sp.pi * ALPHA
    x_factor = sp.simplify(e2 / (2 * K1) * w_x)
    chk["1c_exchange_factor_is_-(4 pi alpha/k1^2)"] = sp.simplify(x_factor + 4 * sp.pi * ALPHA / K1**2) == 0
    x_coeff = sp.simplify(x_factor / (4 * sp.pi * ALPHA / K1**2))       # in units of (alpha/2) W's kernel
    _, cL2 = d4.prefactors()
    chk["1c_D4_prefactor_c_L2_is_2"] = cL2 == 2
    # int e^2/(2k) k^-2 (d-1)/d = (e^2/2)(d-1)/d int k^-3 must be c_L2 (alpha/pi) pi^2 (d-1)/d int k^-3
    chk["1c_radiative_factor_is_D4s_c_L2_(alpha/pi)_I_eps"] = sp.simplify(e2 / 2 - cL2 * ALPHA / sp.pi * sp.pi**2) == 0
    I_closed, Lam = d4.I_eps_closed()
    I_def = sp.pi**2 * (D - 1) / D * d5.Omega(D) / (2 * sp.pi) ** D * Lam ** (D - 3) / (3 - D)
    chk["1c_I_eps_normalization_equals_D4s_closed_form"] = sp.simplify(sp.gammasimp(I_def - I_closed)) == 0

    # 2. pointwise operators
    e2_ok, e1_ok, ctrl_p4 = pointwise_operators(3)
    chk["2_electron_2_[dj2,[V,p2]]_equals_D5s_operator"] = e2_ok and x_coeff == -1
    chk["2_electron_1_[dj1,[V,p1]]_equals_D5s_operator"] = e1_ok and x_coeff == -1
    chk["2_control_p^4_current_differs"] = ctrl_p4

    # 3. momentum space
    chk["3a_I_C_numerator_equals_B5_numerator_d345"] = numerator_identity()
    P_kept = sp.simplify(recipe(w_kept) * K1**3 * K2 * (K1 + K2) / ALPHA**3)
    chk["3b_kept_recipe_has_no_k"] = not P_kept.has(K1) and not P_kept.has(K2)
    coef, _ = d5.k1_integral()
    exact = sp.sympify(d5j["H_M2"]["exact_in_d_over_alpha3_q^(2d-5)"], locals={"d": D})
    agree = []
    with mpmath.workdps(30):
        for dv in (sp.Rational(27, 10), sp.Rational(33, 10)):
            a = sp.N((P_kept * d5.C_d() * coef).subs(D, dv), 30)
            b = sp.N(exact.subs(D, dv), 30)
            agree.append(abs(a - b) <= sp.Float("1e-25", 30) * abs(b))
    chk["3b_kept_recipe_gives_D5s_committed_H_M2_at_d=2.7_and_3.3"] = all(agree)
    P_D = sp.simplify(recipe(w_D) * K1**2 * K2**3 / ALPHA**3)
    chk["3c_dropped_recipe_has_no_k"] = not P_D.has(K1) and not P_D.has(K2)
    two_r4, coord = d4b.coordinate_route_d3()
    C_IC, _ = d4b.reduce_IC()
    C3 = sp.simplify(C_IC.subs(D, 3))
    conv = sp.simplify(coord / C3)
    chk["3c_conv_from_D4_code_equals_two_kernel_route_-2(4pi)^2"] = two_r4 and sp.simplify(
        conv + 2 * (4 * sp.pi) ** 2) == 0
    P_C = sp.simplify(sp.Integer(cL2) / sp.pi * sp.pi**2 * (D - 1) / D * conv)
    chk["3c_P_D_equals_P_C_in_symbolic_d"] = sp.simplify(P_D - P_C) == 0
    P_D1 = sp.simplify(recipe(w_D, 1 / ratio) * K1**2 * K2**3 / ALPHA**3)      # ratio 1 in place of 1/2
    chk["3c_control_ratio_1_fails"] = sp.simplify(P_D1 - P_C) != 0

    # 4(a). E_L2^C through D4's pipeline with P_D
    pref_D = sp.simplify(P_D / (sp.pi**2 * (D - 1) / D))      # coefficient of alpha^3 I_eps I_C
    chk["4a_P_D_over_I_eps_normalization_is_d_independent"] = not pref_D.has(D)
    c_eps = d4b.trunc1((C_IC.subs(D, 3 - 2 * EPS) / ((4 * sp.pi) ** EPS * sp.gamma(1 + EPS)))
                       * sp.exp(-2 * EPS * d4b.LNQ))
    rC, pC = d4.expand_with_I(c_eps)
    fin = sp.expand(sp.expand_log(sp.expand(sp.simplify(pref_D * rC) / sp.pi), force=True))
    logc = sp.expand(sp.simplify(pref_D * pC) / sp.pi)
    fin_c = sp.sympify(l2c["E_L2_C"]["finite"], locals={"lnq": d4b.LNQ})
    log_c = sp.sympify(l2c["E_L2_C"]["lnLambda_eps"])
    chk["4a_finite_part_equals_committed_E_L2C"] = sp.simplify(fin - fin_c) == 0
    chk["4a_lnLambda_part_equals_committed_E_L2C"] = sp.simplify(logc - log_c) == 0
    # 4(c). R2: d = 3, transverse, photon mass
    k, Kc, mu = sp.symbols("k K mu", positive=True)
    om = sp.sqrt(k**2 + mu**2)
    const = sp.limit(sp.integrate(k**2 / om**3, (k, 0, Kc)).rewrite(sp.log) - sp.log(Kc / mu), Kc, sp.oo)
    chk["4c_int_k^2/omega^3_is_ln(2K/mu)-1"] = sp.simplify(const - (sp.log(2) - 1)) == 0
    rad_R2 = (lnK - lnmu + const) / (2 * sp.pi**2)            # int d^3k/((2pi)^3 omega^3), K >> mu
    drop_R2 = sp.expand(sp.simplify(P_D.subs(D, 3) * rad_R2 * C3 / sp.pi))        # in pi alpha^3 q
    drop_c = sp.sympify(lsj["dropped_term_at_photon_mass"], locals=loc)
    chk["4c_R2_value_equals_committed_dropped_term_at_photon_mass"] = sp.simplify(sp.expand(drop_R2 - drop_c)) == 0
    drop_R2_ctrl = sp.expand(sp.simplify(P_D1.subs(D, 3) * rad_R2 * C3 / sp.pi))
    chk["4c_control_ratio_1_fails"] = sp.simplify(sp.expand(drop_R2_ctrl - drop_c)) != 0

    allok = all(chk.values())
    lines = [
        "W5 stage D10 part 5, step 5b part 2b'': the operator identity between D5's dropped term and D4's E_L2^C "
        "(d10_r2_em_identity.py)",
        "m = 1, e^2 = 4 pi alpha, symbolic d unless stated. Internal: no printed value is read.",
        "",
        f"1. D5's word algebra rerun on the six orderings: dropped terms equal the committed file "
        f"({chk['1a_word_algebra_rerun_equals_committed_dropped_terms']}); k2^-2 term A S X B with {c_log}; "
        f"operator ratio {ratio}",
        f"   per unit of D5's B3 operator: dropped weight {w_D} = [{w_x}] x k2^-2 (factorizes); kept weight "
        f"{w_kept} (does not)",
        f"   exchange factor e^2/(2k1) x {w_x} = {x_factor} = ({x_coeff}) x the kernel of (alpha/2) W (with "
        "delta_perp(k1))",
        f"   radiative factor e^2/(2k2) k2^-2 (d-1)/d integrates to c_L2 (alpha/pi) I_eps, c_L2 = {cL2} (D4)",
        "2. pointwise (d = 3, generic V, W, g): [dj_a^m, [V, p_a^m]] = -(alpha/2) W^{nm} d_1^n d_2^m V for a = 1 and 2, "
        f"D5's operator: {e2_ok and e1_ok}; p^4 current control differs: {ctrl_p4}",
        f"3. kernels: recipe with the kept weight, P_kept = {P_kept} (equals D5's committed H_M2 at d = 2.7, 3.3: "
        f"{all(agree)})",
        f"   dropped: P_D = {P_D}; E_L2^C: P_C = c_L2/pi x pi^2 (d-1)/d x conv = {P_C}, conv = {conv}",
        f"   P_D = P_C: {chk['3c_P_D_equals_P_C_in_symbolic_d']}; control with ratio 1: {P_D1}",
        "   So D5's dropped term and D4's E_L2^C are one operator, alpha W^{ij} d^i d^j [alpha/r]_eps (both electrons),",
        "   with one radiative integrand, c_L2 (alpha/pi) pi^2 (d-1)/d d^dk/((2pi)^d k^3); they differ only in the",
        "   radiative photon's region: k > Lambda in E_L, all k2 in E_M (scaleless in d, so D5 drops it).",
        f"4. (a) D4's pipeline with P_D: E_L2^C = pi alpha^3 ({fin} + ({logc}) lnLambda_eps) q; committed "
        f"{l2c['E_L2_C']['finite']}, {l2c['E_L2_C']['lnLambda_eps']}",
        f"   (c) R2, d = 3, transverse modes: {drop_R2} (pi alpha^3 q); committed dropped_term_at_photon_mass "
        f"{lsj['dropped_term_at_photon_mass']}; control with ratio 1: {drop_R2_ctrl}",
        "",
        "Checks: " + ", ".join(f"{a}: {'pass' if v else 'FAIL'}" for a, v in chk.items()),
        f"All checks pass: {allok}",
    ]
    out = {
        "stage": "D10 part 5, step 5b part 2b'' (operator identity: D5's dropped term = D4's E_L2^C)",
        "units": "m = 1; e^2 = 4 pi alpha; kernels per alpha^3 x [int d^dk/((2pi)^d k^3)] x I_C(q); R2 value in "
                 "pi alpha^3 q with ln_K = ln(K/m), ln_mu = ln(mu/m)",
        "checks": {a: bool(v) for a, v in chk.items()}, "all_checks_pass": bool(allok),
        "dropped_weight_per_B3": str(w_D), "exchange_factor": str(x_factor), "exchange_in_units_of_halfW_kernel":
            str(x_coeff), "P_kept": str(P_kept), "P_D": str(P_D), "P_C": str(P_C), "conv": str(conv),
        "E_L2C_from_P_D": {"finite": str(fin), "lnLambda_eps": str(logc)},
        "R2_dropped_from_identity": str(drop_R2),
        "controls": {"P_D_ratio_1": str(P_D1), "R2_ratio_1": str(drop_R2_ctrl)},
        "not_done": ["the longitudinal and scalar modes (part 2b's 1/6 rule, used as committed)",
                     "the other dropped terms beyond their power counting (42h)"],
        "inputs": ["d5_middle_energy.py (word algebra, C_d, k1_integral) and .json (exact H_M2)",
                   "d10_r2_em_dropped.py (dropped_by_power) and .json (dropped terms, operator ratio, checks 1a, 2a-2c)",
                   "d4_low_energy.py (prefactors, I_eps_closed, expand_with_I, coords, p_op)",
                   "d4_l2c.py (reduce_IC, coordinate_route_d3, trunc1) and .json (E_L2^C)",
                   "d10_r2_em_ls.json (dropped_term_at_photon_mass)"],
    }
    (pathlib.Path(outdir) / "d10_r2_em_identity.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (pathlib.Path(outdir) / "d10_r2_em_identity_output.txt").write_text(text + "\n")
    print(text)
    return 0 if allok else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
