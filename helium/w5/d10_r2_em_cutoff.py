#!/usr/bin/env python3
"""W5 stage D10 part 5, step 5b part 1: E_M = H_M1 + H_M2 in d = 3 with a photon-momentum cutoff K, set beside step 5a's
target U for the pi q block (NOTES 41b, 41f item 2). Internal: no printed value is read.

    python helium/w5/d10_r2_em_cutoff.py   # writes d10_r2_em_cutoff.json and _output.txt (under a minute)

R2 (NOTES 35d): d = 3; the NR theory's photons are massless and transverse (Coulomb gauge, as in D5), with momenta below
a cutoff K, binding << Lambda << K << m; the photon mass mu enters only the high-energy rows and the soft regions
subtracted from them; powers of K are dropped, as in every block of R2. Step 5a found that the part of R2's pi q block
that no step has derived, E_M with the soft region it brings, must be U = (4/3) ln(mu/q) + 7/9 (pi alpha^3 q).

Rule, fixed before the output existed:
  0. Inputs: D5's derived forms (d5_middle_energy.py): H_M1's bracket b(k1, k2, k3), its k integrand
     (1 + c^2) Btil/(2 k1 k2) at d = 3 and J (A2-A6); H_M2's kernel after the retardation algebra (B1-B5),
       H_M2(q) = -2 (4 pi alpha)^3 ((d-1)/(2d)) int int [q^2 - (q.k1)^2/k1^2]/(k1^3 |q - k1|^2 k2 (k1 + k2));
     D5's word algebra (_expand_word, _canon) for item 7; h1 (d5_m1_exact.json); U and D7's E_M
     (d10_r2_chi_blocks.json); step 1's S (d10_r2_hydrogen.json).
  1. H_M1's k3 integral with |k3| < K: (1/(2 pi^2)) int_0^K k3 b dk3 exactly, expanded at large K. Checked: no ln K
     (the cutoff form of D5's B_d = 0 at d = 3); its K^0 term equals D5's limit Btil/(2 pi^2) exactly.
  2. H_M1's k integral: the large-k behaviour of D5's d = 3 integrand, angle-averaged, is -1/k^2 + O(k^-4), with no
     k^-3 term (checked numerically at k = 10^2, 10^3, 10^4, an estimate). So a cutoff gives D5's J plus a power of K,
     and H_M1 in R2 is h1, the d-dimensional value.
  3. H_M2's k2 integral with |k2| < K: (1/(2 pi^2)) [K - k1 ln((K + k1)/k1)] exactly (checked by differentiation), so
     -(k1/(2 pi^2)) ln K + (k1/(2 pi^2)) ln k1 + K/(2 pi^2) + O(k1^2/K). The K-linear term is dropped (a power; its
     k1 integral also diverges where the exchanged photon is soft, as a mass-renormalization term would).
  4. The k1 integral at d = 3: I(s) = int d^3k/(2pi)^3 [q^2 - (q.k)^2/k^2] k^(s-2)/|q - k|^2 = q^(1+s) I1(s), by D4's
     G(a, b) with s an analytic regulator (terms without |q - k| are scaleless); I1(0) and I1'(0) exactly, each checked
     by direct quadrature at q = 1 (A by direct quadrature over the angle; 25 digits).
  5. E_M with the cutoff: H_M1 + H_M2 = pi alpha^3 q [a_K ln(K/q) + c_M]. Checked: a_K = 2 x D5's pole (2/3), the
     rule of the other rows (1/(2 eps) <-> ln K).
  6. Beside U: R = U - E_M^cut, the part of R2's pi q block still not derived. Checked: R has no ln q, ln Lambda,
     ln alpha, h2 or chi0, so it has the form of a soft region, a function of K/mu alone: R = -[(4/3) ln(K/mu) + c_s].
     Reported: c_s, and delta = c_s - 4 x (S's constant), the constant beyond 4 S (step 1's S = (1/3)[ln(2K/mu) - 5/6]).
  7. D5's terms of H_M2 dropped as scaleless in d dimensions (the two orderings with the seagull in the middle, and the
     pure powers of 1/k2 after partial fractions), listed with their k2 power. With the measure d^3k2/(2 k2), a
     coefficient k2^-2 gives a logarithm at d = 3 if the word has a k2-independent part. They are listed, not computed.
  Negative controls: (a) H_M2 without its k1 ln k1 term leaves ln q in R; (b) the d-dimensional ln q coefficient
  (-8/3) in place of the cutoff's leaves ln q in R; (c) the k3 integral of H_M1 with one bracket term dropped has a
  ln K.
Fixed after the first run (7e98b92), in the checks only; no formula that gives a value changed, and the first run's
E_M^cut, R and delta were the values below: item 1's large-K series (SymPy merged ln K into the K^0 term; now each
partial fraction is expanded by hand), item 2's normalization (the rule said -2/k^2; D5's J subtracts 1/k^2, so it
is -1/k^2), item 4's G at d = 3 (an int 3 made d/2 a float; now sp.Integer(3)) and item 4's quadrature (the closed
form lost its digits at large k; now A by direct quadrature over the angle).
Not covered: the soft region E_M brings (the massive photon's transverse, longitudinal and scalar modes); which of the
dropped terms of item 7 survive in R2 and where they belong (E_M or E_L's tail); chi at photon mass from its own
amplitude.
"""

import json
import pathlib
import sys

import mpmath
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d4_l2c as d4b  # noqa: E402
import d5_middle_energy as d5  # noqa: E402


def load(name):
    return json.loads((HERE / name).read_text())


k1, k2, k3, K, t = sp.symbols("k1 k2 k3 K t", positive=True)


def btil(a, b):
    return (a * sp.log(a) + b * sp.log(b)) / (a + b) - (a * sp.log(a) - b * sp.log(b)) / (a - b)


def bracket(drop=None):
    terms = [1 / ((k1 + k2) * (k2 + k3)), 1 / ((k1 + k3) * (k1 + k2)), 1 / ((k1 + k3) * (k2 + k3))]
    if drop is not None:
        terms.pop(drop)
    return sum(terms)


def k3_cutoff(drop=None):
    """(1/(2 pi^2)) int_0^K k3 b dk3 by partial fractions in k3: a constant term c0 gives c0 K, a term c/(k3 + a) gives
    c ln((K + a)/a) = c ln K - c ln a + O(1/K). Returns the coefficients of K and ln K and the K^0 term."""
    integrand = sp.apart(sp.together(k3 * bracket(drop)), k3)
    lin, lnK_coeff, rest = 0, 0, 0
    for term in sp.Add.make_args(integrand):
        if not term.has(k3):
            lin += term
            continue
        num, den = sp.fraction(sp.together(term))
        assert sp.degree(den, k3) == 1 and not num.has(k3), term
        a = sp.simplify(den.subs(k3, 0) / sp.diff(den, k3))
        c = sp.simplify(num / sp.diff(den, k3))
        lnK_coeff += c
        rest += -c * sp.log(a)
    n = 2 * sp.pi**2
    return sp.simplify(lin / n), sp.simplify(lnK_coeff / n), sp.simplify(rest / n)


def hm1_large_k(ks=(100, 1000, 10000)):
    """D5's d = 3 integrand of J, (1 + c^2) Btil/(2 k1 k2) at q = 1, averaged over the angle (x = cos theta); returns
    k^3 (avg + 1/k^2) at each k (it must tend to 0 like 1/k if there is no k^-3 term). Estimate (quadrature)."""
    out = []
    with mpmath.workdps(40):
        def f(k, x):
            a = mpmath.sqrt(k * k - k * x + mpmath.mpf(1) / 4)
            b = mpmath.sqrt(k * k + k * x + mpmath.mpf(1) / 4)
            c2 = (mpmath.mpf(1) / 4 - k * k) ** 2 / (a * a * b * b)
            if abs(a - b) < mpmath.mpf(10) ** -25:
                bt = (a * mpmath.log(a) + b * mpmath.log(b)) / (a + b) - (mpmath.log(a) + 1)
            else:
                bt = (a * mpmath.log(a) + b * mpmath.log(b)) / (a + b) - (a * mpmath.log(a) - b * mpmath.log(b)) / (a - b)
            return (1 + c2) * bt / (2 * a * b)
        for k in ks:
            k = mpmath.mpf(k)
            avg = mpmath.quad(lambda x: f(k, x), [-1, 0, 1]) / 2
            out.append(float(k**3 * (avg + 1 / k**2)))
    return out


def k2_cutoff_ok():
    """int_0^K k2/(k1 + k2) dk2 = K - k1 ln((K + k1)/k1), by differentiation, and its large-K form."""
    F = K - k1 * sp.log((K + k1) / k1)
    deriv = sp.simplify(sp.diff(F, K) - K / (k1 + K)) == 0
    at0 = sp.simplify(F.subs(K, 0)) == 0
    ser = sp.expand(sp.expand_log(sp.series(F.subs(K, 1 / t), t, 0, 1).removeO(), force=True))
    form = sp.simplify(ser - (1 / t + k1 * sp.log(t) + k1 * sp.log(k1))) == 0
    return deriv and at0 and form


def I_of_s():
    """I(s)/q^(1+s) at d = 3 by D4's G(a, b); scaleless terms (no |q-k|) dropped; s an analytic regulator."""
    s = sp.Symbol("s")
    K2, L2, Q2 = sp.symbols("K2 L2 Q2", positive=True)
    qk = (Q2 + K2 - L2) / 2
    integrand = sp.expand((Q2 - qk**2 / K2) * K2 ** ((s - 2) / 2) / L2)
    total = 0
    for term in sp.Add.make_args(integrand):
        pw = term.as_powers_dict()
        ek, el = pw.get(K2, 0), pw.get(L2, 0)
        eq = pw.get(Q2, 0)
        c = sp.simplify(term / (K2**ek * L2**el * Q2**eq))
        if el in (0, 1):    # l^0 or l^2: scaleless
            continue
        g = d4b.G(-ek, -el, sp.Integer(3))
        qpow = sp.simplify(2 * eq + 3 + 2 * ek + 2 * el)
        assert sp.simplify(qpow - (1 + s)) == 0, term
        total += c * g
    total = sp.simplify(total)
    ser = sp.series(total, s, 0, 2).removeO()
    I0 = sp.nsimplify(sp.simplify(ser.coeff(s, 0)))
    I0p = sp.simplify(ser.coeff(s, 1))
    return total, I0, sp.simplify(sp.expand_log(I0p, force=True)), s


def I_numeric():
    """I1(0) and I1'(0) at q = 1 by quadrature: (1/(4 pi^2)) int_0^inf dk k^s A(k), A(k) = int_{-1}^{1} (1 - c^2)/(1 + k^2
    - 2 k c) dc, with A by direct quadrature over c (no closed form, so no cancellation at small or large k), 25 digits.
    Also checks the closed form A(k) = (1 + k^2)/(2 k^2) - (1 - k^2)^2/(4 k^3) ln|(1 + k)/(1 - k)| at four points."""
    with mpmath.workdps(25):
        def A_direct(k):
            return mpmath.quad(lambda c: (1 - c * c) / (1 + k * k - 2 * k * c), [-1, 0, 1])

        def A_closed(k):
            with mpmath.workdps(50):
                return (1 + k * k) / (2 * k * k) - (1 - k * k) ** 2 / (4 * k**3) * mpmath.log(abs((1 + k) / (1 - k)))
        closed_ok = all(abs(A_closed(mpmath.mpf(k)) - A_direct(mpmath.mpf(k))) < mpmath.mpf(10) ** -20
                        for k in ("0.3", "0.9", "2.5", "17"))
        pts = [0, mpmath.mpf(1) / 2, 1, 2, mpmath.inf]
        i0 = mpmath.quad(A_direct, pts) / (4 * mpmath.pi**2)
        i0p = mpmath.quad(lambda k: mpmath.log(k) * A_direct(k), pts) / (4 * mpmath.pi**2)
    return i0, i0p, closed_ok


def dropped_terms():
    """D5's H_M2 algebra (B1, B2), with the terms it drops as scaleless collected: (word, coefficient, k2 power)."""
    KK = d5.K1s + d5.K2s
    R_ = lambda k: ("R", k)  # noqa: E731
    t1 = ["A", R_(d5.K1s), "S", R_(d5.K2s), "B"]
    t3 = ["A", R_(d5.K1s), "B", R_(KK), "S"]
    t5 = ["S", R_(KK), "A", R_(d5.K2s), "B"]
    t2 = ["B", R_(d5.K2s), "S", R_(d5.K1s), "A"]
    t4 = ["B", R_(d5.K2s), "A", R_(KK), "S"]
    t6 = ["S", R_(KK), "B", R_(d5.K1s), "A"]
    total = {}
    for tt in (t3, t5, t2, t4, t6, t1):
        for word, c in d5._expand_word(tt).items():
            total[word] = total.get(word, 0) + c
    dropped = {}
    for word, coeff in total.items():
        cw = d5._canon(word)
        if cw is None:
            continue
        pf = sp.apart(sp.together(coeff), d5.K2s)
        for term in sp.Add.make_args(pf):
            if term.has(d5.K1s + d5.K2s):
                continue
            dep = term.as_independent(d5.K2s)[1]
            n = 0 if dep == 1 else (1 if dep == d5.K2s else dep.exp)
            key = ("".join(cw), int(n))
            dropped[key] = sp.simplify(dropped.get(key, 0) + term.as_independent(d5.K2s)[0])
    return {k: v for k, v in dropped.items() if v != 0}


def main(outdir=HERE):
    chk = {}
    lnmu, lnq, lnK, lnLam, lna = sp.symbols("ln_mu lnq ln_K ln_Lambda ln_alpha")
    h2, chi0 = sp.symbols("h2 chi0")
    loc = {"ln_mu": lnmu, "lnq": lnq, "ln_K": lnK, "ln_Lambda": lnLam, "ln_alpha": lna, "h2": h2, "chi0": chi0}
    chi = load("d10_r2_chi_blocks.json")
    U = sp.sympify(chi["piq_U_required"], locals=loc)
    EM_pole = sp.sympify(chi["E_M_D7"]["pole"])
    EM_fin_D7 = sp.sympify(chi["E_M_D7"]["finite"], locals=loc)
    h1 = sp.sympify(load("d5_m1_exact.json")["h1_exact"])
    chk["0a_h1_from_D5_equals_step_5a_s"] = sp.simplify(h1 - sp.sympify(chi["H_M1"])) == 0
    S = sp.sympify(load("d10_r2_hydrogen.json")["soft_S"], locals=loc)
    S_const = sp.simplify(S - S.coeff(lnK) * lnK - S.coeff(lnmu) * lnmu)

    # ---- 1. H_M1's k3 integral with a cutoff
    lin, lnKc, rest = k3_cutoff()
    chk["1a_k3_cutoff_no_ln_K"] = lnKc == 0
    chk["1b_k3_cutoff_K0_term_equals_D5_limit"] = sp.simplify(
        sp.expand_log(rest - btil(k1, k2) / (2 * sp.pi**2), force=True)) == 0
    chk["1c_k3_cutoff_linear_term"] = sp.simplify(lin - 1 / (sp.pi**2 * (k1 + k2))) == 0
    _, lnKc_ctrl, _ = k3_cutoff(drop=2)
    chk["1d_control_bracket_term_dropped_has_ln_K"] = lnKc_ctrl != 0

    # ---- 2. H_M1's k integral at large k
    tails = hm1_large_k()
    chk["2a_no_k^-3_term_in_H_M1s_k_integrand"] = (abs(tails[1]) < abs(tails[0]) / 5
                                                  and abs(tails[2]) < abs(tails[1]) / 5 and abs(tails[2]) < 1e-3)
    HM1_R2 = h1

    # ---- 3./4. H_M2
    chk["3a_k2_cutoff_integral"] = k2_cutoff_ok()
    Is, I0, I0p, s = I_of_s()
    i0n, i0pn, closed_ok = I_numeric()
    chk["4a_angular_closed_form"] = closed_ok
    chk["4b_I1(0)_quadrature"] = abs(mpmath.mpf(sp.N(I0, 40)) - i0n) < mpmath.mpf(10) ** -18
    chk["4c_I1'(0)_quadrature"] = abs(mpmath.mpf(sp.N(I0p, 40)) - i0pn) < mpmath.mpf(10) ** -18
    # H_M2^cut / (pi alpha^3 q) = -2 (4 pi)^3 (1/3) (1/(2 pi^2)) [-ln K I1(0) + (ln q I1(0) + I1'(0))] / pi
    pref = -2 * (4 * sp.pi) ** 3 * sp.Rational(1, 3) / (2 * sp.pi**2) / sp.pi
    HM2 = sp.expand(pref * (-lnK * I0 + lnq * I0 + I0p))
    aK = sp.simplify(HM2.coeff(lnK))
    chk["5a_ln_K_coefficient_is_twice_D5s_pole"] = sp.simplify(aK - 2 * EM_pole) == 0
    chk["5b_ln_q_coefficient_is_minus_ln_K_s"] = sp.simplify(HM2.coeff(lnq) + aK) == 0
    cM2 = sp.simplify(HM2 - HM2.coeff(lnK) * lnK - HM2.coeff(lnq) * lnq)
    EM_cut = sp.expand(HM1_R2 + HM2)
    cM = sp.simplify(sp.expand_log(EM_cut - EM_cut.coeff(lnK) * lnK - EM_cut.coeff(lnq) * lnq, force=True))

    # ---- 6. beside U
    Rrest = sp.expand(U - EM_cut)
    chk["6a_rest_free_of_ln_q_ln_Lambda_ln_alpha_h2_chi0"] = not any(Rrest.has(x) for x in (lnq, lnLam, lna, h2, chi0))
    chk["6b_rest_is_a_function_of_K/mu"] = sp.simplify(Rrest.coeff(lnK) + Rrest.coeff(lnmu)) == 0
    a_soft = sp.simplify(-Rrest.coeff(lnK))
    c_s = sp.simplify(sp.expand_log(-(Rrest - Rrest.coeff(lnK) * lnK - Rrest.coeff(lnmu) * lnmu), force=True))
    delta = sp.simplify(sp.expand_log(c_s - 4 * S_const, force=True))
    chk["6c_rest_ln_coefficient_is_4_x_S_s"] = sp.simplify(a_soft - 4 * S.coeff(lnK)) == 0
    # negative controls
    ctrl_a = sp.expand(U - (HM1_R2 + pref * (-lnK * I0)))
    chk["6d_control_no_k1_ln_k1_leaves_ln_q"] = ctrl_a.has(lnq)
    ctrl_b = sp.expand(U - (HM1_R2 + aK * lnK + sp.Rational(-8, 3) * lnq + cM2))
    chk["6e_control_d_dimensional_ln_q_leaves_ln_q"] = ctrl_b.has(lnq)

    # ---- 7. dropped terms
    drop = dropped_terms()
    log_candidates = {k: v for k, v in drop.items() if k[1] == -2}

    fs = lambda e: str(sp.simplify(e))  # noqa: E731
    lines = [
        "W5 stage D10 part 5, step 5b part 1: E_M in d = 3 with a photon-momentum cutoff K (d10_r2_em_cutoff.py)",
        "Units: pi alpha^3 q for the pi q block; m = 1; ln_K = ln(K/m), ln_mu = ln(mu/m), lnq = ln q. Internal: no printed "
        "value is read.",
        "",
        "1. H_M1, k3 integral with |k3| < K: (1/(2 pi^2)) int_0^K k3 b dk3 =",
        f"   K x {fs(lin)} + ln K x {lnKc} + {fs(rest)} + O(1/K)",
        f"   K^0 term = D5's Btil/(2 pi^2): {chk['1b_k3_cutoff_K0_term_equals_D5_limit']}; no ln K: "
        f"{chk['1a_k3_cutoff_no_ln_K']}; control (one bracket term dropped): ln K coefficient {fs(lnKc_ctrl)}",
        "2. H_M1, k integral: k^3 (angle average + 1/k^2) at k = 100, 1000, 10000: "
        + ", ".join(f"{x:.3e}" for x in tails) + " (tends to 0: no k^-3 term, so the cutoff adds only a power of K)",
        f"   so H_M1 in R2 = h1 = {h1}, D5's d-dimensional value",
        "",
        "3. H_M2, k2 integral with |k2| < K: (1/(2 pi^2)) [K - k1 ln((K + k1)/k1)]; checked: "
        f"{chk['3a_k2_cutoff_integral']}",
        f"4. k1 integral at d = 3: I(s)/q^(1+s) = {fs(Is)}",
        f"   I1(0) = {I0}, I1'(0) = {I0p} = {sp.N(I0p, 25)}",
        f"   quadrature: I1(0) = {mpmath.nstr(i0n, 25)}, I1'(0) = {mpmath.nstr(i0pn, 25)}",
        f"5. H_M2 with the cutoff: {HM2}  (K-linear term dropped)",
        f"   E_M with the cutoff = H_M1 + H_M2 = {aK} ln(K/q) + c_M, c_M = {cM} = {sp.N(cM, 20)}",
        f"   D7's E_M (d dimensions), for comparison: {EM_pole}/eps + {EM_fin_D7}",
        "",
        f"6. U (step 5a) = {U}",
        f"   R = U - E_M^cut = {Rrest}",
        f"   = -[{a_soft} ln(K/mu) + c_s], c_s = {c_s} = {sp.N(c_s, 20)}",
        f"   no ln q, ln Lambda, ln alpha, h2, chi0: {chk['6a_rest_free_of_ln_q_ln_Lambda_ln_alpha_h2_chi0']}; "
        f"a function of K/mu: {chk['6b_rest_is_a_function_of_K/mu']}",
        f"   so the rest of R2's pi q block has the form of a soft region, 4 S + delta with S = {S}: delta = {delta} = "
        f"{sp.N(delta, 20)}",
        f"   controls: without H_M2's k1 ln k1 term R = {ctrl_a}; with the d-dimensional ln q coefficient R = {ctrl_b}",
        "",
        "7. D5's terms of H_M2 dropped as scaleless in d dimensions (word, power n of k2 in the coefficient, coefficient):",
    ]
    for (w, n), v in sorted(drop.items()):
        lines.append(f"   {w}  k2^{n}  {v}" + ("   <- with d^3k2/(2 k2): a logarithm at d = 3 if the word has a "
                                               "k2-independent part" if n == -2 else ""))
    lines += [
        "",
        "Checks: " + ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in chk.items()),
        f"All checks pass: {all(chk.values())}",
    ]
    out = {
        "stage": "D10 part 5, step 5b part 1 (E_M in d = 3 with a photon-momentum cutoff, beside step 5a's U)",
        "units": "pi alpha^3 q; m = 1; ln_K = ln(K/m), ln_mu = ln(mu/m)",
        "checks": {k: bool(v) for k, v in chk.items()}, "all_checks_pass": bool(all(chk.values())),
        "H_M1_k3_cutoff": {"K_linear": fs(lin), "ln_K": str(lnKc), "K0": fs(rest)},
        "H_M1_large_k_tails_k=1e2,1e3,1e4": tails,
        "H_M1_R2": str(HM1_R2),
        "I1_of_s": fs(Is), "I1_0": str(I0), "I1p_0": str(I0p),
        "I1_0_quadrature": mpmath.nstr(i0n, 30), "I1p_0_quadrature": mpmath.nstr(i0pn, 30),
        "H_M2_cutoff": str(HM2), "c_M2": str(cM2),
        "E_M_cutoff": {"ln(K/q)": str(aK), "c_M": str(cM), "c_M_numeric": str(sp.N(cM, 25))},
        "E_M_D7": {"pole": str(EM_pole), "finite": str(EM_fin_D7)},
        "U": str(U), "rest_R": str(Rrest),
        "rest_as_soft_region": {"ln(K/mu)": str(a_soft), "c_s": str(c_s), "c_s_numeric": str(sp.N(c_s, 25)),
                                "delta_beyond_4S": str(delta), "delta_numeric": str(sp.N(delta, 25))},
        "controls": {"without_k1_ln_k1": str(ctrl_a), "d_dimensional_ln_q": str(ctrl_b),
                     "k3_bracket_term_dropped_ln_K": fs(lnKc_ctrl)},
        "dropped_scaleless_terms_of_H_M2": [{"word": w, "k2_power": n, "coefficient": str(v)}
                                            for (w, n), v in sorted(drop.items())],
        "log_candidates_k2^-2": sorted(w for (w, n) in log_candidates),
        "not_done": ["the soft region E_M brings, with the massive photon's transverse, longitudinal and scalar modes, "
                     "to be set beside -R",
                     "which of the dropped terms survive in R2 and whether they belong to E_M or to E_L's tail",
                     "chi at photon mass from its own amplitude"],
        "inputs": ["d5_middle_energy.py (b, H_M1's integrand, H_M2's kernel, word algebra)", "d4_l2c.py (G)",
                   "d5_m1_exact.json (h1)", "d10_r2_chi_blocks.json (U, D7's E_M)", "d10_r2_hydrogen.json (S)"],
    }
    (outdir / "d10_r2_em_cutoff.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (outdir / "d10_r2_em_cutoff_output.txt").write_text(text + "\n")
    print(text)
    return 0 if all(chk.values()) else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
