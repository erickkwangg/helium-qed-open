#!/usr/bin/env python3
"""W5 stage D1 part 2, step 3d, part 1 (NOTES 49g item 2, 45b's optional third route): the two regions of step 3b's
amplitude, exact in eps, and R2's words in d = 3 - 2 eps dimensions beside its soft region.

    python helium/w5/d1_chi_mu_regions.py      # writes d1_chi_mu_regions.json and d1_chi_mu_regions_output.txt

Pushed before its output. No printed value is read. Inputs, all our own: step 3b's code (d1_chi_mu_hard.py, imported
unchanged and rerun here, for its 1/mu component exactly in eps), step 3b's committed mu^0 components
(d1_chi_mu_hard.json, mu0_components_structure), step 2b's chi exactly in eps (d1_chi_sym.json), step 3c's word rules
(d1_chi_mu_gate.py: words, classify, census) and its committed d = 3 values (d1_chi_mu_gate.json), and 37b's gap of
word A (d10_r2_l3_soft.json). Units: alpha/pi, m = 1; the Feynman-gauge photon of mass mu; (4 pi)^eps Gamma(1 + eps)
pulled out; Mm = mu^(-2 eps), Rh = Gamma(1/2 + eps)/Gamma(1 + eps) (step 3a's symbols); chi = the q1.q2 coefficient
(s12) of the symmetrized lam^2 kernel, as in step 3b.

Why (49d, 49g item 2). Step 3a's J_mu is the sum of two regions: hard (k ~ m), the components without Mm, and soft
(k ~ mu), the components with Mm. Step 3b carried them separately and stored the mu^0 ones exactly in eps. Step 3c
compared only the 1/mu term, at d = 3, with R2's words, and the mu^0 soft region was compared only as a total (run
40, through chi_R2). Here the soft region is set beside R2's words evaluated with the same regulator it has:
dimensional regularization in d = D - 1 = 3 - 2 eps space dimensions, with no cutoff K.

R2's words in d dimensions: step 3c's kernels (E_T, E_LS; its docstring), with
  - the measure: (4 pi alpha) Int d^dk/((2 pi)^d 2 omega) = (alpha/pi) n(eps) Int_0^oo k^(d-1) dk/omega, with
    (4 pi)^eps Gamma(1 + eps) pulled out: n(eps) = 4 pi^2 Omega_d/(2 (2 pi)^d (4 pi)^eps Gamma(1 + eps))
    = sqrt(pi)/(2 Gamma(3/2 - eps) Gamma(1 + eps)), Omega_d = 2 pi^(d/2)/Gamma(d/2); n(0) = 1;
  - the transverse polarization sum delta_ij - k_i k_j/k^2, averaged over directions for a word without P: (d - 1)/d
    in place of 2/3;
  - the angular average of the LS words' two P's: k_i k_j -> k^2 delta_ij/d in place of k^2/3;
  - the radial integrals Int_0^oo k^m/omega^s dk = mu^(m+1-s) Gamma((m+1)/2) Gamma((s-m-1)/2)/(2 Gamma(s/2)),
    continued in d (m = d - 1 + a for E_T, d - 3 + a for E_LS with its mu^2; a word with a powers of k and n
    letters then scales as mu^(a+1-n) Mm, as at d = 3);
  - the LS kernel (mu^2/k^2)<(Y + omega)^-1> unchanged: it rests on current conservation and the sign of g_00 only.
  The classes are step 3c's (two p's; n_X letters X; a power of mu), summed over its words through six letters with
  its coefficients (-1)^n (1/2)^(number of K2).

Checks (all must pass; the JSON records each):
  1. step 3b reproduced: the rerun's mu^0 components (hard and soft) equal the committed ones exactly, and every
     component is pole-free after the division (step 3b's check 3);
  2. the hard region at mu^0 equals step 2b's chi exactly in eps (sp.cancel of the difference): the photon mass
     enters only through the soft region at this order;
  3. the d-dimensional pieces: each radial formula used against mpmath quadrature at d = 2.6 (eps = 0.2, where every
     one converges; k = tan(theta), 120 digits), relative 1e-40; n(eps) against its definition at eps = 0.2 and
     0.37; every class value, rewritten as a rational function of eps (times sqrt(pi) and Rh where they occur),
     against its Gamma-function form at eps = 0.2 and 0.37;
  4. d -> 3: the classes at eps = 0 give step 3c's committed values (transverse -pi/6 and LS -pi/48 at mu^-1; the
     convergent LS parts 1/9 of the dipole unit and 1/6 of word A at mu^0);
  5. the 1/mu component exactly in eps: step 3b's (-1, 1, 1) component is a multiple of q1.q2 for every eps, and its
     coefficient equals the X^2 class at mu^-1 in d dimensions (transverse plus LS) as a function of eps: step 3c's
     comparison, now at every order in eps;
  6. the mu^0 soft region against the words: the soft component (Mm) and word A (the X^2 class at mu^0) in d
     dimensions are recorded exactly in eps, with their difference R; the dipole unit (the X^1 class at mu^0, per
     unit <v.Xv>, 37c's 2S) likewise; the check is that each is a rational function of eps (no Gamma left), and that
     the sum hard + soft through eps^0 is step 3b's committed chi_R2;
  7. word A's gap in d dimensions, A - (3/2)(dipole unit), is free of poles, and at eps^0 it equals 37b's committed
     gap (the gap is ultraviolet finite, so the two regulators must agree on it);
  8. negative controls, each must fail check 5: the polarization sum 2/3 kept in d dimensions; n(eps) = 1; the LS
     angular average 1/3 kept. (Each still passes at eps = 0, so check 5 is sharper than step 3c's.)

What is read off, not checked: R (check 6) and its ratio to the dipole unit. If R is not zero, word A alone is not
the soft region at mu^0, and R is what the other words must supply (41b: R2's other words, H_L's parts and the
relativistic corrections enter the (grad V)^2 block at mu^0). Which words, with which content, is the next part; it is
not derived here. The census of word classes at mu^0 (step 3c's census) is recorded with step 3c's lam count.

What it does not test: the words beyond word A at mu^0; the magnetic coupling and the charge density's corrections
(argued to scale as mu^+1 or higher, 49d); anything at d = 3 with the cutoff K beyond check 4 and 7.
"""

import json
import pathlib
import sys
import time

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d1_chi_mu_hard as mh  # noqa: E402  (step 3b: raw_pieces, assemble, structure; imports steps 1, 2, 2b, 3a)
import d1_chi_mu_gate as gate  # noqa: E402  (step 3c: words, classify, census)

eng, hard, me, sym = mh.eng, mh.hard, mh.me, mh.sym
eps = eng.eps
L = me.L
SYMS = hard.SYMS
s11, s22, s12, s13, s23 = SYMS
d = 3 - 2 * eps
RH = sp.gamma(sp.Rational(1, 2) + eps) / sp.gamma(1 + eps)
N_EPS = sp.sqrt(sp.pi) / (2 * sp.gamma(sp.Rational(3, 2) - eps) * sp.gamma(1 + eps))
EPS_TEST = (sp.Rational(1, 5), sp.Rational(37, 100))
_RADIAL_USED = set()
mp.mp.dps = 50


def n_definition(e):
    """n(eps) from its definition, numerically (mpmath), at a numeric eps."""
    e = mp.mpf(e)
    dd = 3 - 2 * e
    omega_d = 2 * mp.pi ** (dd / 2) / mp.gamma(dd / 2)
    return 4 * mp.pi**2 * omega_d / (2 * (2 * mp.pi) ** dd * (4 * mp.pi) ** e * mp.gamma(1 + e))


def radial_gamma(m_shift, s2):
    """Int_0^oo k^m/omega^s2 dk with m = 2 - 2 eps + m_shift (k^(d-1+m_shift)), divided by mu^(m+1-s2):
    Gamma((m+1)/2) Gamma((s2-m-1)/2)/(2 Gamma(s2/2)), as a SymPy expression in eps."""
    _RADIAL_USED.add((m_shift, s2))
    m = 2 - 2 * eps + m_shift
    return sp.gamma((m + 1) / 2) * sp.gamma((s2 - m - 1) / 2) / (2 * sp.gamma(sp.Rational(s2, 2)))


def class_value(kernel, nX, scaling, pol="d", ang="d", meas="n"):
    """The class (kernel, two p's, nX X's, mu^scaling) in d dimensions, per unit <p X^nX p>, divided by
    mu^scaling Mm (and by Rh for odd scaling): (Gamma form, rational form). pol, ang, meas select the controls."""
    pol_f = (d - 1) / d if pol == "d" else sp.Rational(2, 3)
    ang_f = 1 / d if ang == "d" else sp.Rational(1, 3)
    meas_f = N_EPS if meas == "n" else sp.Integer(1)
    total = sp.Integer(0)
    used = []
    for w in gate.words(6):
        ok, n_p, n_X, a, n = gate.classify(w, kernel)
        if not ok or n_p != 2 or n_X != nX or a + 1 - n != scaling:
            continue
        nK = w.count("K")
        coeff = (-1) ** n * sp.Rational(1, 2) ** nK
        if kernel == "T":
            total += -meas_f * pol_f * coeff * radial_gamma(a, n + 2)        # k^(d-1+a)/omega^(n+2)
        else:
            total += -meas_f * ang_f * coeff * radial_gamma(a - 2, n + 2)    # mu^2 k^(d-3+a)/omega^(n+2)
        used.append(w)
    basis = RH if scaling % 2 else sp.Integer(1)
    gform = total / basis
    rform = sp.cancel(sp.gammasimp(sp.expand_func(gform)))
    return gform, rform, used


def is_rational_in_eps(expr):
    """True if expr is a rational function of eps with constant (number) coefficients, sqrt(pi) allowed: no Gamma
    function and no symbol other than eps."""
    e = sp.cancel(expr)
    return not (e.free_symbols - {eps}) and not e.has(sp.gamma) and not e.has(sp.loggamma)


def num_equal(gform, rform):
    """The Gamma form and the rational form agree at the test points (relative 1e-30)."""
    ok = True
    for e in EPS_TEST:
        a = mp.mpf(sp.N(gform.subs(eps, e), 50))
        b = mp.mpf(sp.N(rform.subs(eps, e), 50))
        ok = ok and abs(a - b) <= mp.mpf(10) ** -30 * max(abs(a), mp.mpf(1))
    return bool(ok)


def quad_radial(m_shift, s2, e):
    """Quadrature of Int_0^oo k^(2 - 2 e + m_shift)/(k^2 + 1)^(s2/2) dk against radial_gamma at mu = 1. With
    k = tan(theta) the integrand is sin^m cos^(s2-2-m) on [0, pi/2]; [pi/4, pi/2] is taken with theta = pi/2 - phi,
    so both endpoint powers sit at 0. The slow ones (k^-1.4 at large k for d = 2.6) have phi^-0.6 there, and the
    nodes stop near 10^-dps, which leaves (10^-dps)^0.4 relative; so 120 digits (a scratch run at 50 digits, before
    the push, gave 2e-22 for those two)."""
    with mp.workdps(120):
        m = 2 - 2 * mp.mpf(e) + m_shift
        f1 = lambda th: mp.sin(th) ** m * mp.cos(th) ** (s2 - 2 - m)  # noqa: E731
        f2 = lambda ph: mp.cos(ph) ** m * mp.sin(ph) ** (s2 - 2 - m)  # noqa: E731
        num = mp.quad(f1, [0, mp.pi / 4]) + mp.quad(f2, [0, mp.pi / 4])
        ref = mp.mpf(sp.N(radial_gamma(m_shift, s2).subs(eps, e), 125))
        return float(abs(num - ref) / abs(ref))


def main():
    t0 = time.time()
    loc = {"epsilon": eps, "ln_mu": L, "pi": sp.pi}
    hb = json.loads((HERE / "d1_chi_mu_hard.json").read_text())
    sy = json.loads((HERE / "d1_chi_sym.json").read_text())
    gj = json.loads((HERE / "d1_chi_mu_gate.json").read_text())
    l3 = json.loads((HERE / "d10_r2_l3_soft.json").read_text())
    committed = {k: {s: sp.sympify(v, locals=loc) for s, v in hb["mu0_components_structure"][k]["coefficients"].items()}
                 for k in ("(0, 0, 0)", "(0, 1, 0)")}
    chi_2b = sp.sympify(sy["chi_exact_in_eps"], locals=loc)
    chi_R2_3b = sp.sympify(hb["chi_R2_mu0_through_eps0"], locals=loc)
    gap_37b = sp.Rational(l3["A_word_gap"])
    g_res = gj["results"]

    checks, res = {}, {}

    # step 3b rerun (its code unchanged), components kept exactly in eps
    raw = mh.raw_pieces(2)
    total, _, pole_free = mh.assemble(raw)
    Ksym = {k: sp.expand((v[2] + sym.relabel(v[2])) / 2) for k, v in total.items()}
    t_rerun = round(time.time() - t0, 1)
    comps = {}
    for k, v in Ksym.items():
        if sp.cancel(v) == 0:
            continue
        mult, c, co = mh.structure(v)
        comps[k] = {"multiple": bool(mult), "chi": sp.cancel(c), "co": co}
    res["components_found"] = sorted(str(k) for k in comps)
    same = True
    for key, kt in (("(0, 0, 0)", (0, 0, 0)), ("(0, 1, 0)", (0, 1, 0))):
        for s_ in SYMS:
            same = same and sp.cancel(sp.sympify(comps[kt]["co"][str(s_)]) - committed[key][str(s_)]) == 0
    checks["1_step_3b_reproduced_mu0_components_and_pole_free"] = bool(same and all(pole_free.values()))

    chi_hard = comps[(0, 0, 0)]["chi"]
    chi_soft = comps[(0, 1, 0)]["chi"]
    checks["2_hard_region_mu0_equals_step_2b_chi_exactly"] = bool(
        comps[(0, 0, 0)]["multiple"] and sp.cancel(chi_hard - chi_2b) == 0)
    res["chi_hard_mu0_exact"] = str(sp.factor(chi_hard))
    res["chi_soft_mu0_exact_per_Mm"] = str(sp.factor(chi_soft))

    # the classes in d dimensions
    cls = {}
    for name, kern, nX, sc in (("T_X2_mu-1", "T", 2, -1), ("LS_X2_mu-1", "LS", 2, -1),
                               ("T_X2_mu0", "T", 2, 0), ("LS_X2_mu0", "LS", 2, 0),
                               ("T_X1_mu0", "T", 1, 0), ("LS_X1_mu0", "LS", 1, 0)):
        g, r, used = class_value(kern, nX, sc)
        cls[name] = {"gamma": g, "rational": r, "words": used}
    ok3 = True
    rec3 = {}
    for name, v in cls.items():
        eq = num_equal(v["gamma"], v["rational"])
        rat = is_rational_in_eps(v["rational"])
        rec3[name] = {"rational_form": str(sp.factor(v["rational"])), "gamma_form_agrees": eq,
                      "rational_in_eps": rat, "words": v["words"]}
        ok3 = ok3 and eq and rat
    quad = {f"k^(d-1+{ms})/omega^{s2}": quad_radial(ms, s2, sp.Rational(1, 5)) for (ms, s2) in sorted(_RADIAL_USED)}
    nchk = {str(e): float(abs(n_definition(sp.N(e, 40)) - mp.mpf(sp.N(N_EPS.subs(eps, e), 45)))) for e in EPS_TEST}
    ok3 = ok3 and all(x < 1e-40 for x in quad.values()) and all(x < 1e-30 for x in nchk.values())
    res["classes_d_dimensions"] = rec3
    res["radial_quadrature_relative_differences_at_d_2.6"] = quad
    res["n_eps_against_definition_abs_differences"] = nchk
    checks["3_d_dimensional_pieces_against_quadrature_and_definitions"] = bool(ok3)

    # d -> 3 against step 3c's committed values
    sq = sp.sqrt(sp.pi)
    at0 = {name: sp.nsimplify(sp.simplify(sp.limit(v["rational"], eps, 0) * (sq if "mu-1" in name else 1)))
           for name, v in cls.items() if name in ("T_X2_mu-1", "LS_X2_mu-1", "LS_X2_mu0", "LS_X1_mu0")}
    tgt0 = {"T_X2_mu-1": sp.sympify(g_res["X2_mu^-1"]["transverse_times_mu"], locals={"pi": sp.pi}),
            "LS_X2_mu-1": sp.sympify(g_res["X2_mu^-1"]["LS_times_mu"], locals={"pi": sp.pi}),
            "LS_X2_mu0": sp.sympify(g_res["X2_mu0_word_A"]["LS"]),
            "LS_X1_mu0": sp.sympify(g_res["X1_mu0"]["LS"])}
    checks["4_d_to_3_gives_step_3c_committed_values"] = all(sp.simplify(at0[k] - tgt0[k]) == 0 for k in tgt0)
    res["d_to_3"] = {k: {"ours": str(at0[k]), "step_3c": str(tgt0[k])} for k in tgt0}

    # the 1/mu component exactly in eps
    neg = {str(k): v for k, v in comps.items() if k[0] < 0}
    words_m1 = sp.cancel(cls["T_X2_mu-1"]["rational"] + cls["LS_X2_mu-1"]["rational"])
    k_m1 = (-1, 1, 1)
    ok5 = (set(neg) == {str(k_m1)} and comps[k_m1]["multiple"]
           and sp.cancel(comps[k_m1]["chi"] - words_m1) == 0)
    checks["5_1/mu_component_equals_X2_words_in_d_dimensions_exactly"] = bool(ok5)
    res["mu-1"] = {"step_3b_component_(-1,1,1)_chi_per_Rh_Mm_over_mu": str(sp.factor(comps[k_m1]["chi"])),
                   "multiple_of_q1q2_exactly": comps[k_m1]["multiple"],
                   "words_transverse_plus_LS_per_Rh_Mm_over_mu": str(sp.factor(words_m1)),
                   "transverse": str(sp.factor(cls["T_X2_mu-1"]["rational"])),
                   "LS": str(sp.factor(cls["LS_X2_mu-1"]["rational"]))}

    # the mu^0 soft region against the words
    A_T, A_LS = cls["T_X2_mu0"]["rational"], cls["LS_X2_mu0"]["rational"]
    D_T, D_LS = cls["T_X1_mu0"]["rational"], cls["LS_X1_mu0"]["rational"]
    A = sp.cancel(A_T + A_LS)
    Dunit = sp.cancel(D_T + D_LS)
    R = sp.cancel(chi_soft - A)
    ratio = sp.cancel(R / Dunit) if Dunit != 0 else None
    summed = sp.expand(sp.series(chi_hard + chi_soft * sp.exp(-2 * eps * L), eps, 0, 1).removeO())
    checks["6_mu0_soft_and_words_rational_in_eps_and_sum_is_chi_R2"] = bool(
        all(is_rational_in_eps(x) for x in (chi_soft, A, Dunit, R)) and sp.expand(summed - chi_R2_3b) == 0)
    res["mu0"] = {
        "soft_component_chi_per_Mm": str(sp.factor(chi_soft)),
        "word_A_d_dim_per_Mm": {"transverse": str(sp.factor(A_T)), "LS": str(sp.factor(A_LS)), "sum": str(sp.factor(A))},
        "dipole_unit_d_dim_per_Mm": {"transverse": str(sp.factor(D_T)), "LS": str(sp.factor(D_LS)),
                                     "sum": str(sp.factor(Dunit))},
        "R_soft_minus_word_A_per_Mm": str(sp.factor(R)),
        "R_over_dipole_unit": str(sp.factor(ratio)) if ratio is not None else None,
        "R_laurent_times_Mm_through_eps0": str(sp.expand(sp.series(R * sp.exp(-2 * eps * L), eps, 0, 1).removeO())),
        "soft_laurent_times_Mm_through_eps0": str(sp.expand(sp.series(chi_soft * sp.exp(-2 * eps * L), eps, 0, 1)
                                                            .removeO())),
        "word_A_laurent_times_Mm_through_eps0": str(sp.expand(sp.series(A * sp.exp(-2 * eps * L), eps, 0, 1).removeO())),
        "hard_plus_soft_through_eps0": str(summed),
    }

    # word A's gap in d dimensions
    gapA = sp.cancel(A - sp.Rational(3, 2) * Dunit)
    gap_ser = sp.series(gapA, eps, 0, 1).removeO()
    checks["7_word_A_gap_pole_free_and_equal_to_37b_at_eps0"] = bool(
        sp.cancel(gap_ser.coeff(eps, -1)) == 0 and sp.cancel(sp.limit(gapA, eps, 0) - gap_37b) == 0)
    res["word_A_gap_d_dim_per_Mm"] = {"exact": str(sp.factor(gapA)), "37b_d3_cutoff": str(gap_37b)}

    # negative controls on check 5
    ctl = {}
    for label, kw in (("polarization_2/3_kept", {"pol": "3"}), ("n_eps_set_to_1", {"meas": "1"}),
                      ("LS_angular_1/3_kept", {"ang": "3"})):
        gT, rT, _ = class_value("T", 2, -1, **kw)
        gL, rL, _ = class_value("LS", 2, -1, **kw)
        rr = sp.cancel(sp.gammasimp(sp.expand_func(gT + gL)))
        diff = sp.cancel(sp.gammasimp(comps[k_m1]["chi"] - rr))
        at_eps0 = sp.N((comps[k_m1]["chi"] - rr).subs(eps, sp.Rational(1, 10 ** 12)), 30)
        ctl[label] = {"matches_step_3b_exactly": bool(diff == 0), "difference": str(sp.factor(diff)),
                      "difference_at_eps_1e-12": float(at_eps0)}
    checks["8_negative_controls_fail_check_5"] = not any(v["matches_step_3b_exactly"] for v in ctl.values())
    res["negative_controls"] = ctl

    res["census_mu0"] = gate.census(0)
    res["census_mu-1"] = gate.census(-1)

    checks = {k: bool(v) for k, v in checks.items()}
    out = {
        "stage": "W5 D1 part 2, step 3d part 1 (NOTES 49g item 2, 45b's optional third route): the regions of step "
                 "3b's amplitude exactly in eps, and R2's words in d = 3 - 2 eps dimensions beside its soft region",
        "units": "alpha/pi; m = 1; Feynman-gauge photon of mass mu; (4 pi)^eps Gamma(1 + eps) pulled out; Mm = "
                 "mu^(-2 eps); Rh = Gamma(1/2 + eps)/Gamma(1 + eps); chi = the q1.q2 coefficient (s12) of the "
                 "symmetrized lam^2 kernel; words per unit <p X^n p>",
        "inputs": ["helium/w5/d1_chi_mu_hard.py (imported unchanged, rerun)",
                   "helium/w5/d1_chi_mu_hard.json (mu0_components_structure, chi_R2_mu0_through_eps0)",
                   "helium/w5/d1_chi_sym.json (chi_exact_in_eps)",
                   "helium/w5/d1_chi_mu_gate.py (words, classify, census) and .json (results)",
                   "helium/w5/d10_r2_l3_soft.json (A_word_gap)"],
        "checks": checks,
        "all_checks_pass": bool(all(checks.values())),
        "results": res,
        "seconds_step_3b_rerun": t_rerun,
        "seconds": round(time.time() - t0, 1),
    }
    m0 = res["mu0"]
    lines = [
        "W5 D1 part 2, step 3d part 1: the regions of step 3b's amplitude, and R2's words in d = 3 - 2 eps",
        "Units: " + out["units"],
        "",
        f"  hard region (k ~ m), mu^0, chi exact in eps: {res['chi_hard_mu0_exact']}  (step 2b: {sp.factor(chi_2b)})",
        f"  soft region (k ~ mu), mu^0, chi per Mm:      {res['chi_soft_mu0_exact_per_Mm']}",
        f"  soft region, 1/mu, chi per Rh Mm/mu:          {res['mu-1']['step_3b_component_(-1,1,1)_chi_per_Rh_Mm_over_mu']}",
        f"  X^2 words at mu^-1, d dims (T + LS):          {res['mu-1']['words_transverse_plus_LS_per_Rh_Mm_over_mu']}"
        f"  (T {res['mu-1']['transverse']}, LS {res['mu-1']['LS']})",
        f"  word A at mu^0, d dims, per Mm:               {m0['word_A_d_dim_per_Mm']}",
        f"  dipole unit (X^1, per <v.Xv>), d dims, per Mm: {m0['dipole_unit_d_dim_per_Mm']}",
        f"  R = soft - word A, per Mm:                    {m0['R_soft_minus_word_A_per_Mm']}"
        f"   (R / dipole unit = {m0['R_over_dipole_unit']})",
        f"  through eps^0 with Mm = exp(-2 eps ln_mu): soft {m0['soft_laurent_times_Mm_through_eps0']}; "
        f"word A {m0['word_A_laurent_times_Mm_through_eps0']}; R {m0['R_laurent_times_Mm_through_eps0']}",
        f"  hard + soft through eps^0: {m0['hard_plus_soft_through_eps0']}  (step 3b's chi_R2: {chi_R2_3b})",
        f"  word A's gap in d dims, A - (3/2) dipole unit, per Mm: {res['word_A_gap_d_dim_per_Mm']['exact']}"
        f"  (37b at d = 3 with the cutoff: {gap_37b})",
        f"  d -> 3 against step 3c: {json.dumps(res['d_to_3'])}",
        f"  radial integrals against quadrature at d = 2.6: {json.dumps(quad)}",
        f"  n(eps) against its definition: {json.dumps(nchk)}",
        f"  negative controls (check 5): {json.dumps(ctl)}",
        f"  components found in step 3b's rerun: {res['components_found']}",
        "",
    ]
    for k, v in checks.items():
        lines.append(f"  check {k}: {'pass' if v else 'FAIL'}")
    lines.append(f"All checks pass: {out['all_checks_pass']}")
    lines.append(f"({out['seconds']} s; step 3b's rerun {t_rerun} s)")
    (HERE / "d1_chi_mu_regions.json").write_text(json.dumps(out, indent=1, sort_keys=True, default=str) + "\n")
    (HERE / "d1_chi_mu_regions_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
