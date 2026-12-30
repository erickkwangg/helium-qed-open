#!/usr/bin/env python3
"""W5 stage D10 part 5, step 5b part 2a': the terms of H_M2 that D5 dropped as scaleless, in R2 (NOTES 42b item 7,
42h). Internal: no printed value is read.

    python helium/w5/d10_r2_em_dropped.py   # writes d10_r2_em_dropped.json and _output.txt (seconds)

Step 5b part 1 listed D5's dropped terms of H_M2: pure powers of k2 in d = 3 with a cutoff, except the word A S X B
with coefficient -4/(k1 k2^2), which gives a logarithm. NOTES 42b read it as H_L2's current correction, already in
E_L's tail. This script derives what it is in R2 instead of reading it.

Rule, fixed before the output existed:
  1. Origin: D5's word algebra (d5._expand_word, d5._canon) on the two orderings with the seagull in the middle alone,
     and on the four others alone; the k2^-2 term must come from the first two only.
  2. Its operator at k2^0 (the word's k2-independent part; its k2^1 part is odd and its k2^2 part gives a power of K):
     (a) <A S X B> = <A S [X, B]> (D5's rule <... X> = 0), [X, B] at k2 = 0 is [H0, p2^m] = i d2^m V (pointwise on a
     test function); (b) for real psi, psi d(g psi) = (1/2) psi^2 dg + d((1/2) g psi^2) (pointwise identity), so
     Re<i p1^n g> = (1/2)<d1^n g>; (c) with g = e^{i k1.r} d2^m V, d1^n g = i k1^n g + e^{i k1.r} d1^n d2^m V, and
     delta_perp^{nm}(k1) k1^n = 0 (explicit vectors). So the dropped term's operator is (1/2) x the kept term's,
     (d1 d2 V) e^{i k1.r} (D5's B3).
  3. Per unit of that operator, with the radiative photon's measure 1/(2 omega) (omega = sqrt(k2^2 + mu^2) or k2):
     kept -2/(k1^2 (k1 + omega)), dropped (-4/k1)(1/2)/omega^2. Checked: (a) massless with the cutoff, the two ln K
     coefficients cancel, so D5's six orderings together are free of ln K at d = 3; (b) with the massive photon, the
     dropped term equals minus the k1-linear term of the kept term's soft expansion: it is -T_M (step 5b part 2a).
  4. E_M from all six orderings, transverse modes, photon mass mu << q (the kept part is infrared-finite, so its
     massless cutoff value holds; the dropped part needs mu): H_M1 + H_M2(six) in pi alpha^3 q, from step 5b part 1's
     I1(0), I1'(0) and h1. Checked: no ln K; beside U (step 5a) it differs by a constant, which must then come from the
     longitudinal and scalar modes; reported beside step 5b part 2a's L_M.
  Negative control: the dropped term without the 1/2 of item 2(b) leaves ln K in item 3(a).
Not covered: the longitudinal and scalar modes; the other dropped terms beyond their power counting (k2^-1 with the
measure 1/(2 omega): a power of K and O(mu)).
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d5_middle_energy as d5  # noqa: E402


def load(name):
    return json.loads((HERE / name).read_text())


def dropped_by_power(orderings):
    total = {}
    for tt in orderings:
        for word, c in d5._expand_word(tt).items():
            total[word] = total.get(word, 0) + c
    out = {}
    for word, coeff in total.items():
        cw = d5._canon(word)
        if cw is None:
            continue
        pf = sp.apart(sp.together(coeff), d5.K2s)
        for term in sp.Add.make_args(pf):
            if term.has(d5.K1s + d5.K2s):
                continue
            dep = term.as_independent(d5.K2s)[1]
            n = 0 if dep == 1 else (1 if dep == d5.K2s else int(dep.exp))
            key = ("".join(cw), n)
            out[key] = sp.simplify(out.get(key, 0) + term.as_independent(d5.K2s)[0])
    return {k: v for k, v in out.items() if v != 0}


def main(outdir=HERE):
    chk = {}
    KK = d5.K1s + d5.K2s
    R_ = lambda k: ("R", k)  # noqa: E731
    middle = [["A", R_(d5.K1s), "S", R_(d5.K2s), "B"], ["B", R_(d5.K2s), "S", R_(d5.K1s), "A"]]
    mixed = [["A", R_(d5.K1s), "B", R_(KK), "S"], ["S", R_(KK), "A", R_(d5.K2s), "B"],
             ["B", R_(d5.K2s), "A", R_(KK), "S"], ["S", R_(KK), "B", R_(d5.K1s), "A"]]
    dm = dropped_by_power(middle)
    dx = dropped_by_power(mixed)
    dall = dropped_by_power(middle + mixed)
    log_terms = {k: v for k, v in dall.items() if k[1] == -2}
    chk["1a_one_log_term_ASXB_-4/k1"] = (set(log_terms) == {("ASXB", -2)}
                                         and sp.simplify(log_terms[("ASXB", -2)] + 4 / d5.K1s) == 0)
    chk["1b_it_comes_from_the_seagull_in_the_middle_orderings_only"] = (("ASXB", -2) in dm and ("ASXB", -2) not in dx
                                                                         and sp.simplify(dm[("ASXB", -2)]
                                                                                         + 4 / d5.K1s) == 0)
    chk["1c_other_dropped_terms_are_k2^-1_or_k2^0"] = all(k[1] in (-1, 0) for k in dall if k[1] != -2)

    # 2. the operator
    x, y = sp.symbols("x y", real=True)
    f = sp.Function("f")(x, y)
    V = sp.Function("V")(x, y)
    p2 = lambda u: -sp.I * sp.diff(u, y)  # noqa: E731   (y: a coordinate of electron 2)
    H0V = lambda u: V * u  # noqa: E731      the kinetic term commutes with p2
    comm = sp.simplify(H0V(p2(f)) - p2(H0V(f)))
    chk["2a_[H0,p2]_is_i_d2V"] = sp.simplify(comm - sp.I * sp.diff(V, y) * f) == 0
    psi = sp.Function("psi", real=True)(x)
    g = sp.Function("g")(x)
    ident = sp.expand(psi * sp.diff(g * psi, x) - (sp.Rational(1, 2) * psi**2 * sp.diff(g, x)
                                                   + sp.diff(g * psi**2 / 2, x)))
    chk["2b_psi_d(g_psi)_is_half_psi^2_dg_plus_a_derivative"] = sp.simplify(ident) == 0
    k = sp.Matrix(sp.symbols("ka kb kc", real=True))
    kk = (k.T * k)[0]
    perp = sp.eye(3) - k * k.T / kk
    chk["2c_delta_perp_k_is_0"] = sp.simplify(perp * k) == sp.zeros(3, 1)

    # 3. per unit of the kept operator, the k2 structure (measure 1/(2 omega) included)
    k1, k2, K, mu = sp.symbols("k1 k2 K mu", positive=True)
    w = sp.sqrt(k2**2 + mu**2)
    kept = lambda om: -2 / (k1**2 * (k1 + om)) / (2 * om)  # noqa: E731
    half = sp.Rational(1, 2)
    drop = lambda om, h=half: (-4 / k1) * h / om**2 / (2 * om)  # noqa: E731
    # (a) massless, cutoff: ln K coefficients of int_0^K k2^2 dk2 (...)
    lnK = sp.Symbol("lnK")
    kept_int = sp.integrate(sp.apart(k2**2 * kept(k2), k2), (k2, 0, K))
    dF = sp.diff(kept_int, K)
    kept_lnK = sp.simplify(sp.limit(K * (dF - sp.limit(dF, K, sp.oo)), K, sp.oo))   # ln K coefficient at large K
    drop_lnK = sp.simplify(k2**2 * drop(k2) * k2)                    # k2^2 x (c/k2^3) x k2 = c: the ln K coefficient
    chk["3a_ln_K_cancels_between_kept_and_dropped"] = sp.simplify(kept_lnK + drop_lnK) == 0
    ctrl = sp.simplify(kept_lnK + sp.simplify(k2**2 * drop(k2, 1) * k2))
    chk["3c_control_without_the_1/2_leaves_ln_K"] = ctrl != 0
    # (b) massive: dropped = minus the k1-linear term of kept's soft expansion
    xx = sp.Symbol("xx", positive=True)
    kept_soft = sp.series(kept(w).subs(k1, xx) * xx**2, xx, 0, 3).removeO()   # x k1^2 to read the 1/k1 term
    lin = sp.simplify(kept_soft.coeff(xx, 1))                                    # coefficient of k1^1 in k1^2 kept
    drop_times_k1sq = sp.simplify(drop(w) * k1**2)                               # = c k1
    chk["3b_dropped_is_minus_the_kept_soft_k1_term"] = sp.simplify(lin * k1 + drop_times_k1sq) == 0

    # 4. E_M from all six orderings, transverse, mu << q
    em = load("d10_r2_em_cutoff.json")
    I0, I0p = sp.Rational(em["I1_0"]), sp.sympify(em["I1p_0"])
    h1 = sp.sympify(em["H_M1_R2"])
    lnmu, lnq, lnK_s = sp.symbols("ln_mu lnq ln_K")
    # the kept k2 integral (1/(2 pi^2)) k1 [-ln K + ln k1] maps to pref x [(-ln K + ln q) I0 + I0p] (step 5b part 1);
    # the dropped one is (1/(2 pi^2)) k1 [ln(2K/mu) - 1] per unit, by item 3(b)'s integral int k^2/omega^3
    rad = sp.limit(sp.integrate(k2**2 / w**3, (k2, 0, K)).rewrite(sp.log) - sp.log(K / mu), K, sp.oo)
    chk["4a_int_k^2/omega^3_is_ln(2K/mu)-1"] = sp.simplify(rad - (sp.log(2) - 1)) == 0
    pref = -2 * (4 * sp.pi) ** 3 * sp.Rational(1, 3) / (2 * sp.pi**2) / sp.pi
    HM2_six = sp.expand(pref * ((-lnK_s + lnq) * I0 + I0p) + pref * (lnK_s - lnmu + sp.log(2) - 1) * I0)
    EM_six = sp.expand(h1 + HM2_six)
    chk["4b_no_ln_K"] = not EM_six.has(lnK_s)
    U = sp.sympify(em["U"], locals={"ln_mu": lnmu, "lnq": lnq})
    gap = sp.simplify(sp.expand(U - EM_six))
    chk["4c_U_minus_E_M_six_is_a_constant"] = not any(gap.has(s) for s in (lnmu, lnq, lnK_s))
    tr = load("d10_r2_em_soft_transverse.json")
    L_M = sp.Rational(tr["L_M_longitudinal_and_scalar_required"])
    chk["4d_gap_is_minus_L_M"] = sp.simplify(gap + L_M) == 0

    lines = [
        "W5 stage D10 part 5, step 5b part 2a': D5's dropped terms of H_M2 in R2 (d10_r2_em_dropped.py)",
        "Units: pi alpha^3 q; m = 1. Internal: no printed value is read.",
        "",
        "1. Dropped terms (word, k2 power, coefficient), all six orderings: "
        + "; ".join(f"{a} k2^{n} {v}" for (a, n), v in sorted(dall.items())),
        "   seagull in the middle only: " + "; ".join(f"{a} k2^{n} {v}" for (a, n), v in sorted(dm.items())),
        "   the four mixed orderings only: " + "; ".join(f"{a} k2^{n} {v}" for (a, n), v in sorted(dx.items())),
        "2. <A S X B> at k2^0 = <A S [X, B]>, [H0, p2] = i d2 V; for real psi Re<i p1 g> = (1/2)<d1 g>; delta_perp k1 = 0:",
        "   so its operator is (1/2) (d1 d2 V) e^{i k1.r}, half the kept term's (D5's B3)",
        f"3. per unit of that operator: kept -2/(k1^2 (k1 + omega)) /(2 omega), dropped (-4/k1)(1/2)/omega^2 /(2 omega)",
        f"   (a) massless with the cutoff: ln K coefficients kept {kept_lnK}, dropped {drop_lnK}: they cancel; "
        f"control without the 1/2: {ctrl}",
        f"   (b) massive: kept's soft k1-linear term {sp.simplify(lin * k1)}, dropped {drop_times_k1sq} (both x 1/k1^2): "
        "the dropped term is -T_M",
        f"4. E_M from all six orderings, transverse modes, mu << q: H_M2 = {HM2_six}; E_M = {EM_six}",
        f"   U (step 5a) = {U}; U - E_M(six) = {gap} = -L_M (step 5b part 2a: L_M = {L_M})",
        "   So the two ways of booking the dropped term agree: with it in E_M at photon mass, the longitudinal and scalar",
        "   modes must add -2/9 to E_M; with it left to E_L and the soft region 4 S subtracted, they must add +2/9 to the",
        "   soft region. Either way the target is the same 2/9.",
        "",
        "Checks: " + ", ".join(f"{a}: {'pass' if v else 'FAIL'}" for a, v in chk.items()),
        f"All checks pass: {all(chk.values())}",
    ]
    out = {
        "stage": "D10 part 5, step 5b part 2a' (D5's dropped terms of H_M2 in R2)",
        "units": "pi alpha^3 q; m = 1; ln_mu = ln(mu/m)",
        "checks": {a: bool(v) for a, v in chk.items()}, "all_checks_pass": bool(all(chk.values())),
        "dropped_all": [{"word": a, "k2_power": n, "coefficient": str(v)} for (a, n), v in sorted(dall.items())],
        "dropped_seagull_in_the_middle": [{"word": a, "k2_power": n, "coefficient": str(v)}
                                          for (a, n), v in sorted(dm.items())],
        "dropped_mixed": [{"word": a, "k2_power": n, "coefficient": str(v)} for (a, n), v in sorted(dx.items())],
        "operator_ratio_dropped_to_kept": "1/2",
        "lnK_kept": str(kept_lnK), "lnK_dropped": str(drop_lnK),
        "H_M2_six_orderings_transverse": str(HM2_six), "E_M_six_orderings_transverse": str(EM_six),
        "U_minus_E_M_six": str(gap), "L_M": str(L_M),
        "not_done": ["the longitudinal and scalar modes (-2/9 in E_M at photon mass, or +2/9 in the soft region)"],
        "inputs": ["d5_middle_energy.py (word algebra)", "d10_r2_em_cutoff.json (I1(0), I1'(0), h1, U)",
                   "d10_r2_em_soft_transverse.json (L_M)"],
    }
    (outdir / "d10_r2_em_dropped.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (outdir / "d10_r2_em_dropped_output.txt").write_text(text + "\n")
    print(text)
    return 0 if all(chk.values()) else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
