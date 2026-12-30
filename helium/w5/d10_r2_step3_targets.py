#!/usr/bin/env python3
"""W5 stage D10 part 5: targets for step 3 (the q^2 and P1.P2 blocks in the second regularization R2), from
committed JSON and step 1's vertex code. Not step 3 itself: no soft region is derived here. Internal: no printed value
is read.

    python helium/w5/d10_r2_step3_targets.py   # writes d10_r2_step3_targets.json and _output.txt (about 90 s)

What is checked exactly (SymPy):
  1. H_9's P1.P2 and q^2 rows (d6_e9_e11.json, H9_exact) are 4 times D6's kernel coefficients (ee_kernel_over_e2)
     with D1's exact F's, d = 3 - 2 eps: no 1/d in either row (unlike the sigma1.sigma2 q^2 row, 2/d). The q^2 row's
     F1pp is found to be twice D1's Q^2 coefficient of F1 (the second derivative); the factor is searched, not assumed.
  2. D7's E_L source of each block (d10_pole_map.json) is the sum of three parts of D4 (d4_l3.json): H_L1, H_L2 and
     E_L3 (E_L3: the k^2 terms of the photon exponentials, whose coefficients carry d through the transverse angular
     tensor). With D4's rule c(eps) I_eps = c0 (5/18 + lnLambda_eps/6) + c1/6, each part's O(eps) term is
     c1/6 = finite - (5/3) x (lnLambda_eps coefficient).
  3. For the P1.P2 block, with H_9 in R2 = 4 x 2 F1'(mu) (D6's kernel, d-independent, at step 1's F1'(mu)), the d = 3
     tail c0 T and the pole-free group unchanged, the soft region below K that makes R2's block equal D7's is
     c0 S + delta; delta is computed, and checked to be free of ln mu, ln K and ln Lambda and equal to minus the sum
     of the parts' O(eps) terms.
  4. The same for the q^2 block, with H_9 in R2 = 4 (F1'/2 + F1'' + F2'/2)(mu). F1''(mu) = 2 x the Q^2 coefficient of
     F1 at photon mass, from step 1's vertex code run through Q^2 (its module constant ORDER set to 2 for this call,
     then restored; the file is not changed). Checked on the way: its Q^1 coefficients equal step 1's committed ones,
     the 1/Q terms vanish, and the ln mu coefficient of each F1 coefficient is twice D1's eps pole (the rule that holds
     at Q^1).
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def load(name):
    return json.loads((HERE / name).read_text())


def main(outdir=HERE):
    eps = sp.Symbol("epsilon")
    d = 3 - 2 * eps
    chk = {}
    d1 = load("d1_form_factors.json")["exact_in_eps"]
    F1p = sp.sympify(d1["F1"]["Q^1"], locals={"epsilon": eps})
    F1q2 = sp.sympify(d1["F1"]["Q^2"], locals={"epsilon": eps})
    F2p = sp.sympify(d1["F2"]["Q^1"], locals={"epsilon": eps})
    d6 = load("d6_e9_e11.json")
    f1p, f1pp, f2p = sp.symbols("F1p F1pp F2p")
    loc = {"F1p": f1p, "F1pp": f1pp, "F2p": f2p}
    ker = {k: sp.sympify(d6["ee_kernel_over_e2"][k], locals=loc) for k in ("P1.P2", "q^2")}
    H9 = {k: sp.sympify(d6["H9_exact"][k], locals={"epsilon": eps}) for k in ("P1.P2", "q^2")}
    chk["1a_H9_P1P2_is_4_kernel"] = sp.simplify(4 * ker["P1.P2"].subs({f1p: F1p}) - H9["P1.P2"]) == 0
    factors = [n for n in (1, 2) if sp.simplify(4 * ker["q^2"].subs({f1p: F1p, f1pp: n * F1q2, f2p: F2p})
                                                - H9["q^2"]) == 0]
    chk["1b_H9_q2_is_4_kernel_with_F1pp_twice_the_Q2_coefficient"] = factors == [2]
    chk["1c_D6_same_coefficients_in_d_3_4_5"] = bool(d6["checks"]["same_coefficients_in_d_3_4_5"])
    # 2. E_L's parts
    l3 = load("d4_l3.json")
    parts = {"H_L1": l3["H_L1_in_basis"]["ee"], "H_L2": l3["H_L2_in_basis"]["ee"], "E_L3": l3["E_L3"]["ee"]}
    pm = load("d10_pole_map.json")["blocks"]
    L, lnl = sp.symbols("L lnlambda")
    rows, art = {}, {}
    for blk in ("P1.P2", "q^2", "s1s2 q^2"):
        fin = {p: sp.Rational(parts[p][blk]["finite"]) for p in parts}
        lam = {p: sp.Rational(parts[p][blk]["lnLambda_eps"]) for p in parts}
        art[blk] = {p: fin[p] - sp.Rational(5, 3) * lam[p] for p in parts}
        tot_f, tot_l = sum(fin.values()), sum(lam.values())
        hl = l3["H_L"]["ee"][blk]
        el = [s for s in pm["B: " + blk]["sources"] if s["source"] == "E_L"][0]
        el_fin = sp.sympify(el["finite"], locals={"L": L, "lnlambda": lnl})
        chk[f"2_{blk}_parts_sum_to_H_L_and_to_D7s_E_L"] = (
            tot_f == sp.Rational(hl["finite"]) and tot_l == sp.Rational(hl["lnLambda_eps"])
            and sp.Rational(el["pole"]) == tot_l and sp.expand(el_fin - (tot_f + tot_l * (L - 2 * lnl))) == 0)
        rows[blk] = {p: {"finite": str(fin[p]), "lnLambda_eps": str(lam[p]), "c0": str(6 * lam[p]),
                         "O(eps)_term_c1/6": str(art[blk][p])} for p in parts}
    chk["2d_only_E_L3_has_an_O(eps)_term_in_P1.P2_and_q^2"] = all(
        art[b]["H_L1"] == 0 and art[b]["H_L2"] == 0 and art[b]["E_L3"] != 0 for b in ("P1.P2", "q^2"))
    chk["2e_s1s2_q^2_O(eps)_term_is_SE16s_from_H_L1"] = (art["s1s2 q^2"]["H_L1"] == sp.Rational(2, 27)
                                                       and art["s1s2 q^2"]["E_L3"] == 0)
    # 3. the P1.P2 target in R2
    s1 = load("d10_r2_hydrogen.json")
    lnmu, lnK, lnLam = sp.symbols("ln_mu ln_K ln_Lambda")
    loc1 = {"ln_mu": lnmu, "ln_K": lnK, "ln_Lambda": lnLam}
    S = sp.sympify(s1["soft_S"], locals=loc1)
    T = sp.sympify(s1["tail_T"], locals=loc1)
    F1p_mu = sp.sympify(s1["F1p_mu"], locals=loc1)
    src = pm["B: P1.P2"]["sources"]
    group = sp.sympify([s for s in src if s["source"].startswith("H_1")][0]["finite"])
    tot = sp.expand(sum(sp.sympify(s["finite"], locals={"L": L, "lnlambda": lnl}) for s in src))
    lna = sp.Symbol("ln_alpha")
    target = sp.expand(tot.subs({L: -4 * lna - 2 * sp.log(2), lnl: lnLam - 2 * lna}))
    chk["3a_target_has_no_ln_alpha"] = not target.has(lna)
    c0 = 6 * sum(sp.Rational(parts[p]["P1.P2"]["lnLambda_eps"]) for p in parts)
    H9_mu = sp.expand(4 * ker["P1.P2"].subs({f1p: F1p_mu}))
    S_required = sp.expand(H9_mu + c0 * T + group - target)
    delta = sp.expand(S_required - c0 * S)
    chk["3b_delta_free_of_logs"] = not any(delta.has(x) for x in (lnmu, lnK, lnLam)) and not delta.has(sp.log(2))
    chk["3c_delta_is_minus_the_O(eps)_terms"] = sp.simplify(delta + sum(art["P1.P2"].values())) == 0
    # 4. the q^2 block: the vertex through Q^2 at photon mass
    import d10_r2_hydrogen as r2
    saved = r2.ORDER
    r2.ORDER = 2
    try:
        F1mu, F2mu, poles, _, _ = r2.vertex_at_photon_mass()
    finally:
        r2.ORDER = saved
    F1mu = {n: sp.expand(v.subs(r2.lnmu, lnmu)) for n, v in F1mu.items()}
    F2mu = {n: sp.expand(v.subs(r2.lnmu, lnmu)) for n, v in F2mu.items()}
    F2p_mu = sp.sympify(load("d10_r2_ee_preview.json")["F2p_mu"])   # step 1's vertex code, stored by the preview
    chk["4a_vertex_Q1_equals_step_1s"] = sp.expand(F1mu[1] - F1p_mu) == 0 and sp.expand(F2mu[1] - F2p_mu) == 0
    chk["4b_no_1/Q_terms"] = all(sp.simplify(x) == 0 for x in poles)
    pole_eps = {1: sp.limit(eps * F1p, eps, 0), 2: sp.limit(eps * F1q2, eps, 0)}
    chk["4c_ln_mu_is_twice_the_eps_pole"] = all(F1mu[n].coeff(lnmu) == 2 * pole_eps[n] for n in (1, 2))
    F1pp_mu = 2 * F1mu[2]
    H9q_mu = sp.expand(4 * ker["q^2"].subs({f1p: F1mu[1], f1pp: F1pp_mu, f2p: F2mu[1]}))
    srcq = pm["B: q^2"]["sources"]
    groupq = sp.sympify([s for s in srcq if s["source"].startswith("H_1")][0]["finite"])
    totq = sp.expand(sum(sp.sympify(s["finite"], locals={"L": L, "lnlambda": lnl}) for s in srcq))
    targetq = sp.expand(totq.subs({L: -4 * lna - 2 * sp.log(2), lnl: lnLam - 2 * lna}))
    c0q = 6 * sum(sp.Rational(parts[p]["q^2"]["lnLambda_eps"]) for p in parts)
    Sq_required = sp.expand(H9q_mu + c0q * T + groupq - targetq)
    deltaq = sp.expand(Sq_required - c0q * S)
    chk["4d_q2_target_has_no_ln_alpha"] = not targetq.has(lna)
    chk["4e_q2_delta_free_of_logs"] = (not any(deltaq.has(x) for x in (lnmu, lnK, lnLam))
                                       and not deltaq.has(sp.log(2)))
    chk["4f_q2_delta_is_minus_the_O(eps)_terms"] = sp.simplify(deltaq + sum(art["q^2"].values())) == 0
    lines = ["W5 stage D10 part 5: targets for step 3, the q^2 and P1.P2 blocks (d10_r2_step3_targets.py)",
             "Units as in D7 (alpha^2 times the block's kernel). Internal. No soft region is derived here.", "",
             "1. H_9 rows = 4 x D6's kernel, no 1/d: P1.P2 = 8 F1'; q^2 = 4 (F1'/2 + F1'' + F2'/2), F1'' = 2 x (Q^2 "
             f"coefficient): {chk['1a_H9_P1P2_is_4_kernel']}, {chk['1b_H9_q2_is_4_kernel_with_F1pp_twice_the_Q2_coefficient']}",
             "2. E_L's parts (finite, lnLambda_eps coefficient, O(eps) term c1/6):"]
    for blk in rows:
        lines.append(f"   {blk}: " + "; ".join(f"{p} ({v['finite']}, {v['lnLambda_eps']}, {v['O(eps)_term_c1/6']})"
                                               for p, v in rows[blk].items()))
    lines += ["",
              f"3. P1.P2 in R2: H_9 = {H9_mu}; tail c0 T = {sp.expand(c0 * T)} (c0 = {c0}); group {group}",
              f"   D7's block at Lambda = alpha^2 lambda: {target}",
              f"   soft region required below K: {S_required} = c0 S + delta, delta = {delta}",
              "   so the soft regions of H_L1, H_L2 and E_L3 must together give c0 S plus delta; in d dimensions the "
              "same constant is the O(eps) part of E_L3's coefficients times the pole.",
              "",
              f"4. vertex through Q^2 at photon mass: F1 = {F1mu[1]} (Q^1), {F1mu[2]} (Q^2); F2 = {F2mu[1]} (Q^1), "
              f"{F2mu[2]} (Q^2); F1'' = {F1pp_mu}",
              f"   q^2 in R2: H_9 = {H9q_mu}; tail c0 T = {sp.expand(c0q * T)} (c0 = {c0q}); group {groupq}",
              f"   D7's block at Lambda = alpha^2 lambda: {targetq}",
              f"   soft region required below K: {Sq_required} = c0 S + delta, delta = {deltaq}",
              "", "Checks: " + ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in chk.items()),
              f"All checks pass: {all(chk.values())}"]
    out = {"stage": "D10 part 5, targets for step 3 (q^2 and P1.P2 blocks)", "checks": {k: bool(v) for k, v in chk.items()},
           "all_checks_pass": bool(all(chk.values())), "E_L_parts": rows, "F1pp_factor": factors,
           "P1P2": {"H9_mu": str(H9_mu), "c0": str(c0), "tail": str(sp.expand(c0 * T)), "group": str(group),
                    "D7_block": str(target), "soft_required": str(S_required), "delta": str(delta)},
           "vertex_through_Q2_mu": {"F1": {str(n): str(v) for n, v in F1mu.items()},
                                    "F2": {str(n): str(v) for n, v in F2mu.items()}},
           "q2": {"H9_mu": str(H9q_mu), "c0": str(c0q), "tail": str(sp.expand(c0q * T)), "group": str(groupq),
                  "D7_block": str(targetq), "soft_required": str(Sq_required), "delta": str(deltaq)},
           "not_done": ["the soft regions of H_L1, H_L2 and E_L3 in R2 for these blocks"]}
    (outdir / "d10_r2_step3_targets.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (outdir / "d10_r2_step3_targets_output.txt").write_text(text + "\n")
    print(text)
    return 0 if all(chk.values()) else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
