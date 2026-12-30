#!/usr/bin/env python3
"""W5 stage D10 part 5: a preview of step 2 (the sigma1.sigma2 q^2 block in the second regularization R2), from
committed JSON and step 1's code. Not step 2 itself: two inputs below are assumptions that step 2 must derive.
Internal: no printed value is read.

    python helium/w5/d10_r2_ee_preview.py      # writes d10_r2_ee_preview.json and _output.txt (about a minute)

What is checked exactly (SymPy, from committed files):
  1. H_9's sigma1.sigma2 q^2 row (d6_e9_e11.json, H9_exact) equals (2/d)(F1' + F2') with D1's exact F1'(eps) and
     F2'(eps) (the Q^1 coefficients of d1_form_factors.json), d = 3 - 2 eps;
  2. the low-energy tail's sigma1.sigma2 q^2 coefficient (d4_low_energy.json, E_L1's ee_exact_in_d_over_alpha2_I_eps)
     is (2/d) I_eps;
  3. so the O(eps) part of 2/d (A2's row SE16: the 1/d of the spin average) enters the two sources with opposite
     signs and cancels in their sum (+2/27 from E_L, -2/27 from H_9), as it must when an infrared and an ultraviolet
     pole cancel with the same d-dependent coefficient;
  4. the block's d-dimensional constant from these two sources and the pole-free group (d10_pole_map.json) is D7's.
What is previewed (an arithmetic with one assumption, labelled):
  A. H_9 at d = 3 with the photon mass is (2/3)(F1'(mu) + F2'(mu)), F1'(mu) and F2'(mu) from step 1's vertex code.
     Added in run 27 after the first push (check A_from_D6_kernel): this follows from D6's construction, read from
     d6_e9_e11.json: its kernel coefficient c of sigma1^ik sigma2^jk q^i q^j is F1p/2 + F2p/2 with the same value in
     d = 3, 4, 5 (explicit Clifford matrices; D6's flag same_coefficients_in_d_3_4_5), and H_9 = 4 c/d (e^2 F/alpha^2
     = 4 f, isotropic average 1/d). Only the form factors and 1/d carry the regulator, so at d = 3 with photon mass
     H_9 = (4/3) c(F(mu)). The check verifies D6's d-dimensional H_9 is 4 c/d with D1's F's, then evaluates 4 c/3 at
     step 1's F(mu);
  B. the soft region below K of this block is (2/3) S(mu, K), S of step 1 (the Fermi contact term as the potential of
     each electron in the soft loop, so [p_a, [H_F, p_a]] takes the place of nabla^2 V); not derived;
  then the R2 constant of the block, with the d = 3 tail (2/3) T(Lambda, K) and the pole-free group unchanged, is
  compared with D7's. Step 2 must derive B in code (the soft loop with a spin-dependent potential: the massive photon's
  scalar and longitudinal parts, and the soft photon's own spin coupling) before this counts as a check.
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def main(outdir=HERE):
    eps = sp.Symbol("epsilon")
    d = 3 - 2 * eps
    d1 = json.loads((HERE / "d1_form_factors.json").read_text())
    F1p = sp.sympify(d1["exact_in_eps"]["F1"]["Q^1"], locals={"epsilon": eps})
    F2p = sp.sympify(d1["exact_in_eps"]["F2"]["Q^1"], locals={"epsilon": eps})
    d6 = json.loads((HERE / "d6_e9_e11.json").read_text())
    H9 = sp.sympify(d6["H9_exact"]["sigma1.sigma2 q^2"], locals={"epsilon": eps})
    d4 = json.loads((HERE / "d4_low_energy.json").read_text())
    D, qq, s1s2 = sp.symbols("d qq s1s2")
    EL1 = sp.sympify(d4["H_L1"]["ee_exact_in_d_over_alpha2_I_eps"],
                     locals={"d": D, "qq": qq, "s1s2": s1s2, "P1P2": sp.Symbol("P1P2"), "P1q": sp.Symbol("P1q"),
                             "P2q": sp.Symbol("P2q")})
    c_tail = sp.simplify(sp.expand(EL1).coeff(s1s2) / qq)
    d3 = json.loads((HERE / "d3_second_order.json").read_text())["D_coefficients"]
    Lam = sp.Symbol("Lambda", positive=True)
    I_closed = sp.sympify(d3["I_eps_closed"], locals={"d": D, "Lambda": Lam, "pi": sp.pi, "gamma": sp.gamma})
    I_eps = I_closed.subs(D, d) / ((4 * sp.pi) ** eps * sp.gamma(1 + eps))
    chk = {}
    chk["1_H9_s1s2q2_is_(2/d)(F1p+F2p)"] = sp.simplify(H9 - (2 / d) * (F1p + F2p)) == 0
    chk["2_tail_s1s2q2_is_(2/d)I_eps"] = sp.simplify(c_tail - 2 / D) == 0
    # 3. the O(eps) part of 2/d times each pole
    two_over_d = sp.series(2 / d, eps, 0, 2).removeO()
    c1 = two_over_d.coeff(eps, 1)
    tail_pole = sp.series(I_eps, eps, 0, 1).removeO().coeff(eps, -1)
    h9_pole = sp.series(F1p + F2p, eps, 0, 1).removeO().coeff(eps, -1)
    from_EL = sp.simplify(c1 * tail_pole)
    from_H9 = sp.simplify(c1 * h9_pole)
    chk["3_SE16_parts_cancel"] = sp.simplify(from_EL + from_H9) == 0 and from_EL == sp.Rational(2, 27)
    # 4. the block's d-dimensional constant from the committed pole map equals D7's
    pm = json.loads((HERE / "d10_pole_map.json").read_text())["blocks"]["B: s1s2 q^2"]["sources"]
    L, lnl = sp.symbols("L lnlambda")
    tot = sp.expand(sum(sp.sympify(s["finite"], locals={"L": L, "lnlambda": lnl}) for s in pm))
    d7_const = tot.subs({L: 0, lnl: 0})
    group = [s for s in pm if s["source"].startswith("H_1")][0]
    g_const = sp.sympify(group["finite"])
    chk["4_block_constant_from_map"] = d7_const == sp.Rational(43, 216)
    # preview A and B with step 1's machinery
    import d10_r2_hydrogen as r2
    F1, F2, _, _, _ = r2.vertex_at_photon_mass()
    F1p_mu, F2p_mu = sp.expand(F1[1]), sp.expand(F2[1])
    s1 = json.loads((HERE / "d10_r2_hydrogen.json").read_text())
    loc = {"ln_mu": r2.lnmu, "ln_K": r2.lnK, "ln_Lambda": r2.lnLam}
    S = sp.sympify(s1["soft_S"], locals=loc)
    T = sp.sympify(s1["tail_T"], locals=loc)
    H9_R2 = sp.Rational(2, 3) * (F1p_mu + F2p_mu)        # assumption A, checked from D6's kernel just below
    d6k = d6["ee_kernel_over_e2"]["sigma1^ik sigma2^jk q^i q^j"]
    f1p, f2p = sp.symbols("F1p F2p")
    c_ker = sp.sympify(d6k, locals={"F1p": f1p, "F2p": f2p})
    h9_from_kernel_d = 4 * c_ker.subs({f1p: F1p, f2p: F2p}) / d
    chk["A_from_D6_kernel"] = (bool(d6["checks"]["same_coefficients_in_d_3_4_5"])
                               and sp.simplify(h9_from_kernel_d - H9) == 0
                               and sp.expand(4 * c_ker.subs({f1p: F1p_mu, f2p: F2p_mu}) / 3 - H9_R2) == 0)
    S_ee = sp.Rational(2, 3) * S                          # assumption B
    R2_block = sp.expand(H9_R2 - S_ee + sp.Rational(2, 3) * T + g_const)
    chk["preview_ln_mu_and_ln_K_cancel"] = R2_block.coeff(r2.lnmu) == 0 and R2_block.coeff(r2.lnK) == 0
    # D7's block from the map, written in Lambda: L = 2 ln(alpha^-2) - 2 ln 2 (d7_sum.py's definition),
    # ln lambda = ln Lambda - 2 ln alpha (Lambda = alpha^2 lambda, in units of m)
    lna = sp.Symbol("ln_alpha")
    target = sp.expand(tot.subs({L: -4 * lna - 2 * sp.log(2), lnl: r2.lnLam - 2 * lna}))
    chk["target_has_no_ln_alpha"] = not target.has(lna)
    preview_equal = sp.simplify(R2_block - target) == 0
    lines = ["W5 stage D10 part 5: preview of step 2, the sigma1.sigma2 q^2 block (d10_r2_ee_preview.py)",
             "Units: alpha^2 times sigma1.sigma2 q^2 (the block's coefficient as in D7). Internal.", "",
             f"1. H_9 (s1s2 q^2) = (2/d)(F1' + F2') exactly: {chk['1_H9_s1s2q2_is_(2/d)(F1p+F2p)']}",
             f"2. E_L tail (s1s2 q^2) = (2/d) I_eps exactly: {chk['2_tail_s1s2q2_is_(2/d)I_eps']}",
             f"3. O(eps) part of 2/d times each pole: E_L {from_EL}, H_9 {from_H9}; sum {sp.simplify(from_EL + from_H9)}",
             f"4. block constant from the pole map: {d7_const} (pole-free group {g_const})",
             "",
             "Preview (assumption A follows from D6's kernel, check A_from_D6_kernel; assumption B is not derived):",
             f"   F1'(mu) = {F1p_mu}, F2'(mu) = {F2p_mu} (step 1's vertex code, Q^1 coefficients)",
             f"   H_9 in R2 = (2/3)(F1' + F2')_mu = {sp.expand(H9_R2)};  soft part (2/3) S = {sp.expand(S_ee)};"
             f"  tail (2/3) T = {sp.expand(sp.Rational(2, 3) * T)}",
             f"   R2 block = {R2_block};  D7's block at Lambda = alpha^2 lambda: {target};  equal: {preview_equal}",
             "", "Checks: " + ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in chk.items()),
             f"All checks pass: {all(chk.values())}"]
    out = {"stage": "D10 part 5, preview of step 2 (s1s2 q^2 block)", "checks": {k: bool(v) for k, v in chk.items()},
           "all_checks_pass": bool(all(chk.values())), "SE16_parts": {"E_L": str(from_EL), "H_9": str(from_H9)},
           "F1p_mu": str(F1p_mu), "F2p_mu": str(F2p_mu), "preview_R2_block": str(R2_block),
           "D7_block": str(target), "preview_equal": bool(preview_equal),
           "assumption_A_from_D6_kernel": "H_9 at d = 3 with photon mass = (4/3) c(F(mu)) = (2/3)(F1'(mu) + F2'(mu))",
           "assumptions_not_derived": ["B: soft region below K of this block = (2/3) S(mu, K) of step 1"]}
    (outdir / "d10_r2_ee_preview.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (outdir / "d10_r2_ee_preview_output.txt").write_text(text + "\n")
    print(text)
    return 0 if all(chk.values()) else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
