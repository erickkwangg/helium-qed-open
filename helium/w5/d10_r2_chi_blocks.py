#!/usr/bin/env python3
"""W5 stage D10 part 5, step 5a: the three blocks whose poles pair with chi (Z^2/r1^4, N1.F and pi q) in the second
regularization R2 (NOTES 35d, 35g, 37e, 40d). What each block can test there, chi at photon mass as the Z^2/r1^4 block
requires it, and the target that E_M at photon mass must meet in the pi q block. From committed JSON only; no new soft
region and no new high-energy row is derived. Internal: no printed value is read.

    python helium/w5/d10_r2_chi_blocks.py   # writes d10_r2_chi_blocks.json and _output.txt (seconds)

Rule, fixed before the output existed (as in step 3's targets, d10_r2_step3_targets.py):
  0. Inputs: D7's sources per block (d10_pole_map.json, with D7's chi_m1 = -1/3 from d7_sum.json and chi0 = 1/6 from
     d7_matching.json); E_L's three parts H_L1, H_L2, E_L3 per block, the words' coefficients c_W(d) and electron-nucleus
     contents (d4_l3.json); each word's electron-electron kernel in PYP21r's basis (d4_l3.ee_kernels, to_basis), whose
     Y coefficient part 1b's identity moves into N1.F (1/4) and pi q (1/2); step 1's S and T (d10_r2_hydrogen.json);
     step 3a's soft region per word (d10_r2_l3_soft.json); step 3b's result that the soft region of H_L1 + H_L2 is
     c0 S with no constant (NOTES 37c); D5's h1 (d5_m1_exact.json).
  1. Word content n_W(X) of each block X: A -> NN - 2 NF + 2 F.F (D4), so (1, -2, -2) in (NN, NF, pi q); S1, S2,
     W1 + W2: D4's electron-nucleus content, plus b_W(Y)/4 in NF and b_W(Y)/2 in pi q. Checked against D4: sum_W n_W
     c_W(3) = 6 x E_L3's ln Lambda_eps coefficient, and sum_W n_W c_W1/6 = E_L3's O(eps) term (for pi q after the
     g(eps) q^(-2 eps) factor's part), in all three blocks.
  2. R2's block, with step 3's convention: R2(X) = sum of high-energy rows at photon mass + c0(X) T + pole-free sources
     - soft(X), soft(X) = c0_HL(X) S + sum_W n_W(X) soft_W. D7's block (the target) is taken at Lambda = alpha^2 lambda
     (L -> -4 ln alpha - 2 ln 2, ln lambda -> ln Lambda - 2 ln alpha). H_12 (kappa, F2(0) = 1/2 at photon mass, step 1)
     and H_2 (h2, finite) are pole-free and the same in both schemes. Pole-free sources are taken as unchanged.
  3. chi at photon mass, chi_R2 = H_13 in the Z^2/r1^4 block, is defined by R2(Z^2/r1^4) = D7's. Expected (checked):
     no ln K, ln Lambda or ln alpha; its ln mu coefficient twice D7's chi_m1 (the rule of the other rows).
  4. N1.F in R2, with H_13(N1.F) = -2 chi_R2, against D7's. Also checked, source by source and word by word, whether
     N1.F is -2 times Z^2/r1^4 in every piece that differs between the schemes; if so, N1.F tests nothing beyond
     Z^2/r1^4, whatever the soft regions are (shown by a symbolic shift of every word's soft region).
  5. The pi q block: U = D7's block - H_12 - h2 + 2 chi_R2 - c0 T + soft, the part of R2's pi q block that no step has
     derived: E_M at photon mass together with the soft region it brings. Checked: no ln K, ln Lambda, ln alpha, h2 or
     chi0; which inputs U depends on (symbolic shifts of each word's soft region and of the H_L soft constant).
     Reported beside D7's E_M source, and, if D5's H_M1 is the same in both schemes (it is finite), as a target for
     H_M2 at photon mass.
  6. Negative controls: a soft region of H_L1 + H_L2 with a constant must move U; a word A without step 3a's gap must
     move chi_R2.
Not covered: E_M at photon mass itself (the next step), chi from its own amplitude, and the regularization of the
operator Z^2/r1^4 at d = 3. The Z^2/r1^4 block is compared, like every block of D10 part 5, as the coefficient of its
operator; how [Z^2/r1^4]_eps becomes PYP21's Q operator (D3 part 2a, D9 part 4) is not part of R2.
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d4_low_energy as d4  # noqa: E402
import d4_l3 as l3  # noqa: E402

BLOCKS = {"NN": "A: Z^2/r1^4", "NF": "A: N1.F", "q": "B: piq"}
WORDS = ["A", "S1", "S2", "W"]


def load(name):
    return json.loads((HERE / name).read_text())


def main(outdir=HERE):
    chk = {}
    eps = sp.Symbol("epsilon")
    dsym = sp.Symbol("d")
    L, lnl, lnq, lna = sp.symbols("L lnlambda lnq ln_alpha")
    chi0, chim1, h2 = sp.symbols("chi0 chi_m1 h2")
    lnmu, lnK, lnLam = sp.symbols("ln_mu ln_K ln_Lambda")
    loc = {"L": L, "lnlambda": lnl, "lnq": lnq, "chi0": chi0, "chi_m1": chim1, "h2": h2}
    loc1 = {"ln_mu": lnmu, "ln_K": lnK, "ln_Lambda": lnLam}
    ln2 = sp.log(2)

    # ---- 0. inputs
    pm = load("d10_pole_map.json")
    d7 = load("d7_sum.json")
    chi_m1_val = sp.Rational(d7["chi_m1_required"])
    chi0_val = sp.Rational(load("d7_matching.json")["chi0"])
    d4j = load("d4_l3.json")
    s1 = load("d10_r2_hydrogen.json")
    S = sp.sympify(s1["soft_S"], locals=loc1)
    T = sp.sympify(s1["tail_T"], locals=loc1)
    chk["0a_kappa_at_photon_mass_is_1/2"] = sp.sympify(s1["F2_0_mu"]) == sp.Rational(1, 2)
    s3a = load("d10_r2_l3_soft.json")
    soft_w = {w: sp.sympify(s3a["per_word"][w]["soft"], locals=loc1) for w in WORDS}
    h1 = sp.sympify(load("d5_m1_exact.json")["h1_exact"])
    sub_cut = {L: -4 * lna - 2 * ln2, lnl: lnLam - 2 * lna}
    sub_chi = {chi0: chi0_val, chim1: chi_m1_val}

    src = {}
    for x, key in BLOCKS.items():
        src[x] = {s["source"]: (sp.sympify(s["pole"], locals=loc), sp.sympify(s["finite"], locals=loc))
                  for s in pm["blocks"][key]["sources"]}
    targets = {x: sp.expand(sum(f for _, f in src[x].values()).subs(sub_chi).subs(sub_cut)) for x in BLOCKS}
    chk["0b_D7_blocks_pole_free_with_chi_m1"] = all(
        sp.simplify(sum(p for p, _ in src[x].values()).subs(sub_chi)) == 0 for x in BLOCKS)
    chk["0c_targets_free_of_ln_alpha"] = all(not t.has(lna) for t in targets.values())

    # E_L's parts per block: (finite, lnLambda_eps coefficient)
    def part(name, x):
        e = d4j[name]["pi alpha^3 q"] if x == "q" else d4j[name]["en"][x]
        return sp.sympify(e["finite"], locals=loc), sp.sympify(e["lnLambda_eps"])
    parts = {p: {x: part(k, x) for x in BLOCKS} for p, k in
             (("H_L1", "H_L1_in_basis"), ("H_L2", "H_L2_in_basis"), ("E_L3", "E_L3"))}
    lam = {x: sum(parts[p][x][1] for p in parts) for x in BLOCKS}
    c0 = {x: 6 * lam[x] for x in BLOCKS}
    c0_HL = {x: 6 * (parts["H_L1"][x][1] + parts["H_L2"][x][1]) for x in BLOCKS}
    chk["0d_E_L_parts_sum_to_D7s_E_L_source"] = all(
        sp.expand(src[x]["E_L"][1] - sum(parts[p][x][0] for p in parts) - lam[x] * (L - 2 * lnl)) == 0
        and sp.simplify(src[x]["E_L"][0] - lam[x]) == 0 for x in BLOCKS)

    # ---- 1. word content
    cw = d4j["coefficients_of_alpha/pi_I_eps"]
    cW = {"A": sp.sympify(cw["A <p^a X^2 p^a>"]), "S1": sp.sympify(cw["B S1"], locals={"d": dsym}),
          "S2": sp.sympify(cw["B S2"], locals={"d": dsym}), "W": sp.sympify(cw["C W1 + W2"], locals={"d": dsym})}
    cW3 = {w: sp.nsimplify(sp.sympify(cW[w]).subs(dsym, 3)) for w in WORDS}
    cW1_6 = {w: sp.simplify(sp.diff(sp.sympify(cW[w]).subs(dsym, 3 - 2 * eps), eps).subs(eps, 0) / 6) for w in WORDS}
    enw = d4j["electron_nucleus_words"]
    ek = l3.ee_kernels()
    toK = lambda kern: sp.expand(4 * kern / d4.qq)  # noqa: E731
    bY = {w: sp.sympify(l3.to_basis(toK(ek[w]))["Y"]) for w in ("S1", "S2", "W")}
    n = {"A": {"NN": sp.Integer(1), "NF": sp.Integer(-2), "q": sp.Integer(-2)}}
    for w, key in (("S1", "S1"), ("S2", "S2"), ("W", "W1+W2")):
        n[w] = {"NN": sp.sympify(enw[key].get("NN", 0)),
                "NF": sp.sympify(enw[key].get("NF", 0)) + bY[w] / 4,
                "q": bY[w] / 2}
    # A's content against D4's E_L3_A: 6 x lnLambda coefficient = c_A n_A
    chk["1a_word_A_content_is_D4s_E_L3_A"] = all(
        6 * sp.sympify((d4j["E_L3_A"]["pi alpha^3 q"] if x == "q" else d4j["E_L3_A"]["en"][x])["lnLambda_eps"])
        == cW3["A"] * n["A"][x] for x in BLOCKS)
    c0_words = {x: sp.simplify(sum(n[w][x] * cW3[w] for w in WORDS)) for x in BLOCKS}
    chk["1b_c0_from_words_equals_E_L3s"] = all(c0_words[x] == 6 * parts["E_L3"][x][1] for x in BLOCKS)

    def oeps(x, fin, lg):
        """O(eps) term c1/6 of a part: finite - (5/3) x lnLambda coefficient, and for pi q also minus the g(eps)
        q^(-2 eps) factor's part, lnLambda coefficient x (2 ln 2 - 2 lnq)."""
        r = fin - sp.Rational(5, 3) * lg
        if x == "q":
            r = r - lg * (2 * ln2 - 2 * lnq)
        return sp.simplify(sp.expand(r))
    oe = {p: {x: oeps(x, *parts[p][x]) for x in BLOCKS} for p in parts}
    c1_words = {x: sp.simplify(sum(n[w][x] * cW1_6[w] for w in WORDS)) for x in BLOCKS}
    chk["1c_O(eps)_terms_from_words_equal_E_L3s"] = all(sp.simplify(c1_words[x] - oe["E_L3"][x]) == 0 for x in BLOCKS)
    chk["1d_soft_W_is_c_W(3)_S_plus_step_3a_constant"] = all(
        sp.simplify(soft_w[w] - cW3[w] * S - sp.sympify(s3a["per_word"][w]["beyond_c_S"])) == 0 for w in WORDS)

    # ---- 2./3. chi at photon mass from the Z^2/r1^4 block
    def soft_of(x, sw=None, hl_const=0):
        sw = soft_w if sw is None else sw
        return sp.expand(c0_HL[x] * (S + hl_const) + sum(n[w][x] * sw[w] for w in WORDS))
    H12 = {x: src[x]["H_12"][1] for x in BLOCKS}
    group_NN = sp.expand(src["NN"]["E_sec leftover"][1].subs(sub_cut))

    def chi_R2_of(sw=None, hl_const=0):
        return sp.expand(targets["NN"] - H12["NN"] - group_NN - c0["NN"] * T + soft_of("NN", sw, hl_const))
    chi_R2 = chi_R2_of()
    chk["3a_chi_R2_free_of_ln_K_ln_Lambda_ln_alpha"] = not any(chi_R2.has(s) for s in (lnK, lnLam, lna))
    chk["3b_chi_R2_ln_mu_is_twice_chi_m1"] = sp.simplify(chi_R2.coeff(lnmu) - 2 * chi_m1_val) == 0
    chi_R2_const = sp.simplify(chi_R2 - chi_R2.coeff(lnmu) * lnmu)

    # ---- 4. N1.F
    def pred_NF(sw=None, hl_const=0):
        return sp.expand(H12["NF"] - 2 * chi_R2_of(sw, hl_const) + c0["NF"] * T - soft_of("NF", sw, hl_const))
    chk["4a_N1.F_in_R2_equals_D7s"] = sp.simplify(pred_NF() - targets["NF"]) == 0
    ratio_src = all(sp.simplify(src["NF"][s][0] + 2 * src["NN"][s][0]) == 0
                    and sp.simplify(src["NF"][s][1] + 2 * src["NN"][s][1]) == 0 for s in ("E_L", "H_12", "H_13 (chi)"))
    chk["4b_N1.F_is_-2_Z2r4_in_E_L_H12_H13"] = ratio_src and set(src["NF"]) == {"E_L", "H_12", "H_13 (chi)"}
    chk["4c_only_pole_free_E_sec_leftover_is_extra_in_Z2r4"] = (set(src["NN"]) - set(src["NF"]) == {"E_sec leftover"}
                                                                 and src["NN"]["E_sec leftover"][0] == 0)
    chk["4d_N1.F_is_-2_Z2r4_per_E_L_part"] = all(
        parts[p]["NF"][1] == -2 * parts[p]["NN"][1] and sp.simplify(parts[p]["NF"][0] + 2 * parts[p]["NN"][0]) == 0
        for p in parts)
    chk["4e_N1.F_is_-2_Z2r4_per_word"] = all(n[w]["NF"] == -2 * n[w]["NN"] for w in WORDS)
    x_w = {w: sp.Symbol(f"x_{w}") for w in WORDS}
    shifted = {w: soft_w[w] + x_w[w] for w in WORDS}
    y_hl = sp.Symbol("y_HL")
    chk["4f_N1.F_test_blind_to_every_soft_region"] = (
        sp.simplify(pred_NF(shifted, y_hl) - targets["NF"]) == 0)

    # ---- 5. the pi q block
    H2 = src["q"]["H_2 (symbol h2)"][1]

    def U_of(sw=None, hl_const=0):
        return sp.expand(targets["q"] - H12["q"] - H2 + 2 * chi_R2_of(sw, hl_const) - c0["q"] * T
                         + soft_of("q", sw, hl_const))
    U = U_of()
    chk["5a_U_free_of_ln_K_ln_Lambda_ln_alpha_h2_chi0"] = not any(U.has(s) for s in (lnK, lnLam, lna, h2, chi0))
    chk["5b_pi_q_content_is_-2_Z2r4_per_word"] = all(n[w]["q"] == -2 * n[w]["NN"] for w in WORDS)
    U_shift = sp.expand(U_of(shifted) - U)
    chk["5c_U_blind_to_every_word_soft_region"] = U_shift == 0
    U_hl = sp.expand(U_of(None, y_hl) - U)
    chk["5d_U_sees_the_H_L_soft_constant"] = sp.simplify(U_hl) != 0
    chi_shift = sp.expand(chi_R2_of(shifted) - chi_R2)
    chk["5e_chi_R2_sees_word_soft_regions"] = chi_shift != 0
    EM_pole, EM_fin = src["q"]["E_M"]
    chk["5f_U_ln_mu_is_twice_E_Ms_pole"] = sp.simplify(U.coeff(lnmu) - 2 * EM_pole) == 0
    U_lnq = U.coeff(lnq)
    U_ln2 = sp.expand(U).coeff(ln2)
    U_const = sp.simplify(U - U.coeff(lnmu) * lnmu - U_lnq * lnq - U_ln2 * ln2)
    HM2_target = sp.expand(U - h1)
    # the pieces of pi q that break the (grad V)^2 ratio: c0_HL
    break_ratio = {x: c0_HL[x] for x in BLOCKS}
    chk["5g_only_H_L_breaks_the_ratio_in_c0"] = (c0_words["q"] == -2 * c0_words["NN"]
                                                  and c0_HL["q"] != -2 * c0_HL["NN"])

    # ---- 6. negative controls
    noA = dict(soft_w)
    noA["A"] = cW3["A"] * S          # word A without step 3a's gap
    chi_noA = chi_R2_of(noA)
    chk["6a_control_word_A_without_gap_moves_chi_R2"] = sp.simplify(chi_noA - chi_R2) != 0
    chk["6b_control_word_A_without_gap_leaves_N1.F_and_U"] = (sp.simplify(pred_NF(noA) - targets["NF"]) == 0
                                                               and sp.simplify(U_of(noA) - U) == 0)
    U_c = U_of(None, sp.Rational(1, 9))
    chk["6c_control_H_L_soft_with_constant_moves_U"] = sp.simplify(U_c - U) != 0

    # ---- output
    fs = lambda e: str(sp.simplify(e)) if not isinstance(e, str) else e  # noqa: E731
    lines = [
        "W5 stage D10 part 5, step 5a: the chi blocks (Z^2/r1^4, N1.F, pi q) in R2 (d10_r2_chi_blocks.py)",
        "Units as in D7 (pole map): A blocks per electron with (1<->2); pi q in pi alpha^3 q. ln_mu = ln(mu/m), "
        "ln_K = ln(K/m), ln_Lambda = ln(Lambda/m). Internal: no printed value is read; nothing new is derived.",
        f"D7's chi: chi_m1 = {chi_m1_val} (pole cancellation), chi0 = {chi0_val} (matching to F_H)",
        "",
        "1. word content n_W (NN, NF, pi q), D4's coefficients c_W(3) and O(eps) terms c_W1/6:",
    ]
    for w in WORDS:
        lines.append(f"   {w}: n = ({n[w]['NN']}, {n[w]['NF']}, {n[w]['q']}); c_W(3) = {cW3[w]}; c_W1/6 = {cW1_6[w]}"
                     + (f"; b_W(Y) = {bY[w]}" if w in bY else "") + f"; soft_W = {soft_w[w]}")
    for x in BLOCKS:
        lines.append(f"   {BLOCKS[x]}: c0 = {c0[x]} (H_L1 + H_L2: {c0_HL[x]}, E_L3: {c0_words[x]}); O(eps) terms "
                     f"H_L1 {oe['H_L1'][x]}, H_L2 {oe['H_L2'][x]}, E_L3 {oe['E_L3'][x]}; D7 block at Lambda: {targets[x]}")
    lines += [
        "",
        f"3. chi at photon mass from the Z^2/r1^4 block: chi_R2 = {chi_R2}",
        f"   (D7: chi = chi_m1/eps + chi0 = {chi_m1_val}/eps + {chi0_val}; ln mu coefficient 2 chi_m1 = {2 * chi_m1_val})",
        f"   moved by a shift x_W of each word's soft region: {chi_shift}",
        f"   control, word A without step 3a's gap: chi_R2 = {chi_noA}",
        "",
        f"4. N1.F in R2 with H_13 = -2 chi_R2: {sp.expand(pred_NF())}; D7's: {targets['NF']}; equal: "
        f"{chk['4a_N1.F_in_R2_equals_D7s']}",
        "   N1.F = -2 x Z^2/r1^4 in E_L (each part), H_12, H_13 and every word, and Z^2/r1^4's only other source "
        "is pole-free; with every word's soft region shifted by x_W and the H_L soft region by y_HL it still equals "
        f"D7's: {chk['4f_N1.F_test_blind_to_every_soft_region']}. So N1.F tests nothing beyond Z^2/r1^4.",
        "",
        f"5. pi q: U (E_M at photon mass with its soft region, not derived) must be {U}",
        f"   = {U.coeff(lnmu)} ln_mu + ({U_lnq}) lnq + ({U_ln2}) ln 2 + ({U_const})",
        f"   D7's E_M source: {EM_pole}/eps + {EM_fin}",
        f"   if H_M1 = {h1} is the same in R2 (finite): H_M2 at photon mass must give {HM2_target}",
        f"   U under the word shifts x_W: change {U_shift}; under an H_L soft constant y_HL: change {U_hl}",
        f"   c0 by source (H_L1 + H_L2 / words): Z^2/r1^4 {c0_HL['NN']} / {c0_words['NN']}, pi q {c0_HL['q']} / "
        f"{c0_words['q']}: only H_L breaks the ratio -2",
        f"   control, H_L soft region c0 (S + 1/9): U = {U_c}",
        "",
        "Checks: " + ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in chk.items()),
        f"All checks pass: {all(chk.values())}",
    ]
    out = {
        "stage": "D10 part 5, step 5a (the chi blocks in R2: what they test, chi at photon mass, the pi q target)",
        "units": "as in d10_pole_map.json; ln_mu = ln(mu/m), ln_K = ln(K/m), ln_Lambda = ln(Lambda/m), Lambda = alpha^2 "
                 "lambda; pi q in pi alpha^3 q",
        "checks": {k: bool(v) for k, v in chk.items()}, "all_checks_pass": bool(all(chk.values())),
        "D7_chi": {"chi_m1": str(chi_m1_val), "chi0": str(chi0_val)},
        "word_content": {w: {x: str(n[w][x]) for x in BLOCKS} for w in WORDS},
        "b_W_Y": {w: str(v) for w, v in bY.items()},
        "c0": {x: {"total": str(c0[x]), "H_L1+H_L2": str(c0_HL[x]), "E_L3": str(c0_words[x])} for x in BLOCKS},
        "O(eps)_terms": {p: {x: str(oe[p][x]) for x in BLOCKS} for p in oe},
        "D7_blocks_at_Lambda": {x: str(targets[x]) for x in BLOCKS},
        "chi_R2": str(chi_R2), "chi_R2_constant": str(chi_R2_const),
        "chi_R2_shift_under_word_soft_shifts": str(chi_shift),
        "control_chi_R2_word_A_without_gap": str(chi_noA),
        "N1F_R2": str(sp.expand(pred_NF())), "N1F_D7": str(targets["NF"]),
        "piq_U_required": str(U), "piq_U_parts": {"ln_mu": str(U.coeff(lnmu)), "lnq": str(U_lnq), "ln2": str(U_ln2),
                                                  "constant": str(U_const)},
        "E_M_D7": {"pole": str(EM_pole), "finite": str(EM_fin)},
        "H_M1": str(h1), "H_M2_R2_target_if_H_M1_unchanged": str(HM2_target),
        "U_shift_under_word_soft_shifts": str(U_shift), "U_shift_under_H_L_soft_constant": str(U_hl),
        "control_U_H_L_soft_constant_1/9": str(U_c),
        "c0_breaking_the_ratio": {x: str(v) for x, v in break_ratio.items()},
        "not_done": ["E_M (H_M1, H_M2) at photon mass with its soft region, to be set beside U",
                     "chi at photon mass from its own amplitude (it would test chi_R2, and with it word A's gap)",
                     "the regularization of the operator Z^2/r1^4 at d = 3 (common to both schemes here)"],
        "inputs": ["d10_pole_map.json", "d7_sum.json (chi_m1)", "d7_matching.json (chi0)",
                   "d4_l3.json and d4_l3.py (parts, words, c_W(d), kernels)", "d10_r2_hydrogen.json (S, T, F2(0))",
                   "d10_r2_l3_soft.json (soft region per word)", "d5_m1_exact.json (h1)"],
    }
    (outdir / "d10_r2_chi_blocks.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (outdir / "d10_r2_chi_blocks_output.txt").write_text(text + "\n")
    print(text)
    return 0 if all(chk.values()) else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
