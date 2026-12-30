#!/usr/bin/env python3
"""W5 stage D10 part 5, step 5b part 2b': where the k2 << q end of D5's dropped term belongs (NOTES 43d's open
question, 43h). From committed JSON only; nothing new is derived. Internal: no printed value is read.

    python helium/w5/d10_r2_em_overlap.py   # writes d10_r2_em_overlap.json and _output.txt (seconds)

Candidate: E_L2^C of D4 part 1b (d4_l2c.json), (2 alpha/pi) I_eps <alpha W^ij d^i d^j [alpha/r]_eps>, the current
correction of H_L2 from the instantaneous orbit-orbit (Breit) term W^ij acting through the Coulomb potential. It has
the operator structure of the dropped term in the region k2 << q, where the exchange photon is instantaneous (D5's
operator (1/2)(d1 d2 V) e^{i k1.r} with delta_perp(k1); NOTES 42h). The test is its coefficient.

Rule, fixed before the output existed:
  1. c0 of a low-energy source in the pi q block is 6 x its ln Lambda_eps coefficient (D4's rule c(eps) I_eps =
     c0 (5/18 + ln Lambda_eps/6) + c1/6; checked here on step 5a's c0 table: E_L3's -8 from d4_l3.json's pi q tail).
     Read c0(E_L2^C) from d4_l2c.json, and c0(H_L2) from the same file's assembled H_L2 (pi alpha^3 q entry).
  2. H_L1 has no pi q entry (d4_low_energy.json), so c0(H_L1 + H_L2) in pi q is c0(H_L2); checked against step 5a's
     table (0). The rest of H_L2's pi q, c0(H_L2) - c0(E_L2^C), is E_L2^B's part moved into pi q by D4's identity
     2ph (d4_l2c.json's identity_2ph).
  3. Step 3b: the soft region of a dipole-level source in R2 is c0 S, S = (1/3)[ln(2K/mu) - 5/6] (step 1). The test:
     D5's dropped term at photon mass plus its LS partner (d10_r2_em_ls.json) must equal c0(E_L2^C) S, in its
     ln(2K/mu) coefficient (the part that does not follow from the 1/6 rule) and in total.
  4. Consequence, checked: the soft region D5's kept terms bring, 4 S (step 5b parts 2a and 2b), is -c0(E_L2^C) S,
     so the six orderings' soft region is zero (43b) because the kept terms' soft region cancels E_L2^C's.
  Negative controls: c0(H_L2) (0) in place of c0(E_L2^C) fails item 3; so does E_L3's c0 (-8).
Not covered: the operator identity between D5's dropped term and E_L2^C's kernel (only the coefficient and the form
of the soft integral are compared); E_L2^C's finite part.
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE / name).read_text())


def main(outdir=HERE):
    chk = {}
    lnK, lnmu, lnq = sp.symbols("ln_K ln_mu lnq")
    loc = {"ln_K": lnK, "ln_mu": lnmu, "lnq": lnq}
    l2c = load("d4_l2c.json")
    chi = load("d10_r2_chi_blocks.json")
    ls = load("d10_r2_em_ls.json")
    S = sp.sympify(load("d10_r2_hydrogen.json")["soft_S"], locals=loc)
    assert l2c["all_checks_pass"] and chi["all_checks_pass"] and ls["all_checks_pass"]

    # 1. c0 from the ln Lambda_eps coefficient
    assert l2c["E_L2_C"]["operator"] == "pi alpha^3 q"
    c0_C = 6 * sp.Rational(l2c["E_L2_C"]["lnLambda_eps"])
    c0_HL2 = 6 * sp.Rational(l2c["H_L2"]["pi alpha^3 q"]["lnLambda_eps"])
    pm = load("d10_pole_map.json")["blocks"]["B: piq"]["sources"]
    tail_pole = [x for x in pm if x["source"] == "E_L"]
    c0_q_total = sp.Rational(chi["c0"]["q"]["total"])
    # lnLambda_eps = 1/eps + ..., so E_L's pole in the pi q block is c0/6
    chk["1a_rule_c0_is_6_x_pole_on_step_5a_total"] = (len(tail_pole) == 1
                                                      and 6 * sp.Rational(tail_pole[0]["pole"]) == c0_q_total)
    chk["1b_c0_E_L2C_is_-4"] = c0_C == -4
    chk["1c_c0_H_L2_is_0"] = c0_HL2 == 0
    # 2. H_L1 has no pi q entry; step 5a's table
    hl1 = load("d4_low_energy.json")["H_L1"]
    chk["2a_H_L1_has_no_pi_q_entry"] = not any("q" == k or "pi alpha^3 q" in k for k in hl1)
    chk["2b_step_5a_c0_H_L1+H_L2_is_c0_H_L2"] = sp.Rational(chi["c0"]["q"]["H_L1+H_L2"]) == c0_HL2
    c0_rest = c0_HL2 - c0_C
    chk["2c_identity_part_of_H_L2_has_c0_+4"] = c0_rest == 4 and "q_coefficient_alpha2" in l2c["identity_2ph"]
    # 3. the dropped term with its LS partner against c0(E_L2^C) S
    drop = sp.sympify(ls["dropped_term_at_photon_mass"], locals=loc)
    ls_drop = sp.Rational(ls["LS_dropped"])
    total = sp.expand(drop + ls_drop)
    target = sp.expand(c0_C * S)
    chk["3a_ln(2K/mu)_coefficient_matches"] = sp.simplify(drop.coeff(lnK) - target.coeff(lnK)) == 0 and sp.simplify(
        drop.coeff(lnmu) - target.coeff(lnmu)) == 0
    chk["3b_dropped_plus_LS_is_c0(E_L2C)_S"] = sp.simplify(total - target) == 0
    chk["3c_no_ln_q"] = not total.has(lnq)
    # 4. the kept terms' soft region is minus E_L2^C's
    kept_soft = sp.sympify(ls["bookkeeping_2"]["T_M_plus_LS"], locals=loc)
    chk["4a_kept_soft_is_-c0(E_L2C)_S"] = sp.simplify(sp.expand(kept_soft + target)) == 0
    chk["4b_six_orderings_soft_region_zero"] = sp.simplify(sp.expand(kept_soft + total)) == 0
    # controls
    chk["5a_control_c0_H_L2_fails"] = sp.simplify(total - c0_HL2 * S) != 0
    chk["5b_control_c0_E_L3_fails"] = sp.simplify(total - sp.Rational(chi["c0"]["q"]["E_L3"]) * S) != 0

    allok = all(chk.values())
    lines = [
        "W5 stage D10 part 5, step 5b part 2b': where the k2 << q end of D5's dropped term belongs (d10_r2_em_overlap.py)",
        "Units: pi alpha^3 q; m = 1; ln_K = ln(K/m), ln_mu = ln(mu/m). From committed JSON only. Internal.",
        "",
        f"1. c0 in pi q (6 x the ln Lambda_eps coefficient): E_L2^C {c0_C}; assembled H_L2 {c0_HL2}; "
        f"so E_L2^B's part moved by identity 2ph has {c0_rest}",
        f"2. H_L1 has no pi q entry; step 5a's c0(H_L1 + H_L2) in pi q = {chi['c0']['q']['H_L1+H_L2']}",
        f"3. D5's dropped term at photon mass + its LS partner = {drop} + ({ls_drop}) = {total}",
        f"   c0(E_L2^C) S = {target}: equal {chk['3b_dropped_plus_LS_is_c0(E_L2C)_S']}",
        f"4. the kept terms' soft region (4 S) = {kept_soft} = -c0(E_L2^C) S: {chk['4a_kept_soft_is_-c0(E_L2C)_S']}",
        f"   controls: with c0(H_L2) = {c0_HL2} or c0(E_L3) = {chi['c0']['q']['E_L3']} in place of c0(E_L2^C), item 3 "
        "fails",
        "",
        "Checks: " + ", ".join(f"{a}: {'pass' if v else 'FAIL'}" for a, v in chk.items()),
        f"All checks pass: {allok}",
    ]
    out = {
        "stage": "D10 part 5, step 5b part 2b' (where the k2 << q end of D5's dropped term belongs)",
        "units": "pi alpha^3 q; m = 1; ln_K = ln(K/m), ln_mu = ln(mu/m)",
        "checks": {a: bool(v) for a, v in chk.items()}, "all_checks_pass": bool(allok),
        "c0_pi_q": {"E_L2_C": str(c0_C), "H_L2": str(c0_HL2), "identity_part": str(c0_rest)},
        "dropped_plus_LS": str(total), "c0_E_L2C_times_S": str(target), "kept_soft": str(kept_soft),
        "not_done": ["the operator identity between D5's dropped term and E_L2^C's kernel",
                     "E_L2^C's finite part"],
        "inputs": ["d4_l2c.json (E_L2^C, H_L2, identity_2ph)", "d4_low_energy.json (H_L1)",
                   "d10_r2_chi_blocks.json (c0 table)", "d10_pole_map.json", "d10_r2_hydrogen.json (S)",
                   "d10_r2_em_ls.json (dropped term, its LS partner, the kept soft region)"],
    }
    (pathlib.Path(outdir) / "d10_r2_em_overlap.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (pathlib.Path(outdir) / "d10_r2_em_overlap_output.txt").write_text(text + "\n")
    print(text)
    return 0 if allok else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
