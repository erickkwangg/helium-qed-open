#!/usr/bin/env python3
"""W5 stage D10 part 5, step 4: the dEV rows (A2's SE4: pi Z delta(r1) E0, /r2, Z/r2, p2^2) and p1 pi Z delta(r1) p1 in
the second regularization R2 (NOTES 35d, 35g, 37e item 2). Internal: no printed value is read.

    python helium/w5/d10_r2_step4_dev.py      # writes d10_r2_step4_dev.json and _output.txt (seconds)

In D7 (d7_sum.py) these rows come from three sources: E_L (D4's H_L, entries dEV and pdp), H_10 = c10 (-2 dEV + pdp)
and H_11 = c11 dEV (D6, d6_e9_e11.json); the four SE4 rows are dEV's coefficient times 1, -1, 1, -1/2 (d7_sum.py).
Their 1/eps poles sit in E_L (tail, ultraviolet) and H_10 (infrared) and cancel (d10_pole_map.json). In R2:
  * H_10's coefficient is F1' + 4 F1'' + 2 F2' (D6's stored coefficient_general; it has no 1/d, unlike H_9's
    sigma1.sigma2 q^2 row), so at photon mass it is the same combination of step 1's vertex through Q^2 (run 27's
    targets file: F1'' = 2 x the Q^2 coefficient). Checked: its ln mu coefficient is twice D6's eps pole.
    H_11 = -kappa, pole-free, with kappa = F2(0) = 1/2 at photon mass.
  * E_L's soft region below K: H_L1 + H_L2 give c0 S with no constant (step 3b, any block). E_L3's electron-nucleus
    parts come from the words S1 (-> 4 dEV + 2 pdp) and W (-> 8 dEV) (D4's stored electron_nucleus_words; their
    reductions, Gauss's law and Herm(p^2 delta), carry no d), so step 3a's per-word soft regions apply. The d = 3 tail
    is c0 T.
  * R2's row = H_10(mu) part + H_11 part - soft + c0 T, set beside D7's row from the pole map, at Lambda = alpha^2 lambda.
Not covered: what steps 3a and 3b leave out (terms of second order in H^(4), recoil in the dipole terms); the
operators' own d-dependence (delta^d, [Z alpha/r]_eps) multiplies no surviving pole here, because each row's poles
cancel between E_L and H_10 (checked).
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
lnmu, lnK, lnLam, lna = sp.symbols("ln_mu ln_K ln_Lambda ln_alpha")
EPS = sp.Symbol("epsilon")


def load(name):
    return json.loads((HERE / name).read_text())


def main(outdir=HERE):
    lines = []
    out = lines.append
    chk = {}
    st1, tgt, s3a, s3b = (load("d10_r2_hydrogen.json"), load("d10_r2_step3_targets.json"),
                          load("d10_r2_l3_soft.json"), load("d10_r2_l12_soft.json"))
    d69, d4j, pm = load("d6_e9_e11.json"), load("d4_l3.json"), load("d10_pole_map.json")
    assert all(j["all_checks_pass"] for j in (st1, tgt, s3a, s3b, d69, d4j, pm))
    loc = {"ln_mu": lnmu, "ln_K": lnK, "ln_Lambda": lnLam}
    S = sp.sympify(st1["soft_S"], locals=loc)
    T = sp.sympify(st1["tail_T"], locals=loc)
    out("W5 stage D10 part 5, step 4: the dEV rows and p1 pi Z delta(r1) p1 in R2 (d10_r2_step4_dev.py)")
    out("Units as in D7's E_SE^A rows; Lambda = alpha^2 lambda. Internal.")
    out("")

    # 1. H_10 and H_11
    h10, h11 = d69["H10"], d69["H11"]
    chk["1a_H10_is_F1p+4F1pp+2F2p_on_-2dEV+pdp"] = (h10["coefficient_general"] == "F1p + 4*F1pp + 2*F2p"
                                                    and h10["operator"].startswith("-2 (E0 - V - p2^2/2) Z delta^d(r_1) + p1 Z delta^d(r_1) p1"))
    chk["1b_H11_is_-kappa_on_dEV"] = (h11["coefficient_general"] == "-kappa"
                                      and h11["operator"].startswith("(E0 - V - p2^2/2) Z delta^d(r_1)"))
    c10_d = sp.sympify(h10["coefficient_exact"], locals={"epsilon": EPS})
    c11_d = sp.sympify(h11["coefficient_exact"], locals={"epsilon": EPS})
    v = tgt["vertex_through_Q2_mu"]
    F1p = sp.sympify(v["F1"]["1"], locals=loc)
    F1pp = tgt["F1pp_factor"][0] * sp.sympify(v["F1"]["2"], locals=loc)
    F2p = sp.sympify(v["F2"]["1"], locals=loc)
    kappa_mu = sp.sympify(st1["F2_0_mu"], locals=loc)
    c10_mu = sp.expand(F1p + 4 * F1pp + 2 * F2p)
    c11_mu = -kappa_mu
    c10_ser = sp.series(c10_d, EPS, 0, 1).removeO()
    pole10, fin10 = sp.expand(c10_ser).coeff(EPS, -1), sp.expand(c10_ser).coeff(EPS, 0)
    c11_ser = sp.expand(sp.series(c11_d, EPS, 0, 1).removeO())
    out(f"1. H_10 coefficient: d dims {pole10}/eps + {fin10}; photon mass {c10_mu}")
    out(f"   H_11 coefficient: d dims {c11_ser} (pole-free); photon mass {c11_mu}")
    chk["1c_ln_mu_coefficient_is_twice_the_eps_pole"] = sp.simplify(c10_mu.coeff(lnmu) - 2 * pole10) == 0
    chk["1d_H11_pole_free_and_equal_at_photon_mass"] = c11_ser.coeff(EPS, -1) == 0 and sp.simplify(
        c11_ser.coeff(EPS, 0) - c11_mu) == 0

    # 2. E_L's parts
    hl = d4j["H_L"]["en"]
    l3 = d4j["E_L3"]["en"]
    words = d4j["electron_nucleus_words"]
    s1w = {kk: sp.Rational(vv) for kk, vv in words["S1"].items()}
    ww = {kk: sp.Rational(vv) for kk, vv in words["W1+W2"].items()}
    s2w = {kk: sp.Rational(vv) for kk, vv in words["S2"].items()}
    chk["2a_D4_words_S1_4dEV_2pdp_W_8dEV_S2_none"] = (s1w.get("dEV") == 4 and s1w.get("pdp") == 2
                                                       and ww.get("dEV") == 8 and "pdp" not in ww
                                                       and "dEV" not in s2w and "pdp" not in s2w)
    pw = s3a["per_word"]
    cW3 = {"S1": sp.Rational(3, 5), "W": sp.Rational(2, 5)}
    chk["2b_c_W(3)_from_step_3a"] = all(
        sp.simplify(sp.sympify(pw[w]["soft"], locals=loc) - pw_soft) == 0 for w, pw_soft in (
            ("S1", cW3["S1"] / 3 * (lnK - lnmu + sp.log(2) - sp.Rational(4, 3)) + sp.Rational(2, 75)),
            ("W", cW3["W"] / 3 * (lnK - lnmu + sp.log(2) - sp.Rational(4, 3)) + sp.Rational(1, 25))))
    rows = {}
    for key, n_s1, n_w in (("dEV", s1w["dEV"], ww["dEV"]), ("pdp", s1w["pdp"], ww.get("pdp", 0))):
        lamL, finL = sp.Rational(hl[key]["lnLambda_eps"]), sp.Rational(hl[key]["finite"])
        lam3, fin3 = sp.Rational(l3[key]["lnLambda_eps"]), sp.Rational(l3[key]["finite"])
        c0, c0_3 = 6 * lamL, 6 * lam3
        c0_12 = c0 - c0_3
        o12 = sp.simplify(finL - fin3 - sp.Rational(5, 18) * c0_12)
        o3 = sp.simplify(fin3 - sp.Rational(5, 18) * c0_3)
        # E_L3 from the words: c0 and the O(eps) term
        c0_words = n_s1 * cW3["S1"] + n_w * cW3["W"]
        o3_words = sum(n * sp.Rational(pw[w]["d_dim_O(eps)_term"]) for w, n in (("S1", n_s1), ("W", n_w)))
        chk[f"2c_{key}_E_L3_c0_and_O(eps)_from_the_words"] = c0_words == c0_3 and sp.simplify(o3_words - o3) == 0
        chk[f"2d_{key}_H_L1_H_L2_no_O(eps)_term"] = o12 == 0
        soft = sp.expand(c0_12 * S + sum(n * sp.sympify(pw[w]["soft"], locals=loc)
                                         for w, n in (("S1", n_s1), ("W", n_w))))
        rows[key] = {"c0": c0, "c0_H_L12": c0_12, "c0_E_L3": c0_3, "O(eps)_E_L3": o3, "soft": soft}
        out(f"2. E_L {key}: c0 = {c0} (H_L1 + H_L2 {c0_12}, E_L3 {c0_3}); O(eps) terms: H_L1 + H_L2 {o12}, E_L3 {o3}")
        out(f"   soft region below K: {soft} = c0 S + ({sp.simplify(soft - c0 * S)})")

    # 3. the rows in R2 and in D7
    L, lnl = sp.symbols("L lnlambda")
    conv = {L: -4 * lna - 2 * sp.log(2), lnl: lnLam - 2 * lna}
    blocks = pm["blocks"]
    pdp_src = blocks["A: p1 pi Z delta(r1) p1"]["sources"]
    chk["3a_pdp_sources_are_E_L_and_H_10"] = sorted(s["source"] for s in pdp_src) == ["E_L", "H_10"]
    D7_pdp = sp.expand(sum(sp.sympify(s["finite"], locals={"L": L, "lnlambda": lnl}) for s in pdp_src).subs(conv))
    dev_rows = {}
    for name, mult in (("A: pi Z delta(r1) E0", 1), ("A: pi Z delta(r1)/r2", -1), ("A: pi Z delta(r1) Z/r2", 1),
                       ("A: pi Z delta(r1) p2^2", sp.Rational(-1, 2))):
        src = [s for s in blocks[name]["sources"] if s["source"].startswith("dEV:")]
        assert len(src) == 1
        dev_rows[name] = sp.expand(sp.sympify(src[0]["finite"], locals={"L": L, "lnlambda": lnl}).subs(conv) / mult)
    D7_dev = dev_rows["A: pi Z delta(r1) E0"]
    chk["3b_four_SE4_rows_are_dEV_times_1_-1_1_-1/2"] = all(sp.simplify(x - D7_dev) == 0 for x in dev_rows.values())
    R2_pdp = sp.expand(c10_mu - rows["pdp"]["soft"] + rows["pdp"]["c0"] * T)
    R2_dev = sp.expand(-2 * c10_mu + c11_mu - rows["dEV"]["soft"] + rows["dEV"]["c0"] * T)
    for key, R2v, D7v in (("pdp", R2_pdp, D7_pdp), ("dEV", R2_dev, D7_dev)):
        chk[f"3c_{key}_R2_free_of_ln_mu_ln_K"] = not R2v.has(lnmu, lnK)
        chk[f"3d_{key}_D7_free_of_ln_alpha"] = not D7v.has(lna)
        chk[f"3e_{key}_R2_equals_D7"] = sp.simplify(R2v - D7v) == 0
        out(f"3. {key}: R2 = {R2v}; D7 = {D7v}")
    # control: E_L3's soft region taken as c0 S (no per-word constant)
    ctrl = sp.expand(c10_mu - (rows["pdp"]["c0"] * S) + rows["pdp"]["c0"] * T - D7_pdp)
    chk["3f_control_E_L3_soft_as_c0S_misses_pdp"] = sp.simplify(ctrl) != 0
    out(f"   control (E_L3's soft region as c0 S): pdp R2 - D7 = {ctrl}")
    out("")
    out("Checks: " + ", ".join(f"{kk}: {'pass' if vv else 'FAIL'}" for kk, vv in chk.items()))
    allok = all(chk.values())
    out(f"All checks pass: {allok}")
    res = {"stage": "D10 part 5, step 4 (dEV rows and p1 pi Z delta(r1) p1 in R2)", "checks": chk,
           "all_checks_pass": bool(allok), "H10_mu": str(c10_mu), "H11_mu": str(c11_mu),
           "H10_d": {"pole": str(pole10), "finite": str(fin10)},
           "E_L": {kk: {k2: str(v2) for k2, v2 in vv.items()} for kk, vv in rows.items()},
           "R2": {"pdp": str(R2_pdp), "dEV": str(R2_dev)}, "D7": {"pdp": str(D7_pdp), "dEV": str(D7_dev)},
           "control_E_L3_soft_as_c0S_pdp": str(ctrl),
           "inputs": ["d6_e9_e11.json (H_10, H_11)", "d4_l3.json (H_L, E_L3, words)", "d10_r2_l3_soft.json (step 3a)",
                      "d10_r2_l12_soft.json (step 3b)", "d10_r2_step3_targets.json (vertex through Q^2)",
                      "d10_r2_hydrogen.json (S, T, F2(0))", "d10_pole_map.json (D7's rows by source)"]}
    (pathlib.Path(outdir) / "d10_r2_step4_dev.json").write_text(json.dumps(res, indent=1) + "\n")
    text = "\n".join(lines)
    (pathlib.Path(outdir) / "d10_r2_step4_dev_output.txt").write_text(text + "\n")
    print(text)
    return 0 if allok else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
