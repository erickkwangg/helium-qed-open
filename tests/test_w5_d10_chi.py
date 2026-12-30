"""Tests of W5 stage D10 part 5, step 5a (helium/w5/d10_r2_chi_blocks.py): the three blocks whose poles pair with chi
(Z^2/r1^4, N1.F, pi q) in the second regularization R2. What each can test, chi at photon mass as the Z^2/r1^4 block
requires it, and the pi q target for E_M at photon mass. All fast (the script takes about 2 s)."""

import json
import pathlib
import subprocess
import sys

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
NAMES = ("ln_mu", "ln_K", "ln_Lambda", "lnq", "h2", "chi0")
LOC = {k: sp.Symbol(k) for k in NAMES}


def committed():
    return json.loads((W5 / "d10_r2_chi_blocks.json").read_text())


def expr(s):
    return sp.sympify(s, locals=LOC)


def test_committed_checks_pass_and_values():
    r = committed()
    assert r["all_checks_pass"] and all(r["checks"].values()) and len(r["checks"]) == 26
    lnmu, lnq = LOC["ln_mu"], LOC["lnq"]
    assert sp.expand(expr(r["chi_R2"]) - (-2 * lnmu / 3 - sp.Rational(1, 6))) == 0
    assert sp.expand(expr(r["piq_U_required"]) - (4 * lnmu / 3 - 4 * lnq / 3 + sp.Rational(7, 9))) == 0
    assert sp.expand(expr(r["H_M2_R2_target_if_H_M1_unchanged"])
                     - (4 * lnmu / 3 - 4 * lnq / 3 - 4 * sp.log(2) / 3 + sp.Rational(10, 9))) == 0
    assert sp.expand(expr(r["N1F_R2"]) - expr(r["N1F_D7"])) == 0
    # the word A, S1, S2, W contents are -2 x Z^2/r1^4 in N1.F and in pi q
    for w, c in r["word_content"].items():
        assert sp.Rational(c["NF"]) == -2 * sp.Rational(c["NN"]) == sp.Rational(c["q"]), w
    # the soft-region shifts: chi_R2 moves, U does not
    assert expr(r["U_shift_under_word_soft_shifts"]) == 0
    assert expr(r["chi_R2_shift_under_word_soft_shifts"]) != 0
    assert sp.expand(expr(r["U_shift_under_H_L_soft_constant"]) + 4 * sp.Symbol("y_HL")) == 0


def test_U_by_a_second_route_without_the_words():
    """U = pi q's D7 block + 2 x Z^2/r1^4's, minus the pole-free pieces, minus [c0(q) + 2 c0(NN)] (T - S) with
    S's constant only from H_L (the words cancel in this combination). Uses the committed JSON inputs, not the
    script's functions."""
    r = committed()
    pm = json.loads((W5 / "d10_pole_map.json").read_text())["blocks"]
    s1 = json.loads((W5 / "d10_r2_hydrogen.json").read_text())
    loc1 = {k: sp.Symbol(k) for k in ("ln_mu", "ln_K", "ln_Lambda")}
    S, T = sp.sympify(s1["soft_S"], locals=loc1), sp.sympify(s1["tail_T"], locals=loc1)
    D7 = {k: expr(v) for k, v in r["D7_blocks_at_Lambda"].items()}
    c0 = {k: sp.Rational(v["total"]) for k, v in r["c0"].items()}
    c0hl = {k: sp.Rational(v["H_L1+H_L2"]) for k, v in r["c0"].items()}
    H12 = {"NN": sp.Rational(1, 16), "q": sp.Rational(-1, 8)}
    for blk, key in (("NN", "A: Z^2/r1^4"), ("q", "B: piq")):
        h12 = [s for s in pm[key]["sources"] if s["source"] == "H_12"][0]
        assert sp.Rational(h12["finite"]) == H12[blk]
    L, lnl = sp.symbols("L lnlambda")
    esec = [s for s in pm["A: Z^2/r1^4"]["sources"] if s["source"] == "E_sec leftover"][0]
    lna = sp.Symbol("ln_alpha")
    group = sp.expand(sp.sympify(esec["finite"], locals={"L": L, "lnlambda": lnl}).subs(
        {L: -4 * lna - 2 * sp.log(2), lnl: loc1["ln_Lambda"] - 2 * lna}))
    U2 = sp.expand(D7["q"] + 2 * D7["NN"] - H12["q"] - 2 * H12["NN"] - LOC["h2"] - 2 * group
                   - (c0["q"] + 2 * c0["NN"]) * T + (c0hl["q"] + 2 * c0hl["NN"]) * S)
    U2 = U2.subs({loc1["ln_mu"]: LOC["ln_mu"], loc1["ln_K"]: LOC["ln_K"], loc1["ln_Lambda"]: LOC["ln_Lambda"]})
    assert sp.expand(U2 - expr(r["piq_U_required"])) == 0
    # negative control: dropping the H_L part of the soft region gives a different U
    U_bad = sp.expand(U2 - (c0hl["q"] + 2 * c0hl["NN"]) * S.subs(loc1["ln_mu"], LOC["ln_mu"]).subs(
        loc1["ln_K"], LOC["ln_K"]))
    assert sp.expand(U_bad - expr(r["piq_U_required"])) != 0


def test_controls_recorded():
    r = committed()
    lnmu = LOC["ln_mu"]
    assert sp.expand(expr(r["control_chi_R2_word_A_without_gap"]) - (sp.Rational(1, 6) - 2 * lnmu / 3)) == 0
    assert sp.expand(expr(r["control_U_H_L_soft_constant_1/9"]) - expr(r["piq_U_required"])
                     - (sp.Rational(1, 3) - sp.Rational(7, 9))) == 0


def test_rerun_reproduces_committed_files(tmp_path):
    subprocess.run([sys.executable, str(W5 / "d10_r2_chi_blocks.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True)
    for f in ("d10_r2_chi_blocks.json", "d10_r2_chi_blocks_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f
