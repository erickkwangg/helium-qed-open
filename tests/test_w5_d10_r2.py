"""Tests of W5 stage D10 part 5, step 1 (helium/w5/d10_r2_hydrogen.py and compare_d10_r2.py): the one-electron
operator H'(5)_SE in the second regularization R2 (photon mass, momentum cutoff K, d = 3) against D2's d-dimensional
result. The full re-run of the derivation (about a minute) is marked slow."""

import importlib.util
import json
import os
import pathlib
import subprocess
import sys

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"


def load(name):
    spec = importlib.util.spec_from_file_location(name, W5 / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(W5))
    spec.loader.exec_module(mod)
    return mod


def test_committed_checks_pass_and_values():
    r = json.loads((W5 / "d10_r2_hydrogen.json").read_text())
    assert r["all_checks_pass"] and all(r["checks"].values())
    loc = {k: sp.Symbol(k) for k in ("ln_mu", "ln_K", "ln_Lambda")}
    lnmu, lnK, lnLam = loc["ln_mu"], loc["ln_K"], loc["ln_Lambda"]
    assert sp.sympify(r["F2_0_mu"]) == sp.Rational(1, 2)
    assert sp.expand(sp.sympify(r["F1p_mu"], locals=loc) - (-lnmu / 3 - sp.Rational(1, 8))) == 0
    S = sp.sympify(r["soft_S"], locals=loc)
    # S = (1/3)[ln(2K/mu) - 5/6]: transverse -1, longitudinal + scalar +1/6
    assert sp.expand(S - (lnK + sp.log(2) - lnmu - sp.Rational(5, 6)) / 3) == 0
    assert sp.sympify(r["soft_longitudinal_plus_scalar"]) == sp.Rational(1, 18)
    R2 = sp.sympify(r["R2"], locals=loc)
    assert sp.expand(R2 - (sp.Rational(5, 18) - sp.log(2) / 3 - lnLam / 3)) == 0
    assert not R2.has(lnmu) and not R2.has(lnK)
    assert {k: sp.sympify(v) for k, v in r["negative_controls"].items()} == {
        "transverse_only_soft_part": sp.Rational(1, 18), "no_F2/4_in_the_vertex": sp.Rational(-1, 8)}


def test_comparison_reproduced(tmp_path):
    mod = load("compare_d10_r2")
    assert mod.main(tmp_path) == 0
    assert (tmp_path / "compare_d10_r2.json").read_text() == (W5 / "compare_d10_r2.json").read_text()
    assert (tmp_path / "compare_d10_r2_output.txt").read_text() == (W5 / "compare_d10_r2_output.txt").read_text()
    c = json.loads((W5 / "compare_d10_r2.json").read_text())
    assert c["all_checks_pass"] and c["rows"][0]["equal"] and c["rows"][1]["equal"]


def test_w_integral_rules_and_a_failing_case():
    mod = load("d10_r2_hydrogen")
    mp.mp.dps = 40
    m = mp.mpf("1e-10")
    for p, j in ((1, 1), (3, 2), (5, 3), (4, 1), (2, 0)):
        num = mp.quad(lambda t: t**p / (t**2 + (1 - t) * m**2) ** j, [0, m, 10 * m, mp.mpf("1e-3"), 1])
        rule = mod.w_int(p, j).subs(mod.lnmu, sp.log(sp.Float("1e-10", 50)))
        assert abs(num - mp.mpf(sp.N(rule, 40))) < 1e-8
    num = mp.quad(lambda t: t**2 * mp.log(t**2 + (1 - t) * m**2), [0, m, 10 * m, 1])
    assert abs(num - mp.mpf(sp.N(mod.w_log_int(2), 40))) < 1e-8
    with pytest.raises(ValueError):
        mod.w_int(1, 2)  # power-divergent: the script must stop


def test_longitudinal_scalar_kernel_and_wrong_sign():
    mod = load("d10_r2_hydrogen")
    ok_identity, ok_mu0, wrong_fails, ok_poly = mod.gauge_checks()
    assert ok_identity and ok_mu0 and wrong_fails and ok_poly
    assert mod.matrix_model_checks()


@pytest.mark.slow
def test_rerun_reproduces_committed_files(tmp_path):
    subprocess.run([sys.executable, str(W5 / "d10_r2_hydrogen.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True, env=dict(os.environ, PYTHONHASHSEED="7"))
    for f in ("d10_r2_hydrogen.json", "d10_r2_hydrogen_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f


def test_preview_committed_and_SE16_identities():
    """d10_r2_ee_preview.py: H_9's and the tail's sigma1.sigma2 q^2 coefficients both carry 2/d, so SE16's O(eps)
    parts cancel; with H_9 at photon mass from D6's kernel and one assumption (B, not derived), the preview gives
    D7's block constant."""
    p = json.loads((W5 / "d10_r2_ee_preview.json").read_text())
    assert p["all_checks_pass"] and p["preview_equal"] and len(p["assumptions_not_derived"]) == 1
    assert p["checks"]["A_from_D6_kernel"]
    assert p["SE16_parts"] == {"E_L": "2/27", "H_9": "-2/27"}
    eps = sp.Symbol("epsilon")
    d1 = json.loads((W5 / "d1_form_factors.json").read_text())
    F1p = sp.sympify(d1["exact_in_eps"]["F1"]["Q^1"], locals={"epsilon": eps})
    F2p = sp.sympify(d1["exact_in_eps"]["F2"]["Q^1"], locals={"epsilon": eps})
    H9 = sp.sympify(json.loads((W5 / "d6_e9_e11.json").read_text())["H9_exact"]["sigma1.sigma2 q^2"],
                    locals={"epsilon": eps})
    assert sp.simplify(H9 - 2 / (3 - 2 * eps) * (F1p + F2p)) == 0


@pytest.mark.slow
def test_preview_rerun_reproduces_committed_files(tmp_path):
    subprocess.run([sys.executable, str(W5 / "d10_r2_ee_preview.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True, env=dict(os.environ, PYTHONHASHSEED="11"))
    for f in ("d10_r2_ee_preview.json", "d10_r2_ee_preview_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f


def test_step2_ss_block_rerun_and_values(tmp_path):
    """d10_r2_ss_block.py (step 2): the sigma1.sigma2 q^2 block in R2 equals D7's; a rerun reproduces both files."""
    mod = load("d10_r2_ss_block")
    assert mod.main(tmp_path) == 0
    for f in ("d10_r2_ss_block.json", "d10_r2_ss_block_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f
    r = json.loads((W5 / "d10_r2_ss_block.json").read_text())
    assert r["all_checks_pass"] and r["R2_equals_D7"]
    lnLam = sp.Symbol("ln_Lambda")
    assert sp.expand(sp.sympify(r["R2_block"], locals={"ln_Lambda": lnLam})
                     - (sp.Rational(43, 216) - sp.Rational(2, 9) * (sp.log(2) + lnLam))) == 0
    assert sp.sympify(r["B2_tail_minus_soft"], locals={"Lambda": sp.Symbol("Lambda", positive=True)}) == \
        -sp.Symbol("Lambda", positive=True) ** 2 / 2



def test_step3_targets_committed_values():
    """d10_r2_step3_targets.json: H_9's P1.P2 and q^2 rows carry no 1/d; only E_L3 has an O(eps) term in those blocks;
    the soft region R2 needs for each block is c0 S + delta, with delta = minus that term."""
    r = json.loads((W5 / "d10_r2_step3_targets.json").read_text())
    assert r["all_checks_pass"] and r["F1pp_factor"] == [2] and len(r["checks"]) == 17
    parts = r["E_L_parts"]
    assert parts["P1.P2"]["E_L3"]["O(eps)_term_c1/6"] == "-4/5"
    assert parts["q^2"]["E_L3"]["O(eps)_term_c1/6"] == "-4/75"
    assert parts["s1s2 q^2"]["H_L1"]["O(eps)_term_c1/6"] == "2/27"
    assert r["P1P2"]["c0"] == "8" and r["P1P2"]["delta"] == "4/5"
    assert r["q2"]["c0"] == "16/5" and r["q2"]["delta"] == "4/75"
    lnmu = sp.Symbol("ln_mu")
    v = r["vertex_through_Q2_mu"]
    assert sp.expand(sp.sympify(v["F1"]["2"], locals={"ln_mu": lnmu}) - (-lnmu / 20 - sp.Rational(11, 240))) == 0
    assert v["F2"]["2"] == "1/60"
    # each part's O(eps) term from the stored numbers by D4's rule (finite - (5/3) x lnLambda_eps coefficient)
    for blk, part, val in (("P1.P2", "E_L3", "-4/5"), ("q^2", "E_L3", "-4/75"), ("q^2", "H_L1", "0")):
        e = parts[blk][part]
        assert sp.Rational(e["finite"]) - sp.Rational(5, 3) * sp.Rational(e["lnLambda_eps"]) == sp.Rational(val)


@pytest.mark.slow
def test_step3_targets_rerun_reproduces_committed_files(tmp_path):
    """A rerun of d10_r2_step3_targets.py (about 90 s: step 1's vertex through Q^2) under another hash seed."""
    subprocess.run([sys.executable, str(W5 / "d10_r2_step3_targets.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True, env=dict(os.environ, PYTHONHASHSEED="13"))
    for f in ("d10_r2_step3_targets.json", "d10_r2_step3_targets_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f


def test_step3a_l3_soft_committed_values():
    """d10_r2_l3_soft.json (step 3a): E_L3's soft region at photon mass gives, beyond c0 S, exactly run 27's targets
    (4/5 for P1.P2, 4/75 for q^2). Rechecked here from the stored word coefficients: for S1, S2 and W the constant
    beyond c_W(3) S, -c_W(3)/6 + l_W/5, is minus the d-dimensional O(eps) term of D4's c_W(d); word A has a gap."""
    r = json.loads((W5 / "d10_r2_l3_soft.json").read_text())
    t = json.loads((W5 / "d10_r2_step3_targets.json").read_text())
    assert r["all_checks_pass"] and all(r["checks"].values()) and len(r["checks"]) == 36
    assert r["blocks"]["P1.P2"]["delta_E_L3"] == t["P1P2"]["delta"] == "4/5"
    assert r["blocks"]["q^2"]["delta_E_L3"] == t["q2"]["delta"] == "4/75"
    assert r["H_L1_plus_H_L2_soft_required"] == {"P1.P2": "16", "q^2": "4"}
    assert r["A_word_gap"] == "-1/3"
    d, eps = sp.Symbol("d"), sp.Symbol("epsilon")
    cd = {"S1": 2 * d / ((d - 1) * (d + 2)), "S2": -2 / ((d - 1) * (d + 2)), "W": 2 / (d + 2), "A": sp.Integer(3)}
    ls = r["longitudinal_scalar_n5_word_coefficients"]
    ct = r["transverse_word_coefficients_d3"]
    assert r["longitudinal_scalar_n5_integral"] == "1/5"
    for w in ("S1", "S2", "W", "A"):
        c3 = cd[w].subs(d, 3)
        assert sp.Rational(ct[w]) * 3 == c3
        beyond = -c3 / 6 + sp.Rational(ls[w]) / 5
        c1_6 = sp.diff(cd[w].subs(d, 3 - 2 * eps), eps).subs(eps, 0) / 6
        assert sp.simplify(beyond + c1_6) == (sp.Rational(-1, 3) if w == "A" else 0), w
    # the two k integrals by quadrature: int_0^1 k^4/omega^5 = ln(2/mu) - 4/3 and int mu^2 k^4/omega^7 = 1/5
    m = mp.mpf("1e-7")
    pts = [0] + [m * 10**j for j in range(0, 8)]
    i1 = mp.quad(lambda k: k**4 / (k**2 + m**2) ** mp.mpf(2.5), pts)
    i2 = mp.quad(lambda k: m**2 * k**4 / (k**2 + m**2) ** mp.mpf(3.5), pts)
    assert abs(i1 - (mp.log(2 / m) - mp.mpf(4) / 3)) < 1e-10 and abs(i2 - mp.mpf(1) / 5) < 1e-10


def test_step3a_word_functions():
    """The longitudinal + scalar words: no word keeps X first or last; the n = 3, k^2 word is step 1's <Pk X Pk>
    (1/3 pXp); the n = 5, k^4 words are E_L3's, with the recoil c = k^2/2 in five places of P X X P."""
    m = load("d10_r2_l3_soft")
    assert m.check_word_enumeration(4)
    assert all(wd[0] != "X" and wd[-1] != "X" for (wd, nc) in m.ls_words(5))
    assert m.ls_words(5)[(("P", "X", "X", "P"), 1)] == 5
    op3, op5 = m.ls_operator(3), m.ls_operator(5)
    assert op3[("pXp", 2)] == sp.Rational(1, 3)
    assert {key: v for key, v in op5.items() if key[1] == 4} == {
        ("A", 4): sp.Rational(5, 6), ("S1", 4): sp.Rational(2, 15), ("S2", 4): sp.Rational(1, 15),
        ("W1", 4): sp.Rational(1, 5), ("W2", 4): sp.Rational(1, 5)}
    assert m.contract_word(("P", "P", "X", "P", "P")) == {"S2": sp.Rational(1, 15), "S1": sp.Rational(2, 15)}


@pytest.mark.slow
def test_step3a_l3_soft_rerun_reproduces_committed_files(tmp_path):
    """A rerun of d10_r2_l3_soft.py (about a minute) under another hash seed."""
    subprocess.run([sys.executable, str(W5 / "d10_r2_l3_soft.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True, env=dict(os.environ, PYTHONHASHSEED="29"))
    for f in ("d10_r2_l3_soft.json", "d10_r2_l3_soft_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f


def test_step3b_l12_soft_rerun_and_blocks(tmp_path):
    """d10_r2_l12_soft.py (step 3b, about 6 s) rerun under another hash seed: the soft regions of H_L1 and H_L2 are
    c0 S (the longitudinal photon couples to the full conserved current), and with step 3a the q^2 and P1.P2 blocks
    in R2 equal D7's; a longitudinal photon blind to dj would miss by c0(H_L2)/18."""
    subprocess.run([sys.executable, str(W5 / "d10_r2_l12_soft.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True, env=dict(os.environ, PYTHONHASHSEED="31"))
    for f in ("d10_r2_l12_soft.json", "d10_r2_l12_soft_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f
    r = json.loads((W5 / "d10_r2_l12_soft.json").read_text())
    assert r["all_checks_pass"] and all(r["checks"].values()) and len(r["checks"]) == 15
    assert r["words_k2_surviving"] == ["D1 X D1"]
    assert all(v["D1_equals_k.v"] for v in r["bch"].values())
    lnL = sp.Symbol("ln_Lambda")
    for blk, c, lg in (("P1.P2", sp.Rational(83, 90), sp.Rational(8, 3)), ("q^2", sp.Rational(919, 1800),
                                                                         sp.Rational(16, 15))):
        b = r["blocks"][blk]
        R2 = sp.sympify(b["R2_block"], locals={"ln_Lambda": lnL})
        assert sp.simplify(R2 - (c - lg * (sp.log(2) + lnL))) == 0
        assert b["R2_block"] == b["D7_block"]
        assert sp.Rational(b["control_no_LS_for_H_L2_R2_minus_D7"]) == sp.Rational(b["c0_H_L2"]) / 18


def test_step4_dev_rows_rerun_and_values(tmp_path):
    """d10_r2_step4_dev.py (step 4, seconds) rerun under another hash seed: the dEV rows and p1 pi Z delta(r1) p1 in R2
    equal D7's; taking E_L3's soft region as c0 S (no per-word constant) misses pdp by -11/75."""
    subprocess.run([sys.executable, str(W5 / "d10_r2_step4_dev.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True, env=dict(os.environ, PYTHONHASHSEED="37"))
    for f in ("d10_r2_step4_dev.json", "d10_r2_step4_dev_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f
    r = json.loads((W5 / "d10_r2_step4_dev.json").read_text())
    assert r["all_checks_pass"] and all(r["checks"].values()) and len(r["checks"]) == 19
    assert r["R2"] == r["D7"]
    lnL = sp.Symbol("ln_Lambda")
    pdp = sp.sympify(r["R2"]["pdp"], locals={"ln_Lambda": lnL})
    dev = sp.sympify(r["R2"]["dEV"], locals={"ln_Lambda": lnL})
    assert sp.simplify(pdp - (sp.Rational(779, 1800) - sp.Rational(11, 15) * (sp.log(2) + lnL))) == 0
    assert sp.simplify(dev - (-sp.Rational(509, 900) + sp.Rational(22, 15) * (sp.log(2) + lnL))) == 0
    assert r["H10_d"] == {"pole": "-11/30", "finite": "-13/40"} and r["control_E_L3_soft_as_c0S_pdp"] == "-11/75"
