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
