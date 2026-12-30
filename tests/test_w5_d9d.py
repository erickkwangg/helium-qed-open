"""Tests of W5 run 18, stage D9 part 4: E_SE's first-order part for helium triplet states in PYP21's Q basis, from
our own pieces (helium/w5/d9_se_qbasis.py), and its comparison with PYP21's printed E_SE without the coefficient
E_2 reaches (helium/w5/compare_d9d.py); and stage D9 part 4b: PYP21's identity (ident) derived
(helium/w5/d9_ident.py), compared with the printed identity (helium/w5/compare_d9e.py)."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import compare_d9d  # noqa: E402
import compare_d9e  # noqa: E402

W5_FILES = ["d9_se_qbasis.py", "compare_d9d.py", "d7_sum.json", "d7_coord.json", "d7_matching.json"]
LOC = {"Z": sp.Symbol("Z"), "E0": sp.Symbol("E0"), "Q7": sp.Symbol("Q7"), "LP": sp.Symbol("LP"),
       "h2": sp.Symbol("h2"), "lnlambda": sp.Symbol("lnlambda"), "pi": sp.pi, "log": sp.log, "zeta": sp.zeta}


def _layout(tmp_path):
    """The folder layout the two scripts expect (ROOT = helium/w5/../..), with copies of their inputs."""
    w5 = tmp_path / "helium" / "w5"
    w5.mkdir(parents=True)
    for name in W5_FILES:
        shutil.copy(W5 / name, w5 / name)
    for sub, name in (("h5", "assemble_h5.json"), ("c0", "formulas.py")):
        d = tmp_path / "helium" / "checks" / sub
        d.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / "helium" / "checks" / sub / name, d / name)
    return w5


def _run(work, script, *args):
    return subprocess.run([sys.executable, str(work / script), *args], capture_output=True, text=True, cwd=work)


def test_stored_output_passes_its_checks():
    ours = json.loads((W5 / "d9_se_qbasis.json").read_text())
    assert ours["all_checks_pass"]
    assert len(ours["checks"]) == 10 and all(c["pass"] for c in ours["checks"])
    assert ours["chi0"] == "1/6" and ours["sigma1ij_sigma2ij_triplet"] == 2
    for st in ("2^3S", "2^3P"):
        r = ours["identity_ident"]["numerical_check_estimate"][st]
        assert abs(r["difference"]) <= r["u_sum"]


def test_scripts_reproduce_stored_output(tmp_path):
    work = _layout(tmp_path)
    out = _run(work, "d9_se_qbasis.py")
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "d9_se_qbasis.json").read_text()) == json.loads((W5 / "d9_se_qbasis.json").read_text())
    assert out.stdout == (W5 / "d9_se_qbasis_output.txt").read_text()
    out = _run(work, "compare_d9d.py")
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "compare_d9d.json").read_text())["rows"] == json.loads((W5 / "compare_d9d.json").read_text())["rows"]


def test_comparison_result_and_E2_never_compared():
    res = json.loads((W5 / "compare_d9d.json").read_text())
    assert res["compared"] == res["equal"] == 48
    assert res["same_operator_set"]
    assert res["transcription_equals_C0"] == {"SE_FIRST": True, "SE_SEC S_HR coefficient": True}
    assert res["source_check"]["missing"] == [] and res["source_check"]["n_fragments"] == 40
    skipped = [(r["key"], r["part"]) for r in res["rows"] if r["verdict"] == "not compared"]
    assert skipped == [("Q10", "constant")]
    for r in res["rows"]:
        if r["verdict"] != "not compared":
            assert "h2" not in r["ours"] and "h2" not in r["printed"]


def test_h2_only_in_Q10_and_the_two_forms_differ_by_the_identity():
    ours = json.loads((W5 / "d9_se_qbasis.json").read_text())
    own = {k: sp.sympify(v, locals=LOC) for k, v in ours["coefficients_own_form"].items()}
    paper = {k: sp.sympify(v, locals=LOC) for k, v in ours["coefficients_paper_basis"].items()}
    h2, Z = LOC["h2"], LOC["Z"]
    for form in (own, paper):
        for k, v in form.items():
            assert (sp.expand(v).coeff(h2) == -1) if k == "Q10" else not v.has(h2), k
    c64 = own["Q64"]
    assert c64 == sp.Rational(1, 15) and "Q64" not in paper
    expect = dict(own)
    expect.pop("Q64")
    expect["Q6T"] += c64 / 6
    expect["Q18"] += c64 * Z / 2
    expect["Q10"] -= c64 / 2
    assert set(expect) == set(paper)
    assert all(sp.expand(expect[k] - paper[k]) == 0 for k in paper)


def test_a_changed_block_is_caught_by_the_comparison(tmp_path):
    """Negative control: with E_SE^A's N1.F constant changed, the derivation still passes its own checks, and the
    comparison reports Q18's constant as different (and only it)."""
    work = _layout(tmp_path)
    d = json.loads((work / "d7_sum.json").read_text())
    d["E_SE_A"]["N1.F"]["constant"] = "-2*chi0 - 470/360"
    (work / "d7_sum.json").write_text(json.dumps(d))
    out = _run(work, "d9_se_qbasis.py")
    assert out.returncode == 0, out.stdout + out.stderr
    out = _run(work, "compare_d9d.py")
    assert out.returncode != 0
    res = json.loads((work / "compare_d9d.json").read_text())
    assert [(r["key"], r["part"]) for r in res["rows"] if r["verdict"] == "DIFFERENT"] == [("Q18", "constant")]


def test_the_identity_check_fails_on_a_wrong_expectation_value(tmp_path):
    """Negative control: with our 2^3P value of Q64 moved by 1e-5, the numerical check of the identity fails and the
    derivation exits with an error."""
    work = _layout(tmp_path)
    h5 = work.parents[1] / "helium" / "checks" / "h5" / "assemble_h5.json"
    d = json.loads(h5.read_text())
    d["2^3P"]["operators"]["Q64"]["ours"] = d["2^3P"]["operators"]["Q64"]["ours"] + 1e-5
    h5.write_text(json.dumps(d))
    out = _run(work, "d9_se_qbasis.py")
    assert out.returncode != 0
    assert "[FAIL] identity (ident) on our 2^3P values" in out.stdout


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_d9d.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d9e.check_sources(os.environ["W5_SOURCES"]) == []


def test_part4b_stored_output():
    d = json.loads((W5 / "d9_ident.json").read_text())
    assert d["all_checks_pass"] and len(d["checks"]) == 18 and all(c["pass"] for c in d["checks"])
    res = json.loads((W5 / "compare_d9e.json").read_text())
    assert res["equal"] == res["n_rows"] == 3 and res["source_check_missing"] == []


def _layout4b(tmp_path):
    w5 = tmp_path / "w5"
    w5.mkdir()
    for name in ("d9_ident.py", "compare_d9e.py", "d9_ident.json", "d9_ident_output.txt"):
        shutil.copy(W5 / name, w5 / name)
    return w5


@pytest.mark.slow
def test_part4b_script_reproduces_stored_output(tmp_path):
    work = _layout4b(tmp_path)
    out = _run(work, "d9_ident.py")
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "d9_ident.json").read_text()) == json.loads((W5 / "d9_ident.json").read_text())
    assert out.stdout == (W5 / "d9_ident_output.txt").read_text()


def test_part4b_comparison_rerun_and_negative_control(tmp_path):
    """The comparison re-run in a copy gives the stored rows; with the solved form's 2 pi/3 changed to pi/3 in the
    derivation's output, it reports the p delta^3(r) p row as different and exits with an error."""
    work = _layout4b(tmp_path)
    out = _run(work, "compare_d9e.py")
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "compare_d9e.json").read_text())["rows"] == json.loads((W5 / "compare_d9e.json").read_text())["rows"]
    txt = (work / "d9_ident_output.txt").read_text()
    assert "   Q64 = A/2 + 2*pi*D/3" in txt
    (work / "d9_ident_output.txt").write_text(txt.replace("   Q64 = A/2 + 2*pi*D/3", "   Q64 = A/2 + pi*D/3"))
    out = _run(work, "compare_d9e.py")
    assert out.returncode != 0
    rows = json.loads((work / "compare_d9e.json").read_text())["rows"]
    assert [r["term"] for r in rows if r["verdict"] == "DIFFERENT"] == ["p delta^3(r) p"]
