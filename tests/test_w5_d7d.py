"""Tests of W5 run 19, stage D7 part 7: the cutoff lambda cancels with our own E_SE coefficients (C1's row 8, with the
pure delta terms and delta's ln Lambda; helium/w5/d7_lambda.py), and its comparison with PYP21r's appendix app:lambda
(helium/w5/compare_d7h.py); and the comparison of stage D7 part 4's normalized nS difference with JCP05
(helium/w5/compare_d7i.py). The scripts run in a temporary copy of the folder layout, so no committed file is
rewritten."""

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
C1 = ROOT / "helium" / "checks" / "c1"
sys.path.insert(0, str(W5))
sys.path.insert(0, str(C1))

import c1_lambda as c1  # noqa: E402
import compare_d7h  # noqa: E402
import compare_d7i  # noqa: E402
import d7_lambda  # noqa: E402

R = sp.Rational
W5_FILES = ["d7_lambda.py", "compare_d7h.py", "compare_d7i.py", "d7_sum.json", "d7_matching.json", "d7_lambda.json",
            "d7_hydrogen_diff.json"]


def _layout(tmp_path):
    """tmp/helium/w5 and tmp/helium/checks/c1, as the scripts expect (HERE.parents[1] / 'helium' / 'checks' / 'c1')."""
    w5 = tmp_path / "helium" / "w5"
    c1dir = tmp_path / "helium" / "checks" / "c1"
    w5.mkdir(parents=True)
    c1dir.mkdir(parents=True)
    for name in W5_FILES:
        shutil.copy(W5 / name, w5 / name)
    shutil.copy(C1 / "c1_lambda.py", c1dir / "c1_lambda.py")
    c8dir = tmp_path / "helium" / "checks" / "c8"
    c8dir.mkdir(parents=True)
    shutil.copy(ROOT / "helium" / "checks" / "c8" / "c8_hydrogenic.py", c8dir / "c8_hydrogenic.py")
    return w5


def _run(work, script, *args):
    return subprocess.run([sys.executable, str(work / script), *args], capture_output=True, text=True, cwd=work)


def test_stored_output_passes_its_checks():
    res = json.loads((W5 / "d7_lambda.json").read_text())
    assert res["all_checks_pass"]
    assert len(res["checks"]) == 15 and all(c["pass"] for c in res["checks"])
    assert res["lnlambda_total"] == "0" and res["ln2lambda_total"] == "0"
    assert len(res["lnlambda_table"]) == 23 and all(row["sum"] == "0" for row in res["lnlambda_table"])
    assert res["delta_ln2lambda_coefficient"] == "1"
    assert sp.simplify(sp.sympify(res["delta_lnlambda_coefficient"]) - (R(-18, 5) - R(10, 3) * sp.log(2))) == 0


def test_every_block_is_mapped_and_the_sum_vanishes_in_memory():
    d7, m = d7_lambda.load_inputs()
    assert set(d7["E_SE_A"]) == set(d7_lambda.MAP_A) and set(d7["E_SE_B"]) == set(d7_lambda.MAP_B)
    parts, total, ln2, ln2_total, ours, (d2, d1) = d7_lambda.assemble(d7, m)
    assert total == 0 and sp.simplify(ln2_total) == 0
    # the pure delta row: E_L's Z^2(-12/5 + 10/3 ln 2)/pi, the identity's 6 Z^2/pi and delta's part add to 0
    pure = {k: sp.simplify(v.coeff(c1.dpure)) for k, v in parts.items()}
    Z, pi, ln2c = c1.Z, sp.pi, sp.log(2)
    assert sp.simplify(pure["E_L (YPP18)"] - Z**2 * (R(-12, 5) + R(10, 3) * ln2c) / pi) == 0
    assert sp.simplify(pure["Z^2/r1^4 identity"] - 6 * Z**2 / pi) == 0
    assert sp.simplify(pure["E_SE: delta (ours)"] - Z**2 * (R(-18, 5) - R(10, 3) * ln2c) / pi) == 0
    assert pure["E_SE (ours, without delta)"] == 0 and pure["E_exch (PYP20)"] == 0


def test_negative_controls_in_memory():
    d7, m = d7_lambda.load_inputs()
    _, t_pp, _, _, _, _ = d7_lambda.assemble(d7, m, shift=("P1.P2", R(1, 3)))
    assert d7_lambda.nonzero_rows(t_pp) == [str(c1.PP)]
    _, t_so, _, _, _, _ = d7_lambda.assemble(d7, m, shift=("S_HR = <H_R' G' H_R> (total)", R(1)))
    assert d7_lambda.nonzero_rows(t_so) == [str(c1.SO)]
    _, _, _, ln2_bad, _, _ = d7_lambda.assemble(d7, m, ln2_coeff=0)
    assert sp.simplify(ln2_bad) != 0
    _, t_c, _, _, _, _ = d7_lambda.assemble(d7, m, keep_identity_delta=False)
    assert d7_lambda.nonzero_rows(t_c) == [str(c1.dpure)]


def test_stored_comparison():
    res = json.loads((W5 / "compare_d7h.json").read_text())
    assert res["rows_equal"] == res["rows_total"] == 22
    assert res["whole_D1_equal"] and res["input_equals_stored"]
    assert res["reading_line_2699"]["delta_dropped_sum"] == "0"
    assert len(res["reading_line_2699"]["Y1_dropped_operators_left"]) == 3


def test_comparison_reproduces_stored_output(tmp_path):
    work = _layout(tmp_path)
    out = _run(work, "compare_d7h.py")
    assert out.returncode == 0, out.stdout + out.stderr
    assert "22 of 22 rows equal" in out.stdout
    assert json.loads((work / "compare_d7h.json").read_text()) == json.loads((W5 / "compare_d7h.json").read_text())


@pytest.mark.slow
def test_script_reproduces_stored_output(tmp_path):
    work = _layout(tmp_path)
    out = _run(work, "d7_lambda.py")
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "d7_lambda.json").read_text()) == json.loads((W5 / "d7_lambda.json").read_text())
    assert out.stdout == (W5 / "d7_lambda_output.txt").read_text()


@pytest.mark.slow
def test_changed_coefficient_fails_the_check_and_one_comparison_row(tmp_path):
    work = _layout(tmp_path)
    d7 = json.loads((work / "d7_sum.json").read_text())
    d7["E_SE_A"]["N1.F"]["lnlambda"] = "5/3"
    (work / "d7_sum.json").write_text(json.dumps(d7))
    assert _run(work, "d7_lambda.py").returncode == 1
    out = _run(work, "compare_d7h.py")
    assert out.returncode == 1
    rows = json.loads((work / "compare_d7h.json").read_text())["rows"]
    bad_a = [r["row"] for r in rows if r["row"].startswith("A:") and not r["equal"]]
    assert bad_a == ["A: Z r1.r/(r1^3 r^3)"]


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_d7h.check_sources(os.environ["W5_SOURCES"]) == []


def test_jcp05_formula_and_stored_comparison():
    res = json.loads((W5 / "compare_d7i.json").read_text())
    assert res["rows_equal"] == res["rows_total"] == 8 and res["lnlambda_is_minus_2_L"]
    assert res["chi0_ours"] == "1/6"
    assert res["chi0_solved_from_each_n"] == {"2": "1/6", "3": "1/6", "4": "1/6", "5": "1/6"}
    # the transcription at n = 2, by hand from the printed formula: gamma + Psi(2) - ln 2 = 1 - ln 2
    const, logc = compare_d7i.jcp05(2)
    l2 = sp.log(2)
    assert compare_d7i.same(const, -R(16087, 5400) + R(263, 120) - R(7583, 21600) + R(163, 30) * (1 - l2))
    assert compare_d7i.same(logc, -R(103, 45) + 2 - R(77, 180) + 4 * (1 - l2))


def test_jcp05_comparison_reproduces_and_fails_with_another_chi0(tmp_path):
    work = _layout(tmp_path)
    out = _run(work, "compare_d7i.py")
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "compare_d7i.json").read_text()) == json.loads((W5 / "compare_d7i.json").read_text())
    m = json.loads((work / "d7_matching.json").read_text())
    m["chi0"] = "1/5"
    (work / "d7_matching.json").write_text(json.dumps(m))
    bad = _run(work, "compare_d7i.py")
    assert bad.returncode == 1
    rows = json.loads((work / "compare_d7i.json").read_text())["rows"]
    assert [r["part"] for r in rows if not r["equal"]] == ["without the logarithm"] * 4


@pytest.mark.skipif(not (os.environ.get("W5_SOURCES")
                         and (Path(os.environ.get("W5_SOURCES", ".")) / "jcp05" / "nrqed4.tex").exists()),
                    reason="W5_SOURCES with jcp05/nrqed4.tex not set")
def test_jcp05_cited_source_lines():
    assert compare_d7i.check_sources(os.environ["W5_SOURCES"]) == []
