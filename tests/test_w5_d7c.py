"""Tests of W5 run 17, stage D7 part 3: E_SE's first-order sum from our own pieces, the cancellation of 1/eps
and d -> 3 (helium/w5/d7_sum.py), and its comparison with PYP21r's eq:setot:1 and eq:setot:2
(helium/w5/compare_d7c.py); and stage D7 part 4: the one-electron limit and the normalized difference
n^3 E(nS) - E(1S) (helium/w5/d7_hydrogen_diff.py), compared with PYP21r (compare_d7d.py) and with A61 from
CODATA22 and YPP19 (compare_d7e.py); and stage D7 part 5: delta by matching to F_H, and chi0 from delta's
independence of Z (helium/w5/d7_matching.py), compared with PYP21r (compare_d7f.py); and stage D7 part 6:
E_SE^B in coordinate space for triplet states (helium/w5/d7_coord.py), compared with PYP21r's SE:coord without
the coefficients E_2 reaches (compare_d7g.py)."""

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

import compare_d7c  # noqa: E402
import compare_d7d  # noqa: E402
import compare_d7f  # noqa: E402
import compare_d7g  # noqa: E402
import d7_coord  # noqa: E402

R = sp.Rational
INPUTS = ["d3_second_order.json", "d3_x3.json", "d4_l3.json", "d5_middle_energy.json", "d5_m1_exact.json",
          "d6_e9_e11.json", "d6_e14.json", "d6_e1_e16.json", "d6_e5_e6.json", "d4_l2c.json"]


def _workdir(tmp_path, scripts=("d7_sum.py",)):
    work = tmp_path / "w5"
    work.mkdir()
    for name in list(scripts) + INPUTS:
        shutil.copy(W5 / name, work / name)
    return work


def _run(work, script="d7_sum.py", *args):
    return subprocess.run([sys.executable, str(work / script), *args], capture_output=True, text=True, cwd=work)


def test_stored_output_passes_its_checks():
    ours = json.loads((W5 / "d7_sum.json").read_text())
    assert ours["all_checks_pass"]
    assert all(c["pass"] for c in ours["checks"])
    assert len(ours["checks"]) == 59
    assert ours["chi_m1_from_each_block"] == {"A: Z^2/r1^4": ["-1/3"], "A: N1.F": ["-1/3"], "B: piq": ["-1/3"]}
    assert ours["chi_m1_required"] == "-1/3"


def test_script_reproduces_stored_output(tmp_path):
    work = _workdir(tmp_path)
    out = _run(work)
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "d7_sum.json").read_text()) == json.loads((W5 / "d7_sum.json").read_text())
    assert out.stdout == (W5 / "d7_sum_output.txt").read_text()


def test_poles_before_chi_are_linear_in_chi_pole():
    """Without chi's pole, the three blocks that contain chi have the poles that chi must cancel, and every
    other block's pole is already zero."""
    ours = json.loads((W5 / "d7_sum.json").read_text())
    chim = sp.Symbol("chi_m1")
    for blk, p in ours["poles_by_block_before_chi"].items():
        p = sp.sympify(p)
        if blk in ours["chi_m1_from_each_block"]:
            assert p.has(chim) and sp.expand(p.subs(chim, R(-1, 3))) == 0
            assert sp.expand(p.subs(chim, 0)) != 0
        else:
            assert p == 0, blk


def test_a_changed_low_energy_pole_breaks_the_cancellation(tmp_path):
    """Negative control: E_L's lnLambda_eps coefficient of [(Z alpha)^2/r1^4]_eps changed from 1/3 to 1/2 makes
    the chi poles disagree between blocks, and the script stops."""
    work = _workdir(tmp_path)
    d = json.loads((work / "d4_l3.json").read_text())
    assert d["H_L"]["en"]["NN"]["lnLambda_eps"] == "1/3"
    d["H_L"]["en"]["NN"]["lnLambda_eps"] = "1/2"
    (work / "d4_l3.json").write_text(json.dumps(d))
    out = _run(work)
    assert out.returncode != 0
    res = json.loads((work / "d7_sum.json").read_text())
    assert not res["all_checks_pass"]
    assert res["chi_m1_from_each_block"]["A: Z^2/r1^4"] == ["-1/2"]


def test_a_changed_high_energy_pole_breaks_the_cancellation(tmp_path):
    """Negative control: H_9's P1.P2 coefficient without its pole leaves a 1/eps in E_SE^B."""
    work = _workdir(tmp_path)
    d = json.loads((work / "d6_e9_e11.json").read_text())
    d["H9_exact"]["P1.P2"] = "1/2"
    (work / "d6_e9_e11.json").write_text(json.dumps(d))
    out = _run(work)
    assert out.returncode != 0
    res = json.loads((work / "d7_sum.json").read_text())
    assert res["poles_by_block_before_chi"]["B: P1.P2"] != "0"


def test_lambda_enters_only_through_lnLambda():
    ours = json.loads((W5 / "d7_sum.json").read_text())
    for part in ("E_SE_A", "E_SE_B"):
        for blk, v in ours[part].items():
            assert sp.expand(sp.sympify(v["lnlambda"]) + 2 * sp.sympify(v["L"])) == 0, blk


def test_symbols_left_open():
    """chi's finite part and E_2's coefficient stay symbols, in exactly the blocks they belong to."""
    ours = json.loads((W5 / "d7_sum.json").read_text())
    chi0, h2 = sp.symbols("chi0 h2")
    with_chi0 = {f"A: {k}" for k, v in ours["E_SE_A"].items() if sp.sympify(v["constant"]).has(chi0)}
    with_chi0 |= {f"B: {k}" for k, v in ours["E_SE_B"].items() if sp.sympify(v["constant"]).has(chi0)}
    assert with_chi0 == {"A: Z^2/r1^4", "A: N1.F", "B: piq"}
    with_h2 = {k for k, v in ours["E_SE_B"].items() if sp.sympify(v["constant"]).has(h2)}
    assert with_h2 == {"piq"}
    assert not any(sp.sympify(v["constant"]).has(h2) for v in ours["E_SE_A"].values())
    # chi enters as chi {(grad V)^2 + (1<->2)}: NN with 1, NF with -2, the q block with -2
    assert sp.sympify(ours["E_SE_A"]["Z^2/r1^4"]["constant"]).coeff(chi0) == 1
    assert sp.sympify(ours["E_SE_A"]["N1.F"]["constant"]).coeff(chi0) == -2
    assert sp.sympify(ours["E_SE_B"]["piq"]["constant"]).coeff(chi0) == -2
    assert sp.sympify(ours["E_SE_B"]["piq"]["constant"]).coeff(h2) == 1


def test_comparison_output():
    res = json.loads((W5 / "compare_d7c.json").read_text())
    assert res["n_equal"] == res["n_rows"] == 59
    assert res["source_check_missing"] == []
    assert any("contains E_2" in x for x in res["not_compared"])


def test_comparison_never_reads_the_q_constant():
    """The comparison has no row for the q block's spin-independent constant (it contains E_2)."""
    assert compare_d7c.PRINTED_B["piq"][0] is None
    res = json.loads((W5 / "compare_d7c.json").read_text())
    assert not any(r["row"] == "E_SE^B piq, constant" for r in res["rows"])


def test_comparison_detects_a_changed_coefficient(tmp_path):
    work = tmp_path / "w5"
    work.mkdir()
    shutil.copy(W5 / "compare_d7c.py", work / "compare_d7c.py")
    d = json.loads((W5 / "d7_sum.json").read_text())
    d["E_SE_B"]["q^2"]["constant"] = "919/1801"
    (work / "d7_sum.json").write_text(json.dumps(d))
    out = subprocess.run([sys.executable, str(work / "compare_d7c.py")], capture_output=True, text=True, cwd=work)
    assert out.returncode != 0
    assert "DIFFERENT E_SE^B q^2, constant" in out.stdout


PART4_INPUTS = ["d7_sum.json", "d7_hydrogen_shr.json", "d7_hydrogen_ops.json", "d3_x3.json"]


def _workdir4(tmp_path):
    work = tmp_path / "w5"
    work.mkdir()
    for name in ["d7_hydrogen_diff.py"] + PART4_INPUTS:
        shutil.copy(W5 / name, work / name)
    return work


def test_part4_stored_output_passes_its_checks():
    ours = json.loads((W5 / "d7_hydrogen_diff.json").read_text())
    assert ours["all_checks_pass"]
    assert len(ours["checks"]) == 16
    assert sorted(ours["normalized_difference"]) == ["2s", "3s", "4s", "5s"]


def test_part4_script_reproduces_stored_output(tmp_path):
    work = _workdir4(tmp_path)
    out = _run(work, "d7_hydrogen_diff.py")
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "d7_hydrogen_diff.json").read_text()) == json.loads((W5 / "d7_hydrogen_diff.json").read_text())
    assert out.stdout == (W5 / "d7_hydrogen_diff_output.txt").read_text()


def test_part4_detects_a_ln_Z_that_does_not_cancel(tmp_path):
    """Negative control: a 2s value of <Z^2/r^4> with a wrong ln Z coefficient leaves ln Z in the difference."""
    work = _workdir4(tmp_path)
    d = json.loads((work / "d7_hydrogen_ops.json").read_text())
    assert d["states"]["2s"]["Z^2/r^4"] == "Z**6*log(Z) - 3*Z**6/8"
    d["states"]["2s"]["Z^2/r^4"] = "2*Z**6*log(Z) - 3*Z**6/8"
    (work / "d7_hydrogen_ops.json").write_text(json.dumps(d))
    out = _run(work, "d7_hydrogen_diff.py")
    assert out.returncode != 0
    assert "[FAIL] n = 2: ln Z cancels" in out.stdout


def test_part4_comparisons_output():
    d = json.loads((W5 / "compare_d7d.json").read_text())
    assert d["n_equal"] == d["n_rows"] == 23
    assert d["source_check_missing"] == []
    e = json.loads((W5 / "compare_d7e.json").read_text())
    assert e["n_equal"] == e["n_rows"] == 8


def test_part4_A61_comparison_reproduced(tmp_path):
    """compare_d7e.py, re-run in a copy of the layout on the committed output, gives its committed result; with
    a changed L part it fails."""
    work = tmp_path / "helium" / "w5"
    work.mkdir(parents=True)
    shutil.copy(W5 / "compare_d7e.py", work / "compare_d7e.py")
    shutil.copy(W5 / "d7_hydrogen_diff.json", work / "d7_hydrogen_diff.json")
    c8dir = tmp_path / "helium" / "checks" / "c8"
    c8dir.mkdir(parents=True)
    shutil.copy(ROOT / "helium" / "checks" / "c8" / "c8_hydrogenic.py", c8dir / "c8_hydrogenic.py")
    out = subprocess.run([sys.executable, str(work / "compare_d7e.py")], capture_output=True, text=True, cwd=tmp_path)
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "compare_d7e.json").read_text()) == json.loads((W5 / "compare_d7e.json").read_text())
    assert out.stdout == (W5 / "compare_d7e_output.txt").read_text()
    d = json.loads((W5 / "d7_hydrogen_diff.json").read_text())
    d["normalized_difference"]["3s"]["L"] = "983/405 - 2*log(2)"
    (work / "d7_hydrogen_diff.json").write_text(json.dumps(d))
    out = subprocess.run([sys.executable, str(work / "compare_d7e.py")], capture_output=True, text=True, cwd=tmp_path)
    assert out.returncode != 0
    assert "DIFFERENT n = 3" in out.stdout


def test_part4_printed_difference_formula():
    """The transcription of eq. hydrogen:diff gives 0 at n = 1, as a normalized difference must."""
    c, l_ = compare_d7d.printed_diff(1)
    assert sp.simplify(c) == 0 and sp.simplify(l_) == 0


def _layout5(tmp_path):
    """A copy of the folders d7_matching.py and compare_d7f.py expect (helium/w5 and helium/checks/c8)."""
    work = tmp_path / "helium" / "w5"
    work.mkdir(parents=True)
    for name in ("d7_matching.py", "compare_d7f.py", "d7_hydrogen_diff.json"):
        shutil.copy(W5 / name, work / name)
    c8dir = tmp_path / "helium" / "checks" / "c8"
    c8dir.mkdir(parents=True)
    shutil.copy(ROOT / "helium" / "checks" / "c8" / "c8_hydrogenic.py", c8dir / "c8_hydrogenic.py")
    return work


def test_part5_stored_output():
    ours = json.loads((W5 / "d7_matching.json").read_text())
    assert ours["all_checks_pass"]
    assert len(ours["checks"]) == 7
    assert ours["chi0"] == "1/6"
    res = json.loads((W5 / "compare_d7f.json").read_text())
    assert res["n_equal"] == res["n_rows"] == 5
    assert res["source_check_missing"] == []


def test_part5_scripts_reproduce_stored_output(tmp_path):
    work = _layout5(tmp_path)
    out = subprocess.run([sys.executable, str(work / "d7_matching.py")], capture_output=True, text=True, cwd=tmp_path)
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "d7_matching.json").read_text()) == json.loads((W5 / "d7_matching.json").read_text())
    assert out.stdout == (W5 / "d7_matching_output.txt").read_text()
    out = subprocess.run([sys.executable, str(work / "compare_d7f.py")], capture_output=True, text=True, cwd=tmp_path)
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "compare_d7f.json").read_text())["rows"] == json.loads((W5 / "compare_d7f.json").read_text())["rows"]


def test_part5_a_wrong_r4_L_coefficient_leaves_ln_Lambda_ln_Z(tmp_path):
    """Negative control: with [Z^2/r^4]'s L coefficient 1/4 changed to 1/3 in the 1S value, the ln(Lambda) ln Z
    terms of the matching no longer cancel, and the script stops."""
    work = _layout5(tmp_path)
    d = json.loads((work / "d7_hydrogen_diff.json").read_text())
    e = sp.sympify(d["per_state_without_delta_over_Z6_times_pi"]["1s"])
    # <Z^2/r^4>_1s / Z^6 = 8 (ln 2Z - 1): add (1/3 - 1/4) L and its ln(lambda) partner to its coefficient
    e = e + sp.Rational(1, 12) * (sp.Symbol("L") - 2 * sp.Symbol("lnlambda")) * 8 * (sp.log(2 * sp.Symbol("Z", positive=True)) - 1)
    d["per_state_without_delta_over_Z6_times_pi"]["1s"] = str(e)
    (work / "d7_hydrogen_diff.json").write_text(json.dumps(d))
    out = subprocess.run([sys.executable, str(work / "d7_matching.py")], capture_output=True, text=True, cwd=tmp_path)
    assert out.returncode != 0
    assert "[FAIL] the ln(Lambda) ln Z term cancels" in out.stdout


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_d7c.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d7d.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d7f.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d7g.check_sources(os.environ["W5_SOURCES"]) == []


def _layout6(tmp_path):
    work = tmp_path / "w5"
    work.mkdir()
    for name in ("d7_coord.py", "compare_d7g.py", "d7_sum.json", "d7_matching.json"):
        shutil.copy(W5 / name, work / name)
    return work


def test_part6_stored_output():
    ours = json.loads((W5 / "d7_coord.json").read_text())
    assert ours["all_checks_pass"]
    assert len(ours["checks"]) == 13 and all(c["pass"] for c in ours["checks"])
    assert ours["chi0_used"] == "1/6"
    res = json.loads((W5 / "compare_d7g.json").read_text())
    assert res["n_equal"] == res["n_rows"] == 6
    assert res["source_check_missing"] == []


def test_part6_scripts_reproduce_stored_output(tmp_path):
    work = _layout6(tmp_path)
    out = _run(work, "d7_coord.py")
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "d7_coord.json").read_text()) == json.loads((W5 / "d7_coord.json").read_text())
    assert out.stdout == (W5 / "d7_coord_output.txt").read_text()
    out = _run(work, "compare_d7g.py")
    assert out.returncode == 0, out.stdout + out.stderr
    assert json.loads((work / "compare_d7g.json").read_text())["rows"] == json.loads((W5 / "compare_d7g.json").read_text())["rows"]


def test_part6_transforms_exact():
    ok_coul, ok_r2, ok_r4, ok_lnr4, c4, d4 = d7_coord.power_formula()
    assert ok_coul and ok_r2 and ok_r4 and ok_lnr4
    assert d7_coord.tensor_transform_check()


def test_part6_E2_only_in_the_r4_coefficient_and_never_compared():
    ours = json.loads((W5 / "d7_coord.json").read_text())["operators"]
    h2 = sp.Symbol("h2")
    for k, v in ours.items():
        e = sp.sympify(v, locals={"h2": h2})
        assert (e.coeff(h2) == -1 / sp.pi) if k == "1/r^4" else not e.has(h2), k
    res = json.loads((W5 / "compare_d7g.json").read_text())
    assert [r["row"] for r in res["rows"]] == [
        "p delta^3(r) p", "P^i P^j (delta^ij r^2 - 3 r^i r^j)/r^5", "p^i (delta^ij r^2 - 3 r^i r^j)/r^5 p^j",
        "ln r/r^4", "1/r^4: the ln(alpha^-2) coefficient", "1/r^4: the gamma coefficient"]
    assert not any("h2" in r["ours"] or "h2" in r["printed"] for r in res["rows"])


def test_part6_comparison_detects_a_changed_kernel(tmp_path):
    """Negative control: with the (P1.q)(P2.q)/q^2 coefficient -4/15 changed to -4/17, the derivation still passes its
    own checks, and the comparison reports the two tensor rows and p delta^3(r) p as different."""
    work = _layout6(tmp_path)
    d = json.loads((work / "d7_sum.json").read_text())
    d["E_SE_B"]["(P1.q)(P2.q)/q^2"]["constant"] = "-4/17"
    (work / "d7_sum.json").write_text(json.dumps(d))
    out = _run(work, "d7_coord.py")
    assert out.returncode == 0, out.stdout + out.stderr
    out = _run(work, "compare_d7g.py")
    assert out.returncode != 0
    for row in ("p delta^3(r) p", "P^i P^j (delta^ij", "p^i (delta^ij"):
        assert f"DIFFERENT {row}" in out.stdout
