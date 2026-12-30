"""Tests of W5 run 18, task step 5 part 2: rule S6's E_SE of 2^3S, 2^3P and He+ from our own pieces, with E_2 as a
symbol (helium/w5/s6_se.py), and its comparison with PYP21 Table 5 for He+ only (helium/w5/compare_s6.py).
No test rewrites a committed file: the values are recomputed in memory, and the dry run writes nothing."""

import json
import os
import subprocess
import sys
from pathlib import Path

import mpmath as mp
import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import compare_s6  # noqa: E402
import s5_vp_rad as s5  # noqa: E402
import s6_se  # noqa: E402


def _stored():
    return json.loads((W5 / "s6_values.json").read_text())


def test_stored_output_passes_its_guards():
    d = _stored()
    assert d["rule"] == "S6" and d["all_guards_pass"]
    assert all(d["guards"].values()) and len(d["guards"]) == 18
    assert set(d["values"]) == {"2^3S", "2^3P", "He+(1S)"}


def test_values_recomputed_in_memory():
    """A, B and He+ from the same functions and inputs, without writing any file."""
    d = _stored()
    d9 = json.loads((W5 / "d9_se_qbasis.json").read_text())
    const = s5.constants()
    A, B = s6_se.se_expression(d9, "own_form")
    assert sp.simplify(B + s5.q_symbol("Q10") / sp.pi) == 0
    for st in ("2^3S", "2^3P"):
        vals, guards = s5.helium_inputs(st)
        assert all(guards.values())
        vals["S_spin"], g = s6_se.spin_input(st)
        assert all(g.values())
        a, u, _, _ = s5.evaluate(A, vals, const)
        r = d["values"][st]
        assert abs(a - mp.mpf(r["A"])) < mp.mpf("1e-11")
        assert abs(u - float(r["u_num_A"])) <= 0.01 * u
        assert abs(-mp.mpf(vals["Q10"][0]) / mp.pi - mp.mpf(r["B"])) < mp.mpf("1e-13")
    hv, ok, _ = s6_se.heplus(json.loads((W5 / "d7_matching.json").read_text()), const)
    assert ok and abs(hv - mp.mpf(d["values"]["He+(1S)"]["value"])) < mp.mpf("1e-11")


def test_spin_inputs_are_the_derived_formula():
    so1 = json.loads((W5 / "so1_value.json").read_text())["results"]
    (v, u), _ = s6_se.spin_input("2^3S")
    assert v == pytest.approx(so1["3Pe row"]["value"] + so1["1Pe row"]["value"] + 2 * so1["3De row"]["value"], abs=1e-15)
    ps1 = json.loads((W5 / "ps1_value.json").read_text())
    ps2 = json.loads((W5 / "ps2_value.json").read_text())["rows"]
    (v, u), _ = s6_se.spin_input("2^3P")
    q_bc = sum(r["value"] for r in ps1["rows"].values())
    assert v == pytest.approx(q_bc + 2 * sum(r["value"] for r in ps2.values()), abs=1e-12)


def test_dry_run_prints_no_value_and_writes_nothing():
    before = {p: p.stat().st_mtime for p in (W5 / "s6_values.json", W5 / "s6_values_output.txt")}
    out = subprocess.run([sys.executable, str(W5 / "s6_se.py"), "--dry-run"], capture_output=True, text=True, cwd=W5)
    assert out.returncode == 0, out.stdout + out.stderr
    assert "DRY RUN" in out.stdout and "All guards pass: True" in out.stdout
    d = _stored()
    for st in ("2^3S", "2^3P"):
        assert d["values"][st]["A"][:8] not in out.stdout
    assert {p: p.stat().st_mtime for p in before} == before


def test_a_misplaced_h2_breaks_the_B_form():
    """Negative control: with h2 moved into Q6T's coefficient, B is no longer -Q10/pi (the guard S6 applies)."""
    d9 = json.loads((W5 / "d9_se_qbasis.json").read_text())
    c = dict(d9["coefficients_own_form_lambda_to_1"])
    c["Q6T"] = c["Q6T"] + " + h2"
    d9["coefficients_own_form_lambda_to_1"] = c
    _, B = s6_se.se_expression(d9, "own_form")
    assert sp.simplify(B + s5.q_symbol("Q10") / sp.pi) != 0


def test_comparison_he_plus_only():
    res = json.loads((W5 / "compare_s6.json").read_text())
    r = res["He+(1S)"]
    assert r["verdict"] == "agree" and r["ours_minus_printed_formula_is_zero"]
    assert set(res["not_compared"]) == {"2^3S", "2^3P"}
    assert res["source_check"] == {"missing": [], "n_fragments": 3}


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_s6.check_sources(os.environ["W5_SOURCES"]) == []
