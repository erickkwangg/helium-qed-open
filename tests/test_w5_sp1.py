"""Tests for task W5, run 4: rule SP1, S_HR of helium 2^3P (helium/w5/sp1_shr_p.py) and its
comparison (helium/w5/compare_sp1.py). All physics numbers are estimates."""
import copy
import json
import os
import pathlib
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w5"))

import sp1_shr_p as sp1  # noqa: E402
from states import solve_state  # noqa: E402


def test_solve_p_is_the_repository_state():
    """sp1's own call of the solver (one matrix build) gives the same 2^3P state as states.solve_state."""
    st, S, H = sp1.solve_p(2, prec=256)
    ref = solve_state("2^3P", 2, prec=256)
    assert st.energy.mid() == ref.energy.mid()
    assert len(st.basis) == len(ref.basis)
    assert all(a.mid() == b.mid() for a, b in zip(st.x, ref.x))


def test_row_on_a_small_basis():
    """A tiny row (Omega = 2, order 3): the plain bilinear forms are symmetric, Cauchy-Schwarz holds
    for them, <H_R'> from the vector equals the direct quadrature, and the perturbed functions are
    orthogonal to psi."""
    row = sp1.shr_row_p(2, n=3, rule="symmetric", prec=256, log=lambda *a: None)
    assert row["state"] == "2^3P" and row["noise_eps"] == sp1.NOISE_EPS
    assert float(row["plain_PR"]) == pytest.approx(float(row["plain_RP"]), rel=1e-12)
    ratio = float(row["S_HR_plain"]) ** 2 / (float(row["RR_plain"]) * float(row["plain_primeprime"]))
    assert 0 < ratio <= 1
    assert float(row["H_R_prime"]) == pytest.approx(float(row["H_R_prime_direct"]), rel=1e-12)
    assert abs(row["ortho_check"]) < 1e-20


def test_committed_value_follows_from_the_committed_rows():
    """Rule SP1 applied to the committed rows gives the committed sp1_value.json."""
    if not sp1.VALUE_FILE.exists():
        pytest.skip("rule SP1 not applied yet")
    committed = json.loads(sp1.VALUE_FILE.read_text())
    result, _ = sp1.apply_rule(sp1.load_rows())
    assert json.loads(json.dumps(result)) == committed
    assert tuple(committed["value_row"]) == sp1.VALUE_ROW


def test_rule_needs_every_production_row():
    """Without one production row, or with a row of another noise size, the rule gives no value."""
    rows = sp1.load_rows()
    if not all(k in rows for k in sp1.PRODUCTION):
        pytest.skip("production rows not computed yet")
    fewer = dict(rows)
    del fewer[(6, 10, 1500)]
    assert sp1.apply_rule(fewer)[0]["value"] is None
    other = copy.deepcopy(rows)
    other[sp1.VALUE_ROW]["noise_eps"] = 1e-12
    assert sp1.apply_rule(other)[0]["value"] is None


def test_compare_output_is_reproduced():
    """compare_sp1.py, run on the committed files, prints the committed comparison."""
    out = sp1.HERE / "compare_sp1_output.txt"
    if not out.exists():
        pytest.skip("comparison not run yet")
    text = subprocess.run([sys.executable, str(sp1.HERE / "compare_sp1.py")], capture_output=True, text=True,
                          check=True).stdout
    assert text == out.read_text()


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="needs the arXiv sources (W5_SOURCES)")
def test_source_lines():
    import compare_sp1
    assert compare_sp1.check_sources(os.environ["W5_SOURCES"]) == []

