"""Tests for task W5, run 2: rule SO1, the spin rows of PYP21 Table 2 for 2^3S
(helium/w5/so1_spin_rows.py). All physics numbers are estimates."""
import json
import pathlib
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w5"))
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

import so1_spin_rows as so1  # noqa: E402
import spin_second_order as sso  # noqa: E402

PARAMS = [(1, 2, 1, 1.5, 0.5), (0, 3, 2, 2.5, 0.8), (2, 0, 0, 0.9, 1.7)]
POINTS = [(0.7, 1.3, 1.1), (0.2, 2.9, 2.8), (3.1, 0.4, 2.9)]


def _evaluate(terms, params, point):
    a, b, c, al, be = params
    r1, r2, r12 = point
    total = 0.0
    for coeff, p, q, s, m in terms:
        value = float(coeff.subs({sso._A: a, sso._B: b, sso._C: c, sso._AL: al, sso._BE: be}))
        total += value * r1**p * r2**q * r12**s / (r1**2 + r2**2) ** m
    return total


@pytest.mark.parametrize("r3name,family", [("B", "3Pe"), ("C", "1Pe")])
def test_unit_terms_add_up_to_r3s_operator(r3name, family):
    """R3's stored terms of Q_B (Q_C) equal nuclear x (unit N) + ee x (unit E): the decomposition is linear."""
    r3 = sso.scalar_terms(r3name)
    spec = sso.OPERATORS[r3name]
    units = {c: so1.unit_terms(family, c) for c in so1.UNITS}
    for key in ("F", "u", "g0"):
        for params in PARAMS:
            for point in POINTS:
                theirs = _evaluate(r3[key], params, point)
                mine = (float(spec["nuclear"]) * _evaluate(units["N"][key], params, point)
                        + float(spec["ee"]) * _evaluate(units["E"][key], params, point))
                assert mine == pytest.approx(theirs, rel=1e-12, abs=1e-12), (key, params, point)


def test_operator_vectors_from_d9():
    """Q' from our D9 part 2a ratios: Q'_B = (Z/2) N+ - E-, Q'_C = (Z/2) N-; Q from R3."""
    ops = so1.operator_vectors()
    assert ops["Q_B"] == ("3Pe", (sp.Rational(1, 2), sp.Rational(-3, 4)))
    assert ops["Q'_B"] == ("3Pe", (sp.Integer(1), sp.Integer(-1)))
    assert ops["Q_C"] == ("1Pe", (sp.Rational(1, 2), sp.Rational(1, 4)))
    assert ops["Q'_C"] == ("1Pe", (sp.Integer(1), sp.Integer(0)))


def test_rows_and_weights():
    rows = {r[0]: r for r in so1.ROWS}
    assert rows["3Pe row"][2:] == ("Q'_B", "Q_B", sp.Rational(2, 3) / sp.pi)
    assert rows["1Pe row"][2:] == ("Q'_C", "Q_C", sp.Rational(1, 3) / sp.pi)
    assert so1.VALUE_BASIS in so1.PRODUCTION
    assert so1.PRODUCTION == [(8, 6, 8), (8, 8, 8), (8, 10, 8), (10, 6, 8), (10, 8, 8), (10, 10, 8), (10, 10, 6)]


def test_tiny_run_reproduces_r3s_sums():
    """One tiny basis end to end: the diagonal rows equal R3's second_order for the same state and bases."""
    from states import solve_state
    state = solve_state("2^3S", 3)
    rows = so1.rows_for(state, [1, 2], 4, log=lambda m: None)
    r3 = sso.second_order(state, 2, n=4, log=lambda m: None)
    mine = {r["row"]: r for r in rows if r["omega_P"] == 2}
    assert mine["E_B check"]["transformed"] == pytest.approx(float(r3["B"]["transformed"]), rel=1e-9, abs=1e-13)
    assert mine["E_C check"]["transformed"] == pytest.approx(float(r3["C"]["transformed"]), rel=1e-9, abs=1e-13)
    assert mine["E_B check"]["plain"] == pytest.approx(float(r3["B"]["plain"]), rel=1e-9, abs=1e-13)
    # the sub-basis Omega_P = 1 equals a fresh run at Omega_P = 1
    r3small = sso.second_order(state, 1, n=4, log=lambda m: None)
    small = {r["row"]: r for r in rows if r["omega_P"] == 1}
    assert small["E_B check"]["transformed"] == pytest.approx(float(r3small["B"]["transformed"]), rel=1e-9, abs=1e-13)
    assert small["E_C check"]["transformed"] == pytest.approx(float(r3small["C"]["transformed"]), rel=1e-9, abs=1e-13)
    # the bilinear form is symmetric up to the recorded asymmetry, and Cauchy-Schwarz holds
    for fam, q, qp, w in (("3Pe", "E_B check", "Q'_B diagonal", 2 / 3), ("1Pe", "E_C check", "Q'_C diagonal", 1 / 3)):
        row = next(r for r in rows if r["omega_P"] == 2 and r["row"] == ("3Pe row" if fam == "3Pe" else "1Pe row"))
        tpq = row["transformed"] / float(sp.Rational(2 if fam == "3Pe" else 1, 3) / sp.pi)
        assert tpq**2 <= (mine[q]["transformed"] / w) * mine[qp]["transformed"]
        assert len(row["noise_changes"]) == so1.NOISE_DRAWS


def _stored_value():
    path = so1.VALUE_FILE
    if not path.exists():
        pytest.skip("rule SO1 not applied yet")
    return json.loads(path.read_text())


def test_stored_value_matches_rows():
    """The stored value file is rule SO1 applied to the stored rows."""
    data = _stored_value()
    results, checks = so1.apply_rule(so1.load_rows())
    assert checks == data["checks"]
    for key, value in results.items():
        for k, v in value.items():
            if isinstance(v, float):
                assert data["results"][key][k] == pytest.approx(v, rel=1e-12, abs=1e-15)


def test_polarization_check_output():
    """The committed output of so1_polarization_check.py (R3's own code on Q' and Q + Q'; 17 minutes,
    so not re-run here): every difference is at the rounding of R3's 12-decimal strings."""
    text = (ROOT / "helium" / "w5" / "so1_polarization_check_output.txt").read_text()
    diffs = [float(line.rsplit("difference ", 1)[1]) for line in text.splitlines() if "difference " in line]
    assert len(diffs) == 16
    assert max(abs(d) for d in diffs) < 1e-12
    worst = float(text.split("Largest relative difference: ")[1].split()[0])
    assert worst < 1e-9
