"""Task R3d (W2), item 3: the long-double row behind the m alpha^4 row and E_Q
(helium/w2/eq_23S_ld.py). The evaluators on made-up coefficients, and the rule on rows made from
stored double-precision numbers. No published number enters these tests."""

import json
import pathlib
import sys
from fractions import Fraction

import numpy as np
import pytest
import sympy as sp

W2 = pathlib.Path(__file__).resolve().parents[1] / "helium" / "w2"
sys.path.insert(0, str(W2))
import eq_23S_ld as m  # noqa: E402
import hessian as hs  # noqa: E402
import quadrature as qd  # noqa: E402

LD = np.longdouble


def _points(n=40, seed=3):
    rng = np.random.default_rng(seed)
    r1, r2 = rng.uniform(0.2, 3.0, n), rng.uniform(0.2, 3.0, n)
    r12 = np.abs(r1 - r2) + rng.uniform(0.05, 0.95, n) * (r1 + r2 - np.abs(r1 - r2))
    return r1, r2, r12


def test_long_double_is_wider_than_double_here_and_strings_are_read_in_full():
    assert np.finfo(LD).nmant >= 63
    assert LD("0.1") != LD(0.1)
    assert m._ld(Fraction(5, 2)) == LD(5) / LD(2)
    assert abs(m._ld("4/5") - LD(4) / LD(5)) == 0


def test_the_long_double_evaluators_agree_with_the_double_ones_on_a_mild_function():
    coefficients = {(Fraction(5, 2), Fraction(4, 5)): {(0, 0, 0): 1.0, (1, 0, 1): -0.3, (0, 2, 1): 0.07, (2, 1, 0): 0.011},
                    (Fraction(4), Fraction(4)): {(0, 0, 0): -2.0, (1, 1, 1): 0.5}}
    r1, r2, r12 = _points()
    for double, long in ((qd.Evaluator, m.EvaluatorLD), (hs.Evaluator2, m.Evaluator2LD)):
        a, b = double(coefficients)(r1, r2, r12), long(coefficients)(r1, r2, r12)
        assert b.dtype == np.float64 and a.shape == b.shape
        assert np.max(np.abs(a - b)) < 1e-14 * np.max(np.abs(a))


def test_the_long_double_sum_keeps_digits_that_the_double_sum_loses():
    """(r1 - 1)^16 written out in powers of r1: coefficients up to 12870 cancel to 1e-32 at
    r1 = 1.01. Exact value by rational arithmetic."""
    import math
    coeffs = {(k, 0, 0): float((-1) ** k * math.comb(16, k)) for k in range(17)}
    coefficients = {(Fraction(0), Fraction(0)): coeffs}
    r1 = np.array([1.01, 0.99, 1.02])
    one = np.ones(3)
    exact = np.array([float((Fraction(float(x)) - 1) ** 16) for x in r1])
    err_double = np.abs(qd.Evaluator(coefficients)(r1, one, one)[:, 0] - exact)
    err_long = np.abs(m.EvaluatorLD(coefficients)(r1, one, one)[:, 0] - exact)
    assert np.all(err_long < err_double / 100)
    err2 = np.abs(m.Evaluator2LD(coefficients)(r1, one, one)[:, 0] - exact)
    assert np.all(err2 < err_double / 100)


def test_the_context_swaps_the_evaluators_and_puts_them_back():
    class Fake:
        def float_coefficients(self):
            return "double"
    state = Fake()
    before = (qd.Evaluator, m.T.Evaluator2, m.oo_mod.Evaluator2)
    with pytest.raises(AttributeError):          # ld_coefficients needs a real state: the swap was made
        with m.long_double(state):
            assert qd.Evaluator is m.EvaluatorLD and m.T.Evaluator2 is m.Evaluator2LD
            state.float_coefficients()
    assert (qd.Evaluator, m.T.Evaluator2, m.oo_mod.Evaluator2) == before
    assert state.float_coefficients() == "double"


# ------------------------------------------------------------------------------------------------
# the rule, on rows made from the stored double-precision numbers

def _stored_pieces(omega, clean=False):
    h3, h5 = m.stored_h3(omega), m.stored_h5(omega)
    orbit = json.loads((W2 / "orbit_orbit_23S.json").read_text())["runs"][str(omega)]["quadrature"]["10"]
    pieces = {"h3": {k: h3["quadrature"][k] for k in ("Q9", "Q18", "Q25", "Q7", "T")},
              "bulk": dict(h5["values"]),
              "contact": {"Q4": h5["values"]["Q4"], "Q1_contact": h5["checks"]["Q1_contact"]},
              "orbit": {"orbit_orbit": orbit["orbit_orbit"], "Q24_check": orbit["Q24_check"]}}
    if clean:                                   # the self-checks made perfect, the operators untouched
        pieces["h3"]["Q7"] = float(h3["exact"]["Q7"])
        pieces["bulk"]["T_check"] = h5["checks"]["T_exact"]
        pieces["contact"]["Q1_contact"] = h5["checks"]["Q1_exact"]
        pieces["orbit"]["Q24_check"] = pieces["bulk"]["Q24"]
    return pieces


def _write(directory, omega, pieces):
    for piece, values in pieces.items():
        (directory / f"o{omega}_{piece}.json").write_text(json.dumps({"values": values, "seconds": 0}))


def test_no_value_while_a_piece_is_missing(tmp_path):
    _write(tmp_path, m.CONTROL, _stored_pieces(m.CONTROL))
    res = m.apply_rule(tmp_path)
    assert res["value"] is None and "Omega = 18 is missing" in res["reasons"][0]


def test_the_stored_double_row_of_the_largest_basis_fails_the_guards(tmp_path):
    _write(tmp_path, m.CONTROL, _stored_pieces(m.CONTROL))
    _write(tmp_path, m.TOP, _stored_pieces(m.TOP))
    res = m.apply_rule(tmp_path)
    assert res["value"] is None
    assert res["guards"]["G1 E4"]["holds"] and res["guards"]["G1 E_Q"]["holds"]
    assert res["guards"]["G1 E4"]["found"] < 1e-15
    assert [name for name, g in res["guards"].items() if not g["holds"]] == ["G2 Q7", "G2 T", "G2 Q1", "G3 Q24"]


def test_with_run_2s_own_numbers_the_rule_returns_run_2s_value_and_u(tmp_path):
    _write(tmp_path, m.CONTROL, _stored_pieces(m.CONTROL))
    _write(tmp_path, m.TOP, _stored_pieces(m.TOP, clean=True))
    res = m.apply_rule(tmp_path)
    assert res["reasons"] == [] and all(g["holds"] for g in res["guards"].values())
    run2 = json.loads((W2 / "eq_23S.json").read_text())
    for key in ("E4", "E_Q", "orbit_orbit", "E4_ion_MHz"):
        assert abs(res["value"][key] - sp.Float(run2["values"][key], 17)) < 1e-14 * abs(res["value"][key]), key
        assert abs(res["u"][key] - sp.Float(run2["u"][key], 5)) < 5e-3 * abs(res["u"][key]), key


def test_the_addendum_can_widen_u_and_cannot_narrow_it(tmp_path):
    _write(tmp_path, m.CONTROL, _stored_pieces(m.CONTROL))
    _write(tmp_path, m.TOP, _stored_pieces(m.TOP, clean=True))
    alone = m.apply_rule(tmp_path)                           # no long-double row of Omega = 16
    keys = ("E4", "E_Q", "orbit_orbit")
    assert "u_addendum" not in alone and all(alone["u"][k] == alone["u_statement"][k] for k in keys)
    # a row of Omega = 16 equal to the stored one: the addendum's u is the statement's
    _write(tmp_path, m.BELOW, _stored_pieces(m.BELOW))
    same = m.apply_rule(tmp_path)
    assert all(abs(same["u_addendum"][k] - alone["u"][k]) < 1e-14 for k in keys)   # u is 2e-10 or more here
    # ... moved onto the top row in one operator: the addendum's u falls, the reported u does not
    top, near, far = _stored_pieces(m.TOP), _stored_pieces(m.BELOW), _stored_pieces(m.BELOW)
    near["orbit"]["orbit_orbit"] = top["orbit"]["orbit_orbit"]
    _write(tmp_path, m.BELOW, near)
    res = m.apply_rule(tmp_path)
    assert res["u_addendum"]["orbit_orbit"] < alone["u"]["orbit_orbit"] / 5
    assert res["u"]["orbit_orbit"] == alone["u"]["orbit_orbit"]
    assert all(res["u"][k] >= alone["u"][k] for k in keys)      # E4 and E_Q hold the orbit-orbit value too
    # ... moved away from it: u grows
    far["orbit"]["orbit_orbit"] -= 10 * (top["orbit"]["orbit_orbit"] - far["orbit"]["orbit_orbit"])
    _write(tmp_path, m.BELOW, far)
    res = m.apply_rule(tmp_path)
    assert res["u"]["orbit_orbit"] == res["u_addendum"]["orbit_orbit"] > 5 * alone["u"]["orbit_orbit"]
    assert res["u"]["E4"] == res["u_addendum"]["E4"] > alone["u"]["E4"]
    # the value never changes, and the MHz u follows the reported u
    assert all(res["value"][k] == alone["value"][k] for k in keys + ("E4_ion_MHz",))
    assert res["u"]["E4_ion_MHz"] > alone["u"]["E4_ion_MHz"]


def test_a_spoiled_control_stops_the_rule(tmp_path):
    control = _stored_pieces(m.CONTROL)
    control["bulk"]["Q11"] += 1e-6
    _write(tmp_path, m.CONTROL, control)
    _write(tmp_path, m.TOP, _stored_pieces(m.TOP, clean=True))
    res = m.apply_rule(tmp_path)
    assert res["value"] is None and not res["guards"]["G1 E4"]["holds"]


def test_the_thresholds_are_the_stored_rows_own_numbers():
    limits = m.stored_self_checks(m.BELOW)
    assert 1e-12 < limits["Q7"] < 2e-12 and 3e-11 < limits["T"] < 5e-11 and 1e-9 < limits["Q1"] < 3e-9
    worse = m.stored_self_checks(m.TOP)
    assert all(worse[k] > limits[k] for k in limits)            # the rounding of 8b


def test_the_report_of_both_outcomes_can_be_written(tmp_path):
    _write(tmp_path, m.CONTROL, _stored_pieces(m.CONTROL))
    _write(tmp_path, m.TOP, _stored_pieces(m.TOP))
    stored, lines = m.assemble(tmp_path, write=False)
    assert "values" not in stored and any(line.startswith("NO VALUE") for line in lines)
    _write(tmp_path, m.TOP, _stored_pieces(m.TOP, clean=True))
    stored, lines = m.assemble(tmp_path, write=False)
    run2 = json.loads((W2 / "eq_23S.json").read_text())
    assert abs(float(stored["values"]["E4_ion_MHz"]) - float(run2["values"]["E4_ion_MHz"])) < 1e-9
    assert set(stored["u"]) == {"E4", "E_Q", "orbit_orbit", "E4_ion_MHz"}
    json.dumps(stored)                                    # everything stored is plain JSON
    assert any(line.startswith("m alpha^4 row") for line in lines)


# ------------------------------------------------------------------------------------------------
# the stored rows of this run

def _piece(omega, piece, tag=""):
    return json.loads((m.ROW_DIR / f"o{omega}_{piece}{tag}.json").read_text())


def test_in_double_the_script_reproduces_the_stored_rows_of_the_smallest_basis():
    """Plumbing: the same functions, rules and orders as the stored rows (Omega = 8, double)."""
    h3, h5 = m.stored_h3(8), m.stored_h5(8)
    bulk = _piece(8, "bulk", "_double")
    assert bulk["arithmetic"] == "double"
    assert max(abs(v - h5["values"][k]) for k, v in bulk["values"].items() if k in h5["values"]) < 1e-13
    quad = _piece(8, "h3", "_double")["values"]
    assert all(abs(quad[k] - h3["quadrature"][k]) < 1e-14 for k in ("Q9", "Q18", "Q25", "Q7", "T"))
    contact = _piece(8, "contact", "_double")["values"]
    assert abs(contact["Q4"] - h5["values"]["Q4"]) < 1e-13
    long = _piece(8, "contact")["values"]                 # the same piece in long double
    assert abs(long["Q4"] - contact["Q4"]) < 1e-13
    assert abs(long["Q1_contact"] - h5["checks"]["Q1_exact"]) <= abs(contact["Q1_contact"] - h5["checks"]["Q1_exact"])


def test_the_control_row_reproduces_its_stored_row_and_is_cleaner():
    row = m.row_values(m.CONTROL, m.load_row(m.CONTROL))
    stored = m.stored_row(m.CONTROL)
    assert abs(row["E4"] - sp.Float(stored["E4"], 17)) < 1e-11
    assert abs(row["E_Q"] - sp.Float(stored["E_Q"], 17)) < 5e-11
    before = m.stored_self_checks(m.CONTROL)
    for key in ("Q7", "Q1", "Q24"):                       # the rounding-limited checks improve
        assert row["checks"][key] < before[key] / 100, key
    # the kinetic-energy check does not: at this basis it is the quadrature's own error, not rounding
    assert row["checks"]["T"] < 2 * before["T"]


def test_the_stored_outcome_follows_from_the_stored_rows_by_the_rule():
    res = m.apply_rule()
    stored = json.loads(m.OUT_JSON.read_text())
    assert res["reasons"] == [] and stored["reasons"] == []
    assert set(res["guards"]) == {"G1 E4", "G1 E_Q", "G2 Q7", "G2 T", "G2 Q1", "G3 Q24"}
    assert all(g["holds"] and g["found"] <= g["limit"] for g in res["guards"].values())
    for key in ("E4", "E_Q", "orbit_orbit", "E4_ion_MHz"):
        assert stored["values"][key] == str(res["value"][key]), key
        assert stored["u"][key] == str(sp.N(res["u"][key], 3)), key
    # the value is the row of the largest basis; u is twice its step from the stored row of Omega = 16
    # plus the stored quadrature-order term of the orbit-orbit value
    top = res["rows"][m.TOP]
    below = sp.Float(m.stored_row(m.BELOW)["E4"], 17)
    assert res["value"]["E4"] == top["E4"]
    assert 2 * abs(top["E4"] - below) <= res["u_statement"]["E4"] <= 2 * abs(top["E4"] - below) + 1e-11
    assert all(m.load_row(o)[p]["arithmetic"] == "longdouble" for o in (m.CONTROL, m.TOP) for p in m.PIECES)
    assert all(m.load_row(o)[p]["N"] == {14: 988, 18: 1945}[o] for o in (m.CONTROL, m.TOP) for p in m.PIECES)
    # the u pushed with the outcome (0d4a35b), before the addendum existed
    assert [stored["u_statement"][k] for k in ("E4", "E_Q", "orbit_orbit")] == ["6.98e-10", "2.81e-9", "8.64e-12"]
    # the addendum: the same rule against the long-double row of Omega = 16; u reported is the larger
    below_ld = res["rows"][m.BELOW]
    assert all(m.load_row(m.BELOW)[p]["arithmetic"] == "longdouble" and m.load_row(m.BELOW)[p]["N"] == 1413 for p in m.PIECES)
    for key in ("E4", "E_Q", "orbit_orbit"):
        assert 2 * abs(top[key] - below_ld[key]) <= res["u_addendum"][key] <= 2 * abs(top[key] - below_ld[key]) + 1e-11
        assert res["u"][key] == max(res["u_statement"][key], res["u_addendum"][key]), key
        assert stored["u_addendum"][key] == str(sp.N(res["u_addendum"][key], 3)), key


def test_what_the_long_double_row_says_about_run_2s_row():
    """The stored double row of Omega = 18 was off by its own u or less; the new row lies between the
    stored rows of Omega = 14 and 16 in neither quantity's case by more than the last trusted step."""
    res = m.apply_rule()
    run2 = json.loads((W2 / "eq_23S.json").read_text())
    for key in ("E4", "E_Q"):
        moved = abs(res["value"][key] - sp.Float(run2["values"][key], 17))
        assert moved <= sp.Float(run2["u"][key], 5), key               # run 2's u covered its rounding
        step = abs(sp.Float(m.stored_row(16)[key], 17) - sp.Float(m.stored_row(14)[key], 17))
        assert abs(res["value"][key] - sp.Float(m.stored_row(16)[key], 17)) < step, key
    table = (W2 / "compare_w2_output.txt").read_text()
    assert sum(line.startswith(("E^(4), R3d", "E_Q, R3d")) and "  agree  [" in line for line in table.splitlines()) == 2
