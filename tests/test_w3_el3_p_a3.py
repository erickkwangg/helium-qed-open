"""W3 run 13: A_3 of P_L3 for 2^3P as a moment (helium/w3/el3_p_a3.py, rule A3P).

- the exact one-electron test: for the hydrogen-like 2p function the definitions give G_3 = 0 with
  <L^2> = 2, F_3 = Z^2/8 (YPP18's F_3 = <E - V> for one electron) and A_3 = -7 Z^4/240; the same code on
  1s gives run 1's exact constants; the two fix the one-electron terms of YPP18's printed A_3;
- the rule's logic on made-up rows (value, u, a failed guard, a missing row);
- a small helium row (2^3P at Omega = 3, order 6): <L^2> = 2 and the two forms of G_3 agree to rounding,
  and F_3 by moments is near rule F3's value;
- the stored outcome is what the rule gives on the stored rows.
"""
import json
import pathlib
import sys

import pytest

pytestmark = pytest.mark.slow          # 21 s on a free runner (SymPy and the small helium row)

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3", "helium/wavefunctions"):
    sys.path.insert(0, str(ROOT / sub))

import el3_p_a3 as pa  # noqa: E402


@pytest.mark.parametrize("charge", [1, 2, 3])
def test_hydrogen_like_2p_exact(charge):
    import sympy as sp
    g3, f3, a3, l2 = pa.one_electron_2p(charge)
    assert l2 == 2
    assert g3 == 0                                   # YPP18's G_3 has two-electron terms only
    assert f3 == sp.Rational(charge**2, 8)           # <E - V> = -Z^2/8 + Z^2/4
    assert a3 == -sp.Rational(7 * charge**4, 240)


def test_hydrogen_like_1s_gives_run_1s_exact_constants():
    r = pa._one_electron(2, "1s")
    assert (r["G3"], r["F3"], r["A3"], r["L2"]) == (0, 2, -48, 0)        # 0, Z^2/2, -3 Z^4 (NOTES.md 9b)
    assert (r["E_minus_V_squared"], r["pi_Z_delta"]) == (20, 16)        # 5 Z^4/4 and Z^4


def test_printed_one_electron_terms_of_a3_stand_outside_the_tenth():
    """YPP18's printed A_3 (lines 889-905) has two terms that survive for one electron, -(4/5)(E - V)^2 and
    -2 pi Z delta^3(r_a), inside an overall 1/10. The exact moments of 1s and 2p fix both coefficients:
    they are the printed ones without the 1/10 (claim P-134, sharpened in run 13)."""
    import sympy as sp
    for charge in (1, 3):
        assert pa.printed_one_electron_coefficients(charge) == (sp.Rational(-4, 5), -2)


def _made_up(f3_ref):
    return [dict(omega=o, order=n, N=1, A3=-1.0 - 0.001 * o - 1e-6 * n, G3=0.1, G3_cross_form=0.1,
                 F3=f3_ref + 1e-6, u_d=1.0, w_v=1.0, L2=2.0, norm_rel=1e-10, T_minus_exact=1e-9)
            for o, n in pa.NEED]


def test_rule_logic_on_made_up_rows():
    ref = 2.0
    rows = _made_up(ref)
    out = pa.apply_rule_a3p(rows, ref)
    assert out["value"] == pytest.approx(-1.010012, abs=1e-12)
    # u = twice the Omega step (0.002) plus the order step (2e-6)
    assert out["u"] == pytest.approx(0.004002, abs=1e-9)
    assert out["steps"]["Omega 6 -> 8 (order 12)"] == pytest.approx(-0.002, abs=1e-12)
    for key, shift in (("F3", 3e-4), ("L2", 1e-9), ("G3", 1e-11), ("norm_rel", 2e-8), ("T_minus_exact", 2e-7)):
        bad = _made_up(ref)
        bad[1][key] += shift                         # the row (8, 12)
        res = pa.apply_rule_a3p(bad, ref)
        assert res["value"] is None and res["why"]["failed guards"] == [(8, 12)], key
    # the F_3 limit is ten times tighter at Omega = 10
    bad = _made_up(ref)
    bad[3]["F3"] += 3e-5
    assert pa.apply_rule_a3p(bad, ref)["why"]["failed guards"] == [(10, 12)]
    ok = _made_up(ref)
    ok[0]["F3"] += 3e-5                              # allowed at Omega = 6
    assert pa.apply_rule_a3p(ok, ref)["value"] is not None
    assert pa.apply_rule_a3p(rows[:3], ref)["why"]["missing rows"] == [(10, 12)]


def test_small_helium_row():
    from states import solve_state
    row = pa.a3_row_p(solve_state("2^3P", 3), 6)
    g = pa.guard_values(row, pa.f3_reference())
    assert abs(g["L2"]) < 1e-12                      # sum_m |L psi_m|^2 = 2 sum_m psi_m^2 at every point
    assert abs(g["G3"]) < 1e-12                      # the moment form with <L^2>/4 is the cross form at every point
    assert abs(g["norm"]) < 1e-5 and abs(g["T"]) < 1e-4
    assert abs(g["F3"]) < 1e-3                       # holds for an eigenstate only; a wrong factor gives 0.1 or more
    assert -60 < row["A3"] < -30                     # of the size of 2^3S's -49.77


def test_stored_outcome_is_the_rule_on_the_stored_rows():
    path = W3 / "el3_a3_23P.json"
    if not path.is_file():
        pytest.skip("no outcome stored yet")
    stored = json.loads(path.read_text())
    again = pa.apply_rule_a3p(stored["rows"], pa.f3_reference())
    assert again["value"] == stored["rule"]["value"]
    if again["value"] is not None:
        assert again["u"] == stored["rule"]["u"]
        assert {(r["omega"], r["order"]) for r in stored["rows"]} >= set(pa.NEED)
