"""Task R3 (W2), run 16: E_vi of the alpha^6 m^2/M correction of helium 2^3S from our own numbers
(helium/w2/recoil_e6_vi.py). Fast tests: the arithmetic of the rule on made-up rows, and the
stored files. The operators themselves are tested in tests/test_w2_recoil_e6_vi_ops.py.
"""

import json
import pathlib
import sys

import mpmath as mp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
import recoil_e6_vi as r6  # noqa: E402

STORED = r6.stored_rows()


def _made_up_row(omega, q40=10.0, q41=0.15, x=16.9, slope=0.05, cubic=0.0, q27_shift=0.0):
    """A row whose direct E4 is a known function of kappa: P4(kappa) = p0 - 8 (slope kappa +
    cubic kappa^3), so that E4(kappa) = E4(0) + slope kappa + cubic kappa^3; exact stretching."""
    h, t = 0.01, 0.001
    ref = STORED[12]
    p0, oo, q1 = 83.67, float(ref["OO"]), 16.59

    def cart(kappa, x_value=x):
        return {"P4": repr(p0 - 8 * (slope * kappa + cubic * kappa**3)), "Q27": repr(float(ref["Q27"]) + q27_shift),
                "OO": repr(oo), "X": repr(x_value), "Q41": repr(q41), "norm_quadrature": "1.0"}

    lap = {"Q40": repr(q40), "Q27": repr(float(ref["Q27"])), "P4": repr(p0), "norm_quadrature": "1.0"}
    return {"omega": omega, "N": 1, "h": "1/100", "t": "1/1000", "orders": dict(r6.ORDERS),
            "E": {str(k): repr(-2.0 + 0.5 * k * h) for k in (-2, -1, 0, 1, 2)}, "p1p2_exact": "0.5", "Q7_exact": "0.27",
            "Q1": {str(k): repr(q1) for k in (-2, -1, 0, 1, 2)},
            "cartesian": {str(k): cart(k * h) for k in (-2, -1, 0, 1, 2)},
            "cartesian_second": {str(k): cart(k * h) for k in (-1, 1)},
            "cartesian_high": cart(0.0), "laplacian_high": dict(lap), "laplacian_low": dict(lap), "norm_exact": "1.0",
            "scaling": {str(s): {"P4": repr(p0 * (1 + s * t) ** -4), "OO": repr(oo * (1 + s * t) ** -3),
                                 "Q1": repr(q1 * (1 + s * t) ** -3), "E": "-2.0"} for s in (-1, 1)},
            "seconds": 0.0}


def test_rule_on_made_up_rows():
    """The rule's arithmetic: the value is the formula at the stored row of the largest Omega with
    the new pieces of Omega = 12; u adds the stated terms; a cubic term in kappa is removed by the
    five-point formula and shows in the difference term."""
    rows = {10: _made_up_row(10, q40=10.0 + 3e-6, q41=0.15 - 1e-6, x=16.9 + 2e-6, slope=0.05 + 1e-6), 12: _made_up_row(12)}
    res, note = r6.apply_rule(rows, STORED)
    top, below = STORED[18], STORED[16]
    assert res is not None and res["stored_top"] == 18 and res["stored_below"] == 16
    assert abs(res["M4"] - 0.05) < 1e-12 and abs(res["X4"] + 16.9) < 1e-13
    de4 = top["S4"] + res["M4"] + res["X4"]
    assert abs(res["dE4"] - de4) < 1e-25
    expected = top["A"] + top["Q"][7] / 2 * de4 + mp.mpf(3) / 16 * res["Q40"] - res["Q41"] / 4
    assert abs(res["E_vi"] - expected) < 1e-25              # the formula is linear in the three new pieces
    u = res["u"]
    assert abs(u["Q40"] - 6e-6) < 1e-9 and abs(u["Q41"] - 2e-6) < 1e-9 and abs(u["X"] - 4e-6) < 1e-9
    assert abs(u["M4"] - 2e-6) < 1e-9
    assert abs(u["A"] - 2 * abs(top["A"] - below["A"])) < 1e-25 and abs(u["S4"] - 2 * abs(top["S4"] - below["S4"])) < 1e-25
    assert abs(u["dE4"] - (u["S4"] + u["M4"] + u["X"])) < 1e-25          # Z/2 = 1
    assert abs(u["E_vi"] - (u["A"] + top["Q"][7] / 2 * u["dE4"] + mp.mpf(3) / 16 * u["Q40"] + u["Q41"] / 4)) < 1e-11
    # the stretching check of made-up rows is exact
    assert all(v < 1e-10 for v in res["quantities"][12]["scaling_error"].values())
    # a cubic term: the five-point derivative is still the slope; the three-point one is off by h^2 cubic
    rows[12] = _made_up_row(12, cubic=7.0)
    res, _ = r6.apply_rule(rows, STORED)
    q = res["quantities"][12]
    assert abs(q["M4"] - 0.05) < 1e-11 and abs(q["M4_three"] - 0.05 - 7e-4) < 1e-11
    assert abs(res["terms"]["M4"]["differences"] - 4e-4 * 7e-4) < 1e-11


def test_rule_gives_no_value_when_a_row_is_missing_or_a_guard_fails():
    res, note = r6.apply_rule({12: _made_up_row(12)}, STORED)
    assert res is None and "missing" in note
    res, note = r6.apply_rule({10: _made_up_row(10), 12: _made_up_row(12, q27_shift=2e-9)}, STORED)
    assert res is None and "Q27_cartesian" in note
    bad = _made_up_row(12)
    bad["norm_exact"] = repr(1 + 3e-8)
    res, note = r6.apply_rule({10: _made_up_row(10), 12: bad}, STORED)
    assert res is None and "norm_cartesian" in note and "norm_laplacian" in note
    bad = _made_up_row(12)
    bad["p1p2_exact"] = repr(0.5 + 2e-9)
    res, note = r6.apply_rule({10: _made_up_row(10), 12: bad}, STORED)
    assert res is None and "Hellmann-Feynman" in note


def test_stored_part_uses_the_33_stored_operators():
    """A(Omega) is the formula without Q40, Q41 and delta_M E^(4); S4 = <p^4>/8 - 3 E4 with run
    2's reduced <p^4>, which is the same as -4 E4 + (Z/4) Q1 - <oo>/2."""
    assert sorted(STORED) == [10, 12, 14, 16, 18]
    for o, s in STORED.items():
        assert set(s["Q"]) == set(r6.fm.EVI_OPERATORS) - {40, 41}
        assert abs(s["S4"] - (s["P4_reduced"] / 8 - 3 * s["E4"])) < 1e-13, o
        assert abs(r6.evi({**s["Q"], 40: 0, 41: 0}, s["E"], s["E4"], s["dE"], 0) - s["A"]) < 1e-25
        assert abs(r6.evi({**s["Q"], 40: 1, 41: 0}, s["E"], s["E4"], s["dE"], 0) - s["A"] - mp.mpf(3) / 16) < 1e-25
        assert abs(r6.evi({**s["Q"], 40: 0, 41: 1}, s["E"], s["E4"], s["dE"], 0) - s["A"] + mp.mpf(1) / 4) < 1e-25
        assert abs(r6.evi({**s["Q"], 40: 0, 41: 0}, s["E"], s["E4"], s["dE"], 1) - s["A"] - s["Q"][7] / 2) < 1e-25


# ------------------------------------------------------------------------------------------------
# the stored rows and the stored value (run 16; NOTES.md 22)

def _rows():
    return {o: json.loads((r6.ROW_DIR / f"o{o}.json").read_text()) for o in r6.OMEGAS}


def test_stored_rows_pass_their_checks():
    """Every production row: both norms, Q27 by two routes against H5's stored value of the same
    basis, <orbit-orbit> against run 2's, Hellmann-Feynman, and the stretching law of the direct
    E4 pieces (a known answer)."""
    rows = _rows()
    assert [rows[o]["N"] for o in r6.OMEGAS] == [235, 411, 658]
    for o, row in rows.items():
        q = r6.row_quantities(row)
        assert abs(q["norm_cartesian"]) < 1e-10 and abs(q["norm_laplacian"]) < 1e-10, o
        assert abs(q["Q27_cartesian"] - q["Q27_laplacian"]) < 1e-11, o
        assert abs(q["P4_direct"] - q["P4_laplacian"]) < 1e-9, o
        assert abs(q["hellmann_feynman"]) < 2e-10, o
        assert max(q["scaling_error"].values()) < 2e-6, o
        if o in STORED:
            assert abs(q["Q27_cartesian"] - STORED[o]["Q27"]) < 1e-11 and abs(q["OO"] - STORED[o]["OO"]) < 1e-11, o
            assert r6.guards(row, q, STORED) == []
        assert row["orders"] == {"high": 10, "low": 8} and row["h"] == "1/100" and row["t"] == "1/1000"


def test_stored_value_is_what_the_rule_gives():
    """e6_recoil_vi_23S.json holds what the rule returns from the stored rows; the rule gave a
    value, so every guard held; and the numbers of NOTES.md 22."""
    stored = json.loads((W2 / "e6_recoil_vi_23S.json").read_text())
    res, note = r6.apply_rule(_rows(), STORED)
    assert res is not None and stored["rule_outcome"] == note
    for key, name, digits in (("E_vi", "E_vi", 16), ("A", "A", 16), ("delta_M_E4", "dE4", 14), ("S4", "S4", 16),
                              ("M4", "M4", 14), ("X", "X", 16), ("Q40", "Q40", 14), ("Q41", "Q41", 14)):
        assert stored["values"][key] == mp.nstr(res[name], digits), key
    assert stored["u"]["E_vi"] == mp.nstr(res["u"]["E_vi"], 3) == "1.29e-6"
    v, u = {k: mp.mpf(x) for k, x in stored["values"].items()}, {k: mp.mpf(x) for k, x in stored["u"].items()}
    assert abs(v["E_vi"] - mp.mpf("56.94568746912")) < 1e-11
    assert abs(v["Q40"] - mp.mpf("10.3245074403")) < 1e-10 and abs(u["Q40"] - mp.mpf("2.42e-6")) < 1e-8
    assert abs(v["Q41"] - mp.mpf("0.151748051011")) < 1e-12 and u["Q41"] < 2e-9
    assert abs(v["delta_M_E4"] - mp.mpf("0.0891851650178")) < 1e-12 and abs(u["delta_M_E4"] - mp.mpf("1.2e-6")) < 1e-8
    # the three parts of delta_M E^(4): two of them cancel to 0.3 %
    assert abs(v["delta_M_E4"] - (v["S4"] + v["M4"] + v["X4"])) < 1e-13 and v["X4"] == -v["X"]
    assert abs(v["S4"] + v["X4"]) < 0.003 * v["S4"] and 0.04 < v["M4"] < 0.05
    # E_vi in terms of the new pieces, and u as the rule adds it
    q7 = STORED[18]["Q"][7]
    assert abs(v["E_vi"] - (v["A"] + q7 / 2 * v["delta_M_E4"] + mp.mpf(3) / 16 * v["Q40"] - v["Q41"] / 4)) < 1e-13
    assert abs(u["E_vi"] - (u["A"] + q7 / 2 * u["delta_M_E4"] + mp.mpf(3) / 16 * u["Q40"] + u["Q41"] / 4)) < 2e-8
    # the basis steps of Q40 do not fall monotonically (NOTES.md 22c): -1.75e-6, then +1.20e-6
    q40 = [mp.mpf(stored["rows"][str(o)]["Q40"]) for o in r6.OMEGAS]
    assert abs(q40[1] - q40[0] + mp.mpf("1.7546e-6")) < 1e-9 and abs(q40[2] - q40[1] - mp.mpf("1.2014e-6")) < 1e-9
    # <p^4> taken directly against run 2's reduction: the difference falls with the basis (reported only)
    gap = [abs(mp.mpf(stored["rows"][str(o)]["P4_direct"]) - STORED[o]["P4_reduced"]) for o in (10, 12)]
    assert gap[1] < gap[0] < 1e-6


def test_m_alpha4_recoil_row_is_delta_m_e4_in_mhz():
    """Added after the rule: E41_MHz = delta_M E^(4) * (m alpha^4 in MHz)/(M/m), u likewise; the
    He+(1s) term is exactly zero, so nothing is subtracted."""
    stored = json.loads((W2 / "e6_recoil_vi_23S.json").read_text())
    factor = mp.mpf(str(r6.sp.N(r6.fm.mhz_per_unit(4) / r6.fm.MASS_RATIO, 30)))
    assert abs(factor - mp.mpf("48.03436964")) < 1e-7
    assert abs(mp.mpf(stored["values"]["E41_MHz"]) - mp.mpf(stored["values"]["delta_M_E4"]) * factor) < 1e-11
    assert abs(mp.mpf(stored["u"]["E41_MHz"]) - mp.mpf(stored["u"]["delta_M_E4"]) * factor) < 1e-6
    assert stored["values"]["E41_MHz"] == "4.2839531831352" and stored["u"]["E41_MHz"] == "5.76e-5"
    s4, x4 = r6.delta_m_e4_hydrogenic_1s()
    assert r6.sp.simplify(s4 + x4) == 0


def test_e_v_and_e_vi_cancel_to_two_per_cent():
    """The two first-order parts of the alpha^6 m^2/M correction, both from this project's own
    numbers: their sum is 1.9 % of either (no reference value is used here)."""
    ev = mp.mpf(json.loads((W2 / "e6_recoil_v_23S.json").read_text())["values"]["E_v"])
    evi = mp.mpf(json.loads((W2 / "e6_recoil_vi_23S.json").read_text())["values"]["E_vi"])
    assert abs(ev + evi + mp.mpf("1.1023746")) < 1e-6 and abs(ev + evi) < 0.02 * evi


def test_diagnostic_row_is_outside_the_rule_and_says_the_new_pieces_have_stopped_moving():
    """One row at Omega = 14 (988 functions), started before the rule was applied and read after
    the comparison (NOTES.md 22g). The rule does not read it. Against the row of Omega = 12 the
    new pieces move by far less than the rule's u: Q40 by -4.5e-8 (u 2.4e-6), M4 by -3.3e-8
    (u 8.5e-7), X by +5e-10, Q41 by +8e-10. Its own guards hold."""
    assert r6.OMEGAS == (8, 10, 12)
    row = json.loads((r6.ROW_DIR / "diagnostic_o14.json").read_text())
    q14, q12 = r6.row_quantities(row), r6.row_quantities(_rows()[12])
    assert row["N"] == 988 and r6.guards(row, q14, STORED) == []
    assert abs(q14["Q40"] - q12["Q40"] + mp.mpf("4.55e-8")) < 1e-9
    assert abs(q14["M4"] - q12["M4"] + mp.mpf("3.28e-8")) < 1e-9
    assert abs(q14["X"] - q12["X"]) < 1e-9 and abs(q14["Q41"] - q12["Q41"]) < 1e-9
    stored = json.loads((W2 / "e6_recoil_vi_23S.json").read_text())
    assert abs(q14["Q40"] - q12["Q40"]) < mp.mpf(stored["u"]["Q40"]) / 40
    # E_vi with the new pieces of Omega = 14 would be 1.3e-8 lower; the stored value is the rule's
    top = STORED[18]
    de4 = top["S4"] + q14["M4"] - q14["X"]
    alt = r6.evi({**top["Q"], 40: q14["Q40"], 41: q14["Q41"]}, top["E"], top["E4"], top["dE"], de4)
    assert abs(alt - mp.mpf(stored["values"]["E_vi"]) + mp.mpf("1.32e-8")) < 2e-9
