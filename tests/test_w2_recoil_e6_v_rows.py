"""Task R3 (W2), run 15: E_v of the alpha^6 m^2/M correction of helium 2^3S from our own numbers
(helium/w2/recoil_e6_v.py). Fast tests: exact algebra, the arithmetic of the rule on made-up rows,
and the stored files. The quadratures are tested in tests/test_w2_recoil_e6_v_slow.py.
"""

import json
import pathlib
import sys

import mpmath as mp
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
import recoil_e6_v as ev  # noqa: E402
import w2_formulas as fm  # noqa: E402


def test_the_coefficients_of_e_v_are_those_of_e_q_for_a_triplet():
    """PYP16's E_v is P06's E_Q with every <Q_i> replaced by delta_M <Q_i>, at fixed E and E4:
    exact, operator by operator. PYP16's Q_6 is the operator this project calls Q6T."""
    E, E4 = sp.symbols("E E4", real=True)
    Q = {k: sp.Symbol(k) for k in fm.EQ_OPERATORS}
    eq = fm.eq_first_order(Q, E, E4, sigma=1, charge=fm.Z)
    c = fm.e6_recoil_ev_coefficients(E, E4)
    names = {ev.name_of(i) for i in c}
    for i, ci in c.items():
        assert sp.simplify(sp.diff(eq, Q[ev.name_of(i)]) - ci) == 0, i
    assert set(fm.EQ_OPERATORS) - names == {"Q2", "Q5", "Q6"}          # these vanish for a triplet
    assert names == set(ev.OPERATORS) == set(ev.DIMENSIONS) and len(names) == 27
    assert set(ev.EXACT) | set(ev.H3_QUAD) | set(ev.H5_BULK) | {"Q4"} == names


def test_the_dimensions_count_inverse_lengths():
    """Spot checks of the table against the operators' definitions (the slow file tests all 27
    by stretching a small basis)."""
    d = ev.DIMENSIONS
    assert (d["Q1"], d["Q3"], d["Q4"], d["Q6T"], d["Q7"], d["Q9"]) == (3, 4, 5, 5, 1, 3)
    assert (d["Q20"], d["Q22"], d["Q25"], d["Q27"], d["Q28"], d["Q30"]) == (3, 4, 5, 4, 5, 5)
    assert all(1 <= v <= 5 for v in d.values())


def _made_up_row(omega, slope, curvature=0.0, fifth=0.0):
    """A row whose operators are known functions of kappa and t: Q(kappa) = q0 (1 + slope kappa
    + curvature kappa^3 + fifth kappa^5), and exact stretching in t."""
    h, t = 0.01, 0.001
    q0 = {name: 1.0 + 0.1 * k for k, name in enumerate(ev.OPERATORS)}

    def at(kappa):
        return {n: repr(q0[n] * (1 + slope * kappa + curvature * kappa**3 + fifth * kappa**5)) for n in ev.OPERATORS}

    return {"omega": omega, "N": 1, "h": "1/100", "t": "1/1000", "orders": dict(ev.ORDERS),
            "E": {str(k): repr(-2.0 + 0.5 * k * h) for k in (-2, -1, 0, 1, 2)}, "p1p2_exact": "0.5",
            "values": {str(k): at(k * h) for k in (-2, -1, 0, 1, 2)},
            "values_low": {str(k): at(k * h) for k in (-1, 1)},
            "scaling": {str(s): {n: repr(q0[n] * (1 + s * t) ** -ev.DIMENSIONS[n]) for n in ev.OPERATORS} for s in (-1, 1)},
            "checks": {"norm_h3": 0.0}, "seconds": 0.0}, q0


def test_the_arithmetic_of_a_row_on_known_functions():
    row, q0 = _made_up_row(12, slope=0.3, curvature=7.0)
    q = ev.row_quantities(row)
    assert abs(q["_hellmann_feynman"]) < 1e-12
    for name in ev.OPERATORS:
        assert abs(q[name]["K"] - 0.3 * q0[name]) < 1e-11                         # the cubic term does not enter
        assert abs(q[name]["K_three"] - (0.3 + 7.0e-4) * q0[name]) < 1e-11         # h^2 a_3 in the three-point formula
        assert q[name]["scaling_error"] < 1e-11 and q[name]["quadrature_step"] < 1e-12
    row5, _ = _made_up_row(12, slope=0.3, fifth=7.0)
    q5 = ev.row_quantities(row5)
    name = ev.OPERATORS[0]
    # the five-point formula's leading error is -4 h^4 a_5
    assert abs(q5[name]["K"] - (0.3 - 4 * 7.0e-8) * q0[name]) < 1e-11


def test_the_rule_on_made_up_rows():
    stored = ev.stored_rows()
    assert sorted(stored) == [10, 12, 14, 16, 18]
    top = stored[18]
    # the scaling part is the gradient of E_Q weighted with the dimensions
    assert abs(top["S"] + sum(top["c"][k] * ev.DIMENSIONS[k] * top["Q"][k] for k in ev.OPERATORS)) < 1e-25
    rows = {o: _made_up_row(o, slope)[0] for o, slope in ((10, 0.30001), (12, 0.3))}
    res, note = ev.apply_rule({12: rows[12]}, stored)
    assert res is None and "needed" in note
    res, note = ev.apply_rule(rows, stored)
    # made-up rows do not hold the stored unperturbed values: the guard says so and gives no value
    assert res is None and "differs from the stored value" in note
    for o in rows:
        for part in ("values", "values_low", "scaling"):
            for key, node in rows[o][part].items():
                scale = {n: float(node[n]) / float(rows[o]["values"]["0"][n]) for n in ev.OPERATORS} if part != "values" or key != "0" else None
                if scale is not None:
                    rows[o][part][key] = {n: mp.nstr(stored[12]["Q"][n] * scale[n], 30) for n in ev.OPERATORS}
        rows[o]["values"]["0"] = {n: mp.nstr(stored[12]["Q"][n], 30) for n in ev.OPERATORS}
    res, note = ev.apply_rule(rows, stored)
    assert res is not None, note
    c = top["c"]
    m12 = sum(c[k] * mp.mpf("0.3") * stored[12]["Q"][k] for k in ev.OPERATORS)
    m10 = sum(c[k] * mp.mpf("0.30001") * stored[12]["Q"][k] for k in ev.OPERATORS)
    assert abs(res["M"] - m12) < 1e-10 and abs(res["u_M_terms"]["basis"] - 2 * abs(m12 - m10)) < 1e-10
    assert abs(res["E_v"] - (top["S"] + m12)) < 1e-10
    assert abs(res["u_S"] - 2 * abs(top["S"] - stored[16]["S"])) < 1e-25
    assert abs(res["u"] - (res["u_S"] + res["u_M"])) < 1e-25
    rows[12]["checks"]["norm_h3"] = 2e-8
    res, note = ev.apply_rule(rows, stored)
    assert res is None and "quadrature check" in note


def test_the_stored_rows_and_the_value():
    """The stored rows give the stored value by the rule; nothing here is a published number."""
    out = W2 / "e6_recoil_v_23S.json"
    if not out.exists():
        assert not (ev.ROW_DIR / "o12.json").exists()       # the code and the rule are pushed before the rows
        return
    data = json.loads(out.read_text())
    rows = {o: json.loads((ev.ROW_DIR / f"o{o}.json").read_text()) for o in ev.OMEGAS if (ev.ROW_DIR / f"o{o}.json").exists()}
    res, note = ev.apply_rule(rows, ev.stored_rows())
    assert data["rule_outcome"] == note
    if res is None:
        assert "values" not in data
        return
    assert abs(mp.mpf(data["values"]["E_v"]) - res["E_v"]) < 1e-13
    assert abs(mp.mpf(data["u"]["E_v"]) - res["u"]) < 1e-2 * res["u"]
    assert abs(res["E_v"] - (res["S"] + res["M"])) < 1e-25
    assert abs(sum(res["coefficients"][k] * res["delta_M_Q"][k] for k in ev.OPERATORS) - res["E_v"]) < 1e-20


def test_the_diagnostic_row_outside_the_rule():
    """One row at Omega = 14 (988 functions), started before the rule was applied and read after the
    comparison (NOTES.md 21g). No rule reads it; this test states what it shows: the
    mass-polarization part is converged at Omega = 12, and the rule's basis term is generous."""
    row = json.loads((ev.ROW_DIR / "diagnostic_o14.json").read_text())
    assert row["omega"] == 14 and row["N"] == 988
    stored = ev.stored_rows()
    q14 = ev.row_quantities(row)
    assert ev.guards(row, q14, stored) == []
    assert max(q14[k]["scaling_error"] for k in ev.OPERATORS) < 3e-7
    c = stored[18]["c"]
    rows = {o: json.loads((ev.ROW_DIR / f"o{o}.json").read_text()) for o in ev.OMEGAS}
    m = {o: sum(c[k] * ev.row_quantities(rows[o])[k]["K"] for k in ev.OPERATORS) for o in rows}
    m[14] = sum(c[k] * q14[k]["K"] for k in ev.OPERATORS)
    steps = [m[10] - m[8], m[12] - m[10], m[14] - m[12]]
    assert abs(steps[0] - mp.mpf("4.6241e-5")) < 1e-9 and abs(steps[1] + mp.mpf("1.7224e-6")) < 1e-10
    assert abs(steps[2] - mp.mpf("1.2548e-7")) < 1e-10
    res, _ = ev.apply_rule(rows, stored)
    assert abs(res["M"] - m[12]) < 1e-25                                  # the rule does not read the diagnostic row
    assert 13 < res["u_M_terms"]["basis"] / (2 * abs(steps[2])) < 14      # its basis term against twice the next step
