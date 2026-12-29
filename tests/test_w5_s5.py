"""Tests of W5 run 10: task step 5, part 1, rule S5 (helium/w5/s5_vp_rad.py): E_VP, E_rad2 and E_rad3 of 2^3S, 2^3P
and He+(1s) from our own coefficients, second-order sums and expectation values; and its comparison with PYP21
Table 5 (helium/w5/compare_s5.py)."""

import copy
import json
import os
import sys
from pathlib import Path

import mpmath as mp
import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import compare_s5  # noqa: E402
import s5_vp_rad as s5  # noqa: E402


def _committed():
    return json.loads((W5 / "s5_values.json").read_text())


def test_evaluate_value_and_linear_u():
    """evaluate() gives the value and sum |dE/dx| u(x) of a polynomial, with Z and alpha substituted."""
    const = s5.constants()
    x, y = sp.symbols("Qa Qb")
    expr = s5.SYM["Z"] * x * y - 3 * x**2 + sp.log(s5.SYM["alpha"]) * y
    vals = {"Qa": (1.5, 1e-6), "Qb": (-0.25, 2e-6)}
    v, u, ub, budget = s5.evaluate(expr, vals, const)
    la = mp.log(const["alpha"])
    assert abs(v - (2 * 1.5 * -0.25 - 3 * 1.5**2 + la * -0.25)) < 1e-25
    d_a = 2 * -0.25 - 6 * 1.5
    d_b = 2 * 1.5 + la
    assert abs(u - (abs(d_a) * 1e-6 + abs(d_b) * 2e-6)) < 1e-18
    assert ub == 0.0 and set(budget) == {"Qa", "Qb"}
    with pytest.raises(KeyError):
        s5.evaluate(expr, {"Qa": (1.0, 0.0)}, const)


def test_d9_guard_and_a_negative_control():
    d9 = json.loads((W5 / "d9_vp_qbasis.json").read_text())
    assert s5.guard_d9(d9)
    bad = copy.deepcopy(d9)
    bad["coefficients"]["Q6T"] = "13/63"  # the printed electron-electron coefficient
    assert not s5.guard_d9(bad)


def test_values_reproduced_from_the_inputs():
    """The committed values follow from the committed inputs (the rule re-applied in memory, nothing written)."""
    res = _committed()
    assert res["rule"] == "S5" and res["all_guards_pass"] is True
    const = s5.constants()
    d9 = json.loads((W5 / "d9_vp_qbasis.json").read_text())
    d11 = json.loads((W5 / "d11_rad23.json").read_text())
    vp = s5.vp_expression(d9)
    rad, _ = s5.rad_expressions(d11)
    for st in s5.STATES:
        vals, guards = s5.helium_inputs(st)
        assert all(guards.values())
        for name, expr in (("E_VP", vp), ("E_rad2", rad["rad2"]), ("E_rad3", rad["rad3"])):
            v, u, ub, _ = s5.evaluate(expr, vals, const)
            stored = res["values"][st][name]
            assert abs(v - mp.mpf(stored["value"])) < 1e-12
            assert f"{u:.2e}" == stored["u_num"] and f"{ub:.2e}" == stored["u_B50"]


def test_vp3_term_and_hydrogenic_column():
    res = _committed()["values"]
    for st, q6t_term in (("2^3S", 0.000922815663177), ("2^3P", 0.00254604462034)):
        assert abs(float(res[st]["E_VP_parts"]["Q6T_term"]) - q6t_term) < 1e-14
    # He+(1s): our Uehling 1S constants and Wichmann-Kroll, by hand from V61, V60 and 19/45 - pi^2/27
    a = 1 / mp.mpf(s5.INV_ALPHA)
    Z = 2
    ue = Z**6 / mp.pi * (-mp.mpf(2) / 15 * mp.log((Z * a) ** -2) + (-mp.mpf(1289) / 1575 + 4 * mp.log(2) / 15))
    wk = (mp.mpf(19) / 45 - mp.pi**2 / 27) * Z**6 / mp.pi
    assert abs(mp.mpf(res["He+(1S)"]["E_VP"]["value"]) - (ue + wk)) < 1e-12
    assert abs(mp.mpf(res["He+(1S)"]["E_rad2"]["value"]) - 32 * mp.mpf("-21.55447") / mp.pi**2) < 1e-12


def test_comparison_reproduced():
    stored = json.loads((W5 / "compare_s5.json").read_text())
    ours = _committed()
    assert set(stored) == {f"{t} {s}" for t in compare_s5.TERMS for s in compare_s5.STATES}
    for key, row in stored.items():
        term, st = key.split(" ")
        o = ours["values"][st][term]
        p = mp.mpf(row["table5"])
        ulp = mp.mpf(10) ** (-len(row["table5"].split(".")[1]))
        U = float(o["u_num"]) + float(ulp) / 2
        assert compare_s5.verdict(float(mp.mpf(o["value"]) - p), U) == row["verdict"]
        assert row["explained"] is True
    assert stored["E_VP 2^3S"]["verdict"] == "disagree (unconfirmed)"
    assert stored["E_VP 2^3P"]["verdict"] == "disagree (unconfirmed)"
    assert stored["E_VP He+(1S)"]["verdict"] == "agree"
    assert stored["E_rad2 2^3S"]["verdict_truncation"] == "agree"


def test_printed_formula_differs_from_ours_only_by_vp3():
    ours = _committed()
    const = ours["constants"]
    for st in ("2^3S", "2^3P"):
        o = ours["values"][st]["E_VP"]
        pf = compare_s5.printed_formula("E_VP", st, o["budget"], const)
        q6t = mp.mpf(o["budget"]["Q6T"]["value"])
        assert abs(mp.mpf(o["value"]) - pf + mp.mpf(13) / 126 * q6t / mp.pi) < 1e-12


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_s5.check_sources(os.environ["W5_SOURCES"]) == []
