"""W3 run 28: tests of rule E1P's code (helium/w3/el1_p_rule.py) that form NO estimate from a helium row: the
assembly of E0(K) and the fits on the exactly known He+(1s) response put in place of a row, the guard functions
on that made-up pair, the logic of the rule, and the stored inputs of its terms (c) and (t). The last test reads
the stored outcome, if it exists."""
import json
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for p in ("wavefunctions", "w2", "checks/h5", "w3"):
    sys.path.insert(0, str(ROOT / "helium" / p))

import el1_p_rule as rule  # noqa: E402
import el1_tail  # noqa: E402
import el1_ver  # noqa: E402

pytestmark = pytest.mark.slow
W3 = ROOT / "helium" / "w3"


def hydrogen_pair(scale=1.0):
    """A made-up "row": all of k P_L1 of He+(1s) (run 1's exact response) sits in the 3P^e family of the P_ver
    half, on the nodes of el1_ver.gl_grid; the 3S^e family has a pole state whose split pieces are zero; the P_pwf
    half is zero."""
    k, w, last = el1_ver.gl_grid()
    K = k.size
    same = {"omega_s": 10, "omega": 5, "steep_omega": 5, "rungs": ["5"], "cross": False, "amax": 1, "cplus": 0,
            "spectators": [], "E": -2.0, "s": 1.0}
    zero = [0.0] * K
    fam = lambda om, pv: {"omegas": om, "beta": [1.0] * len(om), "P_ver": pv, "negative_omegas": int(om[0] < 0),   # noqa: E731
                          "check1_b_quadrature_error": 0.0, "checks": {"uu": zero}}
    fams = {"S": fam([-0.042, 1.0], zero), "Pe": fam([1.0], [scale * el1_tail.kp_h(float(x)) / float(x) for x in k]),
            "D": fam([2.0], zero)}
    fams["S"]["pole"] = {"omega_1": -0.042, "beta_1": 1.0, "check3_split_rel": zero, "check4_H4_of_state_1_minus_E4_23S": 0.0,
                         "split": {"R": zero, "L": zero, "L_pole": 0.0, "Q0": 0.0, "Q1": 0.0, "check5_split_rel": zero}}
    ve = dict(same, k=[float(x) for x in k], k_P_ver=[scale * el1_tail.kp_h(float(x)) for x in k], families=fams,
              gl={"edges": [float(e) for e in el1_ver.EDGES], "n": 5, "weights": [float(x) for x in w], "last": last})
    pfam = lambda om: {"omegas": om, "alpha": [0.0] * len(om), "beta": [1.0] * len(om), "negative_omegas": int(om[0] < 0),   # noqa: E731
                       "check1_b_quadrature_error": 0.0}
    pw = dict(same, families={"S": pfam([-0.042, 1.0]), "Pe": pfam([1.0]), "D": pfam([2.0])}, trk=2.0,
              closure_minus_A1_HA_side=0.001)
    return rule.make_pair(pw, ve)


def hydrogen_c():
    h = el1_tail.hydrogen_constants()
    return {"A1": h["A"], "B1": h["B"], "C1": h["C"], "D1": h["D"]}


def test_e0_and_every_form_on_the_exact_hydrogen_response():
    """With He+ as the "row" and its own constants, rho = 1 and E0(K) = E_L1(He+) at every K: this tests the low
    integral through el1_p_ver.low_integrals, each subtracted term, the prefactor and the tail. Every form of the
    rule then returns E_L1(He+)."""
    pair, c = hydrogen_pair(), hydrogen_c()
    exact = el1_tail.el1_hydrogen()
    for K in rule.GRIDS["G10"]:
        assert abs(rule.e0(pair, K, c) - exact) < 2e-6, K
    for grid, form, _ in rule.VARIANTS:
        E, resid, _m, _p = rule.est(pair, c, grid, form)
        assert abs(E - exact) < 2e-4 and resid < 1e-5, (grid, form)
    assert abs(rule.e0(pair, 1000, dict(c, D1=-c["D1"])) - exact) > 1          # a wrong sign is seen


def test_guard_functions_on_the_made_up_pair(monkeypatch):
    pair, c = hydrogen_pair(), hydrogen_c()
    monkeypatch.setattr(rule.el1_p_pwf, "own_a1", lambda omega, order=10: c["A1"])
    d = rule.delta(pair, c)
    assert d["largest"] < 1e-3 and min(d["k"]) >= 300 and max(d["k"]) <= 3000
    fit = rule.c5(pair, c)
    assert abs(fit["A"]) < 1e-6 and abs(fit["D"]) < 1e-2
    checks, ok = rule.guard1(*pair)
    assert ok and checks["ver_k_quadrature"] < 1e-7
    assert not rule.guard1(dict(pair[0], trk=2.001), pair[1])[1]
    two = dict(pair[1], families=dict(pair[1]["families"], D=dict(pair[1]["families"]["D"], negative_omegas=1)))
    assert not rule.guard1(pair[0], two)[1]
    with pytest.raises(AssertionError):
        rule.make_pair(dict(pair[0], omega=4), pair[1])
    rule.make_pair(dict(pair[0], rungs=["5", "10"]), pair[1], mixed=("rungs",))   # a declared mixed pair is allowed


def test_rule_logic_missing_rows_and_total():
    c, cu = rule.load_constants()
    assert abs(cu["D1"] - 1.1795e-3) < 1e-6 and abs(c["A1"] + 31.97754276) < 1e-8 and abs(c["B1"] - 44.74376241) < 1e-8
    res = rule.apply_rule({}, {}, c, cu)
    assert res["value"] is None and "S10_O5_gl5" in res["why"]["missing rows"] and "S6_O4_o8" in res["why"]["missing rows"]
    assert "S8_O4_gl5" in res["why"]["missing rows"] and rule.PAIRS["S8/O4"] == ("S8_O4", "S8_O4_gl5")
    assert rule.total(res)["value"] is None
    tot = rule.total({"value": -1.0, "u": 0.5})
    assert abs(tot["value"] - (-1.0 + 319.1713124718552 - 1045.2785672053285)) < 1e-9
    u2 = 0.2061089913666702 - 0.0028829109288039945 + 0.034
    assert abs(tot["u"] - (0.5 + u2 + 0.08622467682817282)) < 1e-12 and abs(u2 - 0.2372) < 1e-4
    assert abs(tot["minus_He+"]["value"] - (tot["value"] + 785.107134343)) < 1e-8
    assert rule.VARIANTS[0] == ("G9", "PW", "rule") and rule.LIMITS["delta"] == 2.0
    assert rule.PAIRS["V"] == ("S10_O5", "S10_O5_gl5")


def test_inputs_of_terms_c_and_t():
    ratio, cases = rule.exact_case_ratio()
    assert 1.10e-3 < ratio < 1.13e-3 and {k: round(abs(v["p"]), 1) for k, v in cases.items()} == {"1.01": 4.7, "1.02": 9.0, "0.98": 10.4}
    assert abs(min(abs(v["p"]) for v in cases.values()) - rule.T_P_MIN) < 0.01
    ver = {n: json.loads((W3 / "el1_p_ver_rows" / (n + ".json")).read_text()) for n in rule.ORDER_ROWS}
    d, term = rule.order_bound(ver)
    assert d < 5e-9 and 0 < term < 1e-3


@pytest.mark.skipif(not (W3 / "el1_23P.json").exists(), reason="rule E1P not applied yet")
def test_stored_outcome_is_consistent():
    out = json.loads((W3 / "el1_23P.json").read_text())
    r = out["rule"]
    if r["value"] is None:
        assert r["why"]
        return
    assert abs(r["u"] - sum(r["budget"].values())) < 1e-12 and r["value"] == r["est_V"]
    assert abs(r["value"] - r["forms"]["PW on G9"]) < 1e-12
    tot = json.loads((W3 / "el_23P.json").read_text())["rule"]
    assert abs(tot["value"] - sum(p["value"] for p in tot["parts"].values())) < 1e-9
    assert abs(tot["u"] - sum(p["u"] for p in tot["parts"].values())) < 1e-12
