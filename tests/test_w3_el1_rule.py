"""W3 run 11: tests of rule E1a's code (helium/w3/el1_rule.py) that use NO helium row: the assembly of E0(K) and the
fits on the exactly known He+(1s) response, the guard functions on a made-up pair, and the logic of the rule.
The last test reads the stored outcome, if it exists."""
import json
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w3"))

import el1_rule  # noqa: E402
import el1_tail  # noqa: E402
import el1_ver  # noqa: E402

pytestmark = pytest.mark.slow


def hydrogen_pair(scale=1.0):
    """A made-up "row": all of k P_L1 of He+(1s) (run 1's exact response) sits in the P_ver half, on the nodes of
    el1_ver.gl_grid; the P_pwf half is zero. `scale` multiplies the response."""
    k, w, last = el1_ver.gl_grid()
    same = {"omega_s": 6, "omega_p": 4, "ladder": ["5"], "bulk44": 4, "N_P": 1, "amax": 1, "cmax": 1, "E": -2.0, "s": 1.0}
    ve = dict(same, k=[float(x) for x in k], k_P_ver=[scale * el1_tail.kp_h(float(x)) for x in k],
              gl={"edges": el1_ver.EDGES, "n": 5, "weights": [float(x) for x in w], "last": last},
              omegas=[1.0], beta=[1.0], checks={"b_quadrature_error": 0.0, "uu": [0.0]})
    pw = dict(same, omegas=[1.0], alpha=[0.0], beta=[1.0], check1_b_quadrature_error=0.0, check4_trk=2.0,
              check2_closure=-33.988, check2_own_A1=-33.989, check3={"psi_g": 0.0, "norm_ratio_minus_1": 0.0})
    return el1_rule.make_pair(pw, ve)


def hydrogen_c():
    h = el1_tail.hydrogen_constants()
    return {"A1": h["A"], "B1": h["B"], "C1": h["C"], "D1": h["D"]}


def test_e0_and_every_form_on_the_exact_hydrogen_response():
    """With He+ as the "row" and its own constants, rho = 1 and E0(K) = E_L1(He+) at every K: this tests the low
    integral, each subtracted term, the prefactor and the tail. Every form of the rule then returns E_L1(He+)."""
    pair, c = hydrogen_pair(), hydrogen_c()
    exact = el1_tail.el1_hydrogen()
    for K in el1_rule.GRIDS["G10"]:
        assert abs(el1_rule.e0(pair, K, c) - exact) < 2e-6, K
    for grid, form, _ in el1_rule.VARIANTS:
        E, resid, _m = el1_rule.est(pair, c, grid, form)
        assert abs(E - exact) < 2e-4 and resid < 1e-5, (grid, form)
    # a wrong sign of one subtracted term is seen
    wrong = dict(c, D1=-c["D1"])
    assert abs(el1_rule.e0(pair, 1000, wrong) - exact) > 1


def test_guard_functions_on_the_made_up_pair(monkeypatch):
    pair, c = hydrogen_pair(), hydrogen_c()
    monkeypatch.setattr(el1_rule.el1_pwf, "own_a1", lambda omega: c["A1"])
    d = el1_rule.delta(pair, c)
    assert d["largest"] < 1e-3 and min(d["k"]) >= 300 and max(d["k"]) <= 3000
    fit = el1_rule.c5(pair, c)
    assert abs(fit["A"]) < 1e-6 and abs(fit["D"]) < 1e-2
    checks, ok = el1_rule.guard1(*pair)
    assert ok and checks["ver_k_quadrature"] < 1e-7
    bad = (dict(pair[0], check4_trk=2.001), pair[1])
    assert not el1_rule.guard1(*bad)[1]
    with pytest.raises(AssertionError):
        el1_rule.make_pair(dict(pair[0], N_P=2), pair[1])


def test_rule_logic_missing_rows_and_total():
    c, cu = el1_rule.load_constants()
    assert cu["D1"] == 1.0e-3 and abs(c["A1"] + 33.989031786) < 1e-8
    res = el1_rule.apply_rule({}, {}, c, cu)
    assert res["value"] is None and "S10_P6_low_b6_x2" in res["why"]["missing rows"]
    assert el1_rule.total(res)["value"] is None
    tot = el1_rule.total({"value": -1.0, "u": 0.5})
    assert abs(tot["value"] - (-1.0 + 335.8601459585248 - 1095.0551776640445)) < 1e-9
    assert abs(tot["u"] - (0.5 + 0.02343412552751506 + 0.03977160861394641)) < 1e-12
    assert abs(tot["minus_He+"]["value"] - (tot["value"] + 785.107134343)) < 1e-8
    assert el1_rule.VARIANTS[0] == ("G9", "PW", "rule") and el1_rule.LIMITS["delta"] == 2.0


def test_stored_outcome_if_present():
    f = ROOT / "helium" / "w3" / "el1_23S.json"
    if not f.exists():
        pytest.skip("rule E1a has not been applied yet")
    stored = json.loads(f.read_text())["rule"]
    if stored["value"] is None:
        assert "why" in stored
        return
    assert abs(stored["u"] - sum(stored["budget"].values())) < 1e-12
    assert stored["value"] == stored["est_V"] == stored["forms"]["PW on G9"]
    tot = json.loads((ROOT / "helium" / "w3" / "el_23S.json").read_text())["rule"]
    assert abs(tot["value"] - sum(p["value"] for p in tot["parts"].values())) < 1e-12
    assert abs(tot["u"] - sum(p["u"] for p in tot["parts"].values())) < 1e-12


def test_explore_script_fit_names_its_coefficients():
    """el1_explore_run11.coefficients is the rule's fit with every coefficient named: on made-up data of the form
    PW it returns the coefficients put in, and its E equals the rule's."""
    import el1_estimator_test as et
    import el1_explore_run11 as ex
    Ks = np.array(el1_rule.G9, float)
    x = Ks ** -0.5
    y = -45.0 - x * (-5.0 + 0.3 * np.log(Ks)) - 8.0 * x**2 + 0.002 * Ks / 1000
    co = ex.coefficients(Ks, y, "PW")
    assert abs(co["E"] + 45.0) < 1e-8 and abs(co["p"] + 5.0) < 1e-6 and abs(co["t"] - 0.3) < 1e-6
    assert abs(co["q"] - 8.0) < 1e-5 and abs(co["m"] - 0.002) < 1e-8
    assert abs(et.fit(Ks, y, "PW")[0] - co["E"]) < 1e-9


def test_stored_s_side_vectors_carry_their_labels():
    """The S-side vectors of P_pwf stored in run 11 (helium/w3/el1_s_cache/) load, and each carries the Omega_S and
    the order that el1_pwf.build checks before it uses a cache."""
    cache = ROOT / "helium" / "w3" / "el1_s_cache"
    for name, omega, order, n in (("S10_order8.npz", 10, 8, 411), ("S6_order10.npz", 6, 10, 118)):
        z = np.load(cache / name)
        assert int(z["omega_s"]) == omega and int(z["s_order"]) == order
        assert z["b"].shape == (n,) and z["gv"].shape == (n,) and np.all(np.isfinite(z["b"])) and float(z["sum_norm"]) > 0
