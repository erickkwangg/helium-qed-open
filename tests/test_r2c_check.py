"""Tests for task R2c, the blind checker re-run of the H-B analysis (exploratory, D-002).

They check the checker's own code (helium/allorder-crosscheck/check-r2/r2c_check.py)
and that its committed results still agree with R2's (compare_with_r2.py).
"""
import importlib.util
import json
import random
from pathlib import Path

import mpmath as mp
import pytest

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "helium" / "allorder-crosscheck" / "check-r2"


def load(name):
    spec = importlib.util.spec_from_file_location(name, DIR / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


@pytest.fixture(scope="module")
def r2c():
    return load("r2c_check")


@pytest.fixture(scope="module")
def inputs(r2c):
    return r2c.load_inputs()


@pytest.fixture(scope="module")
def res50(r2c, inputs):
    return r2c.analyse(inputs, 50)


@mp.workdps(50)
def test_classifiers(r2c):
    one = mp.mpf(1)
    assert r2c.verdict(one, one) == "agree"
    assert r2c.verdict(-3 * one, one) == "in between"
    assert r2c.verdict(-3 * one - mp.mpf("1e-30"), one) == "disagree"
    assert r2c.gap_test(one, one, 0 * one, 0 * one) == "gap-compatible"
    assert r2c.gap_test(4 * one, 0 * one, one, 0 * one) == "gap-excluded"
    assert r2c.gap_test(2 * one, 0 * one, one, 0 * one) == "gap-undetermined"
    table = {("disagree", "gap-compatible"): "O1", ("disagree", "gap-excluded"): "O2",
             ("disagree", "gap-undetermined"): "O2", ("in between", "gap-compatible"): "O3",
             ("in between", "gap-excluded"): "O4", ("in between", "gap-undetermined"): "O4",
             ("agree", "gap-excluded"): "O5", ("agree", "gap-compatible"): "O6",
             ("agree", "gap-undetermined"): "O6"}
    for (v, g), o in table.items():
        assert r2c.outcome(v, g) == o


@mp.workdps(50)
def test_half_unit(r2c):
    for printed, h in (("-21.554 47", "5e-6"), ("0.01687", "5e-6"), ("-0.48289(4)", "5e-6"),
                       ("-0.04740930", "5e-9"), ("0", "0.5")):
        assert abs(r2c.half_unit(printed) - mp.mpf(h)) < mp.mpf("1e-45")


def test_fit_reproduces_polynomials(r2c):
    with mp.workdps(50):
        xs = [mp.mpf(z) / 137 for z in (10, 12, 14, 16, 18, 20, 24)]
        us = [mp.mpf(1) / (k + 1) for k in range(len(xs))]
        rows = [r2c.basis("F3", x, mp.log(x**-2)) for x in xs]
        C = r2c.wls_weights(rows, us)
        ys = [mp.mpf(3) - 2 * x + 5 * x**2 - 7 * x**3 for x in xs]
        b0 = mp.fsum(C[0][i] * ys[i] for i in range(len(xs)))
        assert abs(b0 - 3) < mp.mpf("1e-40")


@mp.workdps(60)
def test_gates_and_plan_numbers(r2c, inputs, res50):
    g = r2c.gates(inputs, res50)
    assert all(g[k]["pass"] for k in ("I1", "I2", "I3", "I4"))
    assert res50["V"] == ["A-F1", "A-F2", "A-G2", "B-F1"]
    assert res50["V_X1"] == ["A-F1", "A-F2", "A-G2", "B-F1", "B-F2", "B-G2", "C-F1"]
    # plan section 8 table, as printed (rounded)
    d = res50["design"]
    printed = {"2^3S_1": ("0.0355", "0.0017", "0.0376", "0.0112"),
               "2^3P_0": ("0.0510", "0.0016", "0.0531", "0.0164"),
               "2^3P_2": ("0.0487", "0.0018", "0.0515", "0.0155")}
    for s, (ud, uc, um, uq) in printed.items():
        assert abs(d[s]["u_data"] - mp.mpf(ud)) < mp.mpf("5e-5")
        assert abs(d[s]["u_coef"] - mp.mpf(uc)) < mp.mpf("5e-5")
        assert abs(d[s]["U_min"] - mp.mpf(um)) < mp.mpf("5e-5")
        assert abs(d[s]["u_quad"] - mp.mpf(uq)) < mp.mpf("5e-5")
    lin = d["joint"]["linear"]
    assert abs(lin["Ubar_min"] - mp.mpf("0.0474")) < mp.mpf("5e-5")
    assert not lin["O5_possible"]
    assert abs(lin["separate_needs_mean_umodel_below"] - mp.mpf("0.0056")) < mp.mpf("5e-5")
    assert d["joint"]["quadrature_X1"]["O5_possible"]


@mp.workdps(60)
def test_design_does_not_use_data_values(r2c, inputs, res50):
    """U_min, V and V(X1) must not change when every all-order value is replaced
    by random digits (the uncertainties and printed decimals are kept)."""
    rnd = random.Random(20261213)
    scr = json.loads(json.dumps(inputs))
    scr["states"] = {s: d for s, d in scr["states"].items()}
    for s, d in scr["states"].items():
        d["points"] = {int(z): p for z, p in d["points"].items()}
        for z, p in d["points"].items():
            p["Gse"] = f"{rnd.uniform(-1, 1):.5f}"
            p["Gvp"] = f"{rnd.uniform(0, 0.1):.5f}"
            p["dE2ph"] = f"{rnd.uniform(-3, -1):.6f}"
    res = r2c.analyse(scr, 50)
    assert res["V"] == res50["V"] and res["V_X1"] == res50["V_X1"]
    for s in r2c.STATES:
        for v in r2c.VARIANTS:
            a, b = res["states"][s]["fits"][v], res50["states"][s]["fits"][v]
            assert abs(a["U_min"] - b["U_min"]) < mp.mpf("1e-40")
            assert abs(a["U_min_quad"] - b["U_min_quad"]) < mp.mpf("1e-40")
        # ...while the extrapolated value does change
        assert abs(res["states"][s]["fits"]["A-F2"]["b0"] - res50["states"][s]["fits"]["A-F2"]["b0"]) > mp.mpf("1e-3")


@mp.workdps(60)
def test_committed_results_regenerate(r2c, res50):
    committed = json.loads((DIR / "r2c_results.json").read_text())
    for s in r2c.STATES:
        p, c = res50["primary"]["per_state"][s], committed["primary"]["per_state"][s]
        for k in ("D", "U", "b0", "u_model"):
            assert abs(p[k] - mp.mpf(c[k])) < mp.mpf("1e-25")
        assert p["verdict"] == c["verdict"] == "in between"
        assert p["gap"] == c["gap"] == "gap-compatible"
    assert res50["primary"]["joint"]["outcome"] == committed["primary"]["joint"]["outcome"] == "O3"
    assert res50["X1"]["joint"]["outcome"] == committed["X1"]["joint"]["outcome"] == "O3"


def test_agrees_with_r2():
    cmp = load("compare_with_r2")
    assert cmp.main() == 0
