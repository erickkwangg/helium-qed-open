"""Tests for N3, the blind check of RV1's retardation model (helium/derivation/n3/)."""
import importlib.util
import json
import os

import mpmath as mp
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N3 = os.path.join(ROOT, "helium", "derivation", "n3")


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(N3, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    import sys
    sys.path.insert(0, N3)
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.path.remove(N3)
    return mod


@pytest.fixture(autouse=True)
def _keep_mp_precision():
    old = mp.mp.dps
    yield
    mp.mp.dps = old


def test_derivation_checks_pass(tmp_path, monkeypatch):
    """Photon algebra, propagator, tau, the model's constant 0.2063 exactly, Mellin values."""
    d = _load("n3_derive")
    monkeypatch.setattr(d, "HERE", str(tmp_path))
    assert d.main()
    txt = (tmp_path / "n3_derive_output.txt").read_text()
    assert "(3/32) C_phi = -17/15 + EulerGamma + 11*log(2)/10" in txt
    assert "difference (exact): 0" in txt


def test_kernel_closed_form_and_sum_rules():
    k = _load("n3_kernel")
    mp.mp.dps = 30
    z = mp.mpc(0, mp.mpf("0.6"))
    assert abs(k.J(z) - k.J_series(z, 3000)) < mp.mpf("1e-22")
    assert abs(k.J(mp.mpf("1e-25")) - mp.mpf(3) / 2) < mp.mpf("1e-20")           # TRK
    t = mp.mpf("1e-4")
    assert abs((k.W(t) - 1.5 * t) / t**3 + mp.mpf(27) / 4) < mp.mpf("1e-5")    # alpha_d = 9/2
    mp.mp.dps = 40
    t = mp.mpf("1e10")
    assert abs((k.W(t) - 2 / t) * t ** mp.mpf(1.5) + 4) < mp.mpf("1e-3")        # -4 t^-3/2 tail


def test_kernel_bethe_log():
    k = _load("n3_kernel")
    mp.mp.dps = 40
    pts = [0, 0.1, 0.375, 1, 3, 10, 100, 1e3, 1e4, 1e6, 1e8, 1e10, 1e12, 1e14]
    L = mp.quad(lambda t: (2 * t / (1 + t**2) - k.W(t)) / 2, pts)
    L += mp.quad(lambda t: (2 * t / (1 + t**2) - 2 / t + 4 * t ** mp.mpf(-1.5)) / 2, [1e14, mp.inf])
    assert abs(L + mp.log(2) - mp.mpf("2.984128555765498")) < mp.mpf("1e-12")


def test_results_json_and_spot_recompute():
    with open(os.path.join(N3, "results.json")) as fh:
        res = json.load(fh)
    assert res["meta"]["written_before_comparison"] is True
    pts = res["T_ex_at_points"]
    assert set(pts) == {"0.1", "0.3", "1", "3", "10"}
    for v in pts.values():
        assert v["u_T_ex"] < 1e-12
    # independent coarse recomputation of T_ex(1) with a smaller grid
    t = _load("n3_tex")
    mp.mp.dps = 30
    g = t.Grid(12, tmin_exp=-8, tmax_exp=18)
    assert abs(g.T(1) - mp.mpf(pts["1"]["T_ex_20digits"])) < mp.mpf("1e-10")
    # small-s: (T - Phi7)/sqrt(s) approaches c_half
    small = res["small_s"]["table"]
    assert abs(small["1e-10"]["ratio_to_sqrt_s"] / res["small_s"]["c_half"] - 1) < 0.01
    # Phi7 at s = 1 is (4 pi/3)(ln(k0/2) + 0.2063...)
    assert abs(pts["1"]["Phi7"] - 4 * float(mp.pi) / 3 * (2.984128555765498 - float(mp.log(2)) + 0.20634423018413937)) < 1e-12
    # far zone: series matches within the size of the first omitted term (s^-8 scale)
    for s, row in res["large_s"]["table"].items():
        assert abs(row["difference"]) < 1e5 / float(s) ** 8   # first omitted term ~ 5e4/s^8


def test_comparison_with_rv1_recorded():
    """n3_compare.py's committed result: every compared RV1 number agrees under the stated rule."""
    with open(os.path.join(N3, "comparison.json")) as fh:
        cmp = json.load(fh)
    assert cmp["n_compared"] >= 190
    assert cmp["n_agree"] == cmp["n_compared"]
    names = " ".join(r["quantity"] for r in cmp["rows"])
    for key in ("T_ex(0.1)", "T_ex(10)", "Phi_7(1)", "E_rem(2s)", "E_rem(2p)", "E_rem(3d)",
                "small-s coefficient", "F3(10)", "constant of Phi_7"):
        assert key in names
    # the stricter first rule is kept and flagged exactly 4 numbers, all at the 6th decimal
    strict = open(os.path.join(N3, "n3_compare_output_strict_rule.txt")).read()
    assert "193 of 197 compared numbers agree" in strict
