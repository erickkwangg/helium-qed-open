"""Task N1c (checker): fast checks of the independent numerics (helium/derivation/n1c/n1c_numerics.py)."""

import importlib.util
import json
import pathlib

import mpmath as mp
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
DIR = ROOT / "helium" / "derivation" / "n1c"


def _load():
    spec = importlib.util.spec_from_file_location("n1c_numerics", DIR / "n1c_numerics.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def setup():
    old = mp.mp.dps          # restore the caller's precision (importing the module sets 50)
    N = _load()
    mp.mp.dps = 40
    resp = N.Response(n_disc=80, n_mom=12, h_c=mp.mpf("0.2"), x_c=(-70, 130))
    TF = N.TFunction(resp, h=mp.mpf("0.2"), x_range=(-45, 40))
    yield N, resp, TF
    mp.mp.dps = old


def test_sum_rules_and_bethe_log(setup):
    N, resp, _ = setup
    for p, ex in [(0, 1), (-1, 2), (-2, mp.mpf(9) / 2), (-3, mp.mpf(43) / 4), (1, mp.mpf(2) / 3)]:
        assert abs(resp.S(p) - ex) < mp.mpf("1e-18"), p
    # 1s Bethe logarithm (Rydberg units) from the same oscillator strengths
    assert abs(resp.bethe_log_ry() - mp.mpf("2.98412855576549761")) < mp.mpf("1e-15")


def test_T_values_against_committed(setup):
    N, _, TF = setup
    data = json.loads((DIR / "n1c_numerics.json").read_text())
    for s in ["0.0823", "1.2"]:
        assert abs(TF.total(s) - mp.mpf(data["T"][s]["total"])) < mp.mpf("1e-12")
        assert abs(TF.classT(s) - mp.mpf(data["T"][s]["classT"])) < mp.mpf("1e-12")


def test_small_s_alpha7_and_half_power(setup):
    N, resp, TF = setup
    lnk0 = resp.bethe_log_ry()
    # s = 1e-4: the coarse test grid (step 0.2, response good to ~1e-22) is too coarse for smaller s
    s = mp.mpf("1e-4")
    rt = (TF.total(s) - N.phi7_tot(s, lnk0)) / mp.sqrt(s)
    rT = (TF.classT(s) - N.phi7_T(s, lnk0)) / mp.sqrt(s)
    # committed run: -27.7957534943 (total) and -26.2920889586 (RV1's mechanism); they tend to the
    # half-power coefficients -28.908 and -27.366 as s -> 0 (n1c_numerics_output.txt section 3)
    assert abs(rt - mp.mpf("-27.7957534943")) < 1e-6
    assert abs(rT - mp.mpf("-26.2920889586")) < 1e-6


def test_committed_json_consistency():
    data = json.loads((DIR / "n1c_numerics.json").read_text())
    for name in ["2^3S", "2^3P"]:
        for om in ["6", "8", "10"]:
            d = data["states"][name][om]
            assert abs(float(d["beyond_a6"]) - float(d["a7"]) - float(d["remainder"])) < 1e-10
            assert abs(float(d["Q3_exact"]) - float(d["Q3_quadrature"])) < 1e-9
    for orb in ["3d", "2p", "2s"]:
        assert abs(float(data["hydrogenic"][orb]["norm"]) - 1) < 1e-12


def test_comparison_output_if_present():
    path = DIR / "n1c_comparison.json"
    if not path.exists():
        pytest.skip("comparison not yet run")
    comp = json.loads(path.read_text())
    assert all(r["quoted_found_in_claim"] for r in comp["rows"])
    assert comp["total"] == len(comp["rows"])
