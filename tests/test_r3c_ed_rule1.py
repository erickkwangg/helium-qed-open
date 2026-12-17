"""R3c (blind checker), run 13: tests of helium/checks/r3c/ed_rule1.py (rule ED-1 for E_D, NOTES.md 5ae) and ed_store.py. The
rule is checked on made-up points only (no real point is used); the stores on a small real state with a coarse rule: their
parts join to the whole, their columns are those of ed_sing and run_ed, and the bordered solve on them is nested in Omega."""
import json
import math
import os
import sys

import mpmath
import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import de  # noqa: E402
import ed_rule1 as r  # noqa: E402
import ed_sing  # noqa: E402
import ed_store  # noqa: E402
import ops  # noqa: E402
import run_ed  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402

BASE = -0.0038
T = {5: -14.7e-6, 6: -6.6e-6, 7: -2.4e-6, 8: -1.0e-6}
MU = {2: -4.1e-6, 3: -12.4e-6, 4: -0.43e-6, 5: -0.08e-6}


def made_up(**over):
    P = {}
    x = BASE
    P["F14_O4_m5"] = [x, 1e-11, 0.98, 1.0]
    for o in (5, 6, 7, 8):
        x += T[o]
        P[f"F14_O{o}_m5"] = [x, 1e-11, 0.98, 1.0]
    f14 = x
    y = f14 - sum(MU.values())
    P["F14_O8_m1"] = [y, 1e-11, 1.0, 1.0]
    for m in (2, 3, 4):
        y += MU[m]
        P[f"F14_O8_m{m}"] = [y, 1e-11, 1.0, 1.0]
    assert abs(y + MU[5] - f14) < 1e-18
    P["F12_O8_m5"] = [f14 - 3e-8, 1e-11, 0.98, 1.0]
    P["F10_O8_m5"] = [f14 - 13e-8, 1e-11, 0.98, 1.0]
    P["F10_O8_m5_5ad"] = [f14 - 13e-8, 0.0, None, None]
    P["Q10"] = [f14 - 13e-8 + 4e-15, 1e-11, 0.98, 1.0]
    P["C16"] = [f14 + 1e-8, 1e-11, 0.98, 1.0]
    P["C9"] = [f14 - 0.4e-6, 1e-10, 0.98, 1.0]
    P["C9_repro8"] = [f14, 1e-11, 0.98, 1.0]
    P["Cm6"] = [f14 - 0.02e-6, 1e-10, 0.98, 1.0]
    for k in ("12", "14", "14c9", "16"):
        P[f"consistent_{k}"] = [1.0, 0.0, None, None]
    for k, val in over.items():
        P[k] = val
    return P, f14


def test_made_up_points_give_a_value_with_the_stated_parts():
    P, f14 = made_up()
    out = r.apply(P)
    assert out["outcome"] == "value", out
    # degree tail by hand: the larger of the geometric and the power-law tail at Omega 8
    rr = T[8] / T[7]
    geo = T[8] * rr / (1 - rr)
    q = math.log(rr) / math.log(7 / 8)
    pw = float(T[8] * mpmath.mpf(8) ** q * mpmath.zeta(q, 9))
    T_deg = pw if abs(pw) >= abs(geo) else geo
    rm = MU[5] / MU[4]
    T_m = MU[5] * rm / (1 - rm)
    assert out["T_deg"] == pytest.approx(T_deg, rel=1e-12)
    assert out["T_m"] == pytest.approx(T_m, rel=1e-12)
    assert out["T_psi"] == 0.0                       # s_max = 1e-7 <= 0.1 U_deg
    assert out["V"] == pytest.approx(f14 + T_deg + T_m, rel=1e-14)
    U = (2 * abs(T[8]) + abs(T_deg)) + (2 * abs(MU[5]) + abs(T_m)) + 2e-7 + 4e-15 + 1e-11
    assert out["u"] == pytest.approx(U, rel=1e-6)
    assert sum(out["u parts"].values()) == pytest.approx(out["u"], rel=1e-14)


@pytest.mark.parametrize("over, guard", [
    ({"F14_O6_m5": None}, "G3 monotone"),
    ({"F14_O8_m4": None}, "G4 m direction"),
    ({"C9": None}, "G10 degree check"),
    ({"Cm6": None}, "G11 m check"),
    ({"consistent_16": [0.0, 0.0, None, None]}, "G2 reproduction"),
    ({"F10_O8_m5_5ad": None}, "G2 reproduction"),
    ({"F14_O8_m5": "coef"}, "G7 coefficient sums"),
    ({"C16": None}, "G9 psi check"),
    ({"Q10": None}, "G6 quadrature"),
    ({"F12_O8_m5": None}, "G8 psi"),
    ({"F14_O7_m5": "noise"}, "G1 rounding"),
])
def test_each_guard_can_fail(over, guard):
    P, f14 = made_up()
    key = next(iter(over))
    if key == "F14_O6_m5":
        P[key][0] = P["F14_O5_m5"][0] + 1e-9                        # a rising step
    elif key == "F14_O8_m4":
        P[key][0] = f14 + 0.25e-6                                    # mu_5/mu_4 = 0.25/0.26 = 0.96 > 0.9
    elif key == "C9":
        P[key][0] = f14 - 1.5e-6                                     # larger than |t_8|
    elif key == "Cm6":
        P[key][0] = f14 - 0.2e-6                                     # larger than |mu_5|
    elif key == "F10_O8_m5_5ad":
        P[key][0] = P["F10_O8_m5"][0] + 1e-12                        # the reproduction misses by 1e-12
    elif key == "F14_O8_m5" and over[key] == "coef":
        P[key][2] = 0.85
    elif key == "C16":
        P[key][0] = f14 + 1e-5
    elif key == "Q10":
        P[key][0] = P["F10_O8_m5"][0] + 2e-8
    elif key == "F12_O8_m5":
        P[key][0] = f14 + 5e-6                                       # large psi steps of opposite sign
        P["F10_O8_m5"][0] = f14 - 1e-6
        P["F10_O8_m5_5ad"][0] = f14 - 1e-6
        P["Q10"][0] = f14 - 1e-6
    elif key == "F14_O7_m5":
        P[key][1] = 2e-8
    else:
        P.update(over)
    out = r.apply(P)
    assert out["outcome"].startswith("no value"), out
    assert out["guards"][guard] is False


def test_a_missing_point_gives_no_value():
    P, _ = made_up()
    del P["Cm6"]
    out = r.apply(P)
    assert out["outcome"] == "no value: a point is missing" and out["missing"] == ["Cm6"]


def test_columns_interleave_y_and_z():
    z = {"b": np.arange(3.0), "a_y": np.array([[1.0, 2, 3], [4, 5, 6]]), "a_z": np.array([[7.0, 8, 9], [10, 11, 12]]),
         "beta": np.array([[0.1, 0.2], [0.3, 0.4]])}
    b, cols, beta = r.columns(z, 2)
    assert np.array_equal(cols, [[1, 2, 3], [7, 8, 9], [4, 5, 6], [10, 11, 12]])
    assert np.array_equal(beta, [0.1, 0.2, 0.3, 0.4])


def test_subset_order_is_de_sets():
    assert ed_store.keys(ed_store.subset(0, 8)) == ed_store.keys(de.de_set(8, "5/2", "4/5"))
    k9 = ed_store.keys(ed_store.subset(9, 9))
    assert len(k9) == 110 and all(a + b + c == 9 for _, a, b, c in k9)
    parts = sum((ed_store.keys(ed_store.subset(0, 8, i, 3)) for i in range(3)), [])
    assert parts == ed_store.keys(ed_store.subset(0, 8))


@pytest.fixture(scope="module")
def small(tmp_path_factory):
    d = tmp_path_factory.mktemp("ed1")
    path = small_state(d)
    q = ops.rule(nR=4, nq=4, nr=6, graded0=12, q_levels=14)
    return d, path, q


def test_store_parts_join_and_match_the_direct_calls(small, monkeypatch):
    d, path, q = small
    monkeypatch.setattr(ed_store, "OUT", str(d))
    monkeypatch.setattr(ed_store, "state_path", lambda m: path)
    p_all, _ = ed_store.store_ab(3, "q", 0, 2, 2, quad=q)
    z = {k: np.array(v) for k, v in np.load(p_all).items()}
    state = ops.load_state(path)
    basis = ed_store.subset(0, 2)
    assert np.array_equal(z["b"], run_ed.b_vector(state, basis, q))
    ay, az, beta = ed_sing.a_beta_damped(state, basis, q, [(0.5, 1), (0.5, 2)])
    assert np.array_equal(z["a_y"], ay) and np.array_equal(z["a_z"], az) and np.array_equal(z["beta"], beta)
    assert json.loads(str(z["keys"])) == ed_store.keys(basis)
    with open(path) as fh:
        assert str(z["energy"]) == json.load(fh)["energy"]
    # two parts, joined: the same functions in the same order, the same numbers up to rounding (BLAS blocks differ)
    for i in range(2):
        ed_store.store_ab(3, "q", 0, 2, 2, i, 2, quad=q)
    zj = np.load(ed_store.join(3, "q", 0, 2, 2, 2))
    assert str(zj["keys"]) == str(z["keys"]) and np.array_equal(zj["beta"], z["beta"])
    for k in ("b", "a_y", "a_z"):
        assert np.allclose(zj[k], z[k], rtol=1e-12, atol=0)


def test_nested_solves_on_a_small_store(small, monkeypatch):
    d, path, q = small
    monkeypatch.setattr(ed_store, "OUT", str(d))
    monkeypatch.setattr(ed_store, "state_path", lambda m: path)
    ed_store.store_ab(3, "q", 0, 2, 2, quad=q)
    ed_store.store_alpha(3, "q", 2, quad=q)
    z = np.load(ed_store.path(3, "q", "ab", 0, 2, 2))
    za = np.load(ed_store.path(3, "q", "alpha", jmax=2))
    b, cols, beta = r.columns(z, 2)
    basis = ed_store.subset(0, 2)
    A = r.amatrix(basis, ed_store._energy(3))
    out = r.solve_named(A, basis, (b, cols, beta, za["alpha"]),
                        {"O1m1": (1, 1, None), "O2m1": (2, 1, None), "O2m2": (2, 2, None)})
    assert out["O2m1"][0] <= out["O1m1"][0] + 1e-15 and out["O2m2"][0] <= out["O2m1"][0] + 1e-15
    assert all(v[1] < 1e-9 for v in out.values())
