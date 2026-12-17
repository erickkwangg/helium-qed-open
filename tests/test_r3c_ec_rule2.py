"""R3c (blind checker), run 8: tests of helium/checks/r3c/ec_rule2.py (rule EC-2 for E_C, NOTES.md 5j), on made-up
points only (no real point is used): the small-psi bound, the fallback to EC-1's psi guard, and the check guards
G9, G10 and G11."""
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import ec_rule1 as r1  # noqa: E402
import ec_rule2 as r2  # noqa: E402
from test_r3c_ec_rule1 import made_up  # noqa: E402


def checks(F, s3=1e-9, t_next=None, noise_next=1e-12, repro=0.0, same=1.0):
    t10 = F[10] - F[9]
    if t_next is None:
        t_next = 0.6 * t10
    return {"C16_n8": (F[8] + s3, 1e-12), "C16_n9": (F[9] + s3, 1e-12), "C16_n10": (F[10] + s3, 1e-12),
            "C11": (F[10] + t_next, noise_next), "C11_repro10": (F[10] + repro, 0.0), "S14_energy_same": (same, 0.0)}


def test_small_psi_of_opposite_signs_is_bounded():
    P, F, ds = made_up(psi=(2.8e-9, -4.5e-10))
    assert r1.apply(P)["outcome"] != "value"            # EC-1 rejects these psi steps
    res = r2.apply(P, checks(F))
    assert res["outcome"] == "value", res
    assert res["T_psi"] == 0.0
    assert res["psi"]["small"]
    t = F[10] - F[9]
    rr = t / (F[9] - F[8])
    T_geo = t * rr / (1 - rr)
    T_pow, _ = r1.power_tail(t, rr, 10)
    T_deg = T_pow if abs(T_pow) >= abs(T_geo) else T_geo
    T_d = ds[4] * 0.25 / 0.75
    assert res["V"] == pytest.approx(F[10] + T_deg + T_d, abs=1e-15)
    u = 2 * abs(t) + abs(T_deg) + 2 * abs(ds[4]) + abs(T_d) + 2 * 2.8e-9 + 1e-11 + 1e-12
    assert res["u"] == pytest.approx(u, rel=1e-6)


def test_large_psi_falls_back_to_ec1():
    P, F, _ = made_up(psi=(-4e-7, -1.2e-7))
    res1 = r1.apply(P)
    res2 = r2.apply(P, checks(F))
    assert res1["outcome"] == "value" and res2["outcome"] == "value", (res1, res2)
    assert not res2["psi"]["small"]
    assert res2["V"] == pytest.approx(res1["V"], abs=1e-16)
    assert res2["u"] == pytest.approx(res1["u"], rel=1e-12)
    P, F, _ = made_up(psi=(-4e-7, +1.2e-7))
    res = r2.apply(P, checks(F))
    assert res["outcome"] != "value"
    assert not res["guards"]["G8 psi (EC-1's, only if the psi direction is not small)"]


def test_check_points_do_not_move_the_value():
    P, F, _ = made_up(psi=(2.8e-9, -4.5e-10))
    a = r2.apply(P, checks(F, s3=1e-9, t_next=-1e-9))
    b = r2.apply(P, checks(F, s3=-3e-9, t_next=-5e-8))
    assert a["outcome"] == b["outcome"] == "value"
    assert a["V"] == b["V"] and a["u"] == b["u"]


def test_g9_rejects_a_large_new_psi_step():
    P, F, _ = made_up(psi=(2.8e-9, -4.5e-10))
    res = r2.apply(P, checks(F, s3=6e-9))
    assert res["outcome"] != "value"
    assert not res["guards"]["G9 psi check"]
    assert "rejected V" in res and "V" not in res


@pytest.mark.parametrize("t_next", [+1e-11, -2e-7])
def test_g10_rejects_a_rising_or_growing_next_step(t_next):
    P, F, _ = made_up(psi=(2.8e-9, -4.5e-10))
    res = r2.apply(P, checks(F, t_next=t_next))
    assert not res["guards"]["G10 degree check"]


def test_g10_accepts_a_next_step_just_inside_the_last_one():
    P, F, _ = made_up(psi=(2.8e-9, -4.5e-10))
    t10 = F[10] - F[9]
    res = r2.apply(P, checks(F, t_next=0.99 * t10))
    assert res["outcome"] == "value", res
    assert res["checks"]["next point"] >= res["V"] - res["u"]     # the band test is implied by the step test


def test_g10_rejects_a_noisy_next_point():
    P, F, _ = made_up(psi=(2.8e-9, -4.5e-10))
    res = r2.apply(P, checks(F, noise_next=1e-3))
    assert not res["guards"]["G10 degree check"]


@pytest.mark.parametrize("kw", [{"repro": 1e-12}, {"same": 0.0}])
def test_g11_rejects_a_failed_reproduction(kw):
    P, F, _ = made_up(psi=(2.8e-9, -4.5e-10))
    res = r2.apply(P, checks(F, **kw))
    assert not res["guards"]["G11 reproduction"]


def test_missing_check_point_gives_no_value():
    P, F, _ = made_up()
    C = checks(F)
    del C["C11"]
    res = r2.apply(P, C)
    assert res["missing"] == ["C11"]
    assert res["outcome"] == "no value: a point is missing"
