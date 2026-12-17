"""R3c (blind checker), run 9: tests of helium/checks/r3c/eb_rule1.py (rule EB-1 for E_B, NOTES.md 5o). The bordered solve
is checked against eb_sing.augmented_solve and run_ebc.second_order on a small real basis; the rule itself only on made-up
points (no real point is used)."""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import eb_rule1 as r  # noqa: E402
import eb_sing  # noqa: E402
import eb_store  # noqa: E402
import ec_rule1 as r1  # noqa: E402
import ops  # noqa: E402
import run_ebc  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402


def test_bordered_equals_augmented_and_plain(tmp_path):
    path = small_state(tmp_path)
    q = ops.rule(nR=4, nq=4, nr=6, graded0=12, q_levels=14)
    out, N = eb_store.store(path, 2, "q", "q", (640,), outdir=str(tmp_path), quads={"q": q}, kind="sum")
    prims, b, a_k, alpha, beta, energy, kind = r.load_store(out)
    assert kind == "sum" and len(b) == N
    bo = r.Bordered(prims, energy)
    where = {tuple(p): i for i, p in enumerate(prims)}
    sets = r.probe_sets(b, a_k, alpha, beta)
    for n, deep in ((1, ()), (2, ()), (2, (640,))):
        idx = sorted(where[k] for k in r.keyed(run_ebc.ladder_basis(n, +1, deep)))
        got = bo.solve(idx, sets)
        ref, coef = eb_sing.augmented_solve(bo.pl.A, b, a_k, alpha, beta, idx, probes=sets[1:])
        for (F, _, _), want in zip(got, ref):
            assert F == pytest.approx(r.WEIGHT * want, rel=1e-13)
        assert got[0][2] == pytest.approx(coef, rel=1e-12)
        basis = [run_ebc.ladder_basis(2, +1, (640,))[i] for i in idx]
        plain = run_ebc.second_order(basis, +1, energy, [b[idx]])[0]
        assert got[0][1] == pytest.approx(r.WEIGHT * plain, rel=1e-12)
        assert got[0][0] < got[0][1] < 0                       # chi_s' lowers the value; both negative
    rows = r.solve_named(bo, sets, {"x": idx})
    assert rows["x"][0] == got[0][0] and rows["x"][1] == max(abs(g[0] - got[0][0]) for g in got[1:])


def made_up(ratio=0.55, depth_ratio=0.25, psi=(-4e-8, -1.5e-8), noise10=1e-11, coef=1.002, s3=-5e-9, t_next=None,
            noise_next=1e-10, repro=0.0, consistent=1.0, dq=1e-12, dq_b=1e-14, noise_c16=1e-11):
    P = {}
    F = {6: -0.01870}
    for n in range(7, 11):
        F[n] = F[n - 1] - 5e-6 * ratio ** (n - 7)
    for n in range(6, 11):
        P[f"F14_n{n}"] = (F[n], 1e-12, F[n] + 2e-3, coef)
    P["F14_n10"] = (F[10], noise10, F[10] + 2e-3, coef)
    ds = {k: -1e-7 * depth_ratio ** (k - 1) for k in range(1, 5)}
    for n in (8, 9, 10):
        vals = {4: F[n]}
        for k in (3, 2, 1, 0):
            vals[k] = vals[k + 1] - ds[k + 1]
        for k in range(4):
            P[f"F14_n{n}_D{k}"] = (vals[k], 1e-12, vals[k] + 2e-3, coef)
        P[f"F12_n{n}"] = (F[n] - psi[1], 1e-12, 0.0, coef)
        P[f"F10_n{n}"] = (F[n] - psi[1] - psi[0], 1e-12, 0.0, coef)
        P[f"C16_n{n}"] = (F[n] + s3, noise_c16, 0.0, coef)
    P["F10_n8_D1"] = (-0.0187, 1e-12, -0.017032 + dq_b, coef)
    P["L3_n8_D1"] = (-0.017032, 0.0, None, None)
    P["Q10_n10"] = (P["F10_n10"][0] + dq, 1e-12, 0.0, coef)
    t10 = F[10] - F[9]
    P["C11"] = (F[10] + (ratio * t10 if t_next is None else t_next), noise_next, 0.0, coef)
    P["C11_repro10"] = (F[10] + repro, 1e-12, 0.0, coef)
    P["store_consistent"] = (consistent, 0.0, None, None)
    return P, F, ds


def test_value_and_its_parts():
    P, F, ds = made_up()
    res = r.apply(P)
    assert res["outcome"] == "value", res
    assert res["n*"] == 10
    t = F[10] - F[9]
    rr = t / (F[9] - F[8])
    T_geo = t * rr / (1 - rr)
    T_pow, _ = r1.power_tail(t, rr, 10)
    T_deg = T_pow if abs(T_pow) >= abs(T_geo) else T_geo
    T_d = ds[4] * 0.25 / 0.75
    s_max = 4e-8                                       # small next to U_deg (about 1e-6): bounded by 2 s_max, no tail
    assert res["psi"]["small"] and res["T_psi"] == 0.0
    assert res["V"] == pytest.approx(F[10] + T_deg + T_d, abs=1e-15)
    u = 2 * abs(t) + abs(T_deg) + 2 * abs(ds[4]) + abs(T_d) + 2 * s_max + 1e-12 + 1e-14 + 1e-11
    assert res["u"] == pytest.approx(u, rel=1e-6)


def test_large_psi_direction_takes_a_geometric_tail_or_fails():
    P, F, _ = made_up(psi=(-4e-6, -1.2e-6), s3=-4e-7)
    res = r.apply(P)
    assert res["outcome"] == "value", res
    rp = 0.3
    assert res["T_psi"] == pytest.approx(-1.2e-6 * rp / (1 - rp), rel=1e-6)
    P, F, _ = made_up(psi=(-4e-6, +1.2e-6))
    res = r.apply(P)
    assert res["outcome"] != "value" and not res["guards"]["G8 psi"]


def test_noisy_n10_lowers_n_star():
    P, F, _ = made_up(noise10=2e-8, s3=-5e-9)
    P["C16_n9"] = (F[9] - 5e-9, 1e-11, 0.0, 1.0)
    res = r.apply(P)
    assert res["n*"] == 9
    assert res["checks"]["next point"] == F[10]           # G10 then reads the n = 10 point of the series


@pytest.mark.parametrize("kw, guard", [({"coef": 1.06}, "G7 coefficient of chi_s'"),
                                       ({"dq": 2e-8}, "G6 quadrature"),
                                       ({"dq_b": -2e-8}, "G6 quadrature")])
def test_guards_before_the_checks(kw, guard):
    res = r.apply(made_up(**kw)[0])
    assert res["outcome"] != "value" and not res["guards"][guard]


@pytest.mark.parametrize("kw, guard", [({"s3": -2e-7}, "G9 psi check"),
                                       ({"noise_c16": 2e-8}, "G9 psi check"),
                                       ({"t_next": +1e-11}, "G10 degree check"),
                                       ({"t_next": -3e-6}, "G10 degree check"),
                                       ({"noise_next": 1e-3}, "G10 degree check"),
                                       ({"repro": 1e-12}, "G11 reproduction"),
                                       ({"consistent": 0.0}, "G11 reproduction")])
def test_check_guards(kw, guard):
    res = r.apply(made_up(**kw)[0])
    assert res["outcome"] != "value" and not res["guards"][guard]
    assert "rejected V" in res and "V" not in res


def test_check_points_do_not_move_the_value():
    a = r.apply(made_up(s3=-1e-9, t_next=-1e-9)[0])
    b = r.apply(made_up(s3=+5e-8, t_next=-5e-7)[0])
    assert a["outcome"] == b["outcome"] == "value"
    assert a["V"] == b["V"] and a["u"] == b["u"]


def test_missing_point_gives_no_value():
    P = made_up()[0]
    del P["Q10_n10"]
    res = r.apply(P)
    assert res["missing"] == ["Q10_n10"] and res["outcome"] == "no value: a point is missing"


def test_store_names():
    assert os.path.basename(r.store_path(14)) == \
        "eb_single_14_P_10_deep10240_40960_163840_655360_ladder4_ladder4q30_sum.npz"
    assert os.path.basename(r.store_path(14, extra="_extra_n10", n=11)) == \
        "eb_single_14_P_11_deep10240_40960_163840_655360_ladder4_ladder4q30_sum_extra_n10.npz"
    assert os.path.basename(r.store_path(10, "ladder5", "ladder4q40")) == \
        "eb_single_10_P_10_deep10240_40960_163840_655360_ladder5_ladder4q40_sum.npz"
    assert json.dumps(r.DEEP) == json.dumps(r1.DEEP)
    assert np.isclose(r.WEIGHT, 2 / 3)
