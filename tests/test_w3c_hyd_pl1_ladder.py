"""W3c run 86: P_L1's channel ladders in helium's shape on one-electron states (helium/checks/w3c/hyd_pl1_ladder.py,
NOTES.md section 102). One electron only; no helium number. The stored rows are read, not rebuilt, except one small
record, which is rebuilt at three nodes."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import hyd_pl1_ladder as hl  # noqa: E402


def _store():
    return json.load(open(hl.ROWS))


def _I(name, Z, lab, dmin, steep=hl.STEEP_N):
    key = f"{name} Z{Z} {lab} core{hl.CORE_N} steep{steep}" if lab in hl.LADDERS else f"{name} Z{Z} {lab}"
    rec = _store()[key]
    return hl.integral(rec, dmin), rec


def test_ladders_are_helium_ladders():
    import he_2p_pwf as pw
    import he_2p_pwf_gap as pg
    for lab in ("r2", "half", "r2x"):
        assert hl.LADDERS[lab] == tuple(pw.LADDERS[lab])
    for lab in ("r2a", "r2xa", "r2xq", "r2xxa"):
        assert hl.LADDERS[lab] == tuple(pg.EXTRA[lab])
    assert set(hl.LADDERS["r2xql"]) - set(hl.LADDERS["r2xq"]) == {"1.25", "2.5", "5"}


def test_matrices_and_sources():
    out = hl.check()
    assert out["L96 parts sum - Rows.kp"] < 1e-100
    for key, val in out.items():
        if key != "L96 parts sum - Rows.kp":
            assert val < 1e-110, (key, val)


def test_stored_rows_rebuild():
    rec = _store()["1s Z2 r2 core6 steep2"]
    g = hl.GRows("1s", 2, hl.funcs_of("r2", 2, hl.CORE_N, hl.STEEP_N, "1s"))
    assert g.n == rec["functions"] == 24
    with mp.workdps(60):
        for k in ("10", "1000", "100000"):
            d, v = g.parts(k)
            assert abs(mp.mpf(d.mid().str(60, radius=False)) - mp.mpf(rec["rows"][k][0])) < mp.mpf("1e-50")
            assert abs(mp.mpf(v.mid().str(60, radius=False)) - mp.mpf(rec["rows"][k][1])) < mp.mpf("1e-50")


def test_reference_ladders_agree():
    with mp.workdps(60):
        for name, Z, dmin, tol in (("1s", 2, 0, 1e-17), ("2p", 1, 1, 1e-13), ("2p", 2, 1, 1e-11)):
            (d0, v0), _ = _I(name, Z, "L240", dmin)
            (d1, v1), _ = _I(name, Z, "L200", dmin)
            assert abs(d1 - d0) < tol and abs(v1 - v0) < tol


@pytest.mark.parametrize("name,Z,dmin,bound", [("1s", 2, 0, 0.02), ("2p", 2, 1, 0.05)])
def test_second_bottom_step_bounds_the_rest_for_a_compact_electron(name, Z, dmin, bound):
    with mp.workdps(60):
        ref, _ = _I(name, Z, "L240", dmin)
        a, _ = _I(name, Z, "r2xa", dmin)
        q, _ = _I(name, Z, "r2xq", dmin)
        for i in (0, 1):
            assert abs((q[i] - ref[i]) / (q[i] - a[i])) < bound


def test_second_bottom_step_does_not_bound_the_rest_for_the_diffuse_2p():
    with mp.workdps(60):
        ref, _ = _I("2p", 1, "L240", 1)
        a, _ = _I("2p", 1, "r2xa", 1)
        q, _ = _I("2p", 1, "r2xq", 1)
        ratios = [abs((q[i] - ref[i]) / (q[i] - a[i])) for i in (0, 1)]
        assert ratios[0] > 0.15 and ratios[1] > 0.4, ratios


def test_diffuse_2p_gap_is_an_offset_on_the_grid_and_lies_below_the_bottom():
    """The offset in k P equals the gap from k = 100 on, so the rows' I1 over [10, K] moves by about gap x K (section
    97's rule for helium's delta psi part); a 1s gap is not on the grid."""
    st = _store()
    with mp.workdps(60):
        A1 = mp.mpf(-7) / 48                    # -7 Z^4/48 at Z = 1
        ref = st["2p Z1 L240"]["rows"]
        for lab in ("r2", "r2xa", "r2xq"):
            rec = st[f"2p Z1 {lab} core6 steep2"]
            gap = mp.mpf(rec["lim_d"]) - A1
            for k in ("100", "1000", "10000", "100000"):
                off = mp.mpf(rec["rows"][k][0]) - mp.mpf(ref[k][0])
                assert 0.95 < off / gap < 1.15, (lab, k, off / gap)
        low = mp.mpf(st["2p Z1 r2xql core6 steep2"]["lim_d"]) - A1
        q = mp.mpf(st["2p Z1 r2xq core6 steep2"]["lim_d"]) - A1
        top = mp.mpf(st["2p Z1 r2xxa core6 steep2"]["lim_d"]) - A1
        xa = mp.mpf(st["2p Z1 r2xa core6 steep2"]["lim_d"]) - A1
        assert abs(low / q) < 1e-5                # 1.25, 2.5 and 5 take it away
        assert abs((top - xa) / xa) < 1e-3        # the top does not touch it
        ref, _ = _I("2p", 1, "L240", 1)
        for lab in ("r2", "r2xq"):
            (d, _), rec = _I("2p", 1, lab, 1)
            assert 0.95 < (d - ref[0]) / ((mp.mpf(rec["lim_d"]) - A1) * (hl.K - 10)) < 1.05
        (d, _), rec = _I("1s", 2, "r2xq", 0)
        assert abs(d - _I("1s", 2, "L240", 0)[0][0]) < 1e-3 * (mp.mpf(rec["lim_d"]) + 32) * hl.K


def test_sparse_bottom_vertex_part_grows_with_the_top():
    with mp.workdps(60):
        for name, Z, dmin in (("1s", 2, 0), ("2p", 1, 1), ("2p", 2, 1)):
            ref, _ = _I(name, Z, "L240", dmin)
            a, _ = _I(name, Z, "r2xa", dmin)
            x, _ = _I(name, Z, "r2xxa", dmin)
            assert abs(x[1] - ref[1]) > 5 * abs(a[1] - ref[1])


def test_diffuse_2p_gap_with_a_second_core_exponent():
    st = _store()
    with mp.workdps(60):
        A1 = mp.mpf(-7) / 48
        plain = mp.mpf(st["2p Z1 r2xq core6 steep2"]["lim_d"]) - A1
        core2 = mp.mpf(st["2p Z1 r2xq core6 steep2 core+2.5"]["lim_d"]) - A1
        five = mp.mpf(st["2p Z1 r2xq5 core6 steep2"]["lim_d"]) - A1
        assert abs(core2 / plain) < 1e-4          # a core at 2.5 takes nearly all of it
        assert 0.1 < five / plain < 0.2           # one steep exponent at 5 takes 85 %


def test_diffuse_2p_gap_falls_with_the_cores_powers():
    st = _store()
    with mp.workdps(60):
        A1 = mp.mpf(-7) / 48
        for lab in ("r2", "r2xq"):
            gaps = [mp.mpf(st[f"2p Z1 {lab} core{cn} steep2"]["lim_d"]) - A1 for cn in (4, 5, 6, 7, 8)]
            assert all(1.5 < a / b < 3.0 for a, b in zip(gaps, gaps[1:])), (lab, gaps)
