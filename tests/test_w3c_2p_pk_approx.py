"""W3c run 85: he_2p_pk_approx (the 2³S vector of 2³P's ³S channel refined by approximate solves) against
he_2p_pk.Channels' ball-solve refinement, the opt-in flags in he_2p_pwf.rows, he_2p_verk.channel_data,
he_2p_ver_lnk.rows and he_2p_pwf_gap's driver, and the stored rows built with them on r2xq (helium/checks/w3c/NOTES.md
section 101). Fast except one slow test (he_2p_verk.channel_data both ways, about a minute)."""
import inspect
import json
import os
import sys

import flint
import mpmath as mp
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_pk as pk  # noqa: E402
import he_2p_pk_approx as pka  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402
import he_2p_ver_lnk as vl  # noqa: E402
import he_2p_verk as vk  # noqa: E402

BASES = ((2, ("10", "40")), (3, ()))


@pytest.fixture(scope="module")
def pairs():
    return {key: (pk.Channels(key[0], steep=key[1]), pka.Channels(key[0], steep=key[1])) for key in BASES}


def _max_abs(m):
    return max(abs(m[i, 0].mid()) for i in range(m.nrows()))


def test_same_vector_and_pole(pairs):
    """On two small bases the approximate refinement gives the ball route's s to 1e-80, k0 to 1e-100, and c and the
    residue A to 1e-80 relative; the channel sizes, N and E are the same."""
    old = flint.ctx.prec
    flint.ctx.prec = 384
    try:
        for a, b in pairs.values():
            assert {L: d["n"] for L, d in a.data.items()} == {L: d["n"] for L, d in b.data.items()}
            assert (a.N - b.N).mid() == 0 and (a.E - b.E).mid() == 0
            assert _max_abs(a.data["S"]["s"] - b.data["S"]["s"]) < 1e-80
            assert abs((a.k0 - b.k0).mid()) < 1e-100
            assert abs(((a.data["S"]["c"] - b.data["S"]["c"]) / a.data["S"]["c"]).mid()) < 1e-80
            assert abs(((a.A - b.A) / a.A).mid()) < 1e-80
    finally:
        flint.ctx.prec = old


def test_deflation_holds_with_approximate_vector(pairs):
    """With the approximately refined s, the deflated ³S form (pole A/(k0 - k) plus the shifted smooth part) equals the
    plain ball solve of the ³S channel at k = 1 and 10 to 1e-60 relative, and the whole P(k) equals the ball route's."""
    for a, b in pairs.values():
        with b._ctx():
            for kk in (1, 10):
                k = flint.arb(kk)
                pole, smooth_s = b.A / (b.k0 - k), b.s_smooth(k)
                plain = b.plain("S", k)
                assert abs(((pole + smooth_s - plain) / plain).mid()) < 1e-60
                pa, sa = a.total(k)
                pb, sb = b.total(k)
                assert abs(((pa + sa - pb - sb) / (pa + sa)).mid()) < 1e-60


def test_flags_default_to_the_ball_route():
    """The run 85 options are opt-in: he_2p_pwf.rows(approx=False), he_2p_verk.channel_data(approx_s=False) and
    he_2p_ver_lnk.rows(approx_s=False) by default, and he_2p_pk.Channels itself has no such option (it is left as it was,
    since rule HE2P-E3's and HE2P-E2's row code import it)."""
    assert inspect.signature(pw.rows).parameters["approx"].default is False
    assert inspect.signature(vk.channel_data).parameters["approx_s"].default is False
    assert inspect.signature(vl.rows).parameters["approx_s"].default is False
    assert list(inspect.signature(pk.Channels.__init__).parameters) == ["self", "omega", "prec", "extra", "steep"]
    assert list(inspect.signature(pka.Channels.__init__).parameters) == ["self", "omega", "prec", "extra", "steep"]


@pytest.mark.slow
def test_verk_approx_s_matches_ball_route():
    """he_2p_verk.channel_data with approx_s=True gives the ball route's ³S vector s to 1e-80, k0 to 1e-100 and c to
    1e-80 relative (omega 2, ladder r4, ³S only; about a minute)."""
    a = vk.channel_data(2, "r4", 1, channels=("S",))
    b = vk.channel_data(2, "r4", 1, channels=("S",), approx_s=True)
    old = flint.ctx.prec
    flint.ctx.prec = vk.PREC
    try:
        da, db = a["ch"]["S"], b["ch"]["S"]
        assert _max_abs(da["s"] - db["s"]) < 1e-80
        assert abs((a["k0"] - b["k0"]).mid()) < 1e-100
        assert abs(((da["c"] - db["c"]) / da["c"]).mid()) < 1e-80
    finally:
        flint.ctx.prec = old


def _pwf(name):
    return json.load(open(pg.OUT))[f"4 {name}"]


def test_r2xq_pwf_record():
    """P_pwf's build on r2xq at omega 4 (run 85, he_2p_pk_approx.Channels): r2xa's channels plus 6 x (24, 24, 72)
    functions, the dense k nodes, Phi and delta psi as on r2xa (A1's direct parts and E2 equal), check (a) at k = 1
    (the deflated form against approximate plain solves) to 1e-80 (measured 1.3e-84 to 5.7e-83)."""
    r, a = _pwf("r2xq"), _pwf("r2xa")
    assert r["approx"] is True and "approx" not in a
    assert r["channels"] == {L: a["channels"][L] + 6 * n for L, n in (("S", 24), ("Pe", 24), ("De", 72))}
    assert r["channels"] == {"S": 646, "Pe": 585, "De": 1702}
    assert tuple(e["k"] for e in r["rows"]) == pg.KS_DENSE
    assert r["A1 direct"] == a["A1 direct"] and r["E2"] == a["E2"] and r["N_dpsi"] == 238
    (chk,) = [e["(a)"] for e in r["rows"] if "(a)" in e]
    assert all(abs(float(v)) < 1e-80 for v in chk.values()), chk


def test_pwf_second_bottom_step():
    """At omega 4 P_pwf's second bottom step (r2xa -> r2xq) is 4.7 % of the first (r2x -> r2xa) for the delta psi part
    in I1 over [0, 1e4] (-0.0583 against -1.2371) and 3.9 % to 5.3 % of it at every node from k = 10 to 1e5; for the Q
    part 8.5 % (-0.0479 against -0.5665), 3.7 % at k = 10 rising to 12.5 % at 1e5. The delta psi gap falls only from
    9.19e-5 to 8.62e-5 (the Q gap from 2.52e-3 to 6.0e-4)."""
    b = pg.second()
    mp.mp.dps = 30
    dv, qv = b["B"], b["Q"]
    assert abs(dv["first"]["integral"] + mp.mpf("1.23706")) < 1e-4
    assert abs(dv["second"]["integral"] + mp.mpf("0.058314")) < 1e-5
    q = [x for _, _, _, x in dv["nodes"]]
    assert len(q) == 14 and 0.039 < min(q) and max(q) < 0.053, q
    assert abs(qv["first"]["integral"] + mp.mpf("0.56646")) < 1e-4
    assert abs(qv["second"]["integral"] + mp.mpf("0.047880")) < 1e-5
    q = [x for _, _, _, x in qv["nodes"]]
    assert len(q) == 14 and 0.036 < min(q) and max(q) < 0.126, q
    assert abs(b["gaps"]["r2xa"]["B"] - mp.mpf("9.19072e-5")) < 1e-9
    assert abs(b["gaps"]["r2xq"]["B"] - mp.mpf("8.62457e-5")) < 1e-9
    assert abs(b["gaps"]["r2xq"]["Q"] - mp.mpf("6.00606e-4")) < 1e-8


def test_ver_s_part_bottom_steps():
    """P_ver's ³S part at omega 4: r2xa (r2x plus 15, 30, 60; 502 functions) takes 102 % of the density step r2x -> halfx
    in I1 over [0, 1e4] (0.0752 against 0.0736) and 92 % to 108 % of it at every node from k = 10 to 1e5; the second
    bottom step r2xa -> r2xq (646 functions, s refined approximately) adds 0.0123, 16.4 % of the first (12 % to 19 % at
    every node from k = 300 to 1e5). At omega 2 the two steps alternate: +19.70, then -11.60."""
    import he_2p_ver_pe as pe
    allr = json.load(open(vl.OUT))
    # W3c run 141: task W3c3's `drows 4 r2xa` job (DGX Spark) adds a "De" entry to this record; this test is ³S and ³Pᵉ
    assert {L: n for L, n in allr["4 r2xa"]["sizes"].items() if L != "De"} == {"Pe": 441, "S": 502}
    assert "S approx" not in allr["4 r2xa"]
    assert allr["4 r2xq"]["sizes"] == {"Pe": 585, "S": 646} and allr["4 r2xq"]["S approx"] is True
    assert allr["2 r2xq"]["sizes"] == {"Pe": 193, "S": 224} and allr["2 r2xq"]["S approx"] is True
    tab, ia, i_f = pe.band(4, "r2xa", "halfx", "r2x", "S")
    assert abs(ia - mp.mpf("0.075172")) < 1e-5 and abs(i_f - mp.mpf("0.073648")) < 1e-5
    q = [x for _, _, _, x in tab]
    assert len(q) == 14 and 0.92 < min(q) and max(q) < 1.09, q
    tab, i1, i2 = pe.second(4, "r2xq", "r2xa", "r2x", "S")
    assert abs(i2 - mp.mpf("0.012331")) < 1e-5 and 0.16 < i2 / i1 < 0.17
    q = [x for k, _, _, x in tab if k >= 300]
    assert len(q) == 11 and 0.11 < min(q) and max(q) < 0.2, q
    _, i1, i2 = pe.second(2, "r2xq", "r2xa", "r2x", "S")
    assert abs(i1 - mp.mpf("19.696")) < 1e-2 and abs(i2 + mp.mpf("11.604")) < 1e-2


def test_ver_top_step_on_the_dense_bottom():
    """The top step 40 960 -> 655 360 of P_ver at omega 4 on the dense bottom (r2xa -> r2xxa, r2xx plus 15, 30, 60): the
    ³Pᵉ part moves by 4.3e-6 in I1 over [0, 1e4], against 3.0e-3 on the sparse bottom (r2x -> r2xx), about 700 times
    less, and by at most 1.9 % of the sparse bottom's step at every node from k = 10 to 3 000; the ³S part by 1.0e-5
    against 3.6e-5. r2xxa holds 537 ³Pᵉ and 598 ³S functions (s refined approximately)."""
    import he_2p_ver_pe as pe
    r = json.load(open(vl.OUT))["4 r2xxa"]
    assert r["sizes"] == {"Pe": 537, "S": 598} and r["S approx"] is True
    tab, i_s, i_d = pe.top(4, "Pe")
    assert abs(i_s - mp.mpf("0.0030307")) < 1e-6 and abs(i_d - mp.mpf("4.336e-6")) < 1e-8
    assert 600 < i_s / i_d < 800
    q = [x for k, _, _, x in tab if k <= 3000]
    assert len(q) == 8 and 0 < min(q) and max(q) < 0.019, q
    _, i_s, i_d = pe.top(4, "S")
    assert abs(i_s - mp.mpf("3.634e-5")) < 1e-8 and abs(i_d - mp.mpf("1.014e-5")) < 1e-8


def test_pwf_top_step_on_the_dense_bottom():
    """P_pwf's top step 40 960 -> 655 360 at omega 4 on the dense bottom (r2xa -> r2xxa; 598, 537, 1 558 functions,
    check (a) to 1e-80): the delta psi part moves by -6.2e-6 in I1 over [0, 1e4] (sparse bottom r2x -> r2xx: -1.7e-4),
    the Q part by -0.0096 (sparse: -0.0493, 5.1 times more)."""
    r = _pwf("r2xxa")
    assert r["approx"] is True and r["channels"] == {"S": 598, "Pe": 537, "De": 1558}
    (chk,) = [e["(a)"] for e in r["rows"] if "(a)" in e]
    assert all(abs(float(v)) < 1e-80 for v in chk.values()), chk
    top = pg.bottom()["top steps"]
    assert abs(top["r2xxa - r2xa"]["B"]["integral"] + mp.mpf("6.2233e-6")) < 1e-8
    assert abs(top["r2xx - r2x"]["B"]["integral"] + mp.mpf("1.71475e-4")) < 1e-8
    assert abs(top["r2xxa - r2xa"]["Q"]["integral"] + mp.mpf("0.0096342")) < 1e-6
    assert abs(top["r2xx - r2x"]["Q"]["integral"] + mp.mpf("0.0493192")) < 1e-6
