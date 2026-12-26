"""W3c run 87: P_pwf of 2³P at omega 4 on channel ladders with steep pairs below the ladders' bottom 10, r2xq5 (r2xq
plus 5) and r2xql (r2xq plus 5/4, 5/2 and 5), run 86's one-electron proposal (helium/checks/w3c/he_2p_pwf_gap.py `low`;
NOTES.md sections 102 and 103). Fast: the ladder definitions, the channel sizes, and the stored rows (no build)."""
import json
import os
import sys
from fractions import Fraction

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_channels as C  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402
import hyd_pl1_ladder as hl  # noqa: E402

pg.install()


def _rec(name):
    return json.load(open(pg.OUT))[f"4 {name}"]


def test_low_ladders():
    """r2xq5 is r2xq plus 5 and r2xql is r2xq plus 5/4, 5/2 and 5, ascending, the same exponents as run 86's
    one-electron ladders of those names (hyd_pl1_ladder, written there as 1.25, 2.5 and 5)."""
    r2xq = set(pw.LADDERS["r2xq"])
    assert set(pw.LADDERS["r2xq5"]) - r2xq == {"5"} and r2xq <= set(pw.LADDERS["r2xq5"])
    assert set(pw.LADDERS["r2xql"]) - r2xq == {"5/4", "5/2", "5"} and r2xq <= set(pw.LADDERS["r2xql"])
    for name in ("r2xq5", "r2xql"):
        assert list(pw.LADDERS[name]) == sorted(pw.LADDERS[name], key=Fraction)
        assert [float(Fraction(x)) for x in pw.LADDERS[name]] == [float(x) for x in hl.LADDERS[name]]


def test_low_channel_sizes():
    """At omega 4 each steep exponent adds 24, 24 and 72 functions to ³S, ³Pᵉ and ³Dᵉ (chan_for's pairs (kappa, 3/5) and
    (kappa, 2)), below 10 as above it: r2xq has 646, 585 and 1 702."""
    base = {L: len(b) for L, b in C.chan_for(4, pw.SETS, 0, steep=pw.LADDERS["r2xq"]).items()}
    assert base == {"S": 646, "Pe": 585, "De": 1702}
    for name, n in (("r2xq5", 1), ("r2xql", 3)):
        got = {L: len(b) for L, b in C.chan_for(4, pw.SETS, 0, steep=pw.LADDERS[name]).items()}
        assert got == {L: base[L] + n * m for L, m in (("S", 24), ("Pe", 24), ("De", 72))}


def test_low_records():
    """The stored builds of run 87 at omega 4 (he_2p_pk_approx.Channels): the channel sizes above, the dense k nodes,
    Phi and delta psi as on r2xq (A1's direct parts and E2 equal), check (a) at k = 1 (the deflated form against
    approximate plain solves) to 1e-60."""
    a = _rec("r2xq")
    for name, n in (("r2xq5", 1), ("r2xql", 3)):
        r = _rec(name)
        assert r["approx"] is True and r["ladder"] == name
        assert r["channels"] == {L: a["channels"][L] + n * m for L, m in (("S", 24), ("Pe", 24), ("De", 72))}
        assert tuple(e["k"] for e in r["rows"]) == pg.KS_DENSE
        assert r["A1 direct"] == a["A1 direct"] and r["E2"] == a["E2"] and r["N_dpsi"] == 238
        (chk,) = [e["(a)"] for e in r["rows"] if "(a)" in e]
        assert all(abs(float(v)) < 1e-60 for v in chk.values()), chk


def test_low_reader_second_step():
    """`low` reads run 85's second bottom step r2xa -> r2xq as `second` does (delta psi (B) -0.058314 and Q -0.047880
    in I1 over [0, 1e4]), with the delta psi guard gap(r2xq) x 1e4 = 0.86246."""
    b = pg.low()
    mp.mp.dps = 30
    st = b["steps"]["r2xa -> r2xq"]
    assert abs(st["B"]["integral"] + mp.mpf("0.058314")) < 1e-5
    assert abs(st["Q"]["integral"] + mp.mpf("0.047880")) < 1e-5
    assert abs(b["guard B r2xq"] - mp.mpf("0.86246")) < 1e-4


def test_low_steps_leave_the_delta_psi_gap():
    """Run 87's finding: steep pairs below 10 move P_pwf at omega 4 by a few hundredths in I1 over [0, 1e4] but leave
    the delta psi gap. r2xq -> r2xql: the delta psi (B) gap 8.6246e-5 -> 8.3510e-5 (3.2 % less), its rows by -0.02641
    (0.97 x gap difference x 1e4; 3.1 % of the guard 0.862), an offset of the rows on the grid (k dT / gap difference
    0.97 to 1.00 from k = 2 000 on); the Q part by -0.03335. r2xq -> r2xq5 (5 alone): delta psi -0.008424, Q -0.011653.
    The second bottom step r2xa -> r2xq was -0.05831 and -0.04788."""
    b = pg.low()
    mp.mp.dps = 30
    g = b["gaps"]
    assert abs(g["r2xq5"]["B"] - mp.mpf("8.53932e-5")) < 1e-9
    assert abs(g["r2xql"]["B"] - mp.mpf("8.35096e-5")) < 1e-9
    assert g["r2xql"]["B"] > mp.mpf("0.96") * g["r2xq"]["B"]
    lq, l5 = b["steps"]["r2xq -> r2xql"], b["steps"]["r2xq -> r2xq5"]
    assert abs(lq["B"]["integral"] + mp.mpf("0.026412")) < 1e-5
    assert abs(lq["Q"]["integral"] + mp.mpf("0.033345")) < 1e-5
    assert abs(l5["B"]["integral"] + mp.mpf("0.008424")) < 1e-5
    assert abs(l5["Q"]["integral"] + mp.mpf("0.011653")) < 1e-5
    assert abs(lq["B"]["integral / guard"]) < 0.035
    ratios = [q for k, q in lq["B"]["node ratio"] if k >= 2000]
    assert len(ratios) == 8 and 0.96 < min(ratios) and max(ratios) < 1.01, ratios


def test_extra_power_cuts_the_delta_psi_gap():
    """Run 87: one more power on Phi's own exponent sets in every channel (r2xa extra1: 554, 474 and 1 342 functions),
    at the same Phi and delta psi, cuts the delta psi (B) gap from 9.1907e-5 to 5.1496e-5 (ratio 0.560) and the Q gap
    from 2.516e-3 to 1.285e-3; at k = 1e4 the delta psi rows move by the gap's change (k dT -4.046e-5). On the dense
    grid the delta psi rows move by -0.40075 in I1 over [0, 1e4] (0.99 x gap difference x 1e4) and the Q rows by
    -0.34905; check (a) to 1e-80 (measured 4.7e-94)."""
    v = pg.extra_gaps()["r2xa"]
    mp.mp.dps = 30
    assert v["channels"][1] == {"S": 554, "Pe": 474, "De": 1342}
    assert abs(v["gaps"][1]["B"] - mp.mpf("5.14964e-5")) < 1e-9
    assert abs(v["gaps"][1]["Q"] - mp.mpf("1.28505e-3")) < 1e-8
    assert 0.55 < v["ratio"]["B"] < 0.57 and 0.50 < v["ratio"]["Q"] < 0.52
    (y,) = [y for k, y in v["rows"]["B"] if k == 10000]
    gd = v["gaps"][1]["B"] - v["gaps"][0]["B"]
    assert abs(y / gd - 1) < 0.01, (y, gd)
    assert abs(v["integral"]["B"] + mp.mpf("0.40075")) < 1e-4 and abs(v["integral"]["Q"] + mp.mpf("0.34905")) < 1e-4
    r = _rec("r2xa extra1")
    assert r["extra"] == 1 and r["approx"] is True and tuple(e["k"] for e in r["rows"]) == pg.KS_DENSE
    (chk,) = [e["(a)"] for e in r["rows"] if "(a)" in e]
    assert all(abs(float(x)) < 1e-80 for x in chk.values()), chk


def test_ver_w2_step_below_ten():
    """Run 87: at omega 2 the step r2xq -> r2xql moves P_ver's ³Pᵉ part by +5.47 in I1 over [0, 1e4] (29 % of the
    second bottom step r2xa -> r2xq, +18.86) and the ³S part by +25.1 (against -11.6): at omega 2 the range below 10
    matters for P_ver too."""
    import he_2p_ver_pe as pe
    mp.mp.dps = 30
    _, i1, i2 = pe.second(2, "r2xql", "r2xq", "r2xa", "Pe")
    assert abs(i1 - mp.mpf("18.86")) < 0.01 and abs(i2 - mp.mpf("5.474")) < 0.001
    _, s1, s2 = pe.second(2, "r2xql", "r2xq", "r2xa", "S")
    assert abs(s1 + mp.mpf("11.60")) < 0.01 and abs(s2 - mp.mpf("25.10")) < 0.01


def test_second_extra_power():
    """Run 87: two more powers (r2xa extra2: 619, 518 and 1 438 functions), same Phi and delta psi: the delta psi (B)
    gap 3.1110e-5 (0.604 of extra1's, so about geometric: 0.560, then 0.604 per power), the Q gap 8.026e-4 (0.625); at
    k = 1e4 the delta psi rows move by the gap's change against r2xa (k dT -6.08e-5)."""
    v1, v2 = pg.extra_gaps(extra=1)["r2xa"], pg.extra_gaps(extra=2)["r2xa"]
    mp.mp.dps = 30
    assert v2["channels"][1] == {"S": 619, "Pe": 518, "De": 1438}
    assert abs(v2["gaps"][1]["B"] - mp.mpf("3.11097e-5")) < 1e-9
    assert abs(v2["gaps"][1]["Q"] - mp.mpf("8.02572e-4")) < 1e-8
    assert 0.59 < v2["gaps"][1]["B"] / v1["gaps"][1]["B"] < 0.62
    (y,) = [y for k, y in v2["rows"]["B"] if k == 10000]
    assert abs(y / (v2["gaps"][1]["B"] - v2["gaps"][0]["B"]) - 1) < 0.01
    r = _rec("r2xa extra2")
    # run 89 (NOTES.md section 105) replaced this gaps-only build by a dense build of the same basis, whose rows at
    # k = 0 and 1e4, limits and A1's direct parts equal the old record's in every stored digit
    assert r["extra"] == 2 and r["approx"] is True and tuple(e["k"] for e in r["rows"]) in (pg.KS_GAP, pg.KS_DENSE)
