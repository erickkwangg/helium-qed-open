"""W3c run 93: P_pwf of 2³P at omega 4 on r2xa with the channels' steep pairs (kappa, o) given total degree <= omega
(he_2p_channels.chan_for: <= omega - 1), with zero and one extra power on Phi's own exponent sets
(helium/checks/w3c/he_2p_pwf_cap.py; NOTES.md section 109). Fast: basis lists and the stored rows only (no build)."""
import json
import os
import sys
from collections import Counter
from fractions import Fraction

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_channels as C  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_cap as cap  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402

pg.install()
OTHERS = ("3/5", "2", "5/2")


def test_raise_zero_is_chan_for_and_the_swap_is_undone():
    """With RAISE = 0, chan_for_cap gives chan_for's bases function by function (omega 2 to 4, extra 0 and 1, the
    default others and 3/5, 2, 5/2, two ladders); after the block he_2p_channels.chan_for, RAISE and chan_for_cap's
    defaults are as before, also when he_2p_pwf.rows' `others` changed the defaults inside it."""
    orig = C.chan_for
    for omega, lad in ((2, "r4"), (3, "r2"), (4, "r2xa")):
        for extra in (0, 1):
            for kw in ({}, {"others": OTHERS}):
                want = orig(omega, pw.SETS, extra, steep=pw.LADDERS[lad], **kw)
                with cap.Swapped(0):
                    assert C.chan_for is cap.chan_for_cap
                    got = C.chan_for(omega, pw.SETS, extra, steep=pw.LADDERS[lad], **kw)
                assert got == want, (omega, lad, extra, kw)
    with cap.Swapped(1):
        assert cap.RAISE == 1
        C.chan_for.__defaults__ = (0, (), OTHERS)      # as he_2p_pwf.rows does for `others`
    assert C.chan_for is orig and cap.RAISE == 0 and cap.chan_for_cap.__defaults__ == (0, (), ("3/5", "2"))
    assert orig.__defaults__ == (0, (), ("3/5", "2"))


def test_raise_one_adds_the_degree_omega_steep_pairs_only():
    """At omega 4 on r2xa, RAISE = 1 keeps every function of chan_for's bases and adds 128, 128 and 384 in ³S, ³Pᵉ and
    ³Dᵉ, all of total degree 4, on steep pairs only (kappa on the ladder, o in 3/5 and 2), with the steep electron's power
    <= 1 and c <= 1 (in ³Dᵉ also kind 1 in the order (o, kappa), its power b <= 1): 4 functions per pair in ³S and ³Pᵉ,
    and 4 of kind 1, 4 of kind 3 and 4 of kind 1 reversed per pair in ³Dᵉ. With 3/5, 2 and 5/2 the bases grow to 886, 825
    and 2 422 (extra 0) and 938, 858 and 2 494 (extra1)."""
    lad = pw.LADDERS["r2xa"]
    old = C.chan_for(4, pw.SETS, 0, steep=lad)
    with cap.Swapped(1):
        new = C.chan_for(4, pw.SETS, 0, steep=lad)
        big = {n: {L: len(b) for L, b in C.chan_for(4, pw.SETS, n, steep=lad, others=OTHERS).items()} for n in (0, 1)}
    assert {L: len(b) for L, b in old.items()} == {"S": 502, "Pe": 441, "De": 1270}
    assert big == {0: {"S": 886, "Pe": 825, "De": 2422}, 1: {"S": 938, "Pe": 858, "De": 2494}}
    steep_set, oth = {Fraction(x) for x in lad}, {Fraction(3, 5), Fraction(2)}
    for L, size in (("S", 128), ("Pe", 128), ("De", 384)):
        co, cn = Counter(old[L]), Counter(new[L])
        assert not (co - cn), L
        add = list((cn - co).elements())
        assert len(add) == size == len(new[L]) - len(old[L]), L
        for f in add:
            k, p = f if L == "De" else (None, f)
            assert p.a + p.b + p.c == 4 and p.c <= 1, (L, f)
            al, be = Fraction(str(p.alpha)), Fraction(str(p.beta))
            if al in steep_set and be in oth:
                assert p.a <= 1 and k in (None, 1, 3), (L, f)
            else:
                assert L == "De" and k == 1 and be in steep_set and al in oth and p.b <= 1, (L, f)
        if L == "De":
            assert Counter(k for k, _ in add) == {1: 256, 3: 128}


def test_cap_records_are_the_bases_chan_for_cap_gives():
    """Both records hold chan_for_cap's bases at RAISE = 1 (630, 569, 1 654 functions at extra 0; 682, 602, 1 726 at
    extra1), gaps-only rows (k = 0 and 1e4) on approximate channels, and the same Phi and delta psi as "4 r2xa"."""
    g, c = json.load(open(pg.OUT)), json.load(open(cap.OUT))
    for n in (0, 1):
        r = c[cap.key_of(4, "r2xa", n)]
        with cap.Swapped(1):
            got = {L: len(f) for L, f in C.chan_for(4, pw.SETS, n, steep=pw.LADDERS["r2xa"]).items()}
        assert r["channels"] == got and r["others"] == ["3/5", "2"] and (r.get("extra") or 0) == n and r["approx"]
        assert r["raise"] == 1 and r["cap"] == 4 and "amax" not in r and "cmax" not in r
        assert tuple(e["k"] for e in r["rows"]) == pg.KS_GAP
        assert r["A1 direct"] == g["4 r2xa"]["A1 direct"] and r["E2"] == g["4 r2xa"]["E2"]
    assert c[cap.key_of(4, "r2xa", 0)]["channels"] == {"S": 630, "Pe": 569, "De": 1654}
    assert c[cap.key_of(4, "r2xa", 1)]["channels"] == {"S": 682, "Pe": 602, "De": 1726}


def test_cap_step_is_a_separate_direction_and_leaves_the_extra_step():
    """Raising the steep pairs' cap by one moves P_pwf's rows at k = 1e4 by k dT = -7.4734e-6 (delta psi (B)) and
    -1.3913e-5 (Q) at extra 0, and by -5.1944e-6 and -1.1492e-5 at extra1 (0.695 and 0.826 of their size at extra 0, as
    the 5/2 step's 0.693 and 0.812); delta psi's step follows its gap's (0.97 to 0.98), Q's is 0.23 and 0.43 of its
    gap's. The extra step 0 -> 1 on the new basis is 0.944 (delta psi (B)), 0.948 (A) and 0.931 (Q) of that on chan_for's
    bases, so the degree cap is not why the extra steps shrink slowly. Estimated in I1 over [0, 1e4] by the dense steps'
    factors (9 630 to 9 905), the cap step is about -0.21 at extra 0 and -0.16 at extra1 (delta psi (B) and Q)."""
    v = cap.cap_step("r2xa", 1, 1)
    mp.mp.dps = 30
    want = {0: {"B": ("-7.4734e-6", "-7.6307e-6"), "A": ("-6.9889e-6", "-7.1415e-6"), "Q": ("-1.3913e-5", "-6.1343e-5")},
            1: {"B": ("-5.1944e-6", "-5.3530e-6"), "A": ("-4.9151e-6", "-5.0695e-6"), "Q": ("-1.1492e-5", "-2.6565e-5")}}
    for n, parts in want.items():
        for p, (y, gd) in parts.items():
            w = v["cap"][n][p]
            assert abs(w["k dT"] - mp.mpf(y)) < abs(mp.mpf(y)) * mp.mpf("1e-4"), (n, p, w["k dT"])
            assert abs(w["gap difference"] - mp.mpf(gd)) < abs(mp.mpf(gd)) * mp.mpf("1e-4"), (n, p, w["gap difference"])
    for n in (0, 1):
        for p in ("B", "A"):
            assert mp.mpf("0.96") < v["cap"][n][p]["k dT"] / v["cap"][n][p]["gap difference"] < mp.mpf("0.99"), (n, p)
    st = v["extra"][1]
    for p, (old, new, ratio) in {"B": ("-4.0458e-5", "-3.8179e-5", "0.9437"), "A": ("-4.0188e-5", "-3.8115e-5", "0.9484"),
                                  "Q": ("-3.5311e-5", "-3.2891e-5", "0.9314")}.items():
        assert abs(st[p]["old"] - mp.mpf(old)) < mp.mpf("1e-9") and abs(st[p]["new"] - mp.mpf(new)) < mp.mpf("1e-9"), p
        assert abs(st[p]["ratio"] - mp.mpf(ratio)) < mp.mpf("1e-4"), p
        # bookkeeping: the new extra step is the old one plus the change of the cap step
        assert abs(st[p]["new"] - (st[p]["old"] + v["cap"][1][p]["k dT"] - v["cap"][0][p]["k dT"])) < mp.mpf("1e-18"), p
    lo, hi = (mp.mpf(f) for f in pg.FACTORS)
    for n, (a, b) in ((0, ("-0.212", "-0.205")), (1, ("-0.166", "-0.160"))):
        y = v["cap"][n]["B"]["k dT"] + v["cap"][n]["Q"]["k dT"]
        assert mp.mpf(a) < y * hi and y * lo < mp.mpf(b), (n, y * lo, y * hi)


def test_channel_rows_add_up_to_the_stored_totals():
    """`chanrows` on r2xa at omega 4 (extra 0 and extra1, chan_for's own bases): the channels' T_d (B) and T_Q at k = 1e4
    add up to he_2p_pwf_gap_rows.json's stored totals of the same bases (to 1e-22) and the channels' limits to the stored
    limits (to the 16 stored digits); same channels, delta psi and <Q>."""
    v = cap.chan_step("r2xa", 1)
    mp.mp.dps = 30
    assert sorted(v["check"]) == [0, 1]
    for n, ck in v["check"].items():
        for p in ("B", "Q"):
            assert abs(ck[p][0]) < mp.mpf("1e-22"), (n, p, ck[p][0])
            assert abs(ck[p][1]) < mp.mpf("1e-14"), (n, p, ck[p][1])


def test_the_extra_step_sits_in_the_s_channel():
    """The extra step 0 -> 1 at k = 1e4 by channel (weights included): delta psi (B) -3.8654e-5 in ³S of -4.0458e-5
    (share 0.955; ³Pᵉ 0.033, ³Dᵉ 0.011), Q -3.3760e-5 in ³S of -3.5311e-5 (0.956; 0.023 and 0.021). ³S's rows step is
    0.999 (delta psi (B)) and 0.585 (Q) of its own limit's step, while Q's limit moves mostly in ³Pᵉ and ³Dᵉ (-5.777e-4
    and -5.955e-4, 713 and 804 times their rows' step at 1e4), so beyond the grid."""
    st = cap.chan_step("r2xa", 1)["steps"][1]
    mp.mp.dps = 30
    want = {"B": ("-4.0458e-5", {"S": ("-3.8654e-5", "-3.8687e-5"), "Pe": ("-1.3433e-6", "-1.2986e-6"),
                                 "De": ("-4.6054e-7", "-4.2488e-7")}),
            "Q": ("-3.5311e-5", {"S": ("-3.3760e-5", "-5.7750e-5"), "Pe": ("-8.1031e-7", "-5.7771e-4"),
                                 "De": ("-7.4075e-7", "-5.9548e-4")})}
    for p, (tot, per) in want.items():
        assert abs(st[p]["total"] - mp.mpf(tot)) < abs(mp.mpf(tot)) * mp.mpf("1e-4"), (p, st[p]["total"])
        for L, (y, gd) in per.items():
            assert abs(st[p]["k dT"][L] - mp.mpf(y)) < abs(mp.mpf(y)) * mp.mpf("1e-4"), (p, L, st[p]["k dT"][L])
            assert abs(st[p]["gap difference"][L] - mp.mpf(gd)) < abs(mp.mpf(gd)) * mp.mpf("1e-4"), (p, L)
        assert mp.mpf("0.95") < st[p]["share"]["S"] < mp.mpf("0.96"), p
        assert abs(sum(st[p]["share"].values()) - 1) < mp.mpf("1e-25"), p
    assert mp.mpf("0.998") < st["B"]["k dT"]["S"] / st["B"]["gap difference"]["S"] < 1
    assert mp.mpf("0.58") < st["Q"]["k dT"]["S"] / st["Q"]["gap difference"]["S"] < mp.mpf("0.59")
    for L in ("Pe", "De"):
        assert st["Q"]["gap difference"][L] / st["Q"]["k dT"][L] > 600, L
