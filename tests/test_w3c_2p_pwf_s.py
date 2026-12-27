"""W3c run 94: P_pwf of 2³P in the ³S channel alone at omega 4 on r2xa, on chan_for's ³S basis with chosen functions
added (helium/checks/w3c/he_2p_pwf_s.py; NOTES.md section 110). Fast: basis lists and the stored rows only (no build)."""
import json
import os
import sys
from collections import Counter
from fractions import Fraction

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_channels as C  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402
import he_2p_pwf_s as hs  # noqa: E402

pg.install()
LAD = pw.LADDERS["r2xa"]
OTHERS = ("3/5", "2")


def _q(x):
    return Fraction(str(x))


def _s(variant, omega=4):
    extra, adds = hs.parse(variant)
    return hs.s_basis(omega, pw.SETS, extra, LAD, OTHERS, adds)


def test_base_and_extra_are_chan_for_s_and_the_swap_is_undone():
    """base and extraN give chan_for's ³S basis function by function; inside OnlyS chan_for returns the ³S basis only,
    and the original function is back after the block."""
    orig = C.chan_for
    for n in (0, 1, 2):
        assert _s("base" if n == 0 else f"extra{n}") == orig(4, pw.SETS, n, steep=LAD)["S"], n
    extra, adds = hs.parse("extra1+set:3/10,2@7")
    with hs.OnlyS(adds, OTHERS):
        assert C.chan_for is not orig
        got = C.chan_for(4, pw.SETS, extra, steep=LAD)
    assert C.chan_for is orig and list(got) == ["S"]
    assert got["S"] == _s("extra1+set:3/10,2@7")


def test_added_functions():
    """Sizes on r2xa at omega 4 (chan_for's ³S: 502, 554 and 619 functions at extra 0, 1 and 2), and what each kind
    adds: top:A,B the 36 (3/5, 2) or 16 (5/2, 5/2) functions of total degree 7, whose union is extra1's 52; set:A,B the
    84 functions of degree <= 6 (120 up to 7 with extra1); steepc2 the 3 functions with c = 2, a <= 1 and degree <= 3
    per steep pair (16 kappas x 2 others)."""
    base = _s("base")
    sizes = {v: len(_s(v)) for v in ("base", "extra1", "extra2", "top:3/5,2", "top:5/2,5/2", "set:3/10,2+set:3/20,2",
                                     "extra1+set:3/10,2+set:3/20,2", "steepc2", "set:5,2+set:5,3/5")}
    assert sizes == {"base": 502, "extra1": 554, "extra2": 619, "top:3/5,2": 538, "top:5/2,5/2": 518,
                     "set:3/10,2+set:3/20,2": 670, "extra1+set:3/10,2+set:3/20,2": 794, "steepc2": 598,
                     "set:5,2+set:5,3/5": 670}
    add = {}
    for v in ("top:3/5,2", "top:5/2,5/2", "steepc2", "set:3/10,2"):
        new = _s(v)
        assert new[:502] == base, v
        add[v] = new[502:]
    assert all(f.a + f.b + f.c == 7 and (_q(f.alpha), _q(f.beta)) == (Fraction(3, 5), 2) for f in add["top:3/5,2"])
    assert all(f.a + f.b + f.c == 7 and _q(f.alpha) == _q(f.beta) == Fraction(5, 2) for f in add["top:5/2,5/2"])
    assert Counter(add["top:3/5,2"] + add["top:5/2,5/2"]) == Counter(_s("extra1")) - Counter(base)
    assert all(f.c == 2 and f.a <= 1 and f.a + f.b + f.c <= 3 and _q(f.alpha) in {Fraction(x) for x in LAD}
               and _q(f.beta) in {Fraction(x) for x in OTHERS} for f in add["steepc2"])
    assert len(add["set:3/10,2"]) == 84 and all(f.a + f.b + f.c <= 6 for f in add["set:3/10,2"])
    try:
        _s("set:3/5,2")          # Phi's own set again: refused
    except AssertionError:
        pass
    else:
        raise AssertionError("a repeated set was accepted")


def test_stored_rows():
    """The stored ³S records: base and extra1 equal he_2p_pwf_cap_rows.json's ³S rows of the full channel builds of the
    same basis (run 93) at k = 0 and 1e4 and in the channel's limit; and the steps of section 110 (k dT at 1e4)."""
    mp.mp.dps = 30
    v = hs.steps("r2xa")
    for name in ("base", "extra1"):
        for key, d in v["check"][name].items():
            for p in ("B", "Q"):
                assert abs(d[p]) < (mp.mpf("1e-18") if key == "limit" else mp.mpf("1e-22")), (name, key, p, d[p])
    allr = json.load(open(hs.OUT))
    assert all(r["E2"] == allr["S 4 r2xa base"]["E2"] for r in allr.values())
    add, ext = v["add"], v["extra"]

    def at(d, p):
        return d["rows"]["10000"][p]
    # the ³S extra step 0 -> 1 at 1e4 (section 109: -3.865e-5 and -3.376e-5), and 1 -> 2
    assert mp.mpf("-3.90e-5") < at(ext["extra1"], "B") < mp.mpf("-3.83e-5")
    assert mp.mpf("-3.41e-5") < at(ext["extra1"], "Q") < mp.mpf("-3.34e-5")
    assert mp.mpf("-2.05e-5") < at(ext["extra2"], "B") < mp.mpf("-1.97e-5")
    for p in ("B", "Q"):
        plain = at(ext["extra1"], p)
        # the diffuse sets: under half an extra power, and the extra step on that basis keeps 0.85 to 0.89 of its size
        assert 0 < at(add["set:3/10,2+set:3/20,2"], p) / plain < mp.mpf("0.45")
        assert mp.mpf("0.8") < ext["extra1+set:3/10,2+set:3/20,2"]["ratio"]["10000"][p] < mp.mpf("0.95")
        # the steep pairs' c = 2 functions: more than twice an extra power; a = 2 adds almost nothing
        assert mp.mpf("2.1") < at(add["steepc2"], p) / plain < mp.mpf("2.5")
        assert abs(at(add["steepa2"], p)) < mp.mpf("1e-6")
        # on the c = 2 basis the first two extra steps keep under 11 % of their plain sizes
        assert 0 < ext["extra1+steepc2"]["ratio"]["10000"][p] < mp.mpf("0.11")
        assert 0 < ext["extra2+steepc2"]["ratio"]["10000"][p] < mp.mpf("0.11")
        # c = 3 adds nothing more, c = 4 another 3 % to 4 %, and with c <= 4 the extra step keeps under 6 %
        assert abs(at(add["steepc2+steepc3"], p) / at(add["steepc2"], p) - 1) < mp.mpf("0.001")
        assert mp.mpf("1.02") < at(add["steepc2+steepc3+steepc4"], p) / at(add["steepc2"], p) < mp.mpf("1.05")
        assert 0 < ext["extra1+steepc2+steepc3+steepc4"]["ratio"]["10000"][p] < mp.mpf("0.06")
        # the full-degree sets at exponent 5 carry nearly the same direction: under 15 % more on top of c = 2
        both, c2 = at(add["steepc2+set:5,2+set:5,3/5"], p), at(add["steepc2"], p)
        assert 1 < both / c2 < mp.mpf("1.15")


def test_full_c2_builds_and_dense_steps():
    """he_2p_pwf_cap's full gaps-only builds with the steep pairs' c <= 2 in every channel (cmax=2, RAISE 0; run 94):
    their ³S basis is base + steepc2 (as a multiset), ³Pᵉ and ³Dᵉ carry under 1 % of the c = 2 step at 1e4, δψ (B)'s
    gap closes to about a tenth, and the extra step 0 -> 1 on those bases is 0.10 to 0.12 of its plain size. From the
    dense ³S records: the c = 2 step's Delta I1 over [0, 1e4] (trapezoid of k dT), about -0.80 (δψ (B)) and -0.82 (Q)."""
    import he_2p_pwf_cap as cap
    mp.mp.dps = 30
    c = json.load(open(cap.OUT))
    g = json.load(open(pg.OUT))
    r0, r1 = c["4 r2xa cap+0 cmax2"], c["4 r2xa extra1 cap+0 cmax2"]
    assert r0["channels"] == {"S": 598, "Pe": 537, "De": 1558} and r1["channels"] == {"S": 650, "Pe": 570, "De": 1630}
    with cap.Swapped(0, 1, 2):
        s2 = C.chan_for(4, pw.SETS, 0, steep=LAD)["S"]
    assert Counter(s2) == Counter(_s("steepc2"))
    v = cap.cap_step("r2xa", 0, 1, None, amax=1, cmax=2)
    srec = hs.steps("r2xa")["add"]["steepc2"]["rows"]["10000"]
    for p in ("B", "Q"):
        full = v["cap"][0][p]["k dT"]
        assert abs(full - srec[p]) / abs(full) < mp.mpf("0.01"), p
        assert mp.mpf("0.09") < v["extra"][1][p]["ratio"] < mp.mpf("0.13"), p
    gb, gx = pg.gaps(g["4 r2xa"]), pg.gaps(r0)
    assert mp.mpf("9e-5") < gb["B"] < mp.mpf("9.3e-5") and 0 < gx["B"] < mp.mpf("1e-5")
    w = hs.integrals("r2xa")[("steepc2", "base")]
    assert mp.mpf("-0.81") < w["B"]["I1"] < mp.mpf("-0.79") and mp.mpf("-0.83") < w["Q"]["I1"] < mp.mpf("-0.81")


def test_partner_five_halves_on_the_c2_basis():
    """After the first push (run 94): the steep pairs' partner 5/2 (section 108's step) in ³S alone moves k dT at 1e4
    by about -6.9e-6 (δψ (B)) and -1.19e-5 (Q) on the plain basis and keeps 0.85 to 0.97 of that on the c = 2 basis
    (whose c = 2 functions then cover all three partners): a separate direction that c = 2 does not take over."""
    mp.mp.dps = 30
    v = hs.other_step("r2xa")
    assert v["base"]["added"] == 192 and v["steepc2"]["added"] == 240
    b, c2 = v["base"]["rows"]["10000"], v["steepc2"]["rows"]["10000"]
    assert mp.mpf("-7.1e-6") < b["B"] < mp.mpf("-6.7e-6") and mp.mpf("-1.22e-5") < b["Q"] < mp.mpf("-1.16e-5")
    for p in ("B", "Q"):
        assert mp.mpf("0.85") < c2[p] / b[p] < mp.mpf("0.97"), p


def test_degree_cap_in_s_alone_and_on_the_c2_basis():
    """Run 95: capR[:C] adds the steep pairs' functions of total degree omega to omega - 1 + R with a <= 1 and c <= C;
    cap1, steepc2+cap1:2 and both with extra1 are he_2p_pwf_cap.chan_for_cap's ³S bases at RAISE 1 with CMAX 1 and 2
    (as multisets; 630, 790, 682 and 842 functions). Stored: the cap step in ³S alone (k dT at 1e4) is 1.10 (δψ (B))
    and 0.99 (Q) of section 109's cap step in all channels, and on the c = 2 basis it keeps 0.90 and 0.97 of its size
    (Delta I1 below 1e4 by the dense trapezoid: about -0.07 and -0.12), so it is a separate direction too."""
    import he_2p_pwf_cap as cap
    for (r, cm), v, n in (((1, 1), "cap1", 0), ((1, 2), "steepc2+cap1:2", 0), ((1, 1), "extra1+cap1", 1),
                          ((1, 2), "extra1+steepc2+cap1:2", 1)):
        with cap.Swapped(r, 1, cm):
            ref = C.chan_for(4, pw.SETS, n, steep=LAD)["S"]
        assert Counter(ref) == Counter(_s(v)), v
    assert C.chan_for is hs.ORIGINAL
    assert [len(_s(v)) for v in ("cap1", "steepc2+cap1:2", "extra1+cap1", "extra1+steepc2+cap1:2")] == [630, 790, 682, 842]
    assert all(f.a + f.b + f.c == 4 and f.a <= 1 and f.c <= 1 for f in _s("cap1")[502:])
    mp.mp.dps = 30
    full = cap.cap_step("r2xa", 1, 1)["cap"][0]
    s = hs.pairs("r2xa", [("cap1", "base"), ("steepc2+cap1:2", "steepc2")])
    plain, c2 = s[("cap1", "base")], s[("steepc2+cap1:2", "steepc2")]
    assert plain["added"] == 128 and c2["added"] == 192
    for p, lo, hi in (("B", "1.05", "1.15"), ("Q", "0.95", "1.03")):
        assert mp.mpf(lo) < plain["rows"]["10000"][p] / full[p]["k dT"] < mp.mpf(hi), p
    for p, lo, hi in (("B", "0.87", "0.92"), ("Q", "0.94", "0.99")):
        assert mp.mpf(lo) < c2["rows"]["10000"][p] / plain["rows"]["10000"][p] < mp.mpf(hi), p
    assert mp.mpf("-0.075") < c2["I1"]["B"] < mp.mpf("-0.065") and mp.mpf("-0.125") < c2["I1"]["Q"] < mp.mpf("-0.115")


def test_extra_steps_vanish_on_the_c2_and_cap_basis():
    """Run 95: on the ³S basis with both the steep pairs' c <= 2 and total degree <= omega (steepc2+cap1:2), one more
    power on Phi's sets moves k dT at 1e4 by under 0.3 % of the plain extra step (-2.5e-8 (δψ (B)) and -6.6e-8 (Q)),
    and Delta I1 below 1e4 by about -3e-4 and -6e-4 (dense trapezoid; plain -0.381 and -0.337); a second cap step
    (total degree <= omega + 1, steepc2+cap2:2) adds under 1 % of the first."""
    mp.mp.dps = 30
    s = hs.pairs("r2xa", [("extra1+steepc2+cap1:2", "steepc2+cap1:2"), ("extra1", "base"),
                          ("steepc2+cap2:2", "steepc2+cap1:2"), ("steepc2+cap1:2", "steepc2")])
    e, plain = s[("extra1+steepc2+cap1:2", "steepc2+cap1:2")], s[("extra1", "base")]
    assert e["added"] == 52
    for p in ("B", "Q"):
        assert 0 < e["rows"]["10000"][p] / plain["rows"]["10000"][p] < mp.mpf("0.003"), p
        assert 0 < e["I1"][p] / plain["I1"][p] < mp.mpf("0.002"), p
    assert mp.mpf("-3e-4") < e["I1"]["B"] < mp.mpf("-2.4e-4") and mp.mpf("-6e-4") < e["I1"]["Q"] < mp.mpf("-5.2e-4")
    c2, c1 = s[("steepc2+cap2:2", "steepc2+cap1:2")], s[("steepc2+cap1:2", "steepc2")]
    assert c2["added"] == 192
    for p in ("B", "Q"):
        assert 0 < c2["rows"]["10000"][p] / c1["rows"]["10000"][p] < mp.mpf("0.01"), p


def test_partner_five_halves_basis_on_the_c2_and_cap_basis():
    """Run 96: with the word others=3/5,2,5/2 the variants steepc2+cap1:2 and extra1+steepc2+cap1:2 are
    he_2p_pwf_cap.chan_for_cap's ³S bases at RAISE 1, CMAX 2 with the partners 3/5, 2, 5/2 (as multisets; 1 126 and
    1 178 functions, 336 more than with 3/5, 2: the 5/2 pairs' plain, c = 2 and cap functions), the ³S basis proposed
    for rule HE2P-E1; `pairs` finds a record by the name VARIANT|O1,O2,... and reads dense-only pairs."""
    import he_2p_pwf_cap as cap
    o3 = ("3/5", "2", "5/2")
    for v, n, size in (("steepc2+cap1:2", 0, 1126), ("extra1+steepc2+cap1:2", 1, 1178)):
        extra, adds = hs.parse(v)
        mine = hs.s_basis(4, pw.SETS, extra, LAD, o3, adds)
        with cap.Swapped(1, 1, 2):
            ref = C.chan_for(4, pw.SETS, n, steep=LAD, others=o3)["S"]
        assert len(mine) == size and Counter(mine) == Counter(ref), v
        assert len(mine) - len(_s(v)) == 336
    assert C.chan_for is hs.ORIGINAL
    allr = {hs.key_of(4, "r2xa", "steepc2", True, o3): "dense", hs.key_of(4, "r2xa", "steepc2"): "plain"}
    assert hs._rec(allr, 4, "r2xa", "steepc2|3/5,2,5/2", True) == "dense"
    assert hs._rec(allr, 4, "r2xa", "steepc2|3/5,2,5/2") is None and hs._rec(allr, 4, "r2xa", "steepc2") == "plain"


def test_partner_five_halves_is_the_caps_content():
    """Run 96: on the c = 2 and cap basis (steepc2+cap1:2) the partner 5/2 (336 more functions, 1 126 in ³S) moves
    k dT at 1e4 by about -9.5e-9 (δψ (B)) and -8.2e-8 (Q), 0.14 % and 0.69 % of its step on the plain basis (run 94:
    -6.93e-6 and -1.192e-5), and Delta I1 below 1e4 by about -9e-5 and -7.5e-4 (dense trapezoid): the cap's functions
    carry the 5/2 direction, which kept 0.875 and 0.957 of its size on the c = 2 basis."""
    mp.mp.dps = 30
    name = ("steepc2+cap1:2|3/5,2,5/2", "steepc2+cap1:2")
    s = hs.pairs("r2xa", [name])[name]
    assert s["added"] == 336
    plain = hs.other_step("r2xa")["base"]["rows"]["10000"]
    for p, hi in (("B", "0.003"), ("Q", "0.01")):
        assert 0 < s["rows"]["10000"][p] / plain[p] < mp.mpf(hi), p
    assert mp.mpf("-1.2e-4") < s["I1"]["B"] < mp.mpf("-7e-5") and mp.mpf("-8.5e-4") < s["I1"]["Q"] < mp.mpf("-6.5e-4")
