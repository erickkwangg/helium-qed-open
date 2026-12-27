"""W3c run 95: P_ver's ³S part of 2³P with the steep pairs' r12 power c <= 2 (helium/checks/w3c/he_2p_ver_c2.py; NOTES.md
section 111). Fast: basis lists and the stored rows (no large build); slow: one small build at omega 1 on a one-kappa
ladder (10 to 30 s)."""
import json
import os
import sys
import tempfile
from collections import Counter
from fractions import Fraction

import mpmath as mp
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_channels as C  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_cap as cap  # noqa: E402
import he_2p_ver_c2 as hc2  # noqa: E402

hc2.vpe.install()
LAD = pw.LADDERS["r2xa"]


def test_c2_basis_is_the_plain_basis_plus_the_c2_functions():
    """Under he_2p_pwf_cap.Swapped(0, 1, 2) the ³S basis at omega 4 on r2xa is chan_for's (502 functions at extra 0,
    554 at extra1; as a multiset, since chan_for_cap lists each steep pair's functions together) plus 96 functions, (a, b, c) = (0, 0, 2), (0, 1, 2), (1, 0, 2) on each steep pair (16 kappas
    times the partners 3/5 and 2): the same set as he_2p_pwf_s's steepc2 (run 94); chan_for is back afterwards; keys."""
    sets = hc2.vk_sets()
    assert sets == pw.SETS
    for n, size in ((0, 502), (1, 554)):
        plain = C.chan_for(4, sets, n, steep=LAD)["S"]
        with cap.Swapped(0, 1, 2):
            new = C.chan_for(4, sets, n, steep=LAD)["S"]
        assert C.chan_for is hc2.ORIGINAL
        add = Counter(new) - Counter(plain)
        assert len(plain) == size and len(new) == size + 96 and not Counter(plain) - Counter(new)
        assert add == Counter(
            f for kap in LAD for o in ("3/5", "2") for f in C.channel_basis("S", 3, [(kap, o)]) if f.c == 2 and f.a <= 1)
        assert all(f.c == 2 and f.a <= 1 and f.a + f.b + f.c <= 3 and Fraction(str(f.alpha)) in {Fraction(k) for k in LAD}
                   and Fraction(str(f.beta)) in {Fraction(3, 5), Fraction(2)} for f in add)
    assert hc2.sizes("r2xa", 4) == (502, 598) and hc2.sizes("r2xa", 4, 1) == (554, 650)
    assert hc2.key_of(4, "r2xa") == "4 r2xa cap+0 cmax2" and hc2.key_of(4, "r2xa", 1) == "4 r2xa extra1 cap+0 cmax2"
    assert hc2.words_of(["extra1", "cmax=3", "raise=1"]) == (1, 1, 1, 3)


@pytest.mark.slow
def test_small_build_and_reader(monkeypatch):
    """At omega 1 on a one-kappa ladder (10), with the steep pairs' degree <= 2 and c <= 2 (29 -> 45 functions): the
    record is stored under its own key in its own file, the swap is undone, Phi is the same, the 2³S energy E_s falls
    (so k0 = E - E_s rises) and the basis constant c_S = W b^T S^-1 b/(2N), a projection's norm, does not fall; the
    reader finds the plain record and integrates the change of Y_S."""
    tmp = tempfile.mkdtemp()
    monkeypatch.setitem(pw.LADDERS, "w3c95", ("10",))
    monkeypatch.setattr(hc2, "OUT", os.path.join(tmp, "c2.json"))
    monkeypatch.setattr(hc2.vl, "OUT", os.path.join(tmp, "plain.json"))
    ks = ("0", "1", "10", "100", "1000", "10000")
    p = hc2.vl.rows(1, "w3c95", 1, channels=("S",), ks=ks, approx_s=True)
    hc2.vl.store(p)
    r = hc2.build("w3c95", 1, 1, ["raise=2", "cmax=2"], ks=ks)
    assert C.chan_for is hc2.ORIGINAL
    assert list(json.load(open(hc2.OUT))) == ["1 w3c95 cap+2 cmax2"]
    assert p["sizes"] == {"S": 29} and r["sizes"] == {"S": 45}
    assert r["E"] == p["E"] and r["<P^2>"] == p["<P^2>"] and r["<H_B>"] == p["<H_B>"]
    mp.mp.dps = 30
    assert mp.mpf(r["k0"]) > mp.mpf(p["k0"]) and mp.mpf(r["c_L"]["S"]) >= mp.mpf(p["c_L"]["S"])
    v = hc2.step(1, "w3c95")
    d = v["add"]["1 w3c95 cap+2 cmax2"]
    assert d["against"] == "1 w3c95" and d["sizes"] == (29, 45) and not v["extra"]
    assert [k for k, _ in d["points"]] == [10, 100, 1000, 10000]
    rows = {e["k"]: e for e in r["rows"]}, {e["k"]: e for e in p["rows"]}
    y = 100 * ((mp.mpf(rows[0]["100"]["S"]) - mp.mpf(r["c_L"]["S"])) - (mp.mpf(rows[1]["100"]["S"]) - mp.mpf(p["c_L"]["S"])))
    assert abs(dict(d["points"])[100] - y) < mp.mpf("1e-20")


@pytest.mark.slow
def test_small_pe_build_and_reader(monkeypatch):
    """Run 96: the word chan=Pe at omega 1 on a one-kappa ladder (10), degree <= 2 and c <= 2: P_ver's ³Pᵉ part is
    stored under its own "Pe " key, the swap is undone, Phi is the same, the basis constant c_Pe (a projection's norm)
    does not fall, the ³S readers ignore the record, and step's "add Pe" and pair read the change of Y_Pe alike."""
    tmp = tempfile.mkdtemp()
    monkeypatch.setitem(pw.LADDERS, "w3c96", ("10",))
    monkeypatch.setattr(hc2, "OUT", os.path.join(tmp, "c2.json"))
    monkeypatch.setattr(hc2.vl, "OUT", os.path.join(tmp, "plain.json"))
    ks = ("0", "1", "10", "100", "1000", "10000")
    p = hc2.vpe.rows_one(1, "w3c96", 1, "Pe", ks)
    hc2.vl.store(p)
    r = hc2.build("w3c96", 1, 1, ["raise=2", "cmax=2", "chan=Pe"], ks=ks)
    assert C.chan_for is hc2.ORIGINAL
    assert list(json.load(open(hc2.OUT))) == ["Pe 1 w3c96 cap+2 cmax2"] and r["chan"] == "Pe"
    assert list(r["sizes"]) == ["Pe"] and r["sizes"]["Pe"] > p["sizes"]["Pe"]
    assert hc2.sizes("w3c96", 1, 0, 2, 1, 2, "Pe") == (p["sizes"]["Pe"], r["sizes"]["Pe"])
    assert r["E"] == p["E"] and r["<P^2>"] == p["<P^2>"] and r["<H_B>"] == p["<H_B>"]
    mp.mp.dps = 30
    assert mp.mpf(r["c_L"]["Pe"]) >= mp.mpf(p["c_L"]["Pe"])
    v = hc2.step(1, "w3c96")
    assert not v["add"] and not v["extra"] and not v["extra Pe"]
    d = v["add Pe"]["Pe 1 w3c96 cap+2 cmax2"]
    assert d["against"] == "1 w3c96" and d["sizes"] == (p["sizes"]["Pe"], r["sizes"]["Pe"])
    assert [k for k, _ in d["points"]] == [10, 100, 1000, 10000]
    rows = {e["k"]: e for e in r["rows"]}, {e["k"]: e for e in p["rows"]}
    y = 100 * ((mp.mpf(rows[0]["100"]["Pe"]) - mp.mpf(r["c_L"]["Pe"]))
               - (mp.mpf(rows[1]["100"]["Pe"]) - mp.mpf(p["c_L"]["Pe"])))
    assert abs(dict(d["points"])[100] - y) < mp.mpf("1e-20")
    pts, i, sz = hc2.pair("Pe 1 w3c96 cap+2 cmax2", "1 w3c96")
    assert sz == d["sizes"] and i == d["integral"] and pts == d["points"]
    assert hc2.key_of(4, "r2xa", 1, 1, 1, 2, "Pe") == "Pe 4 r2xa extra1 cap+1 cmax2" and hc2.chan_of(["chan=Pe"]) == "Pe"


def test_stored_c2_step_of_p_ver_s():
    """The stored builds at omega 4 on r2xa (run 95): the c = 2 functions move P_ver's ³S part by about +0.150 in I1
    below 1e4 at extra 0 (1.76 plain extra steps, section 104's +0.0855) and by about +0.079 at extra1, with the basis
    constant c_S and k0 rising as they must; on the c = 2 basis the extra step 0 -> 1 keeps about 0.165 of its plain
    size, growing with k (0.07 at k = 500, 0.21 at 1e4)."""
    mp.mp.dps = 30
    v = hc2.step(4, "r2xa")
    a0, a1 = v["add"]["4 r2xa cap+0 cmax2"], v["add"]["4 r2xa extra1 cap+0 cmax2"]
    assert a0["sizes"] == (502, 598) and a1["sizes"] == (554, 650)
    for d in (a0, a1):
        assert d["c_S"][1] >= d["c_S"][0] and d["k0"][1] > d["k0"][0]
    assert mp.mpf("0.145") < a0["integral"] < mp.mpf("0.155") and mp.mpf("0.075") < a1["integral"] < mp.mpf("0.083")
    e = v["extra"]["4 r2xa extra1 cap+0 cmax2"]
    assert e["against"] == "4 r2xa cap+0 cmax2"
    assert mp.mpf("0.084") < e["plain integral"] < mp.mpf("0.087") and mp.mpf("0.15") < e["ratio"] < mp.mpf("0.18")
    q = {k: r for k, _, r in e["points"]}
    assert q[500] < mp.mpf("0.08") and mp.mpf("0.18") < q[10000] < mp.mpf("0.24")


def test_stored_cap_step_and_extra_step_on_the_c2_and_cap_basis():
    """After the first push (run 95): with the steep pairs' c <= 2 and total degree <= omega (RAISE 1, CMAX 2; 790 and
    842 functions in ³S) the extra step 0 -> 1 of P_ver's ³S part is about +0.0021 in I1 below 1e4, 0.025 of the plain
    +0.0855, its ratio to the plain step small at low k and growing with k; the cap step on the c = 2 basis is about
    +0.009 at extra 0 and -0.003 at extra1."""
    mp.mp.dps = 30
    v = hc2.step(4, "r2xa")
    assert v["add"]["4 r2xa cap+1 cmax2"]["sizes"] == (502, 790)
    assert v["add"]["4 r2xa extra1 cap+1 cmax2"]["sizes"] == (554, 842)
    e = v["extra"]["4 r2xa extra1 cap+1 cmax2"]
    assert e["against"] == "4 r2xa cap+1 cmax2" and mp.mpf("0.02") < e["ratio"] < mp.mpf("0.03")
    q = {k: r for k, _, r in e["points"]}
    assert 0 < q[1000] < mp.mpf("0.02") and q[1000] < q[10000] < q[100000] < mp.mpf("0.08")
    _, c0, _ = hc2.pair("4 r2xa cap+1 cmax2", "4 r2xa cap+0 cmax2")
    _, c1, _ = hc2.pair("4 r2xa extra1 cap+1 cmax2", "4 r2xa extra1 cap+0 cmax2")
    assert mp.mpf("0.008") < c0 < mp.mpf("0.010") and mp.mpf("-0.004") < c1 < mp.mpf("-0.002")


def test_stored_c2_and_cap_steps_of_p_ver_pe():
    """Run 96: P_ver's ³Pᵉ part at omega 4 on r2xa with the steep pairs' c <= 2 and total degree <= omega (RAISE 1,
    CMAX 2; 441 -> 729 functions at extra 0, 474 -> 762 at extra1): both kinds move it by about +0.0088 in I1 below
    1e4 at extra 0 (0.096 of the plain extra step +0.0917, of its shape: 0.075 to 0.12 of it per node) and +0.0012 at
    extra1, with c_Pe rising as it must; on that basis the extra step 0 -> 1 keeps about 0.92 of its plain size (0.89 to
    0.93 per node), so ³Pᵉ's extra steps do not chase these functions (³S's did, section 111)."""
    mp.mp.dps = 30
    v = hc2.step(4, "r2xa")
    a0, a1 = v["add Pe"]["Pe 4 r2xa cap+1 cmax2"], v["add Pe"]["Pe 4 r2xa extra1 cap+1 cmax2"]
    assert a0["against"] == "4 r2xa" and a0["sizes"] == (441, 729) and a1["sizes"] == (474, 762)
    for d in (a0, a1):
        assert d["c_Pe"][1] > d["c_Pe"][0]
    assert mp.mpf("0.0083") < a0["integral"] < mp.mpf("0.0093") and mp.mpf("0.0009") < a1["integral"] < mp.mpf("0.0015")
    e = v["extra Pe"]["Pe 4 r2xa extra1 cap+1 cmax2"]
    assert e["against"] == "Pe 4 r2xa cap+1 cmax2"
    assert mp.mpf("0.090") < e["plain integral"] < mp.mpf("0.093") and mp.mpf("0.90") < e["ratio"] < mp.mpf("0.93")
    assert all(mp.mpf("0.87") < q < mp.mpf("0.95") for _, _, q in e["points"])
    assert "Pe 4 r2xa cap+1 cmax2" not in v["add"] and "Pe 4 r2xa extra1 cap+1 cmax2" not in v["extra"]
    _, i, sz = hc2.pair("Pe 4 r2xa extra1 cap+1 cmax2", "Pe 4 r2xa cap+1 cmax2")
    assert sz == (729, 762) and i == e["integral"]
