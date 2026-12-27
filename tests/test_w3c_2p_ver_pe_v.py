"""W3c run 97: P_ver's ³Pᵉ part of 2³P on chan_for's ³Pᵉ basis with chosen functions added
(helium/checks/w3c/he_2p_ver_pe_v.py; NOTES.md section 113). Fast: basis lists and the stored rows (no large build);
slow: small builds at omega 1 on a one-kappa ladder (about 10 to 30 s)."""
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
import he_2p_ver_pe_v as pv  # noqa: E402

pv.vpe.install()
LAD = pw.LADDERS["r2xa"]
SETS = pv.vl.vk.ver.SETS


def keys(basis):
    return Counter(pv._key(f) for f in basis)


def test_variant_bases():
    """At omega 4 on r2xa: base is chan_for's ³Pᵉ basis function by function (441); top:3/5,2 + top:5/2,5/2 is extra1
    (474) as a multiset, the extra step split by set (21 and 12 functions of total degree 5); partner:5/2 is chan_for
    with the partners 3/5, 2, 5/2 (633); set:5,3/5@4 adds that set's 35 functions to degree 4 and low:5 the 24 steep
    pairs at kappa 5; chan_for is back afterwards, also after an error inside the block."""
    assert SETS == pw.SETS == [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))]
    plain = C.chan_for(4, SETS, 0, steep=LAD)["Pe"]
    assert [pv._key(f) for f in pv.pe_basis(4, SETS, 0, LAD, [])] == [pv._key(f) for f in plain]
    extra1 = C.chan_for(4, SETS, 1, steep=LAD)["Pe"]
    _, adds = pv.parse("top:3/5,2+top:5/2,5/2")
    assert keys(pv.pe_basis(4, SETS, 0, LAD, adds)) == keys(extra1) and len(plain) == 441 and len(extra1) == 474
    for v, n in (("top:3/5,2", 21), ("top:5/2,5/2", 12)):
        _, adds = pv.parse(v)
        new = pv.pe_basis(4, SETS, 0, LAD, adds)
        assert len(new) == 441 + n and all(f.a + f.b + f.c == 5 for f in new[441:])
    _, adds = pv.parse("partner:5/2")
    other = C.chan_for(4, SETS, 0, steep=LAD, others=("3/5", "2", "5/2"))["Pe"]
    assert keys(pv.pe_basis(4, SETS, 0, LAD, adds)) == keys(other) and len(other) == 633
    _, adds = pv.parse("set:5,3/5@4")
    new = pv.pe_basis(4, SETS, 0, LAD, adds)
    assert len(new) == 476 and all(f.a + f.b + f.c <= 4 and (Fraction(str(f.alpha)), Fraction(str(f.beta)))
                                   == (Fraction(5), Fraction(3, 5)) for f in new[441:])
    _, adds = pv.parse("low:5")
    new = pv.pe_basis(4, SETS, 0, LAD, adds)
    assert len(new) == 465 and all(Fraction(5) in pv._key(f)[3:] and f.a <= 1 and f.c <= 1 for f in new[441:])
    assert pv.parse("extra1+set:5,3/5@4") == (1, [("set", ((Fraction(5), Fraction(3, 5)), 4))])
    assert pv.sizes("r2xa", 4, "extra1+set:5,3/5@4") == (474, 509)
    assert pv.key_of(4, "r2xa", "set:5,3/5@4") == "Pe 4 r2xa set:5,3/5@4"
    with pytest.raises(RuntimeError):
        with pv.OnlyPe([]):
            assert C.chan_for is not pv.ORIGINAL
            raise RuntimeError
    assert C.chan_for is pv.ORIGINAL
    with pytest.raises(SystemExit):
        pv.parse("steepc2")


@pytest.mark.slow
def test_small_build_and_readers(monkeypatch):
    """At omega 1 on a one-kappa ladder (10): the variant set:5,3/5@1 and extra1+set:5,3/5@1 are stored under their
    own keys in their own file, the swap is undone, Phi is the same, the basis constant c_Pe (a projection's norm) does
    not fall, and `steps` reads the change of Y_Pe against the plain records and the extra step on both bases."""
    tmp = tempfile.mkdtemp()
    monkeypatch.setitem(pw.LADDERS, "w3c97", ("10",))
    monkeypatch.setattr(pv, "OUT", os.path.join(tmp, "v.json"))
    monkeypatch.setattr(pv.vl, "OUT", os.path.join(tmp, "plain.json"))
    ks = ("0", "1", "10", "100", "1000", "10000")
    p0 = pv.vpe.rows_one(1, "w3c97", 1, "Pe", ks)
    p1 = pv.vpe.rows_one(1, "w3c97", 1, "Pe", ks, extra=1)
    pv.vl.store(p0)
    pv.vl.store(p1)
    r0 = pv.build("w3c97", 1, 1, "set:5,3/5@1", ks=ks)
    r1 = pv.build("w3c97", 1, 1, "extra1+set:5,3/5@1", ks=ks)
    assert C.chan_for is pv.ORIGINAL
    assert list(json.load(open(pv.OUT))) == ["Pe 1 w3c97 set:5,3/5@1", "Pe 1 w3c97 extra1+set:5,3/5@1"]
    assert r0["sizes"]["Pe"] == p0["sizes"]["Pe"] + 4 and r1["sizes"]["Pe"] == p1["sizes"]["Pe"] + 4
    mp.mp.dps = 30
    for r, p in ((r0, p0), (r1, p1)):
        assert r["E"] == p["E"] and r["<P^2>"] == p["<P^2>"] and r["<H_B>"] == p["<H_B>"]
        assert mp.mpf(r["c_L"]["Pe"]) >= mp.mpf(p["c_L"]["Pe"]) and r["chan"] == "Pe"
    v = pv.steps(1, "w3c97")
    d = v["add"]["Pe 1 w3c97 set:5,3/5@1"]
    assert d["against"] == "1 w3c97" and d["sizes"] == (p0["sizes"]["Pe"], r0["sizes"]["Pe"])
    assert [k for k, _ in d["points"]] == [10, 100, 1000, 10000]
    rows = {e["k"]: e for e in r0["rows"]}, {e["k"]: e for e in p0["rows"]}
    y = 100 * ((mp.mpf(rows[0]["100"]["Pe"]) - mp.mpf(r0["c_L"]["Pe"]))
               - (mp.mpf(rows[1]["100"]["Pe"]) - mp.mpf(p0["c_L"]["Pe"])))
    assert abs(dict(d["points"])[100] - y) < mp.mpf("1e-20")
    e = v["extra"]["Pe 1 w3c97 extra1+set:5,3/5@1"]
    assert e["against"] == "Pe 1 w3c97 set:5,3/5@1"
    _, i_e, _ = pv.pair("Pe 1 w3c97 extra1+set:5,3/5@1", "Pe 1 w3c97 set:5,3/5@1")
    _, i_p, _ = pv.pair("1 w3c97 extra1", "1 w3c97")
    assert e["integral"] == i_e and e["plain integral"] == i_p and e["ratio"] == i_e / i_p
    # `proj` (S and b only, no H_B) gives the builds' c_Pe, and every basis's c_Pe lies below exact_c's
    # (at omega 1 the gaps are 0.0112, 6.0e-4 and 5.6e-4: the set at exponent 5 fills most of the one-kappa basis's gap)
    pr = pv.proj("w3c97", 1, ["base", "set:5,3/5@1", "extra1+set:5,3/5@1"])
    ex = pv.exact_c(1)["c"]["Pe"]
    for name, r in (("base", p0), ("set:5,3/5@1", r0), ("extra1+set:5,3/5@1", r1)):
        assert pr[name][0] == r["sizes"]["Pe"] and abs(pr[name][1] - mp.mpf(r["c_L"]["Pe"])) < mp.mpf("1e-18")
    gap = [ex - pr[name][1] for name in ("base", "set:5,3/5@1", "extra1+set:5,3/5@1")]
    assert mp.mpf("0.01") < gap[0] < mp.mpf("0.0125") and 0 < gap[2] < gap[1] < mp.mpf("7e-4")


def test_exact_constants_sum_rule():
    """exact_c on Phi directly: |grad . Phi|^2 + |grad x Phi|^2 = N <P^2> (by parts; <P^2> by he_2p_pwf.a1_direct) to
    working precision at omega 2 and 4, so the three c_L add up to <P^2>/2; at omega 4 c_Pe(Phi) = 0.70144234732...
    and c_S(Phi) = 0.22192617648..."""
    mp.mp.dps = 30
    for om in (2, 4):
        v = pv.exact_c(om)
        assert abs(v["check"]) < mp.mpf("1e-40") * v["N"]
        assert abs(sum(v["c"].values()) - v["<P^2>"] / 2) < mp.mpf("1e-40")
    assert abs(v["c"]["Pe"] - mp.mpf("0.70144234732247260575")) < mp.mpf("1e-19")
    assert abs(v["c"]["S"] - mp.mpf("0.22192617648406376706")) < mp.mpf("1e-19")


def test_stored_gaps_and_K():
    """The stored ³Pᵉ records at omega 4 (he_2p_ver_lnk_rows.json, he_2p_ver_c2_rows.json) all lie below c_Pe(Phi):
    r2x 2.71e-6, r2xa 8.90e-8, r2xa extra1 1.36e-8, r2xq 5.68e-9; the bottom density steps and the extra steps move
    P_ver's ³Pᵉ part in I1 below 1e4 by K = Delta I1 / Delta c_Pe = 1.21e6 to 1.39e6 (seven steps, Delta I1 from
    0.09 to 3.29), the steep pairs' c <= 2 and cap step by 0.33e6 to 0.51e6. ³S: the c = 2 and cap basis leaves a gap
    of 3.6e-9 (9.7e-10 at extra1) against 1.45e-6 on r2xa."""
    mp.mp.dps = 30
    ex, g, st = pv.gaps(4)
    assert all(gap > 0 for _, gap in g.values())
    assert abs(g["4 r2x"][1] - mp.mpf("2.7057e-6")) < mp.mpf("1e-10")
    assert abs(g["4 r2xa"][1] - mp.mpf("8.9011e-8")) < mp.mpf("1e-12")
    assert abs(g["4 r2xa extra1"][1] - mp.mpf("1.3634e-8")) < mp.mpf("1e-12")
    assert abs(g["4 r2xq"][1] - mp.mpf("5.6843e-9")) < mp.mpf("1e-13")
    K = {(b, a): k for a, b, _, _, k in st}
    slow = [("4 r2x", "4 r2xa"), ("4 r2x extra1", "4 r2xa extra1"), ("4 r2x", "4 r2x extra1"), ("4 r2xa", "4 r2xa extra1"),
            ("4 r2xa", "4 r2xq"), ("4 r2x", "4 halfx"), ("4 r2x", "4 r2xlo"),
            ("Pe 4 r2xa cap+1 cmax2", "Pe 4 r2xa extra1 cap+1 cmax2")]
    assert all(mp.mpf("1.2e6") < K[s] < mp.mpf("1.4e6") for s in slow)
    assert mp.mpf("3e5") < K[("4 r2xa", "Pe 4 r2xa cap+1 cmax2")] < mp.mpf("6e5")
    assert mp.mpf("3e5") < K[("4 r2xa extra1", "Pe 4 r2xa extra1 cap+1 cmax2")] < mp.mpf("6e5")
    _, gs, _ = pv.gaps(4, (), L="S")
    assert abs(gs["4 r2xa"][1] - mp.mpf("1.4518e-6")) < mp.mpf("1e-10")
    assert 0 < gs["4 r2xa cap+1 cmax2"][1] < mp.mpf("4e-9") and 0 < gs["4 r2xa extra1 cap+1 cmax2"][1] < mp.mpf("1e-9")


def test_stored_builds_of_p_ver_pe():
    """The four builds at omega 4 on r2xa (run 97): the set (5, 3/5) to degree 4 (35 functions) moves P_ver's ³Pᵉ part
    by about +0.107 in I1 below 1e4 (predicted +0.106 from its gap step), the (3/5, 2) set's degree-5 functions by
    about +0.090 and the (5/2, 5/2) set's by about +0.011, the set step at extra1 by about +0.016, each with K =
    Delta I1 / Delta c_Pe between 0.9e6 and 1.4e6; on the set basis the extra step 0 -> 1 is about +0.0009, about 0.01
    of the plain +0.0917, its ratio to the plain step falling with k."""
    mp.mp.dps = 30
    v = pv.steps(4, "r2xa")
    a = v["add"]
    assert a["Pe 4 r2xa set:5,3/5@4"]["sizes"] == (441, 476) and a["Pe 4 r2xa extra1+set:5,3/5@4"]["sizes"] == (474, 509)
    assert mp.mpf("0.104") < a["Pe 4 r2xa set:5,3/5@4"]["integral"] < mp.mpf("0.109")
    assert mp.mpf("0.088") < a["Pe 4 r2xa top:3/5,2"]["integral"] < mp.mpf("0.092")
    assert mp.mpf("0.0100") < a["Pe 4 r2xa top:5/2,5/2"]["integral"] < mp.mpf("0.0115")
    assert mp.mpf("0.0150") < a["Pe 4 r2xa extra1+set:5,3/5@4"]["integral"] < mp.mpf("0.0170")
    e = v["extra"]["Pe 4 r2xa extra1+set:5,3/5@4"]
    assert e["against"] == "Pe 4 r2xa set:5,3/5@4" and mp.mpf("0.0007") < e["integral"] < mp.mpf("0.0011")
    assert mp.mpf("0.0905") < e["plain integral"] < mp.mpf("0.0925") and e["ratio"] < mp.mpf("0.012")
    q = [r for _, _, r in e["points"]]
    assert q[0] < mp.mpf("0.06") and q[-1] < mp.mpf("0.005") and q == sorted(q, reverse=True)
    pr = {k: mp.mpf(r["c_L"]["Pe"]) for k, r in pv.all_records().items()}
    assert pr["Pe 4 r2xa set:5,3/5@4"] == mp.mpf("0.70144234532320662121")     # proj's value (output file)
    _, _, st = pv.gaps(4, (("Pe 4 r2xa set:5,3/5@4", "4 r2xa"), ("Pe 4 r2xa top:3/5,2", "4 r2xa"),
                           ("Pe 4 r2xa top:5/2,5/2", "4 r2xa"), ("Pe 4 r2xa extra1+set:5,3/5@4", "4 r2xa extra1")))
    K = {a: k for a, b, _, _, k in st if a.startswith("Pe 4 r2xa") and "cap" not in a and b in ("4 r2xa", "4 r2xa extra1")}
    assert len(K) == 4 and all(mp.mpf("0.9e6") < k < mp.mpf("1.4e6") for k in K.values())

