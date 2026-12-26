"""W3c run 88: `extra` for P_ver of 2³P (helium/checks/w3c/he_2p_verk.channel_data, he_2p_ver_lnk.rows,
he_2p_ver_pe.rows_one and the word `extraN`; NOTES.md section 104): N more powers on Phi's own exponent sets in every
channel, at the same Phi, as run 87's he_2p_pwf.rows(extra) for P_pwf. Fast: builds at omega 1 and 2 without steep
functions (a few seconds), merges into temporary files, and the stored rows."""
import json
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_channels as C  # noqa: E402
import he_2p_ver as ver  # noqa: E402
import he_2p_ver_lnk as vl  # noqa: E402
import he_2p_ver_pe as pe  # noqa: E402

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")


def test_extra_zero_builds_as_before():
    """With the default extra = 0 the ³Pᵉ part alone at omega 2 without steep functions equals run 73's stored rows of
    the three-channel build (he_2p_verk_rows/none_w2.json) to 20 digits, and its record carries no "extra"."""
    old = json.load(open(os.path.join(HERE, "he_2p_verk_rows", "none_w2.json")))
    r = pe.rows_one(2, "none", 1, "Pe", ks=("0", "100", "100000"))
    assert "extra" not in r and vl.key(r) == "2 none"
    assert r["sizes"] == {"Pe": old["sizes"]["Pe"]}
    ref = {e["k"]: mp.mpf(e["Pe"]) for e in old["rows"]}
    mp.mp.dps = 30
    n = 0
    for e in r["rows"]:
        if e["k"] in ref:
            a, b = mp.mpf(e["Pe"]), ref[e["k"]]
            assert abs(a - b) <= mp.mpf("1e-19") * abs(b), (e["k"], a, b)
            n += 1
    assert n == 3


def test_extra_one_enlarges_every_channel_at_the_same_phi():
    """extra = 1 keeps every channel's extra-0 functions and adds more powers on Phi's own exponent sets (at omega 1:
    ³S 27 -> 48, ³Pᵉ 7 -> 17, ³Dᵉ 13 -> 33); the state is the same (E, <P^2>); the ³Pᵉ part's basis constant
    c_Pe = W b^T S^-1 b/(2N), a projection's norm, does not fall; and the ³S channel's 2³S energy E_s does not rise
    (variational), so k0 = E - E_s does not fall."""
    c0, c1 = C.chan_for(1, ver.SETS, 0), C.chan_for(1, ver.SETS, 1)
    assert {L: (len(c0[L]), len(c1[L])) for L in c0} == {"S": (27, 48), "Pe": (7, 17), "De": (13, 33)}
    for L in c0:
        assert {repr(f) for f in c0[L]} <= {repr(f) for f in c1[L]}, L
    ks = ("0", "100")
    r0 = pe.rows_one(1, "none", 1, "Pe", ks=ks)
    r1 = pe.rows_one(1, "none", 1, "Pe", ks=ks, extra=1)
    assert r1["extra"] == 1 and vl.key(r1) == "1 none extra1"
    assert r0["sizes"] == {"Pe": 7} and r1["sizes"] == {"Pe": 17}
    assert r0["E"] == r1["E"] and r0["<P^2>"] == r1["<P^2>"]
    mp.mp.dps = 30
    assert mp.mpf(r1["c_L"]["Pe"]) >= mp.mpf(r0["c_L"]["Pe"])
    s0 = vl.rows(1, "none", 1, channels=("S",), ks=("0", "1"), approx_s=True)
    s1 = vl.rows(1, "none", 1, channels=("S",), ks=("0", "1"), approx_s=True, extra=1)
    assert s0["sizes"] == {"S": 27} and s1["sizes"] == {"S": 48} and s1["extra"] == 1
    assert mp.mpf(s1["k0"]) >= mp.mpf(s0["k0"]) and mp.mpf(s1["c_L"]["S"]) >= mp.mpf(s0["c_L"]["S"])


def _records():
    pe_r = {"omega": 9, "ladder": "x", "extra": 1, "E": "-2.1", "<P^2>": "4.2", "sizes": {"Pe": 3},
            "c_L": {"Pe": "0.5"}, "a_L": {"Pe": "0.1"}, "rows": [{"k": "0", "Pe": "1"}, {"k": "10", "Pe": "2"}],
            "seconds build": {"Pe": 1}, "seconds": 2}
    s_r = {"omega": 9, "ladder": "x", "extra": 1, "E": "-2.1", "<P^2>": "4.2", "sizes": {"S": 4},
           "c_L": {"S": "0.6"}, "a_L": {"S": "0.3"}, "k0": "0.04", "alpha W_S/N": "1", "beta W_S/N": "2",
           "rows": [{"k": "0", "S smooth": "5", "S": "6"}, {"k": "10", "S smooth": "7", "S": "8"}],
           "seconds build": {"S": 3}, "seconds": 4}
    return pe_r, s_r


def test_channels_merge_in_either_order(tmp_path, monkeypatch):
    """A ³Pᵉ record and a ³S record of the same omega, ladder and extra give the same stored record (key
    "OMEGA LADDER extraN") whichever is stored first, so the two jobs may run side by side (run 88)."""
    got = []
    for order in ("Pe first", "S first"):
        out = tmp_path / f"{order[0]}.json"
        monkeypatch.setattr(vl, "OUT", str(out))
        pe_r, s_r = _records()
        if order == "Pe first":
            pe.store_merged(pe_r, "Pe")
            pe.merge_s(s_r, approx=True)
        else:
            pe.merge_s(s_r, approx=True)
            pe.store_merged(pe_r, "Pe")
        allr = json.load(open(out))
        assert list(allr) == ["9 x extra1"]
        r = allr["9 x extra1"]
        assert r["sizes"] == {"Pe": 3, "S": 4} and r["c_L"] == {"Pe": "0.5", "S": "0.6"} and r["S approx"]
        assert r["rows"] == [{"k": "0", "Pe": "1", "S smooth": "5", "S": "6"},
                             {"k": "10", "Pe": "2", "S smooth": "7", "S": "8"}]
        assert (r["k0"], r["alpha W_S/N"], r["beta W_S/N"]) == ("0.04", "1", "2")
        got.append({k: r[k] for k in ("sizes", "c_L", "a_L", "rows", "k0", "E", "<P^2>", "extra")})
    assert got[0] == got[1]


def test_merge_refuses_another_phi(tmp_path, monkeypatch):
    monkeypatch.setattr(vl, "OUT", str(tmp_path / "rows.json"))
    pe_r, s_r = _records()
    pe.store_merged(pe_r, "Pe")
    s_r["E"] = "-2.2"
    try:
        pe.merge_s(s_r)
    except AssertionError:
        return
    raise AssertionError("merge_s must refuse a record of another Phi")


def _rec(key):
    return json.load(open(vl.OUT))[key]


def test_stored_extra_records_keep_phi():
    """Run 88's records: one more power gives ³S, ³Pᵉ (and at omega 2 ³Dᵉ) the sizes chan_for gives, at the same Phi,
    and no channel's basis constant c_L falls (a projection's norm)."""
    want = {"4 r2xa": {"S": (502, 554), "Pe": (441, 474)}, "4 r2x": {"S": (430, 482)},
            "2 r2x": {"S": (152, 182), "Pe": (121, 137), "De": (345, 379)}, "2 r2xa": {"S": (176, 206), "Pe": (145, 161)}}
    mp.mp.dps = 30
    for key, sizes in want.items():
        r0, r1 = _rec(key), _rec(key + " extra1")
        assert r1["extra"] == 1 and r0["E"] == r1["E"] and r0["<P^2>"] == r1["<P^2>"], key
        for L, (n0, n1) in sizes.items():
            assert (r0["sizes"][L], r1["sizes"][L]) == (n0, n1), (key, L)
            assert mp.mpf(r1["c_L"][L]) >= mp.mpf(r0["c_L"][L]), (key, L)


def test_extra_step_at_omega_4():
    """At omega 4 on r2xa one more power moves the ³S part by +0.0855 in I1 over [0, 1e4] (seven times its second bottom
    step, a flat 8.7e-6 to 8.9e-6 in Y_S from k = 500 to 1e4) and the ³Pᵉ part by +0.0917, 0.87 times its second bottom
    step r2xa -> r2xq (0.106) and 0.86 to 0.89 times it at every node from k = 100 to 1e5."""
    tS, iS, _, _ = pe.extra_step(4, "r2xa", 1, "S")
    tP, iP, _, _ = pe.extra_step(4, "r2xa", 1, "Pe")
    assert mp.mpf("0.084") < iS < mp.mpf("0.087") and mp.mpf("0.090") < iP < mp.mpf("0.093")
    for k, y in tS:
        if 500 <= k <= 10000:
            assert mp.mpf("8.6e-6") < y < mp.mpf("9.0e-6"), (k, y)
    p2, i2 = pe.step(4, "r2xq", "r2xa", "Pe")
    assert mp.mpf("0.86") < iP / i2 < mp.mpf("0.88")
    d2 = dict(p2)
    for k, y in tP:
        if k >= 100:
            assert mp.mpf("0.86") < y / d2[k] < mp.mpf("0.89"), (k, y / d2[k])


def test_extra_and_density_steps_overlap():
    """The density step r2x -> r2xa and the extra step fix mostly the same error: together they move the part by much
    less than the sum of the single steps, and the overlap d0 - d1 = e0 - e1 is 0.79 of the density step for ³S at
    omega 4 (0.0752 -> 0.0156 after the extra power), 0.81 for ³Pᵉ and 0.74 for ³S at omega 2. At omega 2 the ³Pᵉ part's
    extra step on r2x equals the density step to 2.5 % at every node from k = 100 to 1e5 (105.6 against 104.7)."""
    for om, L, lo, hi in ((4, "S", "0.78", "0.80"), (2, "Pe", "0.80", "0.82"), (2, "S", "0.73", "0.75")):
        v, tab = pe.overlap(om, "r2x", "r2xa", 1, L)
        assert abs(v["both"] - (v["d0"] + v["e1"])) < mp.mpf("1e-6") * abs(v["both"])
        assert abs(v["both"] - (v["e0"] + v["d1"])) < mp.mpf("1e-6") * abs(v["both"])
        assert mp.mpf(lo) < (v["d0"] - v["d1"]) / v["d0"] < mp.mpf(hi), (om, L)
    v, tab = pe.overlap(2, "r2x", "r2xa", 1, "Pe")
    assert mp.mpf("104") < v["d0"] < mp.mpf("105") and mp.mpf("105") < v["e0"] < mp.mpf("106")
    for k, d, e in tab:
        if k >= 100:
            assert abs(e / d - 1) < mp.mpf("0.025"), (k, e / d)


def test_de_tracks_pe_in_the_extra_step_at_omega_2():
    """At omega 2 on r2x the ³Dᵉ part's extra step is 1.05 to 1.07 times the ³Pᵉ part's at every node from k = 100 to
    1e5 (112.5 against 105.6 in I1 over [0, 1e4]); the ³S part's is 49.8."""
    tP, iP, _, _ = pe.extra_step(2, "r2x", 1, "Pe")
    tD, iD, _, _ = pe.extra_step(2, "r2x", 1, "De")
    _, iS, _, _ = pe.extra_step(2, "r2x", 1, "S")
    assert mp.mpf("112") < iD < mp.mpf("113") and mp.mpf("105") < iP < mp.mpf("106") and mp.mpf("49") < iS < mp.mpf("50")
    d = dict(tD)
    for k, y in tP:
        if k >= 100:
            assert mp.mpf("1.05") < d[k] / y < mp.mpf("1.07"), (k, d[k] / y)
