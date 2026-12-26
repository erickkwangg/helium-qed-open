"""W3c run 84: P_pwf's basis gaps of 2³P on channel ladders that hold only some of `half`'s half-steps, and a second
density step at the ladder's bottom for P_ver's ³Pᵉ part (helium/checks/w3c/he_2p_pwf_gap.py `bottom`,
he_2p_ver_pe.py; NOTES.md section 100). Fast: the ladder definitions, the locked store on a temporary file, and the
stored rows (no build)."""
import json
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402
import he_2p_ver_pe as pe  # noqa: E402

pg.install()


def test_bottom_ladders():
    """r2a is r2 plus 15, 30 and 60; r2lo is `half` without 960 and 1920 (r2 plus 15 to 480); r2xa is r2x plus 15, 30
    and 60, the same tuple as he_2p_ver_pe's r2xa; r2xq is r2xa plus 12, 18, 25, 35, 50 and 70; all ascending."""
    r2, half, r2x = (set(pw.LADDERS[n]) for n in ("r2", "half", "r2x"))
    assert set(pw.LADDERS["r2a"]) - r2 == {"15", "30", "60"} and r2 <= set(pw.LADDERS["r2a"])
    assert set(pw.LADDERS["r2lo"]) | {"960", "1920"} == half and not {"960", "1920"} & set(pw.LADDERS["r2lo"])
    assert pw.LADDERS["r2xa"] == pe.LADDERS["r2xa"] and set(pw.LADDERS["r2xa"]) - r2x == {"15", "30", "60"}
    assert set(pe.LADDERS["r2xq"]) - set(pe.LADDERS["r2xa"]) == {"12", "18", "25", "35", "50", "70"}
    assert set(pe.LADDERS["r2xa"]) <= set(pe.LADDERS["r2xq"])
    for name in ("r2a", "r2lo", "r2xa"):
        assert list(pw.LADDERS[name]) == sorted(pw.LADDERS[name], key=int)
    assert list(pe.LADDERS["r2xq"]) == sorted(pe.LADDERS["r2xq"], key=int)


def test_store_keeps_other_records(tmp_path, monkeypatch):
    """store adds or replaces one record and leaves the others; no temporary file is left behind."""
    out = tmp_path / "rows.json"
    monkeypatch.setattr(pg, "OUT", str(out))
    pg.store("4 a", {"x": 1})
    pg.store("4 b", {"x": 2})
    pg.store("4 a", {"x": 3})
    assert json.load(open(out)) == {"4 a": {"x": 3}, "4 b": {"x": 2}}
    assert sorted(os.listdir(tmp_path)) == ["rows.json"]


def _rec(name):
    return json.load(open(pg.OUT))[f"4 {name}"]


def test_bottom_records():
    """The stored builds of run 84 at omega 4: each steep exponent adds 24, 24 and 72 functions to ³S, ³Pᵉ and ³Dᵉ;
    the dense k nodes; Phi and delta psi as on r2 (A1's direct parts and E2 equal); check (a) at k = 1 (deflated
    against plain solves) to 1e-60."""
    recs, _ = pg.records()
    r2, r2x = recs["r2"], recs["r2x"]
    for name, base, extra in (("r2a", r2, 3), ("r2lo", r2, 6), ("r2xa", r2x, 3)):
        r = _rec(name)
        assert r["channels"] == {L: base["channels"][L] + n * extra for L, n in (("S", 24), ("Pe", 24), ("De", 72))}
        assert tuple(e["k"] for e in r["rows"]) == pg.KS_DENSE
        assert r["A1 direct"] == r2["A1 direct"] and r["E2"] == r2["E2"] and r["N_dpsi"] == 238
        (a,) = [e["(a)"] for e in r["rows"] if "(a)" in e]
        assert all(abs(float(v)) < 1e-60 for v in a.values()), a


def test_delta_psi_gap_sits_at_the_bottom():
    """The delta psi part (form B): r2 plus 15, 30 and 60 (r2a) takes 97.5 % of the gap's fall from r2 to `half`
    (2.175e-4 to 9.265e-5) and 98.5 % to 99.1 % of the rows' change k(T_r2 - T_half) at every node from k = 10 to 1e5
    (-1.242 of -1.254 in I1 over [0, 1e4]); r2 plus 15 to 480 (r2lo) 98.9 % of the gap and 99.89 % to 99.93 % of the rows
    (-1.2534); on r2x the same three half-steps (r2xa) take 98.2 % to 98.7 % of the same change at every node."""
    b = pg.bottom()
    mp.mp.dps = 30
    lad = b["ladders"]
    assert 0.97 < lad["r2a"]["gap share"]["B"] < 0.98 and 0.985 < lad["r2lo"]["gap share"]["B"] < 0.992
    for name, lo, hi in (("r2a", 0.984, 0.991), ("r2lo", 0.9988, 0.9995), ("r2xa", 0.982, 0.988)):
        sh = [x for k, x in lad[name]["B node share"] if k >= 10]
        assert len(sh) == 14 and lo < min(sh) and max(sh) < hi, (name, sh)
    assert abs(b["r2 - half (B)"]["integral"] - mp.mpf("1.2543")) < 1e-3
    assert abs(lad["r2a"]["B step"]["integral"] + mp.mpf("1.2420")) < 1e-3
    assert abs(lad["r2lo"]["B step"]["integral"] + mp.mpf("1.2534")) < 1e-3
    assert abs(lad["r2xa"]["B step"]["integral"] + mp.mpf("1.2371")) < 1e-3


def test_q_part_bottom_and_top_overlap():
    """The Q part: the bottom half-steps move its rows by -1.455 (r2a) and -1.498 (r2lo) in I1 over [0, 1e4] on r2, and
    by -0.566 on r2x (r2xa); the top step 2 560 -> 40 960 moves them by -1.083 on r2 (section 97) but by -0.195 on r2a,
    5.6 times less, and r2 -> r2xa is -1.650: the two steps overlap, they do not add."""
    b = pg.bottom()
    lad, top = b["ladders"], b["top steps"]
    for name, v in (("r2a", "-1.4551"), ("r2lo", "-1.4976"), ("r2xa", "-0.56646")):
        assert abs(lad[name]["Q step"]["integral"] - mp.mpf(v)) < 1e-3, name
    assert abs(top["r2x - r2"]["Q"]["integral"] + mp.mpf("1.0833")) < 1e-3
    assert abs(top["r2xa - r2a"]["Q"]["integral"] + mp.mpf("0.19472")) < 1e-3
    assert 5 < top["r2x - r2"]["Q"]["integral"] / top["r2xa - r2a"]["Q"]["integral"] < 6


def test_second_bottom_step_omega_2():
    """P_ver's ³Pᵉ part at omega 2: the second density step at the ladder's bottom (r2xa -> r2xq, adding 12, 18, 25, 35,
    50 and 70; 145 -> 193 functions) is 15.6 % to 23.5 % of the first (r2x -> r2xa) at every node from k = 10 to 1e5 and
    18.0 % of it in I1 over [0, 1e4] (18.86 against 104.7)."""
    import he_2p_ver_lnk as vl
    r = json.load(open(vl.OUT))["2 r2xq"]
    assert r["sizes"]["Pe"] == 193      # run 85 merged a ³S part into this record (sizes["S"])
    tab, i1, i2 = pe.second(2, "r2xq", "r2xa", "r2x", "Pe")
    q = [x for k, _, _, x in tab]
    assert len(q) == 14 and 0.155 < min(q) and max(q) < 0.236, q
    assert abs(i1 - mp.mpf("104.7")) < 0.1 and abs(i2 - mp.mpf("18.86")) < 0.01


def test_second_bottom_step_omega_4():
    """At omega 4 the same second step (441 -> 585 ³Pᵉ functions) is 2.9 % to 3.3 % of the first at every node from
    k = 100 to 1e5 and 3.2 % of it in I1 over [0, 1e4] (0.1055 against 3.261), against 18 % at omega 2; c_Pe moves by
    8.4e-8 (r2xa 0.701 442 258)."""
    import he_2p_ver_lnk as vl
    r = json.load(open(vl.OUT))["4 r2xq"]
    assert r["sizes"]["Pe"] == 585      # run 85 merged a ³S part into this record (sizes["S"])
    assert abs(mp.mpf(r["c_L"]["Pe"]) - mp.mpf("0.701442258")) < 1e-7
    tab, i1, i2 = pe.second(4, "r2xq", "r2xa", "r2x", "Pe")
    q = [x for k, _, _, x in tab if k >= 100]
    assert len(q) == 13 and 0.028 < min(q) and max(q) < 0.0335, q
    assert abs(i1 - mp.mpf("3.261")) < 1e-3 and abs(i2 - mp.mpf("0.1055")) < 1e-4
