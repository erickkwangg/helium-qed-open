"""W3c run 83: P_ver's ³Dᵉ part alone (he_2p_ver_pe.rows_one, `drows`) and the lower-band ladder r2xlo
(helium/checks/w3c/he_2p_ver_pe.py; NOTES.md section 99). Fast: one build of the ³Dᵉ channel at omega 2 without steep
functions (about 10 s), a merge into a temporary file, and the stored rows."""
import json
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_ver_lnk as vl  # noqa: E402
import he_2p_ver_pe as pe  # noqa: E402

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")


def test_de_alone_equals_run73_rows():
    """rows_one with L = "De" (no ³S, no ³Pᵉ) gives run 73's stored ³Dᵉ part W_De F_De(k)/N of the three-channel build
    (he_2p_verk_rows/none_w2.json, 20 digits) at k = 0, 100 and 1e5, at omega 2 without steep functions; and
    k [p_De(k) - c_De] tends to the basis's a_De as 1/k (he_2p_verk's check (d), channel by channel): its distance
    from a_De falls 10-fold from k = 1e5 to 1e6 (measured 4.1e-4 at 1e5 on this basis)."""
    old = json.load(open(os.path.join(HERE, "he_2p_verk_rows", "none_w2.json")))
    ks = ("0", "100", "100000", "1000000")
    r = pe.rows_one(2, "none", 1, "De", ks=ks)
    assert r["sizes"] == {"De": old["sizes"]["De"]} == {"De": 33}
    ref = {e["k"]: mp.mpf(e["De"]) for e in old["rows"]}
    mp.mp.dps = 30
    for e in r["rows"]:
        if e["k"] in ref:
            a, b = mp.mpf(e["De"]), ref[e["k"]]
            assert abs(a - b) <= mp.mpf("1e-19") * abs(b), (e["k"], a, b)
    cL, aL = mp.mpf(r["c_L"]["De"]), mp.mpf(r["a_L"]["De"])
    d = {e["k"]: mp.mpf(e["k"]) * (mp.mpf(e["De"]) - cL) - aL for e in r["rows"]}
    assert abs(d["100000"]) < mp.mpf("1e-3")
    assert 9 < d["100000"] / d["1000000"] < 11, (d["100000"], d["1000000"])


def test_rows_one_takes_only_pole_free_channels():
    try:
        pe.rows_one(2, "none", 1, "S", ks=("0",))
    except ValueError:
        return
    raise AssertionError("rows_one must refuse the ³S channel")


def test_store_merged(tmp_path, monkeypatch):
    """store_merged adds a channel to a stored record of the same omega and ladder, leaving its other channels as they
    were, and stores a new record when there is none."""
    out = tmp_path / "rows.json"
    monkeypatch.setattr(vl, "OUT", str(out))
    base = {"omega": 9, "ladder": "x", "E": "-2.1", "<P^2>": "4.2", "sizes": {"Pe": 3}, "c_L": {"Pe": "0.5"},
            "a_L": {"Pe": "0.1"}, "rows": [{"k": "0", "Pe": "1"}, {"k": "10", "Pe": "2"}]}
    vl.store(base)
    dr = {"omega": 9, "ladder": "x", "E": "-2.1", "<P^2>": "4.2", "sizes": {"De": 5}, "c_L": {"De": "0.7"},
          "a_L": {"De": "0.2"}, "rows": [{"k": "0", "De": "3"}, {"k": "10", "De": "4"}], "seconds build": {"De": 1},
          "seconds": 2}
    r = pe.store_merged(dr, "De")
    got = json.load(open(out))["9 x"]
    assert got == r
    assert got["sizes"] == {"Pe": 3, "De": 5} and got["c_L"] == {"Pe": "0.5", "De": "0.7"}
    assert got["rows"] == [{"k": "0", "Pe": "1", "De": "3"}, {"k": "10", "Pe": "2", "De": "4"}]
    new = dict(dr, ladder="y")
    pe.store_merged(new, "De")
    assert json.load(open(out))["9 y"] == new


def test_r2xlo_ladder():
    """r2xlo is r2x plus halfx's half-steps of the lower band, 15 to 480, so halfx = r2xlo plus 960 to 30 720."""
    import he_2p_pwf as pw
    lo, hx, r2x = (set(x) for x in (pe.LADDERS["r2xlo"], pe.LADDERS["halfx"], pw.LADDERS["r2x"]))
    assert r2x <= lo <= hx and len(lo) == 19
    assert sorted(lo - r2x, key=int) == ["15", "30", "60", "120", "240", "480"]
    assert sorted(hx - lo, key=int) == ["960", "1920", "3840", "7680", "15360", "30720"]


def test_lower_band_takes_the_density_step_at_omega_4():
    """At omega 4 the ³Pᵉ part's density step r2x -> halfx (section 98: +3.29 in I1 over [0, 1e4]) is taken by r2xlo, the
    half-steps 15 to 480 alone: 99.92 % to 100 % of it at every node from k = 100 to 1e5 and 99.93 % of its integral
    (3.287 of 3.289), so halfx's half-steps 960 to 30 720 move the rows by 0.002 in I1 at most below 1e4."""
    tab, ia, i_f = pe.band(4, "r2xlo", "halfx", "r2x", "Pe")
    assert mp.mpf("3.28") < ia < i_f < mp.mpf("3.30") and i_f - ia < mp.mpf("0.003")
    for k, a, f, q in tab:
        if k >= 100:
            assert mp.mpf("0.999") < q < mp.mpf("1.0005"), (k, q)


def test_lower_band_takes_the_density_step_at_omega_2():
    """At omega 2 (steep pairs of total degree 1, 8 functions per exponent against 24 at omega 4) the same density step
    is 32 times larger in I1 (104.5 over [0, 1e4]), and r2xlo again takes all of it: 99.87 % to 101.6 % at every node
    from k = 10 to 1e5 (100.1 % of the integral)."""
    tab, ia, i_f = pe.band(2, "r2xlo", "halfx", "r2x", "Pe")
    assert mp.mpf("104") < i_f < mp.mpf("105") and abs(ia / i_f - 1) < mp.mpf("0.002")
    for k, a, f, q in tab:
        assert mp.mpf("0.998") < q < mp.mpf("1.02"), (k, q)


def test_fits_on_r2xlo_read_as_on_halfx():
    """run 81's forms on r2xlo's ³Pᵉ rows (omega 4): with b fixed at -B1/3 and a k^2 term |c| < 0.012 C1 and residuals
    below 0.004 on all five windows, and with b free b within 3e-4 B1 of -B1/3, as on halfx (section 98's table)."""
    r = json.load(open(vl.OUT))["4 r2xlo"]
    third = mp.mpf(1) / 3
    n = 0
    for (L, label, lo, hi), v in vl.fits(r).items():
        if L == "Pe" and label == "+ k^2, b fixed":
            assert abs(v["c/C1"]) < mp.mpf("0.012") and v["res"] < mp.mpf("0.004"), (lo, hi)
            n += 1
        if L == "Pe" and label == "+ k^2":
            assert abs(v["b/B1"] + third) < mp.mpf("3e-4"), (lo, hi)
    assert n == 5


def test_lowest_half_steps_take_the_step():
    """The three lowest half-steps alone (r2xa: r2x plus 15, 30, 60) take 99.15 % to 99.4 % of the ³Pᵉ density step
    r2x -> r2xlo at every node from k = 100 to 1e5 at omega 4 (3.261 of 3.287 in I1 over [0, 1e4]), and 97 % to 103 % at
    omega 2 (100.1 % of the integral), where the half-steps 120, 240, 480 alone (r2xb) take 4.7 % of the integral."""
    tab, ia, i_f = pe.band(4, "r2xa", "r2xlo", "r2x", "Pe")
    assert mp.mpf("3.25") < ia < mp.mpf("3.27") and mp.mpf("0.99") < ia / i_f < mp.mpf("0.995")
    for k, a, f, q in tab:
        if k >= 100:
            assert mp.mpf("0.991") < q < mp.mpf("0.995"), (k, q)
    tab, ia, i_f = pe.band(2, "r2xa", "r2xlo", "r2x", "Pe")
    assert abs(ia / i_f - 1) < mp.mpf("0.002")
    for k, a, f, q in tab:
        assert mp.mpf("0.96") < q < mp.mpf("1.04"), (k, q)
    _, ib, _ = pe.band(2, "r2xb", "r2xlo", "r2x", "Pe")
    assert mp.mpf("0.04") < ib / i_f < mp.mpf("0.055")
