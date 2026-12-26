"""W3c run 82: P_ver's ³Pᵉ part of 2³P alone (helium/checks/w3c/he_2p_ver_pe.py; NOTES.md section 98). Fast: one
build of the ³S and ³Pᵉ channels at omega 2 without steep functions (about 10 s), and the stored rows."""
import json
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_ver_lnk as vl  # noqa: E402
import he_2p_ver_pe as pe  # noqa: E402


def test_pe_alone_equals_run81_path():
    """channel_data with channels=("Pe",) (no ³S pole) gives the ³Pᵉ rows, c_Pe and a_Pe of run 81's ³S + ³Pᵉ build at
    every digit, at omega 2 on the shared channel bases (no steep functions)."""
    ks = ("0", "100", "100000")
    a = pe.rows_pe(2, "none", 1, ks=ks)
    b = vl.rows(2, "none", 1, ks=ks)
    assert a["sizes"] == {"Pe": b["sizes"]["Pe"]} == {"Pe": 17}
    assert a["c_L"]["Pe"] == b["c_L"]["Pe"] and a["a_L"]["Pe"] == b["a_L"]["Pe"]
    for ea, eb in zip(a["rows"], b["rows"]):
        assert ea["k"] == eb["k"] and ea["Pe"] == eb["Pe"]


def test_halfx_ladder():
    """halfx is rule HE2P-E2's main ladder `half` carried on to r2x's top with the same two ratios."""
    lad = [mp.mpf(x) for x in pe.LADDERS["halfx"]]
    import he_2p_pwf as pw
    assert pe.LADDERS["halfx"][:17] == pw.LADDERS["half"]
    assert lad[-1] == mp.mpf(pw.LADDERS["r2x"][-1]) and len(lad) == 25
    for i in range(1, len(lad)):
        assert lad[i] / lad[i - 1] in (mp.mpf(3) / 2, mp.mpf(4) / 3)
    assert set(pw.LADDERS["r2x"]) <= set(pe.LADDERS["halfx"])


def test_stored_halfx_rows():
    """The stored ³Pᵉ rows on halfx at omega 4 (657 functions) cover the dense grid; at k = 0 and 1 they equal r2x's to
    2.5e-7 (1.9e-7 and 2.2e-8: the ladder hardly matters there)."""
    allr = json.load(open(vl.OUT))
    r, b = allr["4 halfx"], allr["4 r2x"]
    assert r["sizes"]["Pe"] == 657
    assert [e["k"] for e in r["rows"]] == list(vl.KS)
    for ea, eb in zip(r["rows"][:2], b["rows"][:2]):
        assert abs(mp.mpf(ea["Pe"]) - mp.mpf(eb["Pe"])) < mp.mpf("2.5e-7")


def _pe_fits(ladder):
    r = json.load(open(vl.OUT))[f"4 {ladder}"]
    return {(label, lo, hi): v for (L, label, lo, hi), v in vl.fits(r).items() if L == "Pe"}


def test_pe_fits_hold_on_halfx_not_on_r2x():
    """With b fixed at -B1/3 and a k^2 term, halfx's ³Pᵉ part reads |c| < 0.012 C1 with residuals below 0.004 on all
    five windows (measured -0.0113 to -0.0056 C1, 2e-4 to 3.6e-3), where r2x's reads up to 0.24 C1 with residuals up to
    0.17; with b free (and k^2), halfx's b is -B1/3 to 3e-4 B1 (r2x's drifts by up to 0.012 B1)."""
    h, x = _pe_fits("halfx"), _pe_fits("r2x")
    third = mp.mpf(1) / 3
    for (label, lo, hi), v in h.items():
        if label == "+ k^2, b fixed":
            assert abs(v["c/C1"]) < mp.mpf("0.012") and v["res"] < mp.mpf("0.004"), (lo, hi)
        if label == "+ k^2":
            assert abs(v["b/B1"] + third) < mp.mpf("3e-4"), (lo, hi)
    assert max(v["res"] for (lab, lo, hi), v in x.items() if lab == "+ k^2, b fixed") > mp.mpf("0.1")
    assert max(abs(v["b/B1"] + third) for (lab, lo, hi), v in x.items() if lab == "+ k^2") > mp.mpf("0.01")


def test_density_step_against_top_step():
    """The ³Pᵉ part's rows (Y = k [p - c], <P^2>_N) move by +3.29 integrated over [0, 1e4] from r2x to halfx (a density
    step), against 0.003 from r2x to r2xx (a top step), and the difference grows with k (1.0e-4 at k = 100, 4.6e-4 at
    1e4, 1.2e-3 at 1e5)."""
    pts, dens = pe.step(4, "halfx", "r2x", "Pe")
    _, top = pe.step(4, "r2xx", "r2x", "Pe")
    assert mp.mpf("3.2") < dens < mp.mpf("3.4")
    assert abs(top) < mp.mpf("0.01")
    y = dict(pts)
    assert mp.mpf("0.9e-4") < y[100] < y[10000] < y[100000] < mp.mpf("1.3e-3")


def test_s_control_on_halfx():
    """The ³S part on halfx (718 functions): the same density step moves it by 0.074 in I1 over [0, 1e4] (45 times less
    than ³Pᵉ), its 2³S pole coefficients stay r2x's to 3e-8 relative, its fits still read c within 0.004 C1 of 0 (b fixed
    at -B1/9, with k^2), and per share the ³Pᵉ part stays within 1.2e-4 of it from k = 200 to 1e5 on halfx (r2x: up to
    3.2e-3)."""
    _, ds = pe.step(4, "halfx", "r2x", "S")
    assert mp.mpf("0.06") < ds < mp.mpf("0.09")
    allr = json.load(open(vl.OUT))
    h, x = allr["4 halfx"], allr["4 r2x"]
    for key in ("alpha W_S/N", "beta W_S/N"):
        assert abs(mp.mpf(h[key]) / mp.mpf(x[key]) - 1) < mp.mpf("3e-8")
    for (L, label, lo, hi), v in vl.fits(h).items():
        if L == "S" and label == "+ k^2, b fixed":
            assert abs(v["c/C1"]) < mp.mpf("0.004") and v["res"] < mp.mpf("0.002"), (lo, hi)
    ys, yp = pe.y_share(h, "S"), pe.y_share(h, "Pe")
    xs, xp = pe.y_share(x, "S"), pe.y_share(x, "Pe")
    big = [k for k in ys if mp.mpf(k) >= 200]
    assert max(abs(yp[k] - ys[k]) for k in big) < mp.mpf("1.2e-4")
    assert max(abs(xp[k] - xs[k]) for k in big) > mp.mpf("3e-3")
