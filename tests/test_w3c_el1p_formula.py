"""W3c run 122: the 2³P version of section 43's direct check of appendix A's printed D1, and its one-electron
calibration (helium/checks/w3c/he_el1p_formula.py; NOTES.md section 138). One electron and synthetic records only:
no helium record is read, no value of E_L1. The one-electron rows are stored (he_el1p_formula_rows.json), so every
test here reads them; a few seconds in all."""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1p_formula as M  # noqa: E402

G_FORMS = ("D + (E + F ln k)/sqrt(k) + G/k", "D + a k + (E + F ln k)/sqrt(k) + G/k")


def test_nodes_and_windows():
    """The X panel's nodes from 100 are the row drivers' (he_el1p_rows.nodes) and 13 of section 43's 15 k; the windows
    inside them are section 43's six up to 1e5."""
    import he_el1p_rows as R
    x = M.x_nodes()
    assert x == tuple(k for _, _, k in R.nodes(("X",)) if mp.mpf(k) >= 100)
    assert len(x) == 13 and set(x) < set(M.KS) and set(M.KS) - set(x) == {"300000", "1000000"}
    assert M.windows_on(x) == tuple(w for w in M.WINDOWS if mp.mpf(w[1]) <= 100000)
    assert len(M.windows_on(x)) == 6 and M.windows_on(M.KS) == M.WINDOWS


def test_fit_recovers_an_exact_shape():
    """Rows whose W is exactly D + (E + F ln k)/sqrt k + G/k: every form that holds that shape returns D on every
    window (to 1e-20); D_ref shifts the answer by itself."""
    mp.mp.dps = 40
    c = {"A1": mp.mpf("-33.1"), "B1": mp.mpf("44.7"), "C1": mp.mpf("63.3")}
    D, E, Fl, G = mp.mpf("-127.5"), mp.mpf("-410.2"), mp.mpf("37.9"), mp.mpf("250.1")
    F = {}
    for kk in M.KS:
        k = mp.mpf(kk)
        W = D + (E + Fl * mp.log(k)) / mp.sqrt(k) + G / k
        F[kk] = c["A1"] + c["B1"] / mp.sqrt(k) + c["C1"] * mp.log(k) / k + W / k
    got = M.fits(M.w_of(F, c), D)
    for name in G_FORMS + ("D + (E + F ln k)/sqrt(k) + (G + H ln k)/k",):
        for w in M.WINDOWS:
            assert abs(got[(name, w)][0]) < mp.mpf(10) ** -20, (name, w)
    shifted = M.fits(M.w_of(F, c), D + 1)
    assert abs(shifted[(G_FORMS[0], M.WINDOWS[0])][0] + 1) < mp.mpf(10) ** -20


def test_he_plus_bias_equals_section43():
    """The 1s (Z = 2) bias on section 43's He+ rows equals its printed He+ bias (he_d1_gap_output.txt) at every printed
    digit, all 56 entries (the same rows, forms and windows)."""
    b = M.bias(None)
    pr = M.section43_bias()
    assert len(pr) == 56
    for key, s in pr.items():
        assert M._agrees(b[key][0], s), (key, s)


def test_the_2p_share():
    """The model 1s 2p(1)'s bias is 1s's plus 2p(1)'s (the fit is linear); the 2p electron's bias is below 4e-4 at
    Z_out = 1 and below 0.06 at Z_out = 2 on every form and window, and below 1e-4 and 0.012 on the G/k forms; its two
    ladders agree to 1e-12."""
    b1 = M.bias(None)
    bm = M.bias(1)
    for z, (lim, lim_g) in {1: ("4e-4", "1e-4"), 2: ("0.06", "0.012")}.items():
        c2 = M.one_constants("2p", z)
        b2 = M.fits(M.w_of(M.one_rows("2p", z, "L240"), c2), c2["D1"])
        b2c = M.fits(M.w_of(M.one_rows("2p", z, "L200"), c2), c2["D1"])
        for key, v in b2.items():
            assert abs(v[0]) < mp.mpf(lim), (z, key)
            assert abs(v[0] - b2c[key][0]) < mp.mpf(10) ** -12, (z, key)
            if key[0] in G_FORMS:
                assert abs(v[0]) < mp.mpf(lim_g), (z, key)
            if z == 1:
                assert abs(bm[key][0] - b1[key][0] - v[0]) < mp.mpf(10) ** -20, key


def test_fake_records_through_from_records():
    """he_el1p_sum's synthetic records at the X panel's nodes (pure 2³S poles and pole-free parts, exact A1 and D1):
    from_records' full rows give D1 to 1e-8 on the G/k forms and to 2e-6 on every form."""
    out = M.fake_check()
    assert set(out) == {"B", "A"}
    for form, d in out.items():
        assert len(d) == 42
        for key, v in d.items():
            assert abs(v) < mp.mpf("2e-6"), (form, key)
            if key[0] in G_FORMS:
                assert abs(v) < mp.mpf("1e-8"), (form, key)


def test_check_on_the_model():
    """check() on the model's own rows and exact constants: the residual after the bias is 0 (to 1e-20) with D_ref the
    exact D1, and -delta with D_ref moved by delta; on the X panel's nodes only the six windows inside 1e5 appear."""
    F, c = M.model(1)
    got = M.check(F, c, c["D1"], z_out=1)
    assert all(abs(v[1]) < mp.mpf(10) ** -20 for v in got.values())
    moved = M.check(F, c, c["D1"] + mp.mpf("0.05"), z_out=1)
    assert all(abs(v[1] + mp.mpf("0.05")) < mp.mpf(10) ** -20 for v in moved.values())
    x = M.x_nodes()
    part = M.check({k: F[k] for k in x}, c, c["D1"], z_out=1)
    assert {w for _, w in part} == set(M.windows_on(x))


@pytest.mark.parametrize("z", M.Z_OUTS)
def test_stored_rows_are_complete(z):
    """The stored record holds 2p at both Z_out on both ladders and 1s on L240, at all 15 k, with ball radii below
    1e-60."""
    import json
    d = json.load(open(M.ROWS))["rows"]
    for key in (f"2p Z{z} L240", f"2p Z{z} L200", "1s Z2 L240"):
        assert set(d[key]) == set(M.KS), key
        assert max(v[1] for v in d[key].values()) < 1e-60, key


def test_scaled_subtraction():
    """check's scale option (section 138, after the first push): on the model with its 1s part scaled by 0.99 (rows
    and constants) the residual is 0 with scale 0.99 and -0.01 x 1s's bias with scale 1 (to 1e-20); 1 % of lambda is
    at most 0.026 on the offset form's six windows to 1e5 and below 1e-3 on (1000, 1e5)."""
    sc = M.scaled_model_check(mp.mpf("0.99"))
    assert sc["scaled"] < mp.mpf(10) ** -20 and sc["unscaled"] < mp.mpf(10) ** -20
    b1 = M.part_bias(None)
    off = G_FORMS[1]
    x = M.windows_on(M.x_nodes())
    assert max(abs(b1[(off, w)]) / 100 for w in x) < mp.mpf("0.026")
    assert abs(b1[(off, ("1000", "100000"))]) / 100 < mp.mpf("1e-3")
