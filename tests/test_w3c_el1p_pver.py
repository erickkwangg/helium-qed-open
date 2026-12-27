"""W3c runs 114 to 116: P_ver's channels with Phi's omega decoupled from the channel basis's (he_el1p_pver.py;
helium/checks/w3c/NOTES.md sections 130 to 132; run 116 added the 3S channel with its 2³S pole). Blind to the lead.
Small bases only, about 30 s; no value of E_L1."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1p_pver as P  # noqa: E402

KS = ["0", "1", "100", "10000"]
TINY = 10


class Tiny:
    """Within the block he_2p_channels.chan_for returns {L: basis} (the coupled path on a chosen basis)."""

    def __init__(self, basis, L="Pe"):
        self.basis, self.L = basis, L

    def __enter__(self):
        import he_2p_channels as C
        self.orig = C.chan_for
        basis, L = self.basis, self.L
        C.chan_for = lambda *a, **k: {L: list(basis)}
        return self

    def __exit__(self, *exc):
        import he_2p_channels as C
        C.chan_for = self.orig
        return False


@pytest.fixture(scope="module")
def tiny():
    basis = P.basis_of("Pe", 2, "r2xa", "base")[:TINY]
    ch = P.channel("Pe", 2, "r2xa", "base", workers=1, basis=basis)
    return basis, ch


def test_coupled_case_equals_rows_one(tiny):
    """For omega_Phi = omega_ch the split route gives he_2p_ver_pe.rows_one's record to every stored digit."""
    import he_2p_ver_pe as vpe
    basis, ch = tiny
    mine = P.rows(ch, P.phi(2), KS)
    with Tiny(basis):
        ref = vpe.rows_one(2, "r2xa", 1, "Pe", KS)
    for f in ("E", "<H_B>", "<P^2>", "c_L", "a_L", "sizes", "rows"):
        assert mine[f] == ref[f], f


def test_coupled_case_equals_rows_one_de():
    """Run 115: the same for the 3De channel (attach's de_sources branch) on a 10-function r2x basis."""
    import he_2p_ver_pe as vpe
    basis = P.basis_of("De", 2, "r2x", "base")[:TINY]
    ch = P.channel("De", 2, "r2x", "base", workers=1, basis=basis)
    mine = P.rows(ch, P.phi(2), KS)
    with Tiny(basis, "De"):
        ref = vpe.rows_one(2, "r2x", 1, "De", KS)
    for f in ("E", "<H_B>", "<P^2>", "c_L", "a_L", "sizes", "rows"):
        assert mine[f] == ref[f], f
    assert mine["sizes"] == {"De": TINY} and mine["rows"][0]["k"] == "0"


def test_decoupled_phi_is_phis(tiny):
    """Phi(3) on the omega 2 basis carries Phi(3)'s E, <H_B> and <P^2>, not Phi(2)'s, and its rows differ."""
    _, ch = tiny
    r2, r3 = P.rows(ch, P.phi(2), KS), P.rows(ch, P.phi(3), KS)
    assert r3["omega_phi"] == 3 and r3["omega_ch"] == 2
    assert r3["E"].startswith("-2.13315828627")          # Phi(3)'s energy (he_2p_dpsi.State(3))
    assert r3["<H_B>"] == "-1.966858234667537"           # dp.first(3), he_2p_dpsi_output.txt
    assert r2["<H_B>"] == "-1.969856258337317"
    assert all(a["Pe"] != b["Pe"] for a, b in zip(r2["rows"], r3["rows"]))


def test_large_k_limit(tiny):
    """On a finite basis k (p_Pe - c_Pe) tends to a_Pe (he_2p_verk's check (d)), for a decoupled Phi too."""
    _, ch = tiny
    r = P.rows(ch, P.phi(4), ["1e8", "1e9"])     # c_L is stored to 20 digits, so k stays well below 1e12
    mp.mp.dps = 40
    c, a = mp.mpf(r["c_L"]["Pe"]), mp.mpf(r["a_L"]["Pe"])
    res = [abs(mp.mpf(e["k"]) * (mp.mpf(e["Pe"]) - c) - a) for e in r["rows"]]
    assert res[0] < 1e-5 * abs(a) and 8 < res[0] / res[1] < 12      # the next term falls as 1/k


def test_step_of_a_record_with_itself_is_zero():
    """The step reader on one stored record against itself: every part exactly 0 (no record of this file needed)."""
    rec = json.load(open(P.STORED))["Pe 2 r2xa base G12"]
    r = dict(rec, chan="Pe", omega_phi=2, omega_ch=2)
    s = P.step(r, r)
    assert s["below"] == 0 and s["tail"] == 0 and s["dc"] == 0


@pytest.mark.parametrize("which", P.CHECKS)
def test_stored_coupled_record_reproduced(which):
    """If this file's records exist: Phi(2) on the omega 2 r2xa plain 3Pe basis and Phi(4) on the omega 4 three-set one
    (run 114), and Phi(2) on the two omega 2 r2x 3De bases of DE_BASES (run 115), equal run 99's and 100's stored
    records in all 52 rows and every field."""
    if not os.path.exists(P.OUT) or P.key_of(*which[0]) not in json.load(open(P.OUT)):
        pytest.skip("no record yet")
    n, bad, fields = P.check(which=which)
    assert n == 52 and bad == [] and fields == []


def test_lin_of_a_constant_row_is_its_part_on_0_1():
    """With the EFGHI+d form a constant row c is all offset: the fitted d0 removes it on [1, inf), so Lin = c."""
    import he_el1p as e1
    mp.mp.dps = 40
    W = e1.grid()
    # 1e-18 is G(12)'s own quadrature error for a constant on [1, K] (Gauss-Legendre in ln k; section 129 item 3)
    assert abs(P.lin({k: mp.mpf(3) for k in W}) - 3) < mp.mpf("1e-15")


def test_separability_of_a_basis_with_itself_is_zero():
    """Two copies of one set of records: every Phi step's Lin agrees exactly (b - a = 0)."""
    rec = json.load(open(P.STORED))["Pe 2 r2xa base G12"]
    r2 = dict(rec, chan="Pe", omega_phi=2, omega_ch=2)
    r3 = dict(r2, omega_phi=3, rows=[dict(e, Pe=str(mp.mpf(e["Pe"]) * (1 + mp.mpf(e["k"]) * mp.mpf("1e-9"))))
                                     for e in rec["rows"]])
    out = P.separability({2: r2, 3: r3}, {2: r2, 3: r3})
    assert len(out) == 1 and out[0]["lin b - a"] == 0 and out[0]["lin a"] != 0


S_TINY = 20


def test_coupled_case_equals_lnk_rows_s():
    """Run 116: for the 3S channel (the 2³S state from the channel build, the pole split per Phi) the split route gives
    he_2p_ver_lnk.rows's record (channels ("S",), approx_s, as he_2p_ver_s_tail.build) to every stored digit, the
    pole's k0, alpha and beta too, on 20 functions of the omega 2 r2xa cap+0 basis."""
    import he_2p_ver_lnk as vl
    basis = P.s_basis(2, "r2xa", "cap+0")[:S_TINY]
    ch = P.channel("S", 2, "r2xa", "cap+0", workers=1, basis=basis)
    mine = P.rows(ch, P.phi(2), KS)
    with Tiny(basis, "S"):
        ref = vl.rows(2, "r2xa", 1, channels=("S",), ks=KS, approx_s=True)
    for f in ("E", "<H_B>", "<P^2>", "c_L", "a_L", "sizes", "rows") + P.POLE_FIELDS:
        assert mine[f] == ref[f], f
    assert mine["sizes"] == {"S": S_TINY} and set(mine["rows"][0]) == {"k", "S smooth", "S"}
    assert mine["E_s"].startswith("-2.1752")            # the 2³S level on these 20 functions
    assert 0.04 < float(mine["k0"]) < 0.045


def test_s_basis_sizes():
    """The 3S bases of S_BASES have the sizes of the stored coupled records (336, 366) and 598 and 558 at omega_ch 3."""
    assert [len(P.s_basis(och, lad, var)) for _, och, lad, var in P.S_BASES] == [336, 366, 598, 558]
    assert P.s_words("extra1,cap+1,cmax2") == (1, 1, 1, 2) and P.s_words("cap+0") == (0, 0, 1, 1)


def test_s_reader_pole_and_linearity():
    """lin_rec on a stored 3S record: the full row minus the smooth row is the pole alpha'/(k0 - k) + beta'/(k0 - k)^2
    with alpha' = -alpha W_S/N (to the stored 16 digits), and a smooth change g of both rows moves lin_rec by Lin(k g)
    exactly as the pole-free estimator gives it (the estimator is linear; the pole term does not change)."""
    rec = json.load(open(P.S_STORED))["S 2 r2xa cap+1 cmax2 G12"]
    r = dict(rec, omega_phi=2, omega_ch=2)
    mp.mp.dps = 40
    al, be, k0 = P.pole_of(r)
    for e in r["rows"][1:]:
        k = mp.mpf(e["k"])
        pole = al / (k0 - k) + be / (k0 - k) ** 2
        assert abs((mp.mpf(e["S"]) - mp.mpf(e["S smooth"])) / pole - 1) < mp.mpf("1e-14")
    g = {e["k"]: mp.mpf(1) / (mp.mpf(e["k"]) + 1) ** 2 for e in r["rows"]}
    r2 = dict(r, rows=[dict(e, S=str(mp.mpf(e["S"]) + g[e["k"]]), **{"S smooth": str(mp.mpf(e["S smooth"]) + g[e["k"]])})
                       for e in r["rows"]])
    (i1, q1), (i2, q2) = P.lin_rec(r), P.lin_rec(r2)
    assert q1 == q2
    want = P.lin({k: mp.mpf(k) * v for k, v in g.items()})
    assert abs((i2 - i1) - want) < mp.mpf("1e-12") * abs(want) + mp.mpf("1e-20")


@pytest.mark.parametrize("which", P.S_CHECKS)
def test_stored_coupled_record_reproduced_s(which):
    """If this file's 3S records exist (run 116): Phi(2) on the two omega 2 r2xa 3S bases of S_BASES equals run 101's
    stored records (he_2p_ver_s_tail_rows.json) in all 52 rows and every field, the pole's k0, alpha and beta too."""
    if not os.path.exists(P.OUT) or P.key_of(*which[0]) not in json.load(open(P.OUT)):
        pytest.skip("no record yet")
    n, bad, fields = P.check(which=which)
    assert n == 52 and bad == [] and fields == []
