"""W3c run 57: the subtracted form's W-term sources eta = E b_w - <H F|Y> and zeta = E b_vel - <H F|v> of P_L3 for 2³P in
the even channels ³S, ³Pᵉ and ³Dᵉ (helium/checks/w3c/he_2p_sub_even.py, NOTES.md section 70), on model bases and the
non-interacting 1s2p state only.

(E1) the identity in place of H gives b_w, b_vel and b_len exactly; (E2) a basis function in place of the source gives
the exact H of he_2p_channels.channel_matrices (H on the bra against H on the ket), lam 1 and 0, and a planted
non-Hermitian term in ³Pᵉ's action breaks it; (E3) on 1s2p, c^T zeta = <v|v> and c^T eta = <v|Y>, and planted errors (a
³Dᵉ velocity coefficient, the ³Pᵉ bra at lam 1) break it; (E4) zeta row by row by two routes on a short steep ladder;
(E5) singular integrals of eta and zeta against quadrature; (E6) the commutator identity [H, R] = -grad on an
interacting model state, and run 55's 53-bit rounding of the singular parts, put back on purpose, breaks it.
The 10 fast tests take about 3 s; the 13 slow ones (E3 to E6) a few minutes."""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import he_2p_channels as hc  # noqa: E402
import he_2p_sub_even as ev  # noqa: E402
from pe import lin  # noqa: E402

CH = ["S", "Pe", "De"]
TINY = mp.mpf(10) ** -100


@pytest.mark.parametrize("L", CH)
def test_e1_identity_in_place_of_h_gives_the_sources(L):
    r = ev.check_e1(L, ev.model_bases(1)[L], ev.model_p_basis(1))
    assert r == {"w": True, "vel": True, "len": True}


@pytest.mark.parametrize("L", CH)
@pytest.mark.parametrize("lam", [1, 0])
def test_e2_h_on_the_bra_equals_the_exact_h(L, lam):
    ok, n = ev.check_e2(L, ev.model_bases(1)[L], lam)
    assert ok and n > 5


def test_e2_catches_a_non_hermitian_change_of_the_pe_action(monkeypatch):
    orig = ev.pe.K_action

    def bad(prim, Z):
        k = orig(prim, Z)
        f = {(prim.a, prim.b, prim.c): 1}
        return lin((1, k), (1, ev.mul(ev.pe.d1(f, prim.alpha), {(-1, 0, 0): 1})))   # an extra phi_1/r1
    monkeypatch.setattr(ev.pe, "K_action", bad)
    ok, _ = ev.check_e2("Pe", ev.model_bases(1)["Pe"], 1)
    assert not ok


@pytest.mark.slow
@pytest.mark.parametrize("L", CH)
def test_e3_on_1s2p(L):
    r = ev.check_e3(L)
    assert r["counts"]["vel"] > 0 and r["ns_vv"] > 0      # zeta and <v|v> do carry singular integrals here
    assert r["counts"]["w"] == 0                          # Y has no inverse power on 1s2p (q = 0)
    assert abs(r["dz"]) < TINY and abs(r["de"]) < TINY
    assert abs(r["cz"]) > mp.mpf("0.1") and abs(r["ce"]) > mp.mpf("0.1")


@pytest.mark.slow
def test_e3_catches_a_changed_velocity_source(monkeypatch):
    orig = hc.de_source

    def bad(f, form):
        s = orig(f, form)
        if form == "vel":
            s = dict(s)
            s[3] = [(lin((2, m)), p) for m, p in s[3]]        # s_3 doubled (he_2p_channels' own sabotage case)
        return s
    monkeypatch.setattr(hc, "de_source", bad)
    r = ev.check_e3("De")
    assert abs(r["dz"]) > mp.mpf("1e-3")


@pytest.mark.slow
def test_e3_catches_the_bra_at_the_wrong_lam(monkeypatch):
    orig = ev.bra
    monkeypatch.setattr(ev, "bra", lambda L, kn, phi, Z=2, lam=1, act=True: orig(L, kn, phi, Z, 1, act))
    r = ev.check_e3("Pe")
    assert abs(r["dz"]) > mp.mpf("1e-3") and abs(r["de"]) > mp.mpf("1e-3")


@pytest.mark.slow
@pytest.mark.parametrize("L", CH)
def test_e4_zeta_row_by_row(L):
    r = ev.check_e4(L, rungs=("10", "640"))
    assert r["singular_rows"] > 0
    assert all(d.upper() < mp.mpf(10) ** -100 for d, _, _ in r["worst"].values())


@pytest.mark.slow
def test_e5_singular_integrals_against_quadrature():
    counts, worst = ev.check_e5("S", n_each=2)
    assert any(pat == "r^-2" for (_, pat) in counts)       # eta meets r^-2 through q on the interacting model
    assert all(v < mp.mpf(10) ** -50 for v in worst.values())


@pytest.mark.slow
@pytest.mark.parametrize("L", CH)
def test_e6_commutator_identity_on_an_interacting_model(L):
    r = ev.check_e6(L)
    assert r["patterns"].get("r^-2", 0) > 0
    for kind in ("w", "vel"):
        d = r[kind]
        assert d["ns_left"] > 0 and d["ns_right"] > 0
        assert abs(d["diff"]) < TINY * max(1, abs(d["left"]).mid())
        assert abs(d["left"]) > 1


@pytest.mark.slow
def test_e6_catches_53_bit_rounding_of_singular_parts(monkeypatch):
    orig = ev.sub._arb

    def rounded(ex, sing, dps=200):                         # run 55's bug: singular parts kept to 53 bits
        return orig(ex, mp.mpf(float(sing)) if sing != 0 else sing, dps)
    monkeypatch.setattr(ev.sub, "_arb", rounded)
    r = ev.check_e6("Pe")
    assert abs(r["w"]["diff"]) > mp.mpf(10) ** -30 or abs(r["vel"]["diff"]) > mp.mpf(10) ** -30
