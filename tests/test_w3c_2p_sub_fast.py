"""W3c run 59: he_2p_sub_fast.py builds he_2p_sub's sigma, b and ³Pᵒ's H and S, and he_2p_sub_even's eta, zeta, b_w and
b_vel, by block products (NOTES.md section 72).

Fast: the direct tail sum against the logarithm and against he_pl3_sub's nsum branch; rm2_fast against rm2_exact; (F2) on
the ³Dᵒ model basis (b, S and H exactly equal to he_2p_odd's); the readings at omega 2 without steep functions equal to
the stored he_2p_sub readings; the even channels' b_w and b_vel at omega 2 exactly equal to he_2p_w's and
he_2p_channels', and their readings at omega 2 without steep functions equal to the stored he_2p_sub_even ones. Slow: (F1)
and (F2) on the three model bases, the omega 2 readings with std5, and (F4) in each even channel at omega 2.
"""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_2p_sub_fast as F  # noqa: E402

STD5 = ("5", "10", "40", "160", "640", "2560")


def test_tail_against_the_logarithm():
    with mp.workdps(260):
        for y in (mp.mpf(1) / 7, mp.mpf("0.3"), mp.mpf("0.49")):
            for p in (0, 3, 11):
                ref = -mp.log(1 - y) - mp.fsum(y ** m / m for m in range(1, p + 1))
                got = F._tail(y, p, 200)
                assert abs(got - ref) / ref < mp.mpf("1e-205")


def test_t2_against_the_nsum_branch():
    import he_pl3_sub
    with mp.workdps(200):
        A, B = mp.mpf(13) / 5, mp.mpf(42) / 5        # y = A / (A + B) < 1/2: the nsum branch
        for p in (0, 4):
            ref = he_pl3_sub._t2(p, -1, A, B)
            got = F.t2_fast(p, -1, A, B)
            assert abs(got - ref) / abs(ref) < mp.mpf("1e-195")


def test_rm2_fast_against_rm2_exact():
    import he_pl3_sub
    for i, k, A, B in ((0, -1, "13/5", "42/5"), (2, 1, "3", "7/5"), (-1, 0, "21/10", "12")):
        ref = he_pl3_sub.rm2_exact(i, k, A, B)
        got = F.rm2_fast(i, k, A, B)
        with mp.workdps(200):
            assert abs(got - ref) / abs(ref) < mp.mpf("1e-195")


def test_exact_parts_on_the_do_model():
    basis, pb = F.model_case("Do")
    res = F.compare_exact("Do", basis, pb)
    assert set(res) == {"b_vel", "b_len", "S_lam1", "H_lam1", "S_lam0", "H_lam0"}
    assert all(res.values())


def test_readings_omega2_without_steep_functions_match_he_2p_sub():
    r = F.readings(2, ())
    _, ok = F.agree(F.as_parsed(r), F.stored("python he_2p_sub.py read 2"))
    assert ok


def test_stored_block_parser():
    d = F.stored("python he_2p_sub.py readch 6 Po 5 10 40 160 640 2560")
    assert d["Po"]["n"] == 975
    assert abs(d["Po"]["sub0"][0] - mp.mpf("0.567074078177")) < mp.mpf("1e-12")


@pytest.mark.slow
@pytest.mark.parametrize("channel", ["Fo", "Do", "Po"])
def test_models_f1_f2(channel):
    basis, pb = F.model_case(channel)
    f1 = F.compare_parts(channel, basis, pb)
    assert f1["same"]
    assert f1["dmax"].upper() < 1e-100
    assert f1["rm2_rel"] < mp.mpf("1e-180")
    assert f1["patterns_old"] == f1["patterns_new"]
    assert all(F.compare_exact(channel, basis, pb).values())


@pytest.mark.slow
def test_readings_omega2_std5_match_he_2p_sub():
    r = F.readings(2, STD5)
    _, ok = F.agree(F.as_parsed(r), F.stored("python he_2p_sub.py read 2 " + " ".join(STD5)))
    assert ok


def _even_case(omega=2, steep=()):
    import he_2p_channels as hc
    from states import STATE_SETUPS, solve_state
    st = solve_state("2^3P", omega, prec=384)
    return st, hc.chan_for(omega, STATE_SETUPS["2^3P"]["sets"], 0, steep=steep)


def test_even_b_exact_omega2():
    import he_2p_channels as hc
    import he_2p_w as hw
    st, chan = _even_case()
    for L in ("S", "Pe", "De"):
        _, _, bw, bv, _ = F.even_sources(L, chan[L], st.basis, st.energy)
        assert bw == hw.w_source_matrix(L, chan[L], st.basis)
        assert bv == hc.source_matrix(L, chan[L], st.basis, "vel")


def test_even_readings_omega2_without_steep_functions_match_he_2p_sub_even():
    r = F.even_readings(2, ())
    new = {(2, (), 0, L): dict(n=d["n"], **{f: (mp.mpf(d[f].mid().str(40, radius=False)),
                                                  mp.mpf(d[f].rad().str(5, radius=False))) for f in ("sub", "dir", "A", "G")})
           for L, d in r.items()}
    old = F.parse_even(open(F.EVEN_READINGS, encoding="utf-8").read().split("\n"))
    rows = F.compare_even_lines(new, old)
    assert len(rows) == 3 and all(ok for _, _, ok in rows)


@pytest.mark.slow
@pytest.mark.parametrize("L", ["S", "Pe", "De"])
def test_even_f4_omega2(L):
    st, chan = _even_case()
    r = F.compare_even(L, chan[L], st.basis)
    assert r["w_same"] and r["vel_same"] and r["b_w"] and r["b_vel"]
    assert r["w_dmax"].upper() < 1e-100 and r["vel_dmax"].upper() < 1e-100
    assert r["rm2"][0] < mp.mpf("1e-180")
