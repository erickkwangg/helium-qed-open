"""W3c run 77: the second-order term of appendix A's printed D1 for 2³P (helium/checks/w3c/he_2p_t2.py; NOTES.md
section 92). Blind to the lead. The fast tests check <F|K1 Phi> by the Laplacian identity against a direct finite-part
quadrature and against the electron-2 form; the slow test redoes the omega 2 row and ties it to the stored rows and to
run 69's <H_B>."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_2p_t2 as t  # noqa: E402


@pytest.fixture(scope="module")
def checked():
    return t.check(2, n_sample=3)


def test_identity_route_equals_direct_quadrature_and_electron_2(checked):
    assert len(checked["pairs"]) == 6
    for p in checked["pairs"]:
        assert abs(p["kd"] / p["k1"] - 1) < 1e-10, p["prim"]            # two routes, two integrators
        assert abs(p["k2"] - p["k1"]) < mp.mpf(10) ** -40 * abs(p["k1"]), p["prim"]   # exchange: K2 -> K1
        assert abs(p["c2"]) < 1e-12 and abs(p["c1"]) < 1e-10 * max(1.0, abs(float(p["k1"]))), p["prim"]


def test_phi_k1_phi_is_minus_half_d0(checked):
    # by parts <Phi|K1 Phi> = -(1/2) <|Phi|^2 4 pi delta3(r1)>; the identity route meets it by construction, the direct
    # quadrature independently
    assert abs(checked["phi_k1_identity"] - checked["minus_d0_half"]) < mp.mpf(10) ** -40
    kd, c2, c1 = checked["phi_k1_direct"]
    assert abs(kd / float(checked["minus_d0_half"]) - 1) < 1e-12
    assert abs(c2) < 1e-12 and abs(c1) < 1e-12
    # T2 = -4 Z sum c_i k_i / N mixes he_pl1_ver's integrals (k_i) with po.py's exact S (N = x^T S x): same norm
    assert abs(checked["N_vec"] / checked["N_po"] - 1) < mp.mpf(10) ** -40


def test_h_a_source_from_its_parts_equals_run_69_form_a():
    # H_A = -(1/2)(E - V)^2 + (1/4) lap1 lap2 - (Z/4)(K1 + K2) - (1/2) p1 B p2 with this file's K part, against the H_B
    # elements plus a_shift (run 69): equal for any Phi by the SymPy identity H_A f - H_B f = (Z/2)(1/r1 + 1/r2)(H - E) f
    res = t.ha_check(2, n_sample=2)
    assert len(res) == 4
    for p in res:
        assert abs(p["direct"] / p["ref"] - 1) < mp.mpf(10) ** -40, p["prim"]
        assert abs(p["parts"]["K"]) > 0.1 * abs(p["parts"]["mult"]), p["prim"]       # the K part is no small share


def test_psteep_set_puts_the_steep_exponent_on_the_p_electron():
    fs = t.psteep_set("r4", 3)
    assert len(fs) == 168
    kappas = set(t.dp.LADDERS["r4"])
    assert all(str(f.alpha) in kappas and str(f.beta) in ("2", "5/2") and f.a <= 1 and f.c <= 1 for f in fs)
    # stored at omega 5 (section 92): the p-steep functions lower T2 by about 0.009 in both forms
    rows = json.load(open(t.LADDER_ROWS))
    base, ps = json.load(open(t.ROWS))["5"], rows["5 r4 deg 3 c 1 + psteep r4 deg 3"]
    for f in ("A", "B"):
        d = mp.mpf(ps[f"T2_{f}"]) - mp.mpf(base[f"T2_{f}"])
        assert -0.0100 < d < -0.0088, f


def test_run76_first_order_parse():
    fo = t.run76_first_order()
    assert sorted(fo) == [2, 3, 4, 5, 6, 7]
    assert abs(fo[7]["sum"] - mp.mpf("-300.5942462091")) < 1e-12
    assert abs(fo[2]["e4fac"] - mp.mpf("9.065430863888")) < 1e-14
    assert abs(fo[4]["pdp_b"] - mp.mpf("0.135165303901489")) < 1e-16


@pytest.mark.slow
def test_omega_2_row_against_stored_rows_and_run_69():
    rec = t.one_row(2, workers=2, verbose=False)
    stored = json.load(open(t.ROWS))["2"]
    for k in ("T2_A", "T2_B", "E1_A", "E1_B", "E2_A", "E2_B", "D1_b_A"):
        assert abs(mp.mpf(rec[k]) - mp.mpf(stored[k])) < mp.mpf(10) ** -15 * max(1, abs(mp.mpf(stored[k]))), k
    # run 69's <H_B> at omega 2 (he_2p_dpsi_output.txt, NOTES.md section 83: -1.969 856 258)
    assert abs(mp.mpf(rec["E1_B"]) - mp.mpf("-1.969856258")) < 1e-9
    # the non-interacting 1s2p product gives 571/3 for this term (he_d1_product); helium's lies within 1 %
    assert abs(mp.mpf(rec["T2_A"]) / (mp.mpf(571) / 3) - 1) < 0.01
