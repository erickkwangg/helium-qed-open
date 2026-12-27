"""W3c run 112: the channel bases of rule HE2P-E1's draft (E_L1 of helium 2³P; NOTES.md section 128), counted by
he_el1p_design.py. Function lists only: no matrix is built, no row is made, nothing is integrated over k and no value of
E_L1 is formed."""
import os
import sys

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1p_design as D  # noqa: E402


def test_builders_give_the_sizes_earlier_sections_recorded_at_omega_4():
    """The draft's bases at omega 4 are the ones sections 99 to 117 and W3c3 built: same builders, same sizes."""
    got = {lad: D.sizes(lad, 4) for lad in ("r2x", "r2xa", "r2xq")}
    for (lad, kind, L), n in D.RECORDED_W4.items():
        assert got[lad][(kind, L)] == n, (lad, kind, L)


def test_set_variants_at_omega_4_are_the_strings_of_sections_115_and_w3c3():
    pe, de = D.set_variants(4)
    assert pe == "set:5,3/5@4+set:5,2@4+set:5/4,2@4"
    assert de == "set:5,3/5@4+set:5,2@4+set:5/4,2@4+set:5/2,2@4"      # W3c3's `build_de` variant


def test_sizes_grow_with_omega_and_ladder_and_the_cost_arithmetic():
    s4, s5 = D.sizes("r2xa", 4), D.sizes("r2xa", 5)
    assert all(s5[key] > s4[key] for key in s4)
    assert D.sizes("r2xq", 4)[("De 4 sets", "De")] > s4[("De 4 sets", "De")] > D.sizes("r2x", 4)[("De 4 sets", "De")]
    assert s5[("De 4 sets", "De")] == 2174 and s5[("Pe 3 sets", "Pe")] == 770 and s5[("cap1 c2 extra1", "S")] == 1099
    assert D.elements(1550) == 1_202_025                                  # section 127's 1.20 million elements
    lo, hi = D.worker_hours(1550)
    assert abs(lo - 1_202_025 * 0.0151 / 3600) < 1e-9 and abs(hi - 1_202_025 * 0.0261 / 3600) < 1e-9
    assert 5.0 < lo < hi < 8.8


def test_bounds_reproduce_section_115s_numbers():
    """gap x K_below x A with EFGHI's A = 37.6 gives section 115's 0.011 (³Pᵉ) and 0.012 (³Dᵉ); EFGHI+d's |A| <= 25
    (section 119) gives about two thirds of them."""
    b = D.bounds()
    assert round(b[("Pe 3 sets", "EFGHI")], 3) == 0.011 and round(b[("De 4 sets", "EFGHI")], 3) == 0.012
    assert abs(b[("De 4 sets", "EFGHI+d")] - 0.008) < 1e-12 and abs(b[("Pe 3 sets", "EFGHI+d")] - 0.0072) < 1e-12


def test_sizes_need_no_earlier_call_in_a_fresh_process():
    """The dense ladders are registered by sizes itself (its first version found r2xa only after a call on r2x)."""
    import subprocess
    code = ("import sys; sys.path.insert(0, sys.argv[1]); import he_el1p_design as D; "
            "print(D.sizes('r2xa', 4)[('De 4 sets', 'De')])")
    out = subprocess.run([sys.executable, "-c", code, HERE], capture_output=True, text=True, timeout=120)
    assert out.returncode == 0, out.stderr[-2000:]
    assert out.stdout.strip() == "1550"


def test_fit_cost_is_exact_on_synthetic_times_and_samples_share_their_start():
    """fit_cost splits t = a m + b m(m + 1)/2 exactly; the timing samples of one seed share their first functions, so
    the two sizes measure one set of functions plus more (hbcost; no matrix is built here)."""
    import random
    a, b = 0.142, 0.0234
    t = {m: a * m + b * D.elements(m) for m in (24, 48)}
    fa, fb = D.fit_cost(24, t[24], 48, t[48])
    assert abs(fa - a) < 1e-12 and abs(fb - b) < 1e-12
    import he_2p_pwf as pw
    import he_2p_ver_pe as vpe
    import he_2p_ver_pe_tail as vpt
    import he_2p_ver_pe_v as vpv
    vpe.install()
    basis = vpt.de_basis(4, D._sets(), 0, pw.LADDERS["r2xa"], vpv.parse(D.set_variants(4)[1])[1])
    random.seed(112)
    s24 = random.sample(basis, 24)
    random.seed(112)
    s48 = random.sample(basis, 48)
    assert all(x is y for x, y in zip(s24, s48[:24]))


def test_gap_reader_matches_the_stored_omega_4_gaps_and_reads_omega_5():
    """gaps: the omega 4 gaps formed from the stored c_L and this run's exact_c(4) equal the gaps runs 97 and 99 printed
    (8.9011e-8 and 1.7638e-10 for ³Pᵉ; about 1.0e-7 and 2.0e-10 for ³Dᵉ, section 115); omega 5's gaps are positive (a
    projection's norm cannot exceed c_L(Phi)) and the sets shrink them."""
    g = D.gap_values()
    assert g[(4, "Pe", "plain")][0] == 441 and abs(float(g[(4, "Pe", "plain")][1]) / 8.9011e-8 - 1) < 1e-4
    assert g[(4, "Pe", "sets")][0] == 546 and abs(float(g[(4, "Pe", "sets")][1]) / 1.7638e-10 - 1) < 1e-4
    assert 0.95e-7 < float(g[(4, "De", "plain")][1]) < 1.05e-7 and 1.9e-10 < float(g[(4, "De", "sets")][1]) < 2.1e-10
    sizes5 = {L: D.sizes("r2xa", 5) for L in ("x",)}["x"]
    assert g[(5, "Pe", "plain")][0] == sizes5[("plain extra0", "Pe")] and g[(5, "Pe", "sets")][0] == 770
    assert g[(5, "De", "plain")][0] == sizes5[("plain extra0", "De")] and g[(5, "De", "sets")][0] == 2174
    for L in ("Pe", "De"):
        assert 0 < g[(5, L, "sets")][1] < g[(5, L, "plain")][1]
