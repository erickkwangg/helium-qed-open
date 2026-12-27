"""W3c run 106: section 43's route for 2³P, the gap g(Phi) between a trial state's own D1 and appendix A's printed D1,
by differences of P_L1's rows between Phi(2), Phi(3) and Phi(4) on one response basis (helium/checks/w3c/he_2p_d1_gap.py,
NOTES.md section 122). Blind; estimates on finite bases; no value of E_L1, no QED number."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_2p_d1_gap as g  # noqa: E402


@pytest.fixture(scope="module")
def rec():
    return g.load("4 r4")


def test_phi4_reproduces_the_stored_records(rec):
    """Phi(4) on chan_for(4, r4) with delta psi on fb(4) is the stored configuration of he_2p_pwf_rows/r4_w4.json and
    he_2p_verk_rows/r4_w4.json: its rows (T_B, T_A, T_Q, P_ver,N at 1e3, 1e4, 1e5), limits, A1 parts and c_N agree."""
    with mp.workdps(40):
        chk = g.check_stored(rec)
    assert set(chk) >= {"T_B", "T_A", "T_Q", "P_ver,N", "limit B", "limit Q", "A1 B", "A1 Q", "c_N"}
    for k in ("T_B", "T_A", "T_Q", "limit B", "limit A", "limit Q", "A1 B", "A1 A", "A1 Q"):
        assert chk[k] < mp.mpf("1e-15"), (k, chk[k])
    # P_ver,N and c_N: a constant absolute difference of about 1.2e-17 against the stored record (the same in the omega 2
    # smoke test against none_w2), from the stored records' code path; 1.2e-5 in W even at k = 1e6, and none in a difference
    assert chk["P_ver,N abs"] < mp.mpf("2e-17") and chk["c_N abs"] < mp.mpf("2e-17")


def test_d1pr_on_phi4_is_section_92s(rec):
    """On Phi(4) this file's fb is section 92's response basis at omega 4, so T2 and D1,pr (b) equal he_2p_t2_rows.json's."""
    t2rows = json.load(open(os.path.join(HERE, "he_2p_t2_rows.json")))["4"]
    ph = rec["phis"]["4"]
    with mp.workdps(40):
        for f in ("A", "B"):
            assert abs(mp.mpf(ph["T2"][f]) - mp.mpf(t2rows[f"T2_{f}"])) < mp.mpf("1e-15")
            assert abs(mp.mpf(ph["D1pr"][f]) - mp.mpf(t2rows[f"D1_b_{f}"])) < mp.mpf("1e-15")


def test_constants_forms(rec):
    """B1 = sqrt 2 Z^2 pi d and C1 = Z^3 pi d with d = dsum/(4 pi): B1/C1 = sqrt 2/Z, C1 = Z^3 dsum/4, and Phi(a)'s
    4 pi <delta3(r1) + delta3(r2)> equals section 52's table (he_2p_b2_output.txt) at omega 2, 3 and 4."""
    table = {"2": "31.667665596", "3": "31.626724537", "4": "31.641675039"}
    with mp.workdps(40):
        for a, v in table.items():
            ph = rec["phis"][a]
            assert abs(mp.mpf(ph["dsum"]) - mp.mpf(v)) < mp.mpf("1e-9")
            _, b1, c1 = g.constants(ph, int(a))
            assert abs(b1 / c1 - mp.sqrt(2) / 2) < mp.mpf("1e-30")
            assert abs(c1 - 8 * mp.mpf(ph["dsum"]) / 4) < mp.mpf("1e-30")


def test_fit_recovers_section_43s_form():
    """The fit returns D, a, E and F of an exact D + a k + (E + F ln k)/sqrt k on every window."""
    with mp.workdps(40):
        coef = (mp.mpf("0.731"), mp.mpf("-2.5e-6"), mp.mpf("3.2"), mp.mpf("-0.41"))
        pts = [(mp.mpf(k), coef[0] + coef[1] * mp.mpf(k) + (coef[2] + coef[3] * mp.log(k)) / mp.sqrt(k)) for k in g.KS]
        for win in g.WINDOWS:
            x, rms = g.fit(pts, "D+a+EF", win)
            assert all(abs(x[i] - coef[i]) < mp.mpf("1e-25") * (1 + abs(coef[i])) * 1e6 for i in range(4))
            assert rms < mp.mpf("1e-25")


@pytest.fixture(scope="module")
def summ(rec):
    with mp.workdps(40):
        return g.summary(rec)


def test_form_b_gap_follows_rho(summ):
    """Form (B), C1 by the cusp model: both differences give kappa = dg/(rho_a - rho_4) of 1 083 to 1 865 (Phi(2)) and
    1 098 to 1 294 (Phi(3)) on the stable fits below r4's reach, so g(Phi(7)) = kappa rho = -0.073 to -0.043."""
    r = summ[("B", "cusp")]
    assert r[2]["dg"][0] > 1.0 and r[2]["dg"][1] < 1.9 and r[3]["dg"][0] > -3.0 and r[3]["dg"][1] < -2.4
    lo, hi = max(r[2]["kappa"][0], r[3]["kappa"][0]), min(r[2]["kappa"][1], r[3]["kappa"][1])
    assert 1000 < lo < hi < 2000                      # the two kappas overlap
    for a in (2, 3):
        assert -0.08 < r[a]["g7"][0] and r[a]["g7"][1] < -0.04
        assert 0.015 < r[a]["g8"][0] and r[a]["g8"][1] < 0.035
    rp = summ[("B", "printed")]
    for a in (2, 3):
        assert 700 < rp[a]["kappa"][0] and rp[a]["kappa"][1] < 1500 and -0.06 < rp[a]["g7"][0]


def test_form_a_gap_is_smaller(summ):
    """Form (A): the differences are 0.04 to 1.13 in size (2 to 7 times form (B)'s), and kappa rho puts g(Phi(7)) within
    0.03 of zero under either C1."""
    for mode in ("cusp", "printed"):
        r = summ[("A", mode)]
        for a in (2, 3):
            assert abs(r[a]["dg"][0]) < 1.2 and abs(r[a]["dg"][1]) < 1.2
            assert abs(r[a]["g7"][0]) < 0.03 and abs(r[a]["g7"][1]) < 0.03
    assert summ[("A", "cusp")][3]["dg"][1] < -0.8                         # Phi(3): still a clear difference


def test_windows_reaching_1e5_fail_on_r4(rec):
    """Windows that reach 1e5 do not hold on r4 (its top kappa 2 560): rms 10 times the (300, 1e4) fit's or more, dg off."""
    with mp.workdps(40):
        d = g.differences(rec, 4, "B", "cusp", {"D+a+EF": g.FORMS["D+a+EF"]}, ((300, 1e4), (100, 1e5)))
    short, wide = d[2]["fits"][("D+a+EF", (300, 1e4))], d[2]["fits"][("D+a+EF", (100, 1e5))]
    assert wide[3] > 10 * short[3] and wide[1] - short[1] > 1


@pytest.fixture(scope="module")
def rec5():
    return g.load("5 r4")


def test_omega5_reproduces_the_stored_records(rec5):
    """After the first push: Phi(5) on chan_for(5, r4) with delta psi on fb(5) is he_2p_pwf_rows/r4_w5.json's
    configuration (rows at 100, 1e3, 1e4 shared), and its T2 and D1,pr (b) are section 92's omega 5 row."""
    with mp.workdps(40):
        chk = g.check_stored(rec5, 5)
        assert chk["shared k"] == ["100", "1000", "10000"]
        for k in ("T_B", "T_A", "T_Q", "limit B", "limit A", "limit Q", "A1 B", "A1 A", "A1 Q"):
            assert chk[k] < mp.mpf("1e-15"), (k, chk[k])
        t2rows = json.load(open(os.path.join(HERE, "he_2p_t2_rows.json")))["5"]
        ph = rec5["phis"]["5"]
        for f in ("A", "B"):
            assert ph["T2"][f] == t2rows[f"T2_{f}"] and ph["D1pr"][f] == t2rows[f"D1_b_{f}"]


def test_omega5_kappa_inside_omega4s(rec5, summ):
    """After the first push: on the omega 5 basis Phi(4) - Phi(5) gives form (B)'s kappa 1 166 to 1 363 (cusp model) and
    853 to 984 (printed C1), inside the omega 4 basis's ranges, with steadier fits (dg spread under 0.16)."""
    with mp.workdps(40):
        s5 = g.summary(rec5, 5)
    for mode, (lo, hi) in (("cusp", (1100, 1400)), ("printed", (800, 1000))):
        r = s5[("B", mode)][4]
        assert lo < r["kappa"][0] < r["kappa"][1] < hi
        assert r["dg"][1] - r["dg"][0] < 0.16
        w4 = summ[("B", mode)]
        assert min(w4[2]["kappa"][0], w4[3]["kappa"][0]) < r["kappa"][0] and r["kappa"][1] < max(w4[2]["kappa"][1], w4[3]["kappa"][1])
    ra = s5[("A", "cusp")][4]
    assert 0.35 < ra["dg"][0] < ra["dg"][1] < 0.5                     # form (A): about half of form (B)'s


def test_gap_difference_belongs_to_the_states(rec, rec5):
    """After the first push: dg(Phi(3)) - dg(Phi(4)) on the omega 5 basis (as dg(3 - 5) - dg(4 - 5)) equals the omega 4
    basis's dg(3 - 4) per fit form and window to 0.035 in both forms and both C1 models, their ranges to 0.007 (form (B),
    cusp: -2.91 to -2.47 on both)."""
    with mp.workdps(40):
        for form in ("B", "A"):
            for mode in ("cusp", "printed"):
                cr = g.cross(rec, rec5, (3, 4), form, mode)
                a, b = cr["4 r4"], cr["5 r4"]
                assert set(a) == set(b) and len(a) == 8
                assert max(abs(a[k] - b[k]) for k in a) < 0.04
        s5 = g.summary(rec5, 5)
    r = s5[("B", "cusp")]
    assert 1000 < r[3]["kappa"][0] < r[3]["kappa"][1] < 1300 and -0.055 < r[3]["g7"][0] and r[3]["g7"][1] < -0.04


@pytest.mark.slow
def test_smoke_build_omega2_none(tmp_path, monkeypatch):
    """The builder at omega 2 with no steep ladder on Phi(2) (about 1 minute): P_ver,N equals the stored
    he_2p_verk_rows/none_w2.json to a constant 1.2e-17, and T2 and D1,pr (b) equal he_2p_t2_rows.json's omega 2 record."""
    monkeypatch.setattr(g, "ROWS", str(tmp_path / "rows.json"))
    out = g.build(2, "none", 2, (2,), ks=("100", "10000"))
    st = {e["k"]: e for e in json.load(open(os.path.join(HERE, "he_2p_verk_rows", "none_w2.json")))["rows"]}
    t2rows = json.load(open(os.path.join(HERE, "he_2p_t2_rows.json")))["2"]
    ph = out["phis"]["2"]
    with mp.workdps(40):
        for e in ph["rows"]:
            assert abs(mp.mpf(e["P_ver,N"]) - mp.mpf(st[e["k"]]["P_ver,N"])) < mp.mpf("2e-17")
        for f in ("A", "B"):
            assert abs(mp.mpf(ph["T2"][f]) - mp.mpf(t2rows[f"T2_{f}"])) < mp.mpf("1e-15")
            assert abs(mp.mpf(ph["D1pr"][f]) - mp.mpf(t2rows[f"D1_b_{f}"])) < mp.mpf("1e-15")
