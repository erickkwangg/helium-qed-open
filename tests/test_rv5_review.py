"""Tests for RV5, the hostile review of the retardation lead (reviews/RV5/). Exploratory (D-013); estimates
unless a check is marked exact in the script it calls.

Fast checks only. The exact kernel derivation (15 s) and the full re-runs are in test_rv5_review_slow.py."""
import contextlib
import io
import json
import os
import sys

import mpmath as mp
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RV5 = os.path.join(ROOT, "reviews", "RV5")
sys.path.insert(0, RV5)

import rv5_double_counting as DC  # noqa: E402
import rv5_ions as IONS  # noqa: E402
import rv5_kernel as K  # noqa: E402
import rv5_killtests as KT  # noqa: E402
import rv5_overlap as OV  # noqa: E402
import rv5_spectrum as SP  # noqa: E402


def _quiet(fn, *a):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a)


def _load(name):
    return json.load(open(os.path.join(RV5, name)))


# ------------------------------------------------------------------------------------------- the kernel
def test_kernel_contour_rotation_is_exact():
    K.FAILS.clear()
    _quiet(K.part_a)
    assert K.FAILS == []


def test_kernel_closed_form_small_and_large_x():
    mp.mp.dps = 40
    x = mp.mpf("0.01")
    series = -2 * mp.pi * x / 3 + x**2 * (-mp.mpf(92) / 105 * (mp.log(2 * x) + mp.euler) + mp.mpf(17662) / 11025) + 2 * mp.pi * x**3 / 9
    assert abs(K.rho(x) - series) < 3e-8          # the next term of the series is of order x^4 ln x
    assert abs(K.g_closed(1) - mp.mpf("0.966771243170456")) < 1e-13
    x = mp.mpf(300)
    asym = mp.mpf(11) / (4 * x**4) - 3 * mp.pi / (2 * x**5) + mp.mpf(23) / (4 * x**6)
    assert abs(K.g_closed(x) / asym - 1) < 1e-4
    # the remainder falls steadily below its leading term
    r = [K.rho(mp.mpf(v)) / (-2 * mp.pi * mp.mpf(v) / 3) for v in ("0.1", "1", "10")]
    assert abs(r[0] - mp.mpf("0.87728429")) < 1e-7 and abs(r[1] - mp.mpf("0.55185291")) < 1e-7 and abs(r[2] - mp.mpf("0.17530209")) < 1e-7


def test_committed_kernel_run_has_no_failed_check():
    rec = _load("rv5_kernel.json")
    assert rec["fails"] == []
    assert abs(mp.mpf(rec["a_c"]) - (-848 * mp.sqrt(2) * mp.pi**1.5 / 231)) < 1e-7


# ------------------------------------------------------------------------------------------- double counting
def test_double_counting_identities():
    DC.FAILS.clear()
    _quiet(DC.part_a)
    _quiet(DC.part_b)
    _quiet(DC.part_c)
    _quiet(DC.part_d)
    assert DC.FAILS == []
    pub = DC.OUT["published_EL_test"]
    assert abs(float(pub["2^3S"]["EL_excess_over_contact_scaled_He+"]) - 9.8534) < 1e-3      # published numbers only
    assert abs(float(pub["2^3P"]["EL_excess_over_contact_scaled_He+"]) - 8.4126) < 1e-3
    rows = DC.OUT["alpha7_numbers"]
    assert abs(float(rows["2^3S"]["sum"]) - 0.0824271) < 2e-6
    assert abs(float(rows["2^3P"]["sum"]) - 0.021656) < 2e-6


# ------------------------------------------------------------------------------------------- spectrum and averages
def test_grid_point_and_interpolation():
    mp.mp.dps = 30
    Rem, rec, a_half = SP.load_grid()
    s = mp.mpf("0.0823")
    assert abs(Rem(s) / SP.rem(s) - 1) < 1e-8
    assert abs(a_half - mp.mpf(4) / (3 * mp.pi) * (-848 * mp.sqrt(2) * mp.pi**1.5 / 231)) < 1e-20
    for k, (val, diff) in rec["sum_rules"].items():
        assert abs(mp.mpf(diff)) < 1e-8, k


def test_remainders_reproduce_n1():
    st = _load("rv5_spectrum.json")["states"]
    assert abs(float(st["2^3S_omega10"]["remainder_beyond_alpha7"]) - (-3.6465)) < 5e-5      # N1, P-055
    assert abs(float(st["2^3P_omega10"]["remainder_beyond_alpha7"]) - (-3.4026)) < 5e-5
    # basis convergence: Omega = 8 against 10
    for name in ("2^3S", "2^3P"):
        a, b = (float(st[f"{name}_omega{om}"]["remainder_beyond_alpha7"]) for om in (8, 10))
        assert abs(a - b) < 1e-5
    # the correlated weights reproduce PYP21 Table 4 (arXiv:2103.01037v2) at Omega = 10
    for key, table in (("2^3S_omega10", (16.592071, 4.648724, 8.125982)), ("2^3P_omega10", (15.819309, 4.349766, 7.514290))):
        for q, t in zip(("Q1", "Q3", "Q52"), table):
            assert abs(float(st[key][q]) - t) < 6e-6


def test_hydrogenic_model_reproduces_n1_values():
    mp.mp.dps = 25
    Rem, _, _ = SP.load_grid()
    al = SP.ALPHA
    lnk0 = mp.mpf("2.984128555765498")
    U7 = lambda s: mp.mpf(88) / 45 * (mp.log(s) + mp.euler - mp.mpf(193) / 165 + lnk0)      # noqa: E731
    pref = 2 / (2 * mp.pi)
    rem3d = pref * KT.contact_average(2, 3, 2, 0, lambda r: Rem(4 * al * r) / r)
    a73d = pref * KT.contact_average(2, 3, 2, 0, lambda r: U7(4 * al * r) / r)
    rem2p = pref * KT.contact_average(2, 2, 1, 0, lambda r: Rem(4 * al * r) / r)
    assert abs(rem3d - mp.mpf("-1.93865")) < 2e-5 and abs(a73d - mp.mpf("1.07262")) < 2e-5      # N1, P-056(b)
    assert abs(rem2p - mp.mpf("-3.24814")) < 2e-5                                               # N2b output, part 1(b)
    assert abs(KT.contact_average(2, 3, 2, 0, lambda r: 1 / r) - mp.mpf(16) / 9) < 1e-10        # 4 Z^3 <1/r>/2 ... = 16/9


# ------------------------------------------------------------------------------------------- ions
def test_ion_function_and_fit():
    mp.mp.dps = 25
    Rem, _, _ = SP.load_grid()
    assert abs(IONS.dG(10, Rem) - mp.mpf("-0.274590")) < 2e-6        # N2b part 2
    assert abs(IONS.dG(40, Rem) - mp.mpf("-0.415788")) < 2e-6
    assert abs(IONS.dG(40, Rem, state="P") - mp.mpf("-0.427859")) < 2e-6
    rows = IONS.read_group_n()
    Zs = np.array([r[0] for r in rows], float)
    y = np.array([r[1] for r in rows])
    u = np.array([r[2] for r in rows])
    d = np.array([float(IONS.dG(int(Z), Rem)) for Z in Zs])
    c, e, chi = IONS.wls(np.column_stack([np.ones_like(d), d]), y, u)
    assert abs(c[1] - 1) < 2.5 * e[1] and e[1] < 0.02          # the free strength is 1 within its error
    assert abs(c[0] - 0.5424) < 0.01                           # and the constant is N2's T_N
    c2, e2, _ = IONS.wls(np.vander(Zs * float(SP.ALPHA), 3, increasing=True), y, u)
    assert abs(c2[0] - 0.307) < 0.002                          # a polynomial fits too, with a different constant


def test_model_alpha7_constant_against_tn():
    mp.mp.dps = 30
    br = [0, 1, 4, 10, 30, mp.inf]
    W0 = mp.quad(lambda x: x * IONS.u_s(x)**2, br)
    W1 = mp.quad(lambda x: x * IONS.u_s(x)**2 * mp.log(x), br)
    assert abs(W0 - mp.mpf(49) / 108) < 1e-20
    const = mp.mpf(88) / (90 * mp.pi) * (W0 * (mp.euler - mp.mpf(193) / 165 + mp.mpf("2.984128555765498")) + W1)
    assert abs(const - mp.mpf("0.55090865")) < 1e-7
    assert abs(const - mp.mpf("0.5424")) < 0.01                # N2's T_N (P-047) to 1.6%
    rec = _load("rv5_ions.json")
    assert abs(float(rec["model_alpha7_constant_2^3S"]["constant"]) - float(const)) < 1e-9
    imp = {r["degree"]: r for r in rec["implied_TN_2^3S"]}
    assert abs(imp[2]["implied_TN"] - 0.5424) < 2 * imp[2]["err"] and abs(imp[3]["implied_TN"] - 0.5424) < imp[3]["err"]


# ------------------------------------------------------------------------------------------- kill tests
def test_killtest_table_arithmetic():
    rec = _load("rv5_killtests.json")
    rows = {r["quantity"]: r for r in rec["table"]}
    for r in rec["table"]:
        assert abs(r["with_lead"] - (r["today"] + r["change"])) < 1e-12
        assert abs(r["sigma_today"] - abs(r["today"]) / r["unc_today"]) < 1e-12
        assert r["unc_with_lead"] >= r["unc_today"]
    a7m = rec["alpha7m_MHz"]
    assert abs(a7m - 0.136154) < 2e-6            # alpha^5 x 2 R_inf c
    assert abs(rows["E_I(2^3S_1), C25"]["change"] - 3.63 * a7m) < 1e-12
    assert rows["E_I(2^3S_1), C25"]["sigma_with_lead"] < 1 and rows["E_I(2^3P centroid), C25 - H24"]["sigma_with_lead"] < 1
    assert rows["nu(2^3S - 2^3P centroid), H24"]["sigma_with_lead"] < 1
    # the one conflict, and its removal by RV4's correction
    assert 4.0 < rows["nu(2^3P_0 - 3^3D_1), LU16 as published"]["sigma_with_lead"] < 4.2
    assert rows["  same, LU16 lowered by 0.177(29) (P-069, RV4)"]["sigma_with_lead"] < 1
    assert 4.5 < rec["3D_mean"]["sigma_with_lead"] < 4.7
    # the strict alpha^7 term and the lead move the 3D level in opposite directions
    assert rec["3D_three_ways"]["alpha7_term_MHz"] > 0.14 and rec["3D_three_ways"]["lead_MHz"] < -0.11
    # the fine structure and the isotope shift are not touched
    assert abs(rec["fine_structure_Hz_per_LS"]) < 5
    assert rec["isotope_factor"] < 2e-4


# ------------------------------------------------------------------------------------------- where the remainder comes from
def test_overlap_float_function_and_shares():
    mp.mp.dps = 30
    for v in ("0.0005", "0.02", "0.7", "40", "20000"):
        assert abs(OV.rho_f(np.array([float(v)]))[0] / float(SP.rho(mp.mpf(v))) - 1) < 2e-4
    w, c = OV.spectrum_nodes()
    assert abs(c.sum() - 1) < 1e-8 and abs((c * w * w).sum() - 4 / 3) < 1e-7
    rec = _load("rv5_overlap.json")
    for name, ref in (("2^3S", -3.64649), ("2^3P", -3.40255)):
        r = rec[name]
        assert abs(r["total"] - ref) < 2e-5
        for key in ("core excitation energy w", "distance r_2", "x = w r_2 / c"):
            assert abs(sum(b["remainder"] for b in r[key]) - r["total"]) < 1e-9
        xb = {b["lo"]: b for b in r["x = w r_2 / c"]}
        high = (xb[3]["remainder"] + xb[10]["remainder"]) / r["total"]
        assert 0.74 < high < 0.76                                    # three quarters from x > 3
        assert abs(xb[3]["remainder"] + xb[3]["alpha7"]) < 0.07 and abs(xb[10]["remainder"] + xb[10]["alpha7"]) < 0.02
        assert 170 < r["median_w"] < 176                             # N6: half is reached at 172 Z^2 hartree
        assert abs(sum(b["EL_cross"] for b in r["EL_cross_by_w"]) - {"2^3S": 10.6409, "2^3P": 9.9566}[name]) < 2e-4
