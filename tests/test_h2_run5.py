"""Tests for task H2, run 5: our own J-dependent log terms (arXiv:1001.5116v2 eq. E7log) for 1s2p 3P_J.

Exact leading-order contact terms, the leading-order check against the paper's exact Z -> infinity values, the two
Dalgarno-Lewis functions, S_D,0 = 0 and small-basis first-order values, the triplet spin algebra and J factors, the
two-body quadrature at low node count, and the committed outputs (about 1 minute in total).
"""

import importlib.util
import pathlib
import re
import subprocess
import sys

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
H2 = ROOT / "helium" / "derivation" / "c1-coefficient"
sys.path.insert(0, str(H2))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, H2 / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ft = _load("fs_log_terms")
d1 = _load("fs_log_d1")
t3 = _load("fs_log_t3")

PI = sp.pi
EXPECTED = {  # exact leading-order values (run 5): A0, B0, C0 per J
    0: (1 / (32 * PI), -sp.Rational(37, 972) / PI, 1 / (81 * PI)),
    1: (1 / (64 * PI), sp.Rational(25, 972) / PI, 1 / (162 * PI)),
    2: (-1 / (64 * PI), 1 / (4860 * PI), -1 / (162 * PI)),
}


@pytest.mark.parametrize("J", [0, 1, 2])
def test_leading_order_contact_terms_exact(J):
    a, b, c = ft.term_A(J, J), ft.term_B(J, J), ft.term_C(J, J)
    ea, eb, ec = EXPECTED[J]
    assert sp.simplify(a - ea) == 0 and sp.simplify(b - eb) == 0 and sp.simplify(c - ec) == 0
    # structure: A0 = -(Q51_0/(4 pi)) <L.S>_J with Q51_0 = 1/16 (run 3); C0 = -<L.S>_J/(162 pi)
    assert ft.q51_lo(J, J) == sp.Rational(1, 16)
    assert sp.simplify(a + sp.Rational(1, 16) / (4 * PI) * ft.LS[J]) == 0
    assert sp.simplify(c + ft.LS[J] / (162 * PI)) == 0
    assert ft.norm(J, J) == 1


def test_other_mj_agree():
    for MJ in (-1, 0):
        assert sp.simplify(ft.term_B(1, MJ) - EXPECTED[1][1]) == 0
        assert sp.simplify(ft.term_C(1, MJ) - EXPECTED[1][2]) == 0


def test_b0_tensor_part_has_spin_spin_pattern():
    """B0 minus its J-centroid is proportional to <sum T^ij {S^i,S^j}/2>_J = 5/3, -5/6, 1/6."""
    b = {J: EXPECTED[J][1] for J in EXPECTED}
    cen = sum((2 * J + 1) * b[J] for J in b) / 9
    assert sp.simplify(cen - sp.Rational(13, 2916) / PI) == 0
    fac = {0: sp.Rational(5, 3), 1: sp.Rational(-5, 6), 2: sp.Rational(1, 6)}
    ratios = {J: sp.simplify((b[J] - cen) / fac[J]) for J in b}
    assert ratios[0] == ratios[1] == ratios[2]


def test_leading_intervals_match_exact_table_values():
    lead = {J: sp.Rational(2, 3) * EXPECTED[J][0] for J in EXPECTED}
    v01, v02 = lead[0] - lead[1], lead[0] - lead[2]
    assert sp.simplify(v01 - 1 / (96 * PI)) == 0 and sp.simplify(v02 - 1 / (32 * PI)) == 0
    assert abs(float(v01) - ft.LOG_INF_EXACT["01"]) < 5e-7
    assert abs(float(v02) - ft.LOG_INF_EXACT["02"]) < 5e-7
    # control: an implied sum over both electrons would double them and miss the printed values
    assert abs(2 * float(v01) - ft.LOG_INF_EXACT["01"]) > 1e-3


def test_dl_functions():
    wso, mso = d1.w_so()
    assert mso == sp.Rational(1, 96)
    v = d1.dl.ORB["2p"][0]
    assert sp.simplify(d1.dl.braket(v, wso)) == 0
    wd, md = d1.w_delta()
    assert sp.simplify(md - 1 / PI) == 0
    assert sp.simplify(wd[(-1, 0, sp.Integer(1))] + 1 / (2 * PI)) == 0
    assert sp.simplify(d1.dl.braket(d1.dl.ORB["1s"][0], wd)) == 0


def test_sd0_vanishes_and_small_basis_kappa1():
    mp.mp.dps = 30
    cp = d1.closed_parts()
    assert abs(cp["S0"]) < mp.mpf(10) ** -25 and abs(cp["orthA"]) < mp.mpf(10) ** -25
    assert abs(cp["E1"] - mp.mpf(1481) / 6561) < mp.mpf(10) ** -25
    assert abs(cp["B0"] - 1 / mp.pi) < mp.mpf(10) ** -25 and abs(cp["A0"] - mp.mpf(1) / 96) < mp.mpf(10) ** -25
    p = d1.psi1_parts(cp, 4, 4, 2)
    k1 = p["T1"] + p["T2"] + cp["T4a"] + p["T4b"] + p["T4c"]
    assert abs(k1 - mp.mpf("0.00421511546406")) < 1e-12
    assert abs(cp["T4a"] - mp.mpf("0.00179931825565268")) < 1e-15


def test_t3_spin_algebra_and_low_node_quadrature():
    worst, fac = t3.spin_checks_and_jfactors()
    assert worst < 1e-12
    for J, (ls, ts) in fac.items():
        assert abs(ls - float(ft.LS[J])) < 1e-12
    assert [round(fac[J][1], 12) for J in (0, 1, 2)] == [round(5 / 3, 12), round(-5 / 6, 12), round(1 / 6, 12)]
    F, trTT = t3.build_integrands()
    assert trTT == 5
    nrm = t3.integrate(F["norm"], 12, t3.EDGES)
    assert abs(nrm - 3 * 64 * float(mp.pi) ** 2) < 1e-8
    k = t3.integrate(F["soo"], 12, t3.EDGES) / nrm / 2
    tau = t3.integrate(F["ss"], 12, t3.EDGES) / nrm * 3 / 5
    txt = (H2 / "fs_log_t3_output.txt").read_text()
    m = re.search(r"RESULT kappa_SOO (\S+) (\S+) tau (\S+) (\S+)", txt)
    assert abs(k - float(m.group(1))) < 2e-6 and abs(tau - float(m.group(3))) < 1e-6


def test_committed_result_output_reproduces_and_agrees():
    out = subprocess.run([sys.executable, str(H2 / "fs_log_result.py")], capture_output=True, text=True, check=True).stdout
    assert out == (H2 / "fs_log_result_output.txt").read_text()
    for J in (0, 2):
        m = re.search(rf"P_{J}: c1\^\(7,1\) = .*?= (-?[0-9.]+) \(u = ([0-9.e+-]+)\); Table 2 (-?[0-9.]+)\((\d+)\)", out)
        val, u, pub, pu = float(m.group(1)), float(m.group(2)), float(m.group(3)), int(m.group(4)) * 1e-5
        assert abs(val - pub) <= u + pu


def test_committed_terms_output_is_current():
    txt = (H2 / "fs_log_terms_output.txt").read_text()
    for J, (a, b, c) in EXPECTED.items():
        line = re.search(rf"J = {J} \(M_J = .*? agree\): (.*)", txt).group(1)
        assert f"A0 = {a};" in line and f"B0 = {b};" in line and f"C0 = {c}" in line


def test_e70_power_counting_and_committed_output():
    """YPP23 eq:4: 17 Z^6, 21 Z^5 and 5 Z^4 monomials; the output (after the mechanical-reading line) reproduces."""
    e70 = _load("e70_parts")
    tb = e70.terms_by_power(sp.expand(e70.E70.subs(e70.Esec, e70.ESEC)))
    assert {p: len(v) for p, v in tb.items()} == {6: 17, 5: 21, 4: 5}
    six = {str(m) for m, _ in tb[6]}
    assert "Q1*Z**3*betaL" in six and "S_FS" in six and "S_HR" in six
    out = subprocess.run([sys.executable, str(H2 / "e70_parts.py")], capture_output=True, text=True, check=True).stdout
    committed = (H2 / "e70_parts_output.txt").read_text()
    assert "eq:4 0; E_sec 0" in committed
    assert out.split("\n", 2)[2] == committed.split("\n", 2)[2]


def test_e70_lo_exact_contact_terms():
    """Leading-order Q3 (run 1's values) and Qt52 = <4 pi delta^3(r1)(ln r2 + gamma)/r2>, exact closed form."""
    lo = _load("e70_lo_quadrature")
    ex = lo.exact_values()
    assert ex["S"]["Q3"] == sp.Rational(49, 108) and ex["P"]["Q3"] == sp.Rational(1, 2)
    want_s = 1 - sp.Rational(59, 108) * sp.log(2) + sp.Rational(8, 27) * sp.log(3)
    assert sp.simplify(ex["S"]["Qt52"] - want_s) == 0
    assert ex["P"]["Qt52"] == sp.Rational(11, 12)
    # independent route: direct numerical integration of the contact density with (ln r + gamma)/r (mpmath)
    r10 = lambda r: 2 * mp.e ** (-r)  # noqa: E731  (Z = 1 hydrogen radial functions)
    r20 = lambda r: (1 - r / 2) * mp.e ** (-r / 2) / mp.sqrt(2)  # noqa: E731
    r21 = lambda r: r * mp.e ** (-r / 2) / mp.sqrt(24)  # noqa: E731
    g = lambda r: (mp.log(r) + mp.euler) / r  # noqa: E731
    with mp.workdps(30):
        num_s = mp.quad(lambda r: r**2 * (r10(0) * r20(r) - r20(0) * r10(r)) ** 2 * g(r) / 2, [0, 1, 5, 20, mp.inf])
        num_p = mp.quad(lambda r: r**2 * r10(0) ** 2 * r21(r) ** 2 * g(r) / 2, [0, 1, 5, 20, mp.inf])
        assert abs(num_s - mp.mpf(str(sp.N(want_s, 35)))) < 1e-25 and abs(num_p - mp.mpf(11) / 12) < 1e-25
    coefs = lo.coefficients()
    assert coefs["Qt52"][1] == sp.Rational(44, 45) / PI and coefs["Q25"][1] == sp.Rational(7, 48) / PI


def test_e70_lo_quadrature_low_order_matches_committed():
    """H3's quadrature at order 8 on the 2^3S leading-order state: exact checks and the committed order-12 values."""
    lo = _load("e70_lo_quadrature")
    res = lo.expectation_values(lo.LeadingState("S"), n=8, q6t=1 / 162)
    assert abs(res["Q7"] - 137 / 729) < 1e-10 and abs(res["Q53"] - 0.625) < 1e-9
    txt = (H2 / "e70_lo_quadrature_output.txt").read_text()
    for key, name in (("Q9", "Q9"), ("Q59", "Q59"), ("Q61", "Q61"), ("Q25", "Q25"), ("Q55", "Qt55"), ("Q60", "Qt60")):
        committed = float(re.search(rf"2\^3S {name}\s+=\s+(\S+)", txt).group(1))
        assert abs(res[key] - committed) < 1e-9, (key, res[key], committed)


def test_cold_review_comparison_output():
    """The run 5 cold review: A, B, C identical; kappa_1 within our stated uncertainty (computed by the script)."""
    out = subprocess.run([sys.executable, str(H2 / "cold_review_run5" / "compare_with_lead.py")],
                         capture_output=True, text=True, check=True).stdout
    assert out.count("identical (exact): [True, True, True]") == 3
    assert out == (H2 / "cold_review_run5" / "compare_with_lead_output.txt").read_text()
    m = re.search(r"lead - review = (\S+) = (\S+) u", out)
    assert abs(float(m.group(2))) < 1
