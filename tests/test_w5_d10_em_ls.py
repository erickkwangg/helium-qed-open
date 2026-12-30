"""Tests of W5 stage D10 part 5, step 5b part 2b (helium/w5/d10_r2_em_ls.py): the massive radiative photon's
longitudinal and scalar modes in E_M, from current conservation with the field-dressed Hamiltonian, set beside run
33's two targets (U in the six orderings at photon mass, L_M in the kept terms' soft region); and part 2b'
(helium/w5/d10_r2_em_overlap.py): where the dropped term's k2 << q end belongs. All fast (each script takes seconds)."""

import json
import pathlib
import subprocess
import sys

import mpmath
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
NAMES = ("ln_mu", "ln_K", "lnq")
LOC = {k: sp.Symbol(k) for k in NAMES}


def load(name):
    return json.loads((W5 / name).read_text())


def expr(s):
    return sp.sympify(s, locals=LOC)


def test_committed_checks_pass_and_values():
    r = load("d10_r2_em_ls.json")
    assert r["all_checks_pass"] and all(r["checks"].values()) and len(r["checks"]) == 29
    assert all(r["field_dressed"].values())
    assert sp.Rational(r["LS_over_T_log_coefficient"]) == sp.Rational(1, 6)
    assert sp.Rational(r["LS_dropped"]) == -sp.Rational(2, 9)
    b1, b2 = r["bookkeeping_1"], r["bookkeeping_2"]
    assert expr(b1["E_M_minus_U"]) == 0 and sp.Rational(b1["control_transverse_only"]) == sp.Rational(2, 9)
    assert sp.Rational(b2["LS_six_soft"]) == 0
    assert sp.Rational(b2["LS_kept_soft"]) == sp.Rational(b2["L_M"]) == sp.Rational(2, 9)
    assert sp.expand(expr(b2["T_M_plus_LS"]) - expr(b2["required_4S"])) == 0
    # the inputs are the committed files of steps 5a and 5b parts 2a and 2a'
    assert b1["U"] == load("d10_r2_em_cutoff.json")["U"] == load("d10_r2_chi_blocks.json")["piq_U_required"]
    assert b1["E_M_six_transverse"] == load("d10_r2_em_dropped.json")["E_M_six_orderings_transverse"]
    assert b2["L_M"] == load("d10_r2_em_soft_transverse.json")["L_M_longitudinal_and_scalar_required"]


def test_second_route_from_committed_values_only():
    """Without the script's code: part 2a' left U - E_M(six) = -2/9; the dropped term is -T_M, whose ln(2K/mu)
    coefficient is -4/3; one sixth of it is -2/9, which closes U. In the other bookkeeping, the kept terms' soft region
    T_M plus +2/9 is 4 S with step 1's S. Control: a ratio of 1/3 (the longitudinal mode given the transverse average)
    would not close U."""
    dr = load("d10_r2_em_dropped.json")
    tr = load("d10_r2_em_soft_transverse.json")
    S = expr(load("d10_r2_hydrogen.json")["soft_S"])
    T_M = expr(tr["T_M_transverse"])
    a_drop = sp.expand(-T_M).coeff(LOC["ln_K"])
    assert a_drop == -sp.Rational(4, 3)
    gap = sp.Rational(dr["U_minus_E_M_six"])
    assert gap - a_drop / 6 == 0
    assert gap - a_drop / 3 != 0
    assert sp.expand(T_M - a_drop / 6 - 4 * S) == 0


def test_one_sixth_rule_and_regions_by_quadrature():
    """The 1/6 rule by direct quadrature at mu = 1: the K-slope of int_0^K k^2/(3 omega^3) dk at large K is 1/3, and
    int_0^oo mu^2 k^2/(6 omega^5) dk = 1/18. The regions of the six orderings numerically: omega^3 (kept + dropped
    + 1/(k1^2 omega^2)) -> 0 at omega >> k1, and omega^3 kept -> 0 at omega << k1, while omega^3 dropped = -1/k1."""
    with mpmath.workdps(30):
        om = lambda k: mpmath.sqrt(k * k + 1)  # noqa: E731
        T = lambda K: mpmath.quad(lambda k: k * k / (3 * om(k) ** 3), [0, 1, 10, K])  # noqa: E731
        K1, K2 = mpmath.mpf(10) ** 6, mpmath.mpf(10) ** 7
        slope = (T(K2) - T(K1)) / mpmath.log(K2 / K1)
        assert abs(slope - mpmath.mpf(1) / 3) < mpmath.mpf(10) ** -10
        assert abs(T(K2) - (mpmath.log(2 * K2) - 1) / 3) < mpmath.mpf(10) ** -10
        LS = mpmath.quad(lambda k: k * k / (6 * om(k) ** 5), [0, 1, 10, mpmath.inf])
        assert abs(LS - mpmath.mpf(1) / 18) < mpmath.mpf(10) ** -25
        assert abs(LS / slope - mpmath.mpf(1) / 6) < mpmath.mpf(10) ** -10
        k1 = mpmath.mpf("0.7")
        kept = lambda w: -2 / (k1**2 * (k1 + w)) / (2 * w)  # noqa: E731
        drop = lambda w: -2 / (k1 * w**2) / (2 * w)  # noqa: E731
        w = mpmath.mpf(10) ** 8
        assert abs(w**3 * (kept(w) + drop(w) + 1 / (k1**2 * w**2))) < mpmath.mpf(10) ** -7
        w = mpmath.mpf(10) ** -8
        assert abs(w**3 * kept(w)) < mpmath.mpf(10) ** -7
        assert abs(w**3 * drop(w) + 1 / k1) < mpmath.mpf(10) ** -25


def test_rerun_reproduces_committed_files(tmp_path):
    subprocess.run([sys.executable, str(W5 / "d10_r2_em_ls.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True)
    for f in ("d10_r2_em_ls.json", "d10_r2_em_ls_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f


def test_part_2b_prime_overlap_with_E_L2C_committed_and_rerun(tmp_path):
    """Step 5b part 2b' (d10_r2_em_overlap.py): D4's E_L2^C (H_L2's current correction from the orbit-orbit term)
    has c0 = -4 in the pi q block, which H_L2's other part (+4, moved there by identity 2ph) cancels; D5's dropped term
    at photon mass with its LS partner is exactly -4 S, E_L2^C's soft region. Also by a second route from d4_l2c.json
    and step 1's S directly. The rerun reproduces both files."""
    r = load("d10_r2_em_overlap.json")
    assert r["all_checks_pass"] and all(r["checks"].values()) and len(r["checks"]) == 13
    l2c = load("d4_l2c.json")
    c0_C = 6 * sp.Rational(l2c["E_L2_C"]["lnLambda_eps"])
    assert c0_C == -4 and sp.Rational(l2c["H_L2"]["pi alpha^3 q"]["lnLambda_eps"]) == 0
    S = expr(load("d10_r2_hydrogen.json")["soft_S"])
    ls = load("d10_r2_em_ls.json")
    total = expr(ls["dropped_term_at_photon_mass"]) + sp.Rational(ls["LS_dropped"])
    assert sp.expand(total - c0_C * S) == 0
    assert sp.expand(expr(r["kept_soft"]) + c0_C * S) == 0
    subprocess.run([sys.executable, str(W5 / "d10_r2_em_overlap.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True)
    for f in ("d10_r2_em_overlap.json", "d10_r2_em_overlap_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f
