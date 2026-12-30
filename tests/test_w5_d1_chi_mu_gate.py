"""Tests of W5 stage D1 part 2, step 3c (d1_chi_mu_gate.py, NOTES 49) and its comparison (compare_d1_chi_mu.py).

Fast (about 6 s in all): the committed values as produced; a second route to the word expansion with explicit
rational matrices (no code shared with the script); the 1/mu coefficients by quadrature at a second photon mass;
reruns of both scripts in a temporary directory that reproduce the committed files.
"""

import json
import pathlib
import shutil
import subprocess
import sys

import mpmath as mp
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"


def _load(name):
    return json.loads((W5 / name).read_text())


def test_committed_values_as_produced():
    g = _load("d1_chi_mu_gate.json")
    assert g["all_checks_pass"] is True
    assert all(g["checks"].values()) and len(g["checks"]) == 9
    assert g["gate_open"] is True
    hb = _load("d1_chi_mu_hard.json")
    assert g["chi_R2_read"] == hb["chi_R2_mu0_through_eps0"] == "-2*ln_mu/3 - 1/6"
    r = g["results"]["X2_mu^-1"]
    assert sp.simplify(sp.sympify(r["transverse_times_mu"]) + sp.pi / 6) == 0
    assert sp.simplify(sp.sympify(r["LS_times_mu"]) + sp.pi / 48) == 0
    assert sp.simplify(sp.sympify(r["sum_times_mu"]) - sp.sympify(hb["negative_power_parts_symmetrized_lam2"]
                                                                 ["(-1, 1, 1)"]["q1q2_coefficient"])) == 0
    assert r["words_T"] == ["XX"] and r["words_LS"] == ["PXXP"]
    a = g["results"]["X2_mu0_word_A"]
    assert a["gap_beyond_3S"] == "-1/3" and a["LS"] == "1/6"
    c = _load("compare_d1_chi_mu.json")
    assert c["all_rows_pass"] is True and len(c["rows"]) == 5


def test_word_expansion_with_explicit_matrices():
    """<v|(x X + s P + w + k2)^-1|v> with X v = 0: its s^2 x^2 Taylor coefficient is <v|P X X P|v>/w^5 (the one word
    that survives), its s^2 x coefficient is -<v|P X P|v>/w^4, and its s^2 x^2 k2 coefficient is -5 <v|P X X P|v>/w^6
    (the five placements of the number K2). Exact rational arithmetic at w = 7/2; one series in a scaling variable t
    (s, x, k2 -> t s, t x, t k2), whose t^n coefficient is a polynomial in s, x, k2."""
    s, x, k2, t = sp.symbols("s x k2 t")
    w = sp.Rational(7, 2)
    X = sp.Matrix([[0, 0, 0], [0, 2, 1], [0, 1, sp.Rational(5, 3)]])
    P = sp.Matrix([[1, 3, -2], [3, sp.Rational(1, 2), 4], [-2, 4, -1]])
    v = sp.Matrix([1, 0, 0])
    assert X * v == sp.zeros(3, 1)

    def taylor(vec, with_p):
        M = t * x * X + (t * s * P if with_p else sp.zeros(3, 3)) + (w + t * k2) * sp.eye(3)
        num = (vec.T * M.adjugate() * vec)[0]
        R = sp.cancel(num / M.det())
        return sp.expand(sp.series(R, t, 0, 6).removeO())

    ser = taylor(v, True)
    pxxp = (v.T * P * X * X * P * v)[0]
    pxp = (v.T * P * X * P * v)[0]
    poly = sp.Poly(ser, s, x, k2, t)
    assert poly.coeff_monomial(s**2 * x**2 * t**4) == pxxp / w**5
    assert poly.coeff_monomial(s**2 * x * t**3) == -pxp / w**4
    assert poly.coeff_monomial(s**2 * x**2 * k2 * t**5) == -5 * pxxp / w**6
    # the transverse side: <u|(x X + w + k2)^-1|u> for a vector u with X u != 0 (the p-side state)
    u = sp.Matrix([0, 1, 1])
    polyt = sp.Poly(taylor(u, False), x, k2, t)
    uxxu = (u.T * X * X * u)[0]
    assert polyt.coeff_monomial(x**2 * t**2) == uxxu / w**3
    assert polyt.coeff_monomial(x**2 * k2 * t**3) == -3 * uxxu / w**4


def test_one_over_mu_coefficients_by_quadrature():
    """E_T and E_LS at order X^2 by direct quadrature at mu = 0.37 (alpha/pi, per unit <p X^2 p>):
    -(2/3) Int k^2/omega^4 and -(1/3) mu^2 Int k^2/omega^6, summed, times mu: -3 pi/16."""
    mp.mp.dps = 30
    m = mp.mpf("0.37")
    T = -mp.mpf(2) / 3 * mp.quad(lambda k: k**2 / (k**2 + m**2) ** 2, [0, 1, mp.inf])
    LS = -mp.mpf(1) / 3 * m**2 * mp.quad(lambda k: k**2 / (k**2 + m**2) ** 3, [0, 1, mp.inf])
    assert abs(T * m + mp.pi / 6) < mp.mpf(10) ** -25
    assert abs(LS * m + mp.pi / 48) < mp.mpf(10) ** -25
    assert abs((T + LS) * m + 3 * mp.pi / 16) < mp.mpf(10) ** -25
    # control: the transverse modes alone miss step 3b's coefficient
    assert abs(T * m + 3 * mp.pi / 16) > mp.mpf("0.01")


def _rerun(tmp_path, script, inputs):
    d = tmp_path / "w5"
    d.mkdir()
    shutil.copy(W5 / script, d / script)
    for name in inputs:
        shutil.copy(W5 / name, d / name)
    subprocess.run([sys.executable, "-I", str(d / script)], check=True, cwd=tmp_path, capture_output=True)
    return d


def test_gate_rerun_reproduces_files(tmp_path):
    d = _rerun(tmp_path, "d1_chi_mu_gate.py", ["d1_chi_mu_hard.json", "d10_r2_l12_soft.json", "d10_r2_l3_soft.json"])
    new = json.loads((d / "d1_chi_mu_gate.json").read_text())
    old = _load("d1_chi_mu_gate.json")
    new.pop("seconds")
    old.pop("seconds")
    assert new == old
    strip = lambda txt: [ln for ln in txt.splitlines() if not ln.strip().endswith(" s")]  # noqa: E731
    assert strip((d / "d1_chi_mu_gate_output.txt").read_text()) == strip((W5 / "d1_chi_mu_gate_output.txt").read_text())


def test_compare_rerun_reproduces_files(tmp_path):
    d = _rerun(tmp_path, "compare_d1_chi_mu.py", ["d1_chi_mu_gate.json", "d10_r2_chi_blocks.json",
                                                  "d10_r2_l3_soft.json", "d1_chi_sym.json"])
    assert (d / "compare_d1_chi_mu.json").read_text() == (W5 / "compare_d1_chi_mu.json").read_text()
    assert (d / "compare_d1_chi_mu_output.txt").read_text() == (W5 / "compare_d1_chi_mu_output.txt").read_text()
