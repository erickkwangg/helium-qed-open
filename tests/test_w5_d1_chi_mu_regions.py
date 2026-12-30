"""Tests of W5 stage D1 part 2, step 3d part 1 (d1_chi_mu_regions.py, NOTES 50): the hard and soft regions of step
3b's amplitude exactly in eps, and R2's words in d = 3 - 2 eps dimensions beside the soft region.

Fast (a few seconds): the committed values as produced; the six word classes recomputed in mpmath at two values of
eps from their definitions (the measure from Omega_d/(2 pi)^d, the polarization and angular averages from explicit
traces in d dimensions, the radial integrals by quadrature, the word coefficients from a series), with no code shared
with the script; the exact relations the record states (R = -1/2 dipole unit, the gap -1/3) at those eps; the size of R against
R2's committed block contents (a reading, NOTES 50c); the controls. Slow (about two minutes): a rerun in a temporary directory that reproduces the committed files.
"""

import json
import pathlib
import shutil
import subprocess
import sys

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
EPS = sp.Symbol("epsilon")


def _load(name):
    return json.loads((W5 / name).read_text())


def _f(text):
    return sp.sympify(text, locals={"epsilon": EPS})


def test_committed_values_as_produced():
    r = _load("d1_chi_mu_regions.json")
    assert r["all_checks_pass"] is True
    assert len(r["checks"]) == 8 and all(r["checks"].values())
    res = r["results"]
    sy = _load("d1_chi_sym.json")
    assert sp.cancel(_f(res["chi_hard_mu0_exact"]) - _f(sy["chi_exact_in_eps"])) == 0
    assert sp.cancel(_f(res["chi_soft_mu0_exact_per_Mm"]) - (1 - EPS) / (3 * EPS)) == 0
    m1 = res["mu-1"]
    assert sp.simplify(_f(m1["step_3b_component_(-1,1,1)_chi_per_Rh_Mm_over_mu"]) + 3 * sp.sqrt(sp.pi) / 16) == 0
    assert sp.simplify(_f(m1["words_transverse_plus_LS_per_Rh_Mm_over_mu"]) + 3 * sp.sqrt(sp.pi) / 16) == 0
    m0 = res["mu0"]
    assert sp.cancel(_f(m0["word_A_d_dim_per_Mm"]["transverse"]) - (1 - EPS) / (2 * EPS)) == 0
    assert _f(m0["word_A_d_dim_per_Mm"]["LS"]) == sp.Rational(1, 6)
    assert sp.cancel(_f(m0["dipole_unit_d_dim_per_Mm"]["sum"]) - 1 / (3 * EPS)) == 0
    assert sp.cancel(_f(m0["R_soft_minus_word_A_per_Mm"]) + 1 / (6 * EPS)) == 0
    assert _f(m0["R_over_dipole_unit"]) == sp.Rational(-1, 2)
    assert m0["hard_plus_soft_through_eps0"] == _load("d1_chi_mu_hard.json")["chi_R2_mu0_through_eps0"]
    assert _f(res["word_A_gap_d_dim_per_Mm"]["exact"]) == sp.Rational(-1, 3)
    assert res["components_found"] == ["(-1, 1, 1)", "(0, 0, 0)", "(0, 1, 0)"]


def _n_measure(e):
    """(4 pi alpha) Int d^dk/((2 pi)^d 2 omega) in units alpha/pi with (4 pi)^e Gamma(1 + e) pulled out, as the
    factor of Int k^(d-1) dk/omega; d = 3 - 2 e."""
    d = 3 - 2 * e
    omega_d = 2 * mp.pi ** (d / 2) / mp.gamma(d / 2)
    return 4 * mp.pi * omega_d / ((2 * mp.pi) ** d * 2) * mp.pi / ((4 * mp.pi) ** e * mp.gamma(1 + e))


def _traces(e):
    """The transverse average (1/d) Tr(delta - k k/k^2) and the angular average of k_i k_j over directions, per k^2
    delta_ij, in d dimensions: from the trace identities Tr delta = d, Tr kk/k^2 = 1."""
    d = 3 - 2 * e
    return (d - 1) / d, 1 / d


def _radial(power, s2):
    """Int_0^oo k^power/(k^2 + 1)^(s2/2) dk by quadrature (mu = 1), k = tan(theta), both endpoints moved to 0."""
    f1 = lambda th: mp.sin(th) ** power * mp.cos(th) ** (s2 - 2 - power)  # noqa: E731
    f2 = lambda ph: mp.cos(ph) ** power * mp.sin(ph) ** (s2 - 2 - power)  # noqa: E731
    return mp.quad(f1, [0, mp.pi / 4]) + mp.quad(f2, [0, mp.pi / 4])


def _word_coeff(n_x, n_k):
    """The coefficient of x^n_x kappa^n_k in 1/(w + x + kappa) at w = 1, times w^(n_x + n_k + 1): commuting letters,
    so all placements are counted at once; kappa = k^2/2 gives the extra (1/2)^n_k."""
    x, kap = sp.symbols("x kappa")
    ser = sp.series(sp.series(1 / (1 + x + kap), x, 0, n_x + 1).removeO(), kap, 0, n_k + 1).removeO()
    return sp.Rational(sp.expand(ser).coeff(x, n_x).coeff(kap, n_k)) * sp.Rational(1, 2) ** n_k


@pytest.mark.parametrize("e", ["0.2", "0.37"])
def test_classes_from_definitions_in_mpmath(e):
    """Each class per unit <p X^n p> at mu = 1 (so Mm = 1), from the definitions:
    E_T = -n Int k^(d-1)/omega dk pol <p (omega + Y)^-1 p>, E_LS = -n Int k^(d-1)/omega dk (1/k^2) ang k^2 <P...P>.
    The transverse words are P-free (x^2 kappa^j); the LS words keep their two P's at the ends with X's and kappa's
    between, the same commuting count with two more letters (n = n_X + n_K + 2)."""
    with mp.workdps(130):  # the quadrature's phi^-0.6 endpoints leave (10^-dps)^0.4 relative (script: 120 digits)
        ee = mp.mpf(e)
        d = 3 - 2 * ee
        n = _n_measure(ee)
        pol, ang = _traces(ee)
        rh = mp.gamma(mp.mpf(1) / 2 + ee) / mp.gamma(1 + ee)

        def T(n_x, n_k):
            c = _word_coeff(n_x, n_k)  # sign and placements of x^n_x kappa^n_k
            return -n * pol * mp.mpf(sp.Rational(c).p) / sp.Rational(c).q * _radial(d - 1 + 2 * n_k, n_x + n_k + 2)

        def LS(n_x, n_k):
            # the two P's add two letters: the sign of P (...) P is c's times (-1)^2, and the power of omega rises by
            # two: 1/omega^(n_x + n_k + 2) -> 1/omega^(n_x + n_k + 4), measure included
            c = _word_coeff(n_x, n_k)
            cc = mp.mpf(sp.Rational(c).p) / sp.Rational(c).q
            # placements of kappa among the five letters P X X P with kappa: the commuting count of kappa among the
            # inner letters is c's; kappa may also sit outside the P's: (n_x + n_k + 2 choose n_k)/(n_x + n_k choose
            # n_k) times as many placements
            extra = mp.binomial(n_x + n_k + 2, n_k) / mp.binomial(n_x + n_k, n_k)
            return -n * ang * cc * extra * _radial(d - 1 + 2 * n_k, n_x + n_k + 4)

        r = _load("d1_chi_mu_regions.json")["results"]
        ours = {
            "T_X2_mu-1": T(2, 0) / rh, "LS_X2_mu-1": LS(2, 0) / rh,
            "T_X2_mu0": T(2, 1), "LS_X2_mu0": LS(2, 1),
            "T_X1_mu0": T(1, 0), "LS_X1_mu0": LS(1, 0),
        }
        for name, val in ours.items():
            committed = _f(r["classes_d_dimensions"][name]["rational_form"])
            ref = mp.mpf(sp.N(committed.subs(EPS, sp.Rational(e)), 130))
            assert abs(val - ref) < mp.mpf(10) ** -35 * max(abs(ref), 1), (name, val, ref)
        # the relations the record states, at this eps
        soft = (1 - ee) / (3 * ee)
        A = ours["T_X2_mu0"] + ours["LS_X2_mu0"]
        D = ours["T_X1_mu0"] + ours["LS_X1_mu0"]
        assert abs((soft - A) - (-D / 2)) < mp.mpf(10) ** -35
        assert abs(A - mp.mpf(3) / 2 * D + mp.mpf(1) / 3) < mp.mpf(10) ** -35
        assert abs(ours["T_X2_mu-1"] + ours["LS_X2_mu-1"] + 3 * mp.sqrt(mp.pi) / 16) < mp.mpf(10) ** -35


def test_remainder_size_matches_R2_block_contents():
    """A reading (NOTES 50c), not a derivation: in R2's Z^2/r1^4 block (41b; the one-electron (grad V)^2 part), the
    soft region's logarithm is carried by c0 units of S = (1/3) ln(2K/mu) + const: E_L3's words with their contents
    (word A, S1, S2, W) and H_L1 + H_L2. Without word A, the rest is (E_L3's c0 - word A's) + H_L's c0 units of S.
    In d dimensions S is half the dipole unit, so that rest has the size of step 3d's remainder R, exactly in eps.
    Only the logarithm's coefficient is compared, not the constants."""
    blocks = _load("d10_r2_chi_blocks.json")
    l3 = _load("d10_r2_l3_soft.json")
    ln_k = sp.Symbol("ln_K")
    c_w = {w: 3 * sp.sympify(v["soft"], locals={"ln_K": ln_k}).coeff(ln_k) for w, v in l3["per_word"].items()}
    content = {w: sp.Rational(v["NN"]) for w, v in blocks["word_content"].items()}
    el3 = sum(c_w[w] * content[w] for w in c_w)
    assert el3 == sp.Rational(blocks["c0"]["NN"]["E_L3"]) == 4
    rest_units = el3 - c_w["A"] * content["A"] + sp.Rational(blocks["c0"]["NN"]["H_L1+H_L2"])
    assert rest_units == -1
    m0 = _load("d1_chi_mu_regions.json")["results"]["mu0"]
    dipole = _f(m0["dipole_unit_d_dim_per_Mm"]["sum"])
    assert sp.cancel(rest_units * dipole / 2 - _f(m0["R_soft_minus_word_A_per_Mm"])) == 0


def test_controls_recorded_and_vanish_at_eps0():
    ctl = _load("d1_chi_mu_regions.json")["results"]["negative_controls"]
    assert set(ctl) == {"polarization_2/3_kept", "n_eps_set_to_1", "LS_angular_1/3_kept"}
    for v in ctl.values():
        assert v["matches_step_3b_exactly"] is False
        assert abs(v["difference_at_eps_1e-12"]) < 1e-11  # each passes at eps = 0, as step 3c's test would
    # the two rational differences are O(eps)
    for k in ("polarization_2/3_kept", "LS_angular_1/3_kept"):
        diff = _f(ctl[k]["difference"])
        assert sp.limit(diff, EPS, 0) == 0 and sp.cancel(diff) != 0


@pytest.mark.slow
def test_rerun_reproduces_files(tmp_path):
    d = tmp_path / "w5"
    d.mkdir()
    for name in ("d1_chi_mu_regions.py", "d1_chi_mu_hard.py", "d1_chi_mu_engine.py", "d1_chi_engine.py",
                 "d1_chi_hard.py", "d1_chi_sym.py", "d1_chi_mu_gate.py"):
        shutil.copy(W5 / name, d / name)
    for p in list(W5.glob("d1_*.json")) + list(W5.glob("d10_r2_*.json")):  # inputs; the outputs are overwritten
        if p.name not in ("d1_chi_mu_regions.json",):
            shutil.copy(p, d / p.name)
    subprocess.run([sys.executable, "-I", str(d / "d1_chi_mu_regions.py")], check=True, cwd=tmp_path,
                   capture_output=True)
    new = json.loads((d / "d1_chi_mu_regions.json").read_text())
    old = _load("d1_chi_mu_regions.json")
    for x in (new, old):
        x.pop("seconds")
        x.pop("seconds_step_3b_rerun")
    assert new == old
    strip = lambda txt: [ln for ln in txt.splitlines() if not ln.startswith("(")]  # noqa: E731
    assert strip((d / "d1_chi_mu_regions_output.txt").read_text()) == \
        strip((W5 / "d1_chi_mu_regions_output.txt").read_text())
