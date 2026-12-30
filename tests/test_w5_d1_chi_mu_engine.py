"""Tests of W5 stage D1 part 2, step 3a (helium/w5/d1_chi_mu_engine.py): the engine for chi at photon mass
(NOTES 45b step 3, 48), checked on the vertex and the self-energy against our own committed photon-mass values.
The rerun of the whole script (about 30 s) is marked slow; the other tests are fast."""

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
sys.path.insert(0, str(W5))
import d1_chi_mu_engine as mu_eng  # noqa: E402

EPS = sp.Symbol("epsilon")
LN_MU = sp.Symbol("ln_mu")


def load(name):
    return json.loads((W5 / name).read_text())


def sym(x):
    return sp.sympify(x, locals={"epsilon": EPS, "ln_mu": LN_MU})


def test_committed_values_and_checks():
    r = load("d1_chi_mu_engine.json")
    assert r["all_checks_pass"] and all(r["checks"].values()) and len(r["checks"]) == 6
    assert all(r["solve_flags"].values()) and r["order_s"] == 6
    tg = load("d10_r2_step3_targets.json")["vertex_through_Q2_mu"]
    for m in (0, 1, 2):
        assert sp.simplify(sym(r["F1_mu_through_eps0"][f"Q^{m}"]) - sym(tg["F1"][str(m)])) == 0, m
        assert sp.simplify(sym(r["F2_mu_through_eps0"][f"Q^{m}"]) - sym(tg["F2"][str(m)])) == 0, m
        assert r["vertex_negative_powers_of_mu"][f"F1_Q^{m}"] == {}
        assert r["vertex_negative_powers_of_mu"][f"F2_Q^{m}"] == {}
    hy = load("d10_r2_hydrogen.json")
    se = r["self_energy"]
    assert sp.simplify(sym(se["dZ_through_eps0"]) - sym(hy["delta_Z2"])) == 0
    assert sp.simplify(sym(se["dZ_through_eps0"]) + sym(r["F1_mu_through_eps0"]["Q^0"])) == 0  # Ward
    dm_d = sp.series(sym(load("d1_chi_hard.json")["renormalization"]["dm"]), EPS, 0, 1).removeO()
    assert sp.expand(sym(se["dm_through_eps0"]) - dm_d) == 0 and not sym(se["dm_through_eps0"]).has(LN_MU)
    # the controls the script records: the hard region alone gives d dimensions' slope (a pole, no ln_mu)
    hard = sym(r["negative_controls"]["hard_region_alone_F1'(0)"])
    assert sp.expand(hard - (-sp.Rational(1, 8) - 1 / (6 * EPS))) == 0
    assert r["negative_controls"]["odd_c_soft_terms_wrong_sign_check_1"] is False
    assert all(row["agree"] for row in r["J_mu_numeric_rows"]) and r["J_mu_pole_failures"] == []


def committed_value(entry, mu):
    """The committed mu^0 part (ln_mu = ln mu) plus the negative powers of mu, at a numerical mu."""
    val = mp.mpf(str(sp.N(sym(entry["mu^0_through_eps^0"]).subs(LN_MU, sp.log(sp.Float(str(mu), 50))), 50)))
    for p, c in entry["negative_powers_of_mu_at_eps_0"].items():
        val += mp.mpf(str(sp.N(sym(c), 50))) * mp.mpf(mu) ** int(p)
    return val


def test_self_energy_against_feynman_parameters():
    """A second route, sharing no code with the engine: Sigma = (1/4) int_0^1 dx [(2 - D)(1 - x) p + D] Gamma(eps)
    Delta^(-eps), Delta = x^2 + (1 - x) mu^2 - x (1 - x) w (one Feynman parameter, the shift k -> k + x p). For n >= 1
    the w^n coefficients are finite at D = 4: B_n = int c^n/(n Delta0^n), A_n = -(1/2) int (1 - x) c^n/(n Delta0^n),
    c = x (1 - x). At mu = 1e-5 they must equal the committed mu^0 part plus negative powers, up to O(mu)."""
    mp.mp.dps = 40
    mu = mp.mpf("1e-5")
    se = load("d1_chi_mu_engine.json")["self_energy"]["series"]
    pts = [0, mu / 10, mu, 10 * mu, 100 * mu, mp.mpf(1) / 100, mp.mpf(1) / 10, 1]
    for n in (1, 2, 3):
        d0 = lambda x: x ** 2 + (1 - x) * mu ** 2
        B = mp.quad(lambda x: (x * (1 - x)) ** n / (n * d0(x) ** n), pts)
        A = -mp.quad(lambda x: (1 - x) * (x * (1 - x)) ** n / (n * d0(x) ** n), pts) / 2
        for name, quad in (("A", A), ("B", B)):
            ours = committed_value(se[f"{name}_w^{n}"], mu)
            assert abs(ours - quad) < mp.mpf("1e-2"), (name, n, ours, quad)
            # a control: the ln_mu coefficient off by 1/10 is seen
            assert abs(ours + mp.log(mu) / 10 - quad) > mp.mpf("0.5"), (name, n)


@pytest.mark.parametrize("a,b", [(1, 2), (1, 3), (1, 4), (1, 5), (2, 2), (2, 3)])
def test_J_mu_at_D4_against_quadrature(a, b):
    """The script's own J_mu, its mu^0 expansion in eps (Mm = exp(-2 eps ln_mu)) and its negative powers at eps = 0,
    against the Feynman-parameter integral at D = 4 (finite for a + b >= 3) at mu = 1e-5, up to O(mu)."""
    mp.mp.dps = 40
    mu = mp.mpf("1e-5")
    comp = dict(mu_eng.J_mu(a, b, 0))
    mu0 = mu_eng.mu0_laurent(comp)
    assert sp.cancel(mu0.coeff(EPS, -1)) == 0
    neg, pole = mu_eng.negative_powers(comp)
    assert not pole
    ours = mp.mpf(str(sp.N(mu0.subs(LN_MU, sp.log(sp.Float(str(mu), 50))), 50)))
    for p, c in neg.items():
        ours += mp.mpf(str(sp.N(c, 50))) * mu ** p
    pts = [0, mu / 10, mu, 10 * mu, 100 * mu, mp.mpf(1) / 100, mp.mpf(1) / 10, 1]
    quad = mp.gamma(a + b - 2) / (mp.gamma(a) * mp.gamma(b)) * mp.quad(
        lambda x: x ** (b - 1) * (1 - x) ** (a - 1) * (x ** 2 + (1 - x) * mu ** 2) ** (2 - a - b), pts)
    assert abs(ours - quad) < mp.mpf("1e-2"), (a, b, ours, quad)


@pytest.mark.slow
def test_rerun_reproduces_committed_files(tmp_path):
    for f in ("d1_chi_engine.py", "d1_chi_mu_engine.py", "d10_r2_step3_targets.json", "d10_r2_hydrogen.json",
              "d1_chi_hard.json"):
        shutil.copy(W5 / f, tmp_path / f)
    subprocess.run([sys.executable, str(tmp_path / "d1_chi_mu_engine.py")], check=True, cwd=tmp_path,
                   capture_output=True)
    for f in ("d1_chi_mu_engine.json", "d1_chi_mu_engine_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f
