"""Tests of W5 stage D1 part 2, step 3b (helium/w5/d1_chi_mu_hard.py): chi of delta H_3 at photon mass from its own
amplitude (NOTES 45b step 3, 48). The output is committed as produced, with check 7 (45b's gate) failing; these tests
pin that record. The rerun of the whole script (about 3 minutes) is marked slow; the other tests are fast."""

import json
import pathlib
import shutil
import subprocess
import sys

import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
EPS = sp.Symbol("epsilon")
LN_MU = sp.Symbol("ln_mu")
S11, S22, S12, S13, S23 = sp.symbols("s11 s22 s12 s13 s23")
Q1Q2 = S12 - S13 - S22 + S23


def load(name):
    return json.loads((W5 / name).read_text())


def sym(x):
    return sp.sympify(x, locals={"epsilon": EPS, "ln_mu": LN_MU})


def test_committed_checks_as_produced():
    r = load("d1_chi_mu_hard.json")
    c = r["checks"]
    assert len(c) == 9 and r["all_checks_pass"] is False
    assert c["7_gate_no_negative_power_q1.q2_part"] is False
    assert all(v for k, v in c.items() if not k.startswith("7_"))
    assert r["chi_R2_gated_by_check_7"] is True
    assert all(r["pole_free"].values()) and r["lam0_negative_power_parts"] == {}


def test_mu0_part_and_its_two_readings():
    r = load("d1_chi_mu_hard.json")
    chi = sym(r["chi_R2_mu0_through_eps0"])
    assert sp.expand(chi - sym(r["chi_at_rest_mu0_through_eps0"])) == 0
    form = sum(sym(r["mu0_symmetrized_kernel_through_eps0"][str(s)]) * s for s in (S11, S22, S12, S13, S23))
    assert sp.expand(form - chi * Q1Q2) == 0
    # the ln_mu coefficient is twice step 2b's committed pole (our own chi_{-1}), and no pole is left
    chi_m1 = sym(load("d1_chi_sym.json")["chi_laurent"]["eps^-1"])
    assert sp.expand(chi.coeff(LN_MU) - 2 * chi_m1) == 0 and chi.coeff(EPS, -1) == 0
    # the counterterms equal step 3a's
    se = load("d1_chi_mu_engine.json")["self_energy"]
    assert sp.expand(sym(r["renormalization"]["dm_mu0"]) - sym(se["dm_through_eps0"])) == 0
    assert sp.expand(sym(r["renormalization"]["dZ_mu0"]) - sym(se["dZ_through_eps0"])) == 0


def test_negative_power_part_and_controls():
    r = load("d1_chi_mu_hard.json")
    neg = r["negative_power_parts_symmetrized_lam2"]
    # one component only: mu^-1, from the soft region (mu^(-2 eps)) with Gamma(1/2 + eps): an odd power
    assert list(neg) == ["(-1, 1, 1)"]
    part = neg["(-1, 1, 1)"]
    form = sum(sym(part["at_eps0"][str(s)]) * s for s in (S11, S22, S12, S13, S23))
    assert sp.simplify(form - (-3 * sp.pi / 16) * Q1Q2) == 0 and part["is_multiple_of_q1q2"] is True
    # the hard region alone is step 2b's d-dimensional chi through eps^0
    lau = load("d1_chi_sym.json")["chi_laurent"]
    hard = sym(r["negative_controls"]["hard_region_alone_chi_mu0"])
    assert sp.expand(hard - (sym(lau["eps^-1"]) / EPS + sym(lau["eps^0"]))) == 0
    assert r["negative_controls"]["F2_wrong_sign_V1_pole_free"] is False


@pytest.mark.slow
def test_rerun_reproduces_committed_files(tmp_path):
    for f in ("d1_chi_engine.py", "d1_chi_hard.py", "d1_chi_sym.py", "d1_chi_mu_engine.py", "d1_chi_mu_hard.py",
              "d1_chi_engine.json", "d10_r2_step3_targets.json", "d10_r2_hydrogen.json", "d1_chi_hard.json"):
        shutil.copy(W5 / f, tmp_path / f)
    proc = subprocess.run([sys.executable, str(tmp_path / "d1_chi_mu_hard.py")], cwd=tmp_path, capture_output=True)
    assert proc.returncode == 1  # committed as produced: check 7 fails
    for f in ("d1_chi_mu_hard.json", "d1_chi_mu_hard_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f
