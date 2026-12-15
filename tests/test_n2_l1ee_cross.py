"""Tests for N2 run 4 (helium/derivation/n2/n2_l1ee_cross.py): the e-e Breit cross term of E_L1 at leading order for
2^3S. Exploratory (DEVIATIONS.md D-007); the pseudo-state value is an ESTIMATE.
"""

import pathlib
import re
import sys

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "n2"))

import n2_l1ee_cross as le  # noqa: E402

OUT = ROOT / "helium" / "derivation" / "n2" / "n2_l1ee_cross_output.txt"


@pytest.fixture(autouse=True)
def _working_precision():
    """Run every test here at the precision the module sets when it is first imported (40 digits). mpmath's
    precision is global, and other test files change it without restoring it (for example to 20 digits), so these
    tests failed whenever such a file ran first in the same process (CI run 49491295826, 2026-12-15)."""
    old = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = old


def _mono():
    t, omega = le.omega_kernel()
    return t, omega, [(k, mp.mpf(sp.N(v, 50))) for (k, v) in le.monomials(t, omega)]


def test_kernel_closed_form_and_checks():
    """Omega = (32 pi^2/3)/r> - (32 pi^2/15) r<^2/r>^3, by direct integration; three routes to K agree."""
    t, omega, mono = _mono()
    assert sp.simplify(omega - (sp.Rational(32, 3) - sp.Rational(32, 15) * t**2) * sp.pi**2) == 0
    lines, (viaom, div, viatri) = le.check_kernel(t, omega, mono)
    for line in lines[:2]:
        diff = float(line.rsplit("diff", 1)[1])
        assert abs(diff) < 1e-18
    assert abs(viaom - div) < 1e-15 * abs(div)
    assert abs(viatri - div) < 1e-15 * abs(div)


def test_radial_formula_against_quadrature():
    """The 2F1 closed form of the ordered double integral, including a negative outer power."""
    for (P, lam, Q, mu) in ((2, mp.mpf(3), 1, mp.mpf("0.5")), (4, mp.mpf("0.7"), -1, mp.mpf(2))):
        num = mp.quad(lambda r2: r2**Q * mp.exp(-mu * r2) * mp.quad(lambda r1: r1**P * mp.exp(-lam * r1), [0, r2]),
                      [0, 1, mp.inf])
        assert abs(le.tri(P, lam, Q, mu) - num) < mp.mpf(10) ** -25 * abs(num)


def test_operator_identities():
    """[p1^k, [f(r1 - r2), p2^k]] = -laplacian f; laplacian O^ij (regular part and trace)."""
    assert le.check_double_commutator()
    assert le.check_laplacian_O()


def test_small_basis_sum_rule_value_and_log_constant():
    """A small basis: the vertex sum rule holds to working precision; the log constant is <[p1, [H_ee, p2]]> =
    -Q6T_0/2 (H2's independent value 1/162), all from the delta term, with the Breit-tensor parts of vertex and pwf
    cancelling; the total agrees with the committed central value to 1e-8."""
    _, _, mono = _mono()
    r = le.run(-2, 6, 2, mono)
    q6t = mp.mpf(sp.N(le.cp.leading_values()["S"][le.e70.S["Q6T"]], 50))
    assert q6t == mp.mpf(1) / 162
    assert abs(r["Dver"] - r["Ddir"]) < mp.mpf(10) ** -30
    assert abs(r["Dver"] + r["Dpwf"] + q6t / 2) < mp.mpf(10) ** -30
    assert abs(r["DverD"] + q6t / 2) < mp.mpf(10) ** -30
    assert abs(r["DverB"] + r["Dpwf"]) < mp.mpf(10) ** -30
    out = OUT.read_text()
    m = re.search(r"central \(largest basis\): E_L1,ee,cross = ([0-9.e-]+), u = ([0-9.e-]+)", out)
    assert m, "committed output lacks the central value"
    central = float(m.group(1))
    assert 0.0005 < central < 0.002
    assert abs(float(r["Ever"] + r["Epwf"]) - central) < 1e-8


def test_coulomb_analogue_reproduces_run1():
    """With H_ee -> 1/r12 the same vertex + pwf formulas give run 1's l1_cross and its split (H2 run 7's machinery)."""
    run1 = (ROOT / "helium" / "derivation" / "n2" / "n2_bethe_cross_output.txt").read_text()
    l1 = mp.mpf(re.search(r"RESULT sub 4 l1 \S+ l1_cross (\S+)", run1).group(1))
    m = re.search(r"kmin=-5 kmax=16 sub=4.*?psi1 part (\S+), vertex (\S+)\)", run1, re.S)
    psi1, vert = mp.mpf(m.group(1)), mp.mpf(m.group(2))
    r = le.coulomb_l1_cross(-2, 10, 3)  # 38 functions; the 22-function basis agrees only to 3e-10
    assert abs(r["l1"] - l1) < 1e-12
    assert abs(r["psi1_run1conv"] - psi1) < 1e-11
    assert abs(r["vertex_run1conv"] - vert) < 1e-11
    assert abs(r["D"]) < mp.mpf(10) ** -30


def test_committed_output_sum_rules():
    """Every basis line in the committed output has its sum rule at working precision."""
    out = OUT.read_text()
    diffs = re.findall(r"sum rule: D_ver = \S+, direct \S+, diff (\S+);", out)
    assert len(diffs) == 5
    assert all(abs(float(d)) < 1e-30 for d in diffs)
