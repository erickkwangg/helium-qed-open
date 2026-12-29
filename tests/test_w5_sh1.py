"""Tests for task W5, run 3: rule SH1, S_HR of helium 2^3S (helium/w5/sh1_shr.py).
All physics numbers are estimates."""
import json
import pathlib
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w5"))

import sh1_shr as sh1  # noqa: E402
from states import solve_state  # noqa: E402


def test_qprime_removes_the_nuclear_singularity():
    """Near r1 = 0 with the cusp psi ~ exp(-Z r1): the 1/r1^2 term of H_R psi - g vanishes for
    lam = Z^2/2 (R3's), and that of H_R' psi - g' for lam' = -4 Z^2 = -8 lam (rule SH1's Q' = -8 Q)."""
    r, Z, c = sp.symbols("r Z c", positive=True)
    lam = sp.Symbol("lam", real=True)
    psi = sp.exp(-Z * r)
    dpsi = sp.diff(psi, r)

    def g(lmb):  # [H, lmb ln r1] psi = -(1/2)(lap Q) psi - grad Q . grad psi, lap ln r = 1/r^2
        return -(lmb / 2) * psi / r**2 - lmb * dpsi / r

    # the terms of H_R psi that are 1/r1^2 at the nucleus: -(1/2)(Z/r1)^2 psi - (Z/4) psi_r/r1^2
    f = -sp.Rational(1, 2) * (Z / r) ** 2 * psi - (Z / 4) * dpsi / r**2 + c * psi / r   # c: any 1/r1 term
    fp = -2 * Z * dpsi / r**2
    for fun, lmb_sol in ((f, Z**2 / 2), (fp, -4 * Z**2)):
        coeff = sp.limit(sp.simplify((fun - g(lam)) * r**2 / psi), r, 0)
        assert sp.solve(sp.Eq(coeff, 0), lam) == [lmb_sol]
    assert sh1.QPRIME_OVER_Q == -8


def test_vectors_are_r3s_on_a_small_basis():
    """The copy of R3's quadrature gives R3's vectors and integrals bit for bit (Omega = 2, order 3)."""
    st = solve_state("2^3S", 2, prec=256)
    b, bp, gv, sums = sh1.vectors_shr(st, st.energy.mid(), n=3, rule="symmetric")
    b3, gv3, s3 = sh1.ep.vectors_regularized(st, st.energy.mid(), n=3, rule="symmetric")
    assert np.array_equal(b, b3) and np.array_equal(gv, gv3)
    for k in ("qf", "qg", "q", "norm", "g"):
        assert sums[k] == s3[k]
    s = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    assert float(x @ bp) / s == pytest.approx(sums["fp"] / s, rel=1e-12)


def test_row_gives_r3s_transformed_sum_on_a_small_basis():
    """T(R, R) of the bilinear row equals R3's transformed E'_A, the plain forms are symmetric,
    and Cauchy-Schwarz holds for the plain forms (Omega = 2, order 3)."""
    row = sh1.shr_row(2, n=3, rule="symmetric", prec=256, log=lambda *a: None)
    r3 = sh1.ep.ea_prime_regularized(2, n=3, prec=256, rule="symmetric", log=lambda *a: None)
    assert float(row["EA_prime_transformed"]) == pytest.approx(float(r3["EA_prime_transformed"]), abs=1e-11)
    assert float(row["EA_prime_plain"]) == pytest.approx(float(r3["EA_prime_plain"]), abs=1e-11)
    assert float(row["plain_PR"]) == pytest.approx(float(row["plain_RP"]), rel=1e-12)
    ratio = float(row["S_HR_plain"]) ** 2 / (float(row["EA_prime_plain"]) * float(row["plain_primeprime"]))
    assert 0 < ratio <= 1
    assert float(row["H_R_prime"]) == pytest.approx(float(row["H_R_prime_direct"]), rel=1e-12)


def test_committed_value_follows_from_the_committed_rows():
    """Rule SH1 applied to the committed rows gives the committed sh1_value.json, with every check passing."""
    if not sh1.VALUE_FILE.exists():
        pytest.skip("rule SH1 not applied yet")
    committed = json.loads(sh1.VALUE_FILE.read_text())
    result, _ = sh1.apply_rule(sh1.load_rows())
    assert json.loads(json.dumps(result)) == committed
    assert committed["all_checks_pass"] is True
    assert set(map(tuple, (tuple(k) for k in [committed["value_row"]]))) == {sh1.VALUE_ROW}


def test_compare_output_is_reproduced():
    """compare_sh1.py, run on the committed files, prints the committed comparison."""
    out = sh1.HERE / "compare_sh1_output.txt"
    if not out.exists():
        pytest.skip("comparison not run yet")
    import subprocess
    text = subprocess.run([sys.executable, str(sh1.HERE / "compare_sh1.py")], capture_output=True, text=True,
                          check=True).stdout
    assert text == out.read_text()
