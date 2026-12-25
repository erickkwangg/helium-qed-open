"""W3c run 67: the k^-3/2 coefficient E of the one-electron 2p tail of P_L3 by the method of regions
(helium/checks/w3c/hyd_2p_e_regions.py; NOTES.md section 80). One electron only: no helium number."""
import os
import sys

import mpmath as mp
import pytest
import sympy as sp

HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))
sys.path.insert(0, HERE)

import hyd_2p_e_regions as h  # noqa: E402


@pytest.fixture(autouse=True)
def _restore_precision():
    """The row tests raise mpmath's precision (and hyd_2p_tail FLINT's inside its blocks); restore both."""
    import flint
    dps, prec = mp.mp.dps, flint.ctx.prec
    yield
    mp.mp.dps = dps
    flint.ctx.prec = prec


def test_sphere_monomials():
    pi = sp.pi
    assert h.sphere_monomial(0, 0, 0) == 4 * pi
    assert h.sphere_monomial(0, 0, 2) == 4 * pi / 3
    assert h.sphere_monomial(2, 2, 0) == 4 * pi / 15
    assert h.sphere_monomial(0, 0, 4) == 4 * pi / 5
    assert h.sphere_monomial(1, 0, 1) == 0


def test_mellin_continuation():
    """The continued Mellin values equal the subtracted integrals they stand for (K = 3), at s = 1, 3 and -1."""
    mp.mp.dps = 30
    K = mp.mpf(3)
    f = lambda s: mp.mpf(sp.N(h.mellin(s), 40)) * K ** (mp.mpf(s) / 2 - 1)
    i1 = mp.quad(lambda q: 1 / (K + q ** 2 / 2), [0, 1, mp.inf])
    # q^2/(K + q^2/2) minus its large-q part 2, and q^-2/(K + q^2/2) minus its small-q part q^-2/K, each written
    # in the cancelled form so that the quadrature loses no digits
    i3 = mp.quad(lambda q: -2 * K / (K + q ** 2 / 2), [0, 1, mp.inf])
    im1 = mp.quad(lambda q: -1 / (2 * K * (K + q ** 2 / 2)), [0, 1, mp.inf])
    assert abs(i1 - f(1)) < mp.mpf(10) ** -25
    assert abs(i3 - f(3)) < mp.mpf(10) ** -25
    assert abs(im1 - f(-1)) < mp.mpf(10) ** -25


def test_1s_b3_is_the_free_term():
    """1s: the sources have no analytic part at order Z^0, so only T0 enters, and it gives hyd_pl3's B3 = 8 sqrt2 Z^5."""
    out = h.coefficient("1s")
    assert out["T1"] == 0 and out["T2"] == 0
    assert out["total"] == 2 * sp.sqrt(2) and out["residual"] == 0
    assert out["XX_total"] == 8 * sp.sqrt(2) / 5 and out["Yv_total"] == 2 * sp.sqrt(2) / 5


@pytest.mark.slow
def test_2p_e_by_regions():
    """2p: T0 + T1 + T2 = -13 sqrt2/6 + 4 sqrt2/3 - 5 sqrt2/6 = -5 sqrt2/3, section 79's observed E (about 20 s)."""
    r2 = sp.sqrt(2)
    out = h.coefficient("2p")
    assert out["T0"] == -13 * r2 / 6 and out["T1"] == 4 * r2 / 3 and out["T2"] == -5 * r2 / 6
    assert out["total"] == -5 * r2 / 3 and out["residual"] == 0
    assert out["XX_total"] == -22 * r2 / 15 and out["Yv_total"] == -r2 / 5


@pytest.mark.slow
def test_trial_function_rows():
    """x^m e^(-beta r) with beta = Z (rho = 2, the wrong cusp): the EGHI fit of the exact rows meets the regions' E
    to 1e-6 (the run gave -6.7e-8; about 40 s)."""
    fit, pred = h.trial_point(2, 2)
    assert abs(fit / pred - 1) < mp.mpf("1e-6")
