"""W3c run 17: the subtracted form of P_L3(k) for helium 2³S (helium/checks/w3c/he_pl3_sub.py, NOTES.md section 27).

Code checks only, on small bases, plus two properties that hold on any basis. About 30 s, so marked slow. No integral
over k, no value of E_L3.
"""
import os
import sys

import flint
import mpmath as mp
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "w3c"))

import he_pl3_sub as S  # noqa: E402
from solver import Primitive  # noqa: E402

h3, hp, de, po = S.h3, S.hp, S.de, S.po

pytestmark = pytest.mark.slow           # about 30 s


@pytest.fixture(scope="module")
def small():
    """omega_D = omega_P = 2 bases, psi at omega_psi 3: the checks of he_pl3_sub.check."""
    mp.mp.dps = hp.DPS
    return S.check(2, 2, 3)


def test_identity_route_gives_tau_omega_b():
    """With H replaced by the identity, the new code gives he_pl3's tau, omega and po's b (check (1))."""
    mp.mp.dps = hp.DPS
    s = h3.PL3(3, 2, 2)
    v = S.source_vectors(s)
    for new, old in ((v["tau"], h3.tau_vector(s.dbasis, s.ch)), (v["omega"], h3.omega_vector(s.pbasis, s.ch)),
                     (v["b"], [hp._mpf(x) for x in po.b_vector(s.pbasis, s.basis_psi, s.x)])):
        for x, y in zip(new, old):
            assert abs(x - y) <= mp.mpf(10) ** -34 * max(abs(y), 1)


def test_h_route_gives_exact_H(small):
    """<H F_k|F_l> by the new route equals de.py's and po.py's exact rational H (check (2))."""
    _, worst_d, worst_p = small
    assert worst_d < mp.mpf(10) ** -34
    assert worst_p < mp.mpf(10) ** -34


def test_h_route_with_steep_functions():
    """The same on bases with steep primitives (exponent 640 and 5120, as on the dense ladder), mixed with ordinary ones."""
    Q = flint.fmpq
    d = [(1, Primitive(0, 0, 0, Q(5, 2), Q(4, 5))), (3, Primitive(0, 1, 0, Q(5, 2), Q(4, 5))),
         (1, Primitive(0, 0, 0, Q(640), Q(4, 5))), (1, Primitive(1, 0, 1, Q(5120), Q(5, 2))),
         (1, Primitive(0, 1, 1, Q(4, 5), Q(5, 2)))]
    p = [Primitive(0, 0, 0, Q(5, 2), Q(4, 5)), Primitive(1, 0, 1, Q(4, 5), Q(5, 2)),
         Primitive(0, 0, 1, Q(640), Q(4, 5)), Primitive(1, 1, 0, Q(5120), Q(5, 2))]
    worst_d, worst_p = S.check_h(d, p)
    assert worst_d < mp.mpf(10) ** -30
    assert worst_p < mp.mpf(10) ** -30


def test_plateau_and_variational_T_part():
    """P_N(0) = 0, so the plateau at k = 0 is -R_N(0)/10; the plateau moves little from k = 0 to 1 (measured: 1.9644,
    1.9712, 1.9750 at k = 0, 0.1, 1 on omega_D 2 and 2.0314, 2.0365, 2.0440 on omega_D 3, while R_N/10 itself moves by
    about 0.11 there); and the T part of -R_N(0)/10 grows with the nested ³Dᵉ bases omega_D = 2, 3 (2.9161, then 2.9832;
    it is variational from below)."""
    mp.mp.dps = hp.DPS
    vals = []
    for od in (2, 3):
        s = h3.PL3(3, od, 3)
        sub = S.Sub(s)
        g3 = h3._arb(h3.exact_constants(s.psi, s.E, s.norm, s.ch)["G3_def"])
        plat = [s.P(k) - g3 * flint.arb(k) - sub.R(k) / 10 for k in ("0", "0.1", "1")]
        assert abs(float(s.P("0").mid())) == 0
        vals.append((plat, -sub.R_parts("0")[0] / 10))
    for plat, _ in vals:
        assert abs(float((plat[2] - plat[0]).mid())) < 0.03
        assert abs(float((plat[1] - plat[0]).mid())) < 0.015
    assert float(vals[1][1].mid()) > float(vals[0][1].mid())
