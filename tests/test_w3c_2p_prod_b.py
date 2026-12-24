"""W3c run 40: the product-state model of helium/checks/w3c/he_2p_prod_b.py (NOTES.md section 53), the check that the large-k
B of P_L2 follows a P state's own s-wave cusp. These tests check its inputs exactly on small bases: the energy of the product
against a closed form from SymPy, and the k = 0 identity (J) of the delta_j source for the product. No QED number."""
import os
import sys

import mpmath as mp
import pytest
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_2p_prod_b as prod  # noqa: E402


@pytest.fixture(autouse=True)
def _precision():
    dps = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = dps


def _closed_form_energy(a, b, Z=2):
    """<H> of Phi^j = r1^j e^(-a r1 - b r2) - (1 <-> 2): the orbitals s = e^(-b r) and p = r^j e^(-a r) are orthogonal, so
    E = eps_s + eps_p + J - K, with eps = <T> - Z <1/r> of each normalized orbital, J = F^0(s, p) and K = G^1(s, p)/3 (the
    s-p exchange), all from radial integrals done here in SymPy."""
    r, r1, r2 = sp.symbols("r r1 r2", positive=True)
    a, b = sp.Rational(a), sp.Rational(b)
    Ps2 = 4 * b ** 3 * r ** 2 * sp.exp(-2 * b * r)                   # (r R_s)^2, normalized
    Pp2 = (2 * a) ** 5 / 24 * r ** 4 * sp.exp(-2 * a * r)            # (r R_p)^2, normalized
    PsPp = sp.sqrt(4 * b ** 3 * (2 * a) ** 5 / 24) * r ** 3 * sp.exp(-(a + b) * r)
    assert sp.integrate(Ps2, (r, 0, sp.oo)) == 1 and sp.integrate(Pp2, (r, 0, sp.oo)) == 1
    # one-electron energies: <T> from the radial form (P'^2 + l(l+1) P^2/r^2)/2, then -Z <1/r>
    Ps = 2 * b ** sp.Rational(3, 2) * r * sp.exp(-b * r)
    Pp = sp.sqrt((2 * a) ** 5 / 24) * r ** 2 * sp.exp(-a * r)
    eps_s = sp.integrate(sp.diff(Ps, r) ** 2 / 2 - Z * Ps ** 2 / r, (r, 0, sp.oo))
    eps_p = sp.integrate(sp.diff(Pp, r) ** 2 / 2 + Pp ** 2 / r ** 2 - Z * Pp ** 2 / r, (r, 0, sp.oo))

    def two(f1, f2, kernel_lt, kernel_gt):
        """int int f1(r1) f2(r2) kernel dr1 dr2, kernel_lt for r1 < r2, kernel_gt for r1 > r2."""
        g1, g2 = f1.subs(r, r1), f2.subs(r, r2)
        inner_lt = sp.integrate(g1 * kernel_lt, (r1, 0, r2))
        inner_gt = sp.integrate(g1 * kernel_gt, (r1, r2, sp.oo))
        return sp.integrate(sp.simplify(g2 * (inner_lt + inner_gt)), (r2, 0, sp.oo))

    J = two(Ps2, Pp2, 1 / r2, 1 / r1)
    G1 = two(PsPp, PsPp, r1 / r2 ** 2, r2 / r1 ** 2)
    return sp.nsimplify(sp.simplify(eps_s + eps_p + J - G1 / 3))


@pytest.mark.parametrize("a, b", [("3/5", "3/2"), ("1", "2")])
def test_energy_against_closed_form(a, b):
    """prod.energy (pstate.py's exact matrices) equals eps_s + eps_p + J - K from SymPy, exactly; for a = 1, b = 2 the
    one-electron part is the non-interacting 1s2p of Z = 2, -5/2."""
    E = prod.energy(*prod.product_state(a, b))
    ref = _closed_form_energy(a, b)
    assert sp.Rational(str(E)) == ref


@pytest.mark.parametrize("a, b", [("3/5", "2"), ("3/5", "3/2"), ("1", "5/2")])
def test_j_identity_on_products(a, b):
    """(J) for the product: sum_L W_L d^T S^-1 l / N = ((5/4)<p1^2 + p2^2> + 2<1/r>)/N on chan_for(2, [(a, b)]), which holds
    the length functions; checks the delta_j source of these states in all three channels (run 40: 3e-38 or better)."""
    mixed, guard = prod.guard_j(a, b, 2)
    assert abs(mixed - guard) < mp.mpf(10) ** -33 * abs(guard)
    assert guard > 1
