"""Tests for task W5, run 5: exact matrices of the singlet odd-parity families 1D^o and 1P^o
(helium/w5/singlet_odd.py), a tool for the 2^3P spin rows. No published number here."""
import pathlib
import sys

import flint
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w5", "helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import odd_states as od  # noqa: E402
import singlet_odd as so  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402

pytestmark = pytest.mark.slow          # odd_states' kernels take about 35 s to derive

Z = flint.fmpq(2)


def zq(q):
    return Z * to_fmpq(q)


def _equal(A, B, factor=1):
    n = A.nrows()
    return all(A[i, j] == factor * B[i, j] for i in range(n) for j in range(n))


def test_triplet_sign_gives_odd_states_matrices():
    for basis in (od.odd_set(1, "1", "2", "n1") + od.odd_set(1, "2", "1", "n1"),
                  od.odd_set(1, "1/2", "2", "1") + od.odd_set(1, "1/2", "2", "q1") + od.odd_set(1, "2", "1/2", "1")):
        mine = so.build_components_sigma(basis, -1)
        ref = od.build_components(basis)
        assert all(_equal(A, B) for A, B in zip(mine, ref))
        sing = so.build_components_sigma(basis, 1)
        assert not _equal(sing[0], ref[0])          # the sign matters
    with pytest.raises(ValueError):
        so.build_components_sigma(od.odd_set(1, "1", "2", "n1"), 0)


def test_singlet_kind_1_gives_singlet_p_times_three():
    """Two routes to the same singlet 1P^o matrices: odd_states' kernels (kind '1', three components summed)
    and pstate's elements with the singlet sign (singlet_p.py, one component)."""
    import singlet_p as sp_
    from pstate import pstate_set
    prims = pstate_set(2, "3/5", "2") + pstate_set(2, "2", "3/5") + pstate_set(1, "5/2", "5/2")
    mine = so.build_components_sigma([("1", f) for f in prims], 1)
    ref = sp_.build_components_p_sigma(prims, 1)
    assert len(prims) == 24
    assert all(_equal(A, B, 3) for A, B in zip(mine, ref))


def _index(basis, kind, a, b, c, alpha, beta):
    return basis.index((kind, Primitive(a, b, c, to_fmpq(alpha), to_fmpq(beta))))


CASES = {
    # the triplet cases of tests/test_w3_odd_states.py; the symmetrized products have the same orbital energies
    "Do 3d2p": ([("n1", 2, "1/3", "1/2"), ("n1", 2, "1/2", "1/3")], {("n1", 0, 0, 0, "1/3", "1/2"): 1}, "-13/72"),
    "Do 4d2p": ([("n1", 2, "1/4", "1/2"), ("n1", 1, "1/2", "1/4")],
                {("n1", 0, 0, 0, "1/4", "1/2"): 1, ("n1", 1, 0, 0, "1/4", "1/2"): -Z / 12}, "-5/32"),
    "Po 2p1s": ([("1", 2, "1/2", "1"), ("q1", 1, "1/2", "1"), ("1", 1, "1", "1/2")],
                {("1", 0, 0, 0, "1/2", "1"): 1}, "-5/8"),
    "Po 3d2p": ([("q1", 2, "1/3", "1/2"), ("1", 2, "1/3", "1/2"), ("1", 1, "1/2", "1/3"), ("q1", 1, "1/2", "1/3")],
                {("q1", 0, 0, 0, "1/3", "1/2"): 1}, "-13/72"),
}


@pytest.mark.parametrize("name", sorted(CASES))
def test_singlet_orbital_products_are_exact_eigenfunctions(name):
    sets, coefficients, energy = CASES[name]
    basis = []
    for kind, omega, alpha, beta in sets:
        basis += od.odd_set(omega, zq(alpha), zq(beta), kind)
    c = {_index(basis, k[0], k[1], k[2], k[3], zq(k[4]), zq(k[5])): v for k, v in coefficients.items()}
    e = to_fmpq(energy) * Z * Z
    res = so.residual_sigma(basis, c, Z, e, 1)
    assert len(res) == len(basis) >= 14
    assert all(r == 0 for r in res)
    assert any(r != 0 for r in so.residual_sigma(basis, c, Z, e + flint.fmpq(1, 1000), 1))


def test_lowest_singlet_d_odd_is_where_a_screened_2p3d_puts_it():
    """Helium, estimates (plausibility, not a comparison with a published number): 2p3d with the 3d electron
    fully screened is -1/2 - 1/18 = -0.5556 (-0.7222 without the repulsion); singlet and triplet differ."""
    basis = od.odd_set(2, "1/3", "1", "n1") + od.odd_set(2, "1", "1/3", "n1")
    es, et = so.lowest(basis, 1), so.lowest(basis, -1)
    assert -0.60 < es < -0.54 and -0.60 < et < -0.54
    assert abs(es - et) > 1e-5
