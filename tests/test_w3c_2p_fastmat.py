"""W3c run 43: the block build of the exact ³Pᵉ and ³Dᵉ channel matrices (helium/checks/w3c/he_2p_fastmat.py) equals R3c's
pe.build_matrices and de.build_matrices entry by entry, on model bases (no helium state). About 10 s in all."""
import os
import sys
from fractions import Fraction

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
W3C = os.path.join(HERE, "..", "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import flint  # noqa: E402
import he_2p_fastmat as fm  # noqa: E402
import he_2p_channels as hc  # noqa: E402
import de  # noqa: E402
import pe  # noqa: E402


@pytest.fixture(scope="module")
def steep_bases():
    # run 40's model bases, cut down: omega 2 on (3/5, 2) with two steep exponents and partners 3/5 and 2
    return fm.model_bases(2, ("10", "40"))


def test_pe_equals_r3c_on_steep_basis(steep_bases):
    basis = steep_bases["Pe"]
    H, S = fm.pe_matrices(basis, 2, +1)
    H0, S0 = pe.build_matrices(basis, 2, +1)
    assert H == H0 and S == S0
    assert fm.is_symmetric(H) and fm.is_symmetric(S)


def test_de_equals_r3c_on_steep_basis(steep_bases):
    basis = steep_bases["De"]
    H, S = fm.de_matrices(basis, 2)
    H0, S0 = de.build_matrices(basis, 2)
    assert H == H0 and S == S0
    assert fm.is_symmetric(H) and fm.is_symmetric(S)


def test_equal_exponents_other_sign_and_charge():
    # a pair with alpha == beta (both forms of a ket share one table), the ¹Pᵉ sign, and a charge other than 2
    sets = [(Fraction(1), Fraction(1)), (Fraction(3, 5), Fraction(2))]
    pb = [f for al, be in sets for f in pe.pe_set(2, al, be, -1)]
    for Z in (2, Fraction(3, 2)):
        H, S = fm.pe_matrices(pb, Z, -1)
        H0, S0 = pe.build_matrices(pb, Z, -1)
        assert H == H0 and S == S0
    db = [x for al, be in sets for x in de.de_set(2, al, be)]
    H, S = fm.de_matrices(db, Fraction(3, 2))
    H0, S0 = de.build_matrices(db, Fraction(3, 2))
    assert H == H0 and S == S0


def test_channel_matrices_switch(steep_bases):
    # he_2p_channels.channel_matrices uses the block build by default and R3c's with fast=False; ³S is unchanged
    for L in ("S", "Pe"):
        basis = steep_bases[L][:30]
        H, S = hc.channel_matrices(L, basis)
        H0, S0 = hc.channel_matrices(L, basis, fast=False)
        assert H == H0 and S == S0


def test_a_broken_coupling_is_seen(steep_bases, monkeypatch):
    # sabotage: one coupling of de.couplings changed in the block build only; the comparison must fail
    basis = steep_bases["De"][:40]
    H0, S0 = de.build_matrices(basis, 2)
    real = de.couplings

    def broken(prim, Z):
        K = real(prim, Z)
        K[(3, 1)] = pe.lin((3, K[(3, 1)]))
        return K
    monkeypatch.setattr(fm.de, "couplings", broken)
    H, S = fm.de_matrices(basis, 2)
    assert S == S0 and H != H0
    assert isinstance(H, flint.fmpq_mat)


def test_source_matrices_equal(steep_bases):
    # the block source matrices against he_2p_channels.source_matrix, both forms, every channel, on a synthetic P basis
    # on two pairs (one with alpha == beta), not helium's
    sets = [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))]
    pb = hc.p_basis_of(1, sets)
    for L, basis in steep_bases.items():
        for form in ("vel", "len"):
            assert fm.source_matrix(L, basis[:40], pb, form) == hc.source_matrix(L, basis[:40], pb, form)
