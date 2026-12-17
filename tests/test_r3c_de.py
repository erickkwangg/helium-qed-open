"""R3c (blind checker), run 10: tests of helium/checks/r3c/de.py (exact S and H on the ³Dᵉ channels of E_D's response,
NOTES.md 5r), with a control that a wrong coupling is caught."""
import os
import sys

import flint
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import de  # noqa: E402
import derive_de as dd  # noqa: E402
import derive_pe as P  # noqa: E402
from solver import lowest_eigenvalue  # noqa: E402


def test_h_exactly_symmetric_on_two_pairs():
    basis = de.de_set(2, "1/3", "2") + de.de_set(2, "1", "1")         # kind 3 with alpha == beta keeps a < b
    H, S = de.build_matrices(basis, 2)
    assert H == H.transpose() and S == S.transpose()
    assert all(S[i, i] > 0 for i in range(len(basis)))


def test_lowest_level_is_helium_1s3d():
    """Plausibility (no cited value): the lowest ³Dᵉ level is helium's 1s3d ³D, just below the hydrogenic -2 - 1/18
    (the outer electron sees charge 1; polarization of the core lowers it), and it falls as the basis grows."""
    E = []
    for omega in (2, 4):
        H, S = de.build_matrices(de.de_set(omega, "1/3", "2"), 2)
        e, _ = lowest_eigenvalue(H, S, -2.0556, prec=256)
        E.append(float(e.mid()) if hasattr(e, "mid") else float(e))
    assert -2.0560 < E[1] < E[0] < -2 - 1 / 18


def test_wrong_coupling_breaks_symmetry(monkeypatch):
    good = de.couplings

    def wrong(prim, Z):
        K = good(prim, Z)
        K[(3, 1)] = de.lin((1, K[(1, 3)]))                             # f_r/r instead of 2 f_r/r
        return K
    monkeypatch.setattr(de, "couplings", wrong)
    H, S = de.build_matrices(de.de_set(2, "1/3", "2"), 2)
    assert H != H.transpose() and S == S.transpose()


def test_contractions_are_derive_de_formulas():
    R1, R2, R = dd.R1, dd.R2, dd.R
    for key, want in dd.contraction_formulas().items():
        got = sum(sp.Rational(int(v.p), int(v.q)) * R1 ** p * R2 ** q * R ** s
                  for (p, q, s), v in de.CONTRACTIONS[key].items())
        assert sp.simplify((got - want).subs(P.FRAME)) == 0
        assert de.CONTRACTIONS[key[::-1]] == de.CONTRACTIONS[key]
    assert isinstance(de.CONTRACTIONS[(1, 1)][(4, 0, 0)], flint.fmpq)
