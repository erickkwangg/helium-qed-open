"""R3c (blind checker), run 24: the exact p1.p2 matrix on the 3D-even response space of E_D (helium/checks/r3c/de.py, build_mp and
mp_couplings, from derive_eiv.py (8)), which the p1.p2 part D_D of PYP16's E_iv needs. It comes from a non-symmetric formula
(couplings M_bc against the contractions C_ab), so exact symmetry on two exponent sets tests it as a whole; a wrong coupling
(M_31 with factor 1 in place of 2) breaks the symmetry.
"""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import de  # noqa: E402
import pe  # noqa: E402


def _asym(M):
    n = M.nrows()
    return max(abs(float(M[i, j] - M[j, i])) for i in range(n) for j in range(n))


def test_mp_exactly_symmetric():
    for pair in (("1/3", "2"), ("5/2", "4/5")):
        basis = de.de_set(2, *pair) + de.de_set(1, "3", "1/2")
        M = de.build_mp(basis)
        assert _asym(M) == 0.0
        assert sum(1 for i in range(M.nrows()) for j in range(M.ncols()) if M[i, j] != 0) > 100


def test_wrong_coupling_breaks_symmetry(monkeypatch):
    good = de.mp_couplings

    def wrong(prim):
        out = dict(good(prim))
        f = pe.mono(prim.a, prim.b, prim.c)
        f1, fr = pe.d1(f, prim.alpha), pe.dr(f)
        out[(3, 1)] = pe.lin((-1, pe.mul(f1, pe.mono(-1, 0, 0))), (-1, pe.mul(fr, pe.mono(0, 0, -1))))
        return out
    monkeypatch.setattr(de, "mp_couplings", wrong)
    basis = de.de_set(2, "5/2", "4/5") + de.de_set(1, "3", "1/2")
    assert _asym(de.build_mp(basis)) > 1e-8
