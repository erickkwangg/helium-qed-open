"""W3 run 12: the factors of the 3P^o, 3D^o and 3F^o parts of the symmetric term of P_L3 for a 3P^o
reference state (helium/w3/el3_p_identity.rank3_norms; YPP18 = arXiv:1808.00806v3, lines 487-496).
Computer algebra only; a few seconds. (The two identities themselves are tested in test_w3_pfam.py.)"""
import pathlib
import sys

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w3"))
import el3_p_identity as ident  # noqa: E402


def test_norms_of_the_three_parts_give_the_papers_factors():
    resid, prime, factors = ident.rank3_norms()
    assert resid == 0
    assert set(prime) == {0}
    assert factors == [sp.Rational(4, 3), sp.Rational(6, 5), sp.Rational(1, 5)]


def test_the_identities_still_hold():
    assert set(ident.vector_identity()) == {0}
    resid, props = ident.rank3_identity()
    assert set(resid) == {0} and set(props) == {0}
