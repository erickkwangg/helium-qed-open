"""W3c run 13: the a and b entries when psi has powers of r12, he_pl2/po against a direct route
(helium/checks/w3c/prod_r12.py, NOTES.md section 21). No helium number: the states are products of two s orbitals times
a polynomial in r12.

The direct route takes the kinetic part with no integration by parts, the Breit part and b in Hylleraas coordinates
with the r12 and radial-scale integrals exact and one integral over the ratio of the radii left; its formulas are first
checked against SymPy's Cartesian derivatives. About 50 s, so marked slow.
"""
import os
import sys

import mpmath as mp
import pytest
import sympy as sp

pytestmark = pytest.mark.slow

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import prod_r12 as P  # noqa: E402
import he_pl2  # noqa: E402
import po  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402


def test_formulas_against_cartesian_derivatives():
    assert P.cartesian_check(npoints=1) < 1e-30


def test_cartesian_check_sees_a_missing_term(monkeypatch):
    """Dropping lap1's cross term 2 (r1^2 - d) g_1r / (r1 r) must show: the check is not blind to the r12 branches."""
    orig = P.pair_derivs

    def wrong(al, be, Pp):
        g = orig(al, be, Pp)
        L1 = g["L1"] - 2 * (P.r1 ** 2 - P.D) / (P.r1 * P.r) * (sp.diff(sp.diff(Pp, P.r), P.r1) - al * sp.diff(Pp, P.r))
        g["L1_1"], g["L1_r"] = sp.diff(L1, P.r1) - al * L1, sp.diff(L1, P.r)
        return g
    monkeypatch.setattr(P, "pair_derivs", wrong)
    assert P.cartesian_check(npoints=1) > 1e-2


def test_direct_route_against_code_1s2s_r():
    """One x1/r1 function and one old function with c = 1, on 1s 2s times r12."""
    fs = [Primitive(-1, 2, 0, to_fmpq("3"), to_fmpq("4/5")), Primitive(0, 0, 1, to_fmpq("5/2"), to_fmpq("4/5"))]
    basis, xs = P.code_psi("1s2s_r")
    gs = [(pair, P.pair_derivs(pair[0], pair[1], Pp)) for pair, Pp in P.pairs_of("1s2s_r")]
    with mp.workdps(he_pl2.DPS):
        _, L1, u, w = he_pl2.psi_functions(basis, xs)
        parts = he_pl2.a_vector(fs, L1, u, w, parts=True)
        bv = po.b_vector(fs, basis, xs)
        for f, (kc, bc), bcode in zip(fs, parts, bv):
            kd, brd, bd = P.direct_entries(f, gs)
            bcode = mp.mpf(int(bcode.p)) / int(bcode.q)
            for cv, dv in ((kc, kd), (bc, brd), (bcode, bd)):
                assert abs(cv - dv) <= mp.mpf(10) ** -30 * abs(dv), f
            assert abs(bc) > mp.mpf(10) ** -3                          # the Breit part is not trivially zero


def test_committed_output_agrees():
    """prod_r12_output.txt: every entry agrees to 1e-30 (relative), on both states, and part 1 found no difference."""
    text = open(os.path.join(HERE, "prod_r12_output.txt"), encoding="utf-8").read()
    last = [ln for ln in text.splitlines() if ln.startswith("worst relative differences:")][0]
    worst = dict(item.strip().split(" ") for item in last.split(":", 1)[1].split(","))
    assert all(float(v) < 1e-30 for v in worst.values()), worst
    part1 = [ln for ln in text.splitlines() if ln.startswith("part 1:")][0]
    assert float(part1.split("worst relative difference ")[1].split()[0]) < 1e-30
    rows = [ln for ln in text.splitlines() if ln[:30].strip().split(" ")[0] in ("-1", "0", "1", "2")]
    assert len(rows) == 2 * len(P.test_functions())
