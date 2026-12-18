"""R3c (blind checker), run 29: derive_ei.py (NOTES.md 8bo step (1)): the S forms of the pieces of PYP16's d_M H_R (eq. label `62`)
on an S state equal their Cartesian forms, and each control fails."""
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_ei  # noqa: E402
import derive_pe as dp  # noqa: E402


@pytest.mark.parametrize("k", range(5))
def test_identity(k):
    name, lhs, rhs = derive_ei.identities()[k]
    dp.check(name, lhs, rhs)


@pytest.mark.parametrize("control, k", [("factor", 0), ("sign", 1), ("dropV", 3)])
def test_control_fails(control, k):
    name, lhs, rhs = derive_ei.identities(control)[k]
    with pytest.raises(AssertionError):
        dp.check(name, lhs, rhs)


def _recoil_with_i(p_total_sign):
    """-Z sum_a p_a^i V^ij(r_a) P^j f in Cartesian form with p_a = -i grad_a and P = p_total_sign (p1 + p2), built with sympy's I."""
    import sympy as sp
    F = dp.d(0, 0, 0)
    r1, r2, r = dp.D
    I = sp.I
    Pf = (-I) * p_total_sign * (dp.grad(F, 1) + dp.grad(F, 2))
    out = 0
    for vec, x, off in ((dp.R1v, r1, 0), (dp.R2v, r2, 3)):
        W = derive_ei.vij(vec, x) * Pf
        out += sum((-I) * dp.diff(W[k], dp.X[off + k]) for k in range(3))
    return sp.expand(-derive_ei.Z * out)


def test_recoil_term_reads_p_as_p1_plus_p2():
    """Run 31 (NOTES.md 8bu): PYP16 defines P = p1 + p2 before eq. label `47`, so in `62` -Z p_a^i V^ij(r_a) P^j f = +Z div_a.
    The recoil part of dmhr (the full d_M H_R minus the same with div1 = div2 = 0) must equal that term built with sympy's I;
    with P = -(p1 + p2) (runs 29 and 30) it must not, and dmhr(p_sign=-1) reproduces that old form."""
    cart = derive_ei.cartesian()
    no_rec = dict(cart, div1=0, div2=0)
    part = derive_ei.dmhr(cart) - derive_ei.dmhr(no_rec)
    dp.check("recoil part of d_M H_R, P = p1 + p2", part, _recoil_with_i(+1))
    with pytest.raises(AssertionError):
        dp.check("control: P = -(p1 + p2)", part, _recoil_with_i(-1))
    old = derive_ei.dmhr(cart, p_sign=-1) - derive_ei.dmhr(no_rec, p_sign=-1)
    dp.check("old form = P = -(p1 + p2)", old, _recoil_with_i(-1))
