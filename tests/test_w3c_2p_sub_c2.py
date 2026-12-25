"""W3c run 55: the precision fix of he_2p_sub.h_source_parts and po_parts, and the exact checks of
helium/checks/w3c/he_2p_sub_c2.py on model bases with steep functions with c <= 2 (NOTES.md section 68). Model bases and
the non-interacting 1s2p state only; no helium state.

Before run 55, `2 * sg` in h_source_parts and po_parts ran at mpmath's default 53 bits, so every singular part of sigma
was rounded to double precision whatever `dps` and `prec` asked for. These tests catch that: the doubled singular part
must equal twice the integrator's own value at its full precision, and sigma by two routes (the T+ tables against the
couplings on both sides, on 1s2p) must agree to 1e-90 on every row, which they did only to 1e-16 before the fix. Also
(S2) on rung 2 560's functions with c <= 2 and H - E S positive definite on them. About 50 s in all; the
two-route tests with steep rungs, in ³Pᵒ and the planted rounding (4 tests, about 40 s) are marked slow."""
import os
import sys

import flint
import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import he_2p_odd as odd  # noqa: E402
import he_2p_sub as sub  # noqa: E402
import he_2p_sub_c2 as c2  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402


def _f0():
    Z = to_fmpq(2)
    return Primitive(0, 0, 0, Z / 2, Z)


def test_doubled_singular_part_keeps_full_precision_in_odd_channels():
    basis = c2.small_1s2p_basis("Do")
    ket = odd.tplus_source("Do", _f0(), "vel")
    integ = sub.Integrator()
    with mp.workdps(15):            # mpmath's default, under which the old code rounded
        parts = sub.h_source_parts("Do", basis, [ket], 2, 0, True, integ)
    seen = 0
    for n, (kn, phi) in enumerate(basis):
        ex, sg, ns = integ.integrate(sub.pair_terms("Do", sub.bra_basis("Do", kn, phi, 2, 0, True), ket))
        if ns:
            seen += 1
            with mp.workdps(integ.dps):
                assert parts[n][0][1] == 2 * sg
    assert seen >= 3


def test_doubled_singular_part_keeps_full_precision_in_po():
    import po
    basis = po.po_set(2, "1", "2")
    f = _f0()
    ket = odd.tplus_po_source(f, "vel")
    integ = sub.Integrator()
    with mp.workdps(15):
        parts = sub.po_parts(basis, [ket], 2, 0, True, integ)
    seen = 0
    for n, phi in enumerate(basis):
        ex, sg, ns = integ.integrate(sub.po_pair_terms(sub.po_bra(phi, 2, 0, True), phi, ket))
        if ns:
            seen += 1
            with mp.workdps(integ.dps):
                assert abs(parts[n][0][1] - 2 * sg) <= abs(sg) * mp.mpf(10) ** -180
    assert seen >= 1


@pytest.mark.parametrize("channel,rungs", [("Do", ()),
                                           pytest.param("Do", ("10", "2560"), marks=pytest.mark.slow),
                                           pytest.param("Fo", ("2560",), marks=pytest.mark.slow)])
def test_sigma_by_two_routes_on_1s2p_every_row(channel, rungs):
    r = c2.c2(channel, rungs=rungs, max_c=2, verbose=False)
    assert r["patA"] and r["patB"]
    for grp, (d, n, a) in r["worst"].items():
        assert d < flint.arb("1e-90"), (grp, n, d.str(5))


@pytest.mark.slow
def test_sigma_by_two_routes_on_1s2p_every_row_po():
    r = c2.c2_po(rungs=("10",), verbose=False)
    assert r["patA"] and r["patB"] and r["n"] > r["n_small"]
    for grp, (d, n, a) in r["worst"].items():
        assert d < flint.arb("1e-90"), (grp, n, d.str(5))


@pytest.mark.slow
def test_rounding_to_53_bits_would_fail_the_two_routes():
    """The planted error of this file: sigma's singular parts rounded to 53 bits, as before run 55, break route A = B."""
    basis = c2.small_1s2p_basis("Do")
    f0 = _f0()
    Z = to_fmpq(2)
    E0 = -Z * Z / 2 - Z * Z / 8
    with mp.workdps(15):
        parts = sub.h_source_parts("Do", basis, [odd.tplus_source("Do", f0, "vel")], 2, 0, True, sub.Integrator())
        rounded = [[(ex, +sg, ns) for ex, sg, ns in row] for row in parts]      # what the old code kept
    _, S = odd.fast_matrices("Do", basis, Z, lam=0)
    c = S.solve(odd.source_matrix("Do", basis, [f0], "len"))
    terms = [(c[m, 0], basis[m]) for m in range(len(basis)) if c[m, 0] != 0]
    ket = c2.h_minus_e_ket("Do", terms, Z, 0, E0)
    integ = sub.Integrator()
    Bv = odd.source_matrix("Do", basis, [f0], "vel")
    worst_full, worst_rounded = mp.mpf(0), mp.mpf(0)
    with mp.workdps(200):
        for n, (kn, phi) in enumerate(basis):
            ex, sg, ns = integ.integrate(sub.pair_terms("Do", c2.h_minus_e_first_half("Do", kn, phi, Z, 0, E0), ket))
            assert E0 * Bv[n, 0] - parts[n][0][0] == ex          # the exact parts agree exactly
            worst_full = max(worst_full, abs(-parts[n][0][1] - sg))
            worst_rounded = max(worst_rounded, abs(-rounded[n][0][1] - sg))
    assert worst_full < mp.mpf(10) ** -150
    assert worst_rounded > mp.mpf(10) ** -20


@pytest.mark.parametrize("channel", ["Do"])
def test_s2_on_rung_2560_with_c_up_to_2(channel):
    r = c2.c1(channel, rungs=("2560",), verbose=False)
    assert r == {1: True, 0: True}


def test_h_minus_e_s_positive_definite_with_rung_2560_c2():
    r = c2.c3("Do", rungs=("640", "2560"), lam_values=(1,), verbose=False)
    assert r and all(r.values())


def test_ldl_detects_an_indefinite_matrix():
    flint.ctx.prec = 200
    M = flint.arb_mat([[2, 1], [1, -1]])
    ok, _ = c2.ldl_pivots_positive(M)
    assert ok == 1
    ok, _ = c2.ldl_pivots_positive(flint.arb_mat([[2, 1], [1, 3]]))
    assert ok is True
