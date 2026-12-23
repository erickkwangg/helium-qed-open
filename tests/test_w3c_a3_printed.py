"""W3c run 18: YPP18 appendix C's printed A3 on helium 2³S, and psi's own A3 from the rows (NOTES.md section 28).

helium/checks/w3c/he_a3_printed.py (the three terms run 17 left out, by H3's quadrature, and the e-e-off product test),
he_pl3_reach.py (the subtracted rows on ladders of longer reach; its stored output) and he_pl3_tail.py (fits of A3 and
D3 to the stored rows). About 30 to 40 s, so marked slow. No integral over k, no value of E_L3.
"""
import os
import sys

import mpmath as mp
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_a3_printed as AP  # noqa: E402
import he_pl3_tail as TL  # noqa: E402

hp = AP.hp

pytestmark = pytest.mark.slow           # about 30 to 40 s

REACH = os.path.join(W3C, "he_pl3_reach_output.txt")


@pytest.fixture(autouse=True)
def _restore():
    """he_a3_printed points he_pl2.quad_I at run 17's closed form and sets mp.dps; put both back afterwards, so that no
    later test in the same process sees them (the kind of shared-process effect behind the CI failure run 17 fixed)."""
    saved_q, saved_dps = hp.quad_I, mp.mp.dps
    yield
    hp.quad_I = saved_q
    mp.mp.dps = saved_dps


def test_product_state_fixes_where_the_tenth_goes():
    """With the e-e interaction off, on 1s2s (Z = 2), A3 is exactly -3 Z^4 - (33/80) Z^4 = -54.6. The printed terms of
    zeroth order in the e-e coupling give it to quadrature accuracy only with the 1/10 on the two-electron terms and not
    on -(4/5)(E - V)^2 - 2 pi Z delta; as printed (1/10 on all) or all at face value they miss by about 49 and 4.3."""
    parts, tot, exact = AP.product_test(8)
    one = parts["-(4/5)<(E-V)^2>"] + parts["-2 pi Z <delta>"]
    two = tot - one
    assert abs(exact - mp.mpf("-54.6")) < mp.mpf(10) ** -30
    assert abs(one + two / 10 - exact) < 1e-7
    assert abs(tot - exact) > 4
    assert abs(tot / 10 - exact) > 40
    assert abs(parts["(i)"]) < 1e-6 and abs(parts["(ii), Z part"]) < 1e-6


def test_quadrature_against_exact_on_a_small_psi():
    """omega_psi 3, quadrature order 8: the norm, <1/r^2> and <1/r1^2> against he_pl2's exact integrals, and the
    conditionally convergent (iii) against its exact route by parts."""
    mp.mp.dps = hp.DPS
    basis, xs, E = hp.solve_psi(3)
    psi, _, _, _ = hp.psi_functions(basis, xs)
    ex = AP.exact_checks(psi, E)
    q = AP.quad_terms(psi, 8)
    assert abs(q["norm"] / (float(ex["N"]) * mp.pi ** 2) - 1) < 1e-7
    assert abs(q["rm2"] - float(ex["rm2"])) < 1e-8
    assert abs(q["r1m2"] - float(ex["r1m2"])) < 1e-6
    assert abs(q["iii"] - float(ex["iii"])) < 1e-6


def test_stored_reach_rows():
    """The stored rows: on the nested ladders dense, ext, densex the T part of A3_N only grows in size, the steps of A3_N
    halve as kappa_max doubles (error about c / kappa_max), and below k = 4096 the rows agree to 1e-5."""
    import re
    blocks, a3 = TL.blocks(REACH), {}
    for line in open(REACH, encoding="utf-8"):
        m = re.match(r"omega_psi (\d+) .* ladder (\w+) ", line)
        if m:
            key = (int(m.group(1)), m.group(2))
        m = re.match(r"\s+basis A3_N (\S+)\s+\(T part (\S+), W part (\S+)\)", line)
        if m:
            a3[key] = tuple(float(x) for x in m.groups())
    d, e, x = a3[(5, "dense")], a3[(5, "ext")], a3[(5, "densex")]
    assert d[1] > e[1] > x[1]
    ratio = (x[0] - e[0]) / (e[0] - d[0])
    assert 0.45 < ratio < 0.55
    for k in (1, 4, 16, 64, 256, 1024, 4096):
        vals = [blocks[(5, lad)][k] for lad in ("dense", "ext", "densex")]
        assert max(vals) - min(vals) < 1e-5 * max(1, abs(vals[0]))


def test_tail_fit_on_stored_rows():
    """he_pl3_tail's fits on the stored densex rows, with psi's own B3 and C3 (4 pi <delta(r1) + delta(r2)> =
    33.1848972891 and rho = 1.84075e-4 at omega_psi 5, from he_pl3_sub_output.txt and he_d2_output.txt): A3 is flat to
    1e-4 over the windows from k = 1024 to 46341 and lies within 4e-3 of the basis limit extrapolated in 1/kappa_max."""
    mp.mp.dps = 30
    rows = TL.blocks(REACH)[(5, "densex")]
    d4, rho = mp.mpf("33.1848972891"), mp.mpf("1.84075e-4")
    B, C = 2 * mp.sqrt(2) * 4 * d4 * (1 + rho), -16 * d4 * (1 + rho)
    vals = [TL.fit(rows, w, B, C)[0] for w in TL.WINDOWS[4:10]]
    assert max(vals) - min(vals) < 1e-4
    ext_limit = 2 * (-49.7673873247) - (-49.7623922493)        # 2 A3_N(densex) - A3_N(ext), the stored values
    assert abs(float(vals[0]) - ext_limit) < 4e-3
