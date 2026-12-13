"""Tests for check C1, part 1 (helium/checks/c1/c1_lambda.py): lambda and 1/eps bookkeeping."""
import importlib.util
import os
import re

import pytest
import sympy as sp

HERE = os.path.dirname(__file__)
PATH = os.path.join(HERE, "..", "helium", "checks", "c1", "c1_lambda.py")
spec = importlib.util.spec_from_file_location("c1_lambda", PATH)
c1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c1)
R = sp.Rational


def test_fourier_constants():
    assert sp.simplify(c1.ft_power(-2) - 1 / (4 * sp.pi)) == 0
    assert sp.simplify(c1.ft_power(1) + 1 / sp.pi**2) == 0
    assert sp.simplify(c1.ft_power(-4) + 1 / (8 * sp.pi)) == 0


def test_subtraction_bracket():
    ok, _ = c1.check_subtraction_bracket()
    assert ok


def test_poles_D1_D2_cancel_D3_needs_three_halves():
    p = c1.check_poles()
    assert p["D1"]["sum"] == 0 and p["D2"]["sum"] == 0
    assert p["D3"]["sum"] == R(-4, 3)            # as printed
    for name in ("D1", "D2"):
        assert p[name]["C"] == p[name]["-2*high"]
    h = c1.d3_three_halves_hypothesis()
    assert h["pole_sum_with_3/2"] == 0
    assert h["C3_vs_-2aH_with_3/2"][0] == h["C3_vs_-2aH_with_3/2"][1]
    assert h["final_minus_parts_with_3/2"] == 0
    assert h["final_minus_parts_as_printed"] != 0


def test_ln2_lambda():
    assert sp.simplify(c1.ln2_lambda_coefficient() + 1 / sp.pi) == 0
    assert c1.hydrogen_ln2_check() == -1
    _, dl = c1.hydrogen_full_lambda_cancellation()
    assert dl == 0
    assert c1.he_plus_PYP21_cutoff_independence() == 0


def test_identities():
    assert c1.tensor_identity_D2()
    ok, _ = c1.schroedinger_rewrite_PmPq()
    assert ok
    assert c1.fourier_b12() == (R(11, 3), 1 / (8 * sp.pi))
    assert sp.simplify(c1.fourier_b3() + 1 / (4 * sp.pi)) == 0
    assert c1.triplet_PmP2() == (-2, 2)


def test_bethe_part_matches_and_cancels():
    eb_ypp = c1.E_bethe_lambda_from_YPP18()
    eb_pyp = c1.E_bethe_lambda_PYP21r()
    assert c1.drop_pure_delta(eb_ypp - eb_pyp) == 0
    assert c1.apply_Z2r14_identity(c1.E_lambda_sum_PYP21r() + eb_pyp) == 0


def test_rad_and_exch_chain():
    assert c1.to_coordinate(c1.E_rad_lambda_from_sources() - c1.E_rad_lambda_D1()) == 0
    assert c1.to_coordinate(c1.E_exch_lambda_PYP20() - c1.E_exch_lambda_PYP21r()) == 0
    lhs = c1.to_coordinate(c1.E_rad_lambda_D1() + c1.E_exch_lambda_PYP21r())
    assert sp.expand(lhs - c1.E_lambda_sum_PYP21r()) == 0


def test_se_explicit_poles_cancel():
    low, mid, high, total = c1.se_explicit_poles()
    assert total == 0
    assert low != 0 and mid != 0 and high != 0
    # the q structure needs all three regions: -4/3 + 2/3 + 2/3 (times pi)
    assert (low.coeff(c1.qabs), mid.coeff(c1.qabs), high.coeff(c1.qabs)) == (
        -R(4, 3) * sp.pi, R(2, 3) * sp.pi, R(2, 3) * sp.pi)


def test_exch_explicit_poles_cancel():
    low, mid, high, total = c1.exch_explicit_poles()
    assert total == 0
    # every structure that has a pole somewhere is cancelled, and each region contributes
    for sym, _ in c1.EXCH_STRUCTS:
        assert low.coeff(sym) + mid.coeff(sym) + high.coeff(sym) == 0
    assert high.coeff(c1.sq2) == R(11, 72) and mid.coeff(c1.sq2) == -R(1, 24)
    # as printed, H_M^3ph lacks pi on q and (1<->2) on the nuclear terms: a remainder is left
    printed = c1.exch_explicit_poles(as_printed=True)[3]
    assert printed.coeff(c1.qabs) == R(3, 5) * sp.pi - R(3, 5)
    assert printed.coeff(c1.B1) == -R(8, 15) and printed.coeff(c1.B3) == -R(7, 15)
    # H_1 + H_{4,3} (each with pi and (1<->2)) give H_M^3ph's poles; the scattering form of H_M
    # differs from eq. 2phM only by the ((P1-P2).q)^2/q^2 term
    h3, scat = c1.exch_middle_pieces_poles()
    two_ph = mid - (R(-3, 5) * sp.pi * c1.qabs + R(14, 15) * c1.B3 + R(16, 15) * c1.B1 - R(4, 15) * c1.B2)
    assert sp.expand(h3 - (mid - two_ph)) == 0
    assert sp.expand(scat - two_ph) == -R(2, 3) * c1.PmPq


def test_exch_total_one_cutoff_normalization():
    pairs, diff = c1.exch_total_cutoff_pairing()
    assert len(pairs) == 8
    assert all(sp.simplify(a + b) == 0 for a, b in pairs.values())
    assert diff == 0


def end_to_end(exch):
    full = c1.to_coordinate(c1.E_rad_lambda_from_sources() + exch) + c1.drop_pure_delta(c1.E_bethe_lambda_from_YPP18())
    return c1.drop_pure_delta(c1.apply_Z2r14_identity(full))


def test_end_to_end_zero_and_sensitive():
    assert end_to_end(c1.E_exch_lambda_PYP20()) == 0
    # a changed transcription must be caught: b1/b2 coefficient 8/15 -> 7/15 leaves a
    # Z delta(r1)/r2 (and T) remainder; a changed q coefficient leaves 1/r^4
    bad = c1.E_exch_lambda_PYP20() - R(1, 15) * c1.B12
    rem = end_to_end(bad)
    assert rem != 0 and rem.coeff(c1.dr2) != 0
    bad2 = c1.E_exch_lambda_PYP20() + R(1, 15) * sp.pi * c1.qabs
    assert end_to_end(bad2).coeff(c1.r4) != 0


def test_output_file_matches_script():
    out = os.path.join(HERE, "..", "helium", "checks", "c1", "c1_lambda_output.txt")
    text = open(out, encoding="utf-8").read()
    m = re.search(r"\[provenance\] (\d+) of (\d+) cited LaTeX fragments found", text)
    assert m and m.group(1) == m.group(2) == str(len(c1.CITES))
    body = c1.main([])
    # the committed output was made with --sources; compare the parts that do not need them
    assert body.split("[1] ", 1)[1] == text.split("[1] ", 1)[1].rstrip("\n")


@pytest.mark.skipif(not os.path.isdir(os.environ.get("C1_SOURCES", "/nonexistent")),
                    reason="arXiv LaTeX sources not on disk (set C1_SOURCES)")
def test_provenance():
    found, total, missing = c1.check_provenance(os.environ["C1_SOURCES"])
    assert found == total and not missing
