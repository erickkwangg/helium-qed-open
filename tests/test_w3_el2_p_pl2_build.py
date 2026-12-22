"""W3 run 14: the production driver helium/w3/el2_p_pl2.py end to end on a tiny basis (with check 3), and its
estimator against rule E2a's on a stored 2^3S row. No value of E_L2 of 2^3P is formed and nothing is compared
with a published number."""
import argparse
import json
import pathlib
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
sys.path.insert(0, str(W3))
import el2_p_pl2 as m  # noqa: E402


@pytest.fixture(scope="module")
def tiny():
    args = argparse.Namespace(omega_s=4, omega=2, steep_omega=None, rungs=["5", "40"], amax=1, cplus=0, cross=False,
                              spectator=[], omega_family=[], order=6, workers=1, check3_prec=256, out=None)
    return m.build(args)


def test_tiny_row_passes_its_three_checks(tiny):
    c1, c2, c3 = m.checks(tiny)
    assert c1 < 1e-8 and c2 < 1e-6
    assert c3 < 1e-10                        # the double-precision spectrum against 256-bit solves of J(k)
    for part in tiny["families"].values():
        assert len(part["check3_J_spectrum_minus_solve_relative"]) == 3 and part["orthonormality"] < 1e-60


def test_tiny_row_has_the_structure_of_a_3P_reference_state(tiny):
    fam = tiny["families"]
    # the 2^3S state lies below 2^3P: one negative omega, in the 3S^e family; 2p^2 3P^e and 3^3D lie above
    assert sum(o < 0 for o in fam["S"]["omegas"]) == 1 and fam["S"]["lowest_omega"] == pytest.approx(-0.0421, abs=5e-4)
    assert fam["Pe"]["lowest_omega"] == pytest.approx(1.42, abs=0.02)
    assert fam["D"]["lowest_omega"] == pytest.approx(0.078, abs=0.003)
    # sum rules of the exact dipole vector on this small family (loose: the family is tiny)
    assert tiny["trk"] == pytest.approx(2, abs=2e-3)
    assert tiny["sum_w"] < tiny["channel_norms"]["P2"] and tiny["sum_w"] == pytest.approx(tiny["channel_norms"]["P2"], rel=5e-3)
    for k in fam:                              # each family's closure lies below the direct norm of its channel
        assert fam[k]["sum_w"] < tiny["channel_norms"][k] * (1 + 1e-9)
    assert tiny["closure_ab"] < tiny["A2_own"]
    # the stored grid values are the reading function's
    assert m.kp(tiny, tiny["kgrid"]) == pytest.approx(tiny["k_PL2"], rel=1e-13)
    # at small k the pole of the 2^3S state shows: k P_L2 is finite on the grid and its integral is a principal value
    assert np.all(np.isfinite(tiny["k_PL2"]))
    assert np.isfinite(m.low_integral(tiny, 1000.0))


def test_estimator_is_rule_E2a_on_a_stored_2S_row():
    """e0 on a 2^3S row rewritten as a one-family row (all poles positive, c_f = 3) is el2_rule.e0: the same
    prefactor, bracket, rho and He+ tail. Rule E2a's value agreed with the published E_L2 of 2^3S (run 3)."""
    import el2_rule
    row = json.loads((W3 / "el2_pl2_rows" / "S8_P4.json").read_text())
    c, _ = el2_rule.load_constants()
    # 2^3S: P_N = -(3/s) sum alpha beta/(omega + k); here P_N = -sum alpha' beta/(9 s (omega + k))
    as_family = {"s": row["s"], "A2_own": c["A2"],
                 "families": {"S": {"omegas": row["omegas"], "alpha": [27 * a for a in row["alpha"]], "beta": row["beta"]}}}
    K = 300
    assert m.low_integral(as_family, K) == pytest.approx(__import__("el2_pl2").low_integral(row, K), rel=1e-12)
    assert m.bracket(c, K) == pytest.approx(__import__("el2_pl2").bracket(c, K), rel=1e-15)
    assert m.e0(as_family, K, c) == pytest.approx(el2_rule.e0(row, K, c), rel=1e-12)
    assert m.e0(as_family, K, c, own_a2=True) == pytest.approx(el2_rule.e0(row, K, c), rel=1e-12)
    moved = dict(as_family, A2_own=c["A2"] + 1e-3)
    assert m.e0(moved, K, c, own_a2=True) - m.e0(as_family, K, c) == pytest.approx(-m.PREF * 1e-3 * K, rel=1e-9)


def test_tail_model_of_23P_is_the_scaled_one_electron_one():
    """B_2 and C_2 of 2^3P are multiples of one expectation value, so their ratio is that of He+(1s), and
    rho = B_2(2^3P)/B_2(He+ 1s) removes both terms from k P_L2 - rho k P_L2(He+). (Slow only because the
    one-electron constants are derived in SymPy.)"""
    import el2_tail
    c, _ = m.constants()
    h = el2_tail.hydrogen_constants()
    assert c["B2"] / c["C2"] == pytest.approx(h["B"] / h["C"], rel=1e-12)
    assert 0.95 < el2_tail.rho(c["B2"]) < 1.0            # the 2p electron adds almost no density at the nucleus
