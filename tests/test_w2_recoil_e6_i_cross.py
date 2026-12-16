"""Task R3 (W2), run 20: the regularizing functions, the sums and the rule of E_i
(helium/w2/recoil_e6_i_cross.py, recoil_e6_i_value.py). All numbers are estimates; the tests of the
stored rows only check that the stored files and the rule belong together. No test compares a
number of ours with a published one."""
import json
import pathlib
import sys
from fractions import Fraction

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
import recoil_e6_i_cross as rc  # noqa: E402
import recoil_e6_i_value as rv  # noqa: E402


def test_third_function_is_the_one_of_run_8():
    """u_3 and H u_3 of this module are ea_pointwise.third_term_terms (run 8), term by term."""
    import ea_pointwise as eap

    reg = rc.regularizer_terms()["three"]
    u, hu = eap.third_term_terms()
    assert dict((t[1:], t[0]) for t in reg["u"]) == dict((t[1:], t[0]) for t in u)
    assert dict((t[1:], t[0]) for t in reg["Hu"]) == dict((t[1:], t[0]) for t in hu)


def test_factors_of_the_perturbed_state():
    assert rc.log_coefficient(2, 0) == 2 and rc.ee_coefficient(0, 0) == rc.MU_R == -0.25
    # the S-wave term of D_R phi at a nucleus is [-Z^2/2 + Z^2/(4 (1 + t))]/r1^2, and -(1 + t)/2 times
    # the Laplacian of lam ln r1 is -(1 + t) lam/(2 r1^2)
    for t in (0.0, 0.2, -0.1):
        assert abs(-(1 + t) * rc.log_coefficient(2, t) / 2 - (-2 + 1 / (1 + t))) < 1e-15
    # where the electrons meet: 2 (1 + t - kappa) mu = -1/(2 (1 + t - kappa))
    for t, kappa in ((0.2, 0.0), (0.0, 0.2), (0.0, -0.01)):
        assert abs(2 * (1 + t - kappa) * rc.ee_coefficient(t, kappa) + 0.5 / (1 + t - kappa)) < 1e-15


def test_stored_cancellation_at_the_singular_points():
    """recoil_e6_i_cross_singular.json (Omega = 6): each function minus its g has lost its term of order
    1/r1^2 at a nucleus and 1/r12^3 where the electrons meet, up to the errors of the trial state."""
    data = json.loads((W2 / "recoil_e6_i_cross_singular.json").read_text())
    near = [row for row in data["nucleus"] if row["r1"] == 1e-4]
    assert len(near) == 3
    for row in near:
        assert abs(row["d^2 D_R/psi"]) > 0.97                      # -Z^2/4 = -1, and a term linear in the direction
        for name in ("D_R", "D_d", "b", "Y"):
            assert abs(row[f"d^2 ({name} - g)/psi"]) < 1e-3
        if row["cos"] != 0:
            assert abs(row["d^2 D_d/psi"]) > 0.09 and abs(row["d^2 Y/psi"]) > 0.047 and abs(row["d^2 b/psi"]) > 0.044
    # what is left is the cusp error s0 = (Z/2)(c10 + Z c00) of the trial state: -s0/2 in D_R, -s0 in the
    # bracket, -(3/2) c s0 in D_d (from Z r1hat.r2hat psi in u_lead); a term of order 1/r1 comes on top
    by_cos = {row["cos"]: row for row in near}
    s0 = -by_cos[0.0]["d^2 (b - g)/psi"]
    assert 2e-4 < s0 < 4e-4
    assert abs(by_cos[1.0]["d^2 (D_d - g)/psi"] - by_cos[-1.0]["d^2 (D_d - g)/psi"] + 3 * s0) < 1.5e-4
    meet = [row for row in data["coalescence"] if row["r12"] == 1e-4]
    assert len(meet) == 2
    for row in meet:
        assert abs(row["d^3 D_d/psi"]) < 1e-6                       # D_d psi has no 1/r12^3 term
        assert abs(row["d^3 Y/psi"] + 3 * row["d^3 D_R/psi"]) < 5e-4          # Y: -3 times that of D_R
        assert abs(row["d^3 (Y - g)/psi"] + 3 * row["d^3 (D_R - g)/psi"]) < 5e-4
        assert abs(row["d^3 (D_R - g)/psi"]) < 6e-3 and abs(row["d^3 (Y - g)/psi"]) < 2e-2
        assert abs(row["d^3 (b - g)/psi"] + row["d^3 (Y - g)/psi"]) < 1e-6


@pytest.mark.slow                                                    # 30 s: four states of Omega = 6
@pytest.mark.parametrize("t, kappa", [(Fraction(1, 20), 0), (0, Fraction(1, 20))])
def test_wrong_factors_fail_the_cancellation(t, kappa):
    """For the state of (1 + t) T + V + kappa p1.p2 the regularizing function of D_R needs the factors
    of the module docstring; with one power of 1 + t (or 1 + t - kappa) everywhere, as runs 17 and 18
    used for operators whose singular terms do not depend on a cusp, the cancellation fails by a known
    amount. (At t = 1/5 the bases of Omega = 4 and 6 no longer follow the stretched state: its cusp
    comes out as -1.23 and -2.05 where -5/3 is right, so the test uses 1/20.)"""
    kwargs = dict(t=t, kappa=kappa, radii=(1e-4,), cosines=(1.0, -1.0))
    right = rc.singular_points(6, **kwargs)
    wrong = rc.singular_points(6, powers=(1, 1, 1), **kwargs)
    scale = 1 + float(t) - float(kappa)
    for good, bad in zip(right["nucleus"], wrong["nucleus"]):
        assert abs(good["d^2 (D_R - g)/psi"]) < 1e-3
        # -Z^2/2 + Z^2/(4 (1 + t)) against -Z^2/4: a rest of -(Z^2/4) t/(1 + t); none for kappa
        assert abs(bad["d^2 (D_R - g)/psi"] - good["d^2 (D_R - g)/psi"] + float(t) / (1 + float(t))) < 1e-6
    for good, bad in zip(right["coalescence"], wrong["coalescence"]):
        assert abs(good["d^3 (D_R - g)/psi"]) < 6e-3
        # the term is -1/(2 scale) psi/r12^3; one power gives -1/2
        assert abs(bad["d^3 (D_R - g)/psi"] - good["d^3 (D_R - g)/psi"] - (0.5 - 0.5 / scale)) < 1e-6


@pytest.mark.slow
def test_a_trial_point_regenerates():
    """The stored trial point of Omega = 4, order 6 (the whole code path: state, functions at the points,
    vectors, reduced resolvent, the four forms of each cross sum)."""
    stored = json.loads((W2 / "recoil_e6_i_trial_run20.json").read_text())["points"]["o4_n6_rest"]
    row = rc.point(4, n=6, log=lambda *_: None)
    for key in ("N_plain", "N_transformed", "X_d_both", "X_b_both", "X_Y_plain", "X_Y_right", "X_Y_left", "X_Y_both"):
        assert abs(row[key] - stored[key]) < 1e-9, key
    assert abs(row["norm_ratio"] - 1) < 1e-8 and row["ortho_check"] < 1e-20
    # the three transformed forms of X_Y are one number for the exact state; at Omega = 4 they agree to 6e-3,
    # where the plain form is 2.3e-2 away
    assert abs(row["X_Y_right"] - row["X_Y_both"]) < 1e-3 and abs(row["X_Y_left"] - row["X_Y_both"]) < 6e-3
    assert abs(row["X_Y_plain"] - row["X_Y_both"]) > 2e-2


def test_trial_points_show_the_stretching_law():
    """Stored trial points (Omega = 6, order 6): the derivative of N under H + t T by differences
    against the law -E'_A - X_b (NOTES.md 25e), a known answer for the perturbed sums and for the
    cross-sum code. The transformed sums obey it to 3.4e-4; the plain ones miss it by 9 %."""
    p = json.loads((W2 / "recoil_e6_i_trial_run20.json").read_text())["points"]
    rest = p["o6_n6_rest"]
    numeric = (p["o6_n6_t1"]["N_transformed"] - p["o6_n6_t-1"]["N_transformed"]) / 0.002
    law = -rest["N_transformed"] - rest["X_b_both"]
    assert abs(numeric / law - 1) < 4e-4
    numeric_plain = (p["o6_n6_t1"]["N_plain"] - p["o6_n6_t-1"]["N_plain"]) / 0.002
    assert abs(numeric_plain / (-rest["N_plain"] - rest["X_b_plain"]) - 1) > 0.05


def test_rule_needs_every_point():
    out = rv.apply_rule({}, {}, -17.0, 1e-6, -2.0, -17.0)
    assert out["value"] is None and len(out["missing"]) == len(rv.POINTS) + len(rv.NOISE) + 2
