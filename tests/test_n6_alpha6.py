"""Tests for N6 step 2, the alpha^6 comparison for classes T and CT (helium/derivation/n6/n6_alpha6.py).

Exploratory (DEVIATIONS.md D-010).  They check the kernel algebra again, the committed numbers for
consistency, and recompute one point of the radial profile (2^3S, Omega = 6) by a finer quadrature.
"""
import json
import math
import os
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
N6 = os.path.join(ROOT, "helium", "derivation", "n6")
sys.path.insert(0, N6)
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))


@pytest.fixture(scope="module")
def data():
    return json.load(open(os.path.join(N6, "n6_alpha6.json")))


def test_kernel_algebra():
    import n6_alpha6
    n6_alpha6.kernel_check()


def test_committed_numbers(data):
    for name in ("2^3S", "2^3P"):
        rec = data[name]
        assert abs(rec["norm_rel_err"]) < 1e-9
        # Q23 = <p1 r^-2 p1> against H5's value (same wave functions, larger basis) and PYP21's printed one
        assert abs(rec["Q23"] - rec["Q23_reference"]["h5"]) < 5e-6
        assert abs(rec["Q23"] - float(rec["Q23_reference"]["pyp21"])) < 5e-6
        # the two quadratures agree
        sq = rec["second_quadrature"]
        assert abs(sq["norm"] - 1) < 1e-10
        assert abs(sq["T6_core_current"] - rec["T6_core_current"]) < 2e-5
        assert abs(sq["T6_outer_current"] - rec["T6_outer_current"]) < 2e-5
        # the core-current density tends to N1's model at large distance, from above, like 0.19/R^2
        prof = {row["R"]: row for row in rec["profile"]}
        ratios = [prof[R]["core_current"] / prof[R]["model"] for R in (2.0, 3.0, 4.0, 6.0, 10.0)]
        assert ratios == sorted(ratios, reverse=True) and all(r > 1 for r in ratios)
        assert abs(ratios[-1] - 1) < 0.0025
        for R in (6.0, 8.0, 10.0):
            excess = (prof[R]["core_current"] / prof[R]["model"] - 1) * R**2
            assert 0.17 < excess < 0.21
        # in the overlap region the two differ by much more
        assert prof[1.0]["core_current"] / prof[1.0]["model"] > 1.05
    assert abs(data["2^3S"]["T6_core_current"] - 0.10988) < 2e-5
    assert abs(data["2^3S"]["T6_model_exact"] - 0.10093) < 2e-5


def test_class_ct_numbers(data):
    """Class CT at alpha^6: the operator (Z/4)(r1/r1^3 - r2/r2^3).r/r^2 = (Z/2) Q19 against N1's model, by distance."""
    Z = 2
    for name in ("2^3S", "2^3P"):
        rec = data[name]
        # the radial quadrature reproduces Q19: H5's value (larger basis) and PYP21's printed one
        assert abs(rec["Q19_from_CT"] - rec["Q19_reference"]["h5"]) < 5e-6
        assert abs(rec["Q19_from_CT"] - float(rec["Q19_reference"]["pyp21"])) < 5e-6
        assert abs(rec["CT6_core_force"] + rec["CT6_outer_force"] - Z / 2 * rec["Q19_from_CT"]) < 1e-12
        # N1's class CT is a third of its class T
        assert abs(rec["CT6_model_exact"] - rec["T6_model_exact"] / 3) < 1e-12
        # large distance: nearer/model -> 1 + 3/(Z^2 R) and farther/model -> 3/(Z R) (kernel_check derives both)
        for row in rec["profile"]:
            R = row["R"]
            if R < 6.0:
                continue
            near = (row["ct_core_force"] / row["ct_model"] - 1) * R
            far = row["ct_outer_force"] / row["ct_model"] * R
            assert abs(near - 3 / Z**2) < 0.09, (name, R, near)
            assert abs(far - 3 / Z) < 0.12, (name, R, far)
    assert abs(data["2^3S"]["CT6_core_force"] - 0.03820) < 2e-5
    assert abs(data["2^3S"]["CT6_model_exact"] - 0.03364) < 2e-5


def test_recompute_profile_point():
    import n6_alpha6
    from quadrature import Evaluator
    from states import solve_state
    st = solve_state("2^3S", 6)
    ev = Evaluator(st.float_coefficients())
    norm = 2 * math.pi**2 * float(st.s.mid())
    a = [v / norm for v in n6_alpha6.radial_profile(ev, st.sym, 4.0)]
    b = [v / norm for v in n6_alpha6.radial_profile(ev, st.sym, 4.0, n1=14, n12=14)]
    assert all(abs(x - y) < 1e-8 * max(1.0, abs(x)) for x, y in zip(a, b))
    g = st._delta_r1_function()
    model = g.value(4.0)**2 / (2 * float(st.s.mid()))
    assert abs(a[0] / model - 1.013) < 0.003
