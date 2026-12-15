"""Tests for N6 step 2, class CT at alpha^6 completed (helium/derivation/n6/n6_alpha6_ct.py).

Exploratory (DEVIATIONS.md D-010).  They run the exact part again, check the committed numbers for consistency
(against the tabulated Q9, Q19, Q20 and against run 2's two pieces), and recompute one point of the radial
profile (2^3S, Omega = 6) by a finer quadrature.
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

Z = 2


@pytest.fixture(scope="module")
def data():
    return json.load(open(os.path.join(N6, "n6_alpha6_ct.json")))


def test_exact_part():
    """The four pieces add up to -(1/8) grad_a V . K . grad_b V; the large-distance form is Z^2/(12 R^2)."""
    import n6_alpha6_ct
    res = n6_alpha6_ct.part_a()
    assert res["leading_large_R"] == "Z^2/(12 R^2)"
    assert res["pieces_identity_points"] == 3


def test_totals_against_tabulated_values(data):
    for name in ("2^3S", "2^3P"):
        rec = data[name]
        refs = rec["references"]
        assert abs(rec["norm_rel_err"]) < 1e-10
        # the radial quadrature reproduces the three tabulated expectation values:
        # our own larger-basis values (H5: Q19, Q20; H3: Q9) and PYP21 Table 4 as printed
        assert abs(rec["Q19"] - refs["h5"]["Q19"]) < 5e-7
        assert abs(rec["Q20"] - refs["h5"]["Q20"]) < 5e-7
        assert abs(rec["Q9"] - refs["h3"]["Q9"]) < 5e-7
        for q in ("Q9", "Q19", "Q20"):
            assert abs(rec[q] - float(refs["pyp21"][q])) < 2e-6, (name, q)
        p = rec["pieces"]
        whole = p["near"] + p["far"] + p["nn"] + p["ee"]
        assert abs(whole - rec["whole_first_term"]) < 1e-14
        assert abs(whole - (Z / 2 * rec["Q19"] - Z**2 / 8 * rec["Q20"] - rec["Q9"] / 4)) < 1e-12
        assert abs(whole - rec["whole_first_term_from_tabulated"]) < 5e-7
        # N1's model: the contact-weight value and the integral of its profile agree
        assert abs(rec["model_exact"] - rec["model_from_profile"]) < 2e-6
    assert abs(data["2^3S"]["whole_first_term"] - 0.03138) < 1e-5
    assert abs(data["2^3P"]["whole_first_term"] - 0.01820) < 1e-5
    assert abs(data["2^3S"]["model_exact"] - 0.03364) < 1e-5
    assert abs(data["2^3P"]["model_exact"] - 0.03406) < 1e-5


def test_same_pieces_as_run_2(data):
    """The two pieces run 2 evaluated (n6_alpha6.json) come out the same here, totals and profile."""
    old = json.load(open(os.path.join(N6, "n6_alpha6.json")))
    for name in ("2^3S", "2^3P"):
        rec, o = data[name], old[name]
        assert abs(rec["pieces"]["near"] - o["CT6_core_force"]) < 1e-9
        assert abs(rec["pieces"]["far"] - o["CT6_outer_force"]) < 1e-9
        orow = {row["R"]: row for row in o["profile"]}
        for row in rec["profile"]:
            assert abs(row["near"] - orow[row["R"]]["ct_core_force"]) < 1e-10
            assert abs(row["far"] - orow[row["R"]]["ct_outer_force"]) < 1e-10
            assert abs(row["model"] - orow[row["R"]]["ct_model"]) < 1e-12


def test_whole_term_tends_to_the_model(data):
    """The 1/R^3 tails of the single pieces cancel: the whole term approaches N1's class CT like 1 - c/R^2."""
    for name in ("2^3S", "2^3P"):
        prof = {row["R"]: row for row in data[name]["profile"]}
        ratios = [prof[R]["whole_over_model"] for R in (4.0, 5.0, 6.0, 8.0, 10.0, 14.0)]
        assert ratios == sorted(ratios) and all(r < 1 for r in ratios)
        assert abs(prof[10.0]["whole_over_model"] - 1) < 0.005
        assert abs(prof[14.0]["whole_over_model"] - 1) < 0.0025
        for R in (6.0, 8.0, 10.0):
            c = (prof[R]["whole_over_model"] - 1) * R**2
            assert -0.50 < c < -0.33, (name, R, c)
            # the single pieces do not: nearer/model - 1 falls only like 1/R
            assert (prof[R]["near_over_model"] - 1) * R > 0.6
    # in the overlap region the published operator and the model differ, strongly for 2^3P
    s, p = ({row["R"]: row for row in data[n]["profile"]} for n in ("2^3S", "2^3P"))
    assert 0.93 < s[2.0]["whole_over_model"] < 0.96 and 0.65 < s[1.0]["whole_over_model"] < 0.75
    assert 0.5 < p[2.0]["whole_over_model"] < 0.62 and p[1.0]["whole_over_model"] < 0
    # the sizing for the remainder stays far below the model uncertainty of 0.10 alpha^7 m
    for name in ("2^3S", "2^3P"):
        assert all(0 < v < 0.02 for v in data[name]["sizing_for_remainder_alpha7m"].values())


def test_recompute_profile_point():
    import n6_alpha6_ct
    from quadrature import Evaluator
    from states import solve_state
    st = solve_state("2^3S", 6)
    ev = Evaluator(st.float_coefficients())
    norm = 2 * math.pi**2 * float(st.s.mid())
    a = {k: v / norm for k, v in n6_alpha6_ct.ct_profile(ev, st.sym, 4.0).items()}
    b = {k: v / norm for k, v in n6_alpha6_ct.ct_profile(ev, st.sym, 4.0, n1=14, n12=14).items()}
    assert all(abs(a[k] - b[k]) < 1e-8 * max(1.0, abs(a[k])) for k in a)
    g = st._delta_r1_function()
    model = g.value(4.0)**2 / (Z * float(st.s.mid())) / 3
    whole = a["near"] + a["far"] + a["nn"] + a["ee"]
    assert abs(whole / model - 0.982) < 0.004
