"""Tests for N6 run 4, the two sum rules derived in code (helium/derivation/n6/n6_sumrules.py).

Exploratory (DEVIATIONS.md D-010).  They run every exact part again (about 10 seconds) and check the committed output.
"""
import json
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
N6 = os.path.join(ROOT, "helium", "derivation", "n6")
sys.path.insert(0, N6)

import n6_sumrules as sr  # noqa: E402


def test_commutators_for_arbitrary_potential():
    res = sr.part_a1()
    assert res["x1"] == {"[H,X]": "-d/dX", "[H,[H,X]]": "dV/dX"}
    assert res["x1 + x2"] == {"[H,X]": "-d/dX", "[H,[H,X]]": "dV/dX"}


def test_closure_on_rational_model():
    res = sr.part_a2()
    assert len(res["k_values"]) == 5


def test_integration_by_parts():
    res = sr.part_a3()
    assert res["k3"] == "Sum f w^2 = (1/3)<lap_1 V>"
    assert res["k4"] == "Sum f w^3 = (2/3)<|grad_1 V|^2>"


def test_laplacian_of_helium_potential():
    res = sr.part_a4()
    assert res["flux_nucleus"] == "4*pi*Z"
    assert res["flux_r12"] == "-4*pi"


def test_s_state_check_and_spectrum():
    res = sr.part_a5()
    assert res["1s"] == "4/3" and res["2s"] == "1/6"
    # run 1's sums over the exact oscillator strengths agree with these values
    assert float(res["spectral_difference_1s"]) < 1e-20 and float(res["spectral_difference_2s"]) < 1e-20


def test_committed_output():
    out = open(os.path.join(N6, "n6_sumrules_output.txt")).read()
    assert "lap_1 V = 4 pi Z delta^3(r1) - 4 pi delta^3(r12)" in out
    assert "Sum f w^2 = (4 pi Z/3)<delta^3(r1)> - (4 pi/3)<delta^3(r12)>,   Sum f w^3 = (2/3)<|grad_1 V|^2>" in out
    data = json.load(open(os.path.join(N6, "n6_sumrules.json")))
    assert data["A5"]["1s"] == "4/3" and data["A5"]["2s"] == "1/6"
