"""R3c (blind checker), run 13: tests of helium/checks/r3c/m6_total.py on made-up rows: the subtotal and total are the sums of
P06 Table II's rows (E_Q, E'_A, E_B, E_C, E_D, -E_Dirac(He+); then E_R1, E_R2), u adds linearly, and a missing row gives no
total."""
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import m6_total as t  # noqa: E402

ROWS = {"E_Q": (10.0, 1e-7, "x"), "E'_A": (-17.0, 2e-4, "x"), "E_B": (-0.02, 3e-6, "x"), "E_C": (-0.001, 7e-7, "x"),
        "E_D": (-0.004, 1e-6, "x"), "-E_Dirac(He+)": (4.0, 0.0, "exact"), "E_R1": (3.6, 7e-7, "x"), "E_R2": (0.03, 6e-9, "x")}


def test_sums_and_linear_u():
    res = t.total(ROWS)
    assert res["Subtotal"]["value"] == pytest.approx(10.0 - 17.0 - 0.02 - 0.001 - 0.004 + 4.0, rel=1e-15)
    assert res["Subtotal"]["u"] == pytest.approx(1e-7 + 2e-4 + 3e-6 + 7e-7 + 1e-6, rel=1e-15)
    assert res["Total"]["value"] == pytest.approx(res["Subtotal"]["value"] + 3.63, rel=1e-15)
    assert res["Total"]["u"] == pytest.approx(res["Subtotal"]["u"] + 7e-7 + 6e-9, rel=1e-15)


def test_a_missing_row_gives_no_total():
    r = dict(ROWS)
    del r["E_D"]
    res = t.total(r)
    assert res["Subtotal"] == {"missing": ["E_D"]} and res["Total"] == {"missing": ["E_D"]}


def test_only_rule_values_are_read():
    r = t.rows()
    assert set(r) >= {"E_Q", "E_R1", "E_R2", "-E_Dirac(He+)"}
    assert r["-E_Dirac(He+)"][0] == 4.0 and r["-E_Dirac(He+)"][1] == 0.0
