"""R3c (blind checker), run 34: tests of my comparison column (helium/checks/r3c/checker_column.py, NOTES.md 8ch step 1).

Made-up numbers in made-up files of the stored layouts; no helium value is used or seen here.
"""
import json
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import checker_column as cc  # noqa: E402


def _files(here, lk_outcome="value"):
    out = here / "out"
    out.mkdir()
    rows = {t: {"value": i + 0.5, "u": 1e-6 * (i + 1)} for i, t in
            enumerate(("E_Q", "E'_A", "E_B", "E_C", "E_D", "-E_Dirac(He+)", "E_R1", "E_R2"))}
    files = {
        "out/m6_total.json": {"rows": rows, "Subtotal": {"value": 1.25, "u": 2e-6}, "Total": {"value": 2.5, "u": 3e-6}},
        "results_m6.json": {"E^(4) (He 2^3S, spin-independent)": {"value": -2.0, "u": 5e-8}},
        "out/lk_rule2.json": {"outcome": lk_outcome, "V": "4.25", "u": "8e-6"},
        "out/m5_row.json": {"A": "-0.75", "u_A": "5e-5", "B": "0.25", "u_B": "5e-8"},
        "out/mp_rule1.json": {"outcome": "value", "eps1": "0.0075", "u_eps1": "4e-11", "eps2": "-0.0625", "u_eps2": "3e-10"},
        "out/r4_rule3.json": {"outcome": "value", "E41": 0.0875, "u": 1e-6},
        "out/m5r_row.json": {"A1": "3.75", "u_A1": "6e-4", "B1": "-0.625", "u_B1": "2e-7"},
        "out/lkm_rule2.json": {"outcome": "value", "V": "0.005", "u": "8e-5"},
        "out/m6r_row.json": {"parts (atom)": {t: {"value": 0.125 * (i + 1), "u": 1e-5} for i, t in
                                              enumerate(("E_i", "E_ii", "E_iii", "E_iv", "E_v", "E_vi", "E_vii"))},
                             "E_vii row": -14.0, "u_vii": 4e-6, "row He(2³S) - He⁺(1s)": -13.75, "u": 9e-4},
    }
    for name, obj in files.items():
        with open(here / name, "w") as fh:
            json.dump(obj, fh)


def test_column_reads_every_term_once(tmp_path):
    _files(tmp_path)
    rows = cc.column(str(tmp_path))
    names = [r["term"] for r in rows]
    assert len(names) == len(set(names)) == 29
    by = {r["term"]: r for r in rows}
    assert by["E'_A"]["value"] == 1.5 and by["E'_A"]["claim"] == "P-110"
    assert by["m alpha^6 Total"]["value"] == 2.5 and by["m alpha^6 Total"]["u"] == 3e-6
    assert by["ln k0"]["value"] == 4.25 and by["eps2 = eps''(0)/2"]["value"] == -0.0625
    assert by["E_i"]["claim"] == "P-124" and by["E_vii"]["claim"] == "P-115" and by["E_vii"]["value"] == 0.875
    assert by["m alpha^6 recoil row"]["value"] == -13.75 and by["m alpha^6 recoil row"]["claim"] == "P-125"
    # step 2 of 8ch: every term carries both blindness statements
    assert all(r["blind"]["lead"] and r["blind"]["published"] for r in rows)
    assert by["E_Q"]["blind"]["lead"] == "blind" and by["E_i"]["blind"]["lead"].startswith("not blind")
    assert by["m alpha^6 recoil row"]["blind"]["lead"].startswith("not blind")


def test_column_refuses_a_rule_without_a_value(tmp_path):
    _files(tmp_path, lk_outcome="no value")
    with pytest.raises(ValueError):
        cc.column(str(tmp_path))


def test_entry_refuses_a_negative_u():
    with pytest.raises(ValueError):
        cc.entry("x", 1.0, -1e-6, "1", cc.ATOM, "P-0", "nowhere")
