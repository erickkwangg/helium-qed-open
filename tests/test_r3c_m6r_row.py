"""R3c (blind checker), run 34: tests of the m alpha^6 recoil row's assembly (helium/checks/r3c/m6r_row.py, NOTES.md 8cf).

Made-up inputs only; no helium value is used or seen here.
- The He⁺(1s) part of E_i + ... + E_vi is Z^6 D31(1) = 0 exactly; a changed coefficient of D31 makes it nonzero.
- form(): the row is the atom's seven parts minus the ion's E_vii and the ion's E_i..E_vi sum; u is the linear sum; the shares
  add up to 1; a part without a value is refused.
- load(): the file plumbing on made-up files of the stored layout; a rule file without a value is refused.
"""
import json
import os
import sys

import pytest
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import m6r_row  # noqa: E402

ATOM = {"E_i": (1.5, 3e-4), "E_ii": (0.25, 2e-5), "E_iii": (-0.125, 4e-6), "E_iv": (0.0625, 1e-5), "E_v": (-50.0, 1e-6),
        "E_vi": (48.0, 2e-6), "E_vii": (-300.0, 5e-6)}


def test_ion_part_of_i_to_vi_is_zero_and_a_control_is_not():
    assert m6r_row.ion_sum_i_to_vi() == 0
    assert m6r_row.ion_sum_i_to_vi(Z=1) == 0
    bad = (sp.Rational(1, 2), -1, sp.Rational(3, 8), sp.Rational(1, 4))
    assert m6r_row.ion_sum_i_to_vi(c=bad) == 2 ** 6 * sp.Rational(1, 8)


def test_form_sums_parts_and_u_linearly():
    r = m6r_row.form(ATOM, -290.0, 0)
    v16 = 1.5 + 0.25 - 0.125 + 0.0625 - 50.0 + 48.0
    assert r["E_i + ... + E_vi (atom)"] == pytest.approx(v16, abs=1e-14)
    assert r["E_vii row"] == pytest.approx(-10.0, abs=1e-14)
    assert r["row He(2³S) - He⁺(1s)"] == pytest.approx(v16 - 10.0, abs=1e-13)
    assert r["u"] == pytest.approx(3e-4 + 2e-5 + 4e-6 + 1e-5 + 1e-6 + 2e-6 + 5e-6, rel=1e-14)
    assert sum(p["share of u"] for p in r["parts (atom)"].values()) == pytest.approx(1.0, abs=1e-14)
    # a nonzero ion part of E_i..E_vi is subtracted
    r2 = m6r_row.form(ATOM, -290.0, sp.Rational(1, 4))
    assert r2["row He(2³S) - He⁺(1s)"] == pytest.approx(r["row He(2³S) - He⁺(1s)"] - 0.25, abs=1e-13)


def test_form_refuses_a_missing_part():
    bad = dict(ATOM)
    bad["E_iv"] = (None, None)
    with pytest.raises(ValueError):
        m6r_row.form(bad, -290.0, 0)
    bad = {k: v for k, v in ATOM.items() if k != "E_i"}
    with pytest.raises(ValueError):
        m6r_row.form(bad, -290.0, 0)


def _write_made_up(d, ei_outcome="value"):
    files = {
        "ei_rule4.json": {"V": 1.5, "u": 3e-4, "outcome": ei_outcome},
        "ev_rule2.json": {"V": -50.0, "u": 1e-6, "outcome": "value"},
        "evi_rule3.json": {"value": 48.0, "u": 2e-6, "guards": {"G0": True, "G1": True}},
        "eii_eiii.json": {"E_ii": {"value": 0.25, "u": 2e-5}, "E_iii": {"value": -0.125, "u": 4e-6}},
        "eiv.json": {"E_iv": {"value": 0.0625, "u": 1e-5}},
        "e7_row.json": {"value": {"E_vii(2³S)": "-300.0", "u": "5e-6", "E_vii(He⁺ 1s)": "-290.0"},   # strings, as stored
                        "alternative_printed_c8_c9_not_a_value": {"E_vii(2³S)": "-250.0", "u": "4e-6",
                                                                  "E_vii(He⁺ 1s)": "-242.0"}},
    }
    for name, obj in files.items():
        with open(os.path.join(d, name), "w") as fh:
            json.dump(obj, fh)


def test_load_reads_the_stored_layout(tmp_path):
    _write_made_up(tmp_path)
    atom, ion7, alt = m6r_row.load(str(tmp_path))
    assert atom == ATOM
    assert ion7 == -290.0 and alt == (-250.0, 4e-6, -242.0)


def test_load_refuses_a_rule_without_a_value(tmp_path):
    _write_made_up(tmp_path, ei_outcome="no value")
    with pytest.raises(ValueError):
        m6r_row.load(str(tmp_path))
