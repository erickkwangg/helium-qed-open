"""Tests for R3c's comparison script (helium/checks/r3c/compare_r3c.py, NOTES.md 8cj), on made-up values.

The two plumbing tests read the real files only to check that every mapped record and every mapped term exists; they compare
nothing and print no value.
"""
import json
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import compare_r3c as C  # noqa: E402


def test_verdict_boundaries():
    assert C.verdict(1.0, 1.0) == "agree"
    assert C.verdict(-1.0, 1.0) == "agree"
    assert C.verdict(2.0, 1.0) == "in between"
    assert C.verdict(3.0, 1.0) == "in between"
    assert C.verdict(3.0001, 1.0) == C.DISAGREE
    assert C.verdict(0.0, 0.0) == "agree"
    assert C.verdict(1e-30, 0.0) == C.DISAGREE


def test_half_unit():
    assert C.half_unit("4.364036820476") == pytest.approx(5e-13, rel=1e-12)
    assert C.half_unit("0.0") == pytest.approx(0.05)
    assert C.half_unit("-58.04806") == pytest.approx(5e-6)
    assert C.half_unit("13") == pytest.approx(0.5)
    assert C.half_unit(" -0.001108 ") == pytest.approx(5e-7)


def test_compare_with_and_without_stated_u():
    r = C.compare("x", 1.0, 0.1, 1.15, 0.1, 5e-3)
    assert r["verdict"] == "agree" and "verdict_with_h" not in r and r["U"] == pytest.approx(0.2)
    r = C.compare("x", 1.0, 0.1, 1.15, None, 0.05)
    assert r["verdict"] == "in between" and r["verdict_with_h"] == "agree"
    assert r["u_ref"] == 0.0 and not r["u_ref_stated"] and r["U_with_h"] == pytest.approx(0.15)
    r = C.compare("x", 4.0, 0.0, 4.0, None, 5e-7)
    assert r["verdict"] == "agree" and r["verdict_with_h"] == "agree"


def _mine():
    b = {"lead": "blind", "published": "not blind"}
    return {"A": {"term": "A", "value": 1.0, "u": 0.01, "claim": "P-1", "blind": b},
            "B": {"term": "B", "value": -2.0, "u": 0.001, "claim": "P-2", "blind": b}}


def test_published_table_on_made_up_records():
    refs = {("K", "loc A"): {"key": "K", "arxiv": "0000.0000v1", "location": "loc A", "printed": "1.015(10)", "value": "1.015",
                             "uncertainty": "0.01"},
            ("K", "loc B"): {"key": "K", "arxiv": "0000.0000v1", "location": "loc B", "printed": "-2.0045", "value": "-2.0045",
                             "uncertainty": ""}}
    rows = C.published_table(_mine(), refs, mapping=[("A", "K", "loc A"), ("B", "K", "loc B")])
    a, b = rows
    assert a["verdict"] == "agree" and a["u_ref_stated"] and a["blind"] == "not blind"
    assert b["d"] == pytest.approx(0.0045) and b["verdict"] == C.DISAGREE
    assert b["verdict_with_h"] == C.DISAGREE and b["h"] == pytest.approx(5e-5)
    with pytest.raises(KeyError):
        C.published_table(_mine(), refs, mapping=[("A", "K", "loc C")])
    with pytest.raises(KeyError):
        C.published_table(_mine(), refs, mapping=[("Z", "K", "loc A")])


def test_lead_table_on_made_up_rows():
    lead = [{"term": "A", "value": "1.025", "u": "0.02", "printed": "1.025", "claim": "P-9"},
            {"term": "B", "value": "-2.0012", "u": None, "printed": "-2.0012", "claim": "P-8", "conversion": "none"}]
    a, b = C.lead_table(_mine(), lead)
    assert a["verdict"] == "agree" and a["blind"] == "blind" and a["lead_claim"] == "P-9"
    assert b["verdict"] == "in between" and b["verdict_with_h"] == "in between"
    md = C.markdown([], [a, b])
    assert "lead, P-9" in md and "(none)" in md


def test_mapping_plumbing_on_real_files():
    """Every mapped record exists in the transcription file and every mapped term in my column (no value is compared)."""
    refs = C.read_refs()
    mine = C.my_rows()
    for term, key, loc in C.PUBLISHED:
        assert (key, loc) in refs, (key, loc)
        assert term in mine, term
    assert mine["E_LG"]["value"] == 0.0 and mine["E_LG"]["u"] == 0.0
    col = json.load(open(os.path.join(ROOT, "helium", "checks", "r3c", "out", "checker_column.json")))["rows"]
    assert len(col) == 29


import lead_values as L  # noqa: E402


def test_grouped_ledger_style():
    assert L.grouped("-0.002440816875260", 7) == "0.002 440 817"
    assert L.grouped("4.364037952995140", 10) == "4.364 037 953"
    assert L.grouped("-17.189815033000000", 8) == "17.189 815"
    assert L.grouped("56.945687469119630", 10) == "56.945 687 47"


def test_parse_and_tie_on_made_up_files(tmp_path):
    table = tmp_path / "t.txt"
    table.write_text("header line\n"
                     "E_Q                    13.052109146916568     1.7e-7              13.052109    5.0e-7    +1.47e-7    "
                     "6.7e-7  agree  [alpha^6 m]\n"
                     "E_iii of E^(6,1)       -0.002440816875260     9.9e-6                0.02511    5.0e-6    -2.76e-2    "
                     "1.5e-5  disagree  [x]\n")
    rows = L.parse_table(str(table))
    assert rows["E_Q"] == ("13.052109146916568", "1.7e-7")
    assert rows["E_iii of E^(6,1)"] == ("-0.002440816875260", "9.9e-6")
    ledger = {"P-103": "| P-103 | Task R3 ... E_iii = −0.002 440 817 with u = 9.9 × 10⁻⁶ ... |",
              "P-077": "| P-077 | Task R3 ... E_Q = 13.052 109 15 (u 1.7 × 10⁻⁷) |", "P-110": "| P-110 | E_Q = 13.052 109 15 |"}
    hits, sig = L.tie("-0.002440816875260", ledger, ids=["P-103", "P-077"])
    assert [h[0] for h in hits] == ["P-103"] and sig == 7
    hits, sig = L.tie("13.052109146916568", ledger, ids=["P-103", "P-077"])
    assert [h[0] for h in hits] == ["P-077"] and sig == 10
    hits, sig = L.tie("1.234", ledger, ids=["P-103", "P-077"])
    assert hits == [] and sig is None


import compare_mhz as M  # noqa: E402
import mpmath as mpm  # noqa: E402
import sympy as sym  # noqa: E402


def test_mhz_constants_and_conversion(tmp_path):
    assert M.check_constants()
    bad = tmp_path / "S.md"
    bad.write_text("R∞c = 3.289 841 960 250 9(64) × 10¹⁵ Hz")
    with pytest.raises(ValueError):
        M.check_constants(str(bad))
    two_r = 2 * mpm.mpf("3.2898419602508e15") / 10**6
    assert mpm.almosteq(M.conv(2, 0), two_r, rel_eps=mpm.mpf(10)**-30)
    assert mpm.almosteq(M.conv(4, 1), two_r / mpm.mpf("137.035999206")**2 / mpm.mpf("7294.29954142"), rel_eps=mpm.mpf(10)**-30)


def test_dirac_he_plus_terms():
    d = M.dirac_he_plus()
    Z = sym.Symbol("Z", positive=True)
    assert sym.simplify(d["c4_Z"] + Z**4 / 8) == 0 and sym.simplify(d["c6_Z"] + Z**6 / 16) == 0
    assert d["c4"] == -2 and d["c6"] == -4


def test_my_coefficients_on_made_up_values():
    names = ["eps1 = <p1.p2>", "eps2 = eps''(0)/2", "E^(4) (spin-independent Breit-Pauli)", "E^(4,1)", "m alpha^5 row A",
             "m alpha^5 row B (of ln alpha^-2)", "m alpha^5 recoil row A1", "m alpha^5 recoil row B1 (of ln alpha^-2)",
             "m alpha^6 Total", "m alpha^6 recoil row"]
    mine = {n: {"value": 0.1 * (j + 1), "u": 0.01 * (j + 1)} for j, n in enumerate(names)}
    c = M.my_coefficients(mine, -2.1, 1e-9, -2)
    L_ = float(2 * mpm.log(mpm.mpf("137.035999206")))
    assert c[(2, 0)][0] == pytest.approx(-0.1)
    assert c[(2, 1)][0] == pytest.approx(0.1 + 2.1 - 2) and c[(2, 1)][1] == pytest.approx(0.01 + 1e-9)
    assert c[(2, 2)][0] == pytest.approx(-2.1 - 0.2 + 0.2 + 2) and c[(2, 2)][1] == pytest.approx(1e-9 + 0.02 + 0.02)
    assert c[(4, 0)][0] == pytest.approx(0.3 + 2)
    assert c[(5, 0)][0] == pytest.approx(0.5 + 0.6 * L_) and c[(5, 0)][1] == pytest.approx(0.05 + 0.06 * L_)
    assert c[(5, 1)][0] == pytest.approx(0.7 + 0.8 * L_)
    assert c[(6, 0)][0] == pytest.approx(0.9) and c[(6, 1)][0] == pytest.approx(1.0)


def test_mhz_plumbing_on_real_files():
    """Every PYP21 entry and every lead row named exists (nothing compared or printed)."""
    refs = C.read_refs()
    lead_t = L.parse_table()
    for (i, k), (lead_name, bterm) in M.ENTRIES.items():
        assert ("PYP21", M._LOC.format(i, k)) in refs, (i, k)
        if lead_name:
            assert lead_name in lead_t, lead_name
    e0, u0 = M.eps0()
    assert -2.18 < e0 < -2.17 and 0 < u0 < 1e-9
