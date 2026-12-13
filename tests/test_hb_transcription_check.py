"""S6 (checker): blind re-transcription of the H-B input data and its comparison with S5.

The checker's files are in helium/allorder-crosscheck/check/ (written before the lead's
files were opened); the comparison script is helium/allorder-crosscheck/compare_hb_transcriptions.py.
Arithmetic checks below use only published numbers, read from the checker's own files.
"""
import copy
import csv
import importlib.util
import math
from decimal import Decimal as D
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HB = ROOT / "helium/allorder-crosscheck"
CHECK = HB / "check"


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cmp = _load(HB / "compare_hb_transcriptions.py", "compare_hb_transcriptions")
tr = _load(CHECK / "transcribe_hb_check.py", "transcribe_hb_check")


def _rows(name):
    with open(CHECK / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _both():
    return cmp.load_lead(HB / "data"), cmp.load_check(CHECK)


# ---------------------------------------------------------------- the comparison

def test_no_differences_and_every_lead_value_matched():
    lead, check = _both()
    n, diffs, lead_only, check_only = cmp.compare(lead, check)
    assert diffs == []
    assert lead_only == []
    assert n == len(lead) == 692
    assert len(check) == 773


def test_checker_only_values_are_exactly_the_known_ones():
    """81 checker-only values: 69 'Ref.' rows (excluded by the lead's README), the two
    printed zeros of the (2^1P_1,2^3P_1) mixing row, and 10 constants from the text."""
    lead, check = _both()
    _, _, _, check_only = cmp.compare(lead, check)
    refs = [k for k in check_only if k[1] != "text" and k[3].startswith("Ref")]
    zeros = sorted(k for k in check_only if k[1] != "text" and not k[3].startswith("Ref"))
    text = sorted(k[2] for k in check_only if k[1] == "text")
    assert len(refs) == 69
    assert zeros == [("YPP22a", 4, "(2^1P_12^3P_1)", "main", "a20"),
                     ("YPP22a", 5, "(2^1P_12^3P_1)", "main", "a51")]
    assert all(check[k]["value"] == "0" for k in zeros)
    assert len(text) == 10 and "C_40" in text and "B_50 (first printing)" in text
    assert len(check_only) == 81


def test_altered_value_is_caught():
    lead, check = _both()
    k = ("YPP22a", 3, "Z=10", "main", "(1s2s)1")
    lead = copy.deepcopy(lead)
    lead[k]["value"] = "-1.296333"
    _, diffs, _, _ = cmp.compare(lead, check)
    assert [d[0] for d in diffs] == [k]


def test_altered_uncertainty_is_caught():
    lead, check = _both()
    k = ("YPP23", 2, "c_1", "main", "23SE(7,0)/Z6")
    lead = copy.deepcopy(lead)
    lead[k]["uncertainty"] = "0.0005"
    _, diffs, _, _ = cmp.compare(lead, check)
    assert [d[0] for d in diffs] == [k]


def test_dropped_trailing_zero_in_printed_form_is_caught():
    lead, check = _both()
    k = ("YPP22a", 1, "Z=10", "main", "(1s2s)0")
    lead = copy.deepcopy(lead)
    assert cmp.canon_printed(lead[k]["printed"]) == "-0.52490(14)"
    lead[k]["printed"] = "-0.5249(14)"      # same number, different printed precision
    _, diffs, _, _ = cmp.compare(lead, check)
    assert [d[0] for d in diffs] == [k]


def test_swapped_columns_are_caught():
    lead, check = _both()
    a = ("YPP22a", 6, "2^3SZ=20", "main", "1/Z1")
    b = ("YPP22a", 6, "2^3SZ=20", "main", "1/Z2+")
    lead = copy.deepcopy(lead)
    lead[a], lead[b] = lead[b], lead[a]
    _, diffs, _, _ = cmp.compare(lead, check)
    assert sorted(d[0] for d in diffs) == sorted([a, b])


def test_constant_map_covers_the_lead_constants():
    lead, _ = _both()
    assert sorted(k[2] for k in lead if k[1] == "text") == ["B_50", "delta_1(2^3P)", "delta_1(2^3S)"]


# ------------------------------------------- the checker's own parser and files

def test_number_parser():
    assert tr.parse_number("-2.410\\,58\\,(36)") == ("-2.41058", "0.00036")
    assert tr.parse_number("-0.562\\,(11)") == ("-0.562", "0.011")
    assert tr.parse_number("-121.046\\,(91)") == ("-121.046", "0.091")
    assert tr.parse_number("5.2(1.3)") == ("5.2", "1.3")
    assert tr.parse_number("$\\nicefrac{1}{16}$") == ("1/16", "")
    assert tr.parse_number("0.117") == ("0.117", "")
    assert tr.parse_number("   ") is None


def test_checker_grids_complete():
    zs = ["10", "12", "14", "16", "18", "20", "24", "28", "30", "32", "36", "40"]
    for name in ("YPP22a_table1_sescr.csv", "YPP22a_table2_vpscr.csv", "YPP22a_table3_twoph.csv"):
        main = [r for r in _rows(name) if r["variant"] == "this work"]
        assert sorted({r["row"] for r in main}, key=int) == zs, name
        assert len(main) == 8 * len(zs), name
    t6 = _rows("YPP22a_table6_ho_nonmix.csv")
    assert len(t6) == 5 * 9 * 5
    y = _rows("YPP23_table2_ma7.csv")
    assert {r["row"] for r in y} == {f"Z={z}" for z in range(2, 13)} | {"c_0", "c_1", "c_2"}
    assert len(y) == 9 * 8 + 2 * 4 + 3 * 8


def test_table6_totals_add_up_within_rounding():
    """Total = 1/Z^0 + 1/Z^1 + 1/Z^2+ + FNS; parts printed to 0.001, totals to 0.01 or 0.001."""
    g = {}
    for r in _rows("YPP22a_table6_ho_nonmix.csv"):
        g.setdefault(r["row"], {})[r["column"]] = D(r["value"])
    for row, v in g.items():
        s = v["1/Z^0"] + v["1/Z^1"] + v["1/Z^{2+}"] + v["FNS"]
        assert abs(v["Total"] - s) <= D("0.007"), row


def test_cross_paper_relations():
    """YPP22a eq6: a72 = -c_1/pi with the delta-function c_1 that YPP23 quotes as delta_1;
    YPP23 Table 2 c_1 of E^(7,2) equals a72, and c_1 of E^(7,1) equals a71 (YPP22a prints
    a71 to 4 decimals without uncertainty) within u(c_1) plus half a unit of a71's last digit."""
    c = {r["row"]: D(r["value"]) for r in _rows("quoted_constants_check.csv") if "/" not in r["value"]}
    t5 = {(r["row"], r["column"]): D(r["value"]) for r in _rows("YPP22a_table5_coef.csv")
          if "/" not in r["value"]}
    y = {(r["row"], r["column"]): r for r in _rows("YPP23_table2_ma7.csv")}
    pi = D(math.pi)
    for st, d1 in (("2^3S", "delta_1(2^3S)"), ("2^3P_0", "delta_1(2^3P)"), ("2^3P_2", "delta_1(2^3P)")):
        assert abs(t5[(st, "a_{72}")] + c[d1] / pi) <= D("0.0000005") + D("0.0000005") / pi, st
    assert D(y[("c_1", "2^3S | E^{(7,2)}/Z^6")]["value"]) == t5[("2^3S", "a_{72}")]
    assert D(y[("c_1", "2^3P | E^{(7,2)}/Z^6")]["value"]) == t5[("2^3P_0", "a_{72}")]
    for st in ("2^3S", "2^3P_0", "2^3P_2"):
        r = y[("c_1", f"{st} | E^{{(7,1)}}/Z^6")]
        assert abs(D(r["value"]) - t5[(st, "a_{71}")]) <= D(r["uncertainty"]) + D("0.00005"), st
    assert c["B_50"] == c["B_50 (first printing)"] == D("-21.55447")


def test_pdf_check_output_is_clean():
    out = (CHECK / "check_hb_pdf_output.txt").read_text()
    assert "missing: 0" in out
    assert "table rows found in column order: 124 of 124" in out
    assert "ROW NOT FOUND" not in out
