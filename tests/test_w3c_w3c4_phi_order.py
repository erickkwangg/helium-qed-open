"""W3c run 134: the comparison of helium/checks/w3c/w3c4_phi_order.py (NOTES.md section 152) on made-up records:
times and `made_by` aside, any other difference in a field or a row is found."""
import copy
import os
import sys

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, os.path.abspath(HERE))

import w3c4_phi_order as O  # noqa: E402

REC = {"name": "C4_pwf", "made_by": "build ... 6,7", "omega": 7, "k0": "0.04", "seconds total": 12.0,
       "seconds phi": 3.0, "rows": [{"panel": "P0", "i": 0, "k": "1.5", "B": "0.25", "seconds": 1.0},
                                    {"panel": "P0", "i": 1, "k": "2.5", "B": "0.5", "seconds": 1.1}]}


def test_times_and_made_by_are_left_out():
    b = copy.deepcopy(REC)
    b["made_by"], b["seconds total"], b["seconds phi"] = "build ... 7", 99.0, 9.0
    b["rows"][1]["seconds"] = 7.0
    eq, rows, n = O.compare(REC, b)
    assert all(eq.values()) and (rows, n) == (2, 2)
    assert "made_by" not in eq and "seconds total" not in eq


def test_a_changed_row_or_field_is_found():
    b = copy.deepcopy(REC)
    b["rows"][1]["B"] = "0.5000001"
    eq, rows, n = O.compare(REC, b)
    assert eq["rows"] is False and (rows, n) == (1, 2)
    c = copy.deepcopy(REC)
    c["k0"] = "0.05"
    del c["omega"]
    eq, _, _ = O.compare(REC, c)
    assert eq["k0"] is False and eq["omega"] is False and eq["rows"] is True
