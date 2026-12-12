"""Mechanical check of task A2's "Done when": every row of PYP21 Table 5 (tab:ma7) has its own part of
the map in helium/approaches/A2_audit_map.md, and every step in the map names a proposed check."""

import pathlib
import re

DOC = pathlib.Path(__file__).resolve().parents[1] / "helium" / "approaches" / "A2_audit_map.md"

# The rows of PYP21 Table 5 and the heading of section 3 that maps them.
TABLE5_ROWS = {
    "E_L": "### 3.1 E_L",
    "E_SE": "### 3.2 E_SE",
    "E_VP": "### 3.3 E_VP",
    "E_rad2": "### 3.4 E_rad2",
    "E_rad3": "### 3.5 E_rad3",
    "E_exch": "### 3.6 E_exch",
    "E7, E7 [MHz], He - He+": "### 3.8 The total, the MHz row and He − He⁺",
}


def section3():
    text = DOC.read_text(encoding="utf-8")
    return text.split("## 3. The map, step by step")[1].split("## 4. Where the leverage is")[0]


def test_every_table5_row_has_a_section():
    body = section3()
    for row, heading in TABLE5_ROWS.items():
        assert heading in body, row


def test_every_step_names_a_check():
    rows = [line for line in section3().splitlines() if re.match(r"^\| [A-Z]+[0-9]+ \|", line)]
    assert len(rows) >= 40
    for line in rows:
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        assert len(cells) == 5, line[:40]
        check = cells[-1]
        assert re.search(r"\bC\d+\b", check) or check.startswith("Done"), line[:40]


def test_every_table5_section_has_steps():
    body = section3()
    parts = re.split(r"^### ", body, flags=re.M)[1:]
    for part in parts:
        assert re.search(r"^\| [A-Z]+[0-9]+ \|", part, flags=re.M), part.splitlines()[0]
