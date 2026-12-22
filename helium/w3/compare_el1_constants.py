#!/usr/bin/env python3
"""Task W3 (E_L1): compare our large-k constants of P_L1 with YPP18 Table 1. So far: A_1 of 2^3S (rule A1,
el1_a1.py; run 8) and D_1 of 2^3S (rule D1, el1_d1.py; run 8; its row was added after el1_d1_23S.json was pushed
in f0caa0e; the lead had seen Table 1's D_1 too).

    python helium/w3/compare_el1_constants.py      # writes helium/w3/compare_el1_constants_output.txt

Run only after el1_a1_23S.json is committed and pushed (rule R0 of NOTES.md). An intermediate row of the
preregistered E_L, not the confirmatory total. The rule and the table are compare_el2_constants.py's. B_1 and
C_1 are multiples of <delta(r1) + delta(r2)> and have no row in Table 1. The lead had seen Table 1's A_1 before
rule A1 was written (el1_a1.py's docstring says how).
"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import compare_el2_constants as c  # noqa: E402

ROWS = [("A_1 (2^3S)", "el1_a1_23S.json", "rule", "row '$A_1$', column '2^3S'", "2^3S"),
        ("D_1 (2^3S)", "el1_d1_23S.json", "rule", "row '$D_1$', column '2^3S'", "2^3S")]

if __name__ == "__main__":
    c.table(ROWS, "W3: large-k constants of P_L1 against YPP18 Table 1 (section 2 rule; estimates)",
            "compare_el1_constants_output.txt")
