#!/usr/bin/env python3
"""Task W3 (E_L3): compare our large-k constants of P_L3 with YPP18 Table 1. So far: G_3 of 2^3S; F_3 of 2^3S and 2^3P;
and, added in run 5, D_3 of 2^3S and 2^3P (rule D3, el3_d3.py; run only after el3_d3_23S.json and el3_d3_23P.json
are pushed); and, added in run 6, A_3 of 2^3S (rule A3, el3_a3.py; run only after el3_a3_23S.json is pushed).

    python helium/w3/compare_el3_constants.py      # writes helium/w3/compare_el3_constants_output.txt

Run only after el3_f3.json and el3_g3_23S.json are committed and pushed (rule R0 of NOTES.md). Intermediate rows of the
preregistered E_L, not the confirmatory total. The rule and the table are compare_el2_constants.py's.
"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import compare_el2_constants as c  # noqa: E402

ROWS = [("G_3 (2^3S)", "el3_g3_23S.json", "G3", "row '$G_3$', column '2^3S'", "2^3S"),
        ("F_3 (2^3S)", "el3_f3.json", ("2^3S", "F3"), "row '$F_3$', column '2^3S'", "2^3S"),
        ("F_3 (2^3P)", "el3_f3.json", ("2^3P", "F3"), "row '$F_3$', column '2^3P'", "2^3P"),
        ("D_3 (2^3S)", "el3_d3_23S.json", "D3", "row '$D_3$', column '2^3S'", "2^3S"),
        ("D_3 (2^3P)", "el3_d3_23P.json", "D3", "row '$D_3$', column '2^3P'", "2^3P"),
        ("A_3 (2^3S)", "el3_a3_23S.json", "rule", "row '$A_3$', column '2^3S'", "2^3S")]

if __name__ == "__main__":
    c.table(ROWS, "W3: large-k constants of P_L3 against YPP18 Table 1 (section 2 rule; estimates)",
            "compare_el3_constants_output.txt")
