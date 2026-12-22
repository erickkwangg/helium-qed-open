#!/usr/bin/env python3
"""Task W3, step 4 (2^3P): compare our A_3 of 2^3P (rule A3P, el3_p_a3.py) with YPP18 Table 1.

    python helium/w3/compare_el3_p_constants.py      # writes helium/w3/compare_el3_p_constants_output.txt

Run only after el3_a3_23P.json is committed and pushed (rule R0 of NOTES.md). A_3 is an intermediate row
of the preregistered E_L (NOTES.md section 2, "What is compared"), not the confirmatory total. The rule
and the table are those of compare_el2_constants.py (PREREGISTRATION.md section 2: U = u(ours) +
u(reference); agree if |ours - reference| <= U, disagree if > 3U, otherwise "in between"). The target is
read from helium/targets/reference_values.yaml by its location (YPP18 = arXiv:1808.00806v3, Table 1).
Not blind: run 8 printed all of Table 1 (el3_p_a3.py, rule A3P).
"""
import compare_el2_constants as cc

ROWS = [("A_3 (2^3P)", "el3_a3_23P.json", "rule", "row '$A_3$', column '2^3P'", "2^3P")]

if __name__ == "__main__":
    cc.table(ROWS, "W3 step 4: A_3 of 2^3P against YPP18 Table 1 (section 2 rule; estimates)",
             "compare_el3_p_constants_output.txt")
