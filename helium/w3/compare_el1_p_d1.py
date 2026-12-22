#!/usr/bin/env python3
"""Task W3, step 4 (2^3P): compare our D_1 of 2^3P (rule D1P, el1_p_s2.py; run 25) with YPP18 Table 1.

    python helium/w3/compare_el1_p_d1.py      # writes helium/w3/compare_el1_p_d1_output.txt

Run only after el1_d1_23P.json is committed and pushed (rule R0 of NOTES.md). D_1 is an intermediate row of
the preregistered E_L (NOTES.md section 2, "What is compared"), not the confirmatory total. The rule and the
table are those of compare_el2_constants.py (PREREGISTRATION.md section 2: U = u(ours) + u(reference); agree
if |ours - reference| <= U, disagree if > 3U, otherwise "in between"). The target is read from
helium/targets/reference_values.yaml by its location (YPP18 = arXiv:1808.00806v3, Table 1). Not blind: run 8
printed all of Table 1 (el1_p_s2.py, rule D1P, says what the lead knew). This script was written while the
rule's rows were being computed, before any of them was read. There is no published S_2 to compare.
"""
import compare_el2_constants as cc

ROWS = [("D_1 (2^3P)", "el1_d1_23P.json", "rule", "row '$D_1$', column '2^3P'", "2^3P")]

if __name__ == "__main__":
    cc.table(ROWS, "W3 step 4: D_1 of 2^3P against YPP18 Table 1 (section 2 rule; estimates)",
             "compare_el1_p_d1_output.txt")
