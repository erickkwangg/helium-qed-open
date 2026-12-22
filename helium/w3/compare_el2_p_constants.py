#!/usr/bin/env python3
"""Task W3, step 4 (2^3P): compare our A_2 (both routes) and G_3 of 2^3P with YPP18 Table 1.

    python helium/w3/compare_el2_p_constants.py      # writes helium/w3/compare_el2_p_constants_output.txt

Run only after el2_a2_g3_23P.json is committed and pushed (rule R0 of NOTES.md). A_2 and G_3 are
intermediate rows of the preregistered E_L (NOTES.md section 2, "What is compared"), not the confirmatory
total. The rule and the table are those of compare_el2_constants.py (PREREGISTRATION.md section 2:
U = u(ours) + u(reference); agree if |ours - reference| <= U, disagree if > 3U, otherwise "in between").
The targets are read from helium/targets/reference_values.yaml by their location (YPP18 =
arXiv:1808.00806v3, Table 1). Not blind: run 8 printed all of Table 1 (el2_p_a2.py, rule A2P).
"""
import compare_el2_constants as cc

ROWS = [("A_2 (2^3P)", "el2_a2_g3_23P.json", ("rules", "A2"), "row '$A_2$', column '2^3P'", "2^3P"),
        ("A_2, direct", "el2_a2_g3_23P.json", ("rules", "A2_direct"), "row '$A_2$', column '2^3P'", "2^3P"),
        ("G_3 (2^3P)", "el2_a2_g3_23P.json", ("rules", "G3"), "row '$G_3$', column '2^3P'", "2^3P")]

if __name__ == "__main__":
    cc.table(ROWS, "W3 step 4: A_2 and G_3 of 2^3P against YPP18 Table 1 (section 2 rule; estimates)",
             "compare_el2_p_constants_output.txt")
