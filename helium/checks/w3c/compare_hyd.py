"""W3c run 2: the one-electron test, by script. W3c's E_L2 and E_L3 of hydrogen 1s (Z = 1) against JCP05.

Written before rule H-E3's value existed (rule H-E2's value, run 1, was formed before JCP05 was opened: run 1 never
opened it). No helium number and no number of the lead's is used. Under PREREGISTRATION.md section 2:
U = u(ours) + u(reference), agree if |ours - reference| <= U, disagree if it exceeds 3U, otherwise in between.

Ours: the stored outputs of the rules, hyd_el2_output.txt (rule H-E2, run 1) and hyd_el3_output.txt (rule H-E3,
run 2), the lines "E_L2(1s, Z = 1) = ... u = ..." and "E_L3(1s, Z = 1) = ... u = ...". Estimates.
Reference: JCP05 Table I, n = 1 (jcp05_values.py; typed by W3c run 2, not yet checked against a second typing),
with the map of NOTES.md section 7: E_L2(YPP18) = beta_3/pi and E_L3(YPP18) = beta_2/pi for n = 1, Z = 1, in units
of alpha^7 m; u(reference) = the printed (1) in the last digit, divided by pi (the authors' own estimate).

Run 3 (written before rule H-E1's value existed, pushed with the rule): the row E_L1 (hyd_el1_output.txt, rule
H-E1, against beta_1/pi) and the total E_L = E_L1 + E_L2 + E_L3 against L/pi (JCP05's script-L, `defcalL`), with
u(total) = the sum of the three u's (linear, as for the terms of one estimate) and u(ref) = L's printed (1)/pi. The
total row is printed only when all three parts exist.

Run:  python helium/checks/w3c/compare_hyd.py      (prints the table; compare_hyd_output.txt stores it)
"""
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import jcp05_values as j  # noqa: E402


def ours(fname, part):
    path = os.path.join(HERE, fname)
    if not os.path.exists(path):
        return None
    pat = re.compile(rf"{part}\(1s, Z = 1\) = (\S+)\s+u = (\S+)")
    for line in open(path, encoding="utf-8"):
        m = pat.search(line)
        if m:
            return mp.mpf(m.group(1)), mp.mpf(m.group(2))
    return None


def verdict(d, U):
    if abs(d) <= U:
        return "agree"
    if abs(d) > 3 * U:
        return "disagree"
    return "in between"


ROWS = [("E_L1", "hyd_el1_output.txt", "beta1", "rule H-E1 (run 3)"),
        ("E_L2", "hyd_el2_output.txt", "beta3", "rule H-E2 (run 1)"),
        ("E_L3", "hyd_el3_output.txt", "beta2", "rule H-E3 (run 2)")]


def main():
    mp.mp.dps = 30
    print("One-electron test, hydrogen 1s (Z = 1), units alpha^7 m; reference JCP05 Table I (n = 1) over pi")
    print(f"{'part':5} {'ours':>14} {'u(ours)':>9} {'JCP05/pi':>14} {'u(ref)':>9} {'ours - ref':>11} {'U':>9}  verdict")
    found = []
    for part, fname, key, rule in ROWS:
        o = ours(fname, part)
        ref, uref = j.value(1, key)
        ref, uref = ref / mp.pi, uref / mp.pi
        if o is None:
            print(f"{part:5} {'(no value)':>14}  {rule}: output missing or no value reported")
            continue
        val, u = o
        found.append((val, u))
        d = val - ref
        U = u + uref
        print(f"{part:5} {mp.nstr(val, 10):>14} {mp.nstr(u, 3):>9} {mp.nstr(ref, 10):>14} {mp.nstr(uref, 2):>9} "
              f"{mp.nstr(d, 3):>11} {mp.nstr(U, 3):>9}  {verdict(d, U)}   ({rule}; {key}/pi)")
    if len(found) == len(ROWS):
        val = sum(v for v, _ in found)
        u = sum(w for _, w in found)
        ref, uref = j.value(1, "L")
        ref, uref = ref / mp.pi, uref / mp.pi
        d = val - ref
        U = u + uref
        print(f"{'E_L':5} {mp.nstr(val, 10):>14} {mp.nstr(u, 3):>9} {mp.nstr(ref, 10):>14} {mp.nstr(uref, 2):>9} "
              f"{mp.nstr(d, 3):>11} {mp.nstr(U, 3):>9}  {verdict(d, U)}   (sum of the three rules; L/pi)")


if __name__ == "__main__":
    main()
