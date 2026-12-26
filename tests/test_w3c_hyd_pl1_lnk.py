"""W3c run 80: how the ln k/k^2 term of P_L1 splits among its parts for hydrogen-like 1s, on run 3's exact rows
(helium/checks/w3c/hyd_pl1_lnk.py; NOTES.md section 96). One electron only. The delta phi_A part carries 2 Z^6, the Q
part -Z^6 and P_ver none, so the sum carries Z^6 = C1, appendix A's coefficient (run 3's tail form)."""
import os
import sys

import mpmath as mp

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)


def test_lnk_split_of_the_1s_parts():
    import hyd_pl1 as h1
    import hyd_pl1_lnk as hl
    mp.mp.dps = h1.DPS
    rows, gap = hl.part_rows(1, lad=h1.LADDERS[1], es=range(12, 25))
    assert gap < mp.mpf(10) ** -50                              # y_A + y_Q = run 3's y
    sel = [rows[e] for e in range(12, 25)]
    cA = hl.fit_c([(t[0], t[0] ** 2 * t[1]) for t in sel])[0]
    cQ = hl.fit_c([(t[0], t[0] ** 2 * t[2]) for t in sel])[0]
    cV = hl.fit_c([(t[0], t[0] ** 2 * t[3]) for t in sel])[0]
    assert abs(cA - 2) < 5e-3 and abs(cQ + 1) < 5e-3 and abs(cV) < 5e-3, (cA, cQ, cV)   # 1e3 .. 1e6, 72 functions
