#!/usr/bin/env python3
"""N1, part 8 (estimates): the eight published n = 10 values of RV2 REPORT section 2.9, from N1's own T(s) grid.

Exploratory (D-007).  The owner's Done-when for N1 lists them as limit targets.  Published values as transcribed
by RV2 (REPORT 2.9; not re-read or blind re-transcribed here):
  whole potential, 10G and 10H: 62.686 and 20.486 kHz (Babb and Spruch, doi:10.1103/PhysRevA.38.13, as quoted by
      Drake, J. Phys. B 22, L651 (1989), doi:10.1088/0953-4075/22/23/001, text after Table 4);
  Delta V''_ret = the alpha^6 term plus everything beyond alpha^6, as the difference upper L minus lower L, for
      D-F, F-G, G-H, H-I, I-K, K-L: -2.397, -1.223, -0.714, -0.453, -0.304, -0.213 kHz (Au and Mesa,
      doi:10.1103/PhysRevA.41.2848, as listed in Drake and Yan, Phys. Rev. A 46, 2378 (1992),
      doi:10.1103/PhysRevA.46.2378, Table XXIII).
Hydrogenic n = 10 orbitals of charge 1, Z = 2 core, infinite nuclear mass, unit 2 R_inf c (hartree), as RV2.
E(R) = alpha^5 (Z^4/(pi R)) U(s) hartree, U = pi/s^3 - (7/6)/s^2 + (pi/3)/s + (4/(3 pi)) T(s), s = Z^2 alpha R
(part 1 section H; T from n1_tgrid.json with the 6-point rule of n1_3d.py).

Run:  python3 helium/derivation/n1/n1_n10.py     (about two minutes)
"""
import json
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import n1_3d as m3  # noqa: E402

OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


mp.mp.dps = 25
Z = 2
ALPHA = m3.ALPHA
HARTREE_KHZ = mp.mpf("6579683920502")   # 2 R_inf c in kHz (6.579 683 920 502e15 Hz, CODATA 2018)
LETTERS = {2: "D", 3: "F", 4: "G", 5: "H", 6: "I", 7: "K", 8: "L"}


def u2(n, l):
    """Squared hydrogenic radial function u_nl(r)^2 (charge 1), normalised."""
    N = mp.sqrt((2 / mp.mpf(n))**3 * mp.factorial(n - l - 1) / (2 * n * mp.factorial(n + l)))
    return lambda r: (r * N * mp.exp(-r / n) * (2 * r / n)**l * mp.laguerre(n - l - 1, 2 * l + 1, 2 * r / n))**2


def level(n, l):
    w = u2(n, l)
    seg = [0, 5, 10, 20, 35, 50, 70, 90, 110, 130, 160, 200, 250, 320, 450, mp.inf]
    a5 = ALPHA**5 * HARTREE_KHZ
    sfac = Z**2 * ALPHA
    t4 = mp.quad(lambda r: w(r) * ALPHA**2 / (Z**2 * r**4), seg) * HARTREE_KHZ
    t5 = mp.quad(lambda r: w(r) * (-mp.mpf(7) / (6 * mp.pi)) * ALPHA**3 / r**3, seg) * HARTREE_KHZ
    t6 = mp.quad(lambda r: w(r) * Z**2 * ALPHA**4 / (3 * r**2), seg) * HARTREE_KHZ
    tb = mp.quad(lambda r: w(r) * 4 * Z**4 / (3 * mp.pi**2 * r) * m3.T("total", sfac * r), seg) * a5
    norm = mp.quad(w, seg)
    assert abs(norm - 1) < 1e-15
    return {"a4": t4, "a5": t5, "a6": t6, "beyond6": tb, "whole": t4 + t5 + t6 + tb}


def main():
    t0 = time.time()
    say("N1 part 8: the n = 10 values of RV2 REPORT 2.9 from N1's grid (estimates; kHz)")
    say("=" * 90)
    L = {}
    for l in range(2, 9):
        L[l] = level(10, l)
        d = L[l]
        say(f"   10{LETTERS[l]}: alpha^4 {mp.nstr(d['a4'], 9)}, alpha^5 {mp.nstr(d['a5'], 8)}, alpha^6 {mp.nstr(d['a6'], 7)},"
            f" beyond alpha^6 {mp.nstr(d['beyond6'], 7)}, whole {mp.nstr(d['whole'], 9)}")
    pub = [("whole potential, 10G", lambda: L[4]["whole"], "62.686"),
           ("whole potential, 10H", lambda: L[5]["whole"], "20.486")]
    for lo, val in zip(range(2, 8), ("-2.397", "-1.223", "-0.714", "-0.453", "-0.304", "-0.213")):
        hi = lo + 1
        pub.append((f"Delta V''_ret, {LETTERS[lo]}-{LETTERS[hi]}",
                    (lambda lo=lo, hi=hi: (L[hi]["a6"] + L[hi]["beyond6"]) - (L[lo]["a6"] + L[lo]["beyond6"])), val))
    say()
    say(f"   {'quantity':<24} {'published':>10} {'N1':>12} {'N1 - published':>16}  (half a unit of the last digit: 0.0005)")
    rows = []
    worst = 0
    for name, f, val in pub:
        v = f()
        diff = v - mp.mpf(val)
        worst = max(worst, abs(diff))
        rows.append({"quantity": name, "published": val, "N1": mp.nstr(v, 8), "difference": mp.nstr(diff, 3)})
        say(f"   {name:<24} {val:>10} {mp.nstr(v, 7):>12} {mp.nstr(diff, 2):>16}")
    say(f"   largest |difference|: {mp.nstr(worst, 2)} kHz")
    assert worst < mp.mpf("0.0005") + mp.mpf("1e-4")
    say("   All eight agree to the last printed digit (RV2 found the same with its own coding and real-frequency route).")
    say(f"runtime {time.time() - t0:.0f} s")
    json.dump({"rows": rows, "levels": {f"10{LETTERS[l]}": {k: mp.nstr(v, 12) for k, v in d.items()} for l, d in L.items()},
               "largest_difference_kHz": mp.nstr(worst, 3)},
              open(os.path.join(HERE, "n1_n10.json"), "w"), indent=1)
    open(os.path.join(HERE, "n1_n10_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
