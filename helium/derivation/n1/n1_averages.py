#!/usr/bin/env python3
"""N1, part 4 (estimates, first pass): averages of the complete potential over outer-electron weights.

Exploratory (D-007).  Uses the grid of n1_tgrid.json (T(s) beyond alpha^6; same code path as part 2).

Energies in alpha^7 m (= alpha^5 hartree), Z = 2 core, alpha = 1/137.035999084 (CODATA 2018).
  Hydrogenic outer orbital u_nl(rho) (charge 1):  E = (4 Z^4/(3 pi^2)) Int u^2 F(Z^2 alpha rho)/rho drho,
  real triplet wave function:                     E = (2 Z/(3 pi^2)) <4 pi delta^3(r1) F(Z^2 alpha r2)/r2>,
with F = T (everything beyond alpha^6), Phi7 (the alpha^7 truncation) or T - Phi7 (the remainder beyond alpha^7).
These are RV1's normalisations (FINDINGS 3.1, 3.3), used by RV2; the real-wave-function form keeps the core's
density at the nucleus, <4 pi delta^3(r1) ...>, in place of the frozen 1s core (that is what the published
alpha^7 operator does too).  For the project's states (helium/wavefunctions/states.py, task H3):
  <4 pi delta^3(r1) h(r2)> = 8 Int r^2 D(r) h(r) dr / s,  D = g^2 (S) or r^2 g^2/3 (P),  g = Psi(0, r) as a RadialSum.

Interpolation: the remainder T - Phi7 is interpolated in ln s with local Lagrange polynomials (6 points; the
4-point rule is printed as an error estimate).  Below the grid (s < 1e-4) the remainder is a_c sqrt(s),
a_c = -848 sqrt(2) pi^(3/2)/231 (RV2, exact); above it (s > 10) the far-zone series of the complete potential.

Run:  python3 helium/derivation/n1/n1_averages.py
"""
import json
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


mp.mp.dps = 25
ALPHA = 1 / mp.mpf("137.035999084")
Z = 2
LNK0 = mp.mpf("2.984128555765498")
C_TOT = mp.log(2) + mp.euler - mp.mpf(193) / 165
A_C = -848 * mp.sqrt(2) * mp.pi**mp.mpf(1.5) / 231

grid = json.load(open(os.path.join(HERE, "n1_tgrid.json")))["grid"]
LS = [mp.log(mp.mpf(r["s"])) for r in grid]
REM = [mp.mpf(r["remainder_total"]) for r in grid]
H = LS[1] - LS[0]


def phi7(s):
    return 22 * mp.pi / 15 * (mp.log(s) + LNK0 - mp.log(2) + C_TOT)


def interp(vals, s, npts=6):
    x = mp.log(s)
    if x < LS[0]:
        return A_C * mp.sqrt(s) * (vals[0] / (A_C * mp.sqrt(mp.mpf(grid[0]["s"]))))   # matched sqrt tail
    if x > LS[-1]:
        return None
    j = int((x - LS[0]) / H)
    lo = min(max(j - npts // 2 + 1, 0), len(LS) - npts)
    idx = range(lo, lo + npts)
    tot = 0
    for i in idx:
        w = mp.mpf(1)
        for k in idx:
            if k != i:
                w *= (x - LS[k]) / (LS[i] - LS[k])
        tot += w * vals[i]
    return tot


def rem_total(s, npts=6):
    v = interp(REM, s, npts)
    if v is None:   # s > 10 (far zone): scale the last grid value of T by the leading 1/s law (weight there ~ 0)
        Tlast = mp.mpf(grid[-1]["T_total"])
        return Tlast * mp.mpf(grid[-1]["s"]) / s - phi7(s)
    return v


def T_total(s, npts=6):
    return rem_total(s, npts) + phi7(s)


def averages_hydrogenic(name, u2, npts=6):
    """(4 Z^4/(3 pi^2)) Int u^2 F/rho for F = T, Phi7, remainder."""
    pref = 4 * Z**4 / (3 * mp.pi**2)
    f = lambda F: pref * mp.quad(lambda r: u2(r) * F(Z**2 * ALPHA * r) / r, [0, 1, 3, 6, 10, 15, 25, 40, 80, 200])
    return f(lambda s: T_total(s, npts)), f(phi7), f(lambda s: rem_total(s, npts))


def main():
    t0 = time.time()
    say("N1 part 4: averages over outer-electron weights (estimates; first pass)")
    say("=" * 90)
    say(f"grid: {len(grid)} points, s = {grid[0]['s'][:6]} ... {grid[-1]['s'][:6]}, step ln 10/8")
    say()
    # --- hydrogenic 3d, 2p, 2s (charge 1): check against RV2 REPORT 2.3
    u3d = lambda r: (mp.mpf(4) / (81 * mp.sqrt(30)))**2 * r**6 * mp.exp(-2 * r / 3)
    u2p = lambda r: (1 / (2 * mp.sqrt(6)))**2 * r**4 * mp.exp(-r)
    u2s = lambda r: (1 / mp.sqrt(2))**2 * r**2 * (1 - r / 2)**2 * mp.exp(-r)
    for nm, u2 in (("3d", u3d), ("2p", u2p), ("2s", u2s)):
        norm = mp.quad(u2, [0, 5, 20, 80, mp.inf])
        assert abs(norm - 1) < 1e-15, (nm, norm)
    rv2 = {"3d": (-0.8661, 1.0726, -1.9387), "2p": (-2.965, 0.283, -3.248), "2s": (-3.580, -0.547, -3.034)}
    res = {}
    for nm, u2 in (("3d", u3d), ("2p", u2p), ("2s", u2s)):
        a6, a7, rem = averages_hydrogenic(nm, u2)
        _, _, rem4 = averages_hydrogenic(nm, u2, npts=4)
        res[nm] = {"beyond_alpha6": mp.nstr(a6, 8), "alpha7_term": mp.nstr(a7, 8), "remainder_beyond_alpha7": mp.nstr(rem, 8),
                   "interp_4pt_minus_6pt": mp.nstr(rem4 - rem, 2)}
        say(f"  {nm} (hydrogenic, charge 1): beyond alpha^6 {mp.nstr(a6, 7)}, alpha^7 term {mp.nstr(a7, 7)}, remainder {mp.nstr(rem, 7)}"
            f"  [RV2: {rv2[nm][0]}, {rv2[nm][1]}, {rv2[nm][2]}];  4-pt - 6-pt interpolation: {mp.nstr(rem4 - rem, 2)}")
        assert abs(a6 - rv2[nm][0]) < 2e-3 and abs(rem - rv2[nm][2]) < 2e-3
    MHZ = mp.mpf("0.13615439946660043")   # 1 alpha^7 m in MHz (N3's value, CODATA 2018)
    say(f"  3d in MHz: beyond alpha^6 {mp.nstr(mp.mpf(res['3d']['beyond_alpha6']) * MHZ, 5)}")
    # --- the project's 2^3S and 2^3P wave functions (helium/wavefunctions/states.py, task H3)
    if "--states" in sys.argv:
        sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
        from states import solve_state
        omegas = [int(a) for a in sys.argv[sys.argv.index("--states") + 1:]]
        say()
        say("Project wave functions: E = (2Z/(3 pi^2)) * 8 Int r D(r) F(Z^2 alpha r) dr / s,  D = g^2 (S) or r^2 g^2/3 (P)")
        for name in ("2^3S", "2^3P"):
            prev = None
            for om in omegas:
                t1 = time.time()
                st = solve_state(name, om)
                g = st._delta_r1_function()
                terms = [(mp.mpf(c.mid().str(30, radius=False)), n, mp.mpf(int(lam.p)) / int(lam.q)) for (n, lam), c in g.terms.items()]
                gval = lambda r: sum(c * r**n * mp.exp(-lam * r) for c, n, lam in terms)
                sn = mp.mpf(st.s.mid().str(30, radius=False))
                Dw = (lambda r: gval(r)**2) if st.sym == "S" else (lambda r: r**2 * gval(r)**2 / 3)
                q3 = 8 * mp.quad(lambda r: r * Dw(r), [0, 1, 3, 8, 20, 60, mp.inf]) / sn
                q3x = mp.mpf(st.Q3().mid().str(30, radius=False))
                pref = 2 * Z / (3 * mp.pi**2) * 8 / sn
                seg = [0, 2, 4, 8, 15, 30, 80, 200]
                parts = []
                for F in (lambda x: T_total(x), phi7, lambda x: rem_total(x), lambda x: rem_total(x, 4)):
                    vals = [pref * mp.quad(lambda r: r * Dw(r) * F(Z**2 * ALPHA * r), [seg[i], seg[i + 1]]) for i in range(len(seg) - 1)]
                    parts.append(vals)
                tot = [sum(v) for v in parts]
                reg = [parts[2][0], parts[2][1], sum(parts[2][2:])]
                say(f"  {name}, Omega = {om} (N = {len(st.basis)}, E = {mp.nstr(mp.mpf(st.energy.mid().str(30, radius=False)), 12)}, "
                    f"Q3 = {mp.nstr(q3, 10)} [exact {mp.nstr(q3x, 10)}]; {time.time() - t1:.0f} s):")
                say(f"      beyond alpha^6 {mp.nstr(tot[0], 7)}, alpha^7 term {mp.nstr(tot[1], 7)}, remainder beyond alpha^7 {mp.nstr(tot[2], 7)}"
                    f" (4-pt interpolation: {mp.nstr(tot[3], 7)})")
                say(f"      remainder by region of r2: < 2 a.u. {mp.nstr(reg[0], 5)}, 2-4 a.u. {mp.nstr(reg[1], 5)}, > 4 a.u. {mp.nstr(reg[2], 5)}")
                res[f"{name}_omega{om}"] = {"N": len(st.basis), "Q3_quad": mp.nstr(q3, 12), "Q3_exact": mp.nstr(q3x, 12),
                                            "beyond_alpha6": mp.nstr(tot[0], 10), "alpha7_term": mp.nstr(tot[1], 10),
                                            "remainder_beyond_alpha7": mp.nstr(tot[2], 10), "remainder_4pt": mp.nstr(tot[3], 10),
                                            "remainder_regions_lt2_2to4_gt4": [mp.nstr(v, 8) for v in reg]}
                assert abs(q3 / q3x - 1) < 1e-10
                prev = tot
    say(f"runtime {time.time() - t0:.0f} s")
    json.dump(res, open(os.path.join(HERE, "n1_averages.json"), "w"), indent=1)
    open(os.path.join(HERE, "n1_averages_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
