#!/usr/bin/env python3
"""N1, part 6 (estimates): how much of the n = 2 remainders rests on r2 < 4 a.u., and how much it moves with the
weight there.

Exploratory (D-007).  The long-range potential (parts 1-2) assumes a dipole core and a static outer electron
outside it.  Inside about 4 a.u. that is not derived (NOTES.md 4b, RV2 4.3).  This script does not replace the
potential there; it sizes how much the n = 2 numbers depend on that region:

A. The remainder beyond alpha^7 for the project's 2^3S and 2^3P wave functions (helium/wavefunctions/states.py,
   Omega = 8 and 10), split finely by region of r2 and as a cumulative curve.
B. The same remainder with simpler weights in the same delta^3(r1) form, so that the step from a frozen-core,
   hydrogenic picture to the correlated wave function is visible, piece by piece:
     H    He+ 1s x hydrogenic 2s or 2p (charge 1), direct term only           (part 4's hydrogenic numbers)
     HD   He+ 1s x outer orbital in the Hartree field of the 1s core, direct term only
     HX   the same product, antisymmetrised (triplet): the exchange term of the weight included
     real the correlated wave function (A)
   With radial functions A (He+ 1s) and B (outer), S = Int A B r^2 dr, the antisymmetrised triplet gives
     <4 pi delta^3(r1) h(r2)> = Int [A(0) B(r) - B(0) A(r)]^2 r^2 h(r) dr / (2 (1 - S^2)),
   and the direct term alone is A(0)^2 Int B^2 r^2 h dr / 2.  For P states B(0) = 0, so HX = HD exactly.
   E = (2Z/(3 pi^2)) <4 pi delta^3(r1) F(Z^2 alpha r2)/r2> alpha^7 m (part 4).  Q3 = <4 pi delta^3(r1)/r2> is printed
   for each weight, against the exact Q3 of the correlated function.
The outer orbitals of HD/HX come from the finite-difference solver of part 5 (n1_3d.radial_state); its error is
measured on the hydrogenic orbital (H by finite differences against the exact H).

Run:  python3 helium/derivation/n1/n1_inner.py     (about 4 minutes)
"""
import json
import os
import sys
import time

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
import n1_3d as m3  # noqa: E402

OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


Z = 2
ALPHA = m3.ALPHA
PREF_REAL = 2 * Z / (3 * mp.pi**2)
EDGES = [0, 1, 2, 3, 4, 5, 6, 8, 10, 15, 30, 80, 200]


def real_state(name, om):
    sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
    from states import solve_state
    st = solve_state(name, om)
    g = st._delta_r1_function()
    terms = [(mp.mpf(c.mid().str(30, radius=False)), n, mp.mpf(int(lam.p)) / int(lam.q)) for (n, lam), c in g.terms.items()]
    gval = lambda r: sum(c * r**n * mp.exp(-lam * r) for c, n, lam in terms)
    sn = mp.mpf(st.s.mid().str(30, radius=False))
    Dw = (lambda r: gval(r)**2) if st.sym == "S" else (lambda r: r**2 * gval(r)**2 / 3)
    q3x = mp.mpf(st.Q3().mid().str(30, radius=False))
    pref = PREF_REAL * 8 / sn
    parts = [pref * mp.quad(lambda r: r * Dw(r) * m3.rem("total", Z**2 * ALPHA * r), [EDGES[i], EDGES[i + 1]])
             for i in range(len(EDGES) - 1)]
    parts.append(pref * mp.quad(lambda r: r * Dw(r) * m3.rem("total", Z**2 * ALPHA * r), [EDGES[-1], mp.inf]))
    q3 = 8 * mp.quad(lambda r: r * Dw(r), [0, 1, 3, 8, 20, 60, mp.inf]) / sn
    assert abs(q3 / q3x - 1) < 1e-10
    return parts, q3x, len(st.basis)


def product_weight(B_r, B0, S, h, r, exchange):
    """Radial weight w(r) with <4 pi delta^3(r1) h(r2)> = Int w h dr, for He+ 1s x B (B radial, B0 = B(0))."""
    A = 2 * Z**1.5 * np.exp(-Z * r)
    A0 = 2 * Z**1.5
    if exchange:
        return (A0 * B_r - B0 * A)**2 * r**2 / (2 * (1 - S**2))
    return A0**2 * B_r**2 * r**2 / 2


def averages_from_weight(w, r, h):
    s = [Z**2 * ALPHA * mp.mpf(float(x)) for x in r]
    F = np.array([float(m3.rem("total", x)) for x in s])
    dens = w * F / r * h * float(PREF_REAL)
    tot = float(np.sum(dens))
    reg = []
    for i in range(len(EDGES) - 1):
        msk = (r >= EDGES[i]) & (r < EDGES[i + 1])
        reg.append(float(np.sum(dens[msk])))
    q3 = float(np.sum(w / r) * h)
    return tot, reg, q3


def outer_orbital(V, l, nodes, guess, h, rmax):
    r, u, E = m3.radial_state(V, l, nodes, h, rmax, guess)
    B = u / r                                    # radial function R(r)
    # B(0) by quadratic extrapolation of u/r from the first three points (only needed for s states)
    B0 = float(np.polyval(np.polyfit(r[:3], B[:3], 2), 0.0)) if l == 0 else 0.0
    return r, B, B0, E


def main():
    t0 = time.time()
    res = {}
    say("N1 part 6: the n = 2 remainders and the region r2 < 4 a.u. (estimates; exploratory, D-007)")
    say("=" * 100)
    say("A. Correlated wave functions (states.py): remainder beyond alpha^7 by region of r2, in alpha^7 m")
    labels = [f"{EDGES[i]}-{EDGES[i + 1]}" for i in range(len(EDGES) - 1)] + [f">{EDGES[-1]}"]
    A = {}
    for name in ("2^3S", "2^3P"):
        for om in (8, 10):
            t1 = time.time()
            parts, q3x, N = real_state(name, om)
            tot = sum(parts)
            cum = np.cumsum([float(p) for p in parts])
            A[(name, om)] = (parts, tot, q3x)
            say(f"   {name}, Omega = {om} (N = {N}; {time.time() - t1:.0f} s): total {mp.nstr(tot, 8)}; Q3 = {mp.nstr(q3x, 10)}")
        parts, tot, q3x = A[(name, 10)]
        d = abs(tot - A[(name, 8)][1])
        say(f"     Omega 10 - 8: {mp.nstr(d, 2)}.  By region (Omega = 10):")
        say("     " + "  ".join(f"{lab}: {mp.nstr(p, 4)}" for lab, p in zip(labels, parts)))
        cum = np.cumsum([float(p) for p in parts])
        say("     cumulative share from r2 < 1, 2, 3, 4, 5, 6, 8, 10 a.u.: "
            + ", ".join(f"{100 * c / float(tot):.1f} %" for c in cum[:8]))
        res[f"A_{name}"] = {"total_omega10": mp.nstr(tot, 10), "total_omega8": mp.nstr(A[(name, 8)][1], 10),
                            "Q3_exact": mp.nstr(q3x, 12), "regions": dict(zip(labels, [mp.nstr(p, 8) for p in parts])),
                            "cumulative_percent_r2_lt_1_2_3_4_5_6_8_10": [round(100 * c / float(tot), 2) for c in cum[:8]]}
    say()
    say("B. The same remainder with simpler weights in the delta^3(r1) form (alpha^7 m; Q3 = <4 pi delta^3(r1)/r2>)")
    h, rmax = 0.004, 90.0
    VH = lambda r: -1.0 / r
    VHart = m3.V_M1
    B_res = {}
    for name, l, nodes, guess in (("2^3S", 0, 1, -0.15), ("2^3P", 1, 0, -0.13)):
        say(f"   {name}:")
        rows = []
        # H, exact (part 4) and by finite differences (error of the method)
        r, B, B0, E = outer_orbital(VH, l, nodes, -0.125, h, rmax)
        w = product_weight(B, B0, 0.0, h, r, exchange=False)
        tot, reg, q3 = averages_from_weight(w, r, h)
        exact = -3.033964 if l == 0 else -3.248143       # n1_averages_output.txt (hydrogenic 2s, 2p)
        fd_err = tot - exact
        rows.append(("H   hydrogenic outer orbital, direct only", E, tot, reg, q3))
        say(f"     finite-difference check: hydrogenic {tot:.6f} against exact {exact:.6f} (error {fd_err:+.1e}); E = {E:.8f}")
        # Hartree outer orbital
        r, B, B0, E = outer_orbital(VHart, l, nodes, guess, h, rmax)
        A_r = 2 * Z**1.5 * np.exp(-Z * r)
        S = float(np.sum(A_r * B * r**2) * h) if l == 0 else 0.0
        w = product_weight(B, B0, 0.0, h, r, exchange=False)
        rows.append(("HD  Hartree outer orbital, direct only", E, *averages_from_weight(w, r, h)))
        w = product_weight(B, B0, S, h, r, exchange=True)
        rows.append(("HX  Hartree, antisymmetrised (exchange)", E, *averages_from_weight(w, r, h)))
        parts, tot_real, q3x = A[(name, 10)]
        reg_real = [float(p) for p in parts]
        rows.append(("real correlated wave function (A)", None, float(tot_real), reg_real, float(q3x)))
        say(f"     overlap S = <1s|outer> = {S:.5f}" + ("" if l == 0 else " (P state: B(0) = 0, so HX = HD exactly)"))
        say(f"     {'weight':<44} {'E_outer':>12} {'remainder':>10} {'Q3':>8} {'r2<2':>8} {'2-4':>8} {'>4':>8}")
        for lab, E, tot, reg, q3 in rows:
            lt2, mid, gt4 = sum(reg[:2]), sum(reg[2:4]), sum(reg[4:])
            Es = f"{E:.6f}" if E is not None else "-"
            say(f"     {lab:<44} {Es:>12} {tot:>10.4f} {q3:>8.4f} {lt2:>8.4f} {mid:>8.4f} {gt4:>8.4f}")
        B_res[name] = [{"weight": lab, "E_outer": E, "remainder": tot, "Q3": q3,
                        "r2_lt2": sum(reg[:2]), "r2_2to4": sum(reg[2:4]), "r2_gt4": sum(reg[4:])} for lab, E, tot, reg, q3 in rows]
        B_res[name + "_fd_error"] = fd_err
        B_res[name + "_overlap"] = S
    res["B_weights"] = B_res
    say()
    sp_s = [x["remainder"] for x in B_res["2^3S"]]
    sp_p = [x["remainder"] for x in B_res["2^3P"]]
    say(f"Spread over the four weights: 2^3S {min(sp_s):.3f} to {max(sp_s):.3f} ({max(sp_s) - min(sp_s):.3f}); "
        f"2^3P {min(sp_p):.3f} to {max(sp_p):.3f} ({max(sp_p) - min(sp_p):.3f}) alpha^7 m.")
    say()
    say("C. How much of the remainder at n = 2 distances the leading half-power term gives (T - Phi7 against a_c sqrt(s);")
    say("   a_c sqrt(s) comes only from core excitations far above the atomic scale, the e^(-7/2) tail of the 1s spectrum)")
    C = []
    for r2 in (0.5, 1, 2, 3, 4, 6, 10):
        s = Z**2 * ALPHA * r2
        rm = m3.rem("total", s)
        lead = m3.A_C * mp.sqrt(s)
        C.append({"r2": r2, "s": mp.nstr(s, 6), "remainder": mp.nstr(rm, 8), "a_c_sqrt_s": mp.nstr(lead, 8),
                  "ratio": mp.nstr(rm / lead, 5)})
        say(f"   r2 = {r2:>4} a.u. (s = {mp.nstr(s, 4):>7}): T - Phi7 = {mp.nstr(rm, 6):>9}, a_c sqrt(s) = {mp.nstr(lead, 6):>9},"
            f" ratio {mp.nstr(rm / lead, 3)}")
    res["C_half_power_share"] = C
    say(f"runtime {time.time() - t0:.0f} s")
    json.dump(res, open(os.path.join(HERE, "n1_inner.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "n1_inner_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
