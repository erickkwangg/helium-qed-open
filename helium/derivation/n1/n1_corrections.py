#!/usr/bin/env python3
"""N1, part 9 (estimates): each correction to the long-range potential as a number, for 3d, 2^3S and 2^3P.

Exploratory (D-007).  The long-range potential (part 1) assumes: a dipole core; an outer electron outside the core
charge; no exchange; the outer electron static, with the seagull coupling (its p.A coupling only once, in CT); no
recoil.  None of these corrections is derived here.  Each is sized by the scaling law of its leading term (stated
below; the laws are *judgment*), weighted with the actual distribution over r2 of the quantity it corrects:
"beyond alpha^6" for 3d (the 3D shift), the remainder beyond alpha^7 for n = 2 (the alpha^7 operator is exact in
NRQED at every r2, so only the remainder is at stake).  Every factor is capped at 1 (100%).

  multipoles beyond dipole   g = <r1^2>/R^2,  <r1^2> = 3/Z^2 = 0.75 a.u.^2 (He+ 1s; the static, low-frequency size;
                             the high-frequency part of the response sits at smaller r1, so this is an upper size)
  core penetration           g = P_out(R) = (1 + 2ZR + 2Z^2R^2) e^(-2ZR), the share of the 1s charge beyond R
  outer p.A coupling twice   g = alpha/R  (two p.A vertices against one seagull: p^2/(m K) with p ~ 1/R, K = c/R)
  recoil of the outer        g = alpha/(2R)  (k^2/(2m) against the photon energy c k, k ~ 1/R)
  outer binding (static)     g = |E_b| alpha R  (binding energy against the photon energy c/R; E_b = 1/18 for 3d,
                             0.15 for the n = 2 outer electron)
  exchange                   3d: zero in the delta^3(r1) weight (phi_3d(0) = 0), and inside the potential of the size
                             of the 1s-3d overlap density, Int |phi_1s phi_3d| d^3r, squared; n = 2: from part 6
                             (Hartree product, with and without antisymmetrisation; weight only)
The 3d weight is hydrogenic (charge 1); the n = 2 weights are the project's correlated wave functions (Omega = 8).

Run:  python3 helium/derivation/n1/n1_corrections.py     (about two minutes)
"""
import json
import os
import sys
import time

import mpmath as mp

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
cap = lambda x: min(x, mp.mpf(1))
LAWS = {
    "multipoles beyond dipole": lambda R, Eb: cap(mp.mpf(3) / Z**2 / R**2),
    "core penetration": lambda R, Eb: cap((1 + 2 * Z * R + 2 * Z**2 * R**2) * mp.exp(-2 * Z * R)),
    "outer p.A coupling twice": lambda R, Eb: cap(ALPHA / R),
    "recoil of the outer electron": lambda R, Eb: cap(ALPHA / (2 * R)),
    "outer binding (static limit)": lambda R, Eb: cap(Eb * ALPHA * R),
}


def main():
    t0 = time.time()
    res = {}
    say("N1 part 9: the corrections to the long-range potential, sized (estimates; scaling laws are judgment)")
    say("=" * 100)
    # 3d
    seg = m3.SEG
    base = m3.hyd_avg(lambda s: m3.T("total", s))
    say(f"3d (hydrogenic), relative to 'beyond alpha^6' = {mp.nstr(base, 7)} alpha^7m = {mp.nstr(base * m3.MHZ * 1000, 5)} kHz:")
    r3 = {}
    for name, g in LAWS.items():
        v = m3.PREF * mp.quad(lambda r: m3.U3D(r) * m3.T("total", Z**2 * ALPHA * r) / r * g(r, mp.mpf(1) / 18), seg)
        r3[name] = v
        say(f"   {name:<32} {mp.nstr(v, 3):>10} alpha^7m  ({mp.nstr(abs(v / base) * 100, 2):>6} %;  {mp.nstr(abs(v) * m3.MHZ * 1000, 2)} kHz)")
    # 1s-3d overlap density (exchange inside the potential): Int |phi_1s phi_3d| d^3 r with angular average of |Y_2m|
    # bounded by Int |R_1s R_3d| r^2 dr (Cauchy-Schwarz over angles gives a factor <= 1)
    R1s = lambda r: 2 * Z**mp.mpf(1.5) * mp.exp(-Z * r)
    R3d = lambda r: mp.mpf(4) / (81 * mp.sqrt(30)) * r**2 * mp.exp(-r / 3)
    ov = mp.quad(lambda r: abs(R1s(r) * R3d(r)) * r**2, [0, 1, 5, 30, mp.inf])
    say(f"   exchange: zero in the weight (phi_3d(0) = 0); inside the potential of order (Int |R_1s R_3d| r^2 dr)^2 = "
        f"{mp.nstr(ov**2, 2)}  ({mp.nstr(ov**2 * abs(base) * m3.MHZ * 1e6, 2)} Hz)")
    r3["exchange (inside the potential)"] = ov**2 * base
    res["3d"] = {k: mp.nstr(v, 6) for k, v in r3.items()}
    res["3d_base_beyond_alpha6"] = mp.nstr(base, 10)
    say()
    # n = 2
    sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
    from states import solve_state
    inner = json.load(open(os.path.join(HERE, "n1_inner.json")))
    for name in ("2^3S", "2^3P"):
        st = solve_state(name, 8)
        g = st._delta_r1_function()
        terms = [(mp.mpf(c.mid().str(30, radius=False)), n, mp.mpf(int(lam.p)) / int(lam.q)) for (n, lam), c in g.terms.items()]
        gval = lambda r: sum(c * r**n * mp.exp(-lam * r) for c, n, lam in terms)
        sn = mp.mpf(st.s.mid().str(30, radius=False))
        Dw = (lambda r: gval(r)**2) if st.sym == "S" else (lambda r: r**2 * gval(r)**2 / 3)
        pref = 2 * Z / (3 * mp.pi**2) * 8 / sn
        segs = [0, 1, 2, 4, 8, 15, 30, 80, mp.inf]
        tot = pref * mp.quad(lambda r: r * Dw(r) * m3.rem("total", Z**2 * ALPHA * r), segs)
        say(f"{name} (correlated, Omega = 8), relative to the remainder beyond alpha^7 = {mp.nstr(tot, 7)} alpha^7m:")
        rn = {}
        for lname, law in LAWS.items():
            v = pref * mp.quad(lambda r: r * Dw(r) * m3.rem("total", Z**2 * ALPHA * r) * law(r, mp.mpf("0.15")), segs)
            rn[lname] = v
            say(f"   {lname:<32} {mp.nstr(v, 3):>10} alpha^7m  ({mp.nstr(abs(v / tot) * 100, 2):>6} %)")
        rows = {r["weight"][:3].strip(): r for r in inner["B_weights"][name]}
        ex = rows["HX"]["remainder"] - rows["HD"]["remainder"]
        say(f"   exchange (in the weight; Hartree product, part 6): {ex:+.3f} alpha^7m; the correlated weight includes it")
        rn["exchange (in the weight, Hartree product)"] = mp.mpf(ex)
        # exchange inside the potential: the same overlap-density measure as for 3d, with hydrogenic n = 2 (charge 1)
        Rout = (lambda r: (1 / mp.sqrt(2)) * (1 - r / 2) * mp.exp(-r / 2)) if st.sym == "S" else \
               (lambda r: r * mp.exp(-r / 2) / (2 * mp.sqrt(6)))
        ov2 = mp.quad(lambda r: abs(R1s(r) * Rout(r)) * r**2, [0, 1, 2, 5, 30, mp.inf])**2
        rn["exchange (inside the potential)"] = ov2 * tot
        say(f"   exchange inside the potential, of order (Int |R_1s R_2l| r^2 dr)^2 = {mp.nstr(ov2, 2)} of it: "
            f"{mp.nstr(ov2 * tot, 3)} alpha^7m (*judgment*: the scaling law is a guess)")
        res[name] = {k: mp.nstr(v, 6) for k, v in rn.items()}
        res[name + "_base_remainder"] = mp.nstr(tot, 10)
        say()
    say("Reading: at 3d the multipole term is the largest, about 2% (an upper size), and every other term is below 0.4%;")
    say("at n = 2 the multipole term is about 10% and the penetration term 1-2%, both mostly from r2 < 4 a.u.; p.A,")
    say("recoil and binding are below 0.5% everywhere, so the sqrt(s) term survives recoil at this order.  These are")
    say("scaling estimates, not computations of the corrections; they size what a two-electron treatment must compute.")
    say(f"runtime {time.time() - t0:.0f} s")
    json.dump(res, open(os.path.join(HERE, "n1_corrections.json"), "w"), indent=1)
    open(os.path.join(HERE, "n1_corrections_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
