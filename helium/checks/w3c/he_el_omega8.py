"""W3c run 34: a diagnostic after rule HE-EL's one application, not part of any rule (NOTES.md section 47).

E_L3's omega_psi = 8 step on rule HE-E3's omega-study rows (densex, omega_D = omega_P = 5): the rows
he_el3_rows/densex_o5_w8.json (he_el3_rows.py densex 5 8, started after rule HE-EL was applied), with psi's own constants
at omega_psi 8 by rule HE-E3's routes: A3 from `he_a3_own.py 8 12 16` (H3's 3-D rule, the highest order; appended to
he_a3_own_output.txt), B3 and D3 with one constant per part and C3 from he_d3_own's finite-part form on grid 0
(he_d3_own.helium_case, with _prepare below; at omega_psi 7 the same call is checked against rule HE-E3's
CONSTANTS). Then the sum's next step D8: E_L3's measured here, E_L2's measured (he_el2_omega8_output.txt, run 15's
diagnostic) and E_L1's projected as D7 r (he_el.py's reading), set against rule HE-EL's u_psi. Estimates; nothing here
changes any rule's value or u.

Run:  python helium/checks/w3c/he_el_omega8.py       (the diagnostic)
      python helium/checks/w3c/he_el_omega8.py fp    (the finite-part route's own error measures at omega_psi 7 and 8)
"""
import multiprocessing as mpc
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_d3_own  # noqa: E402
import he_el  # noqa: E402
import he_el3  # noqa: E402


def _prepare(S):
    """he_d3_own.prepare, each rational converted by true division of its two integers (correctly rounded). At
    omega_psi 8 some numerators and denominators exceed the float range, so he_d3_own's float(p) / float(q) raises
    OverflowError; below that the two differ at most in the last bit. he_d3_own.py itself is left as it is."""
    out = []
    for (fa, fb), m in S.items():
        groups = {}
        for (p, q, s), v in m.items():
            if v != 0:
                groups.setdefault(s, []).append((p, q, int(v.p) / int(v.q)))
        out.append((int(fa.p) / int(fa.q), int(fb.p) / int(fb.q), groups))
    return out


he_d3_own.prepare = _prepare


def own_constants(om):
    """psi's own A3, B3, C3, D3 at omega_psi om by rule HE-E3's routes (floats, as printed by those scripts)."""
    g0 = he_d3_own.helium_case(om, verbose=False)["grid 0"]
    a3 = he_d3_own.a3_own_runs()[om]
    return {"A3": mp.mpf(a3), "B3": mp.mpf(g0["B3 per part"]), "C3": mp.mpf(g0["C3"]), "D3": mp.mpf(g0["D3 per part"])}, g0


def stored_steps():
    """E_L1's D6, D7 (alpha^7 m) and rule HE-EL's u_psi, as he_el_output.txt prints them."""
    text = open(os.path.join(HERE, "he_el_output.txt"), encoding="utf-8").read()
    m = re.search(r"E_L1: D6 (\S+), D7 (\S+),", text)
    u = re.search(r"u_psi = max\(.*\) = (\S+)", text)
    s7 = re.search(r"steps of the sum: D6 = (\S+), D7 = (\S+)", text)
    return (mp.mpf(m.group(1)), mp.mpf(m.group(2))), mp.mpf(u.group(1)), (mp.mpf(s7.group(1).rstrip(",")),
                                                                            mp.mpf(s7.group(2)))


def main():
    with mpc.get_context("fork").Pool(2) as pool:
        (c7, _), (c8, g8) = pool.map(own_constants, [7, 8])
    mp.mp.dps = 30
    rule7 = he_el3.consts(7)
    print("diagnostic after rule HE-EL, not part of any rule: E_L3's omega_psi = 8 step (estimates)")
    print("  psi's own constants at omega_psi 7 by the routes used here, against rule HE-E3's CONSTANTS[7]: "
          + ", ".join(f"{k} {mp.nstr(c7[k] - rule7[k], 3)}" for k in ("A3", "B3", "C3", "D3")))
    mp.mp.dps = 40
    print("  psi's own constants at omega_psi 8: " + ", ".join(f"{k} {mp.nstr(c8[k], 15)}" for k in ("A3", "B3", "C3", "D3"))
          + f"  (A3 of the finite-part route {g8['A3']:.12f}, minus he_a3_own's {mp.nstr(mp.mpf(g8['A3']) - c8['A3'], 3)})")
    rows7 = he_el3.load("densex_o5_w7")[1]
    shift = he_el3.estimate(rows7, c7)["I3"] - he_el3.estimate(rows7, rule7)["I3"]
    print(f"  I3[o5w7] with the omega_psi 7 constants of this route minus with rule HE-E3's: {mp.nstr(shift, 3)}")
    I3 = {}
    for om in (5, 6, 7, 8):
        d, rows, rad = he_el3.load(f"densex_o5_w{om}")
        r = he_el3.estimate(rows, c8 if om == 8 else he_el3.consts(om))
        I3[om] = r["I3"]
        print(f"  o5w{om}  N_D {d['N_D']} N_P {d['N_P']}  Q0 {mp.nstr(r['Q0'], 12)}  Q12 {mp.nstr(r['Q12'], 12)}  delta0 "
              f"{mp.nstr(r['d0'], 6)}  T {mp.nstr(r['T'], 9)}  I3 {mp.nstr(r['I3'], 12)}  (fit rms {mp.nstr(r['rms'], 3)}; "
              f"E {mp.nstr(r['fit'][0], 7)}; largest radius {rad:.1e}; R_N(0)/10 {mp.nstr(mp.mpf(d['R_N(0)/10'][0]), 10)})")
    p0 = {om: mp.mpf(he_el3.load(f"densex_o5_w{om}")[0]["R_N(0)/10"][0]) for om in (7, 8)}
    print(f"  k = 0 plateau R_N(0)/10: o5w8 minus o5w7 {mp.nstr(p0[8] - p0[7], 3)}")
    f3, f2 = 2 / (3 * mp.pi), 4 / (3 * mp.pi)
    D = {om: I3[om] - I3[om - 1] for om in (6, 7, 8)}
    print(f"  E_L3 steps in I3: D6 {mp.nstr(D[6], 6)}, D7 {mp.nstr(D[7], 6)}, D8 {mp.nstr(D[8], 6)};  ratios D7/D6 "
          f"{mp.nstr(D[7] / D[6], 4)}, D8/D7 {mp.nstr(D[8] / D[7], 4)};  rule HE-E3's u_omega 2|D7| = {mp.nstr(2 * abs(D[7]), 4)}")
    print(f"  in E_L3: D8 {mp.nstr(f3 * D[8], 5)} (projected by D7 r: {mp.nstr(f3 * D[7] ** 2 / D[6], 5)})")
    (d6_1, d7_1), upsi, (s6, s7) = stored_steps()
    d8 = {"E_L1 (projected)": d7_1 ** 2 / d6_1, "E_L2 (measured, run 15)": f2 * he_el.omega8_reading(),
          "E_L3 (measured here)": f3 * D[8]}
    s8 = mp.fsum(d8.values())
    print("  the sum's next step D8 = " + " + ".join(f"{mp.nstr(v, 4)} [{k}]" for k, v in d8.items())
          + f" = {mp.nstr(s8, 4)}  (alpha^7 m)")
    print(f"  the sum's steps: D6 {mp.nstr(s6, 6)}, D7 {mp.nstr(s7, 6)}, D8 {mp.nstr(s8, 4)};  rule HE-EL's u_psi "
          f"{mp.nstr(upsi, 4)}, |D8|/u_psi = {mp.nstr(abs(s8) / upsi, 3)}, 2|D7| = {mp.nstr(2 * abs(s7), 4)}")
    # reading: E_L1's next step with the third ratio the other two parts showed (E_L2's from run 15, E_L3's here)
    d7_2 = re.search(r"Delta_7 (\S+),", open(os.path.join(HERE, "he_el2_omega8_output.txt"), encoding="utf-8").read())
    r2 = he_el.omega8_reading() / mp.mpf(d7_2.group(1))
    r3 = D[8] / D[7]
    alt = {name: s8 - d8["E_L1 (projected)"] + d7_1 * r for name, r in (("E_L3's", r3), ("E_L2's", r2))}
    print("  reading: with E_L1's next step at the third ratio of " + ", ".join(
        f"{name} ({mp.nstr(r, 3)}): D8 of the sum {mp.nstr(v, 3)}" for (name, v), r in zip(alt.items(), (r3, r2))))
    return {"I3": I3, "D": D, "d8": d8, "s8": s8, "c8": c8}


def _fp_job(om):
    g = he_d3_own.helium_case(om, verbose=False)["grid 0"]
    return om, g


def fp_check():
    """The finite-part route's own error measures at omega_psi 7 and 8 (with _prepare): its A3 against he_a3_own's, the
    poles that must vanish, and the two halves of the region that must agree; and their ratios, 8 over 7."""
    with mpc.get_context("fork").Pool(2) as pool:
        g = dict(pool.map(_fp_job, [7, 8]))
    a3 = he_d3_own.a3_own_runs()
    meas = {}
    for om in (7, 8):
        h = g[om]["halves"]
        meas[om] = {"A3 - he_a3_own": g[om]["A3"] - a3[om], "A3 pole eps^0": g[om]["A3 poles"][0],
                    "A3 pole eps^-1": g[om]["A3 poles"][1], "D3 pole eps^-2": g[om]["poles eps^-o, o >= 2"][2],
                    "halves differ": h[0] - h[1]}
    print("the finite-part route's error measures (zero for exact arithmetic), grid 0, with _prepare:")
    for k in meas[7]:
        print(f"  {k:16s} omega_psi 7 {meas[7][k]: .2e}   omega_psi 8 {meas[8][k]: .2e}   ratio |8/7| "
              f"{abs(meas[8][k] / meas[7][k]):.1f}")
    return meas


if __name__ == "__main__":
    if sys.argv[1:2] == ["fp"]:
        fp_check()
    else:
        main()
