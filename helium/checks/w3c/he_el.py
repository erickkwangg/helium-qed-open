"""W3c: rule HE-EL, E_L of helium 2³S = E_L1 + E_L2 + E_L3, and how the three u combine (run 34; NOTES.md section 46).

THE RULE BELOW WAS FIXED AND PUSHED BEFORE main() WAS FIRST RUN. Before the push only the pieces that do not form the sum
ran (tests/test_w3c_el_rule.py: u_psi on synthetic steps, the term names against the stored outputs, guard gC, the He+
and omega_psi = 8 parsers). A change after its first application is a deviation, to be recorded with its reason.
Everything it gives is an estimate (PREREGISTRATION.md section 2), not a proof.

What was known when it was written, so the rule is not blind to it: the three parts' values, u terms and omega_psi
steps, all pushed (rule HE-E2, run 15, he_el2_output.txt; HE-E3, run 21, he_el3_output.txt; HE-E1, run 33,
he_el1_output.txt), and E_L2's omega_psi = 8 diagnostic (he_el2_omega8_output.txt). While planning the rule I formed,
by mental arithmetic from those printed numbers, the sum's omega_psi steps (about +0.16 and +0.01 in alpha^7 m) and three
candidate psi terms (about 0.02 by the geometric branch, 0.18 by the other branch, 0.86 with the parts' u_omega added),
and about 0.14 for twice the parts' geometric remainders. No script had formed the sum. No value of the lead's (W3) or of any publication was seen.

    Definition (YPP18 sec:rel; NOTES.md section 2). E_L = E_L1 + E_L2 + E_L3 in alpha^7 m, each part with theta(k - 1)
      at k = 1 hartree (PYP21's convention, as rules H-E1 to H-E3 and HI-E).
    Value. E_L* = (2/3pi) I1* + (4/3pi) I2* + (2/3pi) I3*, the three rules' values, recomputed here from their stored
      rows by their own code (he_el1.helium, he_el3.helium, and he_el2's functions in he_el2.helium's order). No new
      row, and no change to any part's rule.
    u, in alpha^7 m: u = u_psi + u_rest.
      u_psi, the size of psi. The three parts are computed on one psi = S(omega_psi) (he_pl2.solve_psi), so their psi
        errors are correlated, and E_L on each psi is the direct measure:
          E_L(S(n)) = (2/3pi) I1[h7sn] + (4/3pi) I2[half, n] + (2/3pi) I3[o5wn],  n = 5, 6, 7
        (the rows on which each rule took its own u_omega), D6 = E_L(S(6)) - E_L(S(5)), D7 = E_L(S(7)) - E_L(S(6)),
          u_psi = max(|D6| + |D7|, 2|D7|, 2 sum_i t_i),
        t_i = |D7_i| |r_i| / (1 - |r_i|) with r_i = D7_i / D6_i, part i's own steps in alpha^7 m (t_i = |D6_i| + |D7_i|
        if |r_i| > 1/2). Why not the parts' geometric branch 2|D7|: the parts' steps cancel in part in the sum and
        shrink at different rates, so the sum's steps need not shrink geometrically even when each part's do, and its
        last step can be small by accident. The first term is the rules' branch for a sequence that is not geometric;
        the third is twice the parts' own geometric remainders added with no cancellation, so u_psi holds even if the
        parts' remaining errors do not cancel.
      u_rest, every other u term of the three rules as each rule computed it, times its prefactor, added linearly
        (section 2; whatever their correlations, a linear sum is the largest their sum can be): E_L1's u_quad, u_basis,
        u_ladder, u_tail, u_BC, u_D; E_L2's quad, ladder, route, tail, const; E_L3's basis, ladder, fit, onset, const,
        cal. The script checks that these and the psi terms (E_L1's u_omega, E_L2's and E_L3's omega) are exactly each
        rule's terms.
    Also printed, under the same rule: E_L(2³S) - E_L(He+ 1S), and the same for each part, with rule HI-E's values
      (hion_el_output.txt; claim P-172), u added linearly.
    Guards (if one fails, the value is exploratory until a deviation says why it may be used):
      gA, each part recomputed here gives what its stored output prints (every printed line of he_el1 and he_el3; for
          E_L2 the lines he_el2.helium prints, rebuilt here from the same functions);
      gB, each part's own guards pass;
      gC, the parts' rows were made on the same psi: for n = 5, 6, 7 the energies stored with el1_h7sn, half_wn and
          densex_o5_wn agree to 1e-25, and those of el1_x8 and densex_o6_w7 (S(7), value sets) with half_w7's.
    Readings, printed, not part of the value or u: the parts' steps and ratios; u_psi by the geometric branch alone and
      with the parts' u_omega added; E_L2's omega_psi = 8 step (a diagnostic, he_el2_omega8_output.txt) with the other
      parts' next steps projected by their own ratios.
    Not covered: 2³P; the comparison with W3 and with published values (task step 6).

Run:  python helium/checks/w3c/he_el.py
"""
import contextlib
import io
import json
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

PSI_TERM = {"E_L1": "u_omega", "E_L2": "omega", "E_L3": "omega"}
REST = {"E_L1": ("u_quad", "u_basis", "u_ladder", "u_tail", "u_BC", "u_D"),
        "E_L2": ("quad", "ladder", "route", "tail", "const"),
        "E_L3": ("basis", "ladder", "fit", "onset", "const", "cal")}
OMEGA_SETS = {"E_L1": {n: f"h7s{n}" for n in (5, 6, 7)}, "E_L2": {n: f"half{n}" for n in (5, 6, 7)},
              "E_L3": {n: f"o5w{n}" for n in (5, 6, 7)}}
GC_TOL = mp.mpf("1e-25")


def prefactors():
    return {"E_L1": 2 / (3 * mp.pi), "E_L2": 4 / (3 * mp.pi), "E_L3": 2 / (3 * mp.pi)}


def u_psi(steps):
    """steps: {part: (D6_i, D7_i)} in alpha^7 m. Returns u_psi of the rule and its three candidates."""
    D6 = mp.fsum(s[0] for s in steps.values())
    D7 = mp.fsum(s[1] for s in steps.values())
    t = {}
    for p, (d6, d7) in steps.items():
        r = d7 / d6
        t[p] = abs(d7) * abs(r) / (1 - abs(r)) if abs(r) <= mp.mpf(1) / 2 else abs(d6) + abs(d7)
    cand = {"nongeometric": abs(D6) + abs(D7), "twice_D7": 2 * abs(D7), "parts_tails": 2 * mp.fsum(t.values())}
    return max(cand.values()), {"D6": D6, "D7": D7, "t": t, "candidates": cand}


def lines_in(text, stored):
    """gA: every non-empty line of text appears in the stored output."""
    new = [line for line in text.split("\n") if line.strip()]
    return bool(new) and all(line in stored for line in new)


def stored(name):
    return open(os.path.join(HERE, name), encoding="utf-8").read()


def part_el1():
    import he_el1
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), mp.workdps(30):
        out = he_el1.helium()
    return {"I": out["I1"], "u_terms": dict(out["terms"]), "sets": dict(out["I1_sets"]),
            "guards": all(out["guards"].values()), "gA": lines_in(buf.getvalue(), stored("he_el1_output.txt"))}


def part_el3():
    import he_el3
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), mp.workdps(40):
        res, u = he_el3.helium()
    text = buf.getvalue()
    gline = [line for line in text.split("\n") if line.strip().startswith("guards:")]
    ok = len(gline) == 1 and gline[0].count("-> True") == 4 and "-> False" not in gline[0]
    return {"I": res["o6w7"]["I3"], "u_terms": dict(u), "sets": {n: r["I3"] for n, r in res.items()},
            "guards": ok, "gA": lines_in(text, stored("he_el3_output.txt"))}


def part_el2():
    """he_el2.helium's computation, line for line, returning its numbers; its printed lines rebuilt for gA."""
    import he_el2
    mp.mp.dps = 40
    names = ["halfx_w5", "halfx2_w5", "half_w5", "half_w6", "half_w7", "half_x1r1_w5"]
    data = {n: he_el2.load(n) for n in names}
    consts = {om: he_el2.psi_constants(om) for om in (5, 6, 7)}
    mp.mp.dps = 40
    g1 = {n: abs(mp.mpf(d["P_N(0)"][0]) - mp.mpf(d["P0_exact"])) for n, (d, _, _) in data.items()}
    g4 = max(r for _, _, r in data.values())
    rx, rx2 = data["halfx_w5"][1], data["halfx2_w5"][1]
    ext = {k: rx2[k] + (rx2[k] - rx[k]) / 3 for k in rx2}
    W = he_el2.weights()
    p2 = sorted((mp.mpf(k), k) for k, (p, _) in W.items() if p == "P2")
    k_top, k_mid = p2[-1], min(p2, key=lambda t: abs(t[0] - 1334))
    q = ((rx2[k_top[1]] - rx[k_top[1]]) / mp.sqrt(k_top[0])) / ((rx2[k_mid[1]] - rx[k_mid[1]]) / mp.sqrt(k_mid[0]))
    res = {"ext": he_el2.estimate(ext, consts[5]), "halfx2": he_el2.estimate(rx2, consts[5]),
           "halfx": he_el2.estimate(rx, consts[5]), "route": he_el2.estimate(data["half_x1r1_w5"][1], consts[5])}
    for om in (5, 6, 7):
        res[f"half{om}"] = he_el2.estimate(data[f"half_w{om}"][1], consts[om])
    I2 = res["ext"]["I2"] + res["half7"]["I2"] - res["half5"]["I2"]
    D6, D7 = res["half6"]["I2"] - res["half5"]["I2"], res["half7"]["I2"] - res["half6"]["I2"]
    geometric = abs(D7) <= abs(D6) / 2
    u = {"quad": he_el2.U_QUAD, "ladder": 2 * abs(res["halfx2"]["I2"] - res["halfx"]["I2"]),
         "route": abs(res["route"]["I2"] - res["ext"]["I2"]),
         "tail": max(abs(res["ext"]["T_a"] - res["ext"]["T"]), abs(res["ext"]["T_b"] - res["ext"]["T"]))
         + mp.mpf("0.005") * abs(res["ext"]["T"]),
         "omega": 2 * abs(D7) if geometric else max(abs(D6) + abs(D7), 2 * abs(D7)), "const": he_el2.U_CONST}
    pref = 4 / (3 * mp.pi)
    ok = {"g1": all(v < mp.mpf("1e-3") for v in g1.values()), "g2": 0.67 < q < 1.5, "g3": res["ext"]["rms"] < 1,
          "g4": g4 < 1e-30}
    text = [f"  {name:7s} Q0 {mp.nstr(r['Q0'], 12)}  Q12 {mp.nstr(r['Q12'], 12)}  T {mp.nstr(r['T'], 8)}  "
            f"I2 {mp.nstr(r['I2'], 12)}  (fit rms {mp.nstr(r['rms'], 3)}, T_a {mp.nstr(r['T_a'], 8)}, T_b {mp.nstr(r['T_b'], 8)})"
            for name, r in res.items()]
    text.append(f"  I2* = {mp.nstr(I2, 12)};  u terms: " + ", ".join(f"{k} {mp.nstr(v, 3)}" for k, v in u.items())
                + ("" if geometric else "  [omega does not converge geometrically]"))
    text.append(f"  guards: g1 " + ", ".join(f"{n} {mp.nstr(v, 2)}" for n, v in g1.items())
                + f" -> {ok['g1']};  g2 q = {mp.nstr(q, 4)} -> {ok['g2']};  "
                f"g3 rms {mp.nstr(res['ext']['rms'], 3)} -> {ok['g3']};  g4 {g4:.1e} -> {ok['g4']}")
    text.append(f"  E_L2(2³S) = {mp.nstr(pref * I2, 10)}  u = {mp.nstr(pref * sum(u.values()), 3)}  (alpha^7 m)")
    return {"I": I2, "u_terms": u, "sets": {n: r["I2"] for n, r in res.items()}, "guards": all(ok.values()),
            "gA": lines_in("\n".join(text), stored("he_el2_output.txt"))}


def same_psi():
    """gC: the energy of psi stored with each part's rows, by set."""
    def e_of(path):
        with mp.workdps(60):
            return mp.mpf(json.load(open(os.path.join(HERE, path)))["E"])
    groups = {n: [f"he_el1_rows/el1_h7s{n}.json", f"he_el2_rows/half_w{n}.json", f"he_el3_rows/densex_o5_w{n}.json"]
              for n in (5, 6, 7)}
    groups["7v"] = ["he_el2_rows/half_w7.json", "he_el1_rows/el1_x8.json", "he_el3_rows/densex_o6_w7.json"]
    spread = {}
    with mp.workdps(60):
        for g, paths in groups.items():
            es = [e_of(p) for p in paths]
            spread[g] = max(abs(e - es[0]) for e in es)
    return spread, all(v < GC_TOL for v in spread.values())


def hion():
    """Rule HI-E's printed values: {part: (value, u)} for E_L1, E_L2, E_L3 and E_L of He+(1S)."""
    out = {}
    for line in stored("hion_el_output.txt").split("\n"):
        m = re.match(r"^\s*(E_L\d?)\(He\+, 1S\) = (\S+)\s+u = (\S+)", line)
        if m:
            out[m.group(1)] = (mp.mpf(m.group(2)), mp.mpf(m.group(3)))
    assert set(out) == {"E_L1", "E_L2", "E_L3", "E_L"}, out
    return out


def omega8_reading():
    """E_L2's omega_psi = 8 step in I2 (he_el2_omega8_output.txt, a diagnostic after rule HE-E2)."""
    m = re.search(r"Delta_8 (\S+);", stored("he_el2_omega8_output.txt"))
    return mp.mpf(m.group(1))


def main():
    parts = {"E_L2": part_el2(), "E_L3": part_el3(), "E_L1": part_el1()}
    mp.mp.dps = 30
    f = prefactors()
    for p, d in parts.items():
        assert set(d["u_terms"]) == set(REST[p]) | {PSI_TERM[p]}, (p, sorted(d["u_terms"]))
    print("rule HE-EL (he_el.py, NOTES.md section 46): E_L(2³S) = E_L1 + E_L2 + E_L3 (alpha^7 m; estimates)")
    order = ("E_L1", "E_L2", "E_L3")
    val = {p: f[p] * parts[p]["I"] for p in order}
    upart = {p: f[p] * mp.fsum(parts[p]["u_terms"].values()) for p in order}
    for p in order:
        print(f"  {p}: {mp.nstr(val[p], 10)}  u {mp.nstr(upart[p], 3)}  (its rule's psi term "
              f"{mp.nstr(f[p] * parts[p]['u_terms'][PSI_TERM[p]], 3)}, the rest {mp.nstr(f[p] * mp.fsum(parts[p]['u_terms'][t] for t in REST[p]), 3)})")
    # psi's size, by the sum on each psi
    el_n = {n: mp.fsum(f[p] * parts[p]["sets"][OMEGA_SETS[p][n]] for p in order) for n in (5, 6, 7)}
    steps = {p: (f[p] * (parts[p]["sets"][OMEGA_SETS[p][6]] - parts[p]["sets"][OMEGA_SETS[p][5]]),
                 f[p] * (parts[p]["sets"][OMEGA_SETS[p][7]] - parts[p]["sets"][OMEGA_SETS[p][6]])) for p in order}
    upsi, info = u_psi(steps)
    assert abs(info["D6"] - (el_n[6] - el_n[5])) < mp.mpf("1e-20") and abs(info["D7"] - (el_n[7] - el_n[6])) < mp.mpf("1e-20")
    print("  E_L on each psi (the parts' omega-study rows: E_L1 h7sn, E_L2 half n, E_L3 o5wn): "
          + ", ".join(f"S({n}) {mp.nstr(el_n[n], 10)}" for n in (5, 6, 7)))
    print(f"  steps of the sum: D6 = {mp.nstr(info['D6'], 6)}, D7 = {mp.nstr(info['D7'], 6)}")
    for p in order:
        d6, d7 = steps[p]
        print(f"    {p}: D6 {mp.nstr(d6, 6)}, D7 {mp.nstr(d7, 6)}, ratio {mp.nstr(d7 / d6, 4)}, geometric remainder t "
              f"{mp.nstr(info['t'][p], 4)}")
    c = info["candidates"]
    print(f"  u_psi = max(|D6| + |D7| = {mp.nstr(c['nongeometric'], 4)}, 2|D7| = {mp.nstr(c['twice_D7'], 4)}, "
          f"2 sum t = {mp.nstr(c['parts_tails'], 4)}) = {mp.nstr(upsi, 4)}")
    rest = {(p, t): f[p] * parts[p]["u_terms"][t] for p in order for t in REST[p]}
    urest = mp.fsum(rest.values())
    print("  u_rest = " + mp.nstr(urest, 4) + ": " + "; ".join(f"{p} {t} {mp.nstr(v, 3)}" for (p, t), v in rest.items()))
    total = mp.fsum(val.values())
    u = upsi + urest
    print(f"\n  **E_L(2³S) = {mp.nstr(total, 9)} with u {mp.nstr(u, 3)}** (alpha^7 m; an estimate)")
    print(f"  u = u_psi {mp.nstr(upsi, 3)} + u_rest {mp.nstr(urest, 3)}")
    he = hion()
    print("  minus He+(1S) (rule HI-E, hion_el_output.txt; u added linearly):")
    for p in order:
        print(f"    {p}(2³S) - {p}(He+) = {mp.nstr(val[p] - he[p][0], 9)}  u {mp.nstr(upart[p] + he[p][1], 3)}")
    print(f"    E_L(2³S) - E_L(He+) = {mp.nstr(total - he['E_L'][0], 9)}  u {mp.nstr(u + he['E_L'][1], 3)}")
    # guards
    spread, gc = same_psi()
    ok = {"gA": all(parts[p]["gA"] for p in order), "gB": all(parts[p]["guards"] for p in order), "gC": gc}
    print(f"  guard gA (each part reproduces its stored output): " + ", ".join(f"{p} {parts[p]['gA']}" for p in order)
          + f" -> {'pass' if ok['gA'] else 'FAIL'}")
    print(f"  guard gB (each part's own guards): " + ", ".join(f"{p} {parts[p]['guards']}" for p in order)
          + f" -> {'pass' if ok['gB'] else 'FAIL'}")
    print(f"  guard gC (same psi, stored energies agree < 1e-25): "
          + ", ".join(f"{g if isinstance(g, str) else 'S(' + str(g) + ')'} {mp.nstr(v, 3)}" for g, v in spread.items())
          + f" -> {'pass' if ok['gC'] else 'FAIL'}")
    print(f"  all guards {'pass' if all(ok.values()) else 'do NOT all pass: the value is exploratory'}")
    # readings
    lin = mp.fsum(f[p] * parts[p]["u_terms"][PSI_TERM[p]] for p in order)
    print(f"  reading: u_psi by the geometric branch alone, 2|D7|, {mp.nstr(c['twice_D7'], 3)}; with the parts' psi terms "
          f"added linearly, {mp.nstr(lin, 3)} (u would be {mp.nstr(c['twice_D7'] + urest, 3)} and {mp.nstr(lin + urest, 3)})")
    d8_2 = f["E_L2"] * omega8_reading()
    proj = {"E_L1": steps["E_L1"][1] ** 2 / steps["E_L1"][0], "E_L2": d8_2,
            "E_L3": steps["E_L3"][1] ** 2 / steps["E_L3"][0]}
    print(f"  reading: next steps D8 (E_L2 measured, diagnostic; E_L1 and E_L3 projected as D7 r): "
          + ", ".join(f"{p} {mp.nstr(v, 4)}" for p, v in proj.items()) + f"; sum {mp.nstr(mp.fsum(proj.values()), 4)}")
    return {"E_L": total, "u": u, "u_psi": upsi, "u_rest": urest, "parts": val, "u_parts": upart, "guards": ok,
            "steps": steps, "info": info, "el_n": el_n}


if __name__ == "__main__":
    main()
