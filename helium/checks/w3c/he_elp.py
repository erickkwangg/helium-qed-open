"""W3c: rule HE2P-EL, E_L of helium 2³P = E_L1 + E_L2 + E_L3, and how the three u combine (run 125; NOTES.md section 141).

THE RULE BELOW WAS FIXED AND PUSHED BEFORE main() WAS FIRST RUN, while E_L1 and E_L3 of 2³P did not exist: rule
HE2P-E1's rows are task W3c4's (one job of 25 made, `ver C4 Pe`) and rule HE2P-E3's are task W3c2's (r2_w5, ext_w5 and
r2_w6 made, one panel of r2_w7's six, no half_w6), and neither rule has been applied. Before the push only the pieces
that do not form the sum ran (tests/test_w3c_elp_rule.py): the combination and the readings on synthetic parts, guard gC
on the stored records, gA's line test, the parsers of the stored 2³S and He+ outputs, and part_el2, which recomputes
E_L2 of 2³P (rule HE2P-E2, applied in run 49). A change after its first application is a deviation, to be recorded with
its reason. Everything it gives is an estimate (PREREGISTRATION.md section 2), not a proof.

What was known when it was written, so the rule is not blind to it: E_L2(2³P), its u terms and its Phi steps (rule
HE2P-E2, he_el2p_output.txt: in I2, D6 = -1.742 and D7 = +1.569, which do not converge geometrically); the 2³S values
(rule HE-EL, he_el_output.txt) and He+'s (rule HI-E, hion_el_output.txt). No row of E_L1's or E_L3's sets was read and no
integral of them over k was formed; no value of the lead's (W3) or of any publication was seen.

    Definition (YPP18 sec:rel; NOTES.md section 2). E_L = E_L1 + E_L2 + E_L3 in alpha^7 m, each part with theta(k - 1)
      at k = 1 hartree (PYP21's convention, as rules HI-E and HE-EL).
    Value. E_L* = (2/3pi) I1* + (4/3pi) I2* + (2/3pi) I3*, the three rules' values, recomputed here from their stored
      records by their own code (he_el1p_rule.value, he_el2p.helium, he_el3p.helium). No new row and no change to any
      part's rule.
    u, in alpha^7 m: u = u(E_L1) + u(E_L2) + u(E_L3): every u term of the three rules as each rule computed it, times its
      prefactor, added linearly (PREREGISTRATION.md section 2), the Phi terms included (E_L1's u_phi, E_L2's omega,
      E_L3's u_omega). The script checks that the terms are exactly each rule's. Unlike rule HE-EL's u_psi for 2³S, no
      credit is taken for a correlation of the parts' Phi errors, because:
      (1) E_L1 has rows at Phi(6) and Phi(7) only (rule HE2P-E1), so the sum on each Phi has one complete step, 6 -> 7,
          and one step of a sum whose parts cancel can be small by accident (rule HE-EL's reason for not using the
          geometric branch alone);
      (2) E_L2's Phi steps do not converge geometrically (D7/D6 = -0.90), so rule HE-EL's u_psi carried over would count
          E_L2's |D6| + |D7| twice (its third term, 2 sum t_i, with t_i = |D6_i| + |D7_i| when |r_i| > 1/2), where
          E_L2's own rule counts it once: the formula was made for parts whose steps shrink geometrically;
      (3) the linear sum is the largest the parts' errors can add to under each part's own rule, whatever their
          correlation.
      What this gives up: the cancellation of E_L2's and E_L3's psi steps that rule HE-EL used for 2³S (u_psi 0.199
      against 0.856 linear). The readings below print what a correlated u_Phi would be, for the comparison's discussion
      only.
    Also printed, under the same rule, with u added linearly:
      E_L(2³P) - E_L(He+ 1S), per part and in total, with rule HI-E's values (hion_el_output.txt; claim P-172);
      E_L(2³P) - E_L(2³S), the parts' share of the 2³S - 2³P transition, E(2³P) - E(2³S), per part and in total, with
        rule HE-EL's printed values (he_el_output.txt).
    Guards (if one fails, the value is exploratory until a deviation says why it may be used):
      gA, each part recomputed here prints what its stored output holds: every non-empty line of the printout of
          he_el1p_rule.value is in he_el1p_rule_value_output.txt, of he_el2p.helium in he_el2p_output.txt, and of
          he_el3p.helium in he_el3p_output.txt (the runs that apply rules HE2P-E1 and HE2P-E3 store their printouts
          under these two names; a missing file fails gA);
      gB, each part's own guards pass (he_el1p_rule.value's "passed", he_el2p.helium's ok, every guard of he_el3p);
      gC, the parts' rows were made on the same Phi: for omega = 5, 6 and 7 the energies stored with the parts' records
          agree to 1e-18 (E_L1: every P_ver record in he_el1p_rule_rows/, 20 digits; E_L2: every record in
          he_el2p_rows/; E_L3: every file of he_el3p_rows/ that stores E, the group and panel files), and each omega
          has records of every part that uses it (5: E_L2 and E_L3; 6 and 7: all three).
    Readings, printed, not part of the value or u: each part's Phi steps in alpha^7 m (E_L1 on M5 with omega 5's T2
      steps, 6 -> 7, as its u_phi; E_L2 on r2 and E_L3 on R2, 5 -> 6 and 6 -> 7, as their u_omega); the sum's step
      6 -> 7 (all three parts) and 5 -> 6 (E_L2 and E_L3 only); u_Phi by the sum's geometric branch, 2|D7|; and rule
      HE-EL's u_psi (he_el.u_psi) on E_L2 + E_L3 plus E_L1's u_phi.
    Not covered: the comparison with W3 and with published values (task step 6, by a script written before it is run).

Run:  python helium/checks/w3c/he_elp.py        (prints the value; store the printout as he_elp_output.txt)
"""
import contextlib
import glob
import io
import json
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

RULE = "HE2P-EL (W3c run 125; NOTES.md section 141)"
ORDER = ("E_L1", "E_L2", "E_L3")
PHI_TERM = {"E_L1": "u_phi", "E_L2": "omega", "E_L3": "u_omega"}
TERMS = {"E_L1": ("u_quad", "u_tail", "u_forms", "u_BC", "u_D", "u_phi", "u_ch", "u_sep", "u_ladder", "u_extra",
                  "u_steep", "u_basis"),
         "E_L2": ("quad", "density", "omega", "tail", "const"),
         "E_L3": ("u_dens", "u_omega", "u_reach", "u_fit", "u_onset", "u_const", "u_cal", "u_quad")}
STORED = {"E_L1": "he_el1p_rule_value_output.txt", "E_L2": "he_el2p_output.txt", "E_L3": "he_el3p_output.txt"}
GC_TOL = mp.mpf("1e-18")
GC_NEED = {5: ("E_L2", "E_L3"), 6: ORDER, 7: ORDER}
FOLDERS = {"E_L1": "he_el1p_rule_rows", "E_L2": "he_el2p_rows", "E_L3": "he_el3p_rows"}


def prefactors():
    return {"E_L1": 2 / (3 * mp.pi), "E_L2": 4 / (3 * mp.pi), "E_L3": 2 / (3 * mp.pi)}


def lines_in(text, stored_text):
    """gA: every non-empty line of text appears in the stored output (False if there is none)."""
    new = [line for line in text.split("\n") if line.strip()]
    return bool(new) and stored_text is not None and all(line in stored_text for line in new)


def stored(name):
    path = os.path.join(HERE, name)
    return open(path, encoding="utf-8").read() if os.path.exists(path) else None


# ------------------------------------------------------------------------------------------ the parts, by their rules

def part_el2():
    """Rule HE2P-E2 (he_el2p.helium) recomputed, its printout captured; Phi(5) to Phi(7) on r2 for the readings."""
    import he_el2p as m
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), mp.workdps(40):
        I2, u, ok = m.helium()
    with mp.workdps(40):
        res = {}
        for n, om in m.BASES.items():                     # helium()'s own steps, for the per-set values
            d, rows = m.load(n)
            res[n] = m.estimate(rows, m.constants(om), mp.mpf(d["A_D"]), mp.mpf(d["k0"]))
        assert m.combine(res)[0] == I2
        phi = {5: res["r2_w5"]["I2"], 6: res["r2_w6"]["I2"], 7: res["r2_w7"]["I2"]}
    return {"I": I2, "u_terms": dict(u), "phi": phi, "guards": bool(ok), "text": buf.getvalue()}


def part_el3():
    """Rule HE2P-E3 (he_el3p.helium) recomputed, its printout captured; Phi(5) to Phi(7) on R2 for the readings."""
    import he_el3p as m
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), mp.workdps(40):
        value, u, g = m.helium()
    with mp.workdps(40):
        phi = {}
        for s, om in (("r2_w5", 5), ("r2_w6", 6), ("r2_w7", 7)):     # helium()'s own estimate of these sets
            rows, poles, _ = m.load(s)
            phi[om] = m.estimate(rows, m.constants(om), poles)["I3"]
    return {"I": value, "u_terms": dict(u), "phi": phi, "guards": all(bool(v) for v in g.values()),
            "text": buf.getvalue()}


def part_el1():
    """Rule HE2P-E1 (he_el1p_rule.value) recomputed, its printout captured; its Phi(6) and Phi(7) on M5 with omega 5's
    T2 steps (the pair its u_phi takes) for the readings."""
    import he_el1p_rule as m
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), mp.workdps(m.DPS):
        out = m.value()
    phi = {6: out["I"]["M5 6 step"], 7: out["I"]["M5 7 step"]}
    return {"I": out["I1"], "u_terms": dict(out["u"]), "phi": phi, "guards": bool(out["passed"]),
            "text": buf.getvalue()}


# ------------------------------------------------------------------------------------------- the rule's arithmetic

def combine(parts):
    """The value and u of the rule from the three parts (dicts with "I" and "u_terms", in each rule's own integral)."""
    f = prefactors()
    for p in ORDER:
        assert set(parts[p]["u_terms"]) == set(TERMS[p]), (p, sorted(parts[p]["u_terms"]))
    val = {p: f[p] * parts[p]["I"] for p in ORDER}
    upart = {p: f[p] * mp.fsum(parts[p]["u_terms"].values()) for p in ORDER}
    uphi = {p: f[p] * parts[p]["u_terms"][PHI_TERM[p]] for p in ORDER}
    return {"E_L": mp.fsum(val.values()), "u": mp.fsum(upart.values()), "parts": val, "u_parts": upart,
            "u_phi_parts": uphi, "u_phi": mp.fsum(uphi.values()), "u_rest": mp.fsum(upart.values()) - mp.fsum(uphi.values())}


def readings(parts):
    """The parts' Phi steps in alpha^7 m, the sum's, and two correlated u_Phi (not part of the rule's u)."""
    import he_el
    f = prefactors()
    steps = {p: {n: f[p] * (parts[p]["phi"][n] - parts[p]["phi"][n - 1]) for n in (6, 7)
                 if n in parts[p]["phi"] and n - 1 in parts[p]["phi"]} for p in ORDER}
    D7 = mp.fsum(steps[p][7] for p in ORDER)
    D6_23 = steps["E_L2"][6] + steps["E_L3"][6]
    upsi23, info = he_el.u_psi({p: (steps[p][6], steps[p][7]) for p in ("E_L2", "E_L3")})
    return {"steps": steps, "D7": D7, "D6_23": D6_23, "D7_23": steps["E_L2"][7] + steps["E_L3"][7],
            "twice_D7": 2 * abs(D7), "u_psi_23": upsi23, "info_23": info,
            "he_el_23_plus_phi1": upsi23 + f["E_L1"] * parts["E_L1"]["u_terms"]["u_phi"]}


def hion():
    """Rule HI-E's printed values: {part: (value, u)} for E_L1, E_L2, E_L3 and E_L of He+(1S)."""
    import he_el
    return he_el.hion()


def triplet_s():
    """Rule HE-EL's printed values for 2³S (he_el_output.txt): {part: (value, u)}, parts and total."""
    out = {}
    for line in (stored("he_el_output.txt") or "").split("\n"):
        m = re.match(r"^\s*(E_L\d): (\S+)\s+u (\S+)\s+\(its rule's psi term", line)
        if m:
            out[m.group(1)] = (mp.mpf(m.group(2)), mp.mpf(m.group(3)))
        m = re.search(r"\*\*E_L\(2³S\) = (\S+) with u (\S+)\*\*", line)
        if m:
            out["E_L"] = (mp.mpf(m.group(1)), mp.mpf(m.group(2)))
    assert set(out) == {"E_L1", "E_L2", "E_L3", "E_L"}, sorted(out)
    return out


def energies():
    """gC's inputs: {omega: [(part, file, E)]}, the energy of Phi stored with each record of the three parts."""
    out = {}
    with mp.workdps(60):
        for part, folder in FOLDERS.items():
            for path in sorted(glob.glob(os.path.join(HERE, folder, "*.json"))):
                d = json.load(open(path, encoding="utf-8"))
                om = d.get("omega_phi") if part == "E_L1" else d.get("omega")
                if "E" in d and om is not None:           # E_L1: P_ver records only (P_pwf's store no E of Phi)
                    out.setdefault(int(om), []).append((part, os.path.relpath(path, HERE), mp.mpf(d["E"])))
    return out


def same_phi(groups=None):
    """gC: per omega the spread of the stored energies, the parts that have records, and the count; and the verdict."""
    groups = energies() if groups is None else groups
    spread, ok = {}, True
    with mp.workdps(60):
        for om in (5, 6, 7):
            es = groups.get(om, [])
            have = sorted({p for p, _, _ in es})
            s = max((abs(e - es[0][2]) for _, _, e in es), default=mp.inf)
            spread[om] = (s, have, len(es))
            ok = ok and set(GC_NEED[om]) <= set(have) and s < GC_TOL
    return spread, ok


# ------------------------------------------------------------------------------------------------------------ value

def main(parts=None, synthetic=False, show=True):
    if parts is None:
        parts = {"E_L2": part_el2(), "E_L3": part_el3(), "E_L1": part_el1()}
    with mp.workdps(30):
        c = combine(parts)
        r = readings(parts)
        he, s3 = hion(), triplet_s()
        spread, gc = same_phi()
        ga = {p: lines_in(parts[p].get("text", ""), stored(STORED[p])) for p in ORDER}
        ok = {"gA": all(ga.values()), "gB": all(parts[p]["guards"] for p in ORDER), "gC": gc}
        f = prefactors()
        L = [("SYNTHETIC PARTS, NOT HELIUM: " if synthetic else "")
             + f"rule {RULE}: E_L(2³P) = E_L1 + E_L2 + E_L3 (alpha^7 m; estimates)"]
        for p in ORDER:
            L.append(f"  {p}: {mp.nstr(c['parts'][p], 10)}  u {mp.nstr(c['u_parts'][p], 3)}  (its rule's Phi term "
                     f"{PHI_TERM[p]} {mp.nstr(c['u_phi_parts'][p], 3)}, the rest "
                     f"{mp.nstr(c['u_parts'][p] - c['u_phi_parts'][p], 3)})")
        L.append(f"\n  **E_L(2³P) = {mp.nstr(c['E_L'], 9)} with u {mp.nstr(c['u'], 3)}** (alpha^7 m; an estimate)")
        L.append(f"  u = the parts' u added linearly: their Phi terms {mp.nstr(c['u_phi'], 3)} + the rest "
                 f"{mp.nstr(c['u_rest'], 3)}")
        L.append("  minus He+(1S) (rule HI-E, hion_el_output.txt; u added linearly):")
        for p in ORDER:
            L.append(f"    {p}(2³P) - {p}(He+) = {mp.nstr(c['parts'][p] - he[p][0], 9)}  u "
                     f"{mp.nstr(c['u_parts'][p] + he[p][1], 3)}")
        L.append(f"    E_L(2³P) - E_L(He+) = {mp.nstr(c['E_L'] - he['E_L'][0], 9)}  u {mp.nstr(c['u'] + he['E_L'][1], 3)}")
        L.append("  minus 2³S (rule HE-EL, he_el_output.txt; u added linearly), the share of E(2³P) - E(2³S):")
        for p in ORDER:
            L.append(f"    {p}(2³P) - {p}(2³S) = {mp.nstr(c['parts'][p] - s3[p][0], 9)}  u "
                     f"{mp.nstr(c['u_parts'][p] + s3[p][1], 3)}")
        L.append(f"    E_L(2³P) - E_L(2³S) = {mp.nstr(c['E_L'] - s3['E_L'][0], 9)}  u {mp.nstr(c['u'] + s3['E_L'][1], 3)}")
        L.append("  guard gA (each part reproduces its stored output): "
                 + ", ".join(f"{p} {ga[p]} ({STORED[p]})" for p in ORDER) + f" -> {'pass' if ok['gA'] else 'FAIL'}")
        L.append("  guard gB (each part's own guards): " + ", ".join(f"{p} {parts[p]['guards']}" for p in ORDER)
                 + f" -> {'pass' if ok['gB'] else 'FAIL'}")
        L.append(f"  guard gC (same Phi, stored energies agree < {mp.nstr(GC_TOL, 1)}): "
                 + "; ".join(f"Phi({om}) {mp.nstr(s, 3)} over {n} records of {', '.join(h)}"
                             for om, (s, h, n) in spread.items()) + f" -> {'pass' if ok['gC'] else 'FAIL'}")
        L.append(f"  all guards {'pass' if all(ok.values()) else 'do NOT all pass: the value is exploratory'}")
        st = r["steps"]
        L.append("  reading, the Phi steps (alpha^7 m): " + "; ".join(
            f"{p} " + ", ".join(f"{n - 1} -> {n} {mp.nstr(v, 5)}" for n, v in sorted(st[p].items())) for p in ORDER))
        L.append(f"  reading, the sum's steps: 6 -> 7 {mp.nstr(r['D7'], 5)} (all three parts); 5 -> 6 "
                 f"{mp.nstr(r['D6_23'], 5)} (E_L2 and E_L3 only; E_L2 + E_L3 6 -> 7 {mp.nstr(r['D7_23'], 5)})")
        L.append(f"  reading, u_Phi: as used (linear) {mp.nstr(c['u_phi'], 4)}; the sum's geometric branch 2|D7| "
                 f"{mp.nstr(r['twice_D7'], 4)}; rule HE-EL's u_psi on E_L2 + E_L3 ({mp.nstr(r['u_psi_23'], 4)}) plus "
                 f"E_L1's u_phi, {mp.nstr(r['he_el_23_plus_phi1'], 4)}")
        if show:
            print("\n".join(L))
        return {"E_L": c["E_L"], "u": c["u"], "combine": c, "readings": r, "guards": ok, "gA": ga, "gC": spread,
                "lines": L, "minus_hion": c["E_L"] - he["E_L"][0], "minus_2S": c["E_L"] - s3["E_L"][0]}


if __name__ == "__main__":
    main()
