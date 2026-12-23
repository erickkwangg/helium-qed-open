"""W3c (blind checker), run 4: E_L of the hydrogen-like ion He+(1S), Z = 2, from the stored Z = 1 rules by exact
scaling (rule HI-E). One electron: no helium number, nothing of the lead's.

THE ESTIMATOR, ITS u AND ITS GUARDS ARE FIXED HERE, BEFORE ANY VALUE OF E_L1, E_L3 OR E_L OF He+ EXISTS (run 4, rule
HI-E), and before PYP21's He+ row (its Table 5, `tab:ma7`) or the hydrogenic formula for that row in its section
"Results" was read. Pushed before the first application; the output is stored as hion_el_output.txt. Seen before this
rule was written, and disclosed here: the stored Z = 1 values of rules H-E1 to H-E3 and rule H-E2's direct Z = 2 value
(all pushed in runs 1 to 3), and JCP05's typed hydrogen values (compare_hyd_output.txt). Run 4's breach of the blind
rule (NOTES.md section 0) showed no one-electron number and no He+ number. Nothing below depends on a value of the ion.

Definition. PYP21 = arXiv:2103.01037v2 (hea7lamb_v2.tex, the subsection "Relativistic correction to the Bethe
logarithm", source lines 165 to 198, read in run 4): E_L^(7) = E_L1 + E_L2 + E_L3, each "defined as remainders after
dropping lambda-divergent terms ~ lambda^2, lambda, ln lambda, and ln^2 lambda", with the cutoff Lambda = lambda alpha^2
(in units of m), that is lambda hartree, the same for every Z. That is YPP18's theta(k - 1) at k = 1 hartree, the cut of
rules H-E1 to H-E3 (NOTES.md sections 2 and 7). Units alpha^7 m. (JCP05's cut is at lambda Z^2 hartree instead; the two
are the same only for Z = 1.)

The law. For H = p^2/2 - Z/r the substitution r -> r/Z gives P_Li(k; Z) = Z^2 P_Li(k/Z^2; 1) for i = 1, 2, 3 (H^(4) and
delta j scale as Z^4 and Z^3, p as Z, each resolvent as Z^-2, T as Z^0 and W as Z^-1), so k P_Li(k; Z) = Z^4 g_i(k/Z^2).
Its large-k constants are then F3 = Z^2 f3, A = Z^4 a, B = Z^5 b, C = Z^6 c and D = Z^6 (d - 2 c ln Z), with f3, a, b,
c, d those of Z = 1; the constants coded in hyd_el1, hyd_el2 and hyd_el3 have this form (guard g3). Putting k = Z^2 u in

    I_i(Z) = int_0^inf dk [k P_Li - F3 k - A - B/sqrt(k) - (C ln k + D)/k theta(k - 1)]      (F3 only for i = 3)

leaves one change: the cut moves from u = 1 to u = Z^-2. Hence, exactly (SymPy in tests/test_w3c_hion.py),

    I_i(Z) = Z^6 [I_i(1) + 2 c_i ln^2 Z - 2 d_i ln Z],

with c_i = C_i and d_i = D_i at Z = 1 as the rules use them: c1 = 1, d1 = -11/2 + 7 ln 2 (rule H-E1, D1 projected onto
L = 0); c2 = 2, d2 = 9 - 10 ln 2 (rule H-E2); c3 = -8, d3 = -10 + 24 ln 2 (rule H-E3, D3 projected).

Estimator (rule HI-E), Z = 2:
  I1(2) and I3(2) by the law from the stored I1(1) and I3(1) (the lines "Z = 1: I1 = ..." of hyd_el1_output.txt and
  "Z = 1: I3 = ..." of hyd_el3_output.txt, 14 digits); I2(2) = rule H-E2's direct Z = 2 value (the line "Z = 2: I2 = ..."
  of hyd_el2_output.txt);
  E_L1 = (2/3pi) I1(2), E_L2 = (4/3pi) I2(2), E_L3 = (2/3pi) I3(2), and E_L(He+, 1S) = E_L1 + E_L2 + E_L3.
u (rule HI-E; linear sums, as PREREGISTRATION.md section 2 says for numerical estimates):
  u(E_L1) = 64 u1 and u(E_L3) = 64 u3, with u1 and u3 the stored u's of rules H-E1 and H-E3 (3 digits). Each term of
  those u's is a difference of two estimates of I(1), or the floor |T|/10 on the tail; the law carries each estimate to
  Z = 2 with the factor 64 and adds the same exact terms to both, so each term scales by 64.
  u(E_L2) = rule H-E2's stored Z = 2 u.
  u(E_L) = u(E_L1) + u(E_L2) + u(E_L3).
Guards (the values are reported only if all pass):
  g1: each stored output holds the value line that rules H-E1 to H-E3 print only when all their own guards pass, ends
      with "exit 0", and its printed E_L equals the prefactor times its printed I to 1e-10 relative;
  g2: the law applied to the stored I2(1) gives the stored direct I2(2) to 1e-10 relative;
  g3: on the ladder (24, 0.01, 1.5), for k = 40, 4000 and 400000, each module's subtracted integrand at Z = 2 equals 16
      times its value at Z = 1 at k/4 to 1e-40 relative (60 digits): Rs_i(k; 2) = Z^4 Rs_i(k/Z^2; 1). Both sides are
      past their cut (k/4 >= 10), so this holds only if the module's C(Z) and D(Z) have the form above and its
      integrand scales as the law says.

Run:  python helium/checks/w3c/hion_el.py      (prints the rule's values, u and guards; hion_el_output.txt stores them)
"""
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

DPS = 60
Z_ION = 2
# (part, stored output, symbol of I, prefactor numerator: E = (n/3pi) I)
PARTS = [("E_L1", "hyd_el1_output.txt", "I1", 2), ("E_L2", "hyd_el2_output.txt", "I2", 4),
         ("E_L3", "hyd_el3_output.txt", "I3", 2)]
LADDER_G3 = (24, "0.01", "1.5")
KS_G3 = (40, 4000, 400000)


def cd_at_one():
    """c_i = C_i(Z = 1) and d_i = D_i(Z = 1), as rules H-E1, H-E2 and H-E3 use them (their constants(Z))."""
    import hyd_el1
    import hyd_el2
    import hyd_el3
    e1, e2, e3 = hyd_el1.constants(1), hyd_el2.constants(1), hyd_el3.constants(1)
    return {"E_L1": (e1["C1"], e1["D1"]), "E_L2": (e2["C2"], e2["D2"]), "E_L3": (e3["C3"], e3["D3"])}


def law(I1, c, d, Z):
    """I(Z) = Z^6 [I(1) + 2 c ln^2 Z - 2 d ln Z]."""
    Z = mp.mpf(Z)
    L = mp.log(Z)
    return Z ** 6 * (I1 + 2 * c * L ** 2 - 2 * d * L)


def read_stored(fname, sym, part, Z):
    """(I, E, u) of the stored line pair for this Z, and whether the file ends with "exit 0"; None if missing."""
    path = os.path.join(HERE, fname)
    if not os.path.exists(path):
        return None
    text = open(path, encoding="utf-8").read()
    mi = re.search(rf"^Z = {Z}: {sym} = (\S+)", text, re.M)
    me = re.search(rf"{part}\(1s, Z = {Z}\) = (\S+)\s+u = (\S+)", text)
    ok_exit = text.rstrip().split("\n")[-1].strip() == "exit 0"
    if not (mi and me):
        return None
    return mp.mpf(mi.group(1)), mp.mpf(me.group(1)), mp.mpf(me.group(2)), ok_exit


def g3_worst(ladder=LADDER_G3, ks=KS_G3):
    """Largest relative |Rs_i(k; 2) - 16 Rs_i(k/4; 1)| over the three modules and the k's (guard g3)."""
    import hyd_el1
    import hyd_el2
    import hyd_el3
    mp.mp.dps = DPS
    worst = mp.mpf(0)
    for mod, f in ((hyd_el1, lambda r, k: r.Rs(k)[0]), (hyd_el2, lambda r, k: r.R(k)),
                   (hyd_el3, lambda r, k: r.Rs(k))):
        r1, r2 = mod.Rows(1, ladder), mod.Rows(Z_ION, ladder)
        for k in ks:
            k = mp.mpf(k)
            a = f(r2, k)
            b = mp.mpf(Z_ION) ** 4 * f(r1, k / Z_ION ** 2)
            worst = max(worst, abs(a - b) / abs(b))
    return worst


def rule():
    mp.mp.dps = DPS
    cd = cd_at_one()
    out = {"parts": {}, "guards": {}}
    g1 = True
    stored = {}
    for part, fname, sym, n in PARTS:
        for Z in ((1, 2) if part == "E_L2" else (1,)):
            s = read_stored(fname, sym, part, Z)
            if s is None:
                g1 = False
                continue
            I, E, u, ok_exit = s
            pref = mp.mpf(n) / (3 * mp.pi)
            g1 = g1 and ok_exit and abs(pref * I - E) <= mp.mpf("1e-10") * abs(E)
            stored[(part, Z)] = (I, u)
    out["guards"]["g1"] = g1
    if not g1:
        return out
    c2, d2 = cd["E_L2"]
    I2_law = law(stored[("E_L2", 1)][0], c2, d2, Z_ION)
    I2_dir = stored[("E_L2", 2)][0]
    out["I2_law"], out["I2_dir"] = I2_law, I2_dir
    out["guards"]["g2"] = abs(I2_law - I2_dir) <= mp.mpf("1e-10") * abs(I2_dir)
    w = g3_worst()
    out["g3_worst"] = w
    out["guards"]["g3"] = w <= mp.mpf("1e-40")
    for part, fname, sym, n in PARTS:
        pref = mp.mpf(n) / (3 * mp.pi)
        c, d = cd[part]
        I1, u1 = stored[(part, 1)]
        added = 2 * c * mp.log(Z_ION) ** 2 - 2 * d * mp.log(Z_ION)
        if part == "E_L2":
            I = I2_dir
            u = stored[("E_L2", 2)][1]
        else:
            I = law(I1, c, d, Z_ION)
            u = mp.mpf(Z_ION) ** 6 * u1
        out["parts"][part] = {"I(1)": I1, "added": added, "I(2)": I, "E": pref * I, "u": u}
    out["E_L"] = sum(p["E"] for p in out["parts"].values())
    out["u"] = sum(p["u"] for p in out["parts"].values())
    return out


def main():
    res = rule()
    g = res["guards"]
    print("He+(1S), Z = 2, by rule HI-E from the stored Z = 1 rules (units alpha^7 m; estimates)")
    if not g.get("g1"):
        print("   guard g1 failed (a stored output is missing or inconsistent): no value is reported (rule HI-E)")
        return 1
    for part, fname, sym, n in PARTS:
        p = res["parts"][part]
        src = "direct (rule H-E2)" if part == "E_L2" else "by the law"
        print(f"   {sym}: I(1) = {mp.nstr(p['I(1)'], 14)};  2 c ln^2 2 - 2 d ln 2 = {mp.nstr(p['added'], 14)};  "
              f"I(2) = {mp.nstr(p['I(2)'], 14)} ({src})")
    print(f"   g1 True; g2: I2(2) by the law {mp.nstr(res['I2_law'], 14)}, direct {mp.nstr(res['I2_dir'], 14)}, "
          f"difference {mp.nstr(res['I2_law'] - res['I2_dir'], 3)} {g['g2']}; "
          f"g3: worst relative difference {mp.nstr(res['g3_worst'], 3)} {g['g3']}")
    if not all(g.values()):
        print("   a guard failed: no value is reported (rule HI-E)")
        return 1
    for part, fname, sym, n in PARTS:
        p = res["parts"][part]
        print(f"   {part}(He+, 1S) = {mp.nstr(p['E'], 12)}  u = {mp.nstr(p['u'], 3)}")
    print(f"   E_L(He+, 1S) = {mp.nstr(res['E_L'], 12)}  u = {mp.nstr(res['u'], 3)}  (alpha^7 m; an estimate)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
