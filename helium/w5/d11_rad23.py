"""W5 task step 4: the operator forms of E_rad2 and E_rad3 for helium triplet states, from the hydrogenic two- and
three-loop results.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 5; 11e; the record of this step is section 18e). Exact (SymPy). The hydrogenic
constants B50 and C40 stay symbols: task C8 checked their values and the forms of the hydrogenic terms against sources
by other authors (helium/checks/c8/REPORT.md, rows B50, "Three-loop bracket" and "E_rad3 for the 2^3P centroid").
compare_d11.py compares the result with PYP21's eq:QED2 and eq:QED3 after this output is pushed.

  1. One electron. The hydrogenic nS terms at alpha^7 m are (alpha/pi)^2 (Z alpha)^5 B50/n^3 and (alpha/pi)^3 (Z alpha)^4
     C40/n^3 (C40 the S-state constant; C8's sources: CODATA 2022 and DMPC10 for B50, MvR00 and CODATA 2022 for C40).
     In atomic units with alpha^7 m pulled out they are Z^5 B50/(pi^2 n^3) and Z^4 C40/(pi^3 n^3). Each is matched to an
     electron-nucleus contact operator c delta^3(r_a), with <delta^3(r)> = |R_n0(0)|^2/(4 pi) from sympy.physics.hydrogen;
     the script checks that one c serves every n = 1 to 6 (the operator is universal), and that <delta^3(r)> = 0 for
     l = 1 (B50 is an S-state term; C40's l >= 1 part is the anomalous-moment spin term, which averages to zero over a
     fine-structure centroid, C8's row).
  2. Two electrons. Summed over both electrons, sum_a c <delta^3(r_a)> = c Q1/(2 pi) with Q1 = 4 pi <delta^3(r1)> (Table 4)
     and the 1 <-> 2 symmetry of |psi|^2.
  3. The electron-electron terms. Power counting at alpha^7 m: an electron-electron operator with L radiative loops, the
     one interaction vertex (alpha), the contact density (alpha^3 from delta^3(r)), k further Coulomb exchanges and j pairs
     of derivatives has order L + 1 + 3 + k + 2 j; for L = 2 and L = 3 the solutions with order 7 have j = 0: every such
     term is delta^3(r) times a function regular at r = 0. A spatial wave function that is odd under r1 <-> r2 (the
     triplets) vanishes at r1 = r2 (checked on a generic antisymmetrized product), so all of them vanish.

Output: helium/w5/d11_rad23.json and d11_rad23_output.txt.
Run:  python helium/w5/d11_rad23.py   (a few seconds)
"""

import json
import sys
from pathlib import Path

import sympy as sp
from sympy.physics.hydrogen import R_nl

HERE = Path(__file__).resolve().parent

Z = sp.Symbol("Z", positive=True)
B50, C40, c = sp.symbols("B50 C40 c")
r = sp.Symbol("r", positive=True)


def main():
    lines = []

    def log(s):
        print(s)
        lines.append(s)
        sys.stdout.flush()

    log("W5 step 4: the operator forms of E_rad2 and E_rad3 (exact, SymPy)")
    log("Nothing here is compared with a printed formula; compare_d11.py does that after this output is pushed.")
    log("")
    res = {"stage": "step 4 (E_rad2, E_rad3)"}
    hyd = {"rad2": Z**5 * B50 / sp.pi**2, "rad3": Z**4 * C40 / sp.pi**3}   # times 1/n^3, alpha^7 m, atomic units
    coef = {}
    for name, term in hyd.items():
        sols = set()
        for n in range(1, 7):
            dens = sp.simplify(R_nl(n, 0, r, Z).subs(r, 0) ** 2 / (4 * sp.pi))
            assert sp.simplify(dens - Z**3 / (sp.pi * n**3)) == 0
            s = sp.solve(sp.Eq(c * dens, term / n**3), c)
            sols.add(sp.simplify(s[0]))
        assert len(sols) == 1, sols
        coef[name] = sols.pop()
        log(f"1. {name}: hydrogenic nS term {term}/n^3 = c <delta^3(r)>, one c for n = 1..6: c = {coef[name]}")
    p_dens = [sp.simplify(R_nl(n, 1, r, Z).subs(r, 0)) for n in range(2, 7)]
    log(f"   l = 1: R_n1(0) = {p_dens[0]} for n = 2..6 (all zero: {all(x == 0 for x in p_dens)}), so the contact operator gives"
        f" nothing for a p electron, as the S-state terms require")
    assert all(x == 0 for x in p_dens)
    # two electrons: sum_a c <delta(r_a)> = 2 c <delta(r1)> = 2 c Q1/(4 pi)
    Q1 = sp.Symbol("Q1")
    helium = {k: sp.simplify(2 * v * Q1 / (4 * sp.pi)) for k, v in coef.items()}
    for k, v in helium.items():
        log(f"2. {k}, helium: sum_a c <delta^3(r_a)> = {v}  (Q1 = 4 pi <delta^3(r1)>)")
    # He+ (n = 1, one electron)
    hep = {k: sp.simplify(v.subs(Z, 2)) for k, v in hyd.items()}
    log(f"   He+ (1s, Z = 2): E_rad2 = {hep['rad2']}, E_rad3 = {hep['rad3']} (alpha^7 m)")
    # 3. power counting and the triplet zero
    L_, k_, j_ = sp.symbols("L k j", integer=True, nonnegative=True)
    sols = {}
    for L in (2, 3):
        sols[L] = [(k, j) for k in range(0, 8) for j in range(0, 4) if L + 1 + 3 + k + 2 * j == 7]
    log(f"3. electron-electron operators at alpha^7 m, (k extra exchanges, j derivative pairs): two loops {sols[2]},"
        f" three loops {sols[3]}; derivative pairs needed: {sorted({j for v in sols.values() for _, j in v})}")
    assert all(j == 0 for v in sols.values() for _, j in v)
    x1, x2 = sp.symbols("x1 x2")
    fa, ga = sp.Function("f"), sp.Function("g")
    psi = fa(x1) * ga(x2) - ga(x1) * fa(x2)            # an antisymmetrized product (each argument stands for a 3-vector)
    at_coincidence = sp.simplify(psi.subs(x2, x1))
    log(f"   a spatial function odd under 1 <-> 2 at r1 = r2: {at_coincidence}, so <delta^3(r) F> = 0 for F regular at r = 0")
    assert at_coincidence == 0
    res.update({
        "per_electron_coefficient": {k: str(v) for k, v in coef.items()},
        "helium_operator": {k: str(v) for k, v in helium.items()},
        "He+_1s": {k: str(v) for k, v in hep.items()},
        "ee_power_counting": {str(L): v for L, v in sols.items()},
        "ee_terms_on_triplets": "0 (only delta^3(r) times regular functions at this order; psi(r, r) = 0)",
        "units": "alpha^7 m, atomic units; Q1 = 4 pi <delta^3(r1)>; B50, C40 the hydrogenic constants (C8)",
    })
    (HERE / "d11_rad23.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "d11_rad23_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
