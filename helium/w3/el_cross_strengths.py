#!/usr/bin/env python3
"""W3 step 6 (run 30, 2026-12-23; EXPLORATORY under D-007): the strength of the logarithm of the "cross" part of
E_L (the soft photon emitted by one electron and absorbed by the other), in the operators of PYP21's Table 4.
A READING OF STORED NUMBERS: it builds no row and forms no value of E_L. Estimates (the operators' values are).

    python helium/w3/el_cross_strengths.py --out helium/w3/el_cross_strengths.json --text helium/w3/el_cross_strengths.txt

Why. Run 29 (NOTES.md 37g, item 3) asked where the other 1/11 of RV5's model sits in the published E_L, and argued
that for a frozen core it cannot be a label-cross term. The repository already had the answer, in task N2:
  P-042 (b)  the two-body current's cross part of P_L2 has the large-k constant (RBL22's normalisation, which is
             twice YPP18's for P_L2)   D_2b,cross = -Z Q62 - (4/3) Z Q3 - 2 Q10;
             E_L1's cross part and the one-body current's cross part of E_L2 contain no Z-dependent operator;
  P-043 (c)  the a != b part of YPP18's D_3 has the Z-dependent part   -(2/15) Z Q3 + (4/5) Z Q62 + (7/5) Z Q18
             (raw commutator form; from one nuclear and one electron-electron slot in the commutators).
So Z Q3 enters the cross part as -4/3 (the K term of P_L2) and -2/15 (E_L3): 10/11 and 1/11 of -22/15, the
coefficient of RV5's model, -(44/(45 pi)) Z Q3 = (2/(3 pi)) (-22/15) Z Q3. The other 1/11 IS E_L3's label-cross
part. Run 29's argument (a product state factorises, and the one-electron operators average to zero in an s core)
holds only without the electron-electron interaction in the commutators; this term is first order in it, like the
K term itself (N2's notes, section 4.3, say the same: zero at leading order, Z^5 from one e-e interaction).

What this script does, in YPP18's normalisation (c_2 = 4/(3 pi) for P_L2, c_3 = 2/(3 pi) for P_L3; E_L's finite
part holds -c_i D_i times a logarithm):
  K term of P_L2:   D_K2      = -(2Z/3) Q3 - (Z/2) Q62          (all of it; YPP18's D_2b^L, N2's P-042)
                    D_K,cross = -(2Z/3) Q3 - (Z/2) Q62 - Q10,   D_K,direct = + Q10
  E_L3, cross:      D_3,cross (Z part) = -(2/15) Z Q3 + (4/5) Z Q62 + (7/5) Z Q18
with our own Table 4 values (H3: helium/checks/h3/assemble_h3.json, each already compared with Table 4), beside
the same strengths by quadrature on the state: run 29's label strengths of 2^3S (el2_split_labels.json,
el2_split_direct.json) and this run's D_K2 of 2^3P (el2_p_split_direct.json). Two code paths that share only the
state: N2's exact operator algebra with H3's expectation values, and the quadrature of (K d psi).(grad V) psi.

NOT in it: the Z-independent electron-electron terms of D_3,cross (YPP18's T_5 to T_7; at leading order in 1/Z
they add 5 % to the Z part, P-045); the large-k constant of E_L1's cross part (no Z-dependent operator, P-042 (b);
its electron-electron Breit term has -Q6T/2 at leading order, P-044); and any mean logarithm (that needs the
response on exchange-symmetric intermediate states, NOTES.md 37g). So the sums below are those of the pieces
listed, not the whole cross strength.
"""
import argparse
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
Z = 2
C2, C3 = 4 / (3 * math.pi), 2 / (3 * math.pi)


def operators(state):
    ops = json.loads((ROOT / "helium/checks/h3/assemble_h3.json").read_text())[state]["operators"]
    return {q: (ops[q]["ours"], ops[q]["u"]) for q in ("Q3", "Q10", "Q18", "Q62")}


def combos(q):
    """{name: (value, u)}: the strengths of the docstring from Table 4's operators; u added linearly."""
    def lin(**c):
        return (sum(k * q[n][0] for n, k in c.items()), sum(abs(k) * q[n][1] for n, k in c.items()))
    return {"D_K2": lin(Q3=-2 * Z / 3, Q62=-Z / 2),
            "D_K_cross": lin(Q3=-2 * Z / 3, Q62=-Z / 2, Q10=-1),
            "D_K_direct": lin(Q10=1),
            "D_3_cross_Z": lin(Q3=-2 * Z / 15, Q62=4 * Z / 5, Q18=7 * Z / 5),
            "frozen_core_D_K": lin(Q3=-2 * Z / 3),
            "model_cross": lin(Q3=-44 * Z / (45 * math.pi)),          # RV5's coefficient of the logarithm, whole
            "model_K": lin(Q3=-40 * Z / (45 * math.pi)), "model_L3": lin(Q3=-4 * Z / (45 * math.pi))}


def quadrature(state):
    """The same strengths by quadrature on the state alone, where a stored file has them (Omega = 10, order 10)."""
    out = {}
    if state == "2^3S":
        lab = {(r["omega"], r["order"]): r for r in json.loads((HERE / "el2_split_labels.json").read_text())["rows"]}[(10, 10)]
        d = {(r["omega"], r["order"]): r for r in json.loads((HERE / "el2_split_direct.json").read_text())["rows"]}[(10, 10)]
        out.update(D_K2=d["D_K2"], D_K_cross=lab["D_cross"], D_K_direct=lab["D_direct"], P3_D_cross=lab["P3_D_cross"])
    else:
        f = HERE / "el2_p_split_direct.json"
        if f.exists():
            d = {(r["omega"], r["order"]): r for r in json.loads(f.read_text())["rows"]}
            if (10, 10) in d:
                out.update(D_K2=d[(10, 10)]["D_K2"])
    return out


def table():
    out, L = {}, ["W3 step 6 (run 30), EXPLORATORY: the strength of the logarithm of the cross part of E_L in Table 4's",
                  "operators (N2's P-042 and P-043 with H3's values), beside the same by quadrature. A reading of stored",
                  "numbers; no value of E_L. YPP18's normalisation; c_2 = 4/(3 pi), c_3 = 2/(3 pi).", ""]
    for state in ("2^3S", "2^3P"):
        q, quad = operators(state), quadrature(state)
        c = combos(q)
        row = {"operators": {k: {"value": v, "u": u} for k, (v, u) in q.items()},
               "strengths": {k: {"value": v, "u": u} for k, (v, u) in c.items()}, "quadrature": quad}
        L += [f"{state}:   " + "   ".join(f"{k} = {v:.9f}" for k, (v, u) in q.items()),
              "   strength                              operators (u)                 quadrature      difference"]
        for name, text in (("D_K2", "K term, all:   -(2Z/3)Q3 - (Z/2)Q62"), ("D_K_cross", "K term, cross: ... - Q10"),
                           ("D_K_direct", "K term, direct: + Q10")):
            v, u = c[name]
            tail = f"   {quad[name]:+.9f}   {quad[name] - v:+.1e}" if name in quad else "   (not computed)"
            L.append(f"   {text:38s} {v:+.9f} ({u:.1e})" + tail)
        v3, u3 = c["D_3_cross_Z"]
        L.append(f"   {'E_L3, cross, Z part (P-043)':38s} {v3:+.9f} ({u3:.1e})   (not computed by quadrature)")
        fc = c["frozen_core_D_K"][0]
        L.append(f"   the frozen-core strength -(2Z/3)Q3 = {fc:+.9f}; D_K2 differs from it by -(Z/2)Q62 = {c['D_K2'][0] - fc:+.9f} "
                 f"({(c['D_K2'][0] / fc - 1) * 100:+.3f} %)")
        k_cross = C2 * c["D_K_cross"][0]
        l3_cross = C3 * v3
        row["coefficients"] = {"K_cross": k_cross, "L3_cross_Z": l3_cross, "model_K": c["model_K"][0],
                               "model_L3": c["model_L3"][0], "model": c["model_cross"][0]}
        L += ["   coefficient of the logarithm (c_i D_i):        the atom        RV5's model (Z Q3 only)",
              f"      K term of P_L2, cross                        {k_cross:+.6f}       {c['model_K'][0]:+.6f}   (10/11)",
              f"      E_L3, cross, Z part                          {l3_cross:+.6f}       {c['model_L3'][0]:+.6f}   (1/11)"]
        total = k_cross + l3_cross
        if "P3_D_cross" in quad:
            p3 = C2 * quad["P3_D_cross"]
            row["coefficients"]["P3_cross_quadrature"] = p3
            total += p3
            L.append(f"      one-electron current of P_L2, cross          {p3:+.6f}       {0.0:+.6f}   (run 29, by quadrature; no Z-dependent operator)")
        row["coefficients"]["sum"] = total
        L += [f"      sum                                          {total:+.6f}       {c['model_cross'][0]:+.6f}   "
              f"(the atom / the model - 1 = {(total / c['model_cross'][0] - 1) * 100:+.2f} %)", ""]
        out[state] = row
    L += ["Not included: the Z-independent electron-electron terms of D_3,cross (YPP18's T_5 to T_7; 5 % of the Z part at",
          "leading order in 1/Z, P-045); E_L1's cross part (no Z-dependent operator, P-042 (b); its electron-electron Breit",
          "term has -Q6T/2 at leading order, P-044); and, for 2^3P, the one-electron current's cross strength. So each sum is",
          "that of the pieces listed. No mean logarithm: these are strengths only."]
    return out, "\n".join(L) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    ap.add_argument("--text")
    args = ap.parse_args()
    out, text = table()
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(
            {"label": "W3 step 6, exploratory (D-007); a reading of stored numbers; estimates", "states": out}, indent=1) + "\n")
    if args.text:
        pathlib.Path(args.text).write_text(text)


if __name__ == "__main__":
    main()
