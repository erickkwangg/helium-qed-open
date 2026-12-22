#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P), run 12 (2026-12-22): the large-k constants A_2 of P_L2 and G_3 of P_L3 for the
2^3P state, by the recipes that gave them for 2^3S (rules A2, A2g, G3). Every number is an **estimate**.

Sources: YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex), line 781 (A_2), lines 871-876 (G_3). The formulas
are those of el2_helium.py, el2_a2_global.py and el3_g3.py, which name no state; here they are evaluated
on the three Cartesian components psi_m of the P state (pstate.py: psi_m = r1_m F - r2_m F~) and summed
over m, with the norm summed over m as well (an average over the magnetic sublevels):

    A_2 = (1/2) [p4 + cross] + (1/2) K,
        p4    = sum_m int (lap_1 psi_m)^2 + (lap_2 psi_m)^2,
        cross = sum_m int (lap_1 + lap_2) psi_m  (d_1 . d_2 psi_m),
        K     = sum_m int (d psi_m)^i K^ij (d psi_m)^j,   d = d_1 + d_2,  K^ij = (delta^ij + r^i r^j/r^2)/r,
    G_3 = (1/5) sum_m int [2 r^2 (d_1 psi_m . d_2 psi_m) - (r . d_1 psi_m)(r . d_2 psi_m)],
    all divided by sum_m int psi_m^2.

Second route for A_2 (rule A2g's): p4 = 4 <(E - V)^2> - 2 Q27 from PYP21 Table 4's operators for 2^3P
(helium/checks/h5/assemble_h5.json; each already compared with Table 4 by H3 and H5).

RULE A2P and RULE G3P (fixed here, pushed before any row of the 2^3P state is computed; rule R0 of NOTES.md)
- State: 2^3P on H3's double basis (states.STATE_SETUPS). Four rows of quadrature.symmetric_rule:
  Omega = 6, 8, 10 at order 12, and Omega = 10 at order 10. Each row gives the parts of A_2 and G_3 from the
  same points. (Rule A2 used orders 8 and 10 for 2^3S. The one thing I have seen of the P state is the pair
  of guards of the smoke run below, Omega = 4 at order 6: norm -2.2e-6, <T> +1.4e-5. For 2^3S the norm
  guard was -3.6e-9 at order 8, so the P state needs a higher order; I take 10 and 12 and keep the limits.)
- Guards, each row: quadrature norm / exact norm - 1 within 1e-8; the kinetic energy from the same Laplacians
  within 1e-7 of the exact <T> of the matrices. A row that fails has no value, and then no rule gives one.
- Recipe for a quantity: the row of Omega = 10 at order 12; u = 2 |change from Omega = 8| at order 12 plus
  |change from order 10| at Omega = 10.
- A_2, direct (rule A2's formula): by the recipe.
- **A_2, the value (rule A2g's formula): (1/2) [4 <(E - V)^2> - 2 Q27 + cross + K]**, cross and K by the
  recipe; E from results_h5_23P.json (Omega = 18, u = twice the step from 16); u = sum of |coefficient|
  u(input), added linearly. Reported beside it: the difference from the direct A_2. If it exceeds the sum of
  the two u, that is a finding to explain before either is used.
- G_3: by the recipe.
- Then, and only after the values are pushed: `compare_el2_p_constants.py` compares A_2 (both routes) and G_3
  with YPP18 Table 1's column of 2^3P under the section 2 rule.
- What I know (not blind): run 8 printed all of YPP18's Table 1, so the published A_2 and G_3 of 2^3P have
  been before the lead. I do not have either number in front of me in this run, and the rule uses neither.
  No row of the 2^3P state was computed before this rule was pushed, except the smoke run (`--smoke`:
  Omega = 4 at order 6), which prints the two guards and no part of A_2 or G_3.
- What I expect: the direct A_2 converges slowly (for 2^3S its steps were +2.6e-4 and -1.4e-5), the second
  route to about u(Q27) = 2e-6; G_3 to 1e-7 or better. A P state has a weaker basis at equal Omega than
  2^3S, so the steps may be several times larger. A guard may fail at order 10: I have not seen one there.

    python helium/w3/el2_p_a2.py --smoke
    python helium/w3/el2_p_a2.py --rows --omegas 6 8 --orders 12 --out rows_a.json      (or in parts)
    python helium/w3/el2_p_a2.py --assemble rows*.json --out helium/w3/el2_a2_g3_23P.json
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import quadrature as qd  # noqa: E402
from el2_a2_global import INPUTS, p4_global  # noqa: E402
from el2_helium import _k_apply  # noqa: E402
from el3_g3 import g3_integrand  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

Z = 2
H5 = ROOT / "helium" / "checks" / "h5"
NEED = [(6, 12), (8, 12), (10, 10), (10, 12)]


def psi_fields_p(ev, r1, r2, r12):
    """Fields of the three components of a P state at the points: psi (n, 3), the full gradient (n, 3, 6),
    d psi = (d_1 + d_2) psi (n, 3, 3) with the last index the direction, lap_1 psi, lap_2 psi and
    d_1 . d_2 psi (each (n, 3))."""
    psi, grad, hess = cartesian_derivatives(ev, "P", r1, r2, r12)
    lap1 = np.einsum("nmii->nm", hess[:, :, :3, :3])
    lap2 = np.einsum("nmii->nm", hess[:, :, 3:, 3:])
    mixed = np.einsum("nmii->nm", hess[:, :, :3, 3:])
    return psi, grad, grad[:, :, :3] + grad[:, :, 3:], lap1, lap2, mixed


def row_p(state, n=8, chunk=20000):
    """The parts of A_2 and G_3 of a P state by quadrature, with the two guards (estimates)."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n)
    sums = dict.fromkeys(("norm", "T", "p4", "cross", "K", "G3"), 0.0)
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, grad, g, lap1, lap2, mixed = psi_fields_p(ev, r1[sl], r2[sl], r[sl])
        ww = w[sl]
        sums["norm"] += float(np.sum(ww[:, None] * psi**2))
        sums["T"] += float(np.sum(ww[:, None] * psi * (lap1 + lap2))) * -0.5
        sums["p4"] += float(np.sum(ww[:, None] * (lap1**2 + lap2**2)))
        sums["cross"] += float(np.sum(ww[:, None] * (lap1 + lap2) * mixed))
        for m in range(3):
            sums["K"] += float(np.sum(ww * np.einsum("ni,ni->n", g[:, m], _k_apply(g[:, m], r1[sl], r2[sl], r[sl]))))
            sums["G3"] += float(np.sum(ww * g3_integrand(grad[:, m], r1[sl], r2[sl], r[sl])))
    norm = sums["norm"]
    exact_norm = 3 * 2 * math.pi**2 * float(state.s.mid())
    p4, cross, kk = sums["p4"] / norm, sums["cross"] / norm, sums["K"] / norm
    return {"omega": state.omega, "N": len(state.basis), "order": n, "points": int(r1.size),
            "A2": 0.5 * (p4 + cross) + 0.5 * kk, "p4": p4, "cross": cross, "K": kk, "G3": sums["G3"] / norm,
            "norm_rel": norm / exact_norm - 1,
            "T_minus_exact": sums["T"] / norm - float(state.exact["T"].mid()),
            "E": float(state.energy.mid())}


def _recipe(by, key):
    """The recipe of the docstring for one quantity: the row (10, 12); u = twice the Omega step plus the
    order step."""
    v = by[(10, 12)][key]
    return v, 2 * abs(v - by[(8, 12)][key]) + abs(v - by[(10, 10)][key])


def apply_rules(rows, ops=None, energies=None):
    """Rules A2P and G3P of the docstring on rows of `row_p`. ops: the 2^3P block of assemble_h5.json;
    energies: {omega: E} of results_h5_23P.json. Returns a dict; 'value' entries are None if a row is
    missing or a guard fails."""
    by = {(r["omega"], r["order"]): r for r in rows}
    missing = [k for k in NEED if k not in by]
    bad = [k for k in NEED if k in by
           and not (abs(by[k]["norm_rel"]) <= 1e-8 and abs(by[k]["T_minus_exact"]) <= 1e-7)]
    if missing or bad:
        why = {"missing rows": missing, "failed guards": bad}
        return {"A2_direct": {"value": None, "why": why}, "A2": {"value": None, "why": why},
                "G3": {"value": None, "why": why}}
    out = {}
    v, u = _recipe(by, "A2")
    out["A2_direct"] = {"value": v, "u": u,
                        "steps": {"Omega 6 -> 8 (order 12)": by[(8, 12)]["A2"] - by[(6, 12)]["A2"],
                                  "Omega 8 -> 10 (order 12)": v - by[(8, 12)]["A2"],
                                  "order 10 -> 12 (Omega 10)": v - by[(10, 10)]["A2"]},
                        "label": "estimate; rule A2P (direct): the row of Omega = 10 at order 12; u = twice the "
                                 "change from Omega = 8 plus the change from order 10"}
    g, ug = _recipe(by, "G3")
    out["G3"] = {"value": g, "u": ug,
                 "steps": {"Omega 6 -> 8 (order 12)": by[(8, 12)]["G3"] - by[(6, 12)]["G3"],
                           "Omega 8 -> 10 (order 12)": g - by[(8, 12)]["G3"],
                           "order 10 -> 12 (Omega 10)": g - by[(10, 10)]["G3"]},
                 "label": "estimate; rule G3P: the row of Omega = 10 at order 12; u = twice the change from "
                          "Omega = 8 plus the change from order 10"}
    if ops is None:
        ops = json.loads((H5 / "assemble_h5.json").read_text())["2^3P"]["operators"]
    if energies is None:
        energies = {r["omega"]: float(r["E"]) for r in json.loads((H5 / "results_h5_23P.json").read_text())["runs"]}
    E, uE = energies[18], 2 * abs(energies[18] - energies[16])
    q = {k: ops[k]["ours"] for k in INPUTS}
    uq = {k: ops[k]["u"] for k in INPUTS}
    cross, ucross = _recipe(by, "cross")
    kk, ukk = _recipe(by, "K")
    p4 = p4_global(E, float(Z), q)
    value = 0.5 * (p4 + cross + kk)
    zero = dict.fromkeys(INPUTS, 0.0)
    coeff = {k: 0.5 * p4_global(0.0, float(Z), dict(zero, **{k: 1.0})) for k in INPUTS}    # the E-independent pieces
    coeff["Q53"] = 0.5 * 4 * (-2 * E) * (-2 * Z)
    coeff["Q7"] = 0.5 * 4 * (-2 * E)
    coeff_E = 0.5 * 4 * (2 * E - 2 * (-2 * Z * q["Q53"] + q["Q7"]))
    budget = {k: abs(coeff[k]) * uq[k] for k in INPUTS}
    budget.update({"E": abs(coeff_E) * uE, "cross": 0.5 * ucross, "K": 0.5 * ukk})
    out["A2"] = {"value": value, "u": sum(budget.values()), "budget": budget, "E": E,
                 "parts": {"p4_global": p4, "p4_direct": by[(10, 12)]["p4"], "cross": cross, "K": kk},
                 "global_minus_direct": value - v, "sum_of_the_two_u": sum(budget.values()) + u,
                 "label": "estimate; rule A2P (the value): <p1^4 + p2^4> from 4<(E - V)^2> - 2 Q27 with our "
                          "Table 4 values of 2^3P; u = sum of |coefficient| u(input)"}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="Omega = 4, order 6: print the two guards only")
    ap.add_argument("--rows", action="store_true")
    ap.add_argument("--assemble", nargs="+", help="row files of --rows: apply the rules and write --out")
    ap.add_argument("--omegas", type=int, nargs="+", default=[6, 8, 10])
    ap.add_argument("--orders", type=int, nargs="+", default=[12])
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.assemble:
        rows = [r for f in args.assemble for r in json.loads(pathlib.Path(f).read_text())["rows"]]
        rows.sort(key=lambda r: (r["omega"], r["order"]))
        out = {"state": "2^3P", "quantity": "A_2 (YPP18 line 781) and G_3 (lines 871-876); a.u.",
               "rules": apply_rules(rows), "rows": rows}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps(out["rules"], indent=1))
        return
    from states import solve_state
    if args.smoke:
        row = row_p(solve_state("2^3P", 4), 6)
        print({k: row[k] for k in ("omega", "N", "order", "points", "norm_rel", "T_minus_exact")})
        return
    if args.rows:
        rows = []
        for omega in args.omegas:
            st = solve_state("2^3P", omega)
            for n in args.orders:
                rows.append(row_p(st, n))
                print(json.dumps({k: rows[-1][k] for k in ("omega", "order", "norm_rel", "T_minus_exact")}), flush=True)
                if args.out:
                    pathlib.Path(args.out).write_text(json.dumps({"state": "2^3P", "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
