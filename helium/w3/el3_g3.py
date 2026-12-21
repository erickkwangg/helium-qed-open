#!/usr/bin/env python3
"""W3 (E_L3, ahead of its turn): the large-k constant G_3 of P_L3 for 2^3S. Run 2 (2026-12-21).
Every number is an **estimate**.

Source: YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex), lines 871-876: the coefficient of k^2 in k P_L3(k) is

    G_3 = (1/5) <p1^i (2 delta^ij r^2 - r^i r^j) p2^j>,     r = r1 - r2.

For a real state, after one integration by parts (the kernel is a polynomial, no surface term),
<p1^i M^ij p2^j> = int (d_1^i psi) M^ij (d_2^j psi), so

    G_3 = (1/5) int [2 r^2 (d_1 psi . d_2 psi) - (r . d_1 psi)(r . d_2 psi)] / int psi^2.

It vanishes for one electron (run 1: G_3 = 0 for the hydrogen-like 1s state). The formula is taken as printed;
it has not been derived here, and the free fit of k P_L3(k) must give it back later (check C5).

RULE G3 (fixed here, pushed before any row is computed; rule R0 of NOTES.md; rule A2's recipe)
- State: 2^3S on H3's double basis, Omega = 6, 8, 10; quadrature.symmetric_rule at orders 8 and 10.
- Value: the row of Omega = 10 at order 10. u = 2 |G_3(Omega = 10) - G_3(Omega = 8)| at order 10, plus
  |G_3(order 10) - G_3(order 8)| at Omega = 10.
- Guards, each row: quadrature norm / exact norm - 1 within 1e-8; the kinetic energy from the same gradients,
  (1/2) int |grad psi|^2, within 1e-7 of the exact <T> of the matrices. A failed row: no value.
- Then, and only after the value is pushed: compare_el3_constants.py compares it with YPP18 Table 1's G_3.
  I have not seen Table 1's G_3.

    python helium/w3/el3_g3.py --omegas 6 8 10 --orders 8 10 --out rows.json      (or in parts)
    python helium/w3/el3_g3.py --assemble rows*.json --out helium/w3/el3_g3_23S.json
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
import quadrature as qd  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402


def g3_integrand(grad, r1, r2, r12):
    """[2 r^2 (d_1 psi . d_2 psi) - (r . d_1 psi)(r . d_2 psi)] / 5 at the points; grad: (n, 6)."""
    vr = qd.frame(r1, r2, r12)[2]
    g1, g2 = grad[:, :3], grad[:, 3:]
    dot = np.einsum("ni,ni->n", g1, g2)
    return (2 * r12**2 * dot - np.einsum("ni,ni->n", g1, vr) * np.einsum("ni,ni->n", g2, vr)) / 5


def g3_row(state, n=8, chunk=20000):
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n)
    sums = dict.fromkeys(("norm", "T", "G3"), 0.0)
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, grad, _ = cartesian_derivatives(ev, "S", r1[sl], r2[sl], r[sl])
        psi, grad, ww = psi[:, 0], grad[:, 0], w[sl]
        sums["norm"] += float(np.sum(ww * psi**2))
        sums["T"] += 0.5 * float(np.sum(ww * np.einsum("ni,ni->n", grad, grad)))
        sums["G3"] += float(np.sum(ww * g3_integrand(grad, r1[sl], r2[sl], r[sl])))
    norm = sums["norm"]
    return {"omega": state.omega, "N": len(state.basis), "order": n, "G3": sums["G3"] / norm,
            "norm_rel": norm / (2 * math.pi**2 * float(state.s.mid())) - 1,
            "T_minus_exact": sums["T"] / norm - float(state.exact["T"].mid())}


def apply_rule_g3(rows):
    by = {(r["omega"], r["order"]): r for r in rows}
    need = [(6, 8), (6, 10), (8, 8), (8, 10), (10, 8), (10, 10)]
    missing = [k for k in need if k not in by]
    bad = [k for k in need if k in by and not (abs(by[k]["norm_rel"]) <= 1e-8 and abs(by[k]["T_minus_exact"]) <= 1e-7)]
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}}
    v = by[(10, 10)]["G3"]
    u_basis, u_quad = 2 * abs(v - by[(8, 10)]["G3"]), abs(v - by[(10, 8)]["G3"])
    return {"value": v, "u": u_basis + u_quad, "u_basis": u_basis, "u_quadrature": u_quad,
            "label": "estimate; rule G3 of el3_g3.py: the row of Omega = 10 at order 10; u = twice the change from "
                     "Omega = 8 plus the change from order 8",
            "steps": {"Omega 6 -> 8 (order 10)": by[(8, 10)]["G3"] - by[(6, 10)]["G3"], "Omega 8 -> 10 (order 10)": v - by[(8, 10)]["G3"]}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omegas", type=int, nargs="+", default=[6, 8, 10])
    ap.add_argument("--orders", type=int, nargs="+", default=[8, 10])
    ap.add_argument("--assemble", nargs="+")
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.assemble:
        rows = sorted((r for f in args.assemble for r in json.loads(pathlib.Path(f).read_text())["rows"]),
                      key=lambda r: (r["omega"], r["order"]))
        out = {"state": "2^3S", "quantity": "G_3 (YPP18 lines 871-876; a.u.)", "G3": apply_rule_g3(rows), "rows": rows}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps(out["G3"], indent=1))
        return
    from states import solve_state
    rows = []
    for omega in args.omegas:
        st = solve_state("2^3S", omega)
        for n in args.orders:
            rows.append(g3_row(st, n))
            print(json.dumps(rows[-1]), flush=True)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps({"state": "2^3S", "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
