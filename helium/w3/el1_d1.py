#!/usr/bin/env python3
"""W3 (E_L1): toward the large-k constant D_1 of P_L1. Run 8 (2026-12-22): the formula for its second-order
term, checked exactly on one electron. NO helium row, NO rule, NO value here; the next run adds them.

SOURCE. YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex), the final D_1 (lines 738-753):
    D_1 = -2Z <H_A G' W> + E^(4) (<2/r> - 4E) + first-order terms,     W = r1/r1^3 . grad1 + r2/r2^3 . grad2,
with G' = 1/(E - H)' and H_A the regularized Breit operator of el1_a1.py. The first-order terms (not treated
here) are p1 pi delta(r1) p1, (Z/r1)(E - V)^2, X_1, p1^2 (Z/r1) p2^2, the orbit-orbit term with Z/r1 and the
delta-function terms; rules D2 and D3 (el2_d2.py, el3_d3.py) wrote the same kind of formula in PYP21 Table 4's
operators.

THE SECOND-ORDER TERM S_2 = <H_A G' W>. Both sides are singular at a nucleus: H_A psi -> -(Z^2/4) psi/r1^2 and
W psi -> -Z psi/r1^2, so both perturbed functions hold ln r1 and neither can be had from exact matrices, as
chi was for A_1. With Q_L = (Z^2/2)(ln r1 + ln r2), Q_W = (4/Z) Q_L, g = (H - E) Q_L psi (el1_a1.py's g),
    f = (H_A - <H_A>) psi = ft + g,          (W - <W>) psi = wt + (4/Z) g,
ft and wt have no 1/r1^2 term, and with qf = <Q_L psi|H_A psi>, q = <Q_L>, qW = <Q_L psi|W psi>, qg = <Q_L psi|g>
    S_2 = <chi_wt|ft> - (4/Z)(qf - <H_A> q) - (qW - <W> q) + (4/Z) qg,          chi_wt = G' wt.
chi_wt is smooth, so the state's own basis describes it; its right-hand side <Phi_n|wt> = <Phi_n|W psi> -
(4/Z) <Phi_n|g> needs only the VALUES of the basis functions at the quadrature points (no derivatives of them),
and <chi_wt|ft> = <chi_wt|H_A psi> - <chi_wt|g> is el1_a1.py's pointwise sum with chi_wt in place of chi.
`one_electron_s2` checks this formula exactly (SymPy) on the hydrogen-like 1s state, where
chi_W = G'(W - <W>) psi = (-2Z ln r - 2Z^2 r + c) psi in closed form: the transformed formula equals
<chi_W|H_A psi>, and -2Z S_2 equals the second-order term of run 1's exact D_1 of 1s (`hydrogen_el.derive`,
`sec`), which the free fit of run 1's response confirmed (P-133).

RULE S2 for S_2 of helium 2^3S (fixed here, pushed before any helium row of S_2 with Omega >= 6; rule R0)
- Rows (`s2_row`): 2^3S at Omega = 6, 8, 10 with `ea_prime.log_rule` at order 10, Omega = 10 at order 8, and
  Omega = 10 at order 10 once more with the vectors summed in blocks of 7000 points instead of 20 000 (the
  vectors are double-precision sums that the solve then amplifies; R3 met this at Omega = 12).
- Value: S_2 at Omega = 10, order 10. u = 2 |S_2(Omega = 10) - S_2(Omega = 8)| + |S_2(order 10) - S_2(order 8)|
  + |the change with the other block size|.
- Guards, each row (any failure: no value; none looks at a published number): quadrature norm within 1e-8;
  <chi_wt|psi> within 1e-7 of zero; <psi|g> within 1e-6 of zero; the vector <Phi_n|psi> within 1e-7
  (relative to its largest entry) of the exact S x; <chi_wt|W psi> from the vectors within 1e-6 (relative)
  of the same by the pointwise sum.
- No comparison: no published number for S_2 exists. It is one term of D_1 = -2Z S_2 + ..., whose first-order
  terms are the next run's work. What I knew: the published D_1 of 2^3S (-132.158 242 69(5), seen by the
  mistake recorded in el1_a1.py), the one-electron S_2 = -3 Z^5/2, and one trial row at Omega = 4, order 6
  (run to see that the code runs; not a row of the rule).

OUTCOME of rule S2 (03:02 UTC): NO value. One guard failed on one row: the vector <Phi_n|psi> of the row
Omega = 10 at order 8 is 4.5e-7 from S x (limit 1e-7; at order 10: 3.3e-9). Rule S2 above is unchanged.

RULE S2b (run 8, pushed before its one new row; rule R0: a new rule that says what it knows)
- What I knew: all five rows of rule S2 (el1_s2_23S.json). S_2 = -50.762 999, -50.762 837, -50.762 818 at
  Omega = 6, 8, 10 (order 10); -50.762 799 at Omega = 10, order 8; the other block size changes it by 4.5e-8.
  Between orders 8 and 10 the part that the vectors feed (the smooth part) moves by 7e-8; the change of S_2,
  1.9e-5, sits in the three logarithmic integrals qf, qW, qg. I had set the vector limit without having seen an
  order-8 vector. No published S_2 exists; I have seen the published D_1 and have not formed our D_1.
- This rule loosens nothing. It does not use the order-8 row. Its rows: rule S2's four rows at order 10
  (Omega = 6, 8, 10, and Omega = 10 with blocks of 7000) and ONE NEW row, Omega = 10 at order 12, which does not
  exist when this is pushed.
- Value: S_2 at Omega = 10, order 12. u = 2 |S_2(Omega = 10) - S_2(Omega = 8)| at order 10, plus
  |S_2(order 12) - S_2(order 10)| at Omega = 10, plus |the change with the other block size| at order 10.
- Guards: rule S2's, with rule S2's limits, on every row this rule uses (any failure: no value).
- What I expect, written before the row: a value near -50.762 82, an order step below 2e-6, u near 4e-5.

    python helium/w3/el1_d1.py --check
    python helium/w3/el1_d1.py --rows --omegas 10 --orders 12 --out rows_10_12.json      (rule S2b's new row)
    python helium/w3/el1_d1.py --assemble rows*.json --rule b --out helium/w3/el1_s2_23S_b.json
    python helium/w3/el1_d1.py --rows --omegas 10 --orders 8 10 --out rows_10.json
    python helium/w3/el1_d1.py --rows --omegas 10 --orders 10 --block 7000 --out rows_10_block.json
    python helium/w3/el1_d1.py --assemble rows*.json --out helium/w3/el1_s2_23S.json
"""
import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el1_a1  # noqa: E402  (also puts helium/wavefunctions, helium/w2 and helium/checks/h5 on the path)

Z = el1_a1.Z
S2_NEED = [(6, 10), (8, 10), (10, 8), (10, 10)]
S2_LIMITS = {"norm_rel": 1e-8, "chi_psi": 1e-7, "psi_g": 1e-6, "vec_psi": 1e-7, "chi_w_rel": 1e-6}


def basis_values(basis, r1, r2, r):
    """Phi_n = phi_n - phi_n(1 <-> 2) at the points, array (points, N), double precision."""
    ia, ib, ic = (np.array([getattr(f, k) for f in basis]) for k in "abc")
    al = np.array([int(f.alpha.p) / int(f.alpha.q) for f in basis])
    be = np.array([int(f.beta.p) / int(f.beta.q) for f in basis])
    kp = np.arange(int(max(ia.max(), ib.max(), ic.max())) + 1)
    P1, P2, P12 = r1[:, None]**kp, r2[:, None]**kp, r[:, None]**kp
    direct = P1[:, ia] * P2[:, ib] * np.exp(-np.outer(r1, al) - np.outer(r2, be))
    swapped = P1[:, ib] * P2[:, ia] * np.exp(-np.outer(r1, be) - np.outer(r2, al))
    return (direct - swapped) * P12[:, ic]


def fields(psi, grad, x1, x2):
    """W psi and g = (H - E) Q_L psi at the points (the formulas of el1_a1.integrands; a test compares them)."""
    dot = lambda a, b: np.einsum("ni,ni->n", a, b)          # noqa: E731
    a1, a2 = np.sqrt(dot(x1, x1)), np.sqrt(dot(x2, x2))
    d1, d2 = dot(grad[:, :3], x1) / a1, dot(grad[:, 3:], x2) / a2
    lam = Z**2 / 2
    return d1 / a1**2 + d2 / a2**2, -(lam / 2) * (1 / a1**2 + 1 / a2**2) * psi - lam * (d1 / a1 + d2 / a2)


def solve_rhs(S, H, x, energy, rhs, prec=512):
    """c with (E S - H + S x x^T S) c = rhs - (x^T rhs / s) S x in arb (rhs: floats), as floats; and x^T rhs/s."""
    import flint
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in x])
        Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
        Sx = Sa * xa
        s = (xa.transpose() * Sx)[0, 0]
        bm = flint.arb_mat([[flint.arb(float(v))] for v in rhs])
        mean = (xa.transpose() * bm)[0, 0] / s
        c = (Sa * energy - Ha + Sx * Sx.transpose()).solve(bm - Sx * mean)
        return [c[i, 0] for i in range(c.nrows())], float(mean.mid())
    finally:
        flint.ctx.prec = old


def s2_row(state, n=8, block=20000, chunk=20000):
    """One row of rule S2: S_2 = <H_A G' W> of an S state by the transformed formula (estimates)."""
    import ea_prime
    import quadrature as qd
    from hessian import Evaluator2, cartesian_derivatives
    from rayleigh import build_components
    t0 = time.time()
    comp = build_components(state.basis, triplet=True)
    ev_psi = Evaluator2(state.float_coefficients())
    r1, r2, r, wq = ea_prime.log_rule(n)
    E0, lam, N = float(state.energy.mid()), Z**2 / 2, len(state.basis)
    wv, gv, sv = np.zeros(N), np.zeros(N), np.zeros(N)
    sums = {}

    def add(key, arr, w):
        sums[key] = sums.get(key, 0.0) + float(np.sum(w * arr))

    for i in range(0, r1.size, block):                       # pass 1: the vectors and the integrals over psi
        sl = slice(i, i + block)
        a1, a2, a, w = r1[sl], r2[sl], r[sl], wq[sl]
        psi, grad, hess = (v[:, 0] for v in cartesian_derivatives(ev_psi, "S", a1, a2, a))
        x1, x2, xr = qd.frame(a1, a2, a)
        Wpsi, g = fields(psi, grad, x1, x2)
        vals = basis_values(state.basis, a1, a2, a)
        wv += (w * Wpsi) @ vals
        gv += (w * g) @ vals
        sv += (w * psi) @ vals
        QL = lam * (np.log(a1) + np.log(a2))
        gQ = np.concatenate([lam * x1 / (a1**2)[:, None], lam * x2 / (a2**2)[:, None]], axis=1)      # grad Q_L
        qpsi, qgrad = QL * psi, QL[:, None] * grad + psi[:, None] * gQ
        lapq = [QL * np.einsum("nii->n", hess[:, b:b + 3, b:b + 3]) + 2 * np.einsum("ni,ni->n", gQ[:, b:b + 3], grad[:, b:b + 3])
                + psi * lam / rr**2 for b, rr in ((0, a1), (3, a2))]
        qhess = np.zeros_like(hess)                           # only the two Laplacians of Q_L psi are used
        qhess[:, 0, 0], qhess[:, 3, 3] = lapq
        own = el1_a1.integrands(psi, grad, hess, psi, grad, hess, x1, x2, xr, E0)
        withq = el1_a1.integrands(psi, grad, hess, qpsi, qgrad, qhess, x1, x2, xr, E0)
        for key, arr in (("norm", own["norm"]), ("ha", own["plain"]), ("psi_g", own["psi_g"]), ("w", psi * Wpsi),
                         ("q", withq["chi_psi"]), ("qf", withq["plain"]), ("qg", withq["chi_g"]), ("qw", qpsi * Wpsi)):
            add(key, arr, w)
    scale = 1 / (2 * math.pi**2)
    wv, gv, sv = wv * scale, gv * scale, sv * scale
    c, mean = solve_rhs(comp.S, comp.hamiltonian(Z), state.x, state.energy, wv - (4 / Z) * gv)
    cf = np.array([float(v.mid()) for v in c])
    s = float(state.s.mid())
    xf = np.array([float(v.mid()) for v in state.x])
    Sx = np.array([[float(comp.S[i, j].p) / float(comp.S[i, j].q) for j in range(N)] for i in range(N)]) @ xf
    ev_chi = Evaluator2(el1_a1.coefficient_dict(state.basis, c))
    for i in range(0, r1.size, chunk):                       # pass 2: chi_wt at the points
        sl = slice(i, i + chunk)
        a1, a2, a, w = r1[sl], r2[sl], r[sl], wq[sl]
        psi, grad, hess = (v[:, 0] for v in cartesian_derivatives(ev_psi, "S", a1, a2, a))
        chi, cgrad, chess = (v[:, 0] for v in cartesian_derivatives(ev_chi, "S", a1, a2, a))
        x1, x2, xr = qd.frame(a1, a2, a)
        vals = el1_a1.integrands(psi, grad, hess, chi, cgrad, chess, x1, x2, xr, E0)
        for key, arr in (("chi_ha", vals["plain"]), ("chi_g", vals["chi_g"]), ("chi_psi", vals["chi_psi"]),
                         ("chi_w", chi * fields(psi, grad, x1, x2)[0])):
            add(key, arr, w)
    norm = sums["norm"]
    q = {k: v / norm for k, v in sums.items()}
    smooth = q["chi_ha"] - q["chi_g"]
    s2 = smooth - (4 / Z) * (q["qf"] - q["ha"] * q["q"]) - (q["qw"] - q["w"] * q["q"]) + (4 / Z) * q["qg"]
    return {"omega": state.omega, "N": N, "order": n, "block": block, "points": int(r1.size), "E": E0, "S2": s2,
            "smooth_part": smooth, "qf": q["qf"], "H_A_mean": q["ha"], "QL_mean": q["q"], "qW": q["qw"],
            "W_mean": q["w"], "qg": q["qg"], "wt_mean_from_vectors": mean,
            "norm_rel": norm / (2 * math.pi**2 * s) - 1, "chi_psi": q["chi_psi"], "psi_g": q["psi_g"],
            "vec_psi": float(np.max(np.abs(sv - Sx)) / np.max(np.abs(Sx))),
            "chi_w_rel": float(wv @ cf) / s / (norm / (2 * math.pi**2 * s)) / q["chi_w"] - 1,
            "seconds": round(time.time() - t0)}


def s2_guards(row):
    return sorted(k for k, lim in S2_LIMITS.items() if not abs(row[k]) <= lim)


def apply_rule_s2(rows):
    """Rule S2 of the docstring. 'value' is None if the rule gives none."""
    by = {(r["omega"], r["order"]): r for r in rows if r["block"] == 20000}
    other = [r for r in rows if (r["omega"], r["order"]) == (10, 10) and r["block"] == 7000]
    missing = [k for k in S2_NEED if k not in by] + ([] if other else ["(10, 10) with blocks of 7000"])
    bad = {str((r["omega"], r["order"], r["block"])): s2_guards(r) for r in rows if s2_guards(r)
           and ((r["omega"], r["order"]) in S2_NEED)}
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}}
    v = by[(10, 10)]["S2"]
    budget = {"basis": 2 * abs(v - by[(8, 10)]["S2"]), "quadrature": abs(v - by[(10, 8)]["S2"]),
              "rounding": abs(v - other[0]["S2"])}
    return {"value": v, "u": sum(budget.values()), "budget": budget,
            "label": "estimate; rule S2 of el1_d1.py: Omega = 10 at order 10; u = twice the change from Omega = 8 "
                     "plus the change from order 8 plus the change with the other block size",
            "steps": {"Omega 6 -> 8 (order 10)": by[(8, 10)]["S2"] - by[(6, 10)]["S2"],
                      "Omega 8 -> 10 (order 10)": v - by[(8, 10)]["S2"]},
            "minus_2Z_S2": -2 * Z * v,
            "guards_at_the_value_row": {k: by[(10, 10)][k] for k in S2_LIMITS}}


def one_electron_s2(charge):
    """SymPy, exact, hydrogen-like 1s: (S_2 direct, S_2 by the transformed formula, -2Z <G' H_A psi|W psi> with
    the closed-form perturbed function of H_A as in run 1, the two residuals of the perturbed-function
    equations). The first two must be equal, the third must equal -2Z times them, the residuals must be 0."""
    import sympy as sp
    r = sp.symbols("r", positive=True)
    Zs = sp.Integer(charge)
    psi = sp.exp(-Zs * r)
    E, V = -Zs**2 / 2, -Zs / r
    lap = lambda f: sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r                     # noqa: E731
    integ = lambda f: sp.integrate(sp.expand(f) * 4 * sp.pi * r**2, (r, 0, sp.oo))    # noqa: E731
    norm = integ(psi**2)
    avg = lambda f: sp.simplify(integ(f) / norm)                                 # noqa: E731
    EmH = lambda f: E * f + lap(f) / 2 - V * f                                   # noqa: E731  (E - H) f
    hA = -sp.Rational(1, 2) * (E - V)**2 * psi - (Zs / 4) * sp.diff(psi, r) / r**2
    Wpsi = sp.diff(psi, r) / r**2
    mean_hA, mean_W = avg(psi * hA), avg(psi * Wpsi)
    QL = Zs**2 / 2 * sp.log(r)
    g = -lap(QL) * psi / 2 - sp.diff(QL, r) * sp.diff(psi, r)
    c = sp.Symbol("c")
    # direct: chi_W = G' (W - <W>) psi
    u = -2 * Zs * sp.log(r) - 2 * Zs**2 * r + c
    chi_W = u.subs(c, sp.solve(avg(u * psi**2), c)[0]) * psi
    res_W = sp.simplify((EmH(chi_W) - (Wpsi - mean_W * psi)) / psi)
    direct = avg(chi_W * hA)
    # transformed: chi_wt = G' wt, wt = (W - <W>) psi - (4/Z) g
    wt = Wpsi - mean_W * psi - (4 / Zs) * g
    ut = -2 * Zs**2 * r + c
    chi_wt = ut.subs(c, sp.solve(avg(ut * psi**2), c)[0]) * psi
    res_wt = sp.simplify((EmH(chi_wt) - wt) / psi)
    qf, q, qW, qg = avg(QL * psi * hA), avg(QL * psi**2), avg(QL * psi * Wpsi), avg(QL * psi * g)
    transformed = (avg(chi_wt * hA) - avg(chi_wt * g) - (4 / Zs) * (qf - mean_hA * q) - (qW - mean_W * q)
                   + (4 / Zs) * qg)
    # run 1's form of the same term: the perturbed function of H_A in closed form, then W
    uA = -Zs**2 / 2 * sp.log(r) + c
    chi_A = uA.subs(c, sp.solve(avg(uA * psi**2), c)[0]) * psi
    res_A = sp.simplify((EmH(chi_A) - (hA - mean_hA * psi)) / psi)
    sec = -2 * Zs * avg(chi_A * Wpsi)
    return sp.simplify(direct), sp.simplify(transformed), sp.simplify(sec), (res_W, res_wt, res_A)


def apply_rule_s2b(rows):
    """Rule S2b of the docstring. 'value' is None if the rule gives none."""
    by = {(r["omega"], r["order"]): r for r in rows if r["block"] == 20000}
    other = [r for r in rows if (r["omega"], r["order"]) == (10, 10) and r["block"] == 7000]
    need = [(6, 10), (8, 10), (10, 10), (10, 12)]
    missing = [k for k in need if k not in by] + ([] if other else ["(10, 10) with blocks of 7000"])
    used = [by[k] for k in need if k in by] + other
    bad = {str((r["omega"], r["order"], r["block"])): s2_guards(r) for r in used if s2_guards(r)}
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}}
    v, v10 = by[(10, 12)]["S2"], by[(10, 10)]["S2"]
    budget = {"basis": 2 * abs(v10 - by[(8, 10)]["S2"]), "quadrature": abs(v - v10), "rounding": abs(v10 - other[0]["S2"])}
    return {"value": v, "u": sum(budget.values()), "budget": budget,
            "label": "estimate; rule S2b of el1_d1.py: Omega = 10 at order 12; u = twice the change from Omega = 8 "
                     "(order 10) plus the change from order 10 plus the change with the other block size",
            "steps": {"Omega 6 -> 8 (order 10)": by[(8, 10)]["S2"] - by[(6, 10)]["S2"],
                      "Omega 8 -> 10 (order 10)": v10 - by[(8, 10)]["S2"], "order 10 -> 12 (Omega 10)": v - v10},
            "minus_2Z_S2": -2 * Z * v,
            "guards_at_the_value_row": {k: by[(10, 12)][k] for k in S2_LIMITS}}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--rows", action="store_true")
    ap.add_argument("--assemble", nargs="+")
    ap.add_argument("--omegas", type=int, nargs="+", default=[6, 8, 10])
    ap.add_argument("--orders", type=int, nargs="+", default=[10])
    ap.add_argument("--block", type=int, default=20000)
    ap.add_argument("--rule", default="a", choices=("a", "b"))
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.check:
        for z in (1, 2):
            print(f"hydrogen-like 1s, Z = {z}: (S_2 direct, S_2 transformed, -2Z S_2 by run 1's form, residuals) =",
                  one_electron_s2(z))
    if args.assemble:
        rows = [r for f in args.assemble for r in json.loads(pathlib.Path(f).read_text())["rows"]]
        rows.sort(key=lambda r: (r["omega"], r["order"], -r["block"]))
        out = {"state": "2^3S", "quantity": "S_2 = <H_A G' W>, the second-order term of D_1 (a.u.)",
               "rule": (apply_rule_s2b if args.rule == "b" else apply_rule_s2)(rows), "rows": rows}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps(out["rule"], indent=1))
    elif args.rows:
        from states import solve_state
        rows = []
        for omega in args.omegas:
            st = solve_state("2^3S", omega)
            for n in args.orders:
                rows.append(s2_row(st, n, block=args.block))
                print(json.dumps(rows[-1]), flush=True)
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps({"state": "2^3S", "rows": rows}, indent=1) + "\n")
