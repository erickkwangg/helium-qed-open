#!/usr/bin/env python3
"""W3b item 4 (run 1 of W3b, 2026-12-28; EXPLORATORY under D-007): the strengths of the label-cross part of
P_L2 for helium 2^3P, by quadrature on the state alone. Every number from this file is an **estimate**.
Nothing here changes a value or a verdict of W3. It is `el2_split.py labels` (run 29, 2^3S) for the P state.

    python helium/w3/el_p_labels.py smoke
    python helium/w3/el_p_labels.py rows --pairs 10:12 --out helium/w3/el_p_labels_rows/S10_n12.json
    python helium/w3/el_p_labels.py apply --out helium/w3/el_p_labels_23P.json --text helium/w3/el_p_labels_23P.txt
    python helium/w3/el_p_labels.py compare --out helium/w3/el_p_labels_compare.json --text helium/w3/el_p_labels_compare.txt

WHAT IS COMPUTED (NOTES.md 37a, 37f; YPP18 = arXiv:1808.00806v3, labels `eq:deltaj`, `eq:PL2:0`). With labels,
    D = D_1 + D_2,   D_a = (1/2) d_a lap_a - (1/2) K d_b  (b the other electron),   K^ij = delta^ij/r + r^i r^j/r^3,
and the "cross" part of P_L2 (RV5: the soft photon emitted by one electron and absorbed by the other) is
<D_1 psi|G|d_2 psi> + <D_2 psi|G|d_1 psi>. Its large-k form is A/k + D/k^2 with first-order values on the state:
[H, d_a] = -(grad_a V), grad_1 V = Z r_1/r_1^3 - r/r^3, grad_2 V = Z r_2/r_2^3 + r/r^3 (r = r_1 - r_2). Summed over
the three components psi_m of the P state and divided by the norm summed over m:
  the K term (the two-electron current):
     cross   A = (1/2) sum_a <d_a psi|K|d_a psi>,    D_K,cross  = (1/2) sum_a <(K d_a psi).(grad_a V) psi>,
     direct  A = <d_1 psi|K|d_2 psi>,                D_K,direct = (1/2) [<(K d_2 psi).(grad_1 V) psi> + <(K d_1 psi).(grad_2 V) psi>],
  the one-electron current, cross (after one integration by parts; grad_1.grad_2 V = 4 pi delta^3(r), which a
  triplet state does not see):
     A = (1/2) <(lap_1 + lap_2) psi d_1.d_2 psi>,    P3_D_cross = (1/2) [<lap_1 psi (grad_2 V).d_1 psi> + <lap_2 psi (grad_1 V).d_2 psi>].
The integrands are run 29's (`el2_split.label_row`), written once for one real component in `label_sums` and
summed over m here; the test file puts the S state through `label_sums` and gets `el2_split.label_row` back.

IDENTITIES THAT HOLD FOR ANY REAL TRIPLET COMPONENT (tests of the quadrature and of the bookkeeping; no published
number in them):
  (i)   the two labels add up: A_cross + A_direct = A_K and D_cross + D_direct = D_K2 of `el2_p_split.direct_row`;
  (ii)  the nuclear part of D_K,direct vanishes (K is transverse), so the nuclear part of D_K,cross is D_K2;
  (iii) the nuclear part of P3_D_cross vanishes ((lap psi)(F.grad psi) is a total divergence for a constant F);
  (iv)  zero_check = <psi (grad_2 V).d_1 psi> = -(1/2)<psi^2 4 pi delta^3(r)> = 0;
  (v)   P3's A is half the 'cross' of rule A2P's stored rows (`el2_a2_g3_23P.json`).
The direct strength of the one-electron current diverges at the nuclei (B_2, C_2), so P3_D_cross has NO sum check
(NOTES.md 37f): it rests on the two steps above, on the 2^3S case and on the sign that the K term's checks confirm.

RULE LP (ESTIMATOR AND u), FIXED HERE BEFORE ANY ROW OF THIS FILE EXISTS
  rows of quadrature.symmetric_rule on H3's double basis of 2^3P (states.STATE_SETUPS), (Omega, order):
      (8, 10), (10, 10), (10, 12)        (the pairs of `el2_p_split_direct.json`, so identity (i) is read on every row)
  for each of D_K,cross, D_K,direct, P3_D_cross (and, as readings, the three A):
      VALUE = the row (10, 12);
      u = 2 |row(10, 10) - row(8, 10)|  (the state's step, whole and doubled)  +  |row(10, 12) - row(10, 10)|  (the order).
  guards (a failure on any row: no value for any quantity, and no rule of mine replaces this one afterwards):
      |norm/exact - 1| <= 1e-8;
      |D_K,direct's nuclear part| <= 1e-8;  |P3_D_cross's nuclear part| <= 1e-8;  |zero_check| <= 1e-8;
      |A_cross + A_direct - A_K| <= 1e-10 and |D_cross + D_direct - D_K2| <= 1e-10 against the stored direct row of
      the same (Omega, order);
      |P3_A_cross - cross/2| <= 1e-10 against rule A2P's stored rows (10, 10) and (10, 12).
  Then, and only after the values are pushed, `compare` reads `el_cross_strengths.py`'s operator values of 2^3P
  (N2's P-042 with H3's Table 4 values: D_K,cross = -(2Z/3)Q3 - (Z/2)Q62 - Q10, D_K,direct = +Q10) and applies the
  section 2 rule: agree if |ours - operators| <= u(ours) + u(operators), disagree above three times that.
  P3_D_cross has nothing to be compared with.

WHAT I KNEW WHEN THIS WAS WRITTEN (not blind; this is a comparison of two of our own code paths, and neither side
is a published number): the operator values of 2^3P (NOTES.md 38e: cross -5.791 340 844, direct +0.043 348 159);
the stored D_K2 by quadrature at the three pairs (-5.747 995 285 at (10, 10); 2.6e-6 below the operators' D_K2,
which run 30 put down to the state's Q3 at Omega = 10), so the SUM of my two K strengths is known in advance and
only their split is new; run 29's label rows of 2^3S (direct +0.026 566 78 = Q10 to 3e-10; P3_D_cross +0.017 460 1;
zero_check and the nuclear parts 3e-12 to 2e-11 at order 10). Of the 2^3P label strengths themselves nothing: the
smoke run (Omega = 4, order 6) prints the four guards' sizes only, to see that the code runs.
The limits 1e-8 are the norm guard's of rules A2 and A2P; for 2^3S the three identities held to 2e-11 at order 10.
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

Z = 2
C2, C3 = 4 / (3 * math.pi), 2 / (3 * math.pi)
ROWS = HERE / "el_p_labels_rows"
PAIRS = [(8, 10), (10, 10), (10, 12)]
VALUE_ROW, STATE_ROW, ORDER_ROW = (10, 12), (8, 10), (10, 10)
QUANTITIES = ("D_cross", "D_direct", "P3_D_cross", "A_cross", "A_direct", "P3_A_cross")
LIMITS = {"norm": 1e-8, "D_direct_nuclear": 1e-8, "P3_D_cross_nuclear": 1e-8, "zero_check": 1e-8,
          "sum_A": 1e-10, "sum_D": 1e-10, "P3_A": 1e-10}
KEYS = ("A_cross", "A_direct", "D_cross", "D_direct", "D_cross_nuclear", "D_direct_nuclear",
        "P3_A_cross", "P3_D_cross", "P3_D_cross_nuclear", "zero_check")


def _dot(x, y):
    return np.einsum("ni,ni->n", x, y)


def label_sums(psi, grad, hess, a1, a2, a12, ww):
    """The weighted sums of the docstring's integrands for ONE real component: psi (n,), grad (n, 6), hess
    (n, 6, 6) at the points (a1, a2, a12) with weights ww. Returns {key: float}, not yet divided by the norm."""
    import quadrature as qd
    from el2_helium import _k_apply
    g1, g2 = grad[:, :3], grad[:, 3:]
    lap1, lap2 = np.einsum("nii->n", hess[:, :3, :3]), np.einsum("nii->n", hess[:, 3:, 3:])
    mixed = np.einsum("nii->n", hess[:, :3, 3:])
    k1, k2 = _k_apply(g1, a1, a2, a12), _k_apply(g2, a1, a2, a12)
    v1, v2, vr = qd.frame(a1, a2, a12)
    n1, n2, ee = Z * v1 / a1[:, None]**3, Z * v2 / a2[:, None]**3, vr / a12[:, None]**3
    out = {"norm": np.sum(ww * psi**2),
           "A_cross": np.sum(ww * 0.5 * (_dot(g1, k1) + _dot(g2, k2))),
           "A_direct": np.sum(ww * _dot(g1, k2)),
           "D_cross": np.sum(ww * 0.5 * (_dot(k1, n1 - ee) + _dot(k2, n2 + ee)) * psi),
           "D_direct": np.sum(ww * 0.5 * (_dot(k2, n1 - ee) + _dot(k1, n2 + ee)) * psi),
           "D_cross_nuclear": np.sum(ww * 0.5 * (_dot(k1, n1) + _dot(k2, n2)) * psi),
           "D_direct_nuclear": np.sum(ww * 0.5 * (_dot(k2, n1) + _dot(k1, n2)) * psi),
           "P3_A_cross": np.sum(ww * 0.5 * (lap1 + lap2) * mixed),
           "P3_D_cross": np.sum(ww * 0.5 * (lap1 * _dot(n2 + ee, g1) + lap2 * _dot(n1 - ee, g2))),
           "P3_D_cross_nuclear": np.sum(ww * 0.5 * (lap1 * _dot(n2, g1) + lap2 * _dot(n1, g2))),
           "zero_check": np.sum(ww * psi * _dot(n2 + ee, g1))}
    return {k: float(v) for k, v in out.items()}


def label_row(state, sym, n=10, chunk=20000):
    """The label strengths of a state by quadrature: sym "P" (three components, summed) or "S" (one)."""
    import quadrature as qd
    from hessian import Evaluator2, cartesian_derivatives
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n)
    sums = dict.fromkeys(("norm",) + KEYS, 0.0)
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a12, ww = r1[sl], r2[sl], r[sl], w[sl]
        psi, grad, hess = cartesian_derivatives(ev, sym, a1, a2, a12)
        for m in range(psi.shape[1]):
            part = label_sums(psi[:, m], grad[:, m], hess[:, m], a1, a2, a12, ww)
            for k, v in part.items():
                sums[k] += v
    norm = sums["norm"]
    out = {k: sums[k] / norm for k in KEYS}
    ncomp = 3 if sym == "P" else 1
    out.update(omega=state.omega, N=len(state.basis), order=n, points=int(r1.size),
               norm_rel=norm / (ncomp * 2 * math.pi**2 * float(state.s.mid())) - 1)
    return out


def smoke(args):
    from states import solve_state
    row = label_row(solve_state("2^3P", 4), "P", 6)
    print({k: f"{abs(row[k]):.1e}" for k in ("norm_rel", "D_direct_nuclear", "P3_D_cross_nuclear", "zero_check")})


def rows(args):
    from states import solve_state
    out, states = [], {}
    for pair in args.pairs:
        omega, n = (int(x) for x in pair.split(":"))
        if omega not in states:
            states[omega] = solve_state("2^3P", omega)
        out.append(label_row(states[omega], "P", n))
        print(json.dumps({k: out[-1][k] for k in ("omega", "order", "points", "norm_rel")}), flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(
            {"state": "2^3P", "label": "estimates (quadrature); W3b item 4, exploratory", "rows": out}, indent=1) + "\n")


def stored_rows():
    out = []
    for f in sorted(ROWS.glob("*.json")):
        out += json.loads(f.read_text())["rows"]
    return out


def apply_rule(label_rows, direct_rows, a2_rows):
    """Rule LP of the docstring. label_rows: rows of `label_row`; direct_rows: rows of el2_p_split_direct.json;
    a2_rows: rows of el2_a2_g3_23P.json. Returns {"guards": ..., "values": {name: {"value", "u", ...}} or None}."""
    by = {(r["omega"], r["order"]): r for r in label_rows}
    dk = {(r["omega"], r["order"]): r for r in direct_rows}
    a2 = {(r["omega"], r["order"]): r for r in a2_rows}
    missing = [p for p in PAIRS if p not in by]
    guards = {}
    for p in PAIRS:
        if p not in by:
            continue
        r, g = by[p], {}
        g["norm"] = abs(r["norm_rel"])
        for k in ("D_direct_nuclear", "P3_D_cross_nuclear", "zero_check"):
            g[k] = abs(r[k])
        g["sum_A"] = abs(r["A_cross"] + r["A_direct"] - dk[p]["A_K"]) if p in dk else float("inf")
        g["sum_D"] = abs(r["D_cross"] + r["D_direct"] - dk[p]["D_K2"]) if p in dk else float("inf")
        if p in (ORDER_ROW, VALUE_ROW):
            g["P3_A"] = abs(r["P3_A_cross"] - 0.5 * a2[p]["cross"]) if p in a2 else float("inf")
        guards[f"{p[0]}:{p[1]}"] = {k: {"size": v, "limit": LIMITS[k], "pass": bool(v <= LIMITS[k])} for k, v in g.items()}
    ok = not missing and all(x["pass"] for g in guards.values() for x in g.values())
    out = {"rule": "LP", "pairs": [list(p) for p in PAIRS], "missing_rows": [list(p) for p in missing],
           "guards": guards, "guards_pass": bool(ok), "values": None}
    if ok:
        out["values"] = {}
        for q in QUANTITIES:
            v = by[VALUE_ROW][q]
            ua = 2 * abs(by[ORDER_ROW][q] - by[STATE_ROW][q])
            ub = abs(v - by[ORDER_ROW][q])
            out["values"][q] = {"value": v, "u": ua + ub, "u_state": ua, "u_order": ub,
                                "label": "estimate; rule LP: the row (10, 12); u = twice the state's step 8 -> 10 at "
                                         "order 10 plus the order's step 10 -> 12 at Omega 10"}
    return out


def apply(args):
    lrows = stored_rows()
    direct_rows = json.loads((HERE / "el2_p_split_direct.json").read_text())["rows"]
    a2_rows = json.loads((HERE / "el2_a2_g3_23P.json").read_text())["rows"]
    res = apply_rule(lrows, direct_rows, a2_rows)
    L = ["W3b item 4 (run 1), EXPLORATORY: the label strengths of P_L2 of helium 2^3P by quadrature on the state alone.",
         "Estimates. Nothing here changes a value or a verdict of W3. Rule LP (el_p_labels.py's docstring).", "",
         "rows (Omega, order):      A cross        A direct       D_K cross       D_K direct      P3 A cross     P3 D cross      norm/exact - 1"]
    for r in sorted(lrows, key=lambda r: (r["omega"], r["order"])):
        L.append(f"   ({r['omega']:2d}, {r['order']:2d})          {r['A_cross']:.10f}  {r['A_direct']:+.10f}  {r['D_cross']:+.9f}  "
                 f"{r['D_direct']:+.10f}  {r['P3_A_cross']:+.10f}  {r['P3_D_cross']:+.10f}  {r['norm_rel']:+.1e}")
    L += ["", "guards (size / limit):"]
    for p, g in res["guards"].items():
        L.append(f"   ({p}) " + "; ".join(f"{k} {x['size']:.1e}/{x['limit']:.0e}{'' if x['pass'] else ' FAIL'}" for k, x in g.items()))
    if res["values"] is None:
        L += ["", f"NO VALUE: missing rows {res['missing_rows']}, guards pass: {res['guards_pass']}"]
    else:
        names = {"D_cross": "K term, cross:   D_K,cross(2^3P)", "D_direct": "K term, direct:  D_K,direct(2^3P)",
                 "P3_D_cross": "one-electron current, cross: P3_D_cross(2^3P)", "A_cross": "K term, cross:   A",
                 "A_direct": "K term, direct:  A", "P3_A_cross": "one-electron current, cross: A"}
        L += ["", "values under rule LP (all guards pass):"]
        for q in QUANTITIES:
            v = res["values"][q]
            L.append(f"   {names[q]:46s} = {v['value']:+.10f}   u = {v['u']:.2e}   (state {v['u_state']:.2e}, order {v['u_order']:.2e})")
        v = res["values"]
        L += ["", f"   D_K,cross / D_K2 = {v['D_cross']['value'] / (v['D_cross']['value'] + v['D_direct']['value']):.6f}; "
              f"P3_D_cross / D_K2 = {v['P3_D_cross']['value'] / (v['D_cross']['value'] + v['D_direct']['value']):+.6f}"]
    res["rows"] = lrows
    res["label"] = "W3b item 4, exploratory (D-007); estimates; rule LP of el_p_labels.py"
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(res, indent=1) + "\n")


def verdict(ours, u, ref, uref):
    U = u + uref
    d = abs(ours - ref)
    return "agree" if d <= U else ("disagree" if d > 3 * U else "in between")


def compare(args):
    """After the values are pushed: against el_cross_strengths.py's operator values (our own second code path)."""
    import el_cross_strengths as ecs
    res = json.loads((HERE / "el_p_labels_23P.json").read_text())
    if res["values"] is None:
        raise SystemExit("rule LP gave no value: nothing to compare")
    v = res["values"]
    c = ecs.combos(ecs.operators("2^3P"))
    out = {"label": "W3b item 4, exploratory: rule LP's values against N2's operator forms with H3's Table 4 values "
                    "(two of our own code paths; no published number is compared here)", "rows": {}}
    L = ["W3b item 4 (run 1), EXPLORATORY: 2^3P label strengths, quadrature (rule LP) against the operator forms",
         "(N2's P-042 with H3's values). Section 2 rule: agree if |difference| <= u(ours) + u(operators).", "",
         "   strength               quadrature (u)                   operators (u)                 difference    allowed     verdict"]
    for q, name, text in (("D_cross", "D_K_cross", "K term, cross"), ("D_direct", "D_K_direct", "K term, direct")):
        ref, uref = c[name]
        vd = verdict(v[q]["value"], v[q]["u"], ref, uref)
        out["rows"][name] = {"ours": v[q]["value"], "u": v[q]["u"], "operators": ref, "u_operators": uref,
                             "difference": v[q]["value"] - ref, "allowed": v[q]["u"] + uref, "verdict": vd}
        L.append(f"   {text:20s}  {v[q]['value']:+.10f} ({v[q]['u']:.1e})   {ref:+.10f} ({uref:.1e})   {v[q]['value'] - ref:+.2e}   "
                 f"{v[q]['u'] + uref:.2e}   {vd}")
    p3 = v["P3_D_cross"]
    L += [f"   one-electron current, cross: {p3['value']:+.10f} ({p3['u']:.1e}); nothing to compare with (no sum check, NOTES.md 37f)", ""]
    k_cross, l3_cross, p3c = C2 * v["D_cross"]["value"], C3 * c["D_3_cross_Z"][0], C2 * p3["value"]
    total = k_cross + l3_cross + p3c
    model = c["model_cross"][0]
    out["coefficients"] = {"K_cross": k_cross, "L3_cross_Z_operators": l3_cross, "P3_cross": p3c, "sum": total,
                           "model_K": c["model_K"][0], "model_L3": c["model_L3"][0], "model": model,
                           "sum_over_model_minus_1": total / model - 1}
    L += ["the coefficient of the logarithm (c_i D_i; c_2 = 4/(3 pi), c_3 = 2/(3 pi)) for 2^3P, NOTES.md 38e's table with",
          "this run's quadrature values (the E_L3 line is still the operators' Z part; not included: as in 38e):",
          "      piece                                        the atom        RV5's model (Z Q3 only)",
          f"      K term of P_L2, cross (quadrature)           {k_cross:+.6f}       {c['model_K'][0]:+.6f}   (10/11)",
          f"      E_L3, cross, Z part (operators)              {l3_cross:+.6f}       {c['model_L3'][0]:+.6f}   (1/11)",
          f"      one-electron current of P_L2, cross          {p3c:+.6f}       {0.0:+.6f}",
          f"      sum                                          {total:+.6f}       {model:+.6f}   (the atom / the model - 1 = "
          f"{(total / model - 1) * 100:+.2f} %)"]
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("smoke")
    r = sub.add_parser("rows")
    r.add_argument("--pairs", nargs="+", default=[f"{a}:{b}" for a, b in PAIRS])
    r.add_argument("--out")
    for name in ("apply", "compare"):
        a = sub.add_parser(name)
        a.add_argument("--out")
        a.add_argument("--text")
    args = ap.parse_args()
    {"smoke": smoke, "rows": rows, "apply": apply, "compare": compare}[args.cmd](args)


if __name__ == "__main__":
    main()
