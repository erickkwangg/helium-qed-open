#!/usr/bin/env python3
"""W3 (E_L3): the large-k constants G_3, F_3 and A_3 of P_L3 for 2^3S as moments of the two sources, by
quadrature. Run 5 (2026-12-21). Every number is an **estimate**.

WHY. YPP18's printed formula for A_3 (arXiv:1808.00806v3, bethe_rel_v4.tex lines 893-905) does not have the right
one-electron limit (run 1, NOTES.md 9d, claim P-134), so A_3 cannot be taken from it. This script does not use
it. It takes A_3 from the definition of P_L3 (YPP18 label `eq:PL3c`, lines 311-320) and the expansion of the
resolvent, G(k) = 1/(E - H - k) = -1/k + (H - E)/k^2 - (H - E)^2/k^3 + ...

DEFINITIONS (real state psi; p = -i grad; sums over the electrons a = 1, 2; V = -Z/r1 - Z/r2 + 1/r):
    t^ij = [sum_a r_a^j d_a^i psi]^(2)            (symmetric traceless part),
    w^j  = sum_a (2 r_a^2 d_a^j - r_a^j r_a.d_a) psi,          d^j = sum_a d_a^j psi,
    k P_L3(k) = (k^3/10) [3 <t|G|t> - 2 <w|G|d>] - (k^2/4) <L^2>          (`eq:PL3c`; the factors -i cancel).
With (H - E) psi = 0 the vectors (H - E) t, (H - E) w, (H - E) d are commutators (`check_commutators`, SymPy, for
a generic function and a generic potential):
    S^ij = [sum_a (-d_a^i d_a^j psi - r_a^j (d_a^i V) psi)]^(2),
    u^j  = sum_a [-5 d_a^j psi - 3 (r_a.d_a) d_a^j psi + r_a^j lap_a psi - 2 r_a^2 (d_a^j V) psi + r_a^j (r_a.d_a V) psi],
    v^j  = -sum_a (d_a^j V) psi = -Z (r1^j/r1^3 + r2^j/r2^3) psi,
so, as long as the moments exist (they do to this order: the next term of k P_L3 is B_3/sqrt k),
    G_3 = -(1/10) [3 <t|t> - 2 <w|d>] - <L^2>/4,
    F_3 = +(1/10) [3 <t|S> - 2 <w|v>],
    A_3 = -(1/10) [3 <S|S> - 2 <u|v>].
One electron (hydrogen-like 1s, exact, `one_electron_moments` in SymPy): G_3 = 0, F_3 = Z^2/2, A_3 = -3 Z^4, run
1's exact values. No integrand is more singular than 1/r1^2, 1/r2^2 (u.v at a nucleus).

RULE A3 (fixed here, pushed before any helium row is computed; rule R0 of NOTES.md; rule A2's recipe)
- State: 2^3S on H3's double basis, Omega = 6, 8, 10; quadrature.symmetric_rule at orders 8 and 10.
- Value: A_3 of the row of Omega = 10 at order 10. u = 2 |A_3(Omega = 10) - A_3(Omega = 8)| at order 10, plus
  |A_3(order 10) - A_3(order 8)| at Omega = 10.
- Guards, each row (any failure: no value): quadrature norm / exact norm - 1 within 1e-8; the kinetic energy
  from the same Laplacians within 1e-7 of the exact <T>; and the same row's G_3 and F_3 must equal our own
  earlier values (rules G3 and F3: el3_g3_23S.json, el3_f3.json; both already compared with YPP18 Table 1)
  within 1e-6 and 2e-5 at Omega = 10 (ten times looser at Omega = 6 and 8). The two limits were set before any
  row: the moment form of G_3 and F_3 holds only for an exact eigenstate, so they test the code (t, w, d, S, v)
  and the state together; rule A2's two routes to A_2 differed by 5e-7 at Omega = 10.
- Reported, not a guard: <u|d> beside <w|v> (equal for an exact eigenstate).
- Then, and only after the value is pushed: compare_el3_constants.py compares it with YPP18 Table 1's A_3 of
  2^3S. What I knew: run 1's notes say that a rough estimate "put -(4/5)<(E - V)^2> - D near Table 1's
  A_3 = -49.768", so I have seen that number to five digits. The rule uses none of it.
- NOT RUN in run 5: the runner was busy with rule E2c's rows. The next run computes the rows:

    python helium/w3/el3_a3.py --check
    python helium/w3/el3_a3.py --rows --omegas 6 8 10 --orders 8 10 --out rows.json     (or in parts)
    python helium/w3/el3_a3.py --assemble rows*.json --out helium/w3/el3_a3_23S.json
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

Z = 2
LIMITS = {"G3": 1e-6, "F3": 2e-5}       # at Omega = 10; ten times looser below


def check_commutators():
    """SymPy: for a generic f and a generic V of the six Cartesian coordinates, with H = -(lap_1 + lap_2)/2 + V,
    [H, sum_a r_a^j d_a^i] f, [H, sum_a (2 r_a^2 d_a^j - r_a^j r_a.d_a)] f and [H, sum_a d_a^j] f minus the forms
    of the docstring (before the symmetric traceless part is taken). Returns the largest residual count: the
    number of residuals that do not simplify to 0 (must be 0)."""
    import sympy as sp
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    f, V = sp.Function("f")(*X), sp.Function("V")(*X)
    c = (X[:3], X[3:])

    def lap(g, a):
        return sum(sp.diff(g, s, 2) for s in c[a])

    def H(g):
        return -sp.Rational(1, 2) * (lap(g, 0) + lap(g, 1)) + V * g

    bad = 0
    for i in range(3):
        for j in range(3):
            op = lambda g: sum(c[a][j] * sp.diff(g, c[a][i]) for a in range(2))          # noqa: E731
            want = sum(-sp.diff(f, c[a][i], c[a][j]) - c[a][j] * sp.diff(V, c[a][i]) * f for a in range(2))
            bad += sp.simplify(sp.expand(H(op(f)) - op(H(f)) - want)) != 0
    for j in range(3):
        def wop(g):
            return sum(2 * sum(s**2 for s in c[a]) * sp.diff(g, c[a][j])
                       - c[a][j] * sum(s * sp.diff(g, s) for s in c[a]) for a in range(2))
        want = 0
        for a in range(2):
            r2 = sum(s**2 for s in c[a])
            rd = lambda g, a=a: sum(s * sp.diff(g, s) for s in c[a])                     # noqa: E731
            want += (-5 * sp.diff(f, c[a][j]) - 3 * rd(sp.diff(f, c[a][j])) + c[a][j] * lap(f, a)
                     - 2 * r2 * sp.diff(V, c[a][j]) * f + c[a][j] * rd(V) * f)
        bad += sp.simplify(sp.expand(H(wop(f)) - wop(H(f)) - want)) != 0
        dop = lambda g: sum(sp.diff(g, c[a][j]) for a in range(2))                       # noqa: E731
        bad += sp.simplify(sp.expand(H(dop(f)) - dop(H(f)) + sum(sp.diff(V, c[a][j]) for a in range(2)) * f)) != 0
    return int(bad)


def sym_traceless(M):
    """(M + M^T)/2 - tr(M)/3, for an array (n, 3, 3)."""
    S = 0.5 * (M + np.transpose(M, (0, 2, 1)))
    return S - np.einsum("nii->n", M)[:, None, None] * np.eye(3)[None] / 3


def pieces(psi, grad, hess, x1, x2, dV1, dV2):
    """t, S (n, 3, 3) and w, u, d, v (n, 3) of the docstring at the points. psi (n,), grad (n, 6), hess (n, 6, 6)
    in the Cartesian coordinates (r1, r2); x1, x2 (n, 3) the two position vectors; dV1, dV2 (n, 3) the gradients
    of V with respect to r1 and r2."""
    t = np.zeros(psi.shape + (3, 3))
    M = np.zeros_like(t)
    w, u, d, v = (np.zeros(psi.shape + (3,)) for _ in range(4))
    for x, g, h, dV in ((x1, grad[:, :3], hess[:, :3, :3], dV1), (x2, grad[:, 3:], hess[:, 3:, 3:], dV2)):
        r2 = np.einsum("ni,ni->n", x, x)
        t += np.einsum("ni,nj->nij", g, x)                       # r^j d^i psi: index order (i, j)
        M += -h - np.einsum("ni,nj->nij", dV, x) * psi[:, None, None]
        xg = np.einsum("ni,ni->n", x, g)
        w += 2 * r2[:, None] * g - x * xg[:, None]
        d += g
        u += (-5 * g - 3 * np.einsum("nm,nmj->nj", x, h) + x * np.einsum("nii->n", h)[:, None]
              + psi[:, None] * (-2 * r2[:, None] * dV + x * np.einsum("ni,ni->n", x, dV)[:, None]))
        v += -dV * psi[:, None]
    return sym_traceless(t), sym_traceless(M), w, u, d, v


def potential_gradients(x1, x2, charge=Z):
    """d_1 V and d_2 V for V = -Z/r1 - Z/r2 + 1/r."""
    xr = x1 - x2
    r1, r2, r = (np.sqrt(np.einsum("ni,ni->n", x, x)) for x in (x1, x2, xr))
    return (charge * x1 / r1[:, None]**3 - xr / r[:, None]**3, charge * x2 / r2[:, None]**3 + xr / r[:, None]**3)


def moments(psi, grad, hess, x1, x2, charge=Z):
    """The six integrands (n,) : 3 t.t - 2 w.d, 3 t.S - 2 w.v, 3 S.S - 2 u.v, and u.d, w.v, psi (lap_1 + lap_2) psi."""
    t, S, w, u, d, v = pieces(psi, grad, hess, x1, x2, *potential_gradients(x1, x2, charge))
    # run 6: this line was np.einsum("n...,n...->n", a, b), which numpy rejects (an ellipsis that is summed away);
    # no test of run 5 called `moments`, so the script failed on its first helium row. Same sum, written out.
    dot = lambda a, b: np.sum(a * b, axis=tuple(range(1, a.ndim)))          # noqa: E731
    return {"m0": 3 * dot(t, t) - 2 * dot(w, d), "m1": 3 * dot(t, S) - 2 * dot(w, v),
            "m2": 3 * dot(S, S) - 2 * dot(u, v), "ud": dot(u, d), "wv": dot(w, v)}


def a3_row(state, n=8, chunk=20000):
    """G_3, F_3, A_3 of an S state as moments, by quadrature, with the guards' quantities (estimates)."""
    import quadrature as qd
    from hessian import Evaluator2, cartesian_derivatives
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, wq, *_ = qd.symmetric_rule(n)
    sums = dict.fromkeys(("norm", "T", "m0", "m1", "m2", "ud", "wv"), 0.0)
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, grad, hess = cartesian_derivatives(ev, "S", r1[sl], r2[sl], r[sl])
        psi, grad, hess, ww = psi[:, 0], grad[:, 0], hess[:, 0], wq[sl]
        x1, x2, _ = qd.frame(r1[sl], r2[sl], r[sl])
        sums["norm"] += float(np.sum(ww * psi**2))
        sums["T"] += -0.5 * float(np.sum(ww * psi * (np.einsum("nii->n", hess[:, :3, :3]) + np.einsum("nii->n", hess[:, 3:, 3:]))))
        for k, val in moments(psi, grad, hess, x1, x2).items():
            sums[k] += float(np.sum(ww * val))
    norm = sums["norm"]
    return {"omega": state.omega, "N": len(state.basis), "order": n, "points": int(r1.size),
            "G3": -sums["m0"] / norm / 10, "F3": sums["m1"] / norm / 10, "A3": -sums["m2"] / norm / 10,
            "u_d": sums["ud"] / norm, "w_v": sums["wv"] / norm,
            "norm_rel": norm / (2 * math.pi**2 * float(state.s.mid())) - 1,
            "T_minus_exact": sums["T"] / norm - float(state.exact["T"].mid()), "E": float(state.energy.mid())}


def one_electron_moments(charge):
    """SymPy, hydrogen-like 1s: (G_3, F_3, A_3) from the same definitions, with the radial forms of t, S, w, u, d,
    v derived from the Cartesian ones on the exact 1s function (no formula is typed in)."""
    import sympy as sp
    x, y, z = X = sp.symbols("x y z", real=True)
    rr = sp.sqrt(x**2 + y**2 + z**2)
    Zs = sp.Integer(charge)
    psi = sp.exp(-Zs * rr)
    V = -Zs / rr
    lap = lambda g: sum(sp.diff(g, s, 2) for s in X)          # noqa: E731
    Hm = lambda g: -lap(g) / 2 + V * g + Zs**2 / 2 * g       # noqa: E731  (H - E)
    tr = lambda M: (M + M.T) / 2 - sp.eye(3) * M.trace() / 3    # noqa: E731
    t = tr(sp.Matrix(3, 3, lambda i, j: X[j] * sp.diff(psi, X[i])))
    w = sp.Matrix([2 * rr**2 * sp.diff(psi, s) - s * sum(q * sp.diff(psi, q) for q in X) for s in X])
    d = sp.Matrix([sp.diff(psi, s) for s in X])
    S, u, v = t.applyfunc(Hm), w.applyfunc(Hm), d.applyfunc(Hm)
    r, th = sp.symbols("r theta", positive=True)
    on_axis = {x: r * sp.sin(th), y: 0, z: r * sp.cos(th)}

    def integral(expr):
        e = sp.simplify(expr.subs(on_axis))
        return sp.integrate(sp.integrate(e * 2 * sp.pi * sp.sin(th), (th, 0, sp.pi)) * r**2, (r, 0, sp.oo))

    dot = lambda a, b: sum(p * q for p, q in zip(a, b))        # noqa: E731
    norm = integral(psi**2)
    m0 = integral(3 * dot(t, t) - 2 * dot(w, d)) / norm
    m1 = integral(3 * dot(t, S) - 2 * dot(w, v)) / norm
    m2 = integral(3 * dot(S, S) - 2 * dot(u, v)) / norm
    return sp.simplify(-m0 / 10), sp.simplify(m1 / 10), sp.simplify(-m2 / 10)


def apply_rule_a3(rows, g3_ref, f3_ref):
    """Rule A3 of the docstring on a list of rows of `a3_row`; g3_ref, f3_ref: our values under rules G3 and F3.
    Returns a dict; 'value' is None if the rule gives none (a missing row or a failed guard)."""
    by = {(r["omega"], r["order"]): r for r in rows}
    need = [(6, 8), (6, 10), (8, 8), (8, 10), (10, 8), (10, 10)]
    missing = [k for k in need if k not in by]
    bad = []
    for k in need:
        if k not in by:
            continue
        r, loose = by[k], (1 if k[0] == 10 else 10)
        if not (abs(r["norm_rel"]) <= 1e-8 and abs(r["T_minus_exact"]) <= 1e-7
                and abs(r["G3"] - g3_ref) <= loose * LIMITS["G3"] and abs(r["F3"] - f3_ref) <= loose * LIMITS["F3"]):
            bad.append(k)
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}}
    v = by[(10, 10)]["A3"]
    u_basis = 2 * abs(v - by[(8, 10)]["A3"])
    u_quad = abs(v - by[(10, 8)]["A3"])
    top = by[(10, 10)]
    return {"value": v, "u": u_basis + u_quad, "u_basis": u_basis, "u_quadrature": u_quad,
            "label": "estimate; rule A3 of el3_a3.py: the row of Omega = 10 at order 10; u = twice the change from "
                     "Omega = 8 plus the change from order 8",
            "steps": {"Omega 6 -> 8 (order 10)": by[(8, 10)]["A3"] - by[(6, 10)]["A3"],
                      "Omega 8 -> 10 (order 10)": v - by[(8, 10)]["A3"]},
            "guards_at_the_value_row": {"G3_minus_rule_G3": top["G3"] - g3_ref, "F3_minus_rule_F3": top["F3"] - f3_ref,
                                        "u_d_minus_w_v": top["u_d"] - top["w_v"]}}


def references():
    g3 = json.loads((HERE / "el3_g3_23S.json").read_text())["G3"]["value"]
    f3 = json.loads((HERE / "el3_f3.json").read_text())["2^3S"]["F3"]["value"]
    return g3, f3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--rows", action="store_true")
    ap.add_argument("--assemble", nargs="+", help="row files of --rows: apply rule A3 and write --out")
    ap.add_argument("--omegas", type=int, nargs="+", default=[6, 8, 10])
    ap.add_argument("--orders", type=int, nargs="+", default=[8, 10])
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.check:
        print("commutator residuals that are not 0:", check_commutators())
        print("hydrogen-like 1s (G_3, F_3, A_3), Z = 1, 2:", one_electron_moments(1), one_electron_moments(2))
    if args.assemble:
        rows = [r for f in args.assemble for r in json.loads(pathlib.Path(f).read_text())["rows"]]
        rows.sort(key=lambda r: (r["omega"], r["order"]))
        out = {"state": "2^3S", "quantity": "A_3 (YPP18 eq. PL3; a.u.), with G_3 and F_3 of the same rows",
               "rule": apply_rule_a3(rows, *references()), "rows": rows}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps(out["rule"], indent=1))
        return
    if args.rows:
        from states import solve_state
        rows = []
        for omega in args.omegas:
            st = solve_state("2^3S", omega)
            for n in args.orders:
                row = a3_row(st, n)
                rows.append(row)
                print(json.dumps(row), flush=True)
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps({"state": "2^3S", "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
