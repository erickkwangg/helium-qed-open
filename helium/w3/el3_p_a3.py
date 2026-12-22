#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P), run 13 (2026-12-22): the large-k constant A_3 of P_L3 for the 2^3P state, as a
moment of the two sources, by the recipe that gave it for 2^3S (rule A3, el3_a3.py). Every number is an
**estimate**.

Source: YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex), label `eq:PL3c` (lines 311-320), the definition of
P_L3. The printed formula for A_3 (lines 893-905) is NOT used (claim P-134: it has the wrong one-electron
limit). The formulas are el3_a3.py's, which name no state:

    k P_L3(k) = (k^3/10) [3 <t|G|t> - 2 <w|G|d>] - (k^2/4) <L^2>,
    G_3 = -(1/10) [3 <t|t> - 2 <w|d>] - <L^2>/4,
    F_3 = +(1/10) [3 <t|S> - 2 <w|v>],
    A_3 = -(1/10) [3 <S|S> - 2 <u|v>],

with t, w, d and their commutators S, u, v with H - E as in el3_a3.py's docstring (`el3_a3.pieces`). Here
they are evaluated on the three Cartesian components psi_m of the P state (pstate.py: psi_m = r1_m F -
r2_m F~) and summed over m, with the norm summed over m as well (an average over the magnetic sublevels;
the same reading as rules A2P and G3P, el2_p_a2.py). Two things are new for a P state:

- <L^2> = 2, not 0. The basis functions have L = 1 exactly; the row measures <L^2> = sum_m int |sum_a
  r_a x d_a psi_m|^2 / norm as a guard, and the formula for G_3 uses the exact 2.
- The moment form of G_3 is an identity for any function (integration by parts), so on one row it must
  equal the cross form of rule G3P, (1/5) int [2 r^2 (d_1 psi . d_2 psi) - (r . d_1 psi)(r . d_2 psi)],
  to rounding. For 2^3S the two agreed to 6e-17 (el3_a3_23S.json). For a P state the same test also checks
  the coefficient of <L^2>.

EXACT TEST, one electron (`one_electron_2p`, SymPy, run before any helium row): for the hydrogen-like 2p
function z exp(-Z r/2) the same definitions give G_3 = 0 with <L^2> = 2 (YPP18's G_3 has two-electron
terms only), and F_3 = Z^2/8, which is YPP18's F_3 = <E - V> for one electron (-Z^2/8 + Z^2/4). So the
coefficient of <L^2> and the pieces t, S, w, v are right for a P function. A_3 of 2p comes out as a
by-product; the project has no independent value for it.

RULE A3P (fixed here, pushed before any helium row of this script is computed, except the smoke row below;
rule R0 of NOTES.md)
- State: 2^3P on H3's double basis (states.STATE_SETUPS). Four rows of quadrature.symmetric_rule:
  Omega = 6, 8, 10 at order 12, and Omega = 10 at order 10 (rule A2P's rows, for rule A2P's reason: a P
  state needs a higher order than 2^3S).
- Value: A_3 of the row of Omega = 10 at order 12. u = 2 |change from Omega = 8| at order 12 plus |change
  from order 10| at Omega = 10.
- Guards, each row (any failure: no value, and then no rule gives one):
  (1) quadrature norm / exact norm - 1 within 1e-8;
  (2) the kinetic energy from the same Laplacians within 1e-7 of the exact <T> of the matrices;
  (3) <L^2> - 2 within 1e-10;
  (4) G_3 by moments minus G_3 by the cross form, on the same row, within 1e-12;
  (5) F_3 by moments minus our F_3 of 2^3P under rule F3 (el3_f3.json: 2.079 835 929 09, from exact
      matrices at Omega = 18; already compared with YPP18 Table 1): within 2e-5 at Omega = 10 and within
      2e-4 at Omega = 6 and 8, rule A3's limits for 2^3S, unchanged. The moment form of F_3 holds only
      for an exact eigenstate, so this guard tests the code (t, S, w, v) and the state together. A wrong
      factor in S or v would move F_3 by 0.1 or more.
- Reported, not a guard: <u|d> beside <w|v> (equal for an exact eigenstate).
- Then, and only after the value is pushed: `compare_el3_p_constants.py` compares it with YPP18 Table 1's
  A_3 of 2^3P under the section 2 rule.
- What I know (not blind): run 8 printed all of YPP18's Table 1, so the published A_3 of 2^3P has been
  before the lead. I do not have it in front of me in this run, and the rule uses no published number.
- Seen before the push: the guards of one smoke row (`--smoke`: Omega = 4 at order 8, 70 functions),
  which prints the five guard quantities and <u|d> - <w|v>, and no A_3. They are recorded in SMOKE below:
  norm -9.3e-9, <T> +5.2e-8, <L^2> - 2 = 9e-16, G_3 by its two forms 1e-16, F_3 minus rule F3's +3.7e-6,
  <u|d> - <w|v> = 4.1e-7. The limits of guards (3) to (5) were set after seeing them (my first draft had
  1e-7, 1e-9 and ten times rule A3's limits for F_3; the smoke row showed that a P state needs no wider
  limits, so I took the tighter ones); (1) and (2) are rule A2's.
- What I expect: for 2^3S the steps of A_3 were -2.3e-4 (Omega 6 to 8) and +1.3e-5 (8 to 10), u = 2.5e-5.
  The direct A_2 of 2^3P had steps about five times those of 2^3S. So I expect u between 5e-5 and 1e-3.
  A guard may fail: I have seen the F_3 guard only at Omega = 4.
- The exact one-electron test gave, before the smoke row: hydrogen-like 2p, (G_3, F_3, A_3, <L^2>) =
  (0, 1/8, -7/240, 2) for Z = 1 and (0, 1/2, -7/15, 2) for Z = 2, so A_3(2p) = -7 Z^4/240.

    python helium/w3/el3_p_a3.py --check
    python helium/w3/el3_p_a3.py --smoke
    python helium/w3/el3_p_a3.py --rows --omegas 6 8 --orders 12 --out rows_a.json      (or in parts)
    python helium/w3/el3_p_a3.py --assemble rows*.json --out helium/w3/el3_a3_23P.json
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
from el3_a3 import moments  # noqa: E402

Z = 2
NEED = [(6, 12), (8, 12), (10, 10), (10, 12)]
LIMITS = {"norm": 1e-8, "T": 1e-7, "L2": 1e-10, "G3": 1e-12, "F3": 2e-5}      # F3: at Omega = 10; ten times looser below
# The smoke row seen before the rule was pushed (Omega = 4, order 8; guards only, no A_3):
SMOKE = {"omega": 4, "N": 70, "order": 8, "points": 2094432, "norm": -9.31128729675379e-09,
         "T": 5.1991846827803556e-08, "L2": 8.881784197001252e-16, "G3": 9.71445146547012e-17,
         "F3": 3.7470733773581344e-06, "u_d_minus_w_v": 4.12309728581306e-07}


def _one_electron(charge, state):
    """SymPy, exact, for the hydrogen-like function `state` ('1s': exp(-Z r), E = -Z^2/2; '2p': z exp(-Z r/2),
    E = -Z^2/8): the moments (G_3, F_3, A_3, <L^2>) from the definitions of el3_a3.py's docstring, with
    G_3 = -m0/10 - <L^2>/4, and the two one-electron terms of YPP18's printed A_3, <(E - V)^2> and
    pi Z <delta^3(r)>. By rotation each of the three 2p components gives the same full contractions, so one
    component is enough.

    How the integrals are done (no formula for t, S, w, u, d, v is typed in): r is a symbol R and
    f = exp(-q R) a symbol (q = Z or Z/2), with the chain rule d/dx = d/dx|_(R, f) + (x/R) [d/dR - q f d/df].
    Every integrand is then f^2 times a polynomial in x, y, z and powers of R, and
    int x^a y^b z^c dOmega = 2 Gamma((a+1)/2) Gamma((b+1)/2) Gamma((c+1)/2) / Gamma((a+b+c+3)/2) R^(a+b+c)
    for even a, b, c (0 otherwise), int_0^oo R^n exp(-2 q R) dR = n!/(2 q)^(n+1)."""
    import sympy as sp
    x, y, z, R, f = sp.symbols("x y z R f", positive=True)
    X = (x, y, z)
    Zs = sp.Integer(charge)
    q, pre, E = {"1s": (Zs, sp.Integer(1), -Zs**2 / 2), "2p": (Zs / 2, z, -Zs**2 / 8)}[state]

    def D(g, s):
        return sp.diff(g, s) + s / R * (sp.diff(g, R) - q * f * sp.diff(g, f))

    psi = pre * f
    V = -Zs / R
    lap = lambda g: sum(D(D(g, s), s) for s in X)             # noqa: E731
    Hm = lambda g: sp.expand(-lap(g) / 2 + V * g - E * g)     # noqa: E731  (H - E)
    tr = lambda M: (M + M.T) / 2 - sp.eye(3) * M.trace() / 3    # noqa: E731
    t = tr(sp.Matrix(3, 3, lambda i, j: X[j] * D(psi, X[i])))
    w = sp.Matrix([2 * R**2 * D(psi, s) - s * sum(c * D(psi, c) for c in X) for s in X])
    d = sp.Matrix([D(psi, s) for s in X])
    S, u, v = t.applyfunc(Hm), w.applyfunc(Hm), d.applyfunc(Hm)
    Lpsi = sp.Matrix(X).cross(d)
    shift = 12                                                  # clears the negative powers of R

    def integral(expr):
        poly = sp.Poly(sp.expand(expr * R**shift), x, y, z, R, f)
        total = sp.Integer(0)
        for (a, b, c, n, nf), coeff in poly.terms():
            if coeff == 0:                                      # a zero integrand (L psi of the 1s function)
                continue
            assert nf == 2, "every integrand is quadratic in the exponential"
            if a % 2 or b % 2 or c % 2:
                continue
            ang = (2 * sp.gamma(sp.Rational(a + 1, 2)) * sp.gamma(sp.Rational(b + 1, 2))
                   * sp.gamma(sp.Rational(c + 1, 2)) / sp.gamma(sp.Rational(a + b + c + 3, 2)))
            power = a + b + c + n - shift + 2                   # of R under the radial integral
            assert power >= 0, "the radial integral must converge at the nucleus"
            total += coeff * ang * sp.factorial(power) / (2 * q)**(power + 1)
        return sp.simplify(total)

    dot = lambda g, h: sum(gi * hi for gi, hi in zip(g, h))    # noqa: E731
    norm = integral(psi**2)
    L2 = sp.simplify(integral(dot(Lpsi, Lpsi)) / norm)
    m0 = integral(3 * dot(t, t) - 2 * dot(w, d)) / norm
    m1 = integral(3 * dot(t, S) - 2 * dot(w, v)) / norm
    m2 = integral(3 * dot(S, S) - 2 * dot(u, v)) / norm
    ev2 = sp.simplify(integral(psi**2 * (E - V)**2) / norm)
    at_origin = psi.subs({x: 0, y: 0, z: 0, f: 1})**2           # |psi(0)|^2: 1 for 1s, 0 for 2p
    return {"G3": sp.simplify(-m0 / 10 - L2 / 4), "F3": sp.simplify(m1 / 10), "A3": sp.simplify(-m2 / 10),
            "L2": L2, "E_minus_V_squared": ev2, "pi_Z_delta": sp.simplify(sp.pi * Zs * at_origin / norm)}


def one_electron_2p(charge):
    """(G_3, F_3, A_3, <L^2>) of the hydrogen-like 2p function, exact (SymPy; `_one_electron`)."""
    r = _one_electron(charge, "2p")
    return r["G3"], r["F3"], r["A3"], r["L2"]


def printed_one_electron_coefficients(charge=1):
    """Added after rule A3P was pushed; no part of the rule. YPP18's printed A_3 (lines 889-905) has, for one
    electron, only the terms with (E - V)^2 and with delta^3(r_a); the others hold r_12 or both momenta. With
    free coefficients, A_3 = a <(E - V)^2> + b pi Z <delta^3(r)>, the exact moments of the 1s and the 2p
    function give two linear equations. Returns (a, b), exact. As printed, inside the overall 1/10, they would
    be (-4/50, -2/10); run 1 found from 1s alone that this cannot be right (claim P-134)."""
    import sympy as sp
    a, b = sp.symbols("a b")
    eqs = []
    for state in ("1s", "2p"):
        r = _one_electron(charge, state)
        eqs.append(sp.Eq(a * r["E_minus_V_squared"] + b * r["pi_Z_delta"], r["A3"]))
    sol = sp.solve(eqs, (a, b), dict=True)[0]
    return sol[a], sol[b]


def a3_row_p(state, n=12, chunk=20000):
    """G_3, F_3, A_3 of a P state as moments summed over its three components, by quadrature, with the
    guards' quantities (estimates)."""
    import quadrature as qd
    from el3_g3 import g3_integrand
    from hessian import Evaluator2, cartesian_derivatives
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, wq, *_ = qd.symmetric_rule(n)
    sums = dict.fromkeys(("norm", "T", "m0", "m1", "m2", "ud", "wv", "L2", "G3x"), 0.0)
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, grad, hess = cartesian_derivatives(ev, "P", r1[sl], r2[sl], r[sl])
        x1, x2, _ = qd.frame(r1[sl], r2[sl], r[sl])
        ww = wq[sl]
        for m in range(3):
            p, g, h = psi[:, m], grad[:, m], hess[:, m]
            sums["norm"] += float(np.sum(ww * p**2))
            sums["T"] += -0.5 * float(np.sum(ww * p * (np.einsum("nii->n", h[:, :3, :3]) + np.einsum("nii->n", h[:, 3:, 3:]))))
            for k, val in moments(p, g, h, x1, x2).items():
                sums[k] += float(np.sum(ww * val))
            lp = np.cross(x1, g[:, :3]) + np.cross(x2, g[:, 3:])
            sums["L2"] += float(np.sum(ww * np.einsum("ni,ni->n", lp, lp)))
            sums["G3x"] += float(np.sum(ww * g3_integrand(g, r1[sl], r2[sl], r[sl])))
    norm = sums["norm"]
    return {"omega": state.omega, "N": len(state.basis), "order": n, "points": int(r1.size),
            "G3": -sums["m0"] / norm / 10 - 0.5, "G3_cross_form": sums["G3x"] / norm,
            "F3": sums["m1"] / norm / 10, "A3": -sums["m2"] / norm / 10,
            "u_d": sums["ud"] / norm, "w_v": sums["wv"] / norm, "L2": sums["L2"] / norm,
            "norm_rel": norm / (3 * 2 * math.pi**2 * float(state.s.mid())) - 1,
            "T_minus_exact": sums["T"] / norm - float(state.exact["T"].mid()), "E": float(state.energy.mid())}


def guard_values(row, f3_ref):
    """The five guard quantities of a row, in the order of the docstring."""
    return {"norm": row["norm_rel"], "T": row["T_minus_exact"], "L2": row["L2"] - 2,
            "G3": row["G3"] - row["G3_cross_form"], "F3": row["F3"] - f3_ref}


def guards_pass(row, f3_ref):
    g = guard_values(row, f3_ref)
    loose = 1 if row["omega"] >= 10 else 10
    return all(abs(g[k]) <= LIMITS[k] * (loose if k == "F3" else 1) for k in LIMITS)


def apply_rule_a3p(rows, f3_ref):
    """Rule A3P of the docstring on rows of `a3_row_p`; f3_ref: our F_3 of 2^3P under rule F3. Returns a
    dict; 'value' is None if the rule gives none (a missing row or a failed guard)."""
    by = {(r["omega"], r["order"]): r for r in rows}
    missing = [k for k in NEED if k not in by]
    bad = [k for k in NEED if k in by and not guards_pass(by[k], f3_ref)]
    guards = {"%d,%d" % k: guard_values(by[k], f3_ref) for k in NEED if k in by}
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}, "guards": guards}
    top = by[(10, 12)]
    v = top["A3"]
    u_basis = 2 * abs(v - by[(8, 12)]["A3"])
    u_quad = abs(v - by[(10, 10)]["A3"])
    return {"value": v, "u": u_basis + u_quad, "u_basis": u_basis, "u_quadrature": u_quad,
            "label": "estimate; rule A3P of el3_p_a3.py: the row of Omega = 10 at order 12; u = twice the change "
                     "from Omega = 8 plus the change from order 10",
            "steps": {"Omega 6 -> 8 (order 12)": by[(8, 12)]["A3"] - by[(6, 12)]["A3"],
                      "Omega 8 -> 10 (order 12)": v - by[(8, 12)]["A3"],
                      "order 10 -> 12 (Omega 10)": v - by[(10, 10)]["A3"]},
            "G3_of_the_value_row": top["G3"], "F3_of_the_value_row": top["F3"],
            "u_d_minus_w_v": top["u_d"] - top["w_v"], "guards": guards}


def f3_reference():
    return json.loads((HERE / "el3_f3.json").read_text())["2^3P"]["F3"]["value"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="the exact one-electron 2p test (SymPy)")
    ap.add_argument("--smoke", action="store_true", help="Omega = 4, order 8: print the guard quantities only")
    ap.add_argument("--rows", action="store_true")
    ap.add_argument("--assemble", nargs="+", help="row files of --rows: apply rule A3P and write --out")
    ap.add_argument("--omegas", type=int, nargs="+", default=[6, 8, 10])
    ap.add_argument("--orders", type=int, nargs="+", default=[12])
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.check:
        for charge in (1, 2):
            print("hydrogen-like 2p, Z = %d: (G_3, F_3, A_3, <L^2>) =" % charge, one_electron_2p(charge))
    if args.assemble:
        rows = [r for f in args.assemble for r in json.loads(pathlib.Path(f).read_text())["rows"]]
        rows.sort(key=lambda r: (r["omega"], r["order"]))
        out = {"state": "2^3P", "quantity": "A_3 (YPP18 eq. PL3; a.u.), with G_3 and F_3 of the same rows",
               "rule": apply_rule_a3p(rows, f3_reference()), "rows": rows}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps(out["rule"], indent=1))
        return
    from states import solve_state
    if args.smoke:
        row = a3_row_p(solve_state("2^3P", 4), 8)
        g = guard_values(row, f3_reference())
        g["u_d_minus_w_v"] = row["u_d"] - row["w_v"]
        print({"omega": row["omega"], "N": row["N"], "order": row["order"], "points": row["points"]}, g)
        return
    if args.rows:
        rows = []
        for omega in args.omegas:
            st = solve_state("2^3P", omega)
            for n in args.orders:
                rows.append(a3_row_p(st, n))
                print(json.dumps({"omega": omega, "order": n, **guard_values(rows[-1], f3_reference())}), flush=True)
                if args.out:
                    pathlib.Path(args.out).write_text(json.dumps({"state": "2^3P", "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
