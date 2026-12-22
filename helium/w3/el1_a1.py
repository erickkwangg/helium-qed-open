#!/usr/bin/env python3
"""W3 (E_L1): the large-k constants A_1, B_1, C_1 of P_L1 for helium 2^3S. Run 8 (2026-12-22). Every number is
an **estimate** unless a line says exact.

SOURCE. YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex): P_L1 (label `eqL12`, lines 214-218), H^(4) (label `H4`,
221-226), the regularized form (label `eq:HA`, lines 359-372), A_1 (label `A1`, lines 664-667), B_1 (715),
C_1 (720).

    A_1 = -2 <H^(4) G' P^2> = -2 <H_A G' P^2> + 2 <(Q_Y - <Q_Y>) P^2>,          G' = 1/(E - H)',  P = p1 + p2,
    Q_Y = -(1/4)(Z/r1 + Z/r2 - 2/r),
    H_A psi = [-(1/2)(E - V)^2 + (1/4) lap1 lap2 - (Z/4)(r1hat.grad1/r1^2 + r2hat.grad2/r2^2)
               - (1/2) p1^i (delta^ij/r + r^i r^j/r^3) p2^j] psi,
    B_1 = sqrt(2) Z^2 pi <delta(r1) + delta(r2)>,       C_1 = Z^3 pi <delta(r1) + delta(r2)>.

METHOD (all in the 2^3S state's own basis, `states.solve_state`; nothing here uses a 3P basis).
1. chi = G' (P^2 - <P^2>) psi: the exact matrices S, H (solver) and P^2 (`recoil_e5.p2_matrix`, R3) give
   (E S - H + S x x^T S) c = P2 x - <P^2> S x in 512-bit arb, as `ea_prime.second_order_energy` does. P^2 psi is
   no more singular than V psi, so chi has no logarithm at a nucleus and the state's basis describes it.
2. Plain route: <H_A G' P^2> = <chi|H_A psi>, one quadrature at the points with the derivatives of chi and psi
   (`hessian.cartesian_derivatives`), with the integrations by parts of H5's `second_order.vectors`:
   (1/4)<lap1 chi|lap2 psi> (symmetrized) and -(1/2)<grad1 chi|(delta + rhat rhat)/r|grad2 psi>.
3. Transformed route (R3's device for E'_A, `ea_prime.py`): H_A psi behaves like -(Z^2/4) psi/r1^2 at a nucleus, so
   G' H_A psi holds -(Z^2/2) ln r1 psi, which powers of r1 describe poorly; the error of route 2 is the product of
   that error and the (small) error of chi. With Q_L = (Z^2/2)(ln r1 + ln r2) and g = (H - E) Q_L psi =
   -(1/2)(lap Q_L) psi - grad Q_L . grad psi, exactly <chi|g> = -[<Q_L psi|P^2 psi> - <Q_L><P^2>], so
       <H_A G' P^2> = [<chi|H_A psi> - <chi|g>]  -  [<Q_L psi|P^2 psi> - <Q_L><P^2>],
   where the first bracket has no 1/r1^2 term and the second is an expectation value (quadrature with
   `ea_prime.log_rule`, which has the panels a logarithm needs). <Q psi|P^2 psi> is taken in the gradient form
   int Q |D psi|^2 + psi (D Q).(D psi), D = grad1 + grad2, for Q_L and Q_Y alike.
4. One electron (`one_electron_a1`, SymPy, exact): the same formulas on the hydrogen-like 1s state, where
   chi = 2Z (r - <r>) psi in closed form, give A_1 = -2 Z^4 by both routes, run 1's exact value (P-133).

RULE A1 (fixed here, pushed before any helium row of A_1 is computed; rule R0 of NOTES.md; rule A3's recipe)
- State: 2^3S on H3's double basis, Omega = 6, 8, 10, 12, 14; `ea_prime.log_rule` at orders 8 and 10. Rows needed:
  (Omega, order) = (6, 10), (8, 10), (10, 10), (12, 10), (14, 8), (14, 10). The largest basis was chosen from
  timings only (the exact matrices and one evaluation of psi at 10^5 points for Omega = 8, 10, 12; no A_1).
- Value: A_1 by the transformed route at Omega = 14, order 10. u = 2 |A_1(Omega = 14) - A_1(Omega = 12)| at
  order 10, plus |A_1(order 10) - A_1(order 8)| at Omega = 14.
- Guards, each row (any failure: no value). All compare a quadrature with an exact matrix value or with zero;
  none looks at a published number: (i) quadrature norm / exact norm - 1 within 1e-8; (ii) <chi|psi>/<psi|psi>
  within 1e-7 of zero; (iii) <D chi . D psi> by quadrature within 1e-6 (relative) of the exact c^T P2 x;
  (iv) <Q_Y> by quadrature within 1e-7 of the exact -(1/4)(2Z Q53 - 2 Q7) of the matrices; (v) <psi|g> within
  1e-6 of zero ([H, Q_L] is antisymmetric, so this tests the quadrature at the nuclei); (vi) <P^2> by
  quadrature within 1e-7 of the exact x^T P2 x. And one guard over the rows: (vii) the plain and the transformed
  route must come together, |plain - transformed| at Omega = 14 below the same at Omega = 6 (order 10).
- Reported, not guards: the plain route; delta_2 E = <P^2 G' P^2> (exact matrices; YPP18 names it, line 546).
- B_1 and C_1: from Q1 = <delta(r1)> of helium/checks/h5/assemble_h5.json (H3, H5; already compared with PYP21
  Table 4), u from u(Q1). No row in YPP18 Table 1.
- Then, and only after the value is pushed: compare_el1_constants.py compares A_1 with YPP18 Table 1.
- WHAT I KNEW when this rule was written. I have SEEN the published A_1 of 2^3S: -33.989 031 782(2). In this
  run I printed lines 560-636 of YPP18's source to read the numerical details of E_L1, and Table 1 is inside
  that range, so I saw the whole table: A_1, D_1 and E_L1 of both states (E_L1 of 2^3S: -45.1291(35)), and the
  2^3P column. That was a mistake of mine (earlier runs had kept E_L1 unseen); it is recorded in NOTES.md
  section 16. The rule uses none of it: the formula is YPP18's printed one, tested on the one-electron case
  before any helium row, and the guards are identities. I had not computed any helium row of A_1 when this
  was pushed. One small trial row, Omega = 4 at order 6, was run first to see that the code runs
  (el1_a1_trial.json: transformed -33.9790, plain -33.9820; its quadrature guards fail at order 6, as R3's
  rows of that order do). It is not a row of the rule. The one-electron check had passed before it.

    python helium/w3/el1_a1.py --check
    python helium/w3/el1_a1.py --rows --omegas 14 --orders 8 10 --out rows_14.json       (one Omega per call)
    python helium/w3/el1_a1.py --assemble rows*.json --out helium/w3/el1_a1_23S.json
"""
import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for p in ("wavefunctions", "w2", "checks/h5"):
    sys.path.insert(0, str(ROOT / "helium" / p))

Z = 2
NEED = [(6, 10), (8, 10), (10, 10), (12, 10), (14, 8), (14, 10)]
OMEGAS = (6, 8, 10, 12, 14)
TOP = 14
LIMITS = {"norm_rel": 1e-8, "chi_psi": 1e-7, "chi_p2_rel": 1e-6, "qy": 1e-7, "psi_g": 1e-6, "p2": 1e-7}


def one_electron_a1(charge):
    """SymPy, exact, hydrogen-like 1s: (A_1 plain, A_1 transformed, residual of chi's equation). chi = 2Z (r - <r>)
    psi is checked against (E - H) chi = (p^2 - <p^2>) psi; H_A psi, g and both routes follow the docstring with
    one electron. Both A_1 must equal -2 Z^4 and the residual must be 0."""
    import sympy as sp
    r = sp.symbols("r", positive=True)
    Zs = sp.Integer(charge)
    psi = sp.exp(-Zs * r)
    E = -Zs**2 / 2
    V = -Zs / r
    lap = lambda f: sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r                     # noqa: E731
    integ = lambda f: sp.integrate(sp.expand(f) * 4 * sp.pi * r**2, (r, 0, sp.oo))    # noqa: E731
    norm = integ(psi**2)
    avg = lambda f: sp.simplify(integ(f) / norm)                                 # noqa: E731
    p2psi = -lap(psi)
    p2 = avg(psi * p2psi)
    chi = 2 * Zs * (r - avg(psi * r * psi)) * psi
    residual = sp.simplify(E * chi + lap(chi) / 2 - V * chi - (p2psi - p2 * psi))
    hA = -sp.Rational(1, 2) * (E - V)**2 * psi - (Zs / 4) * sp.diff(psi, r) / r**2
    QY = -Zs / (4 * r)
    QL = Zs**2 / 2 * sp.log(r)
    g = -lap(QL) * psi / 2 - sp.diff(QL, r) * sp.diff(psi, r)
    # <Q psi|p^2 psi> in the gradient form: int Q |psi'|^2 + psi Q' psi'
    qp2 = lambda Q: avg(Q * sp.diff(psi, r)**2 + psi * sp.diff(Q, r) * sp.diff(psi, r))    # noqa: E731
    second = 2 * (qp2(QY) - avg(QY * psi**2) * p2)
    plain = -2 * avg(chi * hA) + second
    transformed = -2 * (avg(chi * hA) - avg(chi * g) - (qp2(QL) - avg(QL * psi**2) * p2)) + second
    return sp.simplify(plain), sp.simplify(transformed), residual


def perturbed_function(S, H, M, x, energy, prec=512):
    """c of chi = G' (P^2 - <P^2>) psi in the state's basis (arb), with <P^2>, <P^2 G' P^2>, x^T S c / s (must be
    zero) and s = x^T S x. S, H, M exact (fmpq_mat), x and energy arb."""
    import flint
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in x])
        Sa, Ha, Ma = flint.arb_mat(S), flint.arb_mat(H), flint.arb_mat(M)
        Sx = Sa * xa
        s = (xa.transpose() * Sx)[0, 0]
        d = Ma * xa
        p2 = (xa.transpose() * d)[0, 0] / s
        c = (Sa * energy - Ha + Sx * Sx.transpose()).solve(d - Sx * p2)
        d2e = (d.transpose() * c)[0, 0] / s
        ortho = (Sx.transpose() * c)[0, 0] / s
        return [c[i, 0] for i in range(c.nrows())], p2, d2e, ortho, s
    finally:
        flint.ctx.prec = old


def coefficient_dict(basis, vec):
    """{(alpha, beta): {(a, b, c): float}} for hessian.Evaluator2, like TripletState.float_coefficients."""
    out = {}
    for c, f in zip(vec, basis):
        d = out.setdefault((f.alpha, f.beta), {})
        d[(f.a, f.b, f.c)] = d.get((f.a, f.b, f.c), 0.0) + float(c.mid())
    return out


def integrands(psi, grad, hess, chi, cgrad, chess, x1, x2, xr, E0, charge=Z):
    """The integrands of the docstring at the points (arrays (n,)); psi, chi (n,), gradients (n, 6), Hessians
    (n, 6, 6) in the Cartesian coordinates (r1, r2); x1, x2, xr = r1, r2, r1 - r2 as vectors (n, 3)."""
    dot = lambda a, b: np.einsum("ni,ni->n", a, b)          # noqa: E731
    a1, a2, a = (np.sqrt(dot(v, v)) for v in (x1, x2, xr))
    u1, u2, ur = x1 / a1[:, None], x2 / a2[:, None], xr / a[:, None]
    gp1, gp2, gc1, gc2 = grad[:, :3], grad[:, 3:], cgrad[:, :3], cgrad[:, 3:]
    lp1, lp2 = np.einsum("nii->n", hess[:, :3, :3]), np.einsum("nii->n", hess[:, 3:, 3:])
    lc1, lc2 = np.einsum("nii->n", chess[:, :3, :3]), np.einsum("nii->n", chess[:, 3:, 3:])
    V = -charge / a1 - charge / a2 + 1 / a
    d1, d2 = dot(gp1, u1), dot(gp2, u2)
    lam = charge**2 / 2
    h0 = -0.5 * (E0 - V)**2 * psi - (charge / 4) * (d1 / a1**2 + d2 / a2**2)
    Kg = (gp2 + ur * dot(ur, gp2)[:, None]) / (2 * a)[:, None]
    g = -(lam / 2) * (1 / a1**2 + 1 / a2**2) * psi - lam * (d1 / a1 + d2 / a2)
    D, Dc = gp1 + gp2, gc1 + gc2
    QL = lam * (np.log(a1) + np.log(a2))
    QY = -0.25 * (charge / a1 + charge / a2 - 2 / a)
    DD = dot(D, D)
    return {"norm": psi**2, "chi_psi": chi * psi,
            "plain": chi * h0 + 0.125 * (lc1 * lp2 + lc2 * lp1) - dot(gc1, Kg),
            "chi_g": chi * g, "psi_g": psi * g, "chi_p2": dot(Dc, D), "p2": DD,
            "ql": QL * psi**2, "ql_p2": QL * DD + psi * lam * dot(u1 / a1[:, None] + u2 / a2[:, None], D),
            "qy": QY * psi**2,
            "qy_p2": QY * DD + psi * (charge / 4) * dot(u1 / a1[:, None]**2 + u2 / a2[:, None]**2, D)}


def prepare(state):
    """What a row needs from the exact matrices, once per state: the evaluators of psi and chi, <P^2>,
    <P^2 G' P^2>, the orthogonality check and s."""
    from hessian import Evaluator2
    from rayleigh import build_components
    from recoil_e5 import p2_matrix
    comp = build_components(state.basis, triplet=True)
    S2, M = p2_matrix(state.basis)
    if S2 != comp.S:
        raise ArithmeticError("the two exact overlap matrices differ")
    c, p2, d2e, ortho, s = perturbed_function(comp.S, comp.hamiltonian(Z), M, state.x, state.energy)
    return {"ev_psi": Evaluator2(state.float_coefficients()), "ev_chi": Evaluator2(coefficient_dict(state.basis, c)),
            "p2": float(p2.mid()), "d2e": float(d2e.mid()), "ortho": float(abs(ortho).mid()), "s": float(s.mid()),
            "c": np.array([float(v.mid()) for v in c])}


def a1_row(state, n=8, chunk=20000, rule="log", prep=None):
    """One row of rule A1: A_1 of an S state by both routes, with the guards' quantities (estimates)."""
    import ea_prime
    import quadrature as qd
    from hessian import cartesian_derivatives
    t0 = time.time()
    prep = prep or prepare(state)
    ev_psi, ev_chi, p2, d2e, ortho, s = (prep[k] for k in ("ev_psi", "ev_chi", "p2", "d2e", "ortho", "s"))
    r1, r2, r, wq = ea_prime.log_rule(n) if rule == "log" else qd.symmetric_rule(n)[:4]
    E0 = float(state.energy.mid())
    sums = {}
    for i in range(0, r1.size, chunk):
        sl = slice(i, i + chunk)
        psi, grad, hess = cartesian_derivatives(ev_psi, "S", r1[sl], r2[sl], r[sl])
        chi, cgrad, chess = cartesian_derivatives(ev_chi, "S", r1[sl], r2[sl], r[sl])
        x1, x2, xr = qd.frame(r1[sl], r2[sl], r[sl])
        vals = integrands(psi[:, 0], grad[:, 0], hess[:, 0], chi[:, 0], cgrad[:, 0], chess[:, 0], x1, x2, xr, E0)
        for k, v in vals.items():
            sums[k] = sums.get(k, 0.0) + float(np.sum(wq[sl] * v))
    norm = sums["norm"]
    q = {k: v / norm for k, v in sums.items()}
    qy_exact = -0.25 * (2 * Z * float(state.exact["Q53"].mid()) - 2 * float(state.exact["Q7"].mid()))
    second = 2 * (q["qy_p2"] - q["qy"] * p2)
    x_plain = q["plain"]
    x_tr = (q["plain"] - q["chi_g"]) - (q["ql_p2"] - q["ql"] * p2)
    return {"omega": state.omega, "N": len(state.basis), "order": n, "rule": rule, "points": int(r1.size),
            "E": E0, "A1": -2 * x_tr + second, "A1_plain": -2 * x_plain + second,
            "HA_G_P2_transformed": x_tr, "HA_G_P2_plain": x_plain, "QY_term": second,
            "smooth_part": q["plain"] - q["chi_g"], "QL_P2": q["ql_p2"], "QL_mean": q["ql"],
            "P2_exact": p2, "delta2E": d2e, "ortho_arb": ortho,
            "norm_rel": norm / (2 * math.pi**2 * s) - 1, "chi_psi": q["chi_psi"],
            "chi_p2_rel": q["chi_p2"] / d2e - 1, "qy_minus_exact": q["qy"] - qy_exact, "psi_g": q["psi_g"],
            "p2_minus_exact": q["p2"] - p2, "seconds": round(time.time() - t0)}


def guards(row):
    """The names of the per-row guards of rule A1 that fail on a row (empty: all pass)."""
    tests = {"norm_rel": row["norm_rel"], "chi_psi": row["chi_psi"], "chi_p2_rel": row["chi_p2_rel"],
             "qy": row["qy_minus_exact"], "psi_g": row["psi_g"], "p2": row["p2_minus_exact"]}
    return sorted(k for k, v in tests.items() if not abs(v) <= LIMITS[k])


def apply_rule_a1(rows):
    """Rule A1 of the docstring on rows of `a1_row`. 'value' is None if the rule gives none."""
    by = {(r["omega"], r["order"]): r for r in rows if r.get("rule", "log") == "log"}
    missing = [k for k in NEED if k not in by]
    bad = {str(k): guards(by[k]) for k in NEED if k in by and guards(by[k])}
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}}
    gap = {om: abs(by[(om, 10)]["A1_plain"] - by[(om, 10)]["A1"]) for om in OMEGAS}
    if not gap[TOP] < gap[6]:
        return {"value": None, "why": {"missing rows": [], "failed guards": {"routes": gap}}}
    top = by[(TOP, 10)]
    v = top["A1"]
    u_basis = 2 * abs(v - by[(TOP - 2, 10)]["A1"])
    u_quad = abs(v - by[(TOP, 8)]["A1"])
    return {"value": v, "u": u_basis + u_quad, "u_basis": u_basis, "u_quadrature": u_quad,
            "label": "estimate; rule A1 of el1_a1.py: the transformed route at Omega = 14, order 10; u = twice the "
                     "change from Omega = 12 plus the change from order 8",
            "steps": {"Omega %d -> %d (order 10)" % (a, a + 2): by[(a + 2, 10)]["A1"] - by[(a, 10)]["A1"]
                      for a in OMEGAS[:-1]},
            "plain_route": {str(om): by[(om, 10)]["A1_plain"] for om in OMEGAS},
            "plain_minus_transformed": {str(om): by[(om, 10)]["A1_plain"] - by[(om, 10)]["A1"] for om in OMEGAS},
            "delta2E_P2_G_P2": top["delta2E"],
            "guards_at_the_value_row": {k: top[k] for k in ("norm_rel", "chi_psi", "chi_p2_rel", "qy_minus_exact",
                                                            "psi_g", "p2_minus_exact")}}


def b1_c1(state="2^3S"):
    """B_1 = sqrt(2) Z^2 pi <delta(r1) + delta(r2)> and C_1 = Z^3 pi <...>, with Q1 = <4 pi delta(r1)> of PYP21
    Table 4 as in el3_d3.py (B_3 = 2 sqrt(2) Z^2 (2 Q1) = 8 sqrt(2) Z^2 pi <delta>, so pi <delta> = Q1/2)."""
    ops = json.loads((ROOT / "helium" / "checks" / "h5" / "assemble_h5.json").read_text())[state]["operators"]
    q1, u1 = ops["Q1"]["ours"], ops["Q1"]["u"]
    return {"B1": {"value": math.sqrt(2) * Z**2 * q1 / 2, "u": math.sqrt(2) * Z**2 * u1 / 2},
            "C1": {"value": Z**3 * q1 / 2, "u": Z**3 * u1 / 2},
            "label": "estimates; multiples of Q1 of helium/checks/h5/assemble_h5.json; no row in YPP18 Table 1"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--rows", action="store_true")
    ap.add_argument("--assemble", nargs="+", help="row files of --rows: apply rule A1 and write --out")
    ap.add_argument("--omegas", type=int, nargs="+", default=list(OMEGAS))
    ap.add_argument("--orders", type=int, nargs="+", default=[8, 10])
    ap.add_argument("--rule", default="log", choices=("log", "symmetric"))
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.check:
        for z in (1, 2):
            print(f"hydrogen-like 1s, Z = {z}: (A_1 plain, A_1 transformed, residual) =", one_electron_a1(z))
    if args.assemble:
        rows = [r for f in args.assemble for r in json.loads(pathlib.Path(f).read_text())["rows"]]
        rows.sort(key=lambda r: (r["omega"], r["order"]))
        out = {"state": "2^3S", "quantity": "A_1 (YPP18 label A1; a.u.), with B_1 and C_1",
               "rule": apply_rule_a1(rows), "B1_C1": b1_c1(), "rows": rows}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps({k: out[k] for k in ("rule", "B1_C1")}, indent=1))
        return
    if args.rows:
        from states import solve_state
        rows = []
        for omega in args.omegas:
            st = solve_state("2^3S", omega)
            prep = prepare(st)
            for n in args.orders:
                row = a1_row(st, n, rule=args.rule, prep=prep)
                rows.append(row)
                print(json.dumps(row), flush=True)
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps({"state": "2^3S", "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
