#!/usr/bin/env python3
"""W3 step 3 (helium 2^3S), first part of E_L2: the current operator, the constant A_2 and the
source vector over a 3P basis. Run 2 (2026-12-21). Every number from this file is an **estimate**.

Source: YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex), lines 256-268 (labels `eq:deltaj`, `eq:PL2:0`)
and Appendix B, line 781 (A_2). Atomic units, r = r12, V = -Z/r1 - Z/r2 + 1/r, P = p1 + p2.

Operator (checked in SymPy by `check_operator`, nothing typed from the paper's second line is used
before that check): with p = -i grad and K^ij = delta^ij/r + r^i r^j/r^3,

    delta j^i = i [H4, r1^i + r2^i] = -i D^i,
    D^i = (1/2) sum_a d_a^i lap_a - (1/2) K^ij (d_1^j + d_2^j),

so for a real reference state psi

    P_L2(k) = <delta j G(k) P> = sum_i <D^i psi| G(k) |(d_1 + d_2)^i psi>,   G(k) = 1/(E - H - k),
    A_2 = lim k P_L2(k) = -sum_i <D^i psi|(d_1 + d_2)^i psi>
        = (1/2) sum_a <lap_a psi| lap_a psi + d_1.d_2 psi> + (1/2) <d^i psi| K^ij |d^j psi>,  d = d_1 + d_2,

after one integration by parts (the surface terms vanish: lap_a psi is no worse than 1/r_a). On an exact
eigenstate this is YPP18's printed A_2 (line 781): p1^4 + p2^4 = 4 (E - V)^2 - 2 p1^2 p2^2 and
(p1^2 + p2^2) p1.p2 = 2 (E - V) p1.p2. One electron: A_2 = <p^4>/2 = 5 Z^4/2 (run 1's value).

Source vector over a 3P basis Phi_N,m = r1_m phi_N - r2_m phi_N(swapped) (pstate.py), per Cartesian
component and with the solvers' factor 2 pi^2 dropped:

    a_N = (1/3) sum_i <Phi_N,i| D^i psi> / (2 pi^2)
        = (1/3) [-(1/2) sum_a <div_a Phi_N| lap_a psi> - (1/2) <Phi_N,i| K^ij d^j psi>] / (2 pi^2),
    b_N = (1/3) sum_i <Phi_N,i| d^i psi> / (2 pi^2)      (exact in helium/w2/bethe_log.py; here by
                                                          quadrature, as a test of the quadrature),
    P_L2(k) = 3 a^T [(E - k) S - H]^-1 b / (x^T S x)      (S, H: pstate.py's 3P matrices).

No integrand is more singular than 1/r1^2, 1/r2^2 or 1/r^2, all integrable. The quadrature is H5's
(`quadrature.symmetric_rule`, `hessian.cartesian_derivatives`, `second_order.basis_fields`).

RULE A2 (fixed here, pushed before any helium row of A_2 is computed; rule R0 of NOTES.md)
- State: 2^3S on H3's double basis (states.STATE_SETUPS), Omega = 6, 8, 10; quadrature orders n = 8, 10.
- Value: the row of Omega = 10 at n = 10.
- u = 2 |A_2(Omega = 10) - A_2(Omega = 8)| at n = 10, plus |A_2(n = 10) - A_2(n = 8)| at Omega = 10.
- Guards, each row: quadrature norm / exact norm - 1 within 1e-8; the kinetic energy from the same
  Laplacians, -(1/2) <psi|(lap_1 + lap_2) psi>, within 1e-7 of the exact <T> of the matrices. A row that
  fails has no value and the rule gives none.
- Then, and only after the value is pushed: `compare_el2_constants.py` compares it with YPP18 Table 1's
  A_2 of 2^3S under the section 2 rule. Disclosure: I am not blind. While looking for the formulas in
  the paper's source in this run I printed the lines of Table 1 with A_2, D_2 and E_L2 of both states,
  so I have seen the published A_2 before this rule was written. The rule above uses none of it.

    python helium/w3/el2_helium.py --check-operator
    python helium/w3/el2_helium.py --a2 --omegas 6 8 10 --orders 8 10 --out rows.json     (or in parts)
    python helium/w3/el2_helium.py --assemble rows*.json --out helium/w3/el2_a2_23S.json  (applies the rule)
"""

import argparse
import json
import math
import pathlib
import sys

import flint
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import quadrature as qd  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402
from second_order import basis_fields  # noqa: E402

Z = 2


# ------------------------------------------------------------------------------------------------
# The operator, in SymPy

def check_operator(components=(0, 1, 2), k_coefficient=sp.Rational(-1, 2)):
    """i [H4, r1^i + r2^i] f = -i D^i f for a generic function f of the six Cartesian coordinates.

    Only the momentum-dependent parts of H4 (YPP18 label `H4`) do not commute with the coordinates:
    -(p1^4 + p2^4)/8 and -(1/2) p1^a K^ab p2^b. Returns the list of the residuals, one per component
    (each must be 0), with the coefficient of every derivative of f simplified separately.
    `k_coefficient` is the factor of K^ij (d_1 + d_2)^j in D (the tests show that another one fails).
    """
    x1, y1, z1, x2, y2, z2 = X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    f = sp.Function("f")(*X)
    c1, c2 = (x1, y1, z1), (x2, y2, z2)
    rv = [u - v for u, v in zip(c1, c2)]
    r = sp.sqrt(sum(u**2 for u in rv))
    K = [[(1 if i == j else 0) / r + rv[i] * rv[j] / r**3 for j in range(3)] for i in range(3)]

    def lap(g, c):
        return sum(sp.diff(g, u, 2) for u in c)

    def h4(g):
        # p^4 = lap lap;  p1^a K^ab p2^b g = -d_1a (K^ab d_2b g)
        oo = -sum(sp.diff(K[a][b] * sp.diff(g, c2[b]), c1[a]) for a in range(3) for b in range(3))
        return -sp.Rational(1, 8) * (lap(lap(g, c1), c1) + lap(lap(g, c2), c2)) - sp.Rational(1, 2) * oo

    out = []
    for i in components:
        R = c1[i] + c2[i]
        comm = sp.I * (h4(R * f) - R * h4(f))                                   # delta j^i f
        D = (sp.Rational(1, 2) * (sp.diff(lap(f, c1), c1[i]) + sp.diff(lap(f, c2), c2[i]))
             + k_coefficient * sum(K[i][j] * (sp.diff(f, c1[j]) + sp.diff(f, c2[j])) for j in range(3)))
        diff = sp.expand(comm + sp.I * D)
        atoms = sorted(diff.atoms(sp.Derivative) | {f}, key=str)
        poly = sp.collect(diff, atoms, evaluate=False)
        out.append(sum(abs(sp.simplify(c)) for c in poly.values()))
    return out


# ------------------------------------------------------------------------------------------------
# Quadrature

def psi_fields(ev, r1, r2, r12):
    """psi, d psi = (d_1 + d_2) psi (n, 3), lap_1 psi, lap_2 psi, d_1.d_2 psi, at the points (S state)."""
    psi, grad, hess = cartesian_derivatives(ev, "S", r1, r2, r12)
    grad, hess = grad[:, 0], hess[:, 0]
    lap1 = np.einsum("nii->n", hess[:, :3, :3])
    lap2 = np.einsum("nii->n", hess[:, 3:, 3:])
    mixed = np.einsum("nii->n", hess[:, :3, 3:])
    return psi[:, 0], grad[:, :3] + grad[:, 3:], lap1, lap2, mixed


def _k_apply(g, r1, r2, r12):
    """K^ij g^j with K = (delta + r^ r^)/r, at the points (frame of quadrature.frame)."""
    vr = qd.frame(r1, r2, r12)[2]
    ur = vr / r12[:, None]
    return (g + ur * np.einsum("ni,ni->n", g, ur)[:, None]) / r12[:, None]


def a2_row(state, n=8, chunk=20000):
    """A_2 of an S state by quadrature, with its three parts and the two guards (estimates)."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n)
    sums = dict.fromkeys(("norm", "T", "p4", "cross", "K"), 0.0)
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, g, lap1, lap2, mixed = psi_fields(ev, r1[sl], r2[sl], r[sl])
        ww = w[sl]
        sums["norm"] += float(np.sum(ww * psi**2))
        sums["T"] += float(np.sum(ww * psi * (lap1 + lap2))) * -0.5
        sums["p4"] += float(np.sum(ww * (lap1**2 + lap2**2)))
        sums["cross"] += float(np.sum(ww * (lap1 + lap2) * mixed))
        sums["K"] += float(np.sum(ww * np.einsum("ni,ni->n", g, _k_apply(g, r1[sl], r2[sl], r[sl]))))
    norm = sums["norm"]
    exact_norm = 2 * math.pi**2 * float(state.s.mid())
    p4, cross, kk = sums["p4"] / norm, sums["cross"] / norm, sums["K"] / norm
    return {"omega": state.omega, "N": len(state.basis), "order": n, "points": int(r1.size),
            "A2": 0.5 * (p4 + cross) + 0.5 * kk, "p4": p4, "cross": cross, "K": kk,
            "norm_rel": norm / exact_norm - 1,
            "T_minus_exact": sums["T"] / norm - float(state.exact["T"].mid()),
            "E": float(state.energy.mid())}


def steep_rule(n, extra=(), rmax=90.0, power=4):
    """quadrature.symmetric_rule with more panels where a steep basis function lives (added in run 2
    after trial B; see NOTES.md section 10e). `extra` are radii: for every outer node r they are added
    as break points of the middle variable on (0, r), the distance from the nucleus of the electron that
    the rule resolves there. With extra = () the points and weights are symmetric_rule's (tested).
    Returns r1, r2, r12, w."""
    ro, wo = qd._composite(0.0, rmax, list(qd.OUTER_BREAKS), n)
    near = (0.003, 0.01, 0.03, 0.1, 0.4, 1.0, 2.0, 4.0)
    R1, R2, R, W = [], [], [], []
    for r, wr in zip(ro, wo):
        inner = ({r * f for f in (1e-3, 0.01, 0.05, 0.3, 0.7)} | {r - d for d in near if d < r}
                 | {e for e in extra if e < r})
        m_in, w_in = qd._composite(0.0, r, sorted(inner), n)
        m_out, w_out = qd._composite(r, r + rmax, sorted({r + d for d in near} | {r + b for b in qd.OFFSET_BREAKS}), n)
        for r1, w1 in zip(np.concatenate([m_in, m_out]), np.concatenate([w_in, w_out])):
            lo, hi = abs(r1 - r), r1 + r
            breaks = [lo + b for b in qd.OFFSET_BREAKS]
            if lo < 0.05:
                breaks += [lo * f for f in (2.0, 4.0, 8.0, 16.0, 32.0, 64.0) if lo * f < 0.1]
            nodes, wi = qd._composite(lo, hi, sorted(breaks), n)
            R1.append(np.full(nodes.shape, r1))
            R2.append(nodes)
            R.append(np.full(nodes.shape, r))
            W.append(wr * w1 * wi)
    r1, r2, r12 = np.concatenate(R1), np.concatenate(R2), np.concatenate(R)
    w = np.concatenate(W) * 8 * math.pi**2 * r1 * r2 * r12
    chi = r2**power / (r1**power + r2**power)
    return (np.concatenate([r1, r2]), np.concatenate([r2, r1]), np.concatenate([r12, r12]),
            np.concatenate([w * chi, w * chi]))


def source_vectors(state, p_basis, n=8, chunk=1500, overlap=False, rule=None):
    """a_N, b_N of the docstring (and the quadrature overlap matrix if asked), for an S state.
    rule: (r1, r2, r12, w) to use instead of quadrature.symmetric_rule(n)."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n) if rule is None else rule
    N = len(p_basis)
    a, b = np.zeros(N), np.zeros(N)
    a_parts = np.zeros((2, N))
    Sq = np.zeros((N, N)) if overlap else None
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a12 = r1[sl], r2[sl], r[sl]
        psi, g, lap1, lap2, mixed = psi_fields(ev, a1, a2, a12)
        val, g1, g2, _, _ = basis_fields(p_basis, "P", a1, a2, a12)
        div1 = np.einsum("nNmm->nN", g1)
        div2 = np.einsum("nNmm->nN", g2)
        ww = w[sl] / 3
        a_parts[0] += -0.5 * ((ww * lap1) @ div1 + (ww * lap2) @ div2)
        a_parts[1] += -0.5 * np.einsum("n,nNm,nm->N", ww, val, _k_apply(g, a1, a2, a12))
        b += np.einsum("n,nNm,nm->N", ww, val, g)
        if overlap:
            Sq += np.einsum("n,nNm,nMm->NM", ww, val, val)
    scale = 1 / (2 * math.pi**2)
    a = (a_parts[0] + a_parts[1]) * scale
    out = {"a": a, "b": b * scale, "a_p3": a_parts[0] * scale, "a_K": a_parts[1] * scale}
    if overlap:
        out["S"] = Sq * scale
    return out


# ------------------------------------------------------------------------------------------------
# The response from one 3P basis (pseudostates)

def pseudostates(H, S, E, vectors, prec=512):
    """omega_n = E_n - E and c_n^T v for each vector v (c_n^T S c_n = 1), by flint's approximate
    eigen-solver at `prec` bits. H, S: exact 3P matrices (fmpq_mat); vectors: lists of floats or arb."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
        vals, R = Sa.solve(Ha, algorithm="approx").eig(right=True, algorithm="approx")
        n = Sa.nrows()
        Rr = flint.arb_mat([[R[i, j].real.mid() for j in range(n)] for i in range(n)])
        SR = Sa * Rr
        norms = [sum((Rr[i, k] * SR[i, k] for i in range(n)), flint.arb(0)).sqrt() for k in range(n)]
        proj = []
        for v in vectors:
            col = Rr.transpose() * flint.arb_mat([[flint.arb(float(t)) if not isinstance(t, flint.arb) else t]
                                                  for t in v])
            proj.append([float((col[k, 0] / norms[k]).mid()) for k in range(n)])
        omegas = [float((vals[k].real - E).mid()) for k in range(n)]
        return np.array(omegas), [np.array(p) for p in proj]
    finally:
        flint.ctx.prec = old


def pl2(k, omegas, alpha, beta, s):
    """P_L2(k) = -3 sum_n alpha_n beta_n / (omega_n + k) / s  (s = x^T S x of the reference state)."""
    k = np.atleast_1d(np.asarray(k, float))
    return -3 * np.sum(alpha * beta / (omegas + k[:, None]), axis=1) / s


def apply_rule_a2(rows):
    """Rule A2 of the docstring on a list of rows of `a2_row`. Returns a dict; 'value' is None if the
    rule gives no value (a missing row or a failed guard)."""
    by = {(r["omega"], r["order"]): r for r in rows}
    need = [(6, 8), (6, 10), (8, 8), (8, 10), (10, 8), (10, 10)]
    missing = [k for k in need if k not in by]
    bad = [k for k in need if k in by
           and not (abs(by[k]["norm_rel"]) <= 1e-8 and abs(by[k]["T_minus_exact"]) <= 1e-7)]
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}}
    v = by[(10, 10)]["A2"]
    u_basis = 2 * abs(v - by[(8, 10)]["A2"])
    u_quad = abs(v - by[(10, 8)]["A2"])
    return {"value": v, "u": u_basis + u_quad, "u_basis": u_basis, "u_quadrature": u_quad,
            "label": "estimate; rule A2 of el2_helium.py: the row of Omega = 10 at order 10; u = twice the "
                     "change from Omega = 8 plus the change from order 8",
            "steps": {"Omega 6 -> 8 (order 10)": by[(8, 10)]["A2"] - by[(6, 10)]["A2"],
                      "Omega 8 -> 10 (order 10)": v - by[(8, 10)]["A2"]}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check-operator", action="store_true")
    ap.add_argument("--a2", action="store_true")
    ap.add_argument("--assemble", nargs="+", help="row files of --a2: apply rule A2 and write --out")
    ap.add_argument("--omegas", type=int, nargs="+", default=[6, 8, 10])
    ap.add_argument("--orders", type=int, nargs="+", default=[8, 10])
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.check_operator:
        print("residuals of i[H4, r1 + r2] + i D:", check_operator())
    if args.assemble:
        rows = [r for f in args.assemble for r in json.loads(pathlib.Path(f).read_text())["rows"]]
        rows.sort(key=lambda r: (r["omega"], r["order"]))
        out = {"state": "2^3S", "quantity": "A_2 (YPP18 eq. PL2; a.u.)", "rule": apply_rule_a2(rows), "rows": rows}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps(out["rule"], indent=1))
        return
    if args.a2:
        from states import solve_state
        rows = []
        for omega in args.omegas:
            st = solve_state("2^3S", omega)
            for n in args.orders:
                row = a2_row(st, n)
                rows.append(row)
                print(json.dumps(row), flush=True)
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps({"state": "2^3S", "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
