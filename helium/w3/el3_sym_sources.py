#!/usr/bin/env python3
"""W3b item 1 (run 4, 2026-12-29, exploratory; deviation D-007): a brick, the source vectors of E_L3's tensor and
vector channels for either sign between the two electrons' terms and on either kind of function. Every number
from this file is an **estimate** (double-precision quadrature). It forms no response, no logarithmic sum and no
value; it compares nothing with a published number. NOTES.md 42f and 42i.

    python helium/w3/el3_sym_sources.py trial        (a small row on exchange-symmetric functions, sum rules only)

WHAT IT IS. el3_pl3.py's sources are sums over the electrons, f = f_1 + f_2 (f = S, t: tensors; u, v, w, d:
vectors), projected on antisymmetric functions. The label-cross part of E_L3's response needs, beside those rows,
the DIFFERENCE sources f^- = f_1 - f_2 on exchange-symmetric functions (NOTES 37a):
    cross = (1/2) [row of f on Phi^-] - (1/2) [row of f^- on Phi^+]      (tensor and vector channels;
                                                                          the magnetic-dipole channel: el3_m1_form.py).
With a sign tau on the second electron's terms, f^tau = f_1 + tau f_2 (fields by electron: el3_m1_form.label_fields),
a sign sigma_p on the exchange term of the P^o functions, Phi_m = r1_m phi + sigma_p r2_m phi~, and a sign sigma_d on
that of the D^e functions, Phi^ij = T_X^ij phi + sigma_d T_Xbar^ij phi~ (de_states.py), the vectors are
    <Phi_N,i| f^i>/(3 x 2 pi^2) = sum_points w [phi (r1.f) + sigma_p phi~ (r2.f)]/(3 x 2 pi^2),
    <Phi_N^ij| M^ij>/(2 pi^2)   = sum_points w [phi (r1.M.r1) + sigma_d phi~ (r2.M.r2)]/(2 pi^2)       (kind '11'),
                                  sum_points w [phi + sigma_d phi~] (r1.M.r2)/(2 pi^2)                 (kind '12').
(sigma, tau) = (-1, +1) is el3_pl3.source_vectors (a test); (+1, +1) and (-1, -1) vanish for an antisymmetric psi
on a rule that is symmetric in the electrons (a test); (+1, -1) is what item 1 needs.

EXACT MATRICES for the exchange-symmetric functions exist already: sym_p.components_p_plus (1P^o-like) and
de_states.build_components_de(basis, +1) (1D^e-like; W2's code).

SUM RULES (`trial`; targets of the state alone from el3_m1_form.label_row, by channel). For a row on exchange-
symmetric functions with the difference sources and the whole's prefactors, the closure of each constant is
(direct share) - (cross share) of its channel:
    tensor channel:  -(3/(10 s)) sum tau_m^2 -> G_3 (E2),   +(3/(10 s)) sum tau sigma -> F_3 (E2),   -(3/(10 s)) sum sigma^2 -> A_3 (E2);
    vector channel:  +(6/(10 s)) sum alpha^w beta^d -> G_3 (E1E3),  -(6/(10 s)) sum alpha^w alpha^v -> F_3 (E1E3),
                     +(6/(10 s)) sum alpha^u alpha^v -> A_3 (E1E3)
(el3_pl3.closures' normalisation). The A_3 sums converge slowly (weights like omega^-3/2).
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))
import el3_a3  # noqa: E402
import el3_m1_form as m1  # noqa: E402
import el3_pl3  # noqa: E402
import quadrature as qd  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

PVEC, DVEC = el3_pl3.PVEC, el3_pl3.DVEC


def point_fields_tau(ev, r1, r2, r, tau):
    """el3_pl3.point_fields for the sources f_1 + tau f_2: the contractions with r1 and r2 (vectors) and with
    (r1, r1), (r2, r2), (r1, r2) (tensors)."""
    psi, grad, hess = cartesian_derivatives(ev, "S", r1, r2, r)
    psi, grad, hess = psi[:, 0], grad[:, 0], hess[:, 0]
    x1, x2, _ = qd.frame(r1, r2, r)
    dV1, dV2 = el3_a3.potential_gradients(x1, x2)
    (t1, S1, w1, u1, d1, v1, _, _), (t2, S2, w2, u2, d2, v2, _, _) = m1.label_fields(psi, grad, hess, x1, x2, dV1, dV2)
    vecs = {"u": u1 + tau * u2, "v": v1 + tau * v2, "w": w1 + tau * w2, "d": d1 + tau * d2}
    tens = {"S": S1 + tau * S2, "t": t1 + tau * t2}
    p1 = np.stack([np.einsum("ni,ni->n", x1, vecs[k]) for k in PVEC], axis=1)
    p2 = np.stack([np.einsum("ni,ni->n", x2, vecs[k]) for k in PVEC], axis=1)
    c11 = np.stack([np.einsum("ni,nij,nj->n", x1, tens[k], x1) for k in DVEC], axis=1)
    c22 = np.stack([np.einsum("ni,nij,nj->n", x2, tens[k], x2) for k in DVEC], axis=1)
    c12 = np.stack([np.einsum("ni,nij,nj->n", x1, tens[k], x2) for k in DVEC], axis=1)
    return p1, p2, c11, c22, c12


def source_vectors_signed(state, p_basis, d_basis, rule, sigma, tau, chunk=2000):
    """{'u', 'v', 'w', 'd'} over the P^o functions r1 phi + sigma r2 phi~ and {'S', 't'} over the D^e functions
    T_X phi + sigma T_Xbar phi~, for the sources f_1 + tau f_2. Either basis may be None. Normalisation of
    el3_pl3.source_vectors, which is (sigma, tau) = (-1, +1)."""
    r1, r2, r, w = rule[:4]
    ev = Evaluator2(state.float_coefficients())
    pa = el3_pl3._arrays(p_basis) if p_basis else None
    da = el3_pl3._arrays([f for _, f in d_basis]) if d_basis else None
    is11 = np.array([k == "11" for k, _ in d_basis]) if d_basis else None
    outp = np.zeros((len(p_basis), len(PVEC))) if p_basis else None
    outd = np.zeros((len(d_basis), len(DVEC))) if d_basis else None
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        p1, p2, c11, c22, c12 = point_fields_tau(ev, r1[sl], r2[sl], r[sl], tau)
        ww = w[sl][:, None]
        if pa is not None:
            P, Q = el3_pl3._phi(pa, r1[sl], r2[sl], r[sl])
            outp += P.T @ (ww * p1) + sigma * (Q.T @ (ww * p2))
        if da is not None:
            P, Q = el3_pl3._phi(da, r1[sl], r2[sl], r[sl])
            o11 = P.T @ (ww * c11) + sigma * (Q.T @ (ww * c22))
            o12 = (P + sigma * Q).T @ (ww * c12)
            outd += np.where(is11[:, None], o11, o12)
    out = {"points": int(r1.size)}
    if p_basis:
        out.update({k: outp[:, i] / (3 * 2 * math.pi**2) for i, k in enumerate(PVEC)})
    if d_basis:
        out.update({k: outd[:, i] / (2 * math.pi**2) for i, k in enumerate(DVEC)})
    return out


def symmetric_bases(omega_p, omega_d):
    """Small bulk sets on the state's two exponent pairs (for `trial`; no steep rungs, so the A_3 sums and the
    nuclei's part of every sum are far from converged)."""
    import de_states as de
    from pstate import pstate_set
    pb = pstate_set(omega_p, "5/2", "4/5") + pstate_set(omega_p, "4/5", "5/2") + pstate_set(omega_p, "4", "4")
    db = (de.de_set(omega_d, "5/2", "4/5", "11", 1) + de.de_set(omega_d, "4/5", "5/2", "11", 1) + de.de_set(omega_d, "4", "4", "11", 1)
          + de.de_set(omega_d, "5/2", "4/5", "12", 1) + de.de_set(omega_d, "4", "4", "12", 1))
    return pb, db


def symmetric_closures(state, pb, db, order):
    """The six closure sums of a row of the difference sources on exchange-symmetric functions (sums only)."""
    import de_states as de
    import el2_pl2
    import sym_p
    rule = qd.symmetric_rule(order)
    vec = source_vectors_signed(state, pb, db, rule, 1, -1)
    s = float(state.s.mid())
    S, T, V, W = sym_p.components_p_plus(pb)
    omp, (au, av, aw, ad), _ = el2_pl2.spectrum(T - 2 * V + W, S, state.energy, [list(vec[k]) for k in ("u", "v", "w", "d")])
    S, T, V, W = de.build_components_de(db, 1)
    omd, (sg, ta), _ = el2_pl2.spectrum(T - 2 * V + W, S, state.energy, [list(vec["S"]), list(vec["t"])])
    return {"N_P": len(pb), "N_D": len(db), "lowest omega P": float(omp.min()), "lowest omega D": float(omd.min()),
            "G3 E2": float(-3 * np.sum(ta**2) / (10 * s)), "F3 E2": float(3 * np.sum(ta * sg) / (10 * s)),
            "A3 E2": float(-3 * np.sum(sg**2) / (10 * s)),
            "G3 E1E3": float(6 * np.sum(aw * ad) / (10 * s)), "F3 E1E3": float(-6 * np.sum(aw * av) / (10 * s)),
            "A3 E1E3": float(6 * np.sum(au * av) / (10 * s))}


def targets(label_row):
    """(direct share) - (cross share) by channel from a row of el3_m1_form.label_row."""
    return {f"{key} {ch}": label_row[key][f"direct {ch}"] - label_row[key][f"cross {ch}"]
            for key in ("G3", "F3", "A3") for ch in ("E2", "E1E3")}


def trial(args):
    from states import solve_state
    st = solve_state("2^3S", args.omega_s)
    pb, db = symmetric_bases(args.omega_p, args.omega_d)
    got = symmetric_closures(st, pb, db, args.order)
    tgt = targets(m1.label_row(st, args.order))
    lines = ["W3b item 1, a brick: the difference sources of E_L3's tensor and vector channels on exchange-symmetric functions",
             "(ESTIMATES; sum rules only: no response and no value is formed)", "",
             f"  2^3S Omega_S = {args.omega_s}, quadrature order {args.order}; 1P^o-like functions: {got['N_P']} (bulk sets to Omega = {args.omega_p}); "
             f"1D^e-like: {got['N_D']} (to Omega = {args.omega_d}); no steep rungs",
             f"  lowest levels above 2^3S: {got['lowest omega P']:.5f} (P^o), {got['lowest omega D']:.5f} (D^e)", "",
             f"  {'closure':>10s} {'row':>16s} {'state alone':>16s} {'row/target - 1':>15s}"]
    for k, v in tgt.items():
        lines.append(f"  {k:>10s} {got[k]:16.10f} {v:16.10f} {got[k] / v - 1:+15.2e}")
    lines += ["", "  G_3 and F_3 are sums of smooth weights and should be close; A_3's weights fall like omega^-3/2 and its nuclear",
              "  part needs steep rungs, which this trial has not: its sums are expected to fall well short."]
    text = "\n".join(lines)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps({"row": got, "targets": tgt}, indent=1) + "\n")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("trial")
    p.add_argument("--omega-s", type=int, default=6)
    p.add_argument("--omega-p", type=int, default=4)
    p.add_argument("--omega-d", type=int, default=4)
    p.add_argument("--order", type=int, default=8)
    p.add_argument("--out")
    args = ap.parse_args()
    return {"trial": trial}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
