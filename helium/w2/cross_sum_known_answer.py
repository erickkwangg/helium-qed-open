"""Task R3 (W2), run 19: a known answer for the cross-sum code of recoil_e6_ii_iii.py (run 18).

Run 18's cross sums X_B and X_C (the third piece of E_ii and E_iii of PYP16 = arXiv:1610.04060v1)
are 2 w <f|G|f_d> with G = (E - H)^-1 on the P^e space, f = n F from Q_X psi and f_d = n F_d
from dQ_X psi. Run 18 had no case with a known answer for that code path (NOTES.md 24b, last
item; 24g, plan item 2). This script supplies one.

For any function W = n w in the domain of H,   G (H - E) W = -W,   so
    <f|G|(H - E) W>   = -<f|W>       (the function of Q_X psi on the left),
    <(H - E) W|G|f_d> = -<W|f_d>     (the function of dQ_X psi on the right).
The right sides are plain integrals. The left sides run through the code path of the cross sum:
the functions F, F_d, u, g, u_d, g_d of recoil_e6_ii_iii.functions_at at the quadrature points,
the vectors over the P^e basis, the exact matrices, recoil_e6_ii_iii.resolvent_bilinear, and the
normalization 2 w / <psi|psi> of the stored rows. Four forms are computed for each operator:
    left_plain        2w [ <f|G|f_W> ]                          -> -2w <f|W>
    left_transformed  2w [ <f - g|G|f_W> - <U|f_W> ]            -> -2w <f|W>
    right_plain       2w [ <f_W|G|f_d> ]                        -> -2w <W|f_d>
    right_transformed 2w [ <f_W|G|f_d - g_d> - <f_W|U_d> ]      -> -2w <W|f_d>
with f_W = (H - E) W formed by recoil_e6_ii_iii.basis_function_terms (the operator on a P^e
primitive). The transformed forms use run 18's regularizing functions U and U_d, so they also
test g = (H - E) U and g_d = (H - E) U_d inside the resolvent.

W is regular and lies outside the span of every P^e basis used: three primitives with the
exponent pair (3, 1) (the bases hold (5/2, 4/5) and (4, 4)), one of them with r12, symmetrized
with the sign sigma of the operator's own P^e space. In a finite basis each identity holds up to
the basis's error for W times its error for the singular function, so the errors must fall as
the P^e basis grows; they do not test the sign of dQ_C itself (only an independent derivation
can), they test that the code's bilinear form <a|G|b> has the right sign, weight and
normalization for each of the two functions that enter the cross sum.

No published number is used. All values are estimates (double-precision quadrature).

    python helium/w2/cross_sum_known_answer.py                            # Omega_S = 8, Omega_P = 4, 6, 8, order 8
    python helium/w2/cross_sum_known_answer.py --order 10 --tag _order10  # the same at order 10

Stored: cross_sum_known_answer.json, .txt (order 8, the order of run 18's rows) and
cross_sum_known_answer_order10.json, .txt. At order 8 the right-hand forms stop at about 1e-6
(plain) and 1e-7 (transformed); at order 10 they go on falling, so that floor is quadrature.
"""

import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
import recoil_e6_ii_iii as r23  # noqa: E402
import spin_second_order as sso  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402

OUT_JSON, OUT_TXT = HERE / "cross_sum_known_answer.json", HERE / "cross_sum_known_answer.txt"
W_EXPONENTS = ("3", "1")
# (a, b, c, coefficient): W = n sum coefficient (phi_abc + sigma phi_abc(swapped)), phi = r1^a r2^b r12^c exp(-3 r1 - r2)
W_FUNCTIONS = ((0, 0, 0, 1.0), (1, 0, 1, 0.5), (0, 2, 0, -0.3))
ONE = ((sp.Integer(1), 0, 0, 0, 0),)


def w_primitives(sigma):
    basis = [Primitive(a, b, c, to_fmpq(W_EXPONENTS[0]), to_fmpq(W_EXPONENTS[1])) for a, b, c, _ in W_FUNCTIONS]
    return sso.Primitives.of_state(basis, [x for *_, x in W_FUNCTIONS], sigma)


def known_answer(omega_s, omega_ps, n=8, rule="log", chunk=20000, prec=512, log=print):
    """{name: {integrals, by_omega_P: {the four forms and their errors}}} at t = kappa = 0."""
    start = time.time()
    ws = r23.Workspace(omega_s, omega_ps, log=log)
    state = ws.state("k0")
    psi = r23.state_primitives(state)
    energy = float(state.energy.mid())
    s = float(state.s.mid())
    bt = r23.basis_function_terms()
    r1, r2, r12, w = sso.quadrature_rule(rule, n)
    out = {"omega_S": omega_s, "N_S": len(ws.basis_s), "omega_P": list(ws.omega_ps), "quadrature_n": n, "rule": rule,
           "E": state.energy.str(30, radius=False), "W_exponents": list(W_EXPONENTS),
           "W_functions": [list(f) for f in W_FUNCTIONS], "rows": {}}
    keys = ("F", "Fd", "ud", "gd")
    for name in r23.NAMES:
        spec = sso.OPERATORS[name]
        sigma, weight = spec["sigma"], float(spec["weight"])
        terms = r23.scalar_terms(name)
        allkeys = list(keys) + [f"{x}_{part}" for part in r23.parts_of(name) for x in "ugkm"]
        weights = {k: psi.weights(terms[k]) for k in allkeys}
        basis = ws.basis_p[name]
        prim = sso.Primitives.of_state(basis, np.ones(len(basis)), sigma)
        wp = w_primitives(sigma)
        w_one, w_g = wp.weights(ONE), wp.weights(bt["g"])
        vec = {k: np.zeros(len(basis)) for k in ("bF", "bg", "bFd", "bgd", "bW")}
        num = {k: 0.0 for k in ("FW", "UfW", "WFd", "fWUd", "WW")}
        for c0 in range(0, r1.size, chunk):
            sl = slice(c0, c0 + chunk)
            a1, a2, a12 = r1[sl], r2[sl], r12[sl]
            wn = w[sl] * sso.n_squared(a1, a2, a12)
            fn = r23.functions_at(psi, psi.values(a1, a2, a12), weights, energy, name, 0.0, 0.0, a1, a2, a12, delta=True)
            wv = wp.values(a1, a2, a12)
            W = sso.Primitives.combine(wv, *w_one, a1, a2, a12)
            fW = sso.Primitives.combine(wv, *w_g, a1, a2, a12) - energy * W
            pv = prim.values(a1, a2, a12)
            pv = pv[:, 0::2] + sigma * pv[:, 1::2]
            for key, f in (("bF", fn["F"]), ("bg", fn["g"]), ("bFd", fn["Fd"]), ("bgd", fn["gd"]), ("bW", fW)):
                vec[key] += pv.T @ (wn * f)
            num["FW"] += float(np.sum(wn * fn["F"] * W))
            num["UfW"] += float(np.sum(wn * fn["u"] * fW))
            num["WFd"] += float(np.sum(wn * W * fn["Fd"]))
            num["fWUd"] += float(np.sum(wn * fW * fn["ud"]))
            num["WW"] += float(np.sum(wn * W * W))
        norm = 1 / (2 * math.pi**2)
        vec = {k: v * norm for k, v in vec.items()}
        num = {k: v * norm for k, v in num.items()}
        w2 = 2 * weight / s
        exact_left, exact_right = -w2 * num["FW"], -w2 * num["WFd"]
        block = {"exact_left": repr(exact_left), "exact_right": repr(exact_right),
                 "U_fW": repr(w2 * num["UfW"]), "fW_Ud": repr(w2 * num["fWUd"]), "W_W": repr(num["WW"] / s),
                 "by_omega_P": {}}
        for op in ws.omega_ps:
            S, T, V, Wm, _ = ws.sub[name][op]
            H = T - 2 * V + Wm
            idx = ws.idx[name][op]
            cols = [vec["bF"][idx], (vec["bF"] - vec["bg"])[idx], vec["bFd"][idx], (vec["bFd"] - vec["bgd"])[idx], vec["bW"][idx]]
            vals = [float(v.mid()) for v in r23.resolvent_bilinear(S, H, state.energy, cols, [(0, 4), (1, 4), (4, 2), (4, 3)], prec)]
            forms = {"left_plain": w2 * vals[0], "left_transformed": w2 * vals[1] - w2 * num["UfW"],
                     "right_plain": w2 * vals[2], "right_transformed": w2 * vals[3] - w2 * num["fWUd"]}
            row = {"N_P": len(idx)}
            for key, value in forms.items():
                exact = exact_left if key.startswith("left") else exact_right
                row[key] = repr(value)
                row[key + "_error"] = repr(value - exact)
            block["by_omega_P"][str(op)] = row
            log(f"  {name} Omega_P = {op}: " + ", ".join(f"{k} {float(row[k + '_error']):+.2e}" for k in forms))
        out["rows"][name] = block
    out["seconds"] = round(time.time() - start, 1)
    return out


def text(out):
    lines = ["A known answer for the cross-sum code of recoil_e6_ii_iii.py (task R3, run 19; estimates).",
             "For W = n w regular and outside the bases: <f|G|(H - E)W> = -<f|W> and <(H - E)W|G|f_d> = -<W|f_d>.",
             f"State: 2^3S at Omega_S = {out['omega_S']} ({out['N_S']} functions); log rule, order {out['quadrature_n']}; "
             f"W: primitives {out['W_functions']} with exponents {out['W_exponents']}.",
             "Every number carries the cross sum's own factor 2 w / <psi|psi> (w = 2/3 for B, 1/3 for C).", ""]
    for name, block in out["rows"].items():
        lines.append(f"Operator {name}: exact left -2w<f|W> = {float(block['exact_left']):+.12f}; "
                     f"exact right -2w<W|f_d> = {float(block['exact_right']):+.12f}")
        lines.append("  Omega_P  N_P   left plain - exact   left transformed - exact   right plain - exact   right transformed - exact")
        for op, row in block["by_omega_P"].items():
            lines.append(f"  {op:>7}  {row['N_P']:>3}   {float(row['left_plain_error']):+.3e}           "
                         f"{float(row['left_transformed_error']):+.3e}                 {float(row['right_plain_error']):+.3e}"
                         f"            {float(row['right_transformed_error']):+.3e}")
        lines.append("")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--omega-s", type=int, default=8)
    parser.add_argument("--omega-p", type=int, nargs="+", default=[4, 6, 8])
    parser.add_argument("--order", type=int, default=8)
    parser.add_argument("--no-store", action="store_true")
    parser.add_argument("--tag", default="", help="stored as cross_sum_known_answer<tag>.json and .txt")
    args = parser.parse_args()
    out = known_answer(args.omega_s, args.omega_p, n=args.order)
    print(text(out))
    if not args.no_store:
        OUT_JSON.with_name(OUT_JSON.stem + args.tag + ".json").write_text(json.dumps(out, indent=1) + "\n")
        OUT_TXT.with_name(OUT_TXT.stem + args.tag + ".txt").write_text(text(out) + "\n")


if __name__ == "__main__":
    main()
