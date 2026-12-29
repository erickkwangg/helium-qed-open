#!/usr/bin/env python3
"""W5 stage D2, part 2: the spin-independent static part of the NRQED Hamiltonian through 1/m^4, on the energy shell,
from the Dirac spinors with our own form factors (stage D1). Pushed before any comparison with a printed expression.

    python helium/w5/d2_static_p4.py      # writes d2_static_p4.json and d2_static_p4_output.txt (under a minute)

What is computed (exact; m = 1):
- To first order in a static potential V = e A^0, the Foldy-Wouthuysen Hamiltonian's matrix element between free
  states on the energy shell (|p| = |p'|) is V(q) ubar(p') Gamma^0(q) u(p) with normalized Dirac spinors (u^dagger u = 1):
  the free FW transformation maps the Pauli spinor to u(p), and the terms of the form [H0, X] that the rest of the
  transformation adds vanish on the energy shell. Off the shell the Hamiltonian is not unique, so only the energy-shell
  combination is a test.
- p = k (0, 0, 1), p' = k (sin t, 0, cos t), q = p' - p, |q|^2 = 2 k^2 (1 - c), c = cos t; Gamma^0 as in stage D2 part 1,
  with F1(q^2) = 1 - F1p |q|^2 + (F1pp/2) |q|^4 and F2(q^2) = kappa - F2p |q|^2 (q^0 = 0, q^2 = -|q|^2), averaged over
  the spin, expanded to k^4. The result is written as 1 + a1 |q|^2 + a2 |q|^4 + a3 s |q|^2 with s = k^2 = (p^2 + p'^2)/2,
  which must fit every power of c (a check of the form).
- In coordinate space, on the energy shell: |q|^2 V(q) -> -nabla^2 V, |q|^4 V(q) -> nabla^4 V and s |q|^2 V(q) ->
  -(1/2){p^2, nabla^2 V}. So H_static = V - a1 nabla^2 V + a2 nabla^4 V - (a3/2){p^2, nabla^2 V} + O(1/m^6).
- With D1's F1'(0), F1''(0) = 2 x (the q^4 coefficient of F1), F2(0) and F2'(0), each exact in eps.

Checks without a printed NRQED Hamiltonian:
  1. the form fits (every power of c matched);
  2. the tree level (all form factors off) gives the Darwin term (1/8) nabla^2 V of H^(4); and the spin-averaged
     u(p')^dagger u(p) from the explicit matrices equals the closed form N^2 [1 + p.p'/(E + 1)^2] through k^4
     (a check of the matrix code). The tree-level {p^2, nabla^2 V} and nabla^4 V coefficients are results here,
     compared with the printed Hamiltonian only after the push;
  3. the nabla^2 V coefficient equals stage D2 part 1's (1/8 + F1'(0) + kappa/4).
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d2_h5_se as d2  # noqa: E402  (Pauli and Dirac matrices)

eps = sp.Symbol("epsilon")


def reduce_on_shell():
    k, c = sp.symbols("k c", positive=True)
    st = sp.Symbol("sn", positive=True)  # sin t, a positive symbol (so conjugation is trivial); sn^2 = 1 - c^2 at the end
    p = sp.Matrix([0, 0, k])
    pp = sp.Matrix([k * st, 0, k * c])
    qv = pp - p
    q2 = sp.expand(sum(x**2 for x in qv))
    s = d2.pauli()
    g0, gs = d2.dirac()
    E = sp.sqrt(1 + k**2)  # |p| = |p'|
    N = sp.sqrt((E + 1) / (2 * E))

    def block(vec):
        sd = sum((vec[i] * s[i] for i in range(3)), sp.zeros(2))
        return N * sp.Matrix(sp.BlockMatrix([[sp.eye(2)], [sd / (E + 1)]]))

    B, Bp = block(p), block(pp)
    F1p, F1pp, F2p, kap = sp.symbols("F1p F1pp F2p kappa")
    F1 = 1 - F1p * q2 + F1pp / 2 * q2**2
    F2 = kap - F2p * q2
    sig0 = [sp.I / 2 * (g0 * gs[j] - gs[j] * g0) for j in range(3)]
    sq = -sum((sig0[j] * qv[j] for j in range(3)), sp.zeros(4))
    Gamma0 = g0 * F1 + sp.I / 2 * F2 * sq
    Mx = (Bp.T.applyfunc(sp.conjugate)) * g0 * Gamma0 * B
    unshell = lambda e_: sp.expand(sp.expand(e_).subs(st, sp.sqrt(1 - c**2)))  # noqa: E731
    si = sp.expand(Mx.trace() / 2)
    ser = unshell(sp.series(si, k, 0, 5).removeO())
    q2 = unshell(q2)
    if ser.has(sp.sqrt(1 - c**2)):
        raise ValueError("an odd power of sin t is left in the spin-averaged part")
    # fit 1 + a1 q2 + a2 q2^2 + a3 s q2, s = k^2
    a1, a2, a3 = sp.symbols("a1 a2 a3")
    model = sp.expand(1 + a1 * q2 + a2 * q2**2 + a3 * k**2 * q2)
    diff = sp.expand(ser - model)
    eqs = []
    for power in range(0, 5):
        coef = sp.expand(diff.coeff(k, power))
        eqs += [sp.expand(coef).coeff(c, j) for j in range(0, 5)]
    eqs = [e_ for e_ in eqs if e_ != 0]
    sol = sp.solve(eqs, [a1, a2, a3], dict=True)
    fits = len(sol) == 1 and all(sp.simplify(e_.subs(sol[0])) == 0 for e_ in eqs)
    # internal check: the tree part F1 = 1, F2 = 0 equals N^2 [1 + p.p'/(E + 1)^2] (spin-averaged u'^dagger u)
    tree = sp.expand(si.subs({F1p: 0, F1pp: 0, F2p: 0, kap: 0}))
    closed = N**2 * (1 + (k**2 * c) / (E + 1) ** 2)
    tree_ok = sp.simplify(unshell(sp.series(tree - closed, k, 0, 5).removeO())) == 0
    return (sol[0] if sol else None), fits, (F1p, F1pp, F2p, kap), tree_ok


def main():
    lines = []
    w = lines.append
    w("W5 stage D2, part 2: the spin-independent static NRQED Hamiltonian through 1/m^4 on the energy shell (d2_static_p4.py)")
    sol, fits, (F1p, F1pp, F2p, kap), tree_ok = reduce_on_shell()
    chk = {"1_form_fits": bool(fits), "2_tree_equals_closed_form": bool(tree_ok)}
    a1, a2, a3 = (sp.expand(sol[sp.Symbol(n)]) for n in ("a1", "a2", "a3"))
    coef_lap = sp.expand(-a1)        # of nabla^2 V
    coef_lap2 = sp.expand(a2)        # of nabla^4 V
    coef_anti = sp.expand(-a3 / 2)   # of {p^2, nabla^2 V}
    off = {F1p: 0, F1pp: 0, F2p: 0, kap: 0}
    chk["2_tree_Darwin_1/8"] = coef_lap.subs(off) == sp.Rational(1, 8)
    chk["3_equals_part_1"] = sp.expand(coef_lap - (sp.Rational(1, 8) + F1p + kap / 4)) == 0
    w(f"H_static = V + ({coef_lap}) nabla^2 V + ({coef_lap2}) nabla^4 V + ({coef_anti}) {{p^2, nabla^2 V}} + O(1/m^6)")
    # with D1's form factors, exact in eps
    d1 = json.loads((HERE / "d1_form_factors.json").read_text())
    loc = {"epsilon": eps}
    ex = d1["exact_in_eps"]
    vals = {F1p: sp.sympify(ex["F1"]["Q^1"], locals=loc), F1pp: 2 * sp.sympify(ex["F1"]["Q^2"], locals=loc),
            kap: sp.sympify(ex["F2"]["Q^0"], locals=loc), F2p: sp.sympify(ex["F2"]["Q^1"], locals=loc)}
    rad = {"nabla^2 V": sp.factor(sp.simplify((coef_lap - coef_lap.subs(off)).subs(vals))),
           "nabla^4 V": sp.factor(sp.simplify((coef_lap2 - coef_lap2.subs(off)).subs(vals))),
           "{p^2, nabla^2 V}": sp.factor(sp.simplify((coef_anti - coef_anti.subs(off)).subs(vals)))}
    for kk, v in rad.items():
        w(f"  radiative coefficient of {kk} (alpha/pi units, D1's exact form factors): {v}"
          f"  = {sp.series(v, eps, 0, 2).removeO()} + O(eps^2)")
    w("")
    w("Checks: " + ", ".join(f"{k_}: {'pass' if v else 'FAIL'}" for k_, v in chk.items()))
    w(f"All checks pass: {all(chk.values())}")
    out = {"stage": "D2 part 2", "units": "m = 1; V = e A^0; radiative parts in alpha/pi; (4 pi)^eps Gamma(1 + eps) per loop",
           "general": {"nabla^2 V": str(coef_lap), "nabla^4 V": str(coef_lap2), "{p^2, nabla^2 V}": str(coef_anti)},
           "symbols": "F1p = F1'(0), F1pp = F1''(0), F2p = F2'(0), kappa = F2(0)",
           "radiative_exact_in_eps": {k_: str(v) for k_, v in rad.items()},
           "checks": {k_: bool(v) for k_, v in chk.items()}, "all_checks_pass": bool(all(chk.values())),
           "inputs": ["d1_form_factors.json (exact_in_eps)"]}
    (HERE / "d2_static_p4.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (HERE / "d2_static_p4_output.txt").write_text(text + "\n")
    print(text)
    return 0 if all(chk.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
