#!/usr/bin/env python3
"""W5 stage D2, part 1: the spin-independent alpha^5 self-energy operator H'^(5)_SE in d dimensions from our own pieces,
and its d -> 3 limit. Pushed before any comparison with a printed expression.

    python helium/w5/d2_h5_se.py      # writes d2_h5_se.json and d2_h5_se_output.txt (a few seconds)

H'^(5)_SE (spin-independent part) = E_L0^Lambda + the spin-independent part of E_H0 (PYP21r's split, plan section 2):
- E_L0^Lambda = (alpha/pi) I_eps sum_a nabla_a^2 V: the k > Lambda tail of the dipole self-energy in d = 3 - 2 eps;
  I_eps in closed form is stage D3 part 1's (d3_second_order.json, I_eps_closed), with (4 pi)^eps Gamma(1 + eps)
  pulled out.
- E_H0: the one-loop vertex at photon momenta of order m, in a static potential V = e A^0 (the Coulomb exchange with
  the nucleus or the other electron). Its spin-independent part is derived here from the Dirac spinors: the matrix
  element <p'|H|p> = V(q) ubar(p') Gamma^0(q) u(p), Gamma^0 = gamma^0 F1(q^2) + (i/(2m)) F2(q^2) sigma^{0 nu} q_nu
  (q = p' - p; the convention of D1), normalized spinors u^dagger u = 1, in the Breit frame p = -q/2, p' = q/2,
  averaged over the electron's spin (the spin-independent part), expanded to O(q^2/m^2) with q^0 = 0, so
  q^2 = -|q|^2. A term -c |q|^2 V(q) is c nabla^2 V in coordinate space. The tree-level part is the Darwin term
  (1/8) nabla^2 V of H^(4); the radiative part is [F1'(0) + F2(0)/4] nabla^2 V. The Pauli algebra used is only
  Tr(sigma^j sigma^k)/Tr(1) = delta^jk, true in any d, so the spin-independent coefficient is the same in d dimensions
  (checked here with explicit matrices in d = 3 and the q-direction varied).
- F1'(0) and F2(0) exact in eps: stage D1 (d1_form_factors.json, exact_in_eps).
So H'^(5)_SE(spin-independent) = (alpha/pi) [I_eps + (F1'(0) + F2(0)/4)/(alpha/pi)] sum_a nabla_a^2 V, exact in eps.
Then the d -> 3 limit at Lambda = alpha^2 lambda, with nabla^2 V = 4 pi Z delta^3(r) per electron (the electron-electron
part of nabla_a^2 V vanishes on triplet states, not used here).

Checks without a printed H^(5) expression:
  1. the tree-level coefficient of nabla^2 V is 1/8, the Darwin term of the Breit-Pauli Hamiltonian;
  2. the reduction gives the same coefficient for three directions of q;
  3. the 1/eps pole of the sum vanishes (the IR pole of F1'(0) cancels the UV pole of I_eps);
  4. the d -> 3 limit equals c0 of stage D3 part 1, which was fixed there by matching the hydrogen-like nS
     alpha (Z alpha)^4 self-energy of CODATA 2022 (A41 = 4/3, A40 = -(4/3) ln k0 + 10/9). So that hydrogen result
     now follows from our own pieces instead of fixing c0.
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
eps = sp.Symbol("epsilon")


def pauli():
    return [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]


def dirac():
    s = pauli()
    I2, Z2 = sp.eye(2), sp.zeros(2)
    g0 = sp.Matrix(sp.BlockMatrix([[I2, Z2], [Z2, -I2]]))
    gs = [sp.Matrix(sp.BlockMatrix([[Z2, si], [-si, Z2]])) for si in s]
    return g0, gs


def spin_independent_vertex(direction):
    """(1/2) Tr over the spin of ubar(p') Gamma^0 u(p) with symbols F1, F2 for F1(q^2), F2(q^2); Breit frame."""
    m = sp.Integer(1)
    qq = sp.Symbol("qq", positive=True)  # |q|
    n = sp.Matrix(direction) / sp.sqrt(sum(c**2 for c in direction))
    qv = qq * n
    p, pp = -qv / 2, qv / 2
    s = pauli()
    g0, gs = dirac()
    E = sp.sqrt(m**2 + qq**2 / 4)
    N = sp.sqrt((E + m) / (2 * E))

    def spinor_block(pvec):
        sp_dot = sum((pvec[i] * s[i] for i in range(3)), sp.zeros(2))
        return N * sp.Matrix(sp.BlockMatrix([[sp.eye(2)], [sp_dot / (E + m)]]))  # 4 x 2

    B, Bp = spinor_block(p), spinor_block(pp)
    F1, F2 = sp.symbols("F1 F2")
    # sigma^{0j} = (i/2)[gamma^0, gamma^j]; q_nu = (0, -q^j): sigma^{0 nu} q_nu = -sigma^{0j} q^j
    sig0 = [sp.I / 2 * (g0 * gs[j] - gs[j] * g0) for j in range(3)]
    sq = -sum((sig0[j] * qv[j] for j in range(3)), sp.zeros(4))
    Gamma0 = g0 * F1 + sp.I / (2 * m) * F2 * sq
    Mx = Bp.H * g0 * Gamma0 * B  # ubar' Gamma^0 u, a 2 x 2 matrix in the Pauli spinors
    Mx = Mx.applyfunc(lambda e_: e_.subs(sp.conjugate(qq), qq))
    si = sp.simplify(Mx.trace() / 2)
    ser = sp.expand(sp.series(si, qq, 0, 4).removeO())
    return ser, qq, F1, F2


def main():
    lines = []
    w = lines.append
    w("W5 stage D2, part 1: the spin-independent H'^(5)_SE in d dimensions from our own pieces (d2_h5_se.py)")
    chk = {}
    # the static vertex reduction
    coefs = []
    for direction in ((0, 0, 1), (1, 0, 0), (1, 2, 2)):
        ser, qq, F1, F2 = spin_independent_vertex(direction)
        # with F1 -> 1 + F1p q^2 = 1 - F1p |q|^2 and F2 -> kappa (to this order): coefficient of -|q|^2
        F1p, kap = sp.symbols("F1p kappa")
        full = sp.expand(ser.subs({F1: 1 - F1p * qq**2, F2: kap}))
        full = sp.expand(sp.series(full, qq, 0, 3).removeO())
        c = sp.simplify(-full.coeff(qq, 2))  # -c |q|^2 V(q) -> c nabla^2 V
        coefs.append(c)
        w(f"  q along {direction}: spin-averaged ubar' Gamma^0 u = {sp.simplify(full.coeff(qq, 0))} + |q|^2 x ({-c}) + O(|q|^4)")
    chk["2_same_for_three_directions"] = all(sp.simplify(c - coefs[0]) == 0 for c in coefs)
    c_nabla2V = sp.expand(coefs[0])
    tree = c_nabla2V.subs({sp.Symbol("F1p"): 0, sp.Symbol("kappa"): 0})
    chk["1_tree_is_Darwin_1/8"] = tree == sp.Rational(1, 8)
    radiative = sp.expand(c_nabla2V - tree)
    w(f"Coefficient of nabla^2 V from the vertex: {c_nabla2V}; tree (Darwin) {tree}; radiative {radiative}")
    # D1's form factors, exact in eps
    d1 = json.loads((HERE / "d1_form_factors.json").read_text())
    loc = {"epsilon": eps}
    F1p_exact = sp.sympify(d1["exact_in_eps"]["F1"]["Q^1"], locals=loc)
    F20_exact = sp.sympify(d1["exact_in_eps"]["F2"]["Q^0"], locals=loc)
    EH0B = sp.simplify(radiative.subs({sp.Symbol("F1p"): F1p_exact, sp.Symbol("kappa"): F20_exact}))
    w(f"E_H0's spin-independent coefficient (alpha/pi units) with D1's exact F1'(0), F2(0): {sp.factor(EH0B)}")
    # I_eps from D3 part 1
    d3 = json.loads((HERE / "d3_second_order.json").read_text())["D_coefficients"]
    d, Lam = sp.symbols("d Lambda", positive=True)
    I_closed = sp.sympify(d3["I_eps_closed"], locals={"d": d, "Lambda": Lam, "pi": sp.pi, "gamma": sp.gamma})
    I_eps = I_closed.subs(d, 3 - 2 * eps) / ((4 * sp.pi) ** eps * sp.gamma(1 + eps))
    total = I_eps + EH0B
    ser = sp.series(total, eps, 0, 1).removeO()
    ser = sp.expand(sp.expand_log(sp.simplify(ser), force=True))
    pole = sp.simplify(ser.coeff(eps, -1))
    chk["3_no_pole"] = pole == 0
    finite = sp.simplify(ser - pole / eps)
    al, lam = sp.symbols("alpha lambda", positive=True)
    finite_al = sp.expand(sp.expand_log(finite.subs(Lam, al**2 * lam), force=True))
    c0_d3 = sp.Rational(5, 18) + sp.log(al**-2) / 3 - sp.log(2 * lam) / 3
    chk["4_equals_D3_c0_matched_to_CODATA"] = sp.simplify(sp.expand_log(finite_al - c0_d3, force=True)) == 0
    w(f"H'^(5)_SE (spin-independent) = (alpha/pi) [I_eps + ({sp.factor(EH0B)})] sum_a nabla_a^2 V, exact in eps")
    w(f"  d -> 3 at Lambda = alpha^2 lambda: pole {pole}, finite part {sp.simplify(finite_al)}")
    w("")
    w("Checks: " + ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in chk.items()))
    w(f"All checks pass: {all(chk.values())}")
    out = {"stage": "D2 part 1",
           "units": "alpha/pi times nabla^2 V per electron; m = 1; (4 pi)^eps Gamma(1 + eps) pulled out per loop",
           "vertex_coefficient_of_nabla2V": str(c_nabla2V), "tree_Darwin": str(tree), "radiative": str(radiative),
           "E_H0_spin_independent_exact": str(sp.factor(EH0B)),
           "H5_SE_spin_independent_exact": "I_eps + (" + str(sp.factor(EH0B)) + ")",
           "d3_limit_at_Lambda_alpha2_lambda": str(sp.simplify(finite_al)),
           "checks": {k: bool(v) for k, v in chk.items()}, "all_checks_pass": bool(all(chk.values())),
           "inputs": ["d1_form_factors.json (exact_in_eps)", "d3_second_order.json (I_eps_closed, c0 for check 4)"]}
    (HERE / "d2_h5_se.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (HERE / "d2_h5_se_output.txt").write_text(text + "\n")
    print(text)
    return 0 if all(chk.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
