#!/usr/bin/env python3
"""Task N6c, step 4 (start): the checker's own transcription of the alpha^6 operators, and their frozen-core limits.

Written after this run had read N6's task notes and the claim texts P-065 and P-066 (which describe these operators);
the transcription below is the checker's own reading of the LaTeX source, not a copy of the lead's.

Source: K. Pachucki, "Higher-order effective Hamiltonian for light atomic systems", Phys. Rev. A 71, 012503 (2005),
arXiv:physics/0411168v1, LaTeX source fw.tex (gzip, dated 2004-11-18), downloaded 2026-12-15. Equations as printed:
  label 52:  e A_a^i = sum_{b != a} (alpha/(2 r_ab)) (delta^ij + r_ab^i r_ab^j / r_ab^2) p_b^j/m
                       + (alpha/(2m)) (sigma_b x r_ab)^i / r_ab^3
  label 56:  the coupling (e^2/(2m)) A^2
  label 57:  delta H_6 = sum_a (e^2/(2 m^2)) A_a^2      (printed with m^2; with m = 1 this is (1/2)(e A_a)^2)
  label 68:  int d^3k (4 pi/k^4)(delta^ij - k^i k^j/k^2)(e^{i k.r} - 1) = (1/(8 r)) (r^i r^j - 3 delta^ij r^2)
  label 69:  delta H_A = sum_{a>b} -(alpha/(8 m^2)) { [p_a^i, V] K^ij [V, p_b^j]
                       + [p_a^i, V] [p_b^2/(2m), K^ij] p_b^j + p_a^i [K^ij, p_a^2/(2m)] [V, p_b^j]
                       + p_a^i [p_b^2/(2m), [K^ij, p_a^2/(2m)]] p_b^j },   K^ij = (r_ab^i r_ab^j - 3 delta^ij r_ab^2)/r_ab.
Used here (atomic units, energies in alpha^2 hartree = alpha^4 m): the orbital (spin-independent) part of
delta H_6, (1/8) sum_b p_b^i [(delta + r^ r^)^2]^ij / r^2 p_b^j, and the first term of delta H_A,
-(1/8) grad_a V . K . grad_b V (since [p^i, V] = -i d_i V).
Checks (exact, SymPy): (delta + r^r^)^2 = delta + 3 r^r^; both kernels are divergence-free (so the operator order
does not matter); K^ij r^j / r^3 = -2 r^i / r^2. Frozen-core limits (1s(Z) core electron, the other electron at R
far away): class T with the core electron's current -> Z^2/(4 R^2); the first term of delta H_A -> Z^2/(12 R^2);
together Z^2/(3 R^2), the alpha^6 term of the checker's per-excitation function (n6c_kernel.py: (pi/2)/x^2 with
S(1) = 2 Z^2/3), and 3/4 : 1/4 is the class split of the u^4 coefficient in n6c_ct.py.
Output: n6c_operators_output.txt, n6c_operators.json. Exploratory (D-010).
"""

import json
import pathlib

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT = []


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


X = sp.symbols("x1:4", real=True)
r = sp.sqrt(sum(v**2 for v in X))
d = sp.eye(3)
rh = [v / r for v in X]
KT1 = sp.Matrix(3, 3, lambda i, j: (d[i, j] + rh[i] * rh[j]))
sq = sp.simplify(KT1 * KT1 - sp.Matrix(3, 3, lambda i, j: d[i, j] + 3 * rh[i] * rh[j]))
assert sq == sp.zeros(3, 3)
say("(delta + r^r^)^2 = delta + 3 r^r^: exact")
A_ker = sp.Matrix(3, 3, lambda i, j: (d[i, j] + rh[i] * rh[j]) / r)       # label 52 (orbital)
divA = [sp.simplify(sum(sp.diff(A_ker[i, j], X[j]) for j in range(3))) for i in range(3)]
assert divA == [0, 0, 0]
K = sp.Matrix(3, 3, lambda i, j: (X[i] * X[j] - 3 * d[i, j] * r**2) / r)  # label 69
divK = [sp.simplify(sum(sp.diff(K[i, j], X[j]) for j in range(3))) for i in range(3)]
assert divK == [0, 0, 0]
Kr = [sp.simplify(sum(K[i, j] * X[j] for j in range(3)) / r**3 + 2 * X[i] / r**2) for i in range(3)]
assert Kr == [0, 0, 0]
say("label-52 kernel (delta + r^r^)/r and label-69 kernel K are divergence-free; K.r/r^3 = -2 r/r^2: exact")

# frozen-core limits: core electron 1 in 1s(Z) at r1 = rho n, other electron at R z-hat, R >> rho
Z, R, rho = sp.symbols("Z R rho", positive=True)
c = sp.symbols("c", real=True)                     # cos(theta) between r1 and R


def core_average(expr, order):
    """<expr> over a 1s(Z) core, by expansion in rho/R (angles first, then the radial moments <rho^k>)."""
    ser = sp.series(expr, rho, 0, order).removeO()
    ang = sp.integrate(sp.expand(ser), (c, -1, 1)) / 2
    ang = sp.expand(ang)
    tot = 0
    for term in sp.Add.make_args(ang):
        # radial moment <rho^k> = (k+2)!/(2^(k+1) Z^k) for 1s(Z), valid for k > -3
        kk = sp.powsimp(term).as_powers_dict().get(rho, 0)
        assert kk > -3, term
        mom = sp.factorial(kk + 2) / (2 ** (kk + 1) * Z**kk)
        tot += sp.simplify(term / rho**kk) * mom
    return sp.simplify(tot)


# class T, core current: (1/8) <1s| p^i KT^ij(r1 - R) p^j |1s> with KT = (delta + 3 r^r^)/r^2.
# psi real, p^i psi = -i d_i psi and d_i psi = -Z r1^i/rho psi, so the integrand is (Z^2/8) psi^2 r1^ . KT . r1^
# r12 = r1 - R: |r12|^2 = rho^2 - 2 R rho c + R^2; (r1^ . r12) = rho - R c
r12sq = rho**2 - 2 * R * rho * c + R**2
classT = Z**2 / 8 * (1 + 3 * (rho - R * c) ** 2 / r12sq) / r12sq
lT = core_average(classT, 3)
say(f"class T (core current), frozen 1s core: {sp.simplify(sp.series(lT, R, sp.oo, 5).removeO())} + O(R^-5)")
lead_T = sp.limit(lT * R**2, R, sp.oo)
assert sp.simplify(lead_T - Z**2 / 4) == 0
# first term of delta H_A, the piece (nuclear force on the core electron) x (pair force on the other):
# -(1/8)(grad_2 V . K . grad_1 V) with grad_1 V ⊃ Z r1/rho^3 and grad_2 V ⊃ + r12/r12^3 (r12 = r1 - r2):
# -(1/8)(r12/r12^3).K.(Z r1/rho^3) = (Z/4)(r12 . r1)/(r12^2 rho^3), using K.r12/r12^3 = -2 r12/r12^2
T3 = Z / 4 * (rho**2 - R * rho * c) / (r12sq * rho**3)
l3 = core_average(T3, 4)
say(f"first term of delta H_A, nuclear x pair piece, frozen 1s core: {sp.simplify(l3)} (leading orders)")
lead_A = sp.limit(l3 * R**2, R, sp.oo)
assert sp.simplify(lead_A - Z**2 / 12) == 0
# the other three pieces of the first term vanish faster: nuclear x nuclear (core average of a divergence-free
# kernel against grad(1/rho)), pair x pair = -1/(4 r12^3), nuclear(outer) x pair: -(Z/4)(R . r12)/(R^3 r12^2) ~ 1/R^3
TT = Z / 4 * (R**2 - R * rho * c) / (R**3 * r12sq)       # -(1/8)(Z r2/r2^3) . K . (-r12/r12^3) = -(Z/4)(r2 . r12)/(R^3 r12^2)
lTT = core_average(TT, 3)
say(f"nuclear force on the outer electron x pair force: {sp.simplify(sp.series(lTT, R, sp.oo, 4).removeO())}")
assert sp.limit(lTT * R**2, R, sp.oo) == 0
# nuclear x nuclear: -(1/8)(Z r2/R^3) . K(r12) . (Z r1/rho^3), with z.K.r1 = (r_z (r12 . r1) - 3 r1_z r12^2)/|r12|
NN = -Z**2 / (8 * R**2 * rho**3) * ((rho * c - R) * (rho**2 - R * rho * c) - 3 * rho * c * r12sq) / sp.sqrt(r12sq)
lNN = core_average(NN, 4)
say(f"nuclear x nuclear: {sp.simplify(sp.series(lNN, R, sp.oo, 5).removeO())} (leading orders)")
assert sp.limit(lNN * R**2, R, sp.oo) == 0
lPP = -sp.Rational(1, 4) / R**3
say(f"pair x pair: -1/(4 r12^3) -> {lPP} at leading order; so the whole first term -> Z^2/(12 R^2) + O(R^-3)"
    " for a frozen (unrelaxed) 1s core")
say(f"limits: class T -> {lead_T}/R^2, delta H_A first term -> {lead_A}/R^2; sum {sp.simplify(lead_T + lead_A)}/R^2"
    " = Z^2/(3 R^2), the alpha^6 term of n6c_kernel.py; split 3/4 : 1/4 as the u^4 class split of n6c_ct.py")
assert sp.simplify(lead_T + lead_A - Z**2 / 3) == 0
res = {"source": "arXiv:physics/0411168v1 fw.tex, labels 52, 56, 57, 68, 69",
       "classT_frozen_limit": str(lead_T), "dHA_first_term_frozen_limit": str(lead_A),
       "classT_expansion": str(sp.simplify(lT)), "dHA_nuc_pair_expansion": str(sp.simplify(l3))}
(HERE / "n6c_operators.json").write_text(json.dumps(res, indent=1))
(HERE / "n6c_operators_output.txt").write_text("\n".join(OUT) + "\n")
say("wrote n6c_operators.json and n6c_operators_output.txt")
