#!/usr/bin/env python3
"""Task R3 (W2), run 18: E_ii and E_iii, the second and third of the seven parts of the
alpha^6 m^2/M correction of helium 2^3S (PYP16 = arXiv:1610.04060v1, herecoil.tex, eq. labels
`Eii` and `Eiii`), from our own numbers.

    python helium/w2/recoil_e6_ii_iii.py --write-terms                    # derive and store the terms
    python helium/w2/recoil_e6_ii_iii.py --omega-s 8 --omega-p 4 6 --points k0 k1 k-1   # points -> recoil_e6_ii_iii_rows/
    python helium/w2/recoil_e6_ii_iii.py --assemble                       # the values by the rule

What the two parts are. PYP16 prints, for X = B and C (G = (E - H)^-1, P = p1 + p2),
    E = <H_X G (P^2/2 - delta_M E) G H_X> + 2 <H_X G H_X G' P^2/2> + 2 <H_X G delta_M H_X>.
H_B and H_C are the spin-orbit parts of the Breit Hamiltonian (P06's Q_B.s and Q_C.(sigma1 -
sigma2)/2, spin_second_order.py), and their recoil terms are (PYP16 eq. labels `49`, `50`)
    delta_M H_B = (Z/2) (r1/r1^3 + r2/r2^3) x P . (sigma1 + sigma2)/2,
    delta_M H_C = (Z/2) (r1/r1^3 - r2/r2^3) x P . (sigma1 - sigma2)/2.
The first two terms together are the first-order change of run 6's second-order sum
E_X = <H_X G H_X> (P06's rows E_B and E_C, with the spin weights 2/3 and 1/3 for 2^3S_1) when the
Hamiltonian becomes H + x P^2/2 and the operator H_X stays as it is; the third is a second-order
sum with two different operators and the same spin weight. Units: alpha^6 m^2/M. He+(1s) has no
such terms, so nothing is subtracted.

The method, as in run 17 (recoil_e6_iv.py). P^2/2 = T + p1.p2, T = (p1^2 + p2^2)/2.
- Stretching part, exact: H + t T is the same atom with every length multiplied by 1 + t, and
  H_X holds three inverse lengths, so E_X(t) = E_X (1 + t)^-5:            S = -5 E_X,
  with E_X the stored value of run 6's rule (spin_second_order_23S.json).
- Mass-polarization part:                                    M = dE_X/dkappa at kappa = 0
  under H + kappa p1.p2, by differences in fixed bases: the 2^3S state of H + kappa p1.p2 (run
  13's exact matrix), and run 6's transformed sum with that state, its energy, and the resolvent
  of H + kappa p1.p2 on the P^e basis of pe_states.py (3P^e for B, 1P^e for C).
- Cross part:                 X = 2 w <Q_X^j G dQ_X^j>,  dQ_X = (Z/2)(r1/r1^3 +- r2/r2^3) x P,
  at kappa = 0, as a transformed sum with two different right-hand sides (below).
- E_ii = S_B + M_B + X_B,   E_iii = S_C + M_C + X_C.

New in this run.
(1) The exact matrix of p1.p2 on the P^e basis (`mixed_kernel`, `build_components_pe_mp`): the
    gradient form  sum_j int grad1(n^j phi_f) . grad2(n^j phi_g), with the vector n = r1 x r2 and
    the chain rule of pe_states.kernels, reduced to the same exact integrals. The code uses the
    mean of the form (grad1, grad2) and the form (grad2, grad1); each alone must give the same
    matrix exactly (a test).
(2) The kinetic energy and p1.p2 acting on a function n s(r1, r2, r12) (`generic_reduced`): from
    Cartesian second derivatives with the chain rule of spin_second_order._d, for an unspecified
    s. The result is parallel to n (a test), and with the potential it reproduces run 6's stored
    g0 (a test).
(3) The transformed sum for H(t, kappa) = H + t T + kappa p1.p2. Run 6's identity holds for any U:
        <f|G|f> = <f - g|G|f - g> - 2 <f|U> + <g|U>,    g = (H(t, kappa) - E) U.
    Run 6's U has two parts. The nuclear part cancels a 1/r1^2 (direction-dependent) term at a
    nucleus, where the kinetic operator is -(1 + t) lap_1/2: it is divided by 1 + t. The
    electron-electron part (E_B only) cancels one where the electrons meet, where the kinetic
    operator of the relative motion is -(1 + t - kappa) lap_r: it is divided by 1 + t - kappa.
        U(t, kappa) = U_nuc[psi]/(1 + t) + U_ee[psi]/(1 + t - kappa),
        g = sum_parts c_part [(K + V) u + t K u + kappa (p1.p2) u] - E U.
    A test decides the two factors (the cancellation at a nucleus and where the electrons meet).
(4) The cross sum. On an S function, P psi = -i (psi_1 r1/|r1| + psi_2 r2/|r2|) (the derivatives
    in r12 cancel), so dQ_X psi = i n F_d with
        F_d = -(Z/2) [psi_2/(r1^3 r2) - sign2 psi_1/(r1 r2^3)]       (derived by SymPy, `delta_F`),
    which is as singular at the nuclei as n F itself (1/r1^2 times a function of the direction),
    and regular where the electrons meet. Its regularizing function:
        u_d = -(Z/2) [psi_2 r2/(r1 (r1^2 + r2^2)) - sign2 psi_1 r1/(r2 (r1^2 + r2^2))],
    which tends to (the coefficient of 1/r1^3 in F_d)/r1 at nucleus 1 and leaves n u_d regular at
    nucleus 2 (a first form without the factors r2^2/(r1^2 + r2^2) would put a new
    direction-dependent constant there). With g_d = (H - E)(n u_d) and f_d = n F_d:
        <f|G|f_d> = <f - g|G|f_d - g_d> - <U|f_d> - <f|U_d> + <g|U_d>.
    Reported beside it: the plain sum <f|G|f_d>, and the two half-transformed forms
    <f - g|G|f_d> - <U|f_d> and <f|G|f_d - g_d> - <f|U_d>, which are the same number in a complete
    basis; and <g|U_d> against <U|g_d> (equal for exact integrals).

Checks with a known answer.
- p1.p2 has no matrix element between two P^e functions without r12: n f(r1) g(r2) is a p.p
  product, and a momentum connects l to l +- 1 only. The exact kernel must give zero for every
  such pair (a test).
- The exact matrix against the quadrature of Phi_m . (p1.p2 Phi_n) with the operator of (2) (a
  test): two derivations that share only the vector n.
- <Phi_n|g> against <(H(t, kappa) - E) Phi_n|U> by quadrature (a test): the operators act on the
  singular U on one side and on the regular basis function on the other.
- In every production row with t points: the same code at H + t T, t = +-1/1000. For an exact
  calculation dev(t) = E_X(t)/E_X(0) (1 + t)^5 - 1 is zero; |dev(t) - dev(-t)|/(2t) is the error,
  relative to E_X, of a derivative taken by differences in these fixed bases.
- At kappa = 0 the code must return run 6's stored row (same bases, same quadrature).
- Hellmann-Feynman: the five-point dE/dkappa of the state against the exact <p1.p2>.
There is no known answer for the cross part; its checks are the four forms above and the tests
of F_d (a direct Cartesian calculation of dQ_X on a function).

RULE, fixed before any production point (run 18; PREREGISTRATION.md section 2). Seen by the agent
before this was written: PYP16's Table 3 (E_ii = 0.044 46 and E_iii = 0.025 11 for 2^3S), run 6's
E_B and E_C, so that S_B = +0.093 610 4 and S_C = +0.005 538 8 were known and with them what
M + X has to be for agreement (-0.049 15 and +0.019 57); run 6's noise diagnostic (the sum at
Omega_P = 10 amplifies noise of its right-hand side two thousand times more than at Omega_P = 8,
which is why the points stop at Omega_P = 8). And one trial row, stored nowhere: Omega_S = 6 (118
functions) with Omega_P = 2 and 4, order 6, kappa = 0, +-h, t = +-1/1000. At Omega_P = 4 it gave
    B: M = -0.002 852 36, X = -0.046 304 06 (half forms -0.046 266 7, -0.046 292 9; plain -0.043 437),
       so S + M + X = 0.044 454 0 (my arithmetic) against the printed 0.044 46;
    C: M = +0.005 795 79, X = -0.013 776 74 (half forms -0.013 730 7, -0.013 770 1; plain -0.012 443),
       so S + M + X = -0.002 442 2 against the printed +0.025 11.
SO I KNEW, BEFORE FIXING THE RULE, THAT E_ii LANDS ON THE PRINTED VALUE AND THAT E_iii DOES NOT:
with the operators as printed our E_iii has the other sign and a tenth of the size. I also saw
that S + M - X = 0.025 111 3 for C, which is the printed value to its last digit: the whole
difference is the sign of the cross part of H_C. Whether the error is ours or the paper's is NOT
KNOWN. After seeing this, and before this rule was pushed, I did three things, none of which
changed a formula of the code: (1) derived the sign of the recoil terms again from the paper's
general Hamiltonian (its eq. label `07`: -Z/(2 m M) (r_a/r_a^3 x P_I) . sigma_a with the nuclear
momentum P_I = -P), which gives the signs printed in its eqs. `49` and `50` for both operators;
(2) added a test that takes Q_X psi and dQ_X psi of the 2^3S function from the printed operators
with Cartesian gradients by central differences and compares them with i n F psi and i n F_d psi
of this code, sign included (it passes for B and for C); (3) made the difference of <g|U_d> and
<U|g_d>, which the trial row showed to be a quadrature error of 1e-6 (relative, order 6), a term
of u(X) with a guard at 1e-6, where my first draft had a guard at 1e-9 and no term. The rule
is the same for both parts. Scaling errors of the trial row: 9.9e-4 (B), 7.5e-3 (C).
- Quadrature: ea_prime.log_rule, order 8, as run 6's rows. h = 1/100; t = 1/1000.
- Points (PRODUCTION below): for each S basis the P^e bases are nested and share one quadrature.
- S_X = -5 E_X with E_X and u(E_X) of spin_second_order_23S.json (run 6's rule); u(S) = 5 u(E_X).
- M_X(Omega_S, Omega_P): the three-point derivative of the transformed sum. Value: the row with
  the largest Omega_S of PRODUCTION and its largest Omega_P.
  u(M) = twice |M - M(next smaller Omega_P, same Omega_S)|
       + twice the step in Omega_S, |M(Omega_S, P) - M(next smaller Omega_S, P)|, at the largest
         Omega_P that both S bases have
       + |five-point - three-point| of the largest S basis that has both, at its largest Omega_P
       + (the scaling check's error, relative, of the largest row that has t = +-1/1000) * |M|
       + the noise term: (the largest change, in three draws, of the second-order part at
         kappa = 0 in the value's bases when every component of its right-hand side is multiplied
         by 1 + 1e-12 x standard normal) / h  (run 6's diagnostic, turned into a derivative: two
         independent errors of that size at +-h).
- X_X: the transformed cross sum at kappa = 0, same row.
  u(X) = twice the step in Omega_P + twice the step in Omega_S (as for M)
       + |transformed - the mean of the two half-transformed forms| at the value row
       + |<g|U_d> - <U|g_d>| with the weight 2 w (equal for exact integrals: a quadrature error)
       + the noise term (the largest change of the second-order part of the cross sum in three
         draws of the same noise on both right-hand sides).
- E = S + M + X; u = u(S) + u(M) + u(X).
- No value for X = B or C if: a point of PRODUCTION is missing; or the transformed sum at
  kappa = 0 differs from run 6's stored row of the same bases (log rule, order 8) by more than
  2e-11 (run 6's rows are stored to twelve decimals and the terms are summed in another order
  here); or |Hellmann-Feynman| > 1e-9 where five points exist; or at any kappa the plain sum does
  not lie above the transformed one; or |<g|U_d> - <U|g_d>| > 1e-6 |<g|U_d>|.
- Reported and not in u: the scaling check in full (error * |5 E_X|); the plain sum's
  derivative; the plain cross sum.
- Compared, after our numbers are pushed: E_ii and E_iii against PYP16 Table 3 (target records),
  as rows "E_ii of E^(6,1)" and "E_iii of E^(6,1)" of compare_w2.py.
All values are estimates (double-precision quadrature; convergence with the bases).
"""

import argparse
import json
import math
import pathlib
import sys
import time
from fractions import Fraction
from functools import lru_cache

import flint
import mpmath as mp
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
import de_states as de  # noqa: E402
import ed_second_order as ed  # noqa: E402
import pe_states as pe  # noqa: E402
import recoil_e5 as re5  # noqa: E402
import spin_second_order as sso  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pstate import _SYM, _exactify, _monomial_terms, _r1, _r2, _r12  # noqa: E402

mp.mp.dps = 30

Z = sp.Integer(2)
NAMES = ("B", "C")
PART = {"B": "E_ii", "C": "E_iii"}
H_STEP = Fraction(1, 100)
T_STEP = Fraction(1, 1000)
ORDER = 8
RULE = "log"
NOISE_EPS = 1e-12
NOISE_SEED = 20261216
TERMS_FILE = HERE / "recoil_e6_ii_iii_terms.json"
ROW_DIR = HERE / "recoil_e6_ii_iii_rows"
OUT_JSON, OUT_TXT = HERE / "e6_recoil_ii_iii_23S.json", HERE / "e6_recoil_ii_iii_23S.txt"
SSO_STORE = HERE / "spin_second_order_23S.json"
SLOPES = {"k": Fraction(7442, 10**6), "t": Fraction(2175, 1000)}     # <p1.p2>, <T> of 2^3S: for the solver's shift only
# The production points of the rule: {Omega_S: (the nested P^e bases, the points)}; k2 = kappa = +2h, t-1 = t = -1/1000
PRODUCTION = {10: ((4, 6, 8), ("k0", "k1", "k-1", "k2", "k-2", "t1", "t-1")),
              12: ((4, 6, 8), ("k0", "k1", "k-1"))}
_A, _B, _C, _AL, _BE, _Q = ed._A, ed._B, ed._C, ed._AL, ed._BE, ed._Q


# ------------------------------------------------------------------------------------------------
# (1) the exact matrix of p1.p2 on the P^e basis

@lru_cache(maxsize=None)
def mixed_kernel(form="sym"):
    """((coefficient, p, q, s), ...): sum_j grad(n^j phi_f) . grad(n^j phi_g)/(phi_f phi_g) with the
    two gradients taken for different electrons. form '12': grad1 on f and grad2 on g; '21': the
    other way; 'sym': their mean."""
    a, b, c, al, be, ap, bp, cp, alp, bep = _SYM
    _, _, n = pe._vectors()
    f1, f2 = pe._log_gradients(a, b, c, al, be)
    g1, g2 = pe._log_gradients(ap, bp, cp, alp, bep)
    m12 = m21 = sp.Integer(0)
    for j in range(3):
        for k in range(3):
            jac1, jac2 = sp.diff(n[j], pe._X1[k]), sp.diff(n[j], pe._X2[k])
            m12 += (jac1 + n[j] * f1[k]) * (jac2 + n[j] * g2[k])
            m21 += (jac2 + n[j] * f2[k]) * (jac1 + n[j] * g1[k])
    expr = {"12": m12, "21": m21, "sym": (m12 + m21) / 2}[form]
    return tuple(_monomial_terms(pe._in_frame(expr)))


class MixedElements:
    """sum_j <n^j phi_f| p1.p2 |n^j phi_g> / pi^2, exactly; the integral tables are those of a
    pe_states._PeElements."""

    def __init__(self, elements, form="sym"):
        self.elements = elements
        self.terms = [(_exactify(coeff), p, q, s) for coeff, p, q, s in mixed_kernel(form)]

    def pair(self, f, g):
        I = self.elements.table(f.alpha + g.alpha, f.beta + g.beta).value
        A, B, C = f.a + g.a, f.b + g.b, f.c + g.c
        values = (f.a, f.b, f.c, f.alpha, f.beta, g.a, g.b, g.c, g.alpha, g.beta)
        total = flint.fmpq(0)
        for evaluate, p, q, s in self.terms:
            coeff = evaluate(values)
            if coeff != 0:
                total += coeff * I(A + p, B + q, C + s)
        return total


def build_components_pe_mp(basis, sigma, form="sym"):
    """Exact (S, T, V, W, M) as fmpq_mat: the first four are those of pe_states.build_components_pe,
    M is the matrix of p1.p2 in the same normalization."""
    elements = pe._PeElements(max(f.a + f.b + f.c for f in basis))
    mixed = MixedElements(elements, form)
    n = len(basis)
    mats = tuple(flint.fmpq_mat(n, n) for _ in range(5))
    for i, f in enumerate(basis):
        for j in range(i, n):
            g = basis[j]
            gs = g.swapped()
            d = elements.pair(f, g) + (mixed.pair(f, g),)
            e = elements.pair(f, gs) + (mixed.pair(f, gs),)
            for mat, x, y in zip(mats, d, e):
                mat[i, j] = mat[j, i] = x + sigma * y
    return mats


# ------------------------------------------------------------------------------------------------
# (2) the kinetic energy and p1.p2 acting on n s

def _operator_on_component(comp, which):
    if which == "kinetic":
        return -sum(sso._d(sso._d(comp, e, k), e, k) for e in (1, 2) for k in range(3)) / 2
    if which == "mixed":
        return -sum(sso._d(sso._d(comp, 1, k), 2, k) for k in range(3))
    raise ValueError(which)


@lru_cache(maxsize=None)
def generic_reduced(which):
    """{(n1, n2, n12): coefficient}: (operator)(n s) = n sum coefficient d^n1/dr1^n1 d^n2/dr2^n2
    d^n12/dr12^n12 s for an unspecified s(r1, r2, r12). which = 'kinetic': -(lap1 + lap2)/2;
    'mixed': p1.p2 = -grad1.grad2. The scalar is [n . operator(n s)]/(n . n), as in
    spin_second_order.reduced_hamiltonian (that the result is parallel to n is a test)."""
    s = sp.Function("s")(_r1, _r2, _r12)
    _, _, n = pe._vectors()
    total = sp.Integer(0)
    for j in range(3):
        total += n[j] * sp.expand(_operator_on_component(n[j] * s, which))
    total = sp.expand(total)
    atoms = sorted(total.atoms(sp.Derivative), key=str) + [s]
    symbols = {}
    for atom in atoms:
        counts = {v: 0 for v in (_r1, _r2, _r12)}
        if isinstance(atom, sp.Derivative):
            for v, k in atom.variable_count:
                counts[v] += k
        symbols[atom] = (sp.Dummy(), (counts[_r1], counts[_r2], counts[_r12]))
    total = total.xreplace({atom: sym for atom, (sym, _) in symbols.items()})
    nn = pe._in_frame(n.dot(n))
    out = {}
    for atom, (sym, counts) in symbols.items():
        coeff = sp.cancel(sp.together(pe._in_frame(sp.expand(total).coeff(sym)) / nn))
        if coeff != 0:
            out[counts] = out.get(counts, 0) + coeff
    return out


def apply_reduced(u, which):
    """[(operator)(n u phi)]/(n phi) for u in r1, r2, r12, q = 1/(r1^2 + r2^2) and the primitive's
    a, b, c, al, be (phi = r1^a r2^b r12^c exp(-al r1 - be r2))."""
    total = sp.Integer(0)
    for counts, coeff in generic_reduced(which).items():
        total += coeff * ed._derivative(u, counts)
    return sp.expand(total)


POTENTIAL = -Z / _r1 - Z / _r2 + 1 / _r12


# ------------------------------------------------------------------------------------------------
# (3), (4) the terms per primitive

def u_parts(name):
    """Run 6's u per primitive, split: {'nuc': ..., 'ee': ... (E_B only)}, in r1, r2, r12 and q."""
    spec = sso.OPERATORS[name]
    parts = {"nuc": sso._scalar_along_n(sso._vector_on_primitive(spec, 1, 1, 0))}
    if spec["ee_transform"]:
        d1, d2 = _A / _r1 - _AL, _B / _r2 - _BE
        parts["ee"] = -spec["ee"] * (_r1 * d1 - spec["sign2"] * _r2 * d2) * _Q / _r12
    return parts


def delta_vector(name, power=3):
    """The real vector V with dQ_X phi = -i V phi for dQ_X = (Z/2)(r1/r1^power + sign2 r2/r2^power) x P,
    P = p1 + p2 (PYP16 eq. labels `49`, `50`), on a primitive phi."""
    spec = sso.OPERATORS[name]
    v1, v2, _ = pe._vectors()
    g1, g2 = pe._log_gradients(_A, _B, _C, _AL, _BE)
    total = g1 + g2
    return (Z / 2) * (v1.cross(total) / _r1**power + spec["sign2"] * v2.cross(total) / _r2**power)


def delta_F(name):
    """F_d/phi with dQ_X phi = i n F_d."""
    return sso._scalar_along_n(delta_vector(name))


def delta_u(name):
    """u_d/phi: see (4) of the module docstring."""
    spec = sso.OPERATORS[name]
    d1, d2 = _A / _r1 - _AL, _B / _r2 - _BE
    return -(Z / 2) * (d2 * _r2 * _Q / _r1 - spec["sign2"] * d1 * _r1 * _Q / _r2)


def _terms(expr):
    return tuple(ed._pad(t) for t in de.laurent_terms(expr, extra=(_Q,)))


def derive_terms(name):
    """{key: ((coefficient, p, q, s, m), ...)} for one primitive: F (run 6's), and for each part of U
    (nuc, ee): u_part, g_part = (K + V) u, k_part = K u, m_part = (p1.p2) u; and for the cross sum
    Fd, ud, gd = (K + V) u_d."""
    out = {"F": tuple(sso.scalar_terms(name)["F"])}
    for part, u in u_parts(name).items():
        k = apply_reduced(u, "kinetic")
        out[f"u_{part}"] = _terms(u)
        out[f"k_{part}"] = _terms(k)
        out[f"g_{part}"] = _terms(k + sp.expand(POTENTIAL * u))
        out[f"m_{part}"] = _terms(apply_reduced(u, "mixed"))
    ud = delta_u(name)
    out["Fd"] = _terms(delta_F(name))
    out["ud"] = _terms(ud)
    out["gd"] = _terms(apply_reduced(ud, "kinetic") + sp.expand(POTENTIAL * ud))
    return out


def basis_function_terms():
    """(K + V) phi, K phi and (p1.p2) phi for a P^e primitive n phi itself (u = 1): for the tests."""
    one = sp.Integer(1)
    k = apply_reduced(one, "kinetic")
    return {"g": _terms(k + POTENTIAL), "k": _terms(k), "m": _terms(apply_reduced(one, "mixed"))}


def write_terms():
    data = {"label": "recoil_e6_ii_iii.derive_terms for 'B' and 'C': coefficient, powers of r1, r2, r12, power of "
                     "1/(r1^2 + r2^2); written by recoil_e6_ii_iii.py --write-terms",
            "terms": {name: {key: [[str(t[0])] + list(t[1:]) for t in rows]
                             for key, rows in derive_terms(name).items()} for name in NAMES}}
    TERMS_FILE.write_text(json.dumps(data, indent=1) + "\n")


@lru_cache(maxsize=None)
def scalar_terms(name):
    if TERMS_FILE.exists():
        stored = json.loads(TERMS_FILE.read_text())["terms"][name]
        names = {str(v): v for v in (_A, _B, _C, _AL, _BE)}
        return {key: tuple((sp.sympify(coeff, locals=names), p, q, s, m) for coeff, p, q, s, m in rows)
                for key, rows in stored.items()}
    return derive_terms(name)


def parts_of(name):
    return ("nuc", "ee") if sso.OPERATORS[name]["ee_transform"] else ("nuc",)


# ------------------------------------------------------------------------------------------------
# numerics: the right-hand sides and the first-order integrals for H(t, kappa)

def part_factors(t, kappa):
    return {"nuc": 1.0 / (1.0 + t), "ee": 1.0 / (1.0 + t - kappa)}


def functions_at(psi, vals, weights, energy, name, t, kappa, a1, a2, a12, factors=None, delta=False):
    """F, u, g (and Fd, ud, gd) at the points, for one operator."""
    def comb(key):
        return sso.Primitives.combine(vals, *weights[key], a1, a2, a12)

    factors = part_factors(t, kappa) if factors is None else factors
    out = {"F": comb("F")}
    u = np.zeros(a1.size)
    g = np.zeros(a1.size)
    for part in parts_of(name):
        c = factors[part]
        up = comb(f"u_{part}")
        gp = comb(f"g_{part}")
        if t != 0.0:
            gp = gp + t * comb(f"k_{part}")
        if kappa != 0.0:
            gp = gp + kappa * comb(f"m_{part}")
        u += c * up
        g += c * gp
    out["u"], out["g"] = u, g - energy * u
    if delta:
        out["Fd"], out["ud"] = comb("Fd"), comb("ud")
        out["gd"] = comb("gd") - energy * out["ud"]
    return out


def state_primitives(state):
    x = [float(v.mid()) for v in state.x]
    return sso.Primitives.of_state(state.basis, x, -1)


def integrals(state, bases, t=0.0, kappa=0.0, delta=False, n=ORDER, rule=RULE, chunk=20000, factors=None):
    """As spin_second_order.integrals, for H + t T + kappa p1.p2 and the scaled U: for each name the
    vectors b_F and b_g over its P^e basis and the integrals of n.n F u, n.n g u, n.n u u, all divided
    by 2 pi^2. With delta: also b_Fd, b_gd and the integrals U.f_d, f.U_d, g.U_d, U.g_d, f_d.U_d,
    g_d.U_d of the cross sum. `state` is the state of the perturbed Hamiltonian."""
    psi = state_primitives(state)
    energy = float(state.energy.mid())
    r1, r2, r12, w = sso.quadrature_rule(rule, n)
    prep = {}
    for name, basis in bases.items():
        terms = scalar_terms(name)
        sigma = sso.OPERATORS[name]["sigma"]
        keys = ["F"] + [f"{x}_{part}" for part in parts_of(name) for x in "ugkm"] + (["Fd", "ud", "gd"] if delta else [])
        prep[name] = {"w": {k: psi.weights(terms[k]) for k in keys},
                      "basis": sso.Primitives.of_state(basis, np.ones(len(basis)), sigma), "sigma": sigma,
                      "vec": {k: np.zeros(len(basis)) for k in (("bF", "bg", "bFd", "bgd") if delta else ("bF", "bg"))},
                      "num": {k: 0.0 for k in ("Fu", "gu", "uu", "uFd", "Fud", "gud", "ugd", "Fdud", "gdud")}}
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a12 = r1[sl], r2[sl], r12[sl]
        vals = psi.values(a1, a2, a12)
        wn = w[sl] * sso.n_squared(a1, a2, a12)
        for name, d in prep.items():
            fn = functions_at(psi, vals, d["w"], energy, name, t, kappa, a1, a2, a12, factors=factors, delta=delta)
            pv = d["basis"].values(a1, a2, a12)
            pv = pv[:, 0::2] + d["sigma"] * pv[:, 1::2]
            d["vec"]["bF"] += pv.T @ (wn * fn["F"])
            d["vec"]["bg"] += pv.T @ (wn * fn["g"])
            num = d["num"]
            num["Fu"] += float(np.sum(wn * fn["F"] * fn["u"]))
            num["gu"] += float(np.sum(wn * fn["g"] * fn["u"]))
            num["uu"] += float(np.sum(wn * fn["u"] * fn["u"]))
            if delta:
                d["vec"]["bFd"] += pv.T @ (wn * fn["Fd"])
                d["vec"]["bgd"] += pv.T @ (wn * fn["gd"])
                num["uFd"] += float(np.sum(wn * fn["u"] * fn["Fd"]))
                num["Fud"] += float(np.sum(wn * fn["F"] * fn["ud"]))
                num["gud"] += float(np.sum(wn * fn["g"] * fn["ud"]))
                num["ugd"] += float(np.sum(wn * fn["u"] * fn["gd"]))
                num["Fdud"] += float(np.sum(wn * fn["Fd"] * fn["ud"]))
                num["gdud"] += float(np.sum(wn * fn["gd"] * fn["ud"]))
    norm = 1 / (2 * math.pi**2)
    out = {}
    for name, d in prep.items():
        out[name] = {k: v * norm for k, v in d["vec"].items()}
        out[name].update({k: v * norm for k, v in d["num"].items()})
    return out


def resolvent_bilinear(S, H, energy, columns, pairs, prec=512):
    """[b_i^T (E S - H)^-1 b_j for (i, j) in pairs] in arb, for exact S and H and float vectors: one
    factorization for all columns."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        n, m = len(columns[0]), len(columns)
        bm = flint.arb_mat(n, m, [flint.arb(float(columns[k][i])) for i in range(n) for k in range(m)])
        c = (flint.arb_mat(S) * energy - flint.arb_mat(H)).solve(bm)
        out = []
        for i, j in pairs:
            total = flint.arb(0)
            for r in range(n):
                total += bm[r, i] * c[r, j]
            out.append(total)
        return out
    finally:
        flint.ctx.prec = old


def _key(f):
    return f.a, f.b, f.c, str(f.alpha), str(f.beta)


def sub_indices(big, small):
    """Positions in the basis `big` of the functions of the basis `small` (nested bases)."""
    where = {_key(f): i for i, f in enumerate(big)}
    return [where[_key(f)] for f in small]


def sub_matrix(M, idx):
    n = len(idx)
    out = flint.fmpq_mat(n, n)
    for i, a in enumerate(idx):
        for j, b in enumerate(idx):
            out[i, j] = M[a, b]
    return out


def parse_point(name):
    """'k0', 'k1', 'k-2', 't1', 't-1' -> (kind, multiple, t, kappa) as Fractions."""
    kind, mult = name[0], int(name[1:])
    if kind == "k":
        return kind, mult, Fraction(0), mult * H_STEP
    if kind == "t":
        return kind, mult, mult * T_STEP, Fraction(0)
    raise ValueError(name)


class Workspace:
    """One S basis and nested P^e bases for B and C: the exact matrices are built once for all points."""

    def __init__(self, omega_s, omega_ps, sets=None, names=NAMES, log=None):
        log = log or (lambda text: print(text, flush=True))
        start = time.time()
        self.omega_s, self.omega_ps, self.names, self.log = omega_s, sorted(omega_ps), tuple(names), log
        self.basis_s, self.comp, P2 = re5.matrices(omega_s, sets)
        self.p1p2_s = P2 / 2 - self.comp.T
        self.basis_p, self.idx, self.sub = {}, {}, {}
        for name in self.names:
            sigma = sso.OPERATORS[name]["sigma"]
            big = sso.pe_basis(self.omega_ps[-1], sigma)
            mats = build_components_pe_mp(big, sigma)
            self.basis_p[name] = big
            self.idx[name] = {op: sub_indices(big, sso.pe_basis(op, sigma)) for op in self.omega_ps}
            self.sub[name] = {op: tuple(sub_matrix(M, self.idx[name][op]) for M in mats) for op in self.omega_ps[:-1]}
            self.sub[name][self.omega_ps[-1]] = mats
        log(f"Omega_S = {omega_s} ({len(self.basis_s)} functions), Omega_P = {self.omega_ps} "
            f"({ {name: [len(v) for v in self.idx[name].values()] for name in self.names} } functions): "
            f"matrices {time.time() - start:.0f} s")

    def state(self, name):
        kind, mult, t, kappa = parse_point(name)
        if kind == "k":
            return re5.solve_at(self.basis_s, self.comp, self.p1p2_s, kappa, SLOPES["k"])
        return re5.solve_at(self.basis_s, self.comp, self.comp.T, t, SLOPES["t"])

    def point(self, name, n=ORDER, rule=RULE, prec=512, noise=None):
        """E_B and E_C of H + t T + kappa p1.p2 for every P^e basis, at one point; at k0 also the
        cross sums, and (noise = number of draws) the noise diagnostic of the largest P^e basis."""
        start = time.time()
        kind, mult, t, kappa = parse_point(name)
        state = self.state(name)
        delta = name == "k0"
        d_all = integrals(state, self.basis_p, float(t), float(kappa), delta=delta, n=n, rule=rule)
        t1 = time.time()
        s = float(state.s.mid())
        out = {"point": name, "omega_S": self.omega_s, "N_S": len(self.basis_s), "t": str(t), "kappa": str(kappa),
               "quadrature_n": n, "rule": rule, "E": state.energy.str(40, radius=False), "rows": {}}
        if delta:
            out["p1p2_exact"] = re5.form(state, self.p1p2_s).str(40, radius=False)
        for nm in self.names:
            d = d_all[nm]
            weight = float(sso.OPERATORS[nm]["weight"])
            fu, gu = d["Fu"] / s, d["gu"] / s
            block = {"X_f": repr(weight * fu), "X_g": repr(weight * gu), "by_omega_P": {}}
            if delta:
                block.update({k: repr(2 * weight * d[k] / s) for k in ("uFd", "Fud", "gud", "ugd", "Fdud", "gdud")})
            for op in self.omega_ps:
                S, T, V, W, M = self.sub[nm][op]
                H = (1 + to_fmpq(t)) * T - 2 * V + W
                if kappa != 0:
                    H = H + to_fmpq(kappa) * M
                idx = self.idx[nm][op]
                bF, bg = d["bF"][idx], d["bg"][idx]
                cols, pairs = [bF, bF - bg], [(0, 0), (1, 1)]
                if delta:
                    bFd, bgd = d["bFd"][idx], d["bgd"][idx]
                    cols += [bFd, bFd - bgd]
                    pairs += [(0, 2), (1, 3), (1, 2), (0, 3)]
                vals = [float(v.mid()) / s for v in resolvent_bilinear(S, H, state.energy, cols, pairs, prec)]
                plain, smooth = vals[0], vals[1]
                row = {"N_P": len(idx), "plain": repr(weight * plain), "smooth_second_order": repr(weight * smooth),
                       "transformed": repr(weight * (smooth - 2 * fu + gu))}
                if delta:
                    w2 = 2 * weight
                    c_plain, c_smooth, c_left, c_right = vals[2:6]
                    row.update({"cross_plain": repr(w2 * c_plain),
                                "cross_smooth_second_order": repr(w2 * c_smooth),
                                "cross_transformed": repr(w2 * (c_smooth - (d["uFd"] + d["Fud"] - d["gud"]) / s)),
                                "cross_half_left": repr(w2 * (c_left - d["uFd"] / s)),
                                "cross_half_right": repr(w2 * (c_right - d["Fud"] / s))})
                    if noise and op == self.omega_ps[-1]:
                        rng = np.random.default_rng(NOISE_SEED)
                        ch_m, ch_x = [], []
                        for _ in range(noise):
                            e1 = 1 + NOISE_EPS * rng.standard_normal(len(idx))
                            e2 = 1 + NOISE_EPS * rng.standard_normal(len(idx))
                            nv = [float(v.mid()) / s for v in resolvent_bilinear(
                                S, H, state.energy, [(bF - bg) * e1, (bFd - bgd) * e2], [(0, 0), (0, 1)], prec)]
                            ch_m.append(weight * (nv[0] - smooth))
                            ch_x.append(w2 * (nv[1] - c_smooth))
                        row["noise_second_order"] = [repr(v) for v in ch_m]
                        row["noise_cross"] = [repr(v) for v in ch_x]
                block["by_omega_P"][str(op)] = row
                self.log(f"  {name} E_{nm}: Omega_P = {op}: plain {weight * plain:.12f}, transformed "
                         f"{weight * (smooth - 2 * fu + gu):.12f}" +
                         (f", cross plain {float(row['cross_plain']):.10f}, transformed "
                          f"{float(row['cross_transformed']):.10f}" if delta else ""))
            out["rows"][nm] = block
        out["seconds"] = round(time.time() - start, 1)
        self.log(f"  {name}: {t1 - start:.0f} s state and quadrature, {time.time() - t1:.0f} s solves")
        return out


def point_file(omega_s, name, row_dir=ROW_DIR):
    return pathlib.Path(row_dir) / f"s{omega_s}_{name}.json"


def run_points(omega_s, omega_ps, names, row_dir=ROW_DIR, n=ORDER, rule=RULE, sets=None, log=None, noise=3):
    todo = [name for name in names if not point_file(omega_s, name, row_dir).exists()]
    if not todo:
        return
    ws = Workspace(omega_s, omega_ps, sets=sets, log=log)
    pathlib.Path(row_dir).mkdir(exist_ok=True)
    for name in todo:
        out = ws.point(name, n=n, rule=rule, noise=noise)
        out["omega_P"] = ws.omega_ps
        point_file(omega_s, name, row_dir).write_text(json.dumps(out, indent=1) + "\n")


# ------------------------------------------------------------------------------------------------
# the quantities of the rows, and the rule

def _m(x):
    return mp.mpf(str(x))


def _frac(x):
    f = Fraction(x)
    return mp.mpf(f.numerator) / f.denominator


def load_points(row_dir=ROW_DIR):
    """{Omega_S: {point: data}} from the stored files."""
    out = {}
    for path in sorted(pathlib.Path(row_dir).glob("s*_*.json")):
        data = json.loads(path.read_text())
        out.setdefault(int(data["omega_S"]), {})[data["point"]] = data
    return out


def derivative(values, h, points=5):
    """d/dkappa at 0 from {multiple: value}."""
    if points == 5:
        return (8 * (values[1] - values[-1]) - (values[2] - values[-2])) / (12 * h)
    return (values[1] - values[-1]) / (2 * h)


def row_quantities(points, nm, omega_p, key="transformed"):
    """For one S basis, one operator and one P^e basis: E_X(0), the derivatives in kappa, the scaling
    check, the cross sums."""
    h, t = _frac(H_STEP), _frac(T_STEP)
    op = str(omega_p)

    def rows(kind):
        return {int(name[1:]): p["rows"][nm]["by_omega_P"][op] for name, p in points.items()
                if name[0] == kind and nm in p["rows"] and op in p["rows"][nm]["by_omega_P"]}

    kr, tr = rows("k"), rows("t")
    kv = {m: _m(r[key]) for m, r in kr.items()}
    out = {"E0": kv.get(0)}
    if 1 in kv and -1 in kv:
        out["M_three"] = derivative(kv, h, 3)
        out["M_three_plain"] = derivative({m: _m(r["plain"]) for m, r in kr.items()}, h, 3)
    if all(m in kv for m in (-2, -1, 1, 2)):
        out["M_five"] = derivative(kv, h, 5)
    tv = {m: _m(r[key]) for m, r in tr.items()}
    if 1 in tv and -1 in tv and 0 in kv:
        dev = {s: tv[s] / kv[0] * (1 + s * t) ** 5 - 1 for s in (-1, 1)}
        out["scaling_dev"] = dev
        out["scaling_error"] = abs(dev[1] - dev[-1]) / (2 * t)
    if 0 in kr and "cross_transformed" in kr[0]:
        r0 = kr[0]
        out["X"] = _m(r0["cross_transformed"])
        out["X_plain"] = _m(r0["cross_plain"])
        out["X_half_left"], out["X_half_right"] = _m(r0["cross_half_left"]), _m(r0["cross_half_right"])
        if "noise_second_order" in r0:
            out["noise_second_order"] = max(abs(_m(v)) for v in r0["noise_second_order"])
            out["noise_cross"] = max(abs(_m(v)) for v in r0["noise_cross"])
    return out


def hellmann_feynman(points):
    ev = {int(name[1:]): _m(p["E"]) for name, p in points.items() if name[0] == "k"}
    if not all(m in ev for m in (-2, -1, 1, 2)) or "k0" not in points:
        return None
    return derivative(ev, _frac(H_STEP), 5) - _m(points["k0"]["p1p2_exact"])


def stored_sso_row(nm, omega_s, omega_p, n=ORDER, rule=RULE):
    for r in json.loads(SSO_STORE.read_text())["rows"][nm]:
        if (r["omega_S"], r["omega_P"], r["quadrature_n"], r["rule"]) == (omega_s, omega_p, n, rule):
            return _m(r["transformed"])
    return None


def apply_rule(all_points, nm, production=None):
    """The rule of the docstring for X = nm. Returns a dict; 'value' is None when the rule gives none."""
    production = PRODUCTION if production is None else production
    store = json.loads(SSO_STORE.read_text())
    e_x, u_e_x = _m(store["values"][f"E_{nm}"]), _m(store["u"][f"E_{nm}"])
    out = {"S": -5 * e_x, "u_S": 5 * u_e_x, "value": None, "bad": [], "rows": {}, "hellmann_feynman": {}}
    if not production:
        out["bad"].append("no production points are fixed")
        return out
    for omega_s, (omega_ps, names) in production.items():
        have = all_points.get(omega_s, {})
        missing = [name for name in names if name not in have]
        if missing:
            out["bad"].append(f"Omega_S = {omega_s}: points {missing} are missing")
            continue
        for op in omega_ps:
            q = row_quantities(have, nm, op)
            out["rows"][(omega_s, op)] = q
            ref = stored_sso_row(nm, omega_s, op)
            if ref is not None and abs(q["E0"] - ref) > mp.mpf("2e-11"):
                out["bad"].append(f"({omega_s}, {op}): kappa = 0 differs from run 6's row by {float(q['E0'] - ref):+.1e}")
            for name, p in have.items():
                r = p["rows"][nm]["by_omega_P"][str(op)]
                if name[0] == "k" and not _m(r["plain"]) > _m(r["transformed"]):
                    out["bad"].append(f"({omega_s}, {op}), {name}: the plain sum is not above the transformed one")
        k0 = have["k0"]["rows"][nm]
        gud, ugd = _m(k0["gud"]), _m(k0["ugd"])
        out.setdefault("gU_symmetry", {})[omega_s] = (gud - ugd) / abs(gud)
        out.setdefault("gU_difference", {})[omega_s] = abs(gud - ugd)
        if abs(gud - ugd) > mp.mpf("1e-6") * abs(gud):
            out["bad"].append(f"Omega_S = {omega_s}: <g|U_d> and <U|g_d> differ by {float((gud - ugd) / abs(gud)):+.1e} (relative)")
        hf = hellmann_feynman(have)
        out["hellmann_feynman"][omega_s] = hf
        if hf is not None and abs(hf) > mp.mpf("1e-9"):
            out["bad"].append(f"Omega_S = {omega_s}: Hellmann-Feynman {float(hf):+.1e}")
    if out["bad"]:
        return out
    s_top = max(production)
    ps_top = sorted(production[s_top][0])
    p_top = ps_top[-1]
    top = out["rows"][(s_top, p_top)]
    smaller = sorted(s for s in production if s < s_top)
    if len(ps_top) < 2 or not smaller:
        out["bad"].append("the rule needs two P^e bases at the largest S basis and two S bases")
        return out
    s_low = smaller[-1]
    p_common = max(p for p in production[s_low][0] if p in production[s_top][0])
    with_both = [(s, max(production[s][0])) for s in sorted(production, reverse=True)
                 if "M_five" in out["rows"][(s, max(production[s][0]))]]
    with_scaling = [key for key in sorted(out["rows"], reverse=True) if "scaling_error" in out["rows"][key]]
    if not with_both or not with_scaling or "noise_second_order" not in top:
        out["bad"].append("no row has five points, or none has the scaling check, or the noise diagnostic is missing")
        return out
    h = _frac(H_STEP)
    M, X = top["M_three"], top["X"]
    below, lo_s, hi_s = out["rows"][(s_top, ps_top[-2])], out["rows"][(s_low, p_common)], out["rows"][(s_top, p_common)]
    q5 = out["rows"][with_both[0]]
    u_m = {"P_basis": 2 * abs(M - below["M_three"]),
           "S_basis": 2 * abs(hi_s["M_three"] - lo_s["M_three"]),
           "difference_formula": abs(q5["M_five"] - q5["M_three"]),
           "scaling": out["rows"][with_scaling[0]]["scaling_error"] * abs(M),
           "noise": top["noise_second_order"] / h}
    u_x = {"P_basis": 2 * abs(X - below["X"]),
           "S_basis": 2 * abs(hi_s["X"] - lo_s["X"]),
           "half_forms": abs(X - (top["X_half_left"] + top["X_half_right"]) / 2),
           "quadrature": out["gU_difference"][s_top],
           "noise": top["noise_cross"]}
    out.update({"value_row": (s_top, p_top), "scaling_row": with_scaling[0], "M": M, "X": X,
                "u_M_terms": u_m, "u_M": sum(u_m.values()), "u_X_terms": u_x, "u_X": sum(u_x.values())})
    out["value"] = out["S"] + M + X
    out["u"] = out["u_S"] + out["u_M"] + out["u_X"]
    out["scaling_check_in_full"] = out["rows"][with_scaling[0]]["scaling_error"] * abs(out["S"])
    return out


def _g(x, digits=12):
    return mp.nstr(x, digits)


def assemble(row_dir=ROW_DIR, out_json=OUT_JSON, out_txt=OUT_TXT, production=None):
    all_points = load_points(row_dir)
    lines = ["Task R3 (W2), run 18: E_ii and E_iii of the alpha^6 m^2/M correction of helium 2^3S (PYP16, eq. labels Eii, Eiii)",
             "E = S + M + X: S = -5 E_X (stretching, exact from run 6's E_B, E_C), M = dE_X/dkappa under H + kappa p1.p2",
             "(differences in fixed bases), X = 2 w <Q_X G dQ_X> (the recoil term of H_X). Estimates.",
             "Rule: docstring of recoil_e6_ii_iii.py."]
    data = {"state": "2^3S", "label": "estimates; rule in the docstring of recoil_e6_ii_iii.py (run 18)",
            "values": {}, "u": {}, "parts": {}}
    results = {}
    for nm in NAMES:
        res = results[nm] = apply_rule(all_points, nm, production)
        part = PART[nm]
        lines += ["", f"{part} (operator H_{nm}):   S = -5 E_{nm} = {_g(res['S'])}   (u {_g(res['u_S'], 3)})", "",
                  "Omega_S Omega_P   E_X(kappa = 0)       M three-point        M five-point         scaling error  "
                  "X transformed        X half (left)        X half (right)       X plain"]
        for (omega_s, op), q in sorted(res["rows"].items()):
            lines.append(f"{omega_s:7d} {op:7d}   {_g(q['E0'], 13):19s}  {_g(q.get('M_three', mp.nan), 12):19s}  "
                         f"{_g(q['M_five'], 12) if 'M_five' in q else '-':19s}  "
                         f"{_g(q['scaling_error'], 3) if 'scaling_error' in q else '-':13s}  "
                         f"{_g(q['X'], 12) if 'X' in q else '-':19s}  {_g(q['X_half_left'], 12) if 'X' in q else '-':19s}  "
                         f"{_g(q['X_half_right'], 12) if 'X' in q else '-':19s}  {_g(q['X_plain'], 12) if 'X' in q else '-'}")
        for omega_s, hf in sorted(res["hellmann_feynman"].items()):
            lines.append(f"Hellmann-Feynman at Omega_S = {omega_s}: " + ("-" if hf is None else _g(hf, 3)))
        for omega_s, v in sorted(res.get("gU_symmetry", {}).items()):
            lines.append(f"<g|U_d> against <U|g_d> at Omega_S = {omega_s}: relative difference {_g(v, 3)}")
        block = {"S": _g(res["S"], 15), "u_S": _g(res["u_S"], 4),
                 "rows": {f"{s},{p}": {k: (_g(v, 15) if not isinstance(v, dict) else {str(a): _g(b, 6) for a, b in v.items()})
                                      for k, v in q.items()} for (s, p), q in sorted(res["rows"].items())},
                 "hellmann_feynman": {str(s): (None if hf is None else _g(hf, 6)) for s, hf in res["hellmann_feynman"].items()}}
        if res["value"] is None:
            lines += ["The rule gives NO VALUE:"] + [f"  - {b}" for b in res["bad"]]
            block["rule_outcome"] = "no value: " + "; ".join(res["bad"])
        else:
            lines += [f"value row: Omega_S = {res['value_row'][0]}, Omega_P = {res['value_row'][1]} (three-point)",
                      f"M = {_g(res['M'])}   (u {_g(res['u_M'], 3)}: " +
                      ", ".join(f"{k} {_g(v, 3)}" for k, v in res["u_M_terms"].items()) + ")",
                      f"X = {_g(res['X'])}   (u {_g(res['u_X'], 3)}: " +
                      ", ".join(f"{k} {_g(v, 3)}" for k, v in res["u_X_terms"].items()) + ")",
                      f"{part} = S + M + X = {_g(res['value'])}   u = {_g(res['u'], 3)}   (alpha^6 m^2/M)",
                      f"reported, not in u: the scaling check in full (row {res['scaling_row']}) = "
                      f"{_g(res['scaling_check_in_full'], 3)}"]
            block.update({"rule_outcome": f"the row Omega_S = {res['value_row'][0]}, Omega_P = {res['value_row'][1]}, three-point",
                          "M": _g(res["M"], 15), "u_M": _g(res["u_M"], 4), "X": _g(res["X"], 15), "u_X": _g(res["u_X"], 4),
                          "u_M_terms": {k: _g(v, 4) for k, v in res["u_M_terms"].items()},
                          "u_X_terms": {k: _g(v, 4) for k, v in res["u_X_terms"].items()},
                          "scaling_check_in_full": _g(res["scaling_check_in_full"], 4)})
            data["values"][part] = mp.nstr(res["value"], 12)
            data["u"][part] = mp.nstr(res["u"], 3)
        data["parts"][part] = block
    pathlib.Path(out_txt).write_text("\n".join(lines) + "\n")
    pathlib.Path(out_json).write_text(json.dumps(data, indent=1) + "\n")
    print("\n".join(lines))
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write-terms", action="store_true")
    ap.add_argument("--assemble", action="store_true")
    ap.add_argument("--omega-s", type=int)
    ap.add_argument("--omega-p", type=int, nargs="+")
    ap.add_argument("--points", nargs="+", default=[])
    ap.add_argument("--n", type=int, default=ORDER)
    ap.add_argument("--rule", default=RULE)
    ap.add_argument("--dir", default=str(ROW_DIR))
    args = ap.parse_args()
    if args.write_terms:
        write_terms()
    if args.omega_s is not None:
        run_points(args.omega_s, args.omega_p, args.points, row_dir=args.dir, n=args.n, rule=args.rule)
    if args.assemble:
        assemble(row_dir=args.dir)


if __name__ == "__main__":
    main()
