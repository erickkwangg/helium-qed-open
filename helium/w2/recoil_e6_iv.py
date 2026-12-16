#!/usr/bin/env python3
"""Task R3 (W2), run 17: E_iv, the fourth of the seven parts of the alpha^6 m^2/M correction of
helium 2^3S (PYP16 = arXiv:1610.04060v1, herecoil.tex, eq. label `Eiv`), from our own numbers.

    python helium/w2/recoil_e6_iv.py --write-terms                       # derive and store the terms
    python helium/w2/recoil_e6_iv.py --omega-s 8 --omega-d 4 6 --points k0 k1 k-1   # points -> recoil_e6_iv_rows/
    python helium/w2/recoil_e6_iv.py --assemble                          # the value by the rule

What E_iv is. PYP16 prints
    E_iv = <H_D G (P^2/2 - delta_M E) G H_D> + 2 <H_D G H_D G' P^2/2>,     G = (E - H)^-1,
with P = p1 + p2 and H_D the tensor part of the Breit Hamiltonian, which has no recoil term (its
eq. label `51`). Both terms together are the first-order change of the second-order sum
E_D = <H_D G H_D> (run 7; P06's row E_D, with its spin weight 1/3 for 2^3S_1) when the
Hamiltonian becomes H + x P^2/2: the first is the change of the resolvent with the energy, the
second the change of the state on both sides. So E_iv = dE_D/dx at x = 0, in units of
alpha^6 m^2/M. He+(1s) has no such term, so nothing is subtracted.

The method: split the perturbation as in run 15. P^2/2 = T + p1.p2, T = (p1^2 + p2^2)/2, so
    E_iv = (d/dt + d/dkappa) E_D   under   H + t T + kappa p1.p2.
- Stretching part, exact. H + t T is the same atom with every length multiplied by 1 + t: the
  state energy and the resolvent's energies are divided by 1 + t, and H_D holds three inverse
  lengths. So E_D(t) = E_D (1 + t)^-5 and dE_D/dt = -5 E_D:      S = -5 E_D,
  with E_D the stored value of run 7's rule (ed_23S.json).
- Mass-polarization part, computed here:                        M = dE_D/dkappa at kappa = 0,
  by differences of E_D(kappa) in fixed bases at kappa = +-h (and +-2h): the 2^3S state of
  H + kappa p1.p2 in the fixed S basis (run 13's exact matrix P^2/2 - T), and run 7's
  transformed sum with that state, its energy, and the resolvent of H + kappa p1.p2 on the 3D^e
  basis of de_states.py.
- E_iv = S + M.

New in this run.
(1) The exact matrix of p1.p2 on the 3D^e basis (`mixed_kernels`, `build_components_de_mp`): the
    gradient form  <F|p1.p2|G> = int grad1 F . grad2 G = int grad2 F . grad1 G  with the tensors and
    the chain rule of de_states.kernels, reduced to the same exact integrals. The code uses the
    mean of the two forms; the two forms themselves must give the same matrix exactly (a test).
(2) p1.p2 acting on a tensor function T_B s(r1, r2, r12) (`generic_operator('mixed')`): from
    Cartesian second derivatives, as ed_second_order.generic_kinetic, whose result the same code
    reproduces with 'kinetic' (a test).
(3) The transformed sum for H(t, kappa) = H + t T + kappa p1.p2. Run 7's identity holds for any U:
        <f|G|f> = <f - g|G|f - g> - 2 <f|U> + <g|U>,    g = (H(t, kappa) - E) U.
    In the relative coordinate the kinetic operator of H(t, kappa) is -(1 + t - kappa) lap_r (from
    T = -lap_r - lap_R/4 and p1.p2 = lap_r - lap_R/4, R = (r1 + r2)/2). So the function that removes
    the 1/r^2 behaviour of f = Q_D psi is run 7's U of the perturbed state divided by 1 + t - kappa:
        U(t, kappa) = U_run7[psi(t, kappa)] / (1 + t - kappa),
        g = [(1 + t) K U + kappa (p1.p2 U) + V U - E U]            (K = the kinetic energy).
    The terms K u and (p1.p2) u per primitive are derived by SymPy (`derive_terms`) and stored
    (recoil_e6_iv_terms.json); K u + V u must equal run 7's stored g0 exactly (a test).

Checks with a known answer.
- p1.p2 has no matrix element between two D^e functions without r12 that are both of type s.d
  (kinds 11, 22) or both of type p.p (kind 12): a momentum connects l to l +- 1 only. The exact
  kernels must give zero for every such pair (a test). Between an s.d and a p.p function the
  element is not zero, and one such element is compared with a six-dimensional integral done by
  SymPy in spherical coordinates (a test).
- The exact matrix against the quadrature of Phi_m : (p1.p2 Phi_n), with the operator of (2) (a test):
  two derivations that share only the tensors.
- <Phi_n|p1.p2 U> against <p1.p2 Phi_n|U> by quadrature (a test): nothing is lost where the
  electrons meet.
- In every production row: the same code at H + t T, t = +-1/1000. For an exact calculation
  dev(t) = E_D(t)/E_D(0) (1 + t)^5 - 1 is zero; |dev(t) - dev(-t)|/(2t) is the error, relative to
  E_D, of a derivative taken by differences in these fixed bases. It tests the whole chain (state,
  energy, resolvent, the scaled U, the terms t K u) except the p1.p2 pieces.
- At kappa = 0 the code must return run 7's stored row (same bases, same quadrature).
- Hellmann-Feynman: the five-point dE/dkappa of the state against the exact <p1.p2>.

RULE, fixed before any production row (run 17; PREREGISTRATION.md section 2). Seen by the agent
before this was written: PYP16's Table 3 (E_iv = 0.018 48 for 2^3S) and run 7's E_D, so that
S = -5 E_D = +0.019 237 8 was known, and with it what M has to be for agreement (about -0.000 76,
to the 5e-6 of the printed rounding). And one test row, stored nowhere: Omega_S = 6 (118
functions) with Omega_D = 2 and 4 (43 and 153 functions), order 8, kappa = 0, +-h, t = +-1/1000:
E_D(0) = -0.003 819 848 and -0.003 846 128; three-point M = -0.000 738 3 and -0.000 756 2, so
that S + M would be 0.018 500 and 0.018 482 (my arithmetic) against the printed 0.018 48;
scaling errors 4.2e-3 and 3.1e-4 (relative; 4.0e-2 and 2.5e-3 for the plain sum); three-point
dE/dkappa 4.8e-7 above the exact <p1.p2>. So I knew before fixing the rule that a tiny basis
already lands within 2e-6 of the printed value. Nothing in the method was changed after that row.
- Quadrature: ea_prime.log_rule, order 8, as run 7's rows. h = 1/100; t = 1/1000.
- Points (PRODUCTION below): Omega_S = 12 with Omega_D = 4, 6, 8 (153, 370, 730 functions) at
  kappa = 0, +-h; Omega_S = 10 with Omega_D = 4, 6 at kappa = 0, +-h, +-2h and t = +-1/1000. For
  each S basis the D^e bases are nested and share one quadrature. So the value is the
  three-point M of (12, 8), and u(M) = 2 |M3(12, 8) - M3(12, 6)| + 2 |M3(12, 6) - M3(10, 6)|
  + |M5(10, 6) - M3(10, 6)| + (scaling error of (10, 6)) |M|, by the general wording below.
- S = -5 E_D with E_D and u(E_D) of ed_23S.json (run 7's rule); u(S) = 5 u(E_D).
- M(Omega_S, Omega_D): five-point where kappa = +-2h exist for that S basis, else three-point.
  Value: the row with the largest Omega_S of PRODUCTION and its largest Omega_D.
  u(M) = twice |M - M(next smaller Omega_D, same Omega_S)|
       + twice the step in Omega_S: |M(Omega_S, D) - M(next smaller Omega_S, D)| taken at the
         largest Omega_D that both S bases have, with the same difference formula for both
       + the difference formula's term: 4 h^2 |five-point - three-point| if the value is
         five-point (run 15's assumption: the Taylor coefficients in kappa do not grow from the
         third to the fifth); |five-point - three-point| of the largest S basis that has both, at
         its largest Omega_D, if the value is three-point
       + (the scaling check's error, relative, of the largest row that has t = +-1/1000) * |M|
         (the basis's relative error on the known stretching response, applied to the small one).
- E_iv = S + M; u = u(S) + u(M).
- No value if: a point of PRODUCTION is missing; or the transformed sum at kappa = 0 differs from
  run 7's stored row of the same bases (log rule, order 8) by more than 2e-12; or
  |Hellmann-Feynman| > 1e-9 where five points exist; or at any kappa the plain sum does not lie
  above the transformed one.
- Reported and not in u: the scaling check in full (error * |5 E_D|), which would be the
  uncertainty if the stretching part were taken by differences; the plain sum's derivative.
- Compared, after our number is pushed: E_iv against PYP16 Table 3 (a target record), as a row
  "E_iv of E^(6,1)" of compare_w2.py.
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
from pstate import _SYM, _exactify, _r1, _r2, _r12  # noqa: E402

mp.mp.dps = 30

H_STEP = Fraction(1, 100)
T_STEP = Fraction(1, 1000)
ORDER = 8
RULE = "log"
TERMS_FILE = HERE / "recoil_e6_iv_terms.json"
ROW_DIR = HERE / "recoil_e6_iv_rows"
OUT_JSON, OUT_TXT = HERE / "e6_recoil_iv_23S.json", HERE / "e6_recoil_iv_23S.txt"
ED_STORE = HERE / "ed_23S.json"
SLOPES = {"k": Fraction(7442, 10**6), "t": Fraction(2175, 1000)}     # <p1.p2>, <T> of 2^3S: for the solver's shift only
# The production points of the rule: {Omega_S: (the nested D^e bases, the points)}; k2 = kappa = +2h, t-1 = t = -1/1000
PRODUCTION = {10: ((4, 6), ("k0", "k1", "k-1", "k2", "k-2", "t1", "t-1")),
              12: ((4, 6, 8), ("k0", "k1", "k-1"))}


# ------------------------------------------------------------------------------------------------
# (1) the exact matrix of p1.p2 on the D^e basis

@lru_cache(maxsize=None)
def mixed_kernels(form="sym"):
    """{(X, Y): ((coefficient, p, q, s), ...)}: sum_ij of grad(T_X^ij phi_f) . grad(T_Y^ij phi_g) /
    (phi_f phi_g) with the two gradients taken for different electrons, in r1, r2, r12.
    form '12': grad1 on f and grad2 on g; '21': the other way; 'sym': their mean."""
    a, b, c, al, be, ap, bp, cp, alp, bep = _SYM
    f1, f2 = pe._log_gradients(a, b, c, al, be)
    g1, g2 = pe._log_gradients(ap, bp, cp, alp, bep)

    def factors(T, l1, l2):
        e1, e2 = [], []
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    e1.append(de._frame(sp.diff(T[i, j], pe._X1[k]) + T[i, j] * l1[k]))
                    e2.append(de._frame(sp.diff(T[i, j], pe._X2[k]) + T[i, j] * l2[k]))
        return e1, e2

    tensors = {X: de.tensor(X) for X in de.KINDS}
    left = {X: factors(tensors[X], f1, f2) for X in de.KINDS}
    right = {X: factors(tensors[X], g1, g2) for X in de.KINDS}
    out = {}
    for X in de.KINDS:
        for Y in de.KINDS:
            m12 = sum(u * v for u, v in zip(left[X][0], right[Y][1]))
            m21 = sum(u * v for u, v in zip(left[X][1], right[Y][0]))
            expr = {"12": m12, "21": m21, "sym": (m12 + m21) / 2}[form]
            out[(X, Y)] = tuple(de.laurent_terms(pe._in_frame(expr)))
    return out


class MixedElements:
    """sum_ij <T_X^ij phi_f| p1.p2 |T_Y^ij phi_g> / pi^2, exactly; the integral tables are those of a
    de_states._DeElements."""

    def __init__(self, elements, form="sym"):
        self.elements = elements
        self.terms = {key: [(_exactify(coeff), p, q, s) for coeff, p, q, s in terms]
                      for key, terms in mixed_kernels(form).items()}

    def pair(self, X, f, Y, g):
        I = self.elements.table(f.alpha + g.alpha, f.beta + g.beta).value
        A, B, C = f.a + g.a, f.b + g.b, f.c + g.c
        values = (f.a, f.b, f.c, f.alpha, f.beta, g.a, g.b, g.c, g.alpha, g.beta)
        total = flint.fmpq(0)
        for evaluate, p, q, s in self.terms[(X, Y)]:
            coeff = evaluate(values)
            if coeff != 0:
                total += coeff * I(A + p, B + q, C + s)
        return total


def build_components_de_mp(basis, sigma=-1, form="sym"):
    """Exact (S, T, V, W, M) as fmpq_mat for a list of (kind, primitive): the first four are those of
    de_states.build_components_de, M is the matrix of p1.p2 in the same normalization."""
    elements = de._DeElements(max(f.a + f.b + f.c for _, f in basis))
    mixed = MixedElements(elements, form)
    n = len(basis)
    mats = tuple(flint.fmpq_mat(n, n) for _ in range(5))
    for i, (X, f) in enumerate(basis):
        for j in range(i, n):
            Y, g = basis[j]
            gs, Ys = g.swapped(), de.SWAPPED[Y]
            d = elements.pair(X, f, Y, g) + (mixed.pair(X, f, Y, g),)
            e = elements.pair(X, f, Ys, gs) + (mixed.pair(X, f, Ys, gs),)
            for mat, x, y in zip(mats, d, e):
                mat[i, j] = mat[j, i] = x + sigma * y
    return mats


# ------------------------------------------------------------------------------------------------
# (2) p1.p2 and the kinetic energy acting on a tensor function, (3) the terms of g

@lru_cache(maxsize=None)
def generic_operator(which):
    """{(A, B): {(n1, n2, n12): coefficient}}: the component A of the operator acting on T_B s is
    sum coefficient d^n1/dr1^n1 d^n2/dr2^n2 d^n12/dr12^n12 s, for an unspecified s(r1, r2, r12).
    which = 'kinetic': -(lap1 + lap2)/2 (must equal ed_second_order.generic_kinetic);
    which = 'mixed': p1.p2 = -grad1.grad2. The body is that of ed_second_order.generic_kinetic."""
    s = sp.Function("s")(_r1, _r2, _r12)
    tensors = [de.tensor(k) for k in ed.ADAPTED]
    out = {}
    for ib, B in enumerate(ed.ADAPTED):
        M = sp.zeros(3, 3)
        for i in range(3):
            for j in range(i, 3):
                comp = tensors[ib][i, j] * s
                if which == "kinetic":
                    value = -sum(sso._d(sso._d(comp, e, k), e, k) for e in (1, 2) for k in range(3)) / 2
                elif which == "mixed":
                    value = -sum(sso._d(sso._d(comp, 1, k), 2, k) for k in range(3))
                else:
                    raise ValueError(which)
                M[i, j] = M[j, i] = sp.expand(value)
        atoms = sorted(M.atoms(sp.Derivative), key=str) + [s]
        symbols = {}
        for atom in atoms:
            counts = {v: 0 for v in (_r1, _r2, _r12)}
            if isinstance(atom, sp.Derivative):
                for v, n in atom.variable_count:
                    counts[v] += n
            symbols[atom] = (sp.Dummy(), (counts[_r1], counts[_r2], counts[_r12]))
        M = M.xreplace({atom: sym for atom, (sym, _) in symbols.items()})
        m = [pe._in_frame(ed._contract(t, M)) for t in tensors]
        for atom, (sym, counts) in symbols.items():
            column = sp.Matrix([sp.expand(v).coeff(sym) for v in m])
            for ia, A in enumerate(ed.ADAPTED):
                coeff = sp.cancel(sp.together((ed._gram_inverse().row(ia) * column)[0, 0]))
                if coeff != 0:
                    out.setdefault((A, B), {})[counts] = coeff
    return out


def u_components():
    """Run 7's U per primitive, in the tensors rr, r1, 11 (the lines of ed_second_order.derive_terms;
    a test checks that these are the stored terms 'u')."""
    d1, d2 = ed._A / _r1 - ed._AL, ed._B / _r2 - ed._BE
    return [-sp.Rational(1, 8) / _r12**3 - sp.Rational(1, 4) * _r2 * d2 * ed._Q / _r12,
            -sp.Rational(1, 4) * (_r1 * d1 - _r2 * d2) * ed._Q / _r12,
            sp.Integer(0)]


def operator_on(u, which):
    """Components of (operator)(sum_B T_B u_B phi)/phi."""
    op = generic_operator(which)
    out = []
    for A in ed.ADAPTED:
        total = sp.Integer(0)
        for ib, B in enumerate(ed.ADAPTED):
            for counts, coeff in op.get((A, B), {}).items():
                total += coeff * ed._derivative(u[ib], counts)
        out.append(sp.expand(total))
    return out


def derive_terms():
    """{'k0': K u / phi, 'm0': (p1.p2) u / phi}, each a list over the tensors rr, r1, 11 of tuples
    (coefficient, p, q, s, m) as in ed_second_order.derive_terms."""
    u = u_components()
    return {"k0": [tuple(de.laurent_terms(v, extra=(ed._Q,))) for v in operator_on(u, "kinetic")],
            "m0": [tuple(de.laurent_terms(v, extra=(ed._Q,))) for v in operator_on(u, "mixed")]}


def write_terms():
    data = {"label": "recoil_e6_iv.derive_terms: for k0 = K u and m0 = (p1.p2) u and each of the tensors rr, r1, 11: "
                     "coefficient, powers of r1, r2, r12, power of 1/(r1^2 + r2^2); written by recoil_e6_iv.py --write-terms",
            "terms": {key: [[[str(t[0])] + list(ed._pad(t)[1:]) for t in rows] for rows in comps]
                      for key, comps in derive_terms().items()}}
    TERMS_FILE.write_text(json.dumps(data, indent=1) + "\n")


@lru_cache(maxsize=None)
def scalar_terms():
    """Run 7's terms F, u, g0 with this run's k0 and m0 (from the stored file when it exists)."""
    out = dict(ed.scalar_terms())
    if TERMS_FILE.exists():
        stored = json.loads(TERMS_FILE.read_text())["terms"]
        names = {str(v): v for v in (ed._A, ed._B, ed._C, ed._AL, ed._BE)}
        new = {key: [tuple((sp.sympify(coeff, locals=names), p, q, s, m) for coeff, p, q, s, m in rows)
                     for rows in comps] for key, comps in stored.items()}
    else:
        new = {key: [tuple(ed._pad(t) for t in rows) for rows in comps] for key, comps in derive_terms().items()}
    out.update(new)
    return out


# ------------------------------------------------------------------------------------------------
# numerics: the right-hand sides and the first-order integrals for H(t, kappa)

def integrals(state, basis, t=0.0, kappa=0.0, sigma=-1, n=ORDER, rule=RULE, chunk=20000):
    """As ed_second_order.integrals, for H + t T + kappa p1.p2 and U = U_run7[psi]/(1 + t - kappa):
    b_F and b_g over the D^e basis and the integrals of f:U, g:U, U:U, all divided by 2 pi^2.
    `state` is the state of the perturbed Hamiltonian; at t = kappa = 0 this is run 7's function."""
    x = [float(v.mid()) for v in state.x]
    psi = sso.Primitives.of_state(state.basis, x, -1)
    energy = float(state.energy.mid())
    r1, r2, r12, w = sso.quadrature_rule(rule, n)
    terms = scalar_terms()
    keys = ("F", "u", "g0", "k0", "m0")
    weights = {key: [psi.weights(rows) if rows else None for rows in terms[key]] for key in keys}
    prim = sso.Primitives.of_state([f for _, f in basis], np.ones(len(basis)), sigma)
    direct = np.array([ed.TO_ADAPTED[kind] for kind, _ in basis], float)
    swapped = np.array([ed.TO_ADAPTED[de.SWAPPED[kind]] for kind, _ in basis], float)
    scale = 1.0 / (1.0 + t - kappa)
    bF, bg = np.zeros(len(basis)), np.zeros(len(basis))
    Fu = gu = uu = 0.0
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a12 = r1[sl], r2[sl], r12[sl]
        vals = psi.values(a1, a2, a12)

        def comps(key):
            return [sso.Primitives.combine(vals, *wt, a1, a2, a12) if wt is not None else np.zeros(a1.size)
                    for wt in weights[key]]

        F, u, g0 = comps("F"), comps("u"), comps("g0")
        if t != 0.0:
            k0 = comps("k0")
            g0 = [g0[k] + t * k0[k] for k in range(3)]
        if kappa != 0.0:
            m0 = comps("m0")
            g0 = [g0[k] + kappa * m0[k] for k in range(3)]
        if scale != 1.0:
            u = [scale * v for v in u]
            g0 = [scale * v for v in g0]
        g = [g0[k] - energy * u[k] for k in range(3)]
        gv = ed.gram_values(a1, a2, a12)
        cF, cg, cu = ed.lower(gv, F), ed.lower(gv, g), ed.lower(gv, u)
        pv = prim.values(a1, a2, a12)
        p_direct, p_swapped = pv[:, 0::2], pv[:, 1::2]
        for k in range(3):
            wF, wg = w[sl] * cF[k], w[sl] * cg[k]
            bF += direct[:, k] * (p_direct.T @ wF) + sigma * swapped[:, k] * (p_swapped.T @ wF)
            bg += direct[:, k] * (p_direct.T @ wg) + sigma * swapped[:, k] * (p_swapped.T @ wg)
            Fu += float(np.sum(w[sl] * cF[k] * u[k]))
            gu += float(np.sum(w[sl] * cg[k] * u[k]))
            uu += float(np.sum(w[sl] * cu[k] * u[k]))
    norm = 1 / (2 * math.pi**2)
    return {"bF": bF * norm, "bg": bg * norm, "Fu": Fu * norm, "gu": gu * norm, "uu": uu * norm}


def _key(kind, f):
    return kind, f.a, f.b, f.c, str(f.alpha), str(f.beta)


def sub_indices(big, small):
    """Positions in the basis `big` of the functions of the basis `small` (nested bases)."""
    where = {_key(kind, f): i for i, (kind, f) in enumerate(big)}
    return [where[_key(kind, f)] for kind, f in small]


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
    """One S basis and nested D^e bases: the exact matrices are built once for all points."""

    def __init__(self, omega_s, omega_ds, sets=None, log=None):
        log = log or (lambda text: print(text, flush=True))
        start = time.time()
        self.omega_s, self.omega_ds, self.log = omega_s, sorted(omega_ds), log
        self.basis_s, self.comp, P2 = re5.matrices(omega_s, sets)
        self.p1p2_s = P2 / 2 - self.comp.T
        self.basis_d = de.de_basis(self.omega_ds[-1])
        self.mats = build_components_de_mp(self.basis_d)
        self.idx = {od: sub_indices(self.basis_d, de.de_basis(od)) for od in self.omega_ds}
        self.sub = {od: tuple(sub_matrix(M, self.idx[od]) for M in self.mats) for od in self.omega_ds[:-1]}
        self.sub[self.omega_ds[-1]] = self.mats
        log(f"Omega_S = {omega_s} ({len(self.basis_s)} functions), Omega_D = {self.omega_ds} "
            f"({[len(v) for v in self.idx.values()]} functions): matrices {time.time() - start:.0f} s")

    def point(self, name, n=ORDER, rule=RULE, prec=512):
        """E_D of H + t T + kappa p1.p2 for every D^e basis, at one point."""
        start = time.time()
        kind, mult, t, kappa = parse_point(name)
        if kind == "k":
            state = re5.solve_at(self.basis_s, self.comp, self.p1p2_s, kappa, SLOPES["k"], prec=prec)
        else:
            state = re5.solve_at(self.basis_s, self.comp, self.comp.T, t, SLOPES["t"], prec=prec)
        d = integrals(state, self.basis_d, float(t), float(kappa), n=n, rule=rule)
        t1 = time.time()
        s = float(state.s.mid())
        fu, gu = d["Fu"] / s, d["gu"] / s
        weight = float(ed.WEIGHT)
        out = {"point": name, "omega_S": self.omega_s, "N_S": len(self.basis_s), "t": str(t), "kappa": str(kappa),
               "quadrature_n": n, "rule": rule, "E": state.energy.str(40, radius=False),
               "X_f": repr(weight * fu), "X_g": repr(weight * gu), "rows": {}}
        if name == "k0":
            out["p1p2_exact"] = re5.form(state, self.p1p2_s).str(40, radius=False)
        for od in self.omega_ds:
            S, T, V, W, M = self.sub[od]
            H = (1 + to_fmpq(t)) * T - 2 * V + W
            if kappa != 0:
                H = H + to_fmpq(kappa) * M
            idx = self.idx[od]
            bF, bg = d["bF"][idx], d["bg"][idx]
            plain, smooth = (float(v.mid()) / s for v in ed.resolvent_forms(S, H, state.energy, [bF, bF - bg], prec))
            out["rows"][str(od)] = {"N_D": len(idx), "plain": repr(weight * plain),
                                    "smooth_second_order": repr(weight * smooth),
                                    "transformed": repr(weight * (smooth - 2 * fu + gu))}
            self.log(f"  {name}: Omega_D = {od}: plain {weight * plain:.12f}, transformed "
                     f"{weight * (smooth - 2 * fu + gu):.12f}")
        out["seconds"] = round(time.time() - start, 1)
        self.log(f"  {name}: {t1 - start:.0f} s state and quadrature, {time.time() - t1:.0f} s solves")
        return out


def point_file(omega_s, name, row_dir=ROW_DIR):
    return pathlib.Path(row_dir) / f"s{omega_s}_{name}.json"


def run_points(omega_s, omega_ds, names, row_dir=ROW_DIR, n=ORDER, rule=RULE, sets=None, log=None):
    todo = [name for name in names if not point_file(omega_s, name, row_dir).exists()]
    if not todo:
        return
    ws = Workspace(omega_s, omega_ds, sets=sets, log=log)
    pathlib.Path(row_dir).mkdir(exist_ok=True)
    for name in todo:
        out = ws.point(name, n=n, rule=rule)
        out["omega_D"] = ws.omega_ds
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
        if path.name.startswith("diagnostic"):
            continue
        data = json.loads(path.read_text())
        out.setdefault(int(data["omega_S"]), {})[data["point"]] = data
    return out


def derivative(values, h, points=5):
    """d/dkappa at 0 from {multiple: value}."""
    if points == 5:
        return (8 * (values[1] - values[-1]) - (values[2] - values[-2])) / (12 * h)
    return (values[1] - values[-1]) / (2 * h)


def row_quantities(points, omega_d, key="transformed"):
    """For one S basis and one D^e basis: E_D(0), the derivatives in kappa, the scaling check."""
    h, t = _frac(H_STEP), _frac(T_STEP)
    od = str(omega_d)
    kv = {int(name[1:]): _m(p["rows"][od][key]) for name, p in points.items() if name[0] == "k" and od in p["rows"]}
    out = {"E_D0": kv.get(0)}
    if 1 in kv and -1 in kv:
        out["M_three"] = derivative(kv, h, 3)
    if all(m in kv for m in (-2, -1, 1, 2)):
        out["M_five"] = derivative(kv, h, 5)
    tv = {int(name[1:]): _m(p["rows"][od][key]) for name, p in points.items() if name[0] == "t" and od in p["rows"]}
    if 1 in tv and -1 in tv and 0 in kv:
        dev = {s: tv[s] / kv[0] * (1 + s * t) ** 5 - 1 for s in (-1, 1)}
        out["scaling_dev"] = dev
        out["scaling_error"] = abs(dev[1] - dev[-1]) / (2 * t)
    return out


def hellmann_feynman(points):
    ev = {int(name[1:]): _m(p["E"]) for name, p in points.items() if name[0] == "k"}
    if not all(m in ev for m in (-2, -1, 1, 2)) or "k0" not in points:
        return None
    return derivative(ev, _frac(H_STEP), 5) - _m(points["k0"]["p1p2_exact"])


def stored_ed_row(omega_s, omega_d, n=ORDER, rule=RULE):
    for r in json.loads(ED_STORE.read_text())["rows"]:
        if (r["omega_S"], r["omega_D"], r["quadrature_n"], r["rule"]) == (omega_s, omega_d, n, rule):
            return _m(r["transformed"])
    return None


def apply_rule(all_points, production=None):
    """The rule of the docstring. Returns a dict; 'E_iv' is None when the rule gives no value."""
    production = PRODUCTION if production is None else production
    store = json.loads(ED_STORE.read_text())
    e_d, u_e_d = _m(store["values"]["E_D"]), _m(store["u"]["E_D"])
    out = {"S": -5 * e_d, "u_S": 5 * u_e_d, "E_iv": None, "bad": [], "rows": {}}
    if not production:
        out["bad"].append("no production points are fixed")
        return out
    for omega_s, (omega_ds, names) in production.items():
        have = all_points.get(omega_s, {})
        missing = [name for name in names if name not in have]
        if missing:
            out["bad"].append(f"Omega_S = {omega_s}: points {missing} are missing")
            continue
        for od in omega_ds:
            q = row_quantities(have, od)
            out["rows"][(omega_s, od)] = q
            ref = stored_ed_row(omega_s, od)
            if ref is not None and abs(q["E_D0"] - ref) > mp.mpf("2e-12"):
                out["bad"].append(f"({omega_s}, {od}): kappa = 0 differs from run 7's row by {float(q['E_D0'] - ref):+.1e}")
            for name, p in have.items():
                if name[0] == "k" and not _m(p["rows"][str(od)]["plain"]) > _m(p["rows"][str(od)]["transformed"]):
                    out["bad"].append(f"({omega_s}, {od}), {name}: the plain sum is not above the transformed one")
        hf = hellmann_feynman(have)
        out.setdefault("hellmann_feynman", {})[omega_s] = hf
        if hf is not None and abs(hf) > mp.mpf("1e-9"):
            out["bad"].append(f"Omega_S = {omega_s}: Hellmann-Feynman {float(hf):+.1e}")
    if out["bad"]:
        return out
    s_top = max(production)
    ds_top = sorted(production[s_top][0])
    d_top = ds_top[-1]
    top = out["rows"][(s_top, d_top)]
    five = "M_five" in top
    form = "M_five" if five else "M_three"
    M = top[form]
    terms = {}
    if len(ds_top) < 2:
        out["bad"].append("the largest S basis has one D basis only")
        return out
    terms["D_basis"] = 2 * abs(M - out["rows"][(s_top, ds_top[-2])][form])
    smaller = sorted(s for s in production if s < s_top)
    if not smaller:
        out["bad"].append("one S basis only")
        return out
    s_low = smaller[-1]
    d_common = max(d for d in production[s_low][0] if d in production[s_top][0])
    common_form = form if form in out["rows"][(s_low, d_common)] else "M_three"
    terms["S_basis"] = 2 * abs(out["rows"][(s_top, d_common)][common_form] - out["rows"][(s_low, d_common)][common_form])
    h = _frac(H_STEP)
    if five:
        terms["difference_formula"] = 4 * h**2 * abs(top["M_five"] - top["M_three"])
    else:
        with_both = [(s, max(production[s][0])) for s in sorted(production, reverse=True)
                     if "M_five" in out["rows"][(s, max(production[s][0]))]]
        if not with_both:
            out["bad"].append("no row has five points")
            return out
        q = out["rows"][with_both[0]]
        terms["difference_formula"] = abs(q["M_five"] - q["M_three"])
    with_scaling = [key for key in sorted(out["rows"], reverse=True) if "scaling_error" in out["rows"][key]]
    if not with_scaling:
        out["bad"].append("no row has the scaling check")
        return out
    out["scaling_row"] = with_scaling[0]
    terms["scaling"] = out["rows"][with_scaling[0]]["scaling_error"] * abs(M)
    out.update({"value_row": (s_top, d_top), "form": "five-point" if five else "three-point", "M": M,
                "u_M_terms": terms, "u_M": sum(terms.values())})
    out["E_iv"] = out["S"] + M
    out["u"] = out["u_S"] + out["u_M"]
    out["scaling_check_in_full"] = out["rows"][with_scaling[0]]["scaling_error"] * abs(out["S"])
    return out


def _g(x, digits=12):
    return mp.nstr(x, digits)


def assemble(row_dir=ROW_DIR, out_json=OUT_JSON, out_txt=OUT_TXT, production=None):
    all_points = load_points(row_dir)
    res = apply_rule(all_points, production)
    lines = ["Task R3 (W2), run 17: E_iv of the alpha^6 m^2/M correction of helium 2^3S (PYP16, eq. label Eiv)",
             "E_iv = dE_D/dx under H + x P^2/2 = S + M: S = -5 E_D (stretching, exact from run 7's E_D),",
             "M = dE_D/dkappa under H + kappa p1.p2 (differences in fixed bases). Estimates. Rule: docstring of recoil_e6_iv.py.",
             "",
             f"S = -5 E_D = {_g(res['S'])}   (u {_g(res['u_S'], 3)})",
             "",
             "Omega_S Omega_D   E_D(kappa = 0)      M three-point       M five-point        scaling error (relative)"]
    for (omega_s, od), q in sorted(res["rows"].items()):
        lines.append(f"{omega_s:7d} {od:7d}   {_g(q['E_D0'], 13):18s}  {_g(q.get('M_three', mp.nan), 12):18s}  "
                     f"{_g(q['M_five'], 12) if 'M_five' in q else '-':18s}  "
                     f"{_g(q['scaling_error'], 3) if 'scaling_error' in q else '-'}")
    for omega_s, hf in sorted(res.get("hellmann_feynman", {}).items()):
        lines.append(f"Hellmann-Feynman at Omega_S = {omega_s}: " + ("-" if hf is None else _g(hf, 3)))
    data = {"state": "2^3S", "label": "estimates; rule in the docstring of recoil_e6_iv.py (run 17)",
            "S": _g(res["S"], 15), "u_S": _g(res["u_S"], 4),
            "rows": {f"{s},{d}": {k: (_g(v, 15) if not isinstance(v, dict) else {str(a): _g(b, 6) for a, b in v.items()})
                                 for k, v in q.items()} for (s, d), q in sorted(res["rows"].items())},
            "hellmann_feynman": {str(s): (None if hf is None else _g(hf, 6)) for s, hf in res.get("hellmann_feynman", {}).items()}}
    if res["E_iv"] is None:
        lines += ["", "The rule gives NO VALUE:"] + [f"  - {b}" for b in res["bad"]]
        data["rule_outcome"] = "no value: " + "; ".join(res["bad"])
    else:
        lines += ["",
                  f"value row: Omega_S = {res['value_row'][0]}, Omega_D = {res['value_row'][1]} ({res['form']})",
                  f"M = {_g(res['M'])}   (u {_g(res['u_M'], 3)}: " +
                  ", ".join(f"{k} {_g(v, 3)}" for k, v in res["u_M_terms"].items()) + ")",
                  f"E_iv = S + M = {_g(res['E_iv'])}   u = {_g(res['u'], 3)}   (alpha^6 m^2/M)",
                  f"reported, not in u: the scaling check in full (row {res['scaling_row']}) = {_g(res['scaling_check_in_full'], 3)}"]
        data.update({"rule_outcome": f"the row Omega_S = {res['value_row'][0]}, Omega_D = {res['value_row'][1]}, {res['form']}",
                     "M": _g(res["M"], 15), "u_M": _g(res["u_M"], 4),
                     "u_M_terms": {k: _g(v, 4) for k, v in res["u_M_terms"].items()},
                     "scaling_check_in_full": _g(res["scaling_check_in_full"], 4),
                     "values": {"E_iv": mp.nstr(res["E_iv"], 12)}, "u": {"E_iv": mp.nstr(res["u"], 3)}})
    pathlib.Path(out_txt).write_text("\n".join(lines) + "\n")
    pathlib.Path(out_json).write_text(json.dumps(data, indent=1) + "\n")
    print("\n".join(lines))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write-terms", action="store_true")
    ap.add_argument("--assemble", action="store_true")
    ap.add_argument("--omega-s", type=int)
    ap.add_argument("--omega-d", type=int, nargs="+")
    ap.add_argument("--points", nargs="+", default=[])
    ap.add_argument("--n", type=int, default=ORDER)
    ap.add_argument("--rule", default=RULE)
    ap.add_argument("--dir", default=str(ROW_DIR))
    args = ap.parse_args()
    if args.write_terms:
        write_terms()
    if args.omega_s is not None:
        run_points(args.omega_s, args.omega_d, args.points, row_dir=args.dir, n=args.n, rule=args.rule)
    if args.assemble:
        assemble(row_dir=args.dir)


if __name__ == "__main__":
    main()
