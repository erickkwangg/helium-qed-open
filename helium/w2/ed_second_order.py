#!/usr/bin/env python3
"""Task R3 (W2): the tensor second-order term E_D of helium 2^3S (m alpha^6).

    python helium/w2/ed_second_order.py --omega-s 8 --omega-d 2 4 --n 8 --out FILE.json

Source: P06 = arXiv:physics/0610122v3 (h6hel.tex, lines 234 to 237 and 362 to 379):

    H_D = (1/4) (sigma1.sigma2/r^3 - 3 sigma1.r sigma2.r/r^5) = Q_D^ij s^i s^j,
    Q_D^ij = (delta^ij/r^3 - 3 r^i r^j/r^5)/2,          r = r1 - r2,
    E_D = (1/3) <2^3S| Q_D^ij (E - H)^-1 Q_D^ij |2^3S>

(the row E_D of Table II). The spin weight 1/3 and Q_D are checked with explicit spin matrices
in tests/test_w2_spin_second_order.py::test_spin_weights_of_p06.

Reduction. Q_D^ij psi = f^ij = F T^ij(r, r) with T(u, v) of de_states.py and F = -(3/2) psi/r^5
(derived by `components`, not typed). f is antisymmetric under exchange, so the intermediate
states are 3D^e, and the sum is negative.

Tensor components. Singular functions are written in the tensors 'rr', 'r1', '11' (T(r, r),
T(r, r1), T(r1, r1)), which span the same space as '11', '22', '12': their contractions are
polynomials in r^2, r1^2 and x = r.r1 that do not cancel where the electrons meet (with '11',
'22', '12' the contraction of two functions of r alone is a difference of terms of order r1^4
that leaves r^4).

Plain sum: b_n = sum_ij <Phi_n^ij|f^ij>/(2 pi^2) by quadrature over the D^e basis of
de_states.py, (E S - H) c = b in arb, sum = b.c/s with s = <psi|psi>/(2 pi^2), times 1/3.

Why the plain sum converges slowly, and the transformed sum (NOTES.md 12c, applied to a tensor).
psi is odd in r, so where the electrons meet f ~ (direction-dependent)/r^2 and the perturbed
function tends to a direction-dependent constant there. For any explicit tensor function U and
g = (H - E) U:

    <f|G|f> = <f - g|G|f - g> - 2 <f|U> + <g|U>,      G = (E - H)^-1.

Choice of U (`derive_terms`). At small r, psi = r.c with c = grad_r psi, and
T(rhat, rhat)(rhat.c) = [l = 3 part] + (2/5) T(rhat, c); -lap_r of a direction-dependent constant
of angular momentum l is l(l + 1)/r^2 times it (12 and 2). Hence

    U = -(1/8) T(r, r) psi/r^3 - (1/4) T(r, a)/r,   a = (r1 psi_1 r1vec - r2 psi_2 r2vec)/(r1^2 + r2^2),

where a tends to c where the electrons meet (psi_1 = d psi/d r1) and, as in NOTES.md 12c, the
weights r1^2/(r1^2 + r2^2) keep U regular at both nuclei. The identity above holds for any U;
that this U removes the 1/r^2 behaviour is checked numerically (tests: (f - g)/f falls in
proportion to r). g is derived by SymPy: the kinetic energy of T_B s for an unspecified scalar
s(r1, r2, r12), from Cartesian Laplacians with the chain rule, resolved into the three tensors
(`generic_kinetic`), then applied to U's components. A test compares that operator, by
quadrature, with the exact matrices of de_states.py, which come from the gradient form.

Everything here is an **estimate** (double-precision quadrature; convergence with the basis).
"""

import argparse
import json
import math
import pathlib
import sys
import time
from functools import lru_cache

import flint
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
import de_states as de  # noqa: E402
import pe_states as pe  # noqa: E402
import spin_second_order as sso  # noqa: E402
from pstate import _r1, _r2, _r12  # noqa: E402
from states import solve_state  # noqa: E402

Z = sp.Integer(2)
WEIGHT = sp.Rational(1, 3)                     # P06, the equation before Table II
ADAPTED = ("rr", "r1", "11")
# T_11, T_22, T_12 in the tensors rr, r1, 11 (T_rr = T_11 + T_22 - 2 T_12, T_r1 = T_11 - T_12); checked in the tests
TO_ADAPTED = {"11": (0, 0, 1), "22": (1, -2, 1), "12": (0, -1, 1)}
_A, _B, _C, _AL, _BE = sso._A, sso._B, sso._C, sso._AL, sso._BE
_Q = sp.Symbol("q")                            # stands for 1/(r1^2 + r2^2)
_X = sp.Symbol("x")                            # stands for r . r1 = (r1^2 - r2^2 + r12^2)/2
TERMS_FILE = HERE / "ed_second_order_terms.json"


def _contract(S, T):
    return sum(S[i, j] * T[i, j] for i in range(3) for j in range(3))


@lru_cache(maxsize=None)
def gram():
    """3 x 3 matrix of contractions of the tensors rr, r1, 11, in r1, r2, r12."""
    tensors = [de.tensor(k) for k in ADAPTED]
    return sp.Matrix(3, 3, lambda i, j: pe._in_frame(_contract(tensors[i], tensors[j])))


@lru_cache(maxsize=None)
def gram_in_x():
    """The same matrix as polynomials in x = r . r1, r1 and r12 (no cancellation where the electrons meet)."""
    r2_squared = _r1**2 + _r12**2 - 2 * _X
    out = sp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            poly = sp.Poly(gram()[i, j], _r2)
            total = sp.Integer(0)
            for (power,), coeff in poly.terms():
                if power % 2:
                    raise ValueError("odd power of r2 in a contraction")
                total += coeff * r2_squared ** (power // 2)
            out[i, j] = sp.factor(sp.expand(total))
    return out


@lru_cache(maxsize=None)
def _gram_inverse():
    return gram().inv().applyfunc(sp.cancel)


def components(cartesian):
    """Scalars (h_rr, h_r1, h_11) with cartesian = sum_A h_A T_A, for a traceless symmetric tensor
    given in the Cartesian symbols of pe_states and in r1, r2, r12."""
    tensors = [de.tensor(k) for k in ADAPTED]
    m = sp.Matrix([pe._in_frame(_contract(t, cartesian)) for t in tensors])
    return [sp.cancel(sp.together(v)) for v in _gram_inverse() * m]


@lru_cache(maxsize=None)
def generic_kinetic():
    """{(A, B): {(n1, n2, n12): coefficient}}: the component A of -(lap1 + lap2)/2 acting on T_B s is
    sum coefficient d^n1/dr1^n1 d^n2/dr2^n2 d^n12/dr12^n12 s, for an unspecified s(r1, r2, r12)."""
    s = sp.Function("s")(_r1, _r2, _r12)
    tensors = [de.tensor(k) for k in ADAPTED]
    out = {}
    for ib, B in enumerate(ADAPTED):
        M = sp.zeros(3, 3)
        for i in range(3):
            for j in range(i, 3):
                comp = tensors[ib][i, j] * s
                lap = sum(sso._d(sso._d(comp, e, k), e, k) for e in (1, 2) for k in range(3))
                M[i, j] = M[j, i] = sp.expand(-lap / 2)
        atoms = sorted(M.atoms(sp.Derivative), key=str) + [s]
        symbols = {}
        for atom in atoms:
            counts = {v: 0 for v in (_r1, _r2, _r12)}
            if isinstance(atom, sp.Derivative):
                for v, n in atom.variable_count:
                    counts[v] += n
            symbols[atom] = (sp.Dummy(), (counts[_r1], counts[_r2], counts[_r12]))
        M = M.xreplace({atom: sym for atom, (sym, _) in symbols.items()})
        m = [pe._in_frame(_contract(t, M)) for t in tensors]
        for atom, (sym, counts) in symbols.items():
            column = sp.Matrix([sp.expand(v).coeff(sym) for v in m])
            for ia, A in enumerate(ADAPTED):
                coeff = sp.cancel(sp.together((_gram_inverse().row(ia) * column)[0, 0]))
                if coeff != 0:
                    out.setdefault((A, B), {})[counts] = coeff
    return out


def _derivative(w, counts):
    """(d^n1 d^n2 d^n12 of w phi)/phi for w in r1, r2, r12 and q = 1/(r1^2 + r2^2),
    phi = r1^a r2^b r12^c exp(-al r1 - be r2)."""
    n1, n2, n12 = counts
    for _ in range(n1):
        w = sp.diff(w, _r1) - 2 * _r1 * _Q**2 * sp.diff(w, _Q) + (_A / _r1 - _AL) * w
    for _ in range(n2):
        w = sp.diff(w, _r2) - 2 * _r2 * _Q**2 * sp.diff(w, _Q) + (_B / _r2 - _BE) * w
    for _ in range(n12):
        w = sp.diff(w, _r12) + _C / _r12 * w
    return w


def hamiltonian_on(u):
    """Components of H (sum_B T_B u_B phi)/phi, for u = [u_rr, u_r1, u_11] (H without the energy)."""
    kinetic = generic_kinetic()
    potential = -Z / _r1 - Z / _r2 + 1 / _r12
    out = []
    for ia, A in enumerate(ADAPTED):
        total = potential * u[ia]
        for ib, B in enumerate(ADAPTED):
            for counts, coeff in kinetic.get((A, B), {}).items():
                total += coeff * _derivative(u[ib], counts)
        out.append(sp.expand(total))
    return out


def derive_terms():
    """F/phi, u/phi and g0/phi with (H - E)(U) = sum_A T_A (g0_A - E u_A) phi for one primitive phi, each
    a list over the tensors rr, r1, 11 of tuples (coefficient, p, q, s, m): coefficient r1^p r2^q r12^s /
    (r1^2 + r2^2)^m, coefficients polynomial in a, b, c, al, be."""
    v1, v2, _ = pe._vectors()
    rel = v1 - v2
    q_d = (sp.eye(3) / _r12**3 - 3 * rel * rel.T / _r12**5) / 2
    F = components(q_d)
    d1, d2 = _A / _r1 - _AL, _B / _r2 - _BE                         # (d phi/d r1)/phi, (d phi/d r2)/phi
    # U = -(1/8) T_rr psi/r^3 - (1/4) [r1 psi_1 T_r1 - r2 psi_2 T_r2]/(r (r1^2 + r2^2)), T_r2 = T_r1 - T_rr
    u = [-sp.Rational(1, 8) / _r12**3 - sp.Rational(1, 4) * _r2 * d2 * _Q / _r12,
         -sp.Rational(1, 4) * (_r1 * d1 - _r2 * d2) * _Q / _r12,
         sp.Integer(0)]
    g0 = hamiltonian_on(u)
    return {"F": [tuple(de.laurent_terms(v)) for v in F],
            "u": [tuple(de.laurent_terms(v, extra=(_Q,))) for v in u],
            "g0": [tuple(de.laurent_terms(v, extra=(_Q,))) for v in g0]}


def _pad(term):
    return tuple(term) + (0,) * (5 - len(term))


@lru_cache(maxsize=None)
def scalar_terms():
    """The terms of `derive_terms`, read from ed_second_order_terms.json when that file exists
    (`--write-terms` writes it; a slow test checks that a fresh derivation gives the same terms)."""
    if TERMS_FILE.exists():
        stored = json.loads(TERMS_FILE.read_text())["terms"]
        names = {str(v): v for v in (_A, _B, _C, _AL, _BE)}
        return {key: [tuple((sp.sympify(coeff, locals=names), p, q, s, m) for coeff, p, q, s, m in rows)
                      for rows in comps] for key, comps in stored.items()}
    return {key: [tuple(_pad(t) for t in rows) for rows in comps] for key, comps in derive_terms().items()}


def write_terms():
    data = {"label": "ed_second_order.derive_terms: for F, u, g0 and each of the tensors rr, r1, 11: coefficient, "
                     "powers of r1, r2, r12, power of 1/(r1^2 + r2^2); written by ed_second_order.py --write-terms",
            "terms": {key: [[[str(t[0])] + list(_pad(t)[1:]) for t in rows] for rows in comps]
                      for key, comps in derive_terms().items()}}
    TERMS_FILE.write_text(json.dumps(data, indent=1) + "\n")


# ---------------------------------------------------------------------------------------------
# Numerics


@lru_cache(maxsize=None)
def _gram_functions():
    g = gram_in_x()
    return [[sp.lambdify((_X, _r1, _r12), g[i, j], "numpy") for j in range(3)] for i in range(3)]


def gram_values(r1, r2, r12):
    """The 3 x 3 contractions at the points, with x = r . r1 = ((r1 - r2)(r1 + r2) + r12^2)/2."""
    x = 0.5 * ((r1 - r2) * (r1 + r2) + r12**2)
    fn = _gram_functions()
    return [[fn[i][j](x, r1, r12) + 0 * r1 for j in range(3)] for i in range(3)]


def lower(gramv, comps):
    """Covariant components: c_A = sum_B G_AB h_B."""
    return [sum(gramv[i][j] * comps[j] for j in range(3)) for i in range(3)]


def integrals(state, basis, sigma=-1, n=8, rule="log", chunk=20000):
    """b_F and b_g over the D^e basis and the integrals of f:U, g:U, U:U, all divided by 2 pi^2."""
    x = [float(v.mid()) for v in state.x]
    psi = sso.Primitives.of_state(state.basis, x, -1)                  # 2^3S: phi - phi(swapped)
    energy = float(state.energy.mid())
    r1, r2, r12, w = sso.quadrature_rule(rule, n)
    terms = scalar_terms()
    weights = {key: [psi.weights(rows) if rows else None for rows in terms[key]] for key in ("F", "u", "g0")}
    prim = sso.Primitives.of_state([f for _, f in basis], np.ones(len(basis)), sigma)
    direct = np.array([TO_ADAPTED[kind] for kind, _ in basis], float)                 # (N, 3)
    swapped = np.array([TO_ADAPTED[de.SWAPPED[kind]] for kind, _ in basis], float)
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
        g = [g0[k] - energy * u[k] for k in range(3)]
        gv = gram_values(a1, a2, a12)
        cF, cg, cu = lower(gv, F), lower(gv, g), lower(gv, u)
        pv = prim.values(a1, a2, a12)
        p_direct, p_swapped = pv[:, 0::2], pv[:, 1::2]
        for k in range(3):
            wF, wg = w[sl] * cF[k], w[sl] * cg[k]
            bF += direct[:, k] * (p_direct.T @ wF) + sigma * swapped[:, k] * (p_swapped.T @ wF)
            bg += direct[:, k] * (p_direct.T @ wg) + sigma * swapped[:, k] * (p_swapped.T @ wg)
            Fu += float(np.sum(w[sl] * cF[k] * u[k]))
            gu += float(np.sum(w[sl] * cg[k] * u[k]))
            uu += float(np.sum(w[sl] * cu[k] * u[k]))
    scale = 1 / (2 * math.pi**2)
    return {"bF": bF * scale, "bg": bg * scale, "Fu": Fu * scale, "gu": gu * scale, "uu": uu * scale}


def resolvent_forms(S, H, energy, columns, prec=512):
    """[b^T (E S - H)^-1 b for b in columns] in arb, for exact S and H and float vectors: one
    factorization for all columns."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        n, m = len(columns[0]), len(columns)
        bm = flint.arb_mat(n, m, [flint.arb(float(columns[k][i])) for i in range(n) for k in range(m)])
        c = (flint.arb_mat(S) * energy - flint.arb_mat(H)).solve(bm)
        out = []
        for k in range(m):
            total = flint.arb(0)
            for i in range(n):
                total += bm[i, k] * c[i, k]
            out.append(total)
        return out
    finally:
        flint.ctx.prec = old


def second_order(state, omega_d, n=8, rule="log", prec=512, log=print):
    """One row for one S state and one D^e basis size (estimates)."""
    t0 = time.time()
    basis = de.de_basis(omega_d)
    d = integrals(state, basis, n=n, rule=rule)
    t1 = time.time()
    S, T, V, W = de.build_components_de(basis)
    H = T - 2 * V + W
    s = float(state.s.mid())
    plain, smooth = (float(v.mid()) / s for v in resolvent_forms(S, H, state.energy, [d["bF"], d["bF"] - d["bg"]], prec))
    fu, gu = d["Fu"] / s, d["gu"] / s
    weight = float(WEIGHT)
    row = {"omega_S": state.omega, "omega_D": omega_d, "N_D": len(basis), "quadrature_n": n, "rule": rule,
           "weight": str(WEIGHT), "plain": f"{weight * plain:.12f}",
           "transformed": f"{weight * (smooth - 2 * fu + gu):.12f}", "smooth_second_order": f"{weight * smooth:.12f}",
           "X_f": f"{weight * fu:.12f}", "X_g": f"{weight * gu:.12f}", "X_X": f"{weight * d['uu'] / s:.12f}"}
    log(f"  E_D: Omega_S = {state.omega}, Omega_D = {omega_d} (N_D = {len(basis)}), order {n}: "
        f"plain {weight * plain:.9f}, transformed {weight * (smooth - 2 * fu + gu):.9f} "
        f"= {weight * smooth:.9f} - 2 x {weight * fu:.9f} + {weight * gu:.9f}")
    log(f"  ({t1 - t0:.0f} s quadrature, {time.time() - t1:.0f} s matrices and solves)")
    row["seconds"] = round(time.time() - t0)
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omega-s", type=int, default=8)
    ap.add_argument("--omega-d", type=int, nargs="+", default=[2])
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--rule", choices=["symmetric", "log"], default="log")
    ap.add_argument("--out")
    ap.add_argument("--write-terms", action="store_true", help="derive the terms again and store them")
    args = ap.parse_args()
    if args.write_terms:
        write_terms()
        return
    state = solve_state("2^3S", args.omega_s)
    rows = []
    for omega_d in args.omega_d:
        rows.append(second_order(state, omega_d, n=args.n, rule=args.rule))
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps({
                "label": "helium 2^3S: E_D (alpha^6 m), second-order sum over 3D^e states, plain and transformed "
                         "(estimates; each row is reproduced by ed_second_order.py with its omega_S, omega_D, "
                         "quadrature_n and rule)",
                "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
