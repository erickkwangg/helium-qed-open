#!/usr/bin/env python3
"""Task R3 (W2): the spin-dependent second-order terms E_B and E_C of helium 2^3S (m alpha^6).

    python helium/w2/spin_second_order.py --omega-s 8 --omega-p 4 6 8 --n 8 --out FILE.json

Source: P06 = arXiv:physics/0610122v3 (h6hel.tex). Its unnumbered equations after eq. (11) define

    H_B = [Z/4 (r1/r1^3 x p1 + r2/r2^3 x p2) - 3/4 r/r^3 x (p1 - p2)] . (sigma1 + sigma2)/2 = Q_B . s
    H_C = [Z/4 (r1/r1^3 x p1 - r2/r2^3 x p2) + 1/4 r/r^3 x (p1 + p2)] . (sigma1 - sigma2)/2 = Q_C . (sigma1 - sigma2)/2

(r = r1 - r2), and the equation before Table II gives, for 2^3S_1,

    E_B = (2/3) <Q_B^j (E - H)^-1 Q_B^j>,   E_C = (1/3) <Q_C^j (E - H)^-1 Q_C^j>

(these are the rows E_B and E_C of Table II: with E_Q, E'_A, E_D and 4 they add up to its
subtotal). The spin weights 2/3 and 1/3 are checked with explicit spin matrices in the tests.

Reduction (derived by `scalar_terms` in SymPy, not by hand). On an S function psi(r1, r2, r12),
p1 psi = -i grad1 psi, and every term of Q psi is parallel to n = r1 x r2:

    Q_B psi = i n F_B[psi],   Q_C psi = i n F_C[psi],

with F linear in the first derivatives of psi. n F_B[psi] is antisymmetric under exchange (a
3P^e function, sigma = +1 in pe_states.py) and n F_C[psi] symmetric (1P^e, sigma = -1). So

    <Q^j G Q^j> = sum_j <n^j F|(E - H)^-1|n^j F>,

a second-order sum over P^e states, which is negative (2^3S lies below every P^e state).

Plain sum: the perturbed function is expanded in the P^e basis {Phi_n} of pe_states.py:
b_n = sum_j <Phi_n^j|n^j F>/(2 pi^2) by quadrature, c solves (E S - H) c = b in arb, and the sum
is b.c/s with s = <psi|psi>/(2 pi^2). It lies above the exact value and falls as the basis grows.

Why the plain sum converges slowly, and the transformed sum (the idea of NOTES.md 11c, applied
here). Near a nucleus n F ~ (direction-dependent)/r1^2, so the perturbed function tends to a
direction-dependent constant there (like n/r1); for E_B the same happens where the electrons
meet. Powers of r1 and r12 times n cannot describe that. Take any explicit function U = i n u and
g = (H - E)(n u). Then, for any psi (G g = -U holds exactly, because g is computed from U),

    <f|G|f> = <f - g|G|f - g> - 2 <f|U> + <g|U>,      f = n F,

and the last two terms are quadratures (integrals of n.n F u and n.n g u). u is chosen so that
n (F - g) has no 1/r1^3, 1/r2^3 or 1/r^3 term in its scalar factor, and so that n u itself is
regular wherever it is not needed (`scalar_terms`):

    u = (nuclear part of F with 1/r1^3 -> 1/r1, 1/r2^3 -> 1/r2)
        + [E_B only] (3/4) (r1 dpsi/dr1 - r2 dpsi/dr2) / (r (r1^2 + r2^2)).

The first part is (Z/4)(L1/r1 +- L2/r2) psi: -(1/2) lap1 of (direction-dependent constant) gives
its 1/r1^2. The second part tends to (3/8)(1/r)(psi_1/r1 - psi_2/r2) where the electrons meet
(the kinetic energy of the relative motion is -lap_r), and the factor 2 r1^2/(r1^2 + r2^2), which
is 1 there, keeps n u regular at both nuclei. (A first choice without that factor made n u a
direction-dependent constant at the nuclei with a large coefficient, and the transformed sum
converged more slowly than the plain one: NOTES.md 12c.) For E_C the scalar factor of the
electron-electron term is only 1/r^2 for an antisymmetric psi, so it is left alone.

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
import pe_states as pe  # noqa: E402
import quadrature as qd  # noqa: E402
from pstate import _monomial_terms, _r1, _r2, _r12  # noqa: E402
from states import solve_state  # noqa: E402

Z = sp.Integer(2)
_A, _B, _C, _AL, _BE = sp.symbols("a b c al be")
_E = sp.Symbol("E")

# (factor of the nuclear terms, sign of the electron-2 term, factor of the r x (p1 -+ p2) term);
# transcribed from P06, the two equations after eq. (11)
OPERATORS = {
    "B": {"nuclear": Z / 4, "sign2": 1, "ee": sp.Rational(-3, 4), "sigma": 1, "weight": sp.Rational(2, 3), "ee_transform": True},
    "C": {"nuclear": Z / 4, "sign2": -1, "ee": sp.Rational(1, 4), "sigma": -1, "weight": sp.Rational(1, 3), "ee_transform": False},
}


def _vector_on_primitive(spec, power_n, power_e, ee_factor):
    """The real vector V with (operator) phi = -i V phi, for
    operator = nuclear (r1/r1^pn x p1 + sign2 r2/r2^pn x p2) + ee r/r^pe x (p1 - sign2 p2)."""
    v1, v2, _ = pe._vectors()
    g1, g2 = pe._log_gradients(_A, _B, _C, _AL, _BE)
    rel = v1 - v2
    return (spec["nuclear"] * (v1.cross(g1) / _r1**power_n + spec["sign2"] * v2.cross(g2) / _r2**power_n)
            + ee_factor * rel.cross(g1 - spec["sign2"] * g2) / _r12**power_e)


def _scalar_along_n(vec):
    """F with -i vec = i n F, that is F = -(vec . n)/(n . n), after checking that vec is parallel to n."""
    _, _, n = pe._vectors()
    cross = vec.cross(n)
    if any(sp.simplify(comp.subs(pe._FRAME)) != 0 for comp in cross):
        raise ValueError("the vector is not parallel to r1 x r2")
    return sp.expand(sp.cancel(-pe._in_frame(vec.dot(n)) / pe._in_frame(n.dot(n))))


def _d(expr, electron, k):
    """Cartesian derivative of an expression in the Cartesian symbols and in r1, r2, r12 (chain rule:
    grad1 r1 = r1/|r1|, grad1 r12 = (r1 - r2)/r12, grad2 r2 = r2/|r2|, grad2 r12 = -(r1 - r2)/r12)."""
    v1, v2, _ = pe._vectors()
    rel = v1[k] - v2[k]
    if electron == 1:
        return sp.diff(expr, pe._X1[k]) + sp.diff(expr, _r1) * v1[k] / _r1 + sp.diff(expr, _r12) * rel / _r12
    return sp.diff(expr, pe._X2[k]) + sp.diff(expr, _r2) * v2[k] / _r2 - sp.diff(expr, _r12) * rel / _r12


def reduced_hamiltonian(scalar):
    """h with H (n s) = n h for a scalar s(r1, r2, r12): h = [n . H(n s)]/(n . n), H = -(lap1 + lap2)/2
    - Z/r1 - Z/r2 + 1/r12. The Laplacians are taken component by component in Cartesian
    coordinates with the chain rule of `_d`."""
    _, _, n = pe._vectors()
    total = sp.Integer(0)
    for j in range(3):
        comp = n[j] * scalar
        lap = sum(_d(_d(comp, e, k), e, k) for e in (1, 2) for k in range(3))
        total += n[j] * (-lap / 2)
    kinetic = pe._in_frame(sp.expand(total)) / pe._in_frame(n.dot(n))
    return sp.cancel(sp.together(kinetic)) + (-Z / _r1 - Z / _r2 + 1 / _r12) * scalar


def _with_d(terms, m=0):
    return tuple((coeff, p, q, s, m) for coeff, p, q, s in terms)


def _split_with_d(expr):
    """Terms (coefficient, p, q, s, m) of coefficient r1^p r2^q r12^s / (r1^2 + r2^2)^m for a rational
    function whose denominator is a monomial times a power of r1^2 + r2^2."""
    num, den = sp.fraction(sp.together(expr))
    den, m = sp.expand(den), 0
    while True:
        quotient, remainder = sp.div(den, _r1**2 + _r2**2, _r1, _r2)
        if remainder != 0:
            break
        den, m = sp.expand(quotient), m + 1
    return _with_d(_monomial_terms(sp.expand(sp.expand(num) / den)), m)


TERMS_FILE = HERE / "spin_second_order_terms.json"


@lru_cache(maxsize=None)
def scalar_terms(name):
    """The terms of `derive_scalar_terms`, read from spin_second_order_terms.json when that file
    exists (the derivation takes about a minute per operator; `--write-terms` writes the file, and
    a slow test checks that a fresh derivation gives the same terms)."""
    if TERMS_FILE.exists():
        stored = json.loads(TERMS_FILE.read_text())["terms"][name]
        names = {str(v): v for v in (_A, _B, _C, _AL, _BE)}
        return {key: tuple((sp.sympify(coeff, locals=names), p, q, s, m) for coeff, p, q, s, m in rows)
                for key, rows in stored.items()}
    return derive_scalar_terms(name)


def write_terms():
    data = {"label": "spin_second_order.derive_scalar_terms for 'B' and 'C': coefficient, powers of r1, r2, "
                     "r12, power of 1/(r1^2 + r2^2); written by spin_second_order.py --write-terms",
            "terms": {name: {key: [[str(coeff), p, q, s, m] for coeff, p, q, s, m in rows]
                             for key, rows in derive_scalar_terms(name).items()} for name in OPERATORS}}
    TERMS_FILE.write_text(json.dumps(data, indent=1) + "\n")


def derive_scalar_terms(name):
    """For operator 'B' or 'C' and a primitive phi = r1^a r2^b r12^c exp(-al r1 - be r2): F/phi, u/phi
    and g0/phi with (H - E)(n u phi) = n (g0 - E u) phi, each as a tuple of (coefficient, p, q, s, m):
    coefficient r1^p r2^q r12^s / (r1^2 + r2^2)^m, coefficients polynomial in a, b, c, al, be."""
    spec = OPERATORS[name]
    phi = _r1**_A * _r2**_B * _r12**_C * sp.exp(-_AL * _r1 - _BE * _r2)
    F = _scalar_along_n(_vector_on_primitive(spec, 3, 3, spec["ee"]))
    u_nuc = _scalar_along_n(_vector_on_primitive(spec, 1, 1, 0))
    g_nuc = sp.expand(sp.cancel(sp.simplify(reduced_hamiltonian(u_nuc * phi) / phi)))
    out = {"F": _with_d(_monomial_terms(F)), "u": _with_d(_monomial_terms(u_nuc)),
           "g0": _with_d(_monomial_terms(g_nuc))}
    if spec["ee_transform"]:
        d1, d2 = _A / _r1 - _AL, _B / _r2 - _BE                     # (d phi/d r1)/phi, (d phi/d r2)/phi
        u_ee = -spec["ee"] * (_r1 * d1 - spec["sign2"] * _r2 * d2) / (_r12 * (_r1**2 + _r2**2))
        g_ee = sp.simplify(reduced_hamiltonian(u_ee * phi) / phi)
        out["u"] += _split_with_d(u_ee)
        out["g0"] += _split_with_d(g_ee)
    return out


# ---------------------------------------------------------------------------------------------
# Numerics


class Primitives:
    """Values of many primitives at many points, and of linear differential expressions in them."""

    def __init__(self, params, coeffs):
        """params: array (M, 5) of a, b, c, alpha, beta; coeffs: array (M,) of coefficients."""
        self.p = np.asarray(params, float)
        self.x = np.asarray(coeffs, float)
        self.ia, self.ib, self.ic = (self.p[:, k].astype(int) for k in range(3))
        self.pairs, self.ie = np.unique(self.p[:, 3:], axis=0, return_inverse=True)
        self.ie = self.ie.reshape(-1)

    @classmethod
    def of_state(cls, basis, x, sigma):
        """phi_f + sigma phi_f(swapped) for every basis function f, with coefficients x."""
        rows, co = [], []
        for f, v in zip(basis, x):
            rows.append((f.a, f.b, f.c, float(f.alpha), float(f.beta)))
            rows.append((f.b, f.a, f.c, float(f.beta), float(f.alpha)))
            co += [v, sigma * v]
        return cls(rows, co)

    def values(self, r1, r2, r12):
        """Matrix (points, M) of the primitives."""
        top = int(max(self.ia.max(), self.ib.max(), self.ic.max()))
        k = np.arange(top + 1)
        p1, p2, p12 = r1[:, None] ** k, r2[:, None] ** k, r12[:, None] ** k
        ex = np.exp(-np.outer(r1, self.pairs[:, 0]) - np.outer(r2, self.pairs[:, 1]))
        return p1[:, self.ia] * p2[:, self.ib] * p12[:, self.ic] * ex[:, self.ie]

    def weights(self, terms):
        """(matrix (M, K) of coefficient x term coefficient, powers (K, 3)) for a tuple of terms."""
        cols = []
        for coeff, *_ in terms:
            fn = sp.lambdify((_A, _B, _C, _AL, _BE), coeff, "numpy")
            cols.append(self.x * (np.zeros(len(self.x)) + fn(*(self.p[:, k] for k in range(5)))))
        return np.array(cols).T, np.array([t[1:] for t in terms], float)

    @staticmethod
    def combine(values, weights, powers, r1, r2, r12):
        """sum over primitives and terms: the function at the points."""
        mono = (r1[:, None] ** powers[:, 0] * r2[:, None] ** powers[:, 1] * r12[:, None] ** powers[:, 2]
                / (r1**2 + r2**2)[:, None] ** powers[:, 3])
        return np.einsum("nk,nk->n", values @ weights, mono)


def n_squared(r1, r2, r12):
    """n . n = r1^2 r2^2 - (r1 . r2)^2, in the factored (Heron) form, which keeps it accurate."""
    return 0.25 * ((r1 + r2) ** 2 - r12**2) * (r12**2 - (r1 - r2) ** 2)


def pe_basis(omega, sigma, sets=None):
    sets = sets or [("5/2", "4/5"), ("4", "4")]
    basis = []
    for alpha, beta in sets:
        basis += pe.pe_set(omega, alpha, beta, sigma)
    return basis


def quadrature_rule(rule, n):
    if rule == "log":
        import ea_prime
        return ea_prime.log_rule(n)
    r1, r2, r, w, *_ = qd.symmetric_rule(n)
    return r1, r2, r, w


def integrals(state, bases, n=8, rule="log", chunk=20000):
    """For each operator name in `bases` ({name: P^e basis}): the vectors b_F and b_g over the basis
    and the integrals of n.n F u and n.n g u, all divided by 2 pi^2."""
    x = [float(v.mid()) for v in state.x]
    psi = Primitives.of_state(state.basis, x, -1)                      # 2^3S: phi - phi(swapped)
    energy = float(state.energy.mid())
    r1, r2, r12, w = quadrature_rule(rule, n)
    prep = {}
    for name, basis in bases.items():
        terms = scalar_terms(name)
        sigma = OPERATORS[name]["sigma"]
        prep[name] = {"w": {k: psi.weights(terms[k]) for k in ("F", "u", "g0")},
                      "basis": Primitives.of_state(basis, np.ones(len(basis)), sigma), "sigma": sigma,
                      "bF": np.zeros(len(basis)), "bg": np.zeros(len(basis)), "Fu": 0.0, "gu": 0.0, "uu": 0.0}
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a12 = r1[sl], r2[sl], r12[sl]
        vals = psi.values(a1, a2, a12)
        wn = w[sl] * n_squared(a1, a2, a12)
        for name, d in prep.items():
            F, u, g0 = (Primitives.combine(vals, *d["w"][k], a1, a2, a12) for k in ("F", "u", "g0"))
            g = g0 - energy * u
            pv = d["basis"].values(a1, a2, a12)
            pv = pv[:, 0::2] + d["sigma"] * pv[:, 1::2]                   # phi + sigma phi(swapped)
            d["bF"] += pv.T @ (wn * F)
            d["bg"] += pv.T @ (wn * g)
            d["Fu"] += float(np.sum(wn * F * u))
            d["gu"] += float(np.sum(wn * g * u))
            d["uu"] += float(np.sum(wn * u * u))
    scale = 1 / (2 * math.pi**2)
    return {name: {k: d[k] * scale for k in ("bF", "bg", "Fu", "gu", "uu")} for name, d in prep.items()}


def resolvent_form(S, H, energy, b, prec=512):
    """b^T (E S - H)^-1 b in arb, for exact S and H and a float vector b."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        bm = flint.arb_mat([[flint.arb(float(v))] for v in b])
        c = (flint.arb_mat(S) * energy - flint.arb_mat(H)).solve(bm)
        return (bm.transpose() * c)[0, 0]
    finally:
        flint.ctx.prec = old


def second_order(state, omega_p, n=8, rule="log", names=("B", "C"), prec=512, log=print):
    """Rows {name: {...}} for one S state and one P^e basis size (estimates)."""
    t0 = time.time()
    bases = {name: pe_basis(omega_p, OPERATORS[name]["sigma"]) for name in names}
    ints = integrals(state, bases, n=n, rule=rule)
    t1 = time.time()
    s = float(state.s.mid())
    rows = {}
    for name in names:
        spec = OPERATORS[name]
        S, T, V, W = pe.build_components_pe(bases[name], spec["sigma"])
        H = T - 2 * V + W
        d = ints[name]
        plain = float(resolvent_form(S, H, state.energy, d["bF"], prec).mid()) / s
        smooth = float(resolvent_form(S, H, state.energy, d["bF"] - d["bg"], prec).mid()) / s
        fu, gu = d["Fu"] / s, d["gu"] / s
        weight = float(spec["weight"])
        rows[name] = {"omega_S": state.omega, "omega_P": omega_p, "N_P": len(bases[name]), "quadrature_n": n,
                      "rule": rule, "weight": str(spec["weight"]),
                      "plain": f"{weight * plain:.12f}", "transformed": f"{weight * (smooth - 2 * fu + gu):.12f}",
                      "smooth_second_order": f"{weight * smooth:.12f}", "X_f": f"{weight * fu:.12f}",
                      "X_g": f"{weight * gu:.12f}", "X_X": f"{weight * d['uu'] / s:.12f}"}
        log(f"  E_{name}: Omega_S = {state.omega}, Omega_P = {omega_p} (N_P = {len(bases[name])}), order {n}: "
            f"plain {weight * plain:.9f}, transformed {weight * (smooth - 2 * fu + gu):.9f} "
            f"= {weight * smooth:.9f} - 2 x {weight * fu:.9f} + {weight * gu:.9f}")
    log(f"  ({t1 - t0:.0f} s quadrature, {time.time() - t1:.0f} s matrices and solves)")
    for row in rows.values():
        row["seconds"] = round(time.time() - t0)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omega-s", type=int, default=8)
    ap.add_argument("--omega-p", type=int, nargs="+", default=[4])
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--rule", choices=["symmetric", "log"], default="log")
    ap.add_argument("--names", nargs="+", default=["B", "C"])
    ap.add_argument("--out")
    ap.add_argument("--write-terms", action="store_true", help="derive the terms again and store them")
    args = ap.parse_args()
    if args.write_terms:
        write_terms()
        return
    state = solve_state("2^3S", args.omega_s)
    rows = []
    for omega_p in args.omega_p:
        rows.append(second_order(state, omega_p, n=args.n, rule=args.rule, names=tuple(args.names)))
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps({
                "label": "helium 2^3S: E_B and E_C (alpha^6 m), second-order sums over P^e states, plain and "
                         "transformed (estimates; each row is reproduced by spin_second_order.py with its "
                         "omega_S, omega_P, quadrature_n and rule)",
                "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
