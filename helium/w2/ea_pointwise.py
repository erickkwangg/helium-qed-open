#!/usr/bin/env python3
"""Task R3 (W2), run 8: H'_A psi as a function of the point, and where the electrons meet.

    python helium/w2/ea_pointwise.py --write-terms            # derive and store the terms (SymPy)
    python helium/w2/ea_pointwise.py --check OMEGA ORDER      # the vector b two ways (estimates)
    python helium/w2/ea_pointwise.py --coalescence OMEGA      # r^2 (H'_A psi) where the electrons meet
    python helium/w2/ea_pointwise.py --singular OMEGA         # what the transformed sums leave at the singular points

Why. `ea_prime.vectors_regularized` (run 5) never forms H'_A psi at a point: for the two terms
with four derivatives it integrates by parts onto the basis function. That is exact, but it ties
the right-hand side to the basis functions (slow, and nothing can be said about the function
itself). Here every term of P06's H'_A (arXiv:physics/0610122v3 eq. (11); PYP21 eq. (13), quoted in
helium/checks/h5/second_order.py),

    H'_A psi = [-(E - V)^2/2 - (Z/4)(r1.grad1/r1^3 + r2.grad2/r2^3) + (1/4) lap1 lap2
                + grad1^i (1/2r)(delta^ij + r^i r^j/r^2) grad2^j] psi,

is derived in SymPy as a differential expression on a primitive r1^a r2^b r12^c exp(-al r1 - be r2)
(`derive_terms`; Cartesian derivatives with the chain rule, then reduced to r1, r2, r12), and
evaluated with spin_second_order.Primitives. No delta function is lost for a triplet state: psi
vanishes where the electrons meet, and at a nucleus lap1 psi ~ 1/r1 is hit by lap2 only.

What it is for (NOTES.md 14c): (i) a check of run 5's vector b by a second route; (ii) the
behaviour of H'_A psi where the electrons meet, which decides how fast the second-order part of
E'_A converges; (iii) the base of a faster E'_A code with its own basis for the perturbed function.
Also here (NOTES.md 14e): `third_term`, the function U3 that removes what the two terms of Q leave at
each nucleus, and (H - E) U3, at a point; the last column of --singular shows what is left with it.
It is tested at points only and is not yet used in any sum.
Everything here is an **estimate** (double-precision quadrature).
"""

import json
import math
import pathlib
import sys
from functools import lru_cache

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
sys.path.insert(0, str(HERE.parents[0] / "checks" / "h5"))
import pe_states as pe  # noqa: E402
import spin_second_order as sso  # noqa: E402
from pstate import _monomial_terms, _r1, _r2, _r12  # noqa: E402

Z = 2
_A, _B, _C, _AL, _BE = sso._A, sso._B, sso._C, sso._AL, sso._BE
TERMS_FILE = HERE / "ea_pointwise_terms.json"
PIECES = ("lap1", "lap2", "lap1lap2", "oo", "rad", "rad1", "rad2", "rel1", "rel2")


def generic_operators():
    """{name: {(n1, n2, n12): coefficient}}: each operator acting on an unspecified s(r1, r2, r12) is
    sum coefficient d^n1/dr1^n1 d^n2/dr2^n2 d^n12/dr12^n12 s, with coefficients rational in r1, r2, r12.
    lap1, lap2: the two Laplacians; oo: grad1^i (1/2r)(delta^ij + r^i r^j/r^2) grad2^j;
    rad1 = (r1hat . grad1)/r1, rad2 likewise (so that r1.grad1/r1^3 = rad1/r1); rel1 = rhat . grad1 and
    rel2 = rhat . grad2 with r = r1 - r2 (for the commutator of H with mu/r12, NOTES.md 14c)."""
    s = sp.Function("s")(_r1, _r2, _r12)
    v1, v2, _ = pe._vectors()
    rel = v1 - v2
    d = sso._d
    exprs = {
        "lap1": sum(d(d(s, 1, k), 1, k) for k in range(3)),
        "lap2": sum(d(d(s, 2, k), 2, k) for k in range(3)),
        "oo": sum(d((sp.KroneckerDelta(i, j) + rel[i] * rel[j] / _r12**2) / (2 * _r12) * d(s, 2, j), 1, i)
                  for i in range(3) for j in range(3)),
        "rad1": sum(v1[k] * d(s, 1, k) for k in range(3)) / _r1**2,
        "rad2": sum(v2[k] * d(s, 2, k) for k in range(3)) / _r2**2,
        "rel1": sum(rel[k] * d(s, 1, k) for k in range(3)) / _r12,           # rhat . grad1
        "rel2": sum(rel[k] * d(s, 2, k) for k in range(3)) / _r12,
    }
    out = {}
    for name, expr in exprs.items():
        expr = sp.expand(expr)
        atoms = sorted(expr.atoms(sp.Derivative), key=str) + [s]
        symbols = {}
        for atom in atoms:
            counts = {v: 0 for v in (_r1, _r2, _r12)}
            if isinstance(atom, sp.Derivative):
                for v, n in atom.variable_count:
                    counts[v] += n
            symbols[atom] = (sp.Dummy(), (counts[_r1], counts[_r2], counts[_r12]))
        reduced = sp.expand(pe._in_frame(expr.xreplace({atom: sym for atom, (sym, _) in symbols.items()})))
        out[name] = {}
        for atom, (sym, counts) in symbols.items():
            coeff = sp.cancel(sp.together(reduced.coeff(sym)))
            if coeff != 0:
                out[name][counts] = coeff
        if sp.expand(reduced - sum(c * symbols[a][0] for a in atoms for k, c in out[name].items() if symbols[a][1] == k)) != 0:
            raise ValueError(f"{name}: not linear in the derivatives of s")
    return out


def _derivative(w, counts):
    """(d^n1 d^n2 d^n12 of w phi)/phi for a rational w(r1, r2, r12), phi = r1^a r2^b r12^c exp(-al r1 - be r2)."""
    n1, n2, n12 = counts
    for _ in range(n1):
        w = sp.diff(w, _r1) + (_A / _r1 - _AL) * w
    for _ in range(n2):
        w = sp.diff(w, _r2) + (_B / _r2 - _BE) * w
    for _ in range(n12):
        w = sp.diff(w, _r12) + _C / _r12 * w
    return w


def apply(operator, w=sp.Integer(1)):
    """(operator (w phi))/phi for one entry of `generic_operators`."""
    return sp.expand(sum(coeff * _derivative(w, counts) for counts, coeff in operator.items()))


def derive_terms():
    """{piece: ((coefficient, p, q, s, 0), ...)}: (piece of H'_A acting on phi)/phi as a Laurent
    polynomial in r1, r2, r12 with coefficients polynomial in a, b, c, al, be."""
    ops = generic_operators()
    lap2 = apply(ops["lap2"])
    exprs = {"lap1": apply(ops["lap1"]), "lap2": lap2, "lap1lap2": apply(ops["lap1"], lap2), "oo": apply(ops["oo"]),
             "rad1": apply(ops["rad1"]), "rad2": apply(ops["rad2"]), "rel1": apply(ops["rel1"]), "rel2": apply(ops["rel2"])}
    exprs["rad"] = sp.expand(exprs["rad1"] / _r1 + exprs["rad2"] / _r2)
    return {name: sso._with_d(_monomial_terms(expr)) for name, expr in exprs.items()}


@lru_cache(maxsize=None)
def terms():
    """The terms of `derive_terms`, from ea_pointwise_terms.json when it exists (a test derives them again)."""
    if TERMS_FILE.exists():
        stored = json.loads(TERMS_FILE.read_text())["terms"]
        names = {str(v): v for v in (_A, _B, _C, _AL, _BE)}
        return {key: tuple((sp.sympify(coeff, locals=names), p, q, s, m) for coeff, p, q, s, m in rows)
                for key, rows in stored.items()}
    return derive_terms()


def write_terms():
    data = {"label": "ea_pointwise.derive_terms: (piece of H'_A acting on a primitive)/primitive; coefficient, powers "
                     "of r1, r2, r12, and 0; written by ea_pointwise.py --write-terms",
            "terms": {key: [[str(coeff), p, q, s, m] for coeff, p, q, s, m in rows] for key, rows in derive_terms().items()}}
    TERMS_FILE.write_text(json.dumps(data, indent=1) + "\n")


class PointwiseState:
    """psi and the pieces of H'_A psi of a 2^3S state at given points (double precision)."""

    def __init__(self, state):
        self.energy = float(state.energy.mid())
        self.psi = sso.Primitives.of_state(state.basis, [float(v.mid()) for v in state.x], -1)
        self.w = {name: self.psi.weights(rows) for name, rows in terms().items()}

    def fields(self, r1, r2, r12):
        """{'psi', 'lap1', 'lap2', 'lap1lap2', 'oo', 'rad', 'rad1', 'rad2', 'HA'} at the points."""
        vals = self.psi.values(r1, r2, r12)
        out = {name: sso.Primitives.combine(vals, *w, r1, r2, r12) for name, w in self.w.items()}
        out["psi"] = vals @ self.psi.x
        V = -Z / r1 - Z / r2 + 1 / r12
        out["HA"] = -0.5 * (self.energy - V) ** 2 * out["psi"] - (Z / 4) * out["rad"] + 0.25 * out["lap1lap2"] + out["oo"]
        return out


def vector_b(state, n=6, rule="log", chunk=20000):
    """b_n = <Phi_n|H'_A psi>/(2 pi^2) with H'_A psi formed at every point (no integration by parts)."""
    pw = PointwiseState(state)
    basis = sso.Primitives.of_state(state.basis, np.ones(len(state.basis)), -1)
    r1, r2, r12, w = sso.quadrature_rule(rule, n)
    b = np.zeros(len(state.basis))
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        f = pw.fields(r1[sl], r2[sl], r12[sl])
        pv = basis.values(r1[sl], r2[sl], r12[sl])
        b += (pv[:, 0::2] - pv[:, 1::2]).T @ (w[sl] * f["HA"])
    return b / (2 * math.pi**2)


def coalescence(state, radii=(1e-1, 1e-2, 1e-3, 1e-4), centre=1.3, cosines=(1.0, 0.5, 0.0, -0.7)):
    """Rows (cos, r, r^2 H'_A psi, r^2 lap1lap2 psi / 4, psi/r): the two electrons at distance r, their
    midpoint at distance `centre` from the nucleus, cos the cosine between r and the midpoint's direction."""
    pw = PointwiseState(state)
    rows = []
    for c in cosines:
        for r in radii:
            r1 = math.sqrt(centre**2 + r**2 / 4 + centre * r * c)
            r2 = math.sqrt(centre**2 + r**2 / 4 - centre * r * c)
            f = pw.fields(np.array([r1]), np.array([r2]), np.array([r]))
            rows.append({"cos": c, "r": r, "r2_HA_psi": float(r**2 * f["HA"][0]),
                         "r2_quarter_lap1lap2_psi": float(r**2 * 0.25 * f["lap1lap2"][0]), "psi_over_r": float(f["psi"][0] / r)})
    return rows


def remainder(pw, e4, r1, r2, r12, mu=0.0):
    """f - g at one point: f = (H'_A - <H'_A>) psi with <H'_A> = e4, and g = [H, Q] psi for
    Q = (Z^2/2)(ln r1 + ln r2) + mu/r12 (the right-hand side of the transformed sums, NOTES.md 11c, 14c)."""
    f = pw.fields(np.array([r1]), np.array([r2]), np.array([r12]))
    lam = Z**2 / 2
    g = (-(lam / 2) * (1 / r1**2 + 1 / r2**2) * f["psi"] - lam * (f["rad1"] + f["rad2"])
         + mu * (f["rel1"] - f["rel2"]) / r12**2)
    return float(f["HA"][0] - e4 * f["psi"][0] - g[0])


@lru_cache(maxsize=1)
def third_term_terms():
    """The third term of NOTES.md 14e on one primitive (SymPy): w = (r1hat . grad1 + r2hat . grad2) of the
    primitive, and H w with H = -(lap1 + lap2)/2 - Z/r1 - Z/r2 + 1/r12; both as lists of monomial terms."""
    ops = generic_operators()
    w = sp.expand(_r1 * apply(ops["rad1"]) + _r2 * apply(ops["rad2"]))
    hw = sp.expand(-(apply(ops["lap1"], w) + apply(ops["lap2"], w)) / 2
                   + (-sp.Integer(Z) / _r1 - sp.Integer(Z) / _r2 + 1 / _r12) * w)
    return sso._with_d(_monomial_terms(w)), sso._with_d(_monomial_terms(hw))


def third_term(pw, r1, r2, r12):
    """(U3, g3) at one point: U3 = -(Z/4)(r1hat . grad1 + r2hat . grad2) psi and g3 = (H - E) U3. U3 is not of
    the form Q psi; it is meant for the identity of NOTES.md 12c (any U). Tested at points only (14e)."""
    if not hasattr(pw, "w3"):
        pw.w3 = tuple(pw.psi.weights(rows) for rows in third_term_terms())
    a = (np.array([r1]), np.array([r2]), np.array([r12]))
    vals = pw.psi.values(*a)
    u = float(sso.Primitives.combine(vals, *pw.w3[0], *a)[0])
    hu = float(sso.Primitives.combine(vals, *pw.w3[1], *a)[0])
    return -(Z / 4) * u, -(Z / 4) * (hu - pw.energy * u)


def singular_rows(state, mu=-0.25, radii=(1e-2, 1e-3, 1e-4), r2=2.0, centre=1.3, cosines=(1.0, 0.0, -1.0)):
    """What is left of f - g at the two kinds of singular points (NOTES.md 14e), as rows
    (where, cos, distance, distance^2 x (f - g) with Q's logarithms only, the same with mu/r12 too,
    and the same with g3 of `third_term` taken off as well).
    'nucleus': electron 1 at distance r1 from the nucleus, electron 2 at r2, cos = r1hat . r2hat.
    'electrons': the electrons at distance r, their midpoint at `centre`, cos as in `coalescence`."""
    pw = PointwiseState(state)
    e4 = float(json.loads((HERE / "eq_23S.json").read_text())["values"]["E4"])
    rows = []
    for c in cosines:
        for d in radii:
            r12 = math.sqrt(d * d + r2 * r2 - 2 * d * r2 * c)
            rows.append({"where": "nucleus", "cos": c, "distance": d,
                         "d2_remainder_logs": d * d * remainder(pw, e4, d, r2, r12),
                         "d2_remainder_logs_and_ee": d * d * remainder(pw, e4, d, r2, r12, mu),
                         "d2_remainder_all_three": d * d * (remainder(pw, e4, d, r2, r12, mu)
                                                            - third_term(pw, d, r2, r12)[1])})
    for c in cosines:
        for d in radii:
            r1 = math.sqrt(centre**2 + d * d / 4 + centre * d * c)
            rr2 = math.sqrt(centre**2 + d * d / 4 - centre * d * c)
            rows.append({"where": "electrons", "cos": c, "distance": d,
                         "d2_remainder_logs": d * d * remainder(pw, e4, r1, rr2, d),
                         "d2_remainder_logs_and_ee": d * d * remainder(pw, e4, r1, rr2, d, mu),
                         "d2_remainder_all_three": d * d * (remainder(pw, e4, r1, rr2, d, mu)
                                                            - third_term(pw, r1, rr2, d)[1])})
    return rows


def main():
    from states import solve_state

    if sys.argv[1] == "--write-terms":
        write_terms()
        print({k: len(v) for k, v in terms().items()})
    elif sys.argv[1] == "--check":
        import ea_prime as ea

        omega, n = int(sys.argv[2]), int(sys.argv[3])
        st = solve_state("2^3S", omega)
        b_parts, *_ = ea.vectors_regularized(st, st.energy.mid(), n=n, rule="log")
        b_point = vector_b(st, n=n)
        print(json.dumps({"omega": omega, "quadrature_n": n, "max_abs_b": float(np.max(np.abs(b_parts))),
                          "max_abs_difference": float(np.max(np.abs(b_point - b_parts)))}))
    elif sys.argv[1] == "--coalescence":
        st = solve_state("2^3S", int(sys.argv[2]))
        for row in coalescence(st):
            print(json.dumps(row))
    elif sys.argv[1] == "--singular":
        st = solve_state("2^3S", int(sys.argv[2]))
        for row in singular_rows(st):
            print(json.dumps(row))


if __name__ == "__main__":
    main()
