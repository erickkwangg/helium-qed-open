"""H2: floating-point check of hydrogenic_lo.py's exact leading-order values (estimate, not proof).

An independent numerical route for the multiplicative operators: product Gauss-Legendre
quadrature over r1, r2 and the interelectronic distance r, with no symbolic integration. The
r integral at fixed r1, r2 runs from d = |r1 - r2| to r1 + r2 with the substitution
r = d (s/d)^v (v in [0, 1]), which resolves the 1/r^2 peak of the Q18 and Q62 kernels at r = d.
r1 and r2 use composite Gauss-Legendre panels on [0, 60] (the densities decay at least as
exp(-r)), with r2 split at r1. It shares only the radial functions and the density formula with
hydrogenic_lo.py; those are checked there by the normalization, <1/r12> by two routes, and the
closed forms of <1/r1^2>, <1/(r1 r2)>, <1/r1>.

Run from the repository root:  python helium/derivation/c1-coefficient/check_lo_numeric.py
"""

import pathlib
import sys

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hydrogenic_lo as h  # noqa: E402

PANELS = [0.0, 0.25, 1.0, 2.5, 5.0, 10.0, 20.0, 35.0, 60.0]


def _gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def _panel_nodes(edges, n):
    x, w = _gl(n)
    nodes, weights = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        nodes.append(a + (b - a) * x)
        weights.append((b - a) * w)
    return np.concatenate(nodes), np.concatenate(weights)


def _numeric_density(state):
    expr = h.bracket(state)
    return sp.lambdify((h.r1, h.r2, h.r), expr, "numpy")


def numeric_expect(state, op, n_radial=24, n_r=48):
    """(1/4) int r1 r2 r * bracket * op over the triangle, by product quadrature."""
    rho = _numeric_density(state)
    f = sp.lambdify((h.r1, h.r2, h.r), op, "numpy")
    x1, w1 = _panel_nodes(PANELS, n_radial)
    xv, wv = _gl(n_r)
    total = 0.0
    for a, wa in zip(x1, w1):
        # r2 on [0, a] and [a, 60] (split at r1 = a)
        edges = sorted(set([0.0, a] + [p for p in PANELS if p > a]))
        x2, w2 = _panel_nodes(edges, n_radial)
        d = np.abs(a - x2)
        smax = a + x2
        d = np.maximum(d, 1e-300)
        ratio = smax / d
        lr = np.log(ratio)
        rr = d[:, None] * ratio[:, None] ** xv[None, :]
        jac = rr * lr[:, None]
        aa = np.full_like(rr, a)
        bb = np.broadcast_to(x2[:, None], rr.shape)
        integrand = aa * bb * rr * rho(aa, bb, rr) * f(aa, bb, rr) * jac
        total += wa * np.sum(w2[:, None] * wv[None, :] * integrand)
    return total / 4


def main():
    names = ["norm", "Q7", "Q13", "Q14", "Q16", "Q18", "Q62"]
    print("H2 check: exact leading-order values (hydrogenic_lo.py) against product quadrature (estimate)")
    print(f"{'state':6s} {'Q':5s} {'exact':>24s} {'quadrature (24/48)':>24s} {'quadrature (32/64)':>24s} {'max |diff|':>10s}")
    worst = 0.0
    for state in ("S", "P"):
        for name in names:
            op, _ = h.MULTIPLICATIVE[name]
            exact = float(sp.N(h.expect(state, op), 30))
            q1 = numeric_expect(state, op, 24, 48)
            q2 = numeric_expect(state, op, 32, 64)
            diff = max(abs(q1 - exact), abs(q2 - exact))
            worst = max(worst, diff)
            label = "2^3S" if state == "S" else "2^3P"
            print(f"{label:6s} {name:5s} {exact:24.16e} {q1:24.16e} {q2:24.16e} {diff:10.1e}")
    print(f"largest absolute difference: {worst:.1e}")
    return worst


if __name__ == "__main__":
    main()
