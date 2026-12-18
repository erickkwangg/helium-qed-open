"""R3c (blind checker), run 31: a plumbing check of E_i's source b1 against my own m alpha^4 recoil coefficient (NOTES.md 8bu).

With h = R phi (E'_A's source) and h1 = D62 phi + R phi1 (ei_source), the first-order quantity
    F1 = <phi|h1> + <phi1|h> = x^T b1 + x1^T b      (x, x1 normalized as in ei_trial1: x^ = x / sqrt(2 pi^2 x^T S x))
is d/dlambda of <phi_lambda| H_R^lambda phi_lambda> = d/dlambda <H_A>_lambda (the {H - E, Q} part has zero mean in an
eigenstate; NOTES.md 8bp, identities (I) and (II)), that is E^(4,1), the m alpha^4 recoil coefficient of rule MR4-3
(NOTES.md 8h; recoil4.py, out/r4_point_<m>_std.json "E41", a different code path: the bilinear form of H4 on the
quadrature 'std' and dH4 by R11, R12). So F1 at psi = S(m) must equal E41(m) up to the quadrature of b, b1. Delta terms at
the nuclei that a pointwise identity cannot see (8bp) would show up here.

Reads a stored vector file (ei_trial1's format: b, b1, prims, k, x1) and psi = S(m) from the cache; no solve of the response
system, no value of E_i.

Run from the repository root:  python helium/checks/r3c/ei_first1.py <m> <vector file>
"""
import json
import os
import sys

import flint
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

from integrals import to_fmpq  # noqa: E402
from solver import Primitive, build_matrices  # noqa: E402


def first1(dd, z, prec=256):
    """(x^T b, F1 = x^T b1 + x1^T b) from psi's cache dict dd and a stored vector file z."""
    flint.ctx.prec = prec
    prims = [tuple(p) for p in dd["primitives"]]
    stored = [tuple(p) for p in json.loads(str(z["prims"]))]
    if stored[:len(prims)] != prims:
        raise SystemExit("the vector file's basis does not start with psi's primitives")
    basis = [Primitive(a, b, c, to_fmpq(al), to_fmpq(be)) for a, b, c, al, be in prims]
    _, S = build_matrices(basis, 2, triplet=True)
    Sa = flint.arb_mat(S)
    x = flint.arb_mat([[flint.arb(v)] for v in dd["x"]])
    x1 = flint.arb_mat([[flint.arb(v)] for v in json.loads(str(z["x1"]))])
    scale = 1 / (2 * flint.arb.pi() ** 2 * (x.transpose() * Sa * x)[0, 0]).sqrt()
    n = len(prims)

    def dot(u, v):
        s = flint.arb(0)
        for i in range(n):
            s += u[i, 0] * flint.arb(np.format_float_positional(v[i], precision=30, unique=False))
        return s * scale

    b, b1 = z["b"], z["b1"]
    first = dot(x, b)
    return float(first.mid()), float((dot(x, b1) + dot(x1, b)).mid())


def main():
    m, path = int(sys.argv[1]), sys.argv[2]
    with open(os.path.join(HERE, "cache", f"2S3_single_{m}.json")) as fh:
        dd = json.load(fh)
    z = np.load(path)
    first, f1 = first1(dd, z)
    with open(os.path.join(HERE, "out", f"r4_point_{m}_std.json")) as fh:
        e41 = json.load(fh)["values"]["E41"]
    print(json.dumps({"m": m, "vectors": os.path.basename(path), "x^T b": first, "F1": f1, "E41(m) (MR4, recoil4.py)": e41,
                      "F1 - E41": f1 - e41}))


if __name__ == "__main__":
    main()
