"""R3c (blind checker): solve helium 2³S with the shared S8 solver and cache the basis and vector.

Uses only helium/wavefunctions/solver.py (task S8) for the exact matrices and inverse iteration.
Writes helium/checks/r3c/cache/2S3_<label>.json with the primitives (a, b, c, alpha, beta),
the eigenvector (as decimal strings, 40 digits), the energy and the exact norm x^T S x
(the solver drops a common factor 2 pi^2, so <psi|psi> = 2 pi^2 x^T S x).

Run from the repository root:  python helium/checks/r3c/solve_states.py OMEGA [label]
The basis is the single exponent pair (alpha, beta) = (5/2, 4/5) of convergence.md (S8) unless
'double' is given, which adds the pair (4, 1/2) [chosen by me, not tuned].
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import flint  # noqa: E402
from solver import hylleraas_set, build_matrices, lowest_eigenvalue  # noqa: E402

PAIRS = {
    "single": [("5/2", "4/5")],
    "double": [("5/2", "4/5"), ("4", "1/2")],
    # for the second-order sums: a geometric ladder of inner exponents (my choice, not tuned),
    # each with a smaller omega (OMEGA_CAP), to represent the short-range response near a nucleus
    "ladder": [("5/2", "4/5"), ("10", "4/5"), ("40", "4/5"), ("160", "4/5"), ("640", "4/5")],
    # run 2: the family of the E'_A rule (NOTES.md section 4b). L(n): the ladder pairs with caps
    # n-1, ..., n-4 (so L(8) is the run-1 'ladder' basis at omega 8); L5(n) adds (2560, 4/5), cap n-5.
    "L": [("5/2", "4/5"), ("10", "4/5"), ("40", "4/5"), ("160", "4/5"), ("640", "4/5")],
    "L5": [("5/2", "4/5"), ("10", "4/5"), ("40", "4/5"), ("160", "4/5"), ("640", "4/5"),
           ("2560", "4/5")],
    "L3": [("5/2", "4/5"), ("10", "4/5"), ("40", "4/5"), ("160", "4/5")],   # L(n) without (640, 4/5)
    # run 3: 'P' = L5 pruned (NOTES.md section 4d). Near a nucleus, at r1 ~ 1/kappa << r2, the powers
    # r2^b r^c with the same b + c differ only at order r1/r2, so a steep pair with all (b, c) is nearly
    # linearly dependent; P keeps, for the steep pairs, only low powers of r1 and r (PRUNE below).
    "P": [("5/2", "4/5"), ("10", "4/5"), ("40", "4/5"), ("160", "4/5"), ("640", "4/5"),
          ("2560", "4/5")],
}
PRUNE = {"P": [None, (2, 2), (1, 1), (1, 1), (1, 1), (1, 1)]}   # (max a, max c) per pair; None: all
OMEGA_CAP = {"ladder": [99, 7, 6, 5, 4]}


def caps(kind, omega):
    if kind in ("L", "L5", "L3", "P"):
        return [omega - k for k in range(len(PAIRS[kind]))]
    return OMEGA_CAP.get(kind, [99] * len(PAIRS[kind]))


def main():
    omega = int(sys.argv[1])
    kind = sys.argv[2] if len(sys.argv) > 2 else "single"
    t0 = time.time()
    basis = []
    for k, ((al, be), cap) in enumerate(zip(PAIRS[kind], caps(kind, omega))):
        if cap < 0:
            continue
        fs = hylleraas_set(min(omega, cap), al, be, triplet=True)
        lim = PRUNE.get(kind, [None] * len(PAIRS[kind]))[k]
        if lim is not None:
            fs = [f for f in fs if f.a <= lim[0] and f.c <= lim[1]]
        basis += fs
    H, S = build_matrices(basis, 2, triplet=True)
    t1 = time.time()
    energy, x = lowest_eigenvalue(H, S, -2.1752, prec=512)
    t2 = time.time()
    flint.ctx.prec = 512
    xa = flint.arb_mat(x)
    s = (xa.transpose() * flint.arb_mat(S) * xa)[0, 0]
    out = {
        "state": "2S3", "Z": 2, "omega": omega, "kind": kind, "pairs": PAIRS[kind],
        "N": len(basis),
        "energy": energy.str(40, radius=False),
        "xSx": s.str(40, radius=False),
        "primitives": [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis],
        "x": [x[k, 0].str(40, radius=False) for k in range(len(basis))],
        "seconds_build": round(t1 - t0, 1), "seconds_solve": round(t2 - t1, 1),
    }
    os.makedirs(os.path.join(HERE, "cache"), exist_ok=True)
    path = os.path.join(HERE, "cache", f"2S3_{kind}_{omega}.json")
    with open(path, "w") as fh:
        json.dump(out, fh)
    print(kind, omega, len(basis), out["energy"], out["seconds_build"], out["seconds_solve"])


if __name__ == "__main__":
    main()
