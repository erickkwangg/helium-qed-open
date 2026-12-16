"""R3c (blind checker), run 7: E_B with its source split into the nucleus part and the electron-electron part
(a diagnostic; NOTES.md 5f, written before the points).

G_B = G_B1 + G_B2, G_B1 = (Z/4)(psi_r/r)(1/r2^3 - 1/r1^3), G_B2 = -(3/4)(psi_1/r1 - psi_2/r2)/r^3 (run_ebc.py). For one
basis, b is linear in G, so the three vectors b1, b2 and b1 + b2 come from one pass of quadrature; the solve gives
E_B(1), E_B(2) and E_B(full) (weight 2/3). No value of E_B is formed here; nothing is compared.

Run from the repository root:  python helium/checks/r3c/ebc_split.py <2S3 state json> <n> [--save]
(the P-even ladder of run_ebc.ladder_basis at n with the deep pair 10240, quadrature ladder3)
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ops  # noqa: E402
import run_ebc  # noqa: E402


def g_parts(state, r1, r2, r):
    p = ops.psi_partials(state, r1, r2, r)
    nrm = 1.0 / math.sqrt(state["norm"])
    pr, p1, p2 = p["r"], p["1"], p["2"]
    g1 = (run_ebc.Z / 4) * pr / r * (1 / r2 ** 3 - 1 / r1 ** 3)
    g2 = -0.75 * (p1 / r1 - p2 / r2) / r ** 3
    return g1 * nrm, g2 * nrm


def b_parts(state, basis, sign, quad, chunk=20000):
    """b1 and b2 by the same quadrature as run_ebc.b_vector (which uses G = g1 + g2)."""
    a = np.array([f.a for f in basis], dtype=float)
    b = np.array([f.b for f in basis], dtype=float)
    c = np.array([f.c for f in basis], dtype=float)
    al = np.array([float(f.alpha.p) / float(f.alpha.q) for f in basis])
    be = np.array([float(f.beta.p) / float(f.beta.q) for f in basis])
    r1q, r2q, rq, wq = quad
    out1, out2 = np.zeros(len(basis)), np.zeros(len(basis))
    for A1, A2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, w = A1[sl], A2[sl], rq[sl], wq[sl]
            wt = w * (x1 ** 2 * x2 ** 2 - (x1 ** 2 + x2 ** 2 - x ** 2) ** 2 / 4)
            g1, g2 = g_parts(state, x1, x2, x)
            l1, l2, l3 = np.log(x1), np.log(x2), np.log(x)
            f = np.exp(a[:, None] * l1 + b[:, None] * l2 + c[:, None] * l3 - al[:, None] * x1 - be[:, None] * x2)
            f += sign * np.exp(b[:, None] * l1 + a[:, None] * l2 + c[:, None] * l3 - be[:, None] * x1
                               - al[:, None] * x2)
            out1 += f @ (wt * g1)
            out2 += f @ (wt * g2)
    return out1, out2


def main():
    t0 = time.time()
    path, n = sys.argv[1], int(sys.argv[2])
    state = ops.load_state(path)
    sign = run_ebc.SIGN["B"]
    basis = run_ebc.ladder_basis(n, sign, (10240,))
    q = ops.rule(nR=10, nq=10, nr=20, graded0=20)          # 'ladder3', as in NOTES.md 5c and 5d
    b1, b2 = b_parts(state, basis, sign, q)
    vals = run_ebc.second_order(basis, sign, state["E"], [b1, b2, b1 + b2])
    w = run_ebc.WEIGHT["B"]
    res = {"file": os.path.basename(path), "n": n, "deep": [10240], "N": len(basis), "quad": "ladder3",
           "E_B(1) nucleus part": w * vals[0], "E_B(2) electron-electron part": w * vals[1],
           "E_B(full)": w * vals[2], "cross term": w * (vals[2] - vals[0] - vals[1]),
           "seconds": round(time.time() - t0, 1)}
    print(json.dumps(res, indent=1))
    if "--save" in sys.argv:
        with open(os.path.join(HERE, "out", f"ebsplit_{os.path.basename(path)[4:-5]}_P_{n}_deep10240_ladder3.json"),
                  "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
