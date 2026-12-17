"""R3c (blind checker), run 27: the one new element that X_B (the recoil cross term of PYP16's E_ii, arXiv:1610.04060v1, eq. label
`Eii`; NOTES.md 8au) needs on rule EB-2's response space, the P-even ladder plus chi0 = chi_s'[psi] (eb_sing, kind 'sum'):

    beta_R = <chi0| d_M H_B psi> = Int w G_RB y_s,

G_RB = run_ebc.g_values 'RB' (the spatial m/M term of `49`, derive_eii.py (4); the same function the stored ladder sources b_R
use), y_s = chi_s' (eb_sing.ys_values, kind 'sum') and w = |r1 x r2|^2 in eb_sing's factored form, summed over both orderings of
the rule's points exactly as eb_sing.singular_elements sums beta of chi0 with G_B. which = 'B' gives that beta itself (test).
This script prints no value of any term.

Run from the repository root (the states must be in cache/, from solve_states.py):
    python helium/checks/r3c/xb_sing.py <m>:<quad> [<m>:<quad> ...]     # -> out/xb_beta_r.json (merged with what it holds)
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import eb_sing  # noqa: E402
import eb_store  # noqa: E402
import ops  # noqa: E402
import run_ebc  # noqa: E402

OUTFILE = os.path.join(HERE, "out", "xb_beta_r.json")


def beta_element(state, quad, which="RB", chunk=20000):
    """Int w G_which y_s over the rule quad = (r1, r2, r, w), both orderings (chi_s' of the state, kind 'sum')."""
    r1q, r2q, rq, wq = quad
    tot = 0.0
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            y = eb_sing.ys_values(state, x1, x2, x, "sum")[0]
            w = eb_sing.weight(x1, x2, x)
            tot += np.sum(wt * w * y * run_ebc.g_values(state, x1, x2, x, which))
    return float(tot)


def beta_pair(state, quad, chunk=20000):
    """(beta_R, beta_B) in one pass: y_s, G_RB and G_B from a single ops.psi_partials call per chunk (run 27, NOTES.md 8bj;
    the same integrals as beta_element with 'RB' and 'B', a quarter of its cost; test: equal to it on a small state)."""
    Z = eb_sing.Z
    r1q, r2q, rq, wq = quad
    tR = tB = 0.0
    nrm = 1.0 / np.sqrt(state["norm"])
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            p = ops.psi_partials(state, x1, x2, x)
            y = 0.75 * nrm * (p["1"] - p["2"]) / (x1 + x2) / x
            ww = wt * eb_sing.weight(x1, x2, x) * y
            GR = (Z / 2) * (p["2"] / (x1 ** 3 * x2) - p["1"] / (x1 * x2 ** 3)) * nrm
            GB = ((Z / 4) * p["r"] / x * (1 / x2 ** 3 - 1 / x1 ** 3) - 0.75 * (p["1"] / x1 - p["2"] / x2) / x ** 3) * nrm
            tR += np.sum(ww * GR)
            tB += np.sum(ww * GB)
    return float(tR), float(tB)


def main():
    out = {}
    if os.path.exists(OUTFILE):
        with open(OUTFILE) as fh:
            out = json.load(fh)
    for arg in sys.argv[1:]:
        t0 = time.time()
        m, qname = arg.split(":")
        path = os.path.join(HERE, "cache", f"2S3_single_{m}.json")
        state = ops.load_state(path)
        rule = ops.rule(**eb_store.QUADS[qname])
        with open(path) as fh:
            energy = json.load(fh)["energy"]
        bR, bB = beta_pair(state, rule)
        out[f"S{m} {qname}"] = {"beta_R": bR, "beta_B": bB, "energy": energy, "seconds": round(time.time() - t0, 1)}
        with open(OUTFILE, "w") as fh:
            json.dump(out, fh, indent=1)
        print(json.dumps({"done": arg, "seconds": round(time.time() - t0, 1)}), flush=True)


if __name__ == "__main__":
    main()
