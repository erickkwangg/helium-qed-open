"""R3c (blind checker), run 12: a fourth E_D trial, chi_y and chi_z each times a flexible factor of r (NOTES.md 5aa; what it is
read for was fixed and pushed before its new store and any solve). A diagnostic: no value of E_D is formed, and nothing is
compared with any published or lead value.

Family K_m (m = 1, 2, 3): the 2m functions g_j chi_y, g_j chi_z, j = 1..m, g_j = (1 + r/2)^-j, each with a free coefficient. Their
span is (1 + r/2)^-m times polynomials of degree m - 1 in r, times chi_y or chi_z: a radial factor whose shape the solve picks,
and which holds r chi_y, r chi_z (the next order at the coalescence) from m = 2. Since g_j(0) = 1, the sum of the coefficients
of chi_y (of chi_z) is its coefficient where the electrons meet. Everything else as ed_trial3.py: psi = S(10), run 10's basis
(Omega 4 to 8), run 10's plain b; a and beta of the g_j chi from ed_trial3's stores (dampings (1/2, 1), (1/2, 2), (1/2, 3));
the cross terms of alpha by ed_sing.alpha_family, stored on ladder4q30 and ladder4q40. One factorization per subset, in 320-bit arb.
    python helium/checks/r3c/ed_trial4.py store RULE ; python helium/checks/r3c/ed_trial4.py solve
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import de  # noqa: E402
import eb_store  # noqa: E402
import ed_sing  # noqa: E402
import ed_trial3  # noqa: E402
import ops  # noqa: E402
import run_ed  # noqa: E402

FAMILY = [(0.5, 1), (0.5, 2), (0.5, 3)]


def spath(rule):
    return os.path.join(OUT, "b_vectors", f"ed_single_10_de8_{rule}_family.npz")


def store(rule):
    t0 = time.time()
    state = ops.load_state(ed_trial3.STATE)
    full = de.de_set(max(ed_trial3.OMEGAS), *ed_trial3.PAIR)
    quad = ops.rule(**eb_store.QUADS[rule])
    alpha = ed_sing.alpha_family(state, quad, FAMILY)
    np.savez(spath(rule), alpha=alpha, family=np.array(json.dumps(FAMILY)), **ed_trial3._meta(full))
    print(json.dumps({"rule": rule, "seconds": round(time.time() - t0, 1)}))


def inputs(rule):
    """b, the 6 chi columns (6, N) in the order [(y, j=1), (z, 1), (y, 2), ...], beta (6,), alpha (6, 6)."""
    za = np.load(ed_trial3.spath(rule, "a"))
    zf = np.load(spath(rule))
    zb = np.load(os.path.join(OUT, "b_vectors", f"ed_single_10_de8_{rule}.npz"))
    for z in (zf, zb):
        assert str(z["keys"]) == str(za["keys"]) and str(z["energy"]) == str(za["energy"])
    damps = [tuple(d) if d else None for d in json.loads(str(za["damps"]))]
    ix = [damps.index(d) for d in FAMILY]
    cols, beta = [], []
    for i in ix:
        cols += [za["a_y"][i], za["a_z"][i]]
        beta += [za["beta"][i][0], za["beta"][i][1]]
    return zb["b"], np.array(cols), np.array(beta), zf["alpha"]


def probe(inp, rng):
    b, cols, beta, alpha = inp
    f = lambda v: v * (1 + 1e-13 * rng.standard_normal(np.shape(v)))       # noqa: E731
    al = f(alpha)
    return f(b), f(cols), f(beta), (al + al.T) / 2


def bordered_general(A, idx, sets, ms):
    """For each set (b, cols (k, N), beta (k,), alpha (k, k)) and each m in ms: the value with the first 2m chi functions,
    b^T u - g^T C^-1 g (u = A^-1 b, V = A^-1 a, g = beta + a^T u, C = alpha + a^T V), and the chi coefficients -C^-1 g."""
    import flint
    flint.ctx.prec = 320
    K = len(idx)
    M = flint.arb_mat(K, K)
    for p, i in enumerate(idx):
        for q, j in enumerate(idx):
            M[p, q] = A[i, j]
    k = sets[0][1].shape[0]
    rhs = flint.arb_mat(K, (k + 1) * len(sets))
    for s, (b, cols, _, _) in enumerate(sets):
        for p, i in enumerate(idx):
            rhs[p, (k + 1) * s] = flint.arb(repr(float(b[i])))
            for c in range(k):
                rhs[p, (k + 1) * s + 1 + c] = flint.arb(repr(float(cols[c][i])))
    sol = M.solve(rhs, nonstop=True)
    out = []
    for s, (_, _, beta, alpha) in enumerate(sets):
        o = (k + 1) * s

        def dot(c1, c2):
            t = flint.arb(0)
            for p in range(K):
                t += rhs[p, o + c1] * sol[p, o + c2]
            return t
        bu = dot(0, 0)
        g = [flint.arb(repr(float(beta[c]))) + dot(c + 1, 0) for c in range(k)]
        C = [[flint.arb(repr(float(alpha[c][d]))) + dot(c + 1, d + 1) for d in range(k)] for c in range(k)]
        res = {"plain": run_ed.WEIGHT * float(bu.mid())}
        for m in ms:
            n = 2 * m
            Cm = flint.arb_mat([[C[c][d] for d in range(n)] for c in range(n)])
            gm = flint.arb_mat([[g[c]] for c in range(n)])
            x = Cm.solve(gm, nonstop=True)
            val = bu - sum((gm[c, 0] * x[c, 0] for c in range(n)), flint.arb(0))
            res[f"K{m}"] = {"value": run_ed.WEIGHT * float(val.mid()), "coefs": [float((-x[c, 0]).mid()) for c in range(n)]}
        out.append(res)
    return out


def solve():
    import flint
    t0 = time.time()
    full = de.de_set(max(ed_trial3.OMEGAS), *ed_trial3.PAIR)
    i30 = inputs("ladder4q30")
    have40 = os.path.exists(spath("ladder4q40"))
    i40 = inputs("ladder4q40") if have40 else None
    al3 = np.load(ed_trial3.spath("ladder4q30", "alpha"))["alpha"]
    damps = [tuple(d) if d else None for d in ed_trial3.DAMPS]
    blocks = max(float(np.max(np.abs(i30[3][2 * j:2 * j + 2, 2 * j:2 * j + 2] - al3[damps.index(d)]) / np.abs(al3[damps.index(d)])))
                 for j, d in enumerate(FAMILY))
    z = np.load(ed_trial3.spath("ladder4q30", "a"))
    H, S = de.build_matrices(full, 2)
    flint.ctx.prec = 320
    A = (flint.arb_mat(S) * flint.arb(str(z["energy"])) - flint.arb_mat(H)) * flint.arb.pi() ** 2
    rows = {}
    for om in ed_trial3.OMEGAS:
        idx = [i for i, (_, f) in enumerate(full) if f.a + f.b + f.c <= om]
        rng = np.random.default_rng(3)
        sets = [i30, probe(i30, rng), probe(i30, rng)] + ([i40] if have40 else [])
        r = bordered_general(A, idx, sets, (1, 2, 3))
        row = {"N": len(idx), "plain": r[0]["plain"]}
        for m in (1, 2, 3):
            key = f"K{m}"
            row[key] = dict(r[0][key])
            row[key]["noise"] = max(abs(r[s][key]["value"] - r[0][key]["value"]) for s in (1, 2))
            if have40:
                row[key]["q40 - q30"] = r[3][key]["value"] - r[0][key]["value"]
        rows[f"O{om}"] = row
        print(json.dumps({"Omega": om, "N": len(idx)}), flush=True)      # values are read only after the run
    res = {"trial": "E_D with chi_y, chi_z times (1 + r/2)^-j, j <= m, NOTES.md 5aa (diagnostic, no value)", "family": FAMILY,
           "rows": rows, "ladder4q40 used": have40, "alpha blocks vs ed_trial3, max relative": blocks,
           "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "ed_trial4_run12.json" if have40 else "ed_trial4_run12_q30only.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "store":
        store(sys.argv[2])
    else:
        solve()
