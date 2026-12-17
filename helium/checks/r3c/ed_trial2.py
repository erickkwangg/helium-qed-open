"""R3c (blind checker), run 11: a second E_D trial, with the coalescence function chi_D of derive_ed_coal.py (NOTES.md 5w;
what it is read for was fixed and pushed before its points). A diagnostic: no value of E_D is formed, and nothing is
compared with any published or lead value.

psi = S(10); response: run 10's trial basis (de.py, the single pair (5/2, 4/5), kinds 1 and 3, Omega = 4 to 8 as nested
subsets of Omega = 8, 330 functions), plus chi_D = chi_y + chi_z with one free coefficient ('one'), or chi_y and chi_z with
one each ('two'). Elements by ed_sing.b_and_a and ed_sing.alpha_matrix on ladder4q30 and, as the quadrature check, on
ladder4q40 (eb_store.QUADS). S and H exact (de.py) once for Omega = 8; each subset solved in 320-bit arb in bordered form
(A = (E S - H) pi^2, the chi rows -a, the corner -alpha, the source (b, beta)), with two noise probes (relative 1e-13 on
every input, seed 3).
    python helium/checks/r3c/ed_trial2.py store ladder4q30 ; python helium/checks/r3c/ed_trial2.py store ladder4q40
    python helium/checks/r3c/ed_trial2.py solve                                 # -> out/ed_trial2_run11.json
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
import ops  # noqa: E402
import run_ed  # noqa: E402

STATE = os.path.join(HERE, "cache", "2S3_single_10.json")
OMEGAS = (4, 5, 6, 7, 8)
PAIR = ("5/2", "4/5")


def spath(rule):
    return os.path.join(OUT, "b_vectors", f"ed_single_10_de8_{rule}_chiD.npz")


def store(rule):
    t0 = time.time()
    state = ops.load_state(STATE)
    full = de.de_set(max(OMEGAS), *PAIR)
    quad = ops.rule(**eb_store.QUADS[rule])
    bv, ay, az, beta_y, beta_z = ed_sing.b_and_a(state, full, quad)
    alpha = ed_sing.alpha_matrix(state, quad)
    with open(STATE) as fh:
        energy = json.load(fh)["energy"]
    np.savez(spath(rule), b=bv, a_y=ay, a_z=az, beta=np.array([beta_y, beta_z]), alpha=alpha, energy=np.array(energy),
             keys=np.array(json.dumps([[k, f.a, f.b, f.c] for k, f in full])))
    print(json.dumps({"rule": rule, "N": len(full), "seconds": round(time.time() - t0, 1)}))


def bordered(A, idx, b, cols, corner, src, prec=320):
    """b'^T M^-1 b' for M = [[A_idx, -cols], [-cols^T, -corner]], b' = (b_idx, src); cols (N, m). Returns value, coefs."""
    import flint
    flint.ctx.prec = prec
    K, m = len(idx), cols.shape[1]
    M = flint.arb_mat(K + m, K + m)
    for p, i in enumerate(idx):
        for q, j in enumerate(idx):
            M[p, q] = A[i, j]
        for c in range(m):
            M[p, K + c] = M[K + c, p] = flint.arb(repr(float(-cols[i, c])))
    for c in range(m):
        for d in range(m):
            M[K + c, K + d] = flint.arb(repr(float(-corner[c, d])))
    rhs = flint.arb_mat(K + m, 1)
    for p, i in enumerate(idx):
        rhs[p, 0] = flint.arb(repr(float(b[i])))
    for c in range(m):
        rhs[K + c, 0] = flint.arb(repr(float(src[c])))
    sol = M.solve(rhs, nonstop=True)
    tot = flint.arb(0)
    for p in range(K + m):
        tot += rhs[p, 0] * sol[p, 0]
    return run_ed.WEIGHT * float(tot.mid()), [float(sol[K + c, 0].mid()) for c in range(m)]


def variants(z):
    """Inputs of the plain, 'one' and 'two' solves from a store: (b, cols, corner, src)."""
    b, ay, az, beta, al = z["b"], z["a_y"], z["a_z"], z["beta"], z["alpha"]
    one = (b, (ay + az)[:, None], np.array([[al.sum()]]), np.array([beta.sum()]))
    two = (b, np.stack([ay, az], axis=1), al, beta)
    return one, two


def probe(inp, rng):
    b, cols, corner, src = inp
    f = lambda v: v * (1 + 1e-13 * rng.standard_normal(np.shape(v)))  # noqa: E731
    return f(b), f(cols), f(corner), f(src)


def solve():
    import flint
    t0 = time.time()
    z1, z2 = np.load(spath("ladder4q30")), np.load(spath("ladder4q40"))
    assert str(z1["energy"]) == str(z2["energy"]) and str(z1["keys"]) == str(z2["keys"])
    old = np.load(os.path.join(OUT, "b_vectors", "ed_single_10_de8_ladder4q30.npz"))
    assert str(old["keys"]) == str(z1["keys"]) and str(old["energy"]) == str(z1["energy"])
    E = str(z1["energy"])
    full = de.de_set(max(OMEGAS), *PAIR)
    assert json.loads(str(z1["keys"])) == [[k, f.a, f.b, f.c] for k, f in full]
    H, S = de.build_matrices(full, 2)
    flint.ctx.prec = 320
    A = (flint.arb_mat(S) * flint.arb(E) - flint.arb_mat(H)) * flint.arb.pi() ** 2
    one1, two1 = variants(z1)
    one2, two2 = variants(z2)
    rows = {}
    for om in OMEGAS:
        idx = [i for i, (_, f) in enumerate(full) if f.a + f.b + f.c <= om]
        rng = np.random.default_rng(3)
        row = {"N": len(idx)}
        for name, (inp1, inp2) in (("one", (one1, one2)), ("two", (two1, two2))):
            v, coef = bordered(A, idx, *inp1)
            noise = max(abs(bordered(A, idx, *probe(inp1, rng))[0] - v) for _ in range(2))
            vq = bordered(A, idx, *inp2)[0]
            row[name] = {"value": v, "coef": coef, "noise": noise, "q40 - q30": vq - v}
        b = z1["b"]
        Kp = len(idx)
        Mp = flint.arb_mat(Kp, Kp)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                Mp[p, q] = A[i, j]
        rhs = flint.arb_mat(Kp, 1)
        for p, i in enumerate(idx):
            rhs[p, 0] = flint.arb(repr(float(b[i])))
        sol = Mp.solve(rhs, nonstop=True)
        tot = flint.arb(0)
        for p in range(Kp):
            tot += rhs[p, 0] * sol[p, 0]
        row["plain"] = run_ed.WEIGHT * float(tot.mid())
        rows[f"O{om}"] = row
        print(json.dumps({"Omega": om, "N": len(idx)}), flush=True)      # values are read only after the run
    res = {"trial": "E_D with chi_D, NOTES.md 5w (diagnostic, no value)", "psi": "S(10)", "pair": PAIR, "rows": rows,
           "b vs run-10 store, max relative": float(np.max(np.abs(z1["b"] - old["b"])) / np.max(np.abs(old["b"]))),
           "alpha q30": z1["alpha"].tolist(), "beta q30": z1["beta"].tolist(), "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "ed_trial2_run11.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "store":
        store(sys.argv[2])
    else:
        solve()
