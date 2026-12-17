"""R3c (blind checker), run 11: a second E_D trial, with the coalescence function chi_D of derive_ed_coal.py (NOTES.md 5w;
what it is read for was fixed and pushed before its points). A diagnostic: no value of E_D is formed, and nothing is
compared with any published or lead value.

psi = S(10); response: run 10's trial basis (de.py, the single pair (5/2, 4/5), kinds 1 and 3, Omega = 4 to 8 as nested
subsets of Omega = 8, 330 functions), plus chi_D = chi_y + chi_z with one free coefficient ('one'), or chi_y and chi_z with
one each ('two'). Elements by ed_sing.b_and_a and ed_sing.alpha_matrix on ladder4q30 and, as the quadrature check, on
ladder4q40 (eb_store.QUADS). S and H exact (de.py) once for Omega = 8; each subset factored once in 320-bit arb, and the
bordered values (A = (E S - H) pi^2, the chi rows -a, the corner -alpha, the source (b, beta)) formed by the Schur
complement, with two noise probes (relative 1e-13 on every input of chi_y and chi_z, seed 3).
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


def _inputs(z, rng=None):
    """(b, a_y, a_z, beta (2,), alpha (2, 2)) from a store; with rng, each multiplied by 1 + 1e-13 N(0, 1) (a probe)."""
    vals = [z["b"], z["a_y"], z["a_z"], z["beta"], z["alpha"]]
    if rng is None:
        return vals
    out = [v * (1 + 1e-13 * rng.standard_normal(np.shape(v))) for v in vals[:4]]
    al = vals[4] * (1 + 1e-13 * rng.standard_normal((2, 2)))
    return out + [(al + al.T) / 2]


def bordered_values(A, idx, sets):
    """For each input set, the plain value, the 'one' value and coefficient, the 'two' value and coefficients, from one
    factorization of A on the subset: with u = A^-1 b and V = A^-1 a (a the chi columns), the bordered form gives
    b^T u - (beta + a^T u)^T (alpha + a^T V)^-1 (beta + a^T u) (the corner and columns enter M with a minus sign)."""
    import flint
    flint.ctx.prec = 320
    K = len(idx)
    M = flint.arb_mat(K, K)
    for p, i in enumerate(idx):
        for q, j in enumerate(idx):
            M[p, q] = A[i, j]
    rhs = flint.arb_mat(K, 3 * len(sets))
    for s, (b, ay, az, _, _) in enumerate(sets):
        for p, i in enumerate(idx):
            rhs[p, 3 * s] = flint.arb(repr(float(b[i])))
            rhs[p, 3 * s + 1] = flint.arb(repr(float(ay[i])))
            rhs[p, 3 * s + 2] = flint.arb(repr(float(az[i])))
    sol = M.solve(rhs, nonstop=True)
    out = []
    for s, (_, _, _, beta, alpha) in enumerate(sets):
        def dot(c1, c2):
            t = flint.arb(0)
            for p in range(K):
                t += rhs[p, 3 * s + c1] * sol[p, 3 * s + c2]
            return t
        bu = dot(0, 0)
        g = [flint.arb(repr(float(beta[c]))) + dot(c + 1, 0) for c in range(2)]          # beta + a^T u
        C = [[flint.arb(repr(float(alpha[c][d]))) + dot(c + 1, d + 1) for d in range(2)] for c in range(2)]
        # one: chi_D = chi_y + chi_z
        g1 = g[0] + g[1]
        c1 = C[0][0] + C[0][1] + C[1][0] + C[1][1]
        one = bu - g1 * g1 / c1
        # two: the 2 x 2 Schur complement
        det = C[0][0] * C[1][1] - C[0][1] * C[1][0]
        x0 = (C[1][1] * g[0] - C[0][1] * g[1]) / det
        x1 = (C[0][0] * g[1] - C[1][0] * g[0]) / det
        two = bu - (g[0] * x0 + g[1] * x1)
        # coefficients of chi in the solution of M x = (b, beta): x_chi = -(alpha + a^T V)^-1 (beta + a^T u)
        out.append({"plain": run_ed.WEIGHT * float(bu.mid()), "one": run_ed.WEIGHT * float(one.mid()),
                    "one coef": float((-(g1 / c1)).mid()), "two": run_ed.WEIGHT * float(two.mid()),
                    "two coefs": [float((-x0).mid()), float((-x1).mid())]})
    return out


def solve():
    import flint
    t0 = time.time()
    z1 = np.load(spath("ladder4q30"))
    have40 = os.path.exists(spath("ladder4q40"))
    z2 = np.load(spath("ladder4q40")) if have40 else None
    if have40:
        assert str(z1["energy"]) == str(z2["energy"]) and str(z1["keys"]) == str(z2["keys"])
    old = np.load(os.path.join(OUT, "b_vectors", "ed_single_10_de8_ladder4q30.npz"))
    assert str(old["keys"]) == str(z1["keys"]) and str(old["energy"]) == str(z1["energy"])
    E = str(z1["energy"])
    full = de.de_set(max(OMEGAS), *PAIR)
    assert json.loads(str(z1["keys"])) == [[k, f.a, f.b, f.c] for k, f in full]
    H, S = de.build_matrices(full, 2)
    flint.ctx.prec = 320
    A = (flint.arb_mat(S) * flint.arb(E) - flint.arb_mat(H)) * flint.arb.pi() ** 2
    rows = {}
    for om in OMEGAS:
        idx = [i for i, (_, f) in enumerate(full) if f.a + f.b + f.c <= om]
        rng = np.random.default_rng(3)
        sets = [_inputs(z1), _inputs(z1, rng), _inputs(z1, rng)] + ([_inputs(z2)] if have40 else [])
        r = bordered_values(A, idx, sets)
        row = {"N": len(idx), "plain": r[0]["plain"]}
        for name in ("one", "two"):
            row[name] = {"value": r[0][name], "coef": r[0][name + (" coef" if name == "one" else " coefs")],
                         "noise": max(abs(r[k][name] - r[0][name]) for k in (1, 2))}
            if have40:
                row[name]["q40 - q30"] = r[3][name] - r[0][name]
        rows[f"O{om}"] = row
        print(json.dumps({"Omega": om, "N": len(idx)}), flush=True)      # values are read only after the run
    res = {"trial": "E_D with chi_D, NOTES.md 5w (diagnostic, no value)", "psi": "S(10)", "pair": PAIR, "rows": rows,
           "ladder4q40 used": have40,
           "b vs run-10 store, max relative": float(np.max(np.abs(z1["b"] - old["b"])) / np.max(np.abs(old["b"]))),
           "alpha q30": z1["alpha"].tolist(), "beta q30": z1["beta"].tolist(), "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "ed_trial2_run11.json" if have40 else "ed_trial2_run11_q30only.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "store":
        store(sys.argv[2])
    else:
        solve()
