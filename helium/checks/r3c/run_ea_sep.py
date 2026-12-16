"""R3c (blind checker), run 4: E'_A with separate bases for psi and for the response (the route of NOTES.md 4f).

psi is one fixed variational 2³S state (a cache file of solve_states.py, normally a basis without steep
functions). The response basis is psi's own basis plus the steep pairs of the pruned family P(n) of
solve_states.py (pairs 2 to 6, caps n - 1 .. n - 5, low powers of r1 and r only). psi lies in the span of the
response basis (its coefficients padded with zeros), so the bordered system of run_ea.py projects it out
exactly; E is psi's own energy. For fixed psi, E and source h, the second-order value b^T (E S - H)'^{-1} b is
the maximum of a concave functional over the response space (E - H is negative on the complement of psi as
long as the lowest level of H there lies above E), so it can only fall as the response basis grows: the
series in n is monotone, and its tail can be bounded. The source is ea_p06c.py's: P06's explicit h with and
without the cusp correction.

Run:  python helium/checks/r3c/run_ea_sep.py <psi state json> <n> [ladder2|ladder2fine|ladder3|ladder4|ladder5]
          [--deep=k1,k2,...] [--deepcap=K] [--save]
Estimates; nothing here is compared with any published or lead value.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ops  # noqa: E402
import ea_p06c  # noqa: E402
import solve_states  # noqa: E402

DT = np.longdouble


def response_primitives(psi_prims, n, deep=(), deepcap=3):
    """psi's primitives (same order) plus the steep pairs of P(n), each primitive once; run 4: plus, for each
    exponent kappa in deep, the pair (kappa, 4/5) with a + b + c <= 3 and a, c <= 1 (as the 2560 pair of P(8));
    run 5 (rule EA-3, NOTES.md 4k): deepcap raises that 3 (a, c <= 1 kept), so a larger deepcap gives a superset."""
    from solver import hylleraas_set
    out = [list(p) for p in psi_prims]
    seen = {tuple(p) for p in out}
    pairs = solve_states.PAIRS["P"]
    caps = solve_states.caps("P", n)
    prune = solve_states.PRUNE["P"]
    for k in range(1, len(pairs)):
        al, be = pairs[k]
        if caps[k] < 0:
            continue
        for f in hylleraas_set(caps[k], al, be, triplet=True):
            if prune[k] is not None and (f.a > prune[k][0] or f.c > prune[k][1]):
                continue
            t = (f.a, f.b, f.c, str(f.alpha), str(f.beta))
            if t not in seen:
                seen.add(t)
                out.append(list(t))
    for kappa in deep:
        for f in hylleraas_set(deepcap, str(kappa), "4/5", triplet=True):
            if f.a > 1 or f.c > 1:
                continue
            t = (f.a, f.b, f.c, str(f.alpha), str(f.beta))
            if t not in seen:
                seen.add(t)
                out.append(list(t))
    return out


def second_order_sep(prims, x_pad, E_str, bs, prec=320):
    """E'_A = b^T (E S - H)'^{-1} b over the response basis, psi = x_pad (bordered system, arb)."""
    import flint
    from solver import Primitive, build_matrices
    from integrals import to_fmpq
    basis = [Primitive(a, bb, c, to_fmpq(al), to_fmpq(be)) for a, bb, c, al, be in prims]
    H, S = build_matrices(basis, 2, triplet=True)
    flint.ctx.prec = prec
    N = len(basis)
    E = flint.arb(E_str)
    xa = flint.arb_mat([[flint.arb(v)] for v in x_pad])
    Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
    xSx = (xa.transpose() * Sa * xa)[0, 0]
    two_pi2 = 2 * flint.arb.pi() ** 2
    xhat = xa * (1 / (two_pi2 * xSx).sqrt())
    Sx = Sa * xhat * two_pi2
    A = (Sa * E - Ha) * two_pi2
    M = flint.arb_mat(N + 1, N + 1)
    for i in range(N):
        for j in range(N):
            M[i, j] = A[i, j]
        M[i, N] = Sx[i, 0]
        M[N, i] = Sx[i, 0]
    K = len(bs)
    rhs = flint.arb_mat(N + 1, K)
    bas = []
    for k, b in enumerate(bs):
        ba = flint.arb_mat([[flint.arb(np.format_float_positional(v, precision=30, unique=False))] for v in b])
        proj = (xhat.transpose() * ba)[0, 0]
        bp = ba - Sx * proj
        for i in range(N):
            rhs[i, k] = bp[i, 0]
        bas.append(ba)
    sol = M.solve(rhs, nonstop=True)
    vals = []
    for k in range(K):
        y = flint.arb_mat([[sol[i, k].mid()] for i in range(N)])
        vals.append(float((bas[k].transpose() * y)[0, 0].mid()))
    first = float((xhat.transpose() * bas[0])[0, 0].mid())
    return vals, first


def main():
    t0 = time.time()
    path, n = sys.argv[1], int(sys.argv[2])
    qname = sys.argv[3] if len(sys.argv) > 3 and not sys.argv[3].startswith("--") else "ladder2"
    state = ops.load_state(path)
    with open(path) as fh:
        dd = json.load(fh)
    state["x_str"], state["E_str"] = dd["x"], dd["energy"]
    deep, deepcap = (), 3
    for a in sys.argv:
        if a.startswith("--deep="):
            deep = tuple(int(v) for v in a[7:].split(","))
        if a.startswith("--deepcap="):    # run 5: the degree step of rule EA-3 (NOTES.md 4k)
            deepcap = int(a[10:])
    prims = response_primitives(dd["primitives"], n, deep, deepcap)
    x_pad = list(dd["x"]) + ["0"] * (len(prims) - len(dd["primitives"]))
    if qname == "ladder3":            # run 4: grading to 2^-20, for the deep pairs
        q = ops.rule(nR=10, nq=10, nr=20, graded0=20)
    elif qname == "ladder4":          # run 4: grading to 2^-24, the check of ladder3 with the deepest pairs
        q = ops.rule(nR=10, nq=10, nr=20, graded0=24)
    elif qname == "ladder5":          # run 5: the quadrature check of rule EA-3 (finer panels, grading to 2^-28)
        q = ops.rule(nR=12, nq=12, nr=24, graded0=28)
    elif qname == "ladder2":
        q = ops.rule(nR=10, nq=10, nr=20, graded0=14)
    else:
        q = ops.rule(nR=14, nq=14, nr=28, graded0=16)
    tag = os.path.basename(path).replace(".json", "").replace("2S3_", "") + f"_R{n}" + \
        ("_deep" + "_".join(str(k) for k in deep) if deep else "") + (f"_dc{deepcap}" if deepcap != 3 else "") + \
        f"_{qname}"
    bpath = os.path.join(HERE, "cache", f"sep_{tag}_b.npz")
    if os.path.exists(bpath):
        z = np.load(bpath)
        b, bc = z["b"], {g: z[f"bc{g}"] for g in ea_p06c.GAMMAS}
    else:
        b, bc, _ = ea_p06c.b_vectors(state, prims, q)
        np.savez(bpath, b=b, **{f"bc{g}": bc[g] for g in ea_p06c.GAMMAS})
    t_b = time.time() - t0
    rng = np.random.default_rng(6)
    names, bs = [], []
    vecs = {"b (P06 form)": b}
    for g in ea_p06c.GAMMAS:
        vecs[f"b + bc(gamma={g})"] = b + bc[g]
    for k, vec in vecs.items():
        names.append(k)
        bs.append(vec)
        for j in range(2):
            names.append(k + f" noise{j}")
            bs.append(vec * (DT(1) + (DT(1e-17) * rng.standard_normal(len(vec))).astype(DT)))
    vals, first = second_order_sep(prims, x_pad, dd["energy"], bs)
    res = {"psi": os.path.basename(path), "N_psi": len(dd["primitives"]), "response": f"psi basis + steep pairs of P({n})" + (f" + deep pairs {list(deep)}" if deep else "") +
           (f" (deep cap {deepcap})" if deepcap != 3 else ""),
           "N": len(prims), "quad": qname, "noise": 1e-17, "E'_A": dict(zip(names, vals)),
           "<psi|h> (first order, P06 form)": first, "seconds_b": round(t_b, 1), "seconds": round(time.time() - t0, 1)}
    print(json.dumps(res, indent=1))
    if "--save" in sys.argv:
        with open(os.path.join(HERE, "out", f"easep_{tag}.json"), "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
