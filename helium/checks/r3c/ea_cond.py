"""R3c (blind checker), run 6: E'_A on separate bases with the near-duplicate directions of the response basis
dropped (route (i) of NOTES.md 4l; rule EA-4, NOTES.md 4m).

The response basis R(m; n) of run_ea_sep.py contains psi's own single-pair basis S(m). At m = 14 (680 functions)
that basis is so close to linearly dependent that a relative 1e-17 change of b moves E'_A by 1e-3 (rule EA-3,
guard G1). Here the response basis is cut to a subset before the solve:

1. Scale the exact overlap matrix S to unit diagonal and run a greedy pivoted Cholesky on it in long double:
   at each step take the function whose part outside the span of the functions already taken has the largest
   squared norm (its "residual"), until the largest residual left is below a threshold tau. The pivot order does
   not depend on tau, and the residuals of the chosen pivots do not increase, so the subset for a smaller tau
   contains the subset for a larger one.
2. Solve the bordered system of run_ea_sep.second_order_sep on that subset, in arb at 320 bits, with psi (the
   full state, all its coefficients) projected out through the border <phi_i|psi> computed with the full S.

The subset is a set of basis functions, so for one psi and one b the value is a variational value on a smaller
response space: it can only be higher (less negative) than the value on the full basis, and it falls as tau
decreases. The noise probes are those of run_ea_sep.py (relative 1e-17 on every b_i, seed 6).

Run:  python helium/checks/r3c/ea_cond.py <psi state json> <n> <quad> [--deep=k1,...] [--deepcap=K] [--save]
          [--taus=t1,t2,...]   (other thresholds than rule EA-4's: a diagnostic, saved as eacond_*_diag<a>to<b>.json)
      (b is read from the cache file that run_ea_sep.py wrote for the same arguments)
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

import run_ea_sep  # noqa: E402

DT = np.longdouble
TAUS = (1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13, 1e-14)   # rule EA-4 (NOTES.md 4m)


def scaled_overlap_ld(S):
    """S (flint.fmpq_mat, symmetric positive definite) scaled to unit diagonal, in long double."""
    import flint
    flint.ctx.prec = 192
    Sa = flint.arb_mat(S)
    N = S.nrows()
    d = [1 / Sa[i, i].sqrt() for i in range(N)]
    out = np.empty((N, N), dtype=DT)
    for i in range(N):
        for j in range(i, N):
            v = DT((Sa[i, j] * d[i] * d[j]).str(30, radius=False))
            out[i, j] = v
            out[j, i] = v
    return out


def pivoted_cholesky(A, tau_min):
    """Greedy pivoted Cholesky of the unit-diagonal matrix A (long double), stopped when the largest residual
    left is below tau_min. Returns the pivot order and the residual of each pivot when it was taken."""
    N = A.shape[0]
    d = np.array(np.diag(A), dtype=DT)
    L = np.zeros((N, N), dtype=DT)
    free = np.ones(N, dtype=bool)
    piv, res = [], []
    for k in range(N):
        dd = np.where(free, d, DT(-1))
        j = int(np.argmax(dd))
        if dd[j] < tau_min:
            break
        piv.append(j)
        res.append(float(dd[j]))
        col = (A[:, j] - L[:, :k] @ L[j, :k]) / np.sqrt(dd[j])
        col[~free] = 0
        col[j] = np.sqrt(dd[j])
        L[:, k] = col
        d = d - col * col
        free[j] = False
    return piv, res


def subset_for(piv, res, tau):
    """The functions kept at threshold tau: the pivots taken while the residual was at least tau."""
    return [p for p, r in zip(piv, res) if r >= tau]


class Bordered:
    """The pieces of run_ea_sep.second_order_sep for the full response basis, so that subsets can be solved."""

    def __init__(self, prims, x_pad, E_str, prec=320):
        import flint
        from solver import Primitive, build_matrices
        from integrals import to_fmpq
        basis = [Primitive(a, bb, c, to_fmpq(al), to_fmpq(be)) for a, bb, c, al, be in prims]
        H, S = build_matrices(basis, 2, triplet=True)
        self.S_exact = S
        flint.ctx.prec = prec
        self.prec = prec
        self.N = len(basis)
        E = flint.arb(E_str)
        xa = flint.arb_mat([[flint.arb(v)] for v in x_pad])
        Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
        xSx = (xa.transpose() * Sa * xa)[0, 0]
        two_pi2 = 2 * flint.arb.pi() ** 2
        self.xhat = xa * (1 / (two_pi2 * xSx).sqrt())
        self.Sx = Sa * self.xhat * two_pi2
        self.A = (Sa * E - Ha) * two_pi2

    def solve(self, idx, bs):
        """Values b^T y on the response subset idx (all of it if idx is None), psi projected out."""
        import flint
        flint.ctx.prec = self.prec
        idx = list(range(self.N)) if idx is None else list(idx)
        K = len(idx)
        M = flint.arb_mat(K + 1, K + 1)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                M[p, q] = self.A[i, j]
            M[p, K] = self.Sx[i, 0]
            M[K, p] = self.Sx[i, 0]
        rhs = flint.arb_mat(K + 1, len(bs))
        bas = []
        for k, b in enumerate(bs):
            ba = flint.arb_mat([[flint.arb(np.format_float_positional(v, precision=30, unique=False))] for v in b])
            proj = (self.xhat.transpose() * ba)[0, 0]          # <psi^|h psi> with the full psi and the full b
            for p, i in enumerate(idx):
                rhs[p, k] = ba[i, 0] - self.Sx[i, 0] * proj
            bas.append(ba)
        sol = M.solve(rhs, nonstop=True)
        vals = []
        for k in range(len(bs)):
            v = flint.arb(0)
            for p, i in enumerate(idx):
                v += bas[k][i, 0] * sol[p, k].mid()
            vals.append(float(v.mid()))
        return vals


def noisy(b, rng, n=2):
    """b and n noise probes, as in run_ea_sep.py: relative 1e-17 on every component."""
    out = [b]
    for _ in range(n):
        out.append(b * (DT(1) + (DT(1e-17) * rng.standard_normal(len(b))).astype(DT)))
    return out


def main():
    t0 = time.time()
    path, n, qname = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    with open(path) as fh:
        dd = json.load(fh)
    deep, deepcap, taus, diag = (), 3, TAUS, False
    for a in sys.argv:
        if a.startswith("--deep="):
            deep = tuple(int(v) for v in a[7:].split(","))
        if a.startswith("--deepcap="):
            deepcap = int(a[10:])
        if a.startswith("--taus="):     # run 6: a diagnostic outside rule EA-4 (NOTES.md 4n), saved as eacond_*_diag<a>to<b>.json
            taus, diag = tuple(float(v) for v in a[7:].split(",")), True
    prims = run_ea_sep.response_primitives(dd["primitives"], n, deep, deepcap)
    x_pad = list(dd["x"]) + ["0"] * (len(prims) - len(dd["primitives"]))
    tag = os.path.basename(path).replace(".json", "").replace("2S3_", "") + f"_R{n}" + \
        ("_deep" + "_".join(str(k) for k in deep) if deep else "") + (f"_dc{deepcap}" if deepcap != 3 else "") + \
        f"_{qname}"
    z = np.load(os.path.join(HERE, "cache", f"sep_{tag}_b.npz"))
    b = z["b"]
    assert len(b) == len(prims)
    bs = noisy(b, np.random.default_rng(6))
    bo = Bordered(prims, x_pad, dd["energy"])
    t1 = time.time()
    A = scaled_overlap_ld(bo.S_exact)
    piv, res = pivoted_cholesky(A, min(taus))
    t2 = time.time()
    rows = []
    full = bo.solve(None, bs)
    rows.append({"tau": 0, "kept": len(prims), "E'_A": full[0], "noise shifts": [v - full[0] for v in full[1:]]})
    print(json.dumps(rows[-1]), flush=True)
    for tau in taus:
        idx = subset_for(piv, res, tau)
        v = bo.solve(sorted(idx), bs)
        rows.append({"tau": tau, "kept": len(idx), "E'_A": v[0], "noise shifts": [w - v[0] for w in v[1:]]})
        print(json.dumps(rows[-1]), flush=True)
    out = {"psi": os.path.basename(path), "N": len(prims), "quad": qname, "noise": 1e-17,
           "smallest residual taken": res[-1], "pivots taken at the smallest tau": len(piv),
           "rows": rows, "seconds_setup": round(t1 - t0, 1), "seconds_pivot": round(t2 - t1, 1),
           "seconds": round(time.time() - t0, 1)}
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}))
    if "--save" in sys.argv:
        lg = [-int(round(np.log10(t))) for t in (max(taus), min(taus))]
        name = f"eacond_{tag}" + (f"_diag{lg[0]}to{lg[1]}" if diag else "") + ".json"
        with open(os.path.join(HERE, "out", name), "w") as fh:
            json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
