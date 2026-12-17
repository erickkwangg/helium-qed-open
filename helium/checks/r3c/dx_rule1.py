"""R3c (blind checker), run 24: the p1.p2 parts D_B and D_C of PYP16's E_ii and E_iii (arXiv:1610.04060v1, eq. labels `Eii`,
`Eiii`; NOTES.md 8au, 8av): the derivative of the infinite-mass E_X under H -> H + lambda p1.p2, with E, phi and the resolvent
moving (the p1.p2 share of the first two terms of `Eii`, `Eiii`; the T share is -5 E_X by dilation):

    D_X = w [ 2 b1^T c + c^T (K - k S) pi^2 c ],   c = A^-1 b,   A = (E S - H) pi^2,

with b the stored source of E_X (rule EB-2's or EC-2's store), b1 the same source with phi replaced by
phi1 = (E - H)'^-1 (p1.p2 - k) phi (dx_store.py), k = <p1.p2>, K the exact p1.p2 matrix on the P-even ladder (pe.build_mp,
derive_eii.py (6)), S and H exact (pe.py), all solved in 320-bit arb; w = 2/3 (B, sign +1) or 1/3 (C, sign -1).
The points use the subsets and the rule structure of XBC-1 (xbc_rule1.apply_term). Nothing here reads a published or lead value.

Run from the repository root:
    python helium/checks/r3c/dx_rule1.py points B|C    # -> out/dx_rule1_points_<B|C>.json
    python helium/checks/r3c/dx_rule1.py apply         # -> out/dx_rule1.json
Every number is an estimate, in units of m alpha^6 per unit m/M, for the atom's level.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
BV = os.path.join(OUT, "b_vectors")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import xbc_rule1 as xr  # noqa: E402

DEEP, DTAG, NS = xr.DEEP, xr.DTAG, xr.NS
TERMS = xr.TERMS


def d_path(term, m, quad="ladder4", extra=False):
    n = 11 if extra else 10
    return os.path.join(BV, f"dx_{term}_single_{m}_P_{n}{DTAG}_{quad}{'_extra_n10' if extra else ''}_b1.npz")


def load_pair(term, m, quad="ladder4", extra=False):
    """(prims, b, b1, energy string, <p1.p2> string, consistent?)."""
    zx, zd = np.load(xr.x_path(term, m, quad, extra)), np.load(d_path(term, m, quad, extra))
    px, pd = json.loads(str(zx["prims"])), json.loads(str(zd["prims"]))
    ok = px == pd and str(zx["energy"]) == str(zd["energy"])
    return px, zx["b"], zd["b1"], str(zx["energy"]), str(zd["p_mean"]), ok


class Deriv:
    """S, H and K = p1.p2 (exact, pe.py) on a P-even basis, built once; for a subset, E and k: c = A^-1 b and
    D = w [2 b1^T c + c^T (K - k S) pi^2 c] for each (b, b1) pair, in one factorization."""

    def __init__(self, prims, sign, w, prec=320, mats=None):
        import flint
        import pe
        from solver import Primitive
        from integrals import to_fmpq
        basis = [Primitive(a, bb, c, to_fmpq(al), to_fmpq(be)) for a, bb, c, al, be in prims]
        if mats is None:
            H, S = pe.build_matrices(basis, 2, sign)
            K = pe.build_mp(basis, sign)
        else:
            H, S, K = mats
        flint.ctx.prec = prec
        self.prec, self.w = prec, w
        self.H, self.S, self.K = flint.arb_mat(H), flint.arb_mat(S), flint.arb_mat(K)

    def solve(self, E_str, k_str, idx, pairs):
        import flint
        flint.ctx.prec = self.prec
        pi2 = flint.arb.pi() ** 2
        E, kk = flint.arb(E_str), flint.arb(k_str)
        n = len(idx)
        M = flint.arb_mat(n, n)
        Kd = flint.arb_mat(n, n)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                M[p, q] = (self.S[i, j] * E - self.H[i, j]) * pi2
                Kd[p, q] = (self.K[i, j] - kk * self.S[i, j]) * pi2
        rhs = flint.arb_mat(n, len(pairs))
        for t, (b, _) in enumerate(pairs):
            for p, i in enumerate(idx):
                rhs[p, t] = flint.arb(repr(float(b[i])))
        C = M.solve(rhs, nonstop=True)
        KC = Kd * C
        vals = []
        for t, (_, b1) in enumerate(pairs):
            tot = flint.arb(0)
            for p, i in enumerate(idx):
                tot += 2 * flint.arb(repr(float(b1[i]))) * C[p, t] + C[p, t] * KC[p, t]
            vals.append(self.w * float(tot.mid()))
        return vals


def with_probes(b, b1, extra_pairs=()):
    rng = np.random.default_rng(3)
    out = [(b, b1)]
    for _ in range(2):
        out.append((b * (1 + 1e-13 * rng.standard_normal(len(b))), b1 * (1 + 1e-13 * rng.standard_normal(len(b1)))))
    return out + list(extra_pairs)


def points(term):
    import run_ebc
    t0 = time.time()
    T = TERMS[term]
    sign = T["sign"]
    rows, consistent = {}, {}
    p14, b14, d14, e14, k14, ok = load_pair(term, 14)
    consistent["S14 n10 ladder4"] = ok
    qp, qb, qd, qe, qk, ok = load_pair(term, 14, "ladder5")
    consistent["S14 n10 ladder5"] = ok and qp == p14 and qe == e14 and qk == k14
    ep, eb, ed, ee, ek, ok = load_pair(term, 14, extra=True)
    consistent["S14 n11 extra"] = ok and ee == e14 and ek == k14
    allp = p14 + ep
    consistent["n11 = ladder_basis(11)"] = sorted(map(tuple, allp)) == sorted(xr.keyed(run_ebc.ladder_basis(11, sign, DEEP)))
    consistent["n10 = ladder_basis(10), in order"] = [tuple(p) for p in p14] == xr.keyed(run_ebc.ladder_basis(10, sign, DEEP))
    der = Deriv(allp, sign, T["w"])
    where = {tuple(p): i for i, p in enumerate(allp)}

    def idx(n, deep):
        return sorted(where[k] for k in xr.keyed(run_ebc.ladder_basis(n, sign, deep)))
    fb, fd = np.concatenate([b14, eb]), np.concatenate([d14, ed])
    for n in NS:
        extra = [(np.concatenate([qb, eb]), np.concatenate([qd, ed]))] if n == 10 else []
        vals = der.solve(e14, k14, idx(n, DEEP), with_probes(fb, fd, extra))
        rows[f"F14_n{n}"] = xr.value_noise(vals)
        if n == 10:
            rows["Fq14_n10"] = [vals[3], 0.0]
        print(json.dumps({"term": term, "point": f"F14_n{n}"}), flush=True)    # values are read only after the run
    for k in range(4):
        rows[f"F14_n10_D{k}"] = xr.value_noise(der.solve(e14, k14, idx(10, DEEP[:k]), with_probes(fb, fd)))
        print(json.dumps({"term": term, "point": f"F14_n10_D{k}"}), flush=True)
    rows["C11"] = xr.value_noise(der.solve(e14, k14, idx(11, DEEP), with_probes(fb, fd)))
    print(json.dumps({"term": term, "point": "C11"}), flush=True)
    for m in (10, 12, 16):
        if not os.path.exists(d_path(term, m)):
            continue
        pm, bm, dm, em, km, ok = load_pair(term, m)
        consistent[f"S{m} n10 ladder4"] = ok and pm == p14
        n10 = list(range(len(p14)))
        z = np.zeros(len(ep))
        name = f"C{m}" if m == 16 else f"F{m}_n10"
        rows[name] = xr.value_noise(der.solve(em, km, n10, with_probes(np.concatenate([bm, z]), np.concatenate([dm, z]))))
        print(json.dumps({"term": term, "point": name}), flush=True)
    res = {"rule": "DX-1 (NOTES.md 8av)", "term": "D_" + term, "points": rows, "consistent": consistent,
           "k = <p1.p2> (S(14))": k14, "N": {"n10": len(p14), "n11 extra": len(ep)}, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, f"dx_rule1_points_{term}.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def main():
    if sys.argv[1] == "points":
        points(sys.argv[2])
        return
    res = {"rule": "DX-1 (NOTES.md 8av)"}
    for term in ("B", "C"):
        with open(os.path.join(OUT, f"dx_rule1_points_{term}.json")) as fh:
            z = json.load(fh)
        P = {k: tuple(x) for k, x in z["points"].items()}
        r = xr.apply_term(P, z["consistent"])
        r["degree steps"] = {str(k): x for k, x in r["degree steps"].items()}
        res["D_" + term] = r
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "dx_rule1.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
