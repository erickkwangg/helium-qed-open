"""R3c (blind checker), run 7: rule EC-1 for E_C (NOTES.md 5h): every point by subset solves on the stored b of
ebc_store_b.py (NOTES.md 5g), and the rule applied as written. The rule was fixed and pushed before any solve.

F(m; n; Dk) = E_C = (1/3) b^T (E S - H)^{-1} b with psi = S(m), on the P-even response run_ebc.ladder_basis(n, -1, Dk)
(Dk = the first k of the deep pairs 10240, 40960, 163840, 655360, cap 3), E = psi's energy, exact S and H from pe.py,
the solve in 320-bit arb. E - H is negative definite on this space, so no border is needed, and for one psi and one b
the value falls as the nested response grows. `apply` reads no published or lead value.

Run from the repository root:
    python helium/checks/r3c/ec_rule1.py points     # -> out/ec_rule1_points.json
    python helium/checks/r3c/ec_rule1.py apply      # -> out/ec_rule1.json
Every number is an estimate (double-precision quadrature on variational wave functions, solved in 320-bit arb).
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")

G1_MAX = 1e-9               # largest allowed noise shift of a point used (relative noise 1e-13 on b), absolute
G3_TOL = 1e-12              # a step of nested responses may rise by at most this much
R_MAX = 0.9                 # depth and psi ratios must lie below this
FLOOR = 1e-10               # steps below this in size count as converged (no ratio needed)
G6_MAX = 1e-8               # largest allowed quadrature change
NS = (6, 7, 8, 9, 10)
DEEP = (10240, 40960, 163840, 655360)
WEIGHT = 1.0 / 3.0
TAG = "_P_10_deep10240_40960_163840_655360_ladder4"
EC_N8_D1 = "ec_single_10_P_8_deep10240_ladder3.json"


def power_tail(t, r, n):
    import mpmath
    q = math.log(r) / math.log((n - 1) / n)
    return float(t * mpmath.mpf(n) ** q * mpmath.zeta(q, n + 1)), q


def tail(steps, n_last, kind):
    """(T, info, ok) for a series of steps ending at n_last. kind 'degree': the larger of the geometric and the
    power-law tail; kind 'geo': geometric. Steps below FLOOR in size count as converged (T = 0)."""
    t, tp, tpp = steps[n_last], steps[n_last - 1], steps.get(n_last - 2)
    if abs(t) < FLOOR and abs(tp) < FLOOR:
        return 0.0, {"converged": True}, True
    r = t / tp if tp != 0 else float("inf")
    if kind == "geo":
        ok = 0 < r < R_MAX
        return (t * r / (1 - r) if ok else None), {"r": r}, ok
    rp = tp / tpp if tpp not in (None, 0) else None
    ok = 0 < r < (n_last - 1) / n_last and (rp is None or 0 < rp < 1)
    if not ok:
        return None, {"r": r, "r'": rp}, False
    T_geo = t * r / (1 - r)
    T_pow, q = power_tail(t, r, n_last)
    return (T_pow if abs(T_pow) >= abs(T_geo) else T_geo), {"r": r, "r'": rp, "T_geo": T_geo, "T_pow": T_pow, "q": q}, ok


def apply(P):
    """Rule EC-1. P: name -> (value, noise): F14_n{n} (n = 6..10, D4), F14_n{n}_D{k} (n = 8..10, k = 0..3),
    F10_n{n}, F12_n{n} (n = 8..10, D4), Q10_n8_D1 (psi S(10), n = 8, D1, ladder4) and L3_n8_D1 (the same, ladder3)."""
    need = [f"F14_n{n}" for n in NS] + [f"F14_n{n}_D{k}" for n in (8, 9, 10) for k in range(4)] + \
        [f"F{m}_n{n}" for m in (10, 12) for n in (8, 9, 10)] + ["Q10_n8_D1", "L3_n8_D1"]
    out = {"missing": [k for k in need if k not in P]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {k: P[k][0] for k in P}
    nz = {k: P[k][1] for k in P}
    ok_n = [n for n in NS if all(nz[f"F14_n{j}"] <= G1_MAX for j in NS if j <= n)]
    ns = max(n for n in ok_n if n >= 8) if any(n >= 8 for n in ok_n) else None
    out["n*"] = ns
    if ns is None:
        out["outcome"] = "no value: G1 fails below n = 8"
        return out

    def depth(k):
        return f"F14_n{ns}" if k == 4 else f"F14_n{ns}_D{k}"
    g = {}
    t = {n: v[f"F14_n{n}"] - v[f"F14_n{n - 1}"] for n in NS[1:] if n <= ns}
    d = {k: v[depth(k)] - v[depth(k - 1)] for k in range(1, 5)}
    psi = {10: v[f"F10_n{ns}"], 12: v[f"F12_n{ns}"], 14: v[f"F14_n{ns}"]}
    s = {1: psi[12] - psi[10], 2: psi[14] - psi[12]}
    dq = v["Q10_n8_D1"] - v["L3_n8_D1"]
    used = [f"F14_n{n}" for n in NS if n <= ns] + [depth(k) for k in range(5)] + [f"F10_n{ns}", f"F12_n{ns}"]
    g["G1 rounding"] = all(nz[k] <= G1_MAX for k in used)
    g["G3 monotone"] = all(x <= G3_TOL for x in list(t.values()) + list(d.values()))
    T_deg, i_deg, ok_deg = tail(t, ns, "degree")
    T_d, i_d, ok_d = tail(d, 4, "geo")
    if abs(s[1]) < FLOOR and abs(s[2]) < FLOOR:
        T_psi, i_psi, ok_psi = 0.0, {"converged": True}, True
    else:
        r_psi = s[2] / s[1] if s[1] != 0 else float("inf")
        ok_psi = s[1] * s[2] > 0 and r_psi < R_MAX
        T_psi, i_psi = (s[2] * r_psi / (1 - r_psi) if ok_psi else None), {"r_psi": r_psi}
    g["G4 depth"] = ok_d
    g["G5 degree"] = ok_deg
    g["G6 quadrature"] = abs(dq) <= G6_MAX
    g["G8 psi"] = ok_psi
    out.update({"degree steps": t, "degree": i_deg, "depth steps": d, "depth": i_d, "psi steps": s, "psi": i_psi,
                "dq": dq, "guards": g})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out
    d_noise = max(nz[k] for k in used)
    V = v[f"F14_n{ns}"] + T_deg + T_d + T_psi
    parts = {"degree: 2|t| + |T_deg|": 2 * abs(t[ns]) + abs(T_deg), "depth: 2|d4| + |T_d|": 2 * abs(d[4]) + abs(T_d),
             "psi: 2|s2| + |T_psi|": 2 * abs(s[2]) + abs(T_psi), "quadrature |dq|": abs(dq), "d_noise": d_noise}
    u = sum(parts.values())
    out.update({"T_deg": T_deg, "T_d": T_d, "T_psi": T_psi, "base F(14; n*; D4)": v[f"F14_n{ns}"], "V": V, "u": u,
                "u parts": parts, "outcome": "value"})
    return out


class Plain:
    """(E S - H) pi^2 on the full P-even basis, so that subsets can be solved (no border)."""

    def __init__(self, prims, sign, E_str, prec=320):
        import flint
        import pe
        from solver import Primitive
        from integrals import to_fmpq
        basis = [Primitive(a, bb, c, to_fmpq(al), to_fmpq(be)) for a, bb, c, al, be in prims]
        H, S = pe.build_matrices(basis, 2, sign)
        flint.ctx.prec = prec
        self.prec = prec
        self.A = (flint.arb_mat(S) * flint.arb(E_str) - flint.arb_mat(H)) * flint.arb.pi() ** 2

    def solve(self, idx, bs):
        import flint
        flint.ctx.prec = self.prec
        K = len(idx)
        M = flint.arb_mat(K, K)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                M[p, q] = self.A[i, j]
        rhs = flint.arb_mat(K, len(bs))
        for k, b in enumerate(bs):
            for p, i in enumerate(idx):
                rhs[p, k] = flint.arb(repr(float(b[i])))
        sol = M.solve(rhs, nonstop=True)
        vals = []
        for k, b in enumerate(bs):
            tot = flint.arb(0)
            for p, i in enumerate(idx):
                tot += flint.arb(repr(float(b[i]))) * sol[p, k]
            vals.append(WEIGHT * float(tot.mid()))
        return vals


def points():
    sys.path.insert(0, HERE)
    sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))
    import run_ebc
    t0 = time.time()
    rows = {}

    def keyed(fs):
        return [(f.a, f.b, f.c, str(f.alpha), str(f.beta)) for f in fs]
    for m in (10, 12, 14):
        z = np.load(os.path.join(OUT, "b_vectors", f"ebc_C_single_{m}{TAG}_b.npz"))
        prims = json.loads(str(z["prims"]))
        b = z["b"]
        rng = np.random.default_rng(3)
        bs = [b] + [b * (1 + 1e-13 * rng.standard_normal(len(b))) for _ in range(2)]
        pl = Plain(prims, -1, str(z["energy"]))
        where = {tuple(p): i for i, p in enumerate(prims)}
        want = {f"F{m}_n{n}": (n, DEEP) for n in ((6, 7, 8, 9, 10) if m == 14 else (8, 9, 10))}
        if m == 14:
            want.update({f"F14_n{n}_D{k}": (n, DEEP[:k]) for n in (8, 9, 10) for k in range(4)})
        if m == 10:
            want["Q10_n8_D1"] = (8, DEEP[:1])
        for name, (n, deep) in want.items():
            idx = sorted(where[k] for k in keyed(run_ebc.ladder_basis(n, -1, deep)))
            vals = pl.solve(idx, bs)
            rows[name] = [vals[0], max(abs(w - vals[0]) for w in vals[1:])]
            print(json.dumps({"point": name, "N": len(idx)}), flush=True)    # values are read only after the run
    with open(os.path.join(OUT, EC_N8_D1)) as fh:
        rows["L3_n8_D1"] = [json.load(fh)["E"], 0.0]
    res = {"rule": "EC-1 (NOTES.md 5h)", "points": rows, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "ec_rule1_points.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def main():
    if sys.argv[1:] == ["points"]:
        points()
        return
    with open(os.path.join(OUT, "ec_rule1_points.json")) as fh:
        P = {k: tuple(x) for k, x in json.load(fh)["points"].items()}
    res = apply(P)
    for key in ("degree steps", "depth steps", "psi steps"):
        if key in res:
            res[key] = {str(k): x for k, x in res[key].items()}
    res = {"rule": "EC-1 (NOTES.md 5h)", "points": {k: list(x) for k, x in P.items()}, **res}
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "ec_rule1.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
