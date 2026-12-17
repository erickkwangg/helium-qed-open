"""R3c (blind checker), run 9: rule EB-1 for E_B (NOTES.md 5o). The rule was fixed and pushed before any solve on its
stored vectors; `apply` applies it as written and reads no published or lead value.

F(m; n; Dk) = E_B with psi = S(m) on the response space spanned by run_ebc.ladder_basis(n, +1, Dk) (Dk = the first k of the
deep pairs 10240, 40960, 163840, 655360, cap 3) and chi_s' (eb_sing kind 'sum', NOTES.md 5m) with a free coefficient:

    F = (2/3) [ b^T u - (beta + a^T u)^2 / (alpha + a^T v) ],   u = A^-1 b, v = A^-1 a,

with A = (E S - H) pi^2 exact (pe.py) on the subset, E = psi's energy, b_k = Int w f_k G_B, a_k = k(f_k, y_s'),
alpha = k(y_s', y_s'), beta = Int w G_B y_s' (eb_store.py). This bordered form is the solve of eb_sing.augmented_solve
(test), but one factorization serves the value, the plain value b^T u, and every noise probe. The coefficient of chi_s'
is z = -(beta + a^T u)/(alpha + a^T v). Noise of a point: the larger shift under two probes, relative 1e-13 on every
b_k, a_k, alpha and beta (seed 3, the probes of eb_trial.py).

Run from the repository root, after the stores of NOTES.md 5o (eb_store.py) exist:
    python helium/checks/r3c/eb_rule1.py points <m>     # m = 10, 12, 14, 16 -> out/eb_rule1_points_<m>.json
    python helium/checks/r3c/eb_rule1.py points 14 main ; ... points 14 c11    # the S(14) job in two parallel parts
    python helium/checks/r3c/eb_rule1.py apply          # -> out/eb_rule1.json
Every number is an estimate (double-precision quadrature on variational wave functions, solved in 320-bit arb).
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

import ec_rule1 as r1  # noqa: E402

WEIGHT = 2.0 / 3.0
NS = (6, 7, 8, 9, 10)
DEEP = (10240, 40960, 163840, 655360)
G1_MAX = 1e-8         # largest allowed noise shift of a point used, absolute (NOTES.md 5o says why not EC-1's 1e-9)
G3_TOL = 1e-12        # a step of nested responses may rise by at most this much
R_MAX = 0.9           # depth and psi ratios must lie below this
FLOOR = 1e-10         # two last steps below this in size count as converged
G6_MAX = 1e-8         # largest allowed quadrature change, for chi_s' (dq) and for b (dq_b)
COEF_TOL = 0.05       # G7: the coefficient of chi_s' at the base point lies within this of 1
SMALL = 0.1           # the psi direction is small if s_max <= SMALL * U_deg (rule EC-2)
CHECK_NOISE = 0.1     # the noise of the degree check point must be at most CHECK_NOISE * u
REPRO_MAX = 1e-13     # G11: the n = 10 restriction of the C11 solve against F(14; 10; D4)
STORE = "eb_single_{m}_P_{n}_deep10240_40960_163840_655360_{qb}_{qs}_sum{extra}.npz"
EB_5D = "eb_single_10_P_8_deep10240_ladder3.json"   # 5d's plain point, psi S(10), n = 8, D1, b by ladder3


def store_path(m, qb="ladder4", qs="ladder4q30", extra="", n=10):
    return os.path.join(OUT, "b_vectors", STORE.format(m=m, n=n, qb=qb, qs=qs, extra=extra))


def keyed(fs):
    return [(f.a, f.b, f.c, str(f.alpha), str(f.beta)) for f in fs]


class Bordered:
    """Subset solves of E_B with chi_s' in the bordered form; A = (E S - H) pi^2 from ec_rule1.Plain (sign +1)."""

    def __init__(self, prims, E_str, prec=320):
        self.pl = r1.Plain(prims, +1, E_str, prec)
        self.prec = prec

    def solve(self, idx, sets):
        """sets: (b, a_k, alpha, beta) tuples over the full basis. Returns, per set, (F, plain, coefficient of chi_s'), F and
        plain with the weight 2/3."""
        import flint
        flint.ctx.prec = self.prec
        A = self.pl.A
        K = len(idx)
        M = flint.arb_mat(K, K)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                M[p, q] = A[i, j]
        rhs = flint.arb_mat(K, 2 * len(sets))
        for s, (b, a, _, _) in enumerate(sets):
            for p, i in enumerate(idx):
                rhs[p, 2 * s] = flint.arb(repr(float(b[i])))
                rhs[p, 2 * s + 1] = flint.arb(repr(float(a[i])))
        sol = M.solve(rhs, nonstop=True)
        out = []
        for s, (_, _, al, be) in enumerate(sets):
            bu, au, av = flint.arb(0), flint.arb(0), flint.arb(0)
            for p in range(K):
                bu += rhs[p, 2 * s] * sol[p, 2 * s]
                au += rhs[p, 2 * s + 1] * sol[p, 2 * s]
                av += rhs[p, 2 * s + 1] * sol[p, 2 * s + 1]
            schur = flint.arb(repr(float(al))) + av
            num = flint.arb(repr(float(be))) + au
            out.append((WEIGHT * float((bu - num ** 2 / schur).mid()), WEIGHT * float(bu.mid()),
                        float((-num / schur).mid())))
        return out


def probe_sets(b, a_k, alpha, beta):
    """The point's own set and two noise probes, relative 1e-13 on every entry (seed 3, as eb_trial.py)."""
    rng = np.random.default_rng(3)
    sets = [(b, a_k, float(alpha), float(beta))]
    for _ in range(2):
        e = lambda x: x * (1 + 1e-13 * rng.standard_normal(np.shape(x)))   # noqa: E731
        sets.append((e(b), e(a_k), float(e(np.array(alpha))), float(e(np.array(beta)))))
    return sets


def solve_named(bo, sets, want):
    """want: name -> index list. Returns name -> [F, noise, plain, coefficient]."""
    rows = {}
    for name, idx in want.items():
        res = bo.solve(idx, sets)
        F, plain, coef = res[0]
        noise = max(abs(r[0] - F) for r in res[1:])
        if not all(np.isfinite([F, plain, coef, noise])):
            F, noise = float("nan"), float("inf")
        rows[name] = [F, noise, plain, coef]
        print(json.dumps({"point": name, "N": len(idx) + 1}), flush=True)    # values are read only after the run
    return rows


def apply(P):
    """Rule EB-1 (NOTES.md 5o). P: name -> (F, noise, plain, coefficient) for the names of `need` below."""
    need = [f"F14_n{n}" for n in NS] + [f"F14_n{n}_D{k}" for n in (8, 9, 10) for k in range(4)] + \
        [f"F{m}_n{n}" for m in (10, 12) for n in (8, 9, 10)] + ["F10_n8_D1", "Q10_n10", "L3_n8_D1"] + \
        [f"C16_n{n}" for n in (8, 9, 10)] + ["C11", "C11_repro10", "store_consistent"]
    out = {"missing": [k for k in need if k not in P]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {k: P[k][0] for k in P}
    nz = {k: P[k][1] for k in P}
    ok_n = [n for n in NS if all(nz[f"F14_n{j}"] <= G1_MAX for j in NS if j <= n)]
    ns = max((n for n in ok_n if n >= 8), default=None)
    out["n*"] = ns
    if ns is None:
        out["outcome"] = "no value: G1 fails below n = 8"
        return out

    def depth(k):
        return f"F14_n{ns}" if k == 4 else f"F14_n{ns}_D{k}"
    g = {}
    t = {n: v[f"F14_n{n}"] - v[f"F14_n{n - 1}"] for n in NS[1:] if n <= ns}
    d = {k: v[depth(k)] - v[depth(k - 1)] for k in range(1, 5)}
    s = {1: v[f"F12_n{ns}"] - v[f"F10_n{ns}"], 2: v[f"F14_n{ns}"] - v[f"F12_n{ns}"]}
    dq = v["Q10_n10"] - v["F10_n10"]
    dq_b = P["F10_n8_D1"][2] - v["L3_n8_D1"]
    coef = P[f"F14_n{ns}"][3]
    used = [f"F14_n{n}" for n in NS if n <= ns] + [depth(k) for k in range(5)] + [f"F10_n{ns}", f"F12_n{ns}"]
    g["G1 rounding"] = all(nz[k] <= G1_MAX for k in used)
    g["G3 monotone"] = all(x <= G3_TOL for x in list(t.values()) + list(d.values()))
    T_deg, i_deg, ok_deg = r1.tail(t, ns, "degree")
    T_d, i_d, ok_d = r1.tail(d, 4, "geo")
    g["G4 depth"] = ok_d
    g["G5 degree"] = ok_deg
    g["G6 quadrature"] = abs(dq) <= G6_MAX and abs(dq_b) <= G6_MAX and nz["Q10_n10"] <= G1_MAX
    g["G7 coefficient of chi_s'"] = abs(coef - 1) <= COEF_TOL
    out.update({"degree steps": t, "degree": i_deg, "depth steps": d, "depth": i_d, "psi steps": s, "dq": dq,
                "dq_b": dq_b, "coefficient": coef})
    if not (ok_deg and ok_d):
        out["guards"] = g
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out
    s_max = max(abs(s[1]), abs(s[2]))
    U_deg = 2 * abs(t[ns]) + abs(T_deg)
    if s_max <= SMALL * U_deg:
        T_psi, U_psi, ok_psi = 0.0, 2 * s_max, True
        i_psi = {"small": True, "s_max": s_max, "U_deg": U_deg}
    elif abs(s[1]) < FLOOR and abs(s[2]) < FLOOR:
        T_psi, U_psi, ok_psi = 0.0, 2 * s_max, True
        i_psi = {"small": False, "converged": True}
    else:
        r_psi = s[2] / s[1] if s[1] != 0 else float("inf")
        ok_psi = s[1] * s[2] > 0 and r_psi < R_MAX
        T_psi = s[2] * r_psi / (1 - r_psi) if ok_psi else None
        U_psi = 2 * abs(s[2]) + abs(T_psi) if ok_psi else None
        i_psi = {"small": False, "r_psi": r_psi}
    g["G8 psi"] = ok_psi
    out["psi"] = i_psi
    if not all(g.values()):
        out["guards"] = g
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out
    d_noise = max(nz[k] for k in used)
    V = v[f"F14_n{ns}"] + T_deg + T_d + T_psi
    parts = {"degree: 2|t| + |T_deg|": U_deg, "depth: 2|d4| + |T_d|": 2 * abs(d[4]) + abs(T_d),
             "psi: " + ("2 s_max" if i_psi.get("small") or i_psi.get("converged") else "2|s2| + |T_psi|"): U_psi,
             "quadrature |dq| + |dq_b|": abs(dq) + abs(dq_b), "d_noise": d_noise}
    u = sum(parts.values())
    s3 = v[f"C16_n{ns}"] - v[f"F14_n{ns}"]
    nxt = (v["C11"], nz["C11"]) if ns == 10 else (v[f"F14_n{ns + 1}"], nz[f"F14_n{ns + 1}"])
    t_next = nxt[0] - v[f"F14_n{ns}"]
    repro = v["C11_repro10"] - v["F14_n10"]
    g["G9 psi check"] = abs(s3) <= U_psi and nz[f"C16_n{ns}"] <= G1_MAX
    g["G10 degree check"] = -abs(t[ns]) <= t_next <= G3_TOL and nxt[0] >= V - u and nxt[1] <= CHECK_NOISE * u
    g["G11 reproduction"] = abs(repro) <= REPRO_MAX and v["store_consistent"] == 1.0
    out.update({"T_deg": T_deg, "T_d": T_d, "T_psi": T_psi, "base F(14; n*; D4)": v[f"F14_n{ns}"], "V": V, "u": u,
                "u parts": parts, "checks": {"s3": s3, "U_psi": U_psi, "noise C16": nz[f"C16_n{ns}"],
                                             "t_next": t_next, "next point": nxt[0], "V - u": V - u,
                                             "noise next": nxt[1], "reproduction": repro}, "guards": g})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        for k in ("V", "u"):
            out["rejected " + k] = out.pop(k)
        return out
    out["outcome"] = "value"
    return out


def load_store(path):
    z = np.load(path)
    return (json.loads(str(z["prims"])), z["b"], z["a_k"], float(z["alpha"]), float(z["beta"]), str(z["energy"]),
            str(z["kind"]))


def points(m, part="all"):
    """part (psi S(14) only): 'main' (the F(14; ..) points), 'c11' (the degree check point), or 'all'; they write
    out/eb_rule1_points_14.json and out/eb_rule1_points_14c11.json, so the two can run in parallel."""
    sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))
    import run_ebc
    t0 = time.time()
    prims, b, a_k, alpha, beta, energy, kind = load_store(store_path(m))
    assert kind == "sum"
    where = {tuple(p): i for i, p in enumerate(prims)}

    def idx(n, deep, wh=where):
        return sorted(wh[k] for k in keyed(run_ebc.ladder_basis(n, +1, deep)))
    bo = Bordered(prims, energy) if part != "c11" else None
    rows = {}
    if m == 14 and part == "c11":
        want = {}
    elif m == 14:
        want = {f"F14_n{n}": idx(n, DEEP) for n in NS}
        want.update({f"F14_n{n}_D{k}": idx(n, DEEP[:k]) for n in (8, 9, 10) for k in range(4)})
    elif m == 16:
        want = {f"C16_n{n}": idx(n, DEEP) for n in (8, 9, 10)}
    else:
        want = {f"F{m}_n{n}": idx(n, DEEP) for n in (8, 9, 10)}
        if m == 10:
            want["F10_n8_D1"] = idx(8, DEEP[:1])
    if want:
        rows.update(solve_named(bo, probe_sets(b, a_k, alpha, beta), want))
    if m == 10:
        # quadrature check: the same psi and basis, b by ladder5 and chi_s' by ladder4q40 (same A: same basis and E)
        pq, bq, aq, alq, beq, eq, kq = load_store(store_path(10, "ladder5", "ladder4q40"))
        assert pq == prims and eq == energy and kq == "sum"
        rows.update(solve_named(bo, probe_sets(bq, aq, alq, beq), {"Q10_n10": idx(10, DEEP)}))
        with open(os.path.join(OUT, EB_5D)) as fh:
            rows["L3_n8_D1"] = [json.load(fh)["E"], 0.0, None, None]
    if m == 14 and part != "main":
        # degree check point C11: the stored n = 10 vectors joined with those of the functions the n = 11 ladder adds,
        # on a matrix built anew for the joined basis
        px, bx, ax, alx, bex, ex, kx = load_store(store_path(14, extra="_extra_n10", n=11))
        same = 1.0 if (abs(alx - alpha) <= 1e-14 * abs(alpha) and abs(bex - beta) <= 1e-14 * abs(beta) and ex == energy
                       and kx == "sum" and not set(map(tuple, px)) & set(where)) else 0.0
        with open(os.path.join(HERE, "cache", "2S3_single_14.json")) as fh:
            same = same if json.load(fh)["energy"] == energy else 0.0
        zc = np.load(os.path.join(OUT, "b_vectors", "ebc_C_single_14_P_10_deep10240_40960_163840_655360_ladder4_b.npz"))
        same = same if str(zc["energy"]) == energy else 0.0             # the S(14) of E_C's b (run 7)
        allp = prims + px
        wa = {tuple(p): i for i, p in enumerate(allp)}
        bo2 = Bordered(allp, energy)
        rows.update(solve_named(bo2, probe_sets(np.concatenate([b, bx]), np.concatenate([a_k, ax]), alpha, beta),
                                {"C11": idx(11, DEEP, wa), "C11_repro10": idx(10, DEEP, wa)}))
        rows["store_consistent"] = [same, 0.0, None, None]
    res = {"rule": "EB-1 (NOTES.md 5o)", "psi": f"S({m})", "points": rows, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, f"eb_rule1_points_{m}{'c11' if part == 'c11' else ''}.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def main():
    if sys.argv[1] == "points":
        points(int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else "all")
        return
    P = {}
    for m in ("10", "12", "14", "14c11", "16"):
        if m == "14c11" and not os.path.exists(os.path.join(OUT, "eb_rule1_points_14c11.json")):
            continue                     # 'points 14 all' wrote C11 into eb_rule1_points_14.json
        with open(os.path.join(OUT, f"eb_rule1_points_{m}.json")) as fh:
            P.update({k: tuple(x) for k, x in json.load(fh)["points"].items()})
    res = apply(P)
    for key in ("degree steps", "depth steps", "psi steps"):
        if key in res:
            res[key] = {str(k): x for k, x in res[key].items()}
    res = {"rule": "EB-1 (NOTES.md 5o)", "points": {k: list(x) for k, x in P.items()}, **res}
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "eb_rule1.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
