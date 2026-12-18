"""R3c (blind checker), run 31: rule EI-1 for E_i of PYP16 (arXiv:1610.04060v1, eq. label `Ei`) for helium 2³S (NOTES.md 8bw),
fixed and pushed before any of its stores was read. E_i = dg/dlambda, the derivative of E'_A's regularized second-order value
g = <H_R G' H_R> under H -> H + lambda P^2/2 (NOTES.md 8bo, 8bp; P-123: the middle H_R is the expression `61`), in units of
m alpha^6 per unit m/M (m/M: electron over nuclear mass), He(2³S) alone (the He+(1s) part is taken at the row, NOTES.md 8aq).

D(m; n; Dk; c): dg/dlambda at psi = S(14) on the response S(m) + the steep pairs of P(n) + the deep pairs Dk at cap c (3 unless
stated), Dk = the first k of (10240, 40960, 163840, 655360, 2621440): the subsets of rule EA-5's union of 948 functions, so every
point is a subset solve (ei_bordered.EIBordered) on one store of b and b1 (ei_store.py store 14 union).

  python helium/checks/r3c/ei_rule1.py points     # the subset solves -> out/ei_rule1_points.json (values are not printed)
  python helium/checks/r3c/ei_rule1.py trials     # run 32: re-read the trial files (S10_R10, Q4, Q5) into that file
  python helium/checks/r3c/ei_rule1.py apply      # the rule -> out/ei_rule1.json

Every number is an estimate (long-double quadrature on variational wave functions, solved in 320-bit arb).
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")

E4 = -2.16447799            # E^(4) of 2³S in m alpha^4 (NOTES.md section 3, run 1)
E41_14 = None               # E^(4,1) at psi = S(14) from out/r4_point_14_std.json (rule MR4-3's base point; read in load_e41)
G1_MAX = 1e-6               # largest allowed probe noise of a point used (8bw: dg/dlambda's noise is ~8x g's at T(8; 8))
G2A_MAX = 1e-5              # |x^T b - E^(4)|
G2B_MAX = 1e-4              # |F1 - E41(14)|, F1 = x^T b1 + x1^T b (NOTES.md 8bu)
G2C_MAX = 1e-12             # the union store's b against rule EA-5's stored b, relative, every component
R_MAX = 0.9
RD_SPREAD = 0.05
G6_MAX = 1e-5               # |dq|
G7_MAX = 5e-4               # |X5|
MS = (8, 9, 10, 11, 12, 13)
DEEP5 = (10240, 40960, 163840, 655360, 2621440)
TAG = "_R8_deep10240_40960_163840_655360_ladder4"


def load_e41():
    with open(os.path.join(OUT, "r4_point_14_std.json")) as fh:
        return json.load(fh)["values"]["E41"]


def power_tail(t, r, m):
    """Sum of the steps beyond m if they fall like a power of m: t_k = t (m/k)^q, q from r = t_m/t_(m-1) = ((m-1)/m)^q."""
    import mpmath
    q = math.log(r) / math.log((m - 1) / m)
    return float(t * mpmath.mpf(m) ** q * mpmath.zeta(q, m + 1)), q


def one_sign(xs):
    return all(x > 0 for x in xs) or all(x < 0 for x in xs)


def apply(P, e41, g2c_max=G2C_MAX, force=False):
    """Rule EI-1 (NOTES.md 8bw). P: name -> (value, noise) for the points of `points`, plus "first" -> (x^T b, F1),
    "store b rel" -> (largest relative difference of the union's b from EA-5's stored b, 0), and the psi and quadrature points
    "S10_R10", "S12_R10" (psi = S(10), S(12) on the response F10's), "Q4", "Q5" (T(8; 6) on ladder4 and ladder5).
    Run 33, for rule EI-2 (ei_rule2.py, NOTES.md 8by); EI-1 itself is unchanged by the defaults: g2c_max is the limit of G2's
    third clause on P["store b rel"]; force=True forms V and u even when a guard fails (the outcome still names the failed
    guards), so that EI-2 can form the value of a variant of the points."""
    need = [f"F{m}" for m in MS] + [f"F{m}_D{k}" for m in (12, 13) for k in (0, 1, 2, 3, 5)] + \
        ["G12", "G13", "F10_D0", "first", "store b rel", "S10_R10", "S12_R10", "Q4", "Q5"]
    out = {"missing": [k for k in need if k not in P]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {k: P[k][0] for k in P}
    nz = {k: P[k][1] for k in P}
    ms = 13 if nz["F13"] <= G1_MAX else 12
    out["m*"] = ms

    def depth(k):
        return f"F{ms}" if k == 4 else f"F{ms}_D{k}"

    t = {m: v[f"F{m}"] - v[f"F{m - 1}"] for m in MS[1:] if m <= ms}
    t_last, r, r_prev = t[ms], t[ms] / t[ms - 1], t[ms - 1] / t[ms - 2]
    d = {k: v[depth(k)] - v[depth(k - 1)] for k in range(1, 6)}
    r_d, r_d_prev = d[5] / d[4], d[4] / d[3]
    dg = v[f"G{ms}"] - v[f"F{ms}"]
    X5 = (v[f"F{ms}"] - v[f"F{ms}_D0"]) - (v["F10"] - v["F10_D0"])
    s1 = v["S12_R10"] - v["S10_R10"]
    s2 = v["F10"] - v["S12_R10"]          # F10 is psi = S(14) on the same response
    r_psi = s2 / s1 if s1 != 0 else float("inf")
    dq = v["Q5"] - v["Q4"]
    x_b, f1 = P["first"]
    used = [f"F{m}" for m in MS if m <= ms] + [depth(k) for k in range(6)] + ["F10_D0", f"G{ms}", "S10_R10", "S12_R10",
                                                                              "Q4", "Q5"]
    g = {}
    g["G1 rounding"] = all(nz[k] <= G1_MAX for k in used)
    g["G2 first order"] = (abs(x_b - E4) <= G2A_MAX and abs(f1 - e41) <= G2B_MAX and v["store b rel"] <= g2c_max)
    g["G3 one sign"] = one_sign([t[m] for m in range(ms - 2, ms + 1)]) and one_sign([d[3], d[4], d[5]])
    g["G4 depth"] = 0 < r_d < R_MAX and abs(r_d - r_d_prev) <= RD_SPREAD
    g["G5 response"] = 0 < r_prev < 1 and 0 < r < (ms - 1) / ms
    g["G6 quadrature"] = abs(dq) <= G6_MAX
    g["G7 additivity"] = abs(X5) <= G7_MAX
    g["G8 psi"] = s1 * s2 > 0 and r_psi < R_MAX
    out.update({"steps t_m": t, "r": r, "r'": r_prev, "depth steps d_k": d, "r_d": r_d, "r_d'": r_d_prev, "dg": dg,
                "X5": X5, "s1": s1, "s2": s2, "r_psi": r_psi, "dq": dq, "x^T b": x_b, "F1": f1, "E41(14)": e41,
                "guards": g})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        if not force:
            return out
    T_geo = t_last * r / (1 - r)
    T_pow, q = power_tail(t_last, r, ms)
    T_resp = T_pow if abs(T_pow) >= abs(T_geo) else T_geo
    T_d = d[5] * r_d / (1 - r_d)
    T_psi = s2 * r_psi / (1 - r_psi)
    d_noise = max(nz[k] for k in used)
    V = v[depth(5)] + dg + T_resp + T_d + T_psi
    parts = {"response: 2|t| + |T_resp|": 2 * abs(t_last) + abs(T_resp),
             "depth: 2|d5| + |T_d|": 2 * abs(d[5]) + abs(T_d),
             "psi: 2|s2| + |T_psi|": 2 * abs(s2) + abs(T_psi),
             "degree: 2|dg|": 2 * abs(dg), "quadrature |dq|": abs(dq), "additivity |X5|": abs(X5), "d_noise": d_noise}
    u = sum(parts.values())
    out.update({"T_geo": T_geo, "T_pow": T_pow, "q": q, "T_resp": T_resp, "T_d": T_d, "T_psi": T_psi,
                "base D(m*; 8; D5)": v[depth(5)], "V": V, "u": u, "u parts": parts, "outcome": out.get("outcome", "value")})
    return out


def _probes(b, b1, rng, n=2):
    out = [(b, b1)]
    for _ in range(n):
        out.append((b * (1 + np.asarray(rng.uniform(-1e-17, 1e-17, size=len(b)), dtype=np.longdouble)),
                    b1 * (1 + np.asarray(rng.uniform(-1e-17, 1e-17, size=len(b1)), dtype=np.longdouble))))
    return out


def _row(vals):
    return [vals[0]["d"], max(abs(w["d"] - vals[0]["d"]) for w in vals[1:])]


def points():
    sys.path.insert(0, HERE)
    sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))
    import ei_bordered
    import run_ea_sep
    from ea_split import single_prims
    t0 = time.time()
    rows = {}
    # psi = S(14) on the union
    with open(os.path.join(HERE, "cache", "2S3_single_14.json")) as fh:
        dd = json.load(fh)
    with open(os.path.join(OUT, "ei_fo_14.json")) as fh:
        fo = json.load(fh)
    z = np.load(os.path.join(OUT, "b_vectors", "ei_store_14_union_ladder4.npz"))
    prims = [list(p) for p in json.loads(str(z["prims"]))]
    b, b1 = z["b"], z["b1"]
    old = np.concatenate([np.load(os.path.join(OUT, "b_vectors", f"sep_single_14{TAG}_b.npz"))["b"],
                          np.load(os.path.join(OUT, "b_vectors", f"sep_single_14{TAG}_extra_deep5_deg10_b.npz"))["b"]])
    rows["store b rel"] = [float(np.max(np.abs((b - old) / old))), 0.0]
    eb = ei_bordered.EIBordered(prims, dd["x"], fo["x1"], dd["energy"], fo["k"])
    rows["first"] = list(eb.first(b, b1))
    where = {tuple(p): i for i, p in enumerate(prims)}
    pairs = _probes(b, b1, np.random.default_rng(6))

    def resp(m, n=8, deep=DEEP5[:4], cap=3):
        return run_ea_sep.response_primitives(single_prims(m), n, deep, cap)

    want = {f"F{m}": resp(m) for m in MS}
    for m in (12, 13):
        for k in (0, 1, 2, 3, 5):
            want[f"F{m}_D{k}"] = resp(m, deep=DEEP5[:k])
        want[f"G{m}"] = resp(m, n=10, cap=5)
    want["F10_D0"] = resp(10, deep=())
    for name, sub in want.items():
        idx = sorted(where[tuple(p)] for p in sub)
        rows[name] = _row(eb.solve(idx, pairs))
        print(json.dumps({"point": name, "N": len(idx)}), flush=True)
    # psi = S(12) on the response of F10 (its own store), psi = S(10) from trial EI-T1's T(10; 8) (run 31)
    with open(os.path.join(HERE, "cache", "2S3_single_12.json")) as fh:
        d12 = json.load(fh)
    with open(os.path.join(OUT, "ei_fo_12.json")) as fh:
        fo12 = json.load(fh)
    z12 = np.load(os.path.join(OUT, "b_vectors", "ei_store_12_R10_ladder4.npz"))
    p12 = run_ea_sep.response_primitives(d12["primitives"], 8, DEEP5[:4])
    eb12 = ei_bordered.EIBordered(p12, d12["x"], fo12["x1"], d12["energy"], fo12["k"])
    w12 = {tuple(p): i for i, p in enumerate(p12)}
    r10 = [list(p) for p in json.loads(str(z12["prims"]))]
    full_b, full_b1 = np.zeros(len(p12), dtype=np.longdouble), np.zeros(len(p12), dtype=np.longdouble)
    idx12 = [w12[tuple(p)] for p in r10]
    full_b[idx12], full_b1[idx12] = z12["b"], z12["b1"]
    rows["S12_R10"] = _row(eb12.solve(sorted(idx12), _probes(full_b, full_b1, np.random.default_rng(6))))
    _trial_rows(rows)
    res = {"rule": "EI-1 (NOTES.md 8bw)", "psi": "S(14)", "N union": len(prims), "points": rows,
           "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "ei_rule1_points.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def _trial_rows(rows):
    """The points taken from trial EI-T1's files (ei_trial1.py): psi = S(10) on R10, and T(8; 6) on ladder4 and ladder5."""
    for name, f in (("S10_R10", "ei_trial1_10_8.json"), ("Q4", "ei_trial1_8_6.json"), ("Q5", "ei_trial1_8_6_ladder5.json")):
        path = os.path.join(OUT, f)
        if os.path.exists(path):
            with open(path) as fh:
                t = json.load(fh)
            rows[name] = [t["point"]["d"], t["noise_d"]]


def trials():
    """Run 32: read the trial files again into out/ei_rule1_points.json (the same rows as `points`), for a trial point that
    finished after `points` did; the subset solves are not repeated and the rule is unchanged."""
    path = os.path.join(OUT, "ei_rule1_points.json")
    with open(path) as fh:
        res = json.load(fh)
    _trial_rows(res["points"])
    res["trials re-read"] = time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())
    with open(path, "w") as fh:
        json.dump(res, fh, indent=1)


def main():
    if sys.argv[1:] == ["points"]:
        points()
        return
    if sys.argv[1:] == ["trials"]:
        trials()
        return
    with open(os.path.join(OUT, "ei_rule1_points.json")) as fh:
        P = {k: tuple(v) for k, v in json.load(fh)["points"].items()}
    res = apply(P, load_e41())
    res = {"rule": "EI-1 (NOTES.md 8bw)", "points": {k: list(v) for k, v in P.items()}, **res}
    res["steps t_m"] = {str(k): x for k, x in res.get("steps t_m", {}).items()}
    res["depth steps d_k"] = {str(k): x for k, x in res.get("depth steps d_k", {}).items()}
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "ei_rule1.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
