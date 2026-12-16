"""R3c (blind checker), run 7: rule EA-5 for E'_A (NOTES.md section 4q): every direction measured at the final
psi = S(14) by subset solves on one stored b, and the rule applied as written.

The rule was fixed and pushed before any of its points was computed. `points` computes the points (subset solves,
ea_cond.Bordered, psi projected out through the border, 320-bit arb) from the stored P06-form b of run 6 for
psi = S(14) (out/b_vectors/sep_single_14_R8_D4_ladder4_b.npz) and the b of the extra functions from
ea_b_extra.py (same psi, same quadrature). `apply` implements the rule on a dict of points and reads no published
or lead value.

F(m; n; D; c): psi = S(14), response S(m) + the steep pairs of P(n) + the deep pairs D at cap c (3 unless stated).
Dk: the first k of (10240, 40960, 163840, 655360, 2621440).

Run from the repository root:
    python helium/checks/r3c/ea_rule5.py points     # the subset solves -> out/ea_rule5_points.json
    python helium/checks/r3c/ea_rule5.py apply      # the rule -> out/ea_rule5.json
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

E4 = -2.16447799            # E^(4) of 2³S in m alpha^4, NOTES.md section 3 (run 1)
G1_MAX = 1e-7               # largest allowed noise shift of a point used (relative noise 1e-17 on b)
G2_MAX = 1e-5               # largest allowed |<psi|h> - E^(4)|
G3_TOL = 1e-9               # a step of nested responses may rise by at most this much
R_MAX = 0.9                 # depth and psi ratios must lie below this
RD_SPREAD = 0.05            # the last two depth ratios must agree within this
G6_MAX = 1e-6               # largest allowed quadrature change (EA-3's dq)
G7_MAX = 5e-5               # largest allowed |X5|
MS = (8, 9, 10, 11, 12, 13)
DEEP5 = (10240, 40960, 163840, 655360, 2621440)
TAG = "_R8_deep10240_40960_163840_655360_ladder4"
FIXED_FILES = {   # points of earlier runs that the rule uses (NOTES.md 4l, 4o)
    "A": ("easep_single_10_R8_deep10240_40960_163840_655360_ladder4.json", None),
    "B": ("easep_single_10_R8_deep10240_40960_163840_655360_ladder5.json", None),
    "C": ("easep_single_10_R10_deep10240_40960_163840_655360_dc5_ladder4.json", None),
    "S12_R10": ("ea_split.json", ("S(12)", "R(10; 8) + D4")),
    "S14_R10": ("ea_split.json", ("S(14)", "R(10; 8) + D4")),
}


def power_tail(t, r, m):
    """Sum of the steps beyond m if the steps fall like a power of m: t_k = t (m/k)^q with q from the last ratio
    r = t_m/t_(m-1) = ((m-1)/m)^q. Needs 0 < r < (m-1)/m (q > 1)."""
    import mpmath
    q = math.log(r) / math.log((m - 1) / m)
    return float(t * mpmath.mpf(m) ** q * mpmath.zeta(q, m + 1)), q


def apply(P, fixed):
    """Rule EA-5. P: name -> (value, noise) for the new points (F8..F13, F12_D0..F12_D5 without D4, the same for
    13, G12, G13, F10_D0) plus "first" -> <psi|h>; fixed: name -> (value, noise) for A, B, C, S12_R10, S14_R10."""
    need = [f"F{m}" for m in MS] + [f"F{m}_D{k}" for m in (12, 13) for k in (0, 1, 2, 3, 5)] + \
        ["G12", "G13", "F10_D0", "first"]
    out = {"missing": [k for k in need if k not in P] + [k for k in FIXED_FILES if k not in fixed]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {k: P[k][0] for k in P if k != "first"}
    nz = {k: P[k][1] for k in P if k != "first"}
    ms = 13 if nz["F13"] <= G1_MAX else 12
    out["m*"] = ms

    def depth(k):
        return f"F{ms}" if k == 4 else f"F{ms}_D{k}"

    g = {}
    t = {m: v[f"F{m}"] - v[f"F{m - 1}"] for m in MS[1:] if m <= ms}
    t_last, r, r_prev = t[ms], t[ms] / t[ms - 1], t[ms - 1] / t[ms - 2]
    d = {k: v[depth(k)] - v[depth(k - 1)] for k in range(1, 6)}
    r_d, r_d_prev = d[5] / d[4], d[4] / d[3]
    dg_here = nz[f"G{ms}"] <= G1_MAX
    dg = v[f"G{ms}"] - v[f"F{ms}"] if dg_here else fixed["C"][0] - fixed["A"][0]
    X5 = (v[f"F{ms}"] - v[f"F{ms}_D0"]) - (v["F10"] - v["F10_D0"])
    s1 = fixed["S12_R10"][0] - fixed["A"][0]
    s2 = fixed["S14_R10"][0] - fixed["S12_R10"][0]
    r_psi = s2 / s1 if s1 != 0 else float("inf")
    dq = fixed["B"][0] - fixed["A"][0]
    used = [f"F{m}" for m in MS if m <= ms] + [depth(k) for k in range(6)] + ["F10_D0"] + \
        ([f"G{ms}"] if dg_here else [])
    g["G1 rounding"] = all(nz[k] <= G1_MAX for k in used)
    g["G2 first order"] = abs(P["first"][0] - E4) <= G2_MAX
    g["G3 monotone"] = all(x <= G3_TOL for x in list(t.values()) + list(d.values()) + [dg])
    g["G4 depth"] = 0 < r_d < R_MAX and abs(r_d - r_d_prev) <= RD_SPREAD
    g["G5 response"] = 0 < r_prev < 1 and 0 < r < (ms - 1) / ms
    g["G6 quadrature"] = abs(dq) <= G6_MAX
    g["G7 additivity"] = abs(X5) <= G7_MAX
    g["G8 psi"] = s1 * s2 > 0 and r_psi < R_MAX
    out.update({"steps t_m": t, "r": r, "r'": r_prev, "depth steps d_k": d, "r_d": r_d, "r_d'": r_d_prev,
                "dg": dg, "dg measured at": f"psi S(14), m* = {ms}" if dg_here else "EA-3's C - A (psi S(10))",
                "X5": X5, "s1": s1, "s2": s2, "r_psi": r_psi, "dq": dq, "guards": g})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out
    T_geo = t_last * r / (1 - r)
    T_pow, q = power_tail(t_last, r, ms)
    T_resp = T_pow if abs(T_pow) >= abs(T_geo) else T_geo
    T_d = d[5] * r_d / (1 - r_d)
    T_psi = s2 * r_psi / (1 - r_psi)
    d_noise = max([nz[k] for k in used] + ([] if dg_here else [fixed["A"][1], fixed["C"][1]]))
    V = v[depth(5)] + dg + T_resp + T_d + T_psi
    parts = {"response: 2|t| + |T_resp|": 2 * abs(t_last) + abs(T_resp),
             "depth: 2|d5| + |T_d|": 2 * abs(d[5]) + abs(T_d),
             "psi: 2|s2| + |T_psi|": 2 * abs(s2) + abs(T_psi),
             "degree: 2|dg|": 2 * abs(dg), "quadrature |dq|": abs(dq),
             "additivity |X5|": abs(X5) * (1 if dg_here else 2), "d_noise": d_noise}
    u = sum(parts.values())
    out.update({"T_geo": T_geo, "T_pow": T_pow, "q = p + 1": q, "T_resp": T_resp, "T_d": T_d, "T_psi": T_psi,
                "base F(m*; 8; D5)": v[depth(5)], "V": V, "u": u, "u parts": parts, "outcome": "value"})
    return out


def load_fixed():
    fixed = {}
    for k, (f, sel) in FIXED_FILES.items():
        path = os.path.join(OUT, f)
        if not os.path.exists(path):
            continue
        with open(path) as fh:
            d = json.load(fh)
        if sel is None:
            e = d["E'_A"]
            val = e["b (P06 form)"]
            fixed[k] = (val, max(abs(e[f"b (P06 form) noise{j}"] - val) for j in (0, 1)))
        else:
            row = [r for r in d["rows"] if r["psi"] == sel[0] and r["response"] == sel[1]][0]
            fixed[k] = (row["E'_A"], row["noise"])
    return fixed


def points():
    sys.path.insert(0, HERE)
    sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))
    import flint
    import ea_cond
    import run_ea_sep
    from ea_split import single_prims
    t0 = time.time()
    with open(os.path.join(HERE, "cache", "2S3_single_14.json")) as fh:
        dd = json.load(fh)
    prims = run_ea_sep.response_primitives(dd["primitives"], 8, DEEP5[:4])
    b = np.load(os.path.join(OUT, "b_vectors", f"sep_single_14{TAG}_b.npz"))["b"]
    assert len(b) == len(prims)
    z = np.load(os.path.join(OUT, "b_vectors", f"sep_single_14{TAG}_extra_deep5_deg10_b.npz"))
    extra = json.loads(str(z["prims"]))
    prims = prims + extra
    b = np.concatenate([b, z["b"]])
    x_pad = list(dd["x"]) + ["0"] * (len(prims) - len(dd["primitives"]))
    bs = ea_cond.noisy(b, np.random.default_rng(6))
    bo = ea_cond.Bordered(prims, x_pad, dd["energy"])
    flint.ctx.prec = bo.prec
    ba = flint.arb_mat([[flint.arb(np.format_float_positional(x, precision=30, unique=False))] for x in b])
    first = float((bo.xhat.transpose() * ba)[0, 0].mid())
    where = {tuple(p): i for i, p in enumerate(prims)}
    t1 = time.time()

    def resp(m, n=8, deep=DEEP5[:4], cap=3):
        return run_ea_sep.response_primitives(single_prims(m), n, deep, cap)

    want = {f"F{m}": resp(m) for m in MS}
    for m in (12, 13):
        for k in (0, 1, 2, 3, 5):
            want[f"F{m}_D{k}"] = resp(m, deep=DEEP5[:k])
        want[f"G{m}"] = resp(m, n=10, cap=5)
    want["F10_D0"] = resp(10, deep=())
    rows = {"first": [first, 0.0]}
    for name, sub in want.items():
        idx = sorted(where[tuple(p)] for p in sub)
        vals = bo.solve(idx, bs)
        rows[name] = [vals[0], max(abs(w - vals[0]) for w in vals[1:])]
        print(json.dumps({"point": name, "N": len(idx)}), flush=True)   # values are read only after the run
    res = {"rule": "EA-5 (NOTES.md 4q)", "psi": "S(14)", "N union": len(prims), "points": rows,
           "seconds_setup": round(t1 - t0, 1), "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "ea_rule5_points.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def main():
    if sys.argv[1:] == ["points"]:
        points()
        return
    with open(os.path.join(OUT, "ea_rule5_points.json")) as fh:
        P = {k: tuple(v) for k, v in json.load(fh)["points"].items()}
    fixed = load_fixed()
    res = apply(P, fixed)
    res = {"rule": "EA-5 (NOTES.md 4q)", "points": {k: list(v) for k, v in P.items()},
           "fixed points": {k: list(v) for k, v in fixed.items()}, **res}
    res["steps t_m"] = {str(k): x for k, x in res.get("steps t_m", {}).items()}
    res["depth steps d_k"] = {str(k): x for k, x in res.get("depth steps d_k", {}).items()}
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "ea_rule5.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
