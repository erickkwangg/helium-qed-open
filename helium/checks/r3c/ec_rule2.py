"""R3c (blind checker), run 8: rule EC-2 for E_C (NOTES.md 5j), written after rule EC-1 gave no value (5i).

EC-2 keeps EC-1's points (out/ec_rule1_points.json, known when EC-2 was written) and formulas, and changes only the
psi direction: if it is small next to the degree part of u, it is bounded by twice its largest step, with no tail and
no sign test. Two new check points, computed only after the rule was pushed, test the two parts of the rule that
matter: C16(n) = F(16; n; D4) (psi = S(16)) for the psi bound, and C11 = F(14; 11; D4) for the degree tail.
They enter neither V nor u. `apply` reads no published or lead value.

Run from the repository root (the states S(14) and S(16) must be in cache/, from solve_states.py):
    python helium/checks/r3c/ec_rule2.py points     # -> out/ec_rule2_points.json (the check points only)
    python helium/checks/r3c/ec_rule2.py apply      # -> out/ec_rule2.json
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

SMALL = 0.1          # the psi direction is small if s_max <= SMALL * U_deg
CHECK_NOISE = 0.1    # the noise of the degree check point must be at most CHECK_NOISE * u
REPRO_MAX = 1e-13    # G11: the n = 10 restriction of the C11 solve against EC-1's F(14; 10; D4)
NEED_C = ["C16_n8", "C16_n9", "C16_n10", "C11", "C11_repro10", "S14_energy_same"]


def apply(P, C):
    """Rule EC-2. P: EC-1's points (name -> (value, noise)); C: the check points of 5j (name -> (value, noise))."""
    need = [f"F14_n{n}" for n in r1.NS] + [f"F14_n{n}_D{k}" for n in (8, 9, 10) for k in range(4)] + \
        [f"F{m}_n{n}" for m in (10, 12) for n in (8, 9, 10)] + ["Q10_n8_D1", "L3_n8_D1"]
    out = {"missing": [k for k in need if k not in P] + [k for k in NEED_C if k not in C]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {k: P[k][0] for k in P}
    nz = {k: P[k][1] for k in P}
    ok_n = [n for n in r1.NS if all(nz[f"F14_n{j}"] <= r1.G1_MAX for j in r1.NS if j <= n)]
    ns = max((n for n in ok_n if n >= 8), default=None)
    out["n*"] = ns
    if ns is None:
        out["outcome"] = "no value: G1 fails below n = 8"
        return out

    def depth(k):
        return f"F14_n{ns}" if k == 4 else f"F14_n{ns}_D{k}"
    g = {}
    t = {n: v[f"F14_n{n}"] - v[f"F14_n{n - 1}"] for n in r1.NS[1:] if n <= ns}
    d = {k: v[depth(k)] - v[depth(k - 1)] for k in range(1, 5)}
    psi = {10: v[f"F10_n{ns}"], 12: v[f"F12_n{ns}"], 14: v[f"F14_n{ns}"]}
    s = {1: psi[12] - psi[10], 2: psi[14] - psi[12]}
    dq = v["Q10_n8_D1"] - v["L3_n8_D1"]
    used = [f"F14_n{n}" for n in r1.NS if n <= ns] + [depth(k) for k in range(5)] + [f"F10_n{ns}", f"F12_n{ns}"]
    g["G1 rounding"] = all(nz[k] <= r1.G1_MAX for k in used)
    g["G3 monotone"] = all(x <= r1.G3_TOL for x in list(t.values()) + list(d.values()))
    T_deg, i_deg, ok_deg = r1.tail(t, ns, "degree")
    T_d, i_d, ok_d = r1.tail(d, 4, "geo")
    g["G4 depth"] = ok_d
    g["G5 degree"] = ok_deg
    g["G6 quadrature"] = abs(dq) <= r1.G6_MAX
    out.update({"degree steps": t, "degree": i_deg, "depth steps": d, "depth": i_d, "psi steps": s, "dq": dq})
    if not (ok_deg and ok_d):
        out["guards"] = g
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out
    s_max = max(abs(s[1]), abs(s[2]))
    U_deg = 2 * abs(t[ns]) + abs(T_deg)
    if s_max <= SMALL * U_deg:
        T_psi, U_psi, ok_psi = 0.0, 2 * s_max, True
        i_psi = {"small": True, "s_max": s_max, "U_deg": U_deg}
    elif abs(s[1]) < r1.FLOOR and abs(s[2]) < r1.FLOOR:
        T_psi, U_psi, ok_psi = 0.0, 2 * abs(s[2]), True
        i_psi = {"small": False, "converged": True}
    else:
        r_psi = s[2] / s[1] if s[1] != 0 else float("inf")
        ok_psi = s[1] * s[2] > 0 and r_psi < r1.R_MAX
        T_psi = s[2] * r_psi / (1 - r_psi) if ok_psi else None
        U_psi = 2 * abs(s[2]) + abs(T_psi) if ok_psi else None
        i_psi = {"small": False, "r_psi": r_psi}
    g["G8 psi (EC-1's, only if the psi direction is not small)"] = ok_psi
    out["psi"] = i_psi
    if not all(g.values()):
        out["guards"] = g
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out
    d_noise = max(nz[k] for k in used)
    V = v[f"F14_n{ns}"] + T_deg + T_d + T_psi
    parts = {"degree: 2|t| + |T_deg|": U_deg, "depth: 2|d4| + |T_d|": 2 * abs(d[4]) + abs(T_d),
             "psi: " + ("2 s_max" if i_psi.get("small") else "2|s2| + |T_psi|"): U_psi,
             "quadrature |dq|": abs(dq), "d_noise": d_noise}
    u = sum(parts.values())
    c16 = C[f"C16_n{ns}"]
    s3 = c16[0] - v[f"F14_n{ns}"]
    nxt = C["C11"] if ns == 10 else P[f"F14_n{ns + 1}"]
    t_next = nxt[0] - v[f"F14_n{ns}"]
    repro = C["C11_repro10"][0] - v["F14_n10"]
    g["G9 psi check"] = abs(s3) <= 2 * s_max and c16[1] <= r1.G1_MAX
    g["G10 degree check"] = -abs(t[ns]) <= t_next <= r1.G3_TOL and nxt[0] >= V - u and nxt[1] <= CHECK_NOISE * u
    g["G11 reproduction"] = abs(repro) <= REPRO_MAX and C["S14_energy_same"][0] == 1.0
    out.update({"T_deg": T_deg, "T_d": T_d, "T_psi": T_psi, "base F(14; n*; D4)": v[f"F14_n{ns}"], "V": V, "u": u,
                "u parts": parts, "checks": {"s3": s3, "2 s_max": 2 * s_max, "noise C16": c16[1], "t_next": t_next,
                                             "next point": nxt[0], "V - u": V - u, "noise next": nxt[1],
                                             "reproduction": repro}, "guards": g})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        for k in ("V", "u"):
            out["rejected " + k] = out.pop(k)
        return out
    out["outcome"] = "value"
    return out


def solve_named(prims, b, energy, want):
    """Subset solves with EC-1's noise probes (relative 1e-13 on every b_k, seed 3); want: name -> index list."""
    rng = np.random.default_rng(3)
    bs = [b] + [b * (1 + 1e-13 * rng.standard_normal(len(b))) for _ in range(2)]
    pl = r1.Plain(prims, -1, energy)
    rows = {}
    for name, idx in want.items():
        vals = pl.solve(idx, bs)
        rows[name] = [vals[0], max(abs(w - vals[0]) for w in vals[1:])]
        print(json.dumps({"point": name, "N": len(idx)}), flush=True)    # values are read only after the run
    return rows


def keyed(fs):
    return [(f.a, f.b, f.c, str(f.alpha), str(f.beta)) for f in fs]


def points():
    sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))
    import ebc_store_b
    import ops
    import run_ebc
    t0 = time.time()
    rows = {}
    # C16: psi = S(16), b on EC-1's n = 10 D4 ladder (stored), subset solves at n = 8, 9, 10
    path16, _ = ebc_store_b.store(os.path.join(HERE, "cache", "2S3_single_16.json"), "C", 10, "ladder4", r1.DEEP)
    z = np.load(path16)
    prims = json.loads(str(z["prims"]))
    where = {tuple(p): i for i, p in enumerate(prims)}
    want = {f"C16_n{n}": sorted(where[k] for k in keyed(run_ebc.ladder_basis(n, -1, r1.DEEP))) for n in (8, 9, 10)}
    rows.update(solve_named(prims, z["b"], str(z["energy"]), want))
    # C11: run 7's stored b of S(14) on the n = 10 ladder, plus the b of the functions the n = 11 ladder adds
    z = np.load(os.path.join(OUT, "b_vectors", f"ebc_C_single_14{r1.TAG}_b.npz"))
    prims = json.loads(str(z["prims"]))
    have = {tuple(p) for p in prims}
    st14 = os.path.join(HERE, "cache", "2S3_single_14.json")
    with open(st14) as fh:
        e14 = json.load(fh)["energy"]
    rows["S14_energy_same"] = [1.0 if e14 == str(z["energy"]) else 0.0, 0.0]
    extra = [f for f in run_ebc.ladder_basis(11, -1, r1.DEEP) if keyed([f])[0] not in have]
    bx = run_ebc.b_vector(ops.load_state(st14), extra, -1, ops.rule(**ebc_store_b.QUADS["ladder4"]), "C")
    xprims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in extra]
    np.savez(os.path.join(OUT, "b_vectors", f"ebc_C_single_14{r1.TAG}_extra_n11_b.npz"), b=bx,
             prims=np.array(json.dumps(xprims)), sign=-1, energy=np.array(e14))
    allp = prims + xprims
    where = {tuple(p): i for i, p in enumerate(allp)}
    want = {"C11": sorted(where[k] for k in keyed(run_ebc.ladder_basis(11, -1, r1.DEEP))),
            "C11_repro10": sorted(where[k] for k in keyed(run_ebc.ladder_basis(10, -1, r1.DEEP)))}
    rows.update(solve_named(allp, np.concatenate([z["b"], bx]), str(z["energy"]), want))
    res = {"rule": "EC-2 (NOTES.md 5j)", "check points": rows, "N extra (n = 11)": len(extra),
           "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "ec_rule2_points.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def main():
    if sys.argv[1:] == ["points"]:
        points()
        return
    with open(os.path.join(OUT, "ec_rule1_points.json")) as fh:
        P = {k: tuple(x) for k, x in json.load(fh)["points"].items()}
    with open(os.path.join(OUT, "ec_rule2_points.json")) as fh:
        C = {k: tuple(x) for k, x in json.load(fh)["check points"].items()}
    res = apply(P, C)
    for key in ("degree steps", "depth steps", "psi steps"):
        if key in res:
            res[key] = {str(k): x for k, x in res[key].items()}
    res = {"rule": "EC-2 (NOTES.md 5j)", "check points": {k: list(x) for k, x in C.items()}, **res}
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "ec_rule2.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
