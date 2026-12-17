"""R3c (blind checker), run 27: rule DX-4 for D_B (NOTES.md 8bg), the p1.p2 part of PYP16's E_ii (arXiv:1610.04060v1, eq. label
`Eii`), on the space of rule DX-3: the plain P-even ladder plus chi0 = chi_s'[psi] and chi1 = chi_s'[phi1], each with a free
coefficient (dx_rule3.ExtDeriv, the same inputs). Written knowing every point of DX-3 (NOTES.md 8bf) and pushed before its new
points: C12 = F(14; 12; D4) and C12' (the same point with every input on the second rule pair). `apply` applies the rule as
written and reads no published or lead value.

V = C11 = F(14; 11; D4), DX-3's check point (the largest basis). u = u_deg + u_depth + u_psi + |e11| + noise, with
u_deg = K_DEG max(|t10|, |t11|) (t_n = F(14; n; D4) - F(14; n - 1; D4): no ratio is needed), the depth and psi parts of DX-3
(xbc_rule1's formulas at n = 10), e11 = C11' - C11 (the real input error of V, as rule EB-2 measures it, NOTES.md 5q) and the
probe noise of the points those parts use. C11's own probe noise measures conditioning, not input error: reported, not used.

Run from the repository root, after the stores of NOTES.md 8bg exist:
    python helium/checks/r3c/dx_rule4.py points     # -> out/dx_rule4_points.json
    python helium/checks/r3c/dx_rule4.py apply      # -> out/dx_rule4.json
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

import db_store  # noqa: E402
import dx_rule3 as d3  # noqa: E402
import xbc_rule1 as xr  # noqa: E402

K_DEG = 10.0         # u_deg = K_DEG * max(|t10|, |t11|): ten more steps of the present largest size
STEP_MAX = 1.5       # G2': |t12| <= STEP_MAX * max(|t10|, |t11|) (the steps do not grow by more than half)
SHARE = 0.1          # G1', G1'', G7, G8': at most this share of u
G4_MAX = 1e-8        # G4: |dq| at n = 10 (DX-3's bound)
REPRO_MAX = 1e-12    # G10: this solve's C11 and C11' against DX-3's (relative)


def paths_extra(n, n0, quad="ladder4"):
    """The three stores (psi = S(14)) of the functions ladder_basis(n) adds to ladder_basis(n0), as eb_store.py, dx_store.py
    and db_store.py name them: (EB store with b and chi0's elements, dx_B store with b1, db store with chi0's and chi1's
    elements). Test: (11, 10) gives the files dx_rule3.load reads."""
    qs = d3.QS[quad]
    return (os.path.join(BV, f"eb_single_14_P_{n}{xr.DTAG}_{quad}_{qs}_sum_extra_n{n0}.npz"),
            os.path.join(BV, f"dx_B_single_14_P_{n}{xr.DTAG}_{quad}_extra_n{n0}_b1.npz"),
            db_store.path(14, n, qs, n0))


def paths12(quad="ladder4"):
    """The stores of the 116 functions ladder_basis(12) adds to ladder_basis(11)."""
    return paths_extra(12, 11, quad)


def load_files(px_path, pd_path, pb_path):
    """dx_rule3.load on three named store files (the same checks; test: on the n = 11 extra files it equals
    dx_rule3.load(14, extra=True))."""
    zx, zd, zb = np.load(px_path), np.load(pd_path), np.load(pb_path)
    px, pd, pb = (json.loads(str(z["prims"])) for z in (zx, zd, zb))
    el = {key: np.array(zb[key]) for key in ("a", "m", "mg", "alpha", "mu", "beta")}
    el["b"], el["b1"] = np.array(zx["b"]), np.array(zd["b1"])
    a_db, al_db, be_db = el["a"][0].copy(), float(el["alpha"][0, 0]), float(el["beta"][0, 0])
    el["a"][0], el["alpha"][0, 0], el["beta"][0, 0] = np.array(zx["a_k"]), float(zx["alpha"]), float(zx["beta"])
    rel = lambda x, y: float(np.max(np.abs(np.asarray(x) - np.asarray(y))) / np.max(np.abs(np.asarray(y))))  # noqa: E731
    green = max(rel(el["mg"][j], el["m"][j]) for j in range(2))
    info = {"chi0 a rel": rel(a_db, el["a"][0]), "alpha rel": abs(al_db / el["alpha"][0, 0] - 1),
            "beta rel": abs(be_db / el["beta"][0, 0] - 1), "green rel": green}
    c = {"prims equal": px == pd == pb,
         "energy strings equal": str(zx["energy"]) == str(zd["energy"]) == str(zb["energy"]),
         "k strings equal": str(zd["p_mean"]) == str(zb["p_mean"]),
         "chi0 a against EB-2": info["chi0 a rel"] <= d3.EL_MAX,
         "chi0 alpha against EB-2": info["alpha rel"] <= d3.EL_MAX,
         "chi0 beta against EB-2": info["beta rel"] <= d3.EL_MAX,
         "Green's identity": green <= d3.GREEN_MAX}
    c = {k: bool(v) for k, v in c.items()}
    info = {k: float(v) for k, v in info.items()}
    return px, el, c, info, str(zx["energy"]), str(zd["p_mean"])


def prims12():
    """The prims of the n = 12 extra stores, in their order (as eb_store, dx_store and db_store select them)."""
    import run_ebc
    have = set(xr.keyed(run_ebc.ladder_basis(11, d3.SIGN, xr.DEEP)))
    return [list(k) for k in xr.keyed(run_ebc.ladder_basis(12, d3.SIGN, xr.DEEP)) if k not in have]


def join3(A, B, C):
    AB, s1 = d3.join(A, B)
    ABC, s2 = d3.join(AB, C)
    return ABC, bool(s1 and s2)


def points():
    """C12 and C12' (new), and C11, C11' again on this solve's matrix (G10)."""
    import run_ebc
    t0 = time.time()
    p10, p11, p12 = d3._eb_prims(14), d3._eb_prims(14, extra=True), prims12()
    allp = p10 + p11 + p12
    der = d3.ExtDeriv(allp)
    print(json.dumps({"matrices built": round(time.time() - t0, 1), "N": len(allp)}), flush=True)
    d3._wait_for(list(paths12("ladder4")) + list(paths12("ladder5")))
    L = {}
    for quad in ("ladder4", "ladder5"):
        L[quad] = (d3.load(14, quad), d3.load(14, quad, extra=True), load_files(*paths12(quad)))
    consistent, info = {}, {}
    for quad, (a10, a11, a12) in L.items():
        consistent.update({f"S14 {quad} n12 extra {k}": v for k, v in a12[2].items()})
        info[f"S14 {quad} n12 extra"] = a12[3]
        consistent[f"S14 {quad} n12 extra prims = ladder_basis(12) minus (11), in order"] = a12[0] == p12
        consistent[f"S14 {quad} n10, n11 prims = the matrix's"] = a10[0] == p10 and a11[0] == p11
    el, same = join3(L["ladder4"][0][1], L["ladder4"][1][1], L["ladder4"][2][1])
    qel, qsame = join3(L["ladder5"][0][1], L["ladder5"][1][1], L["ladder5"][2][1])
    ens = {L[q][i][4] for q in L for i in range(3)}
    kss = {L[q][i][5] for q in L for i in range(3)}
    with open(os.path.join(HERE, "cache", "2S3_single_14.json")) as fh:
        e_cache = json.load(fh)["energy"]
    consistent.update({"2x2 blocks of the n10, n11 and n12 stores equal": bool(same and qsame),
                       "energy and k of all S(14) stores equal": len(ens) == 1 and len(kss) == 1,
                       "S14 energy = cache": ens == {e_cache},
                       "n12 = ladder_basis(12)": sorted(map(tuple, allp)) == sorted(xr.keyed(run_ebc.ladder_basis(12, d3.SIGN,
                                                                                                         xr.DEEP)))})
    en, ks = L["ladder4"][0][4], L["ladder4"][0][5]
    where = {tuple(p): i for i, p in enumerate(allp)}

    def idx(n):
        return sorted(where[k] for k in xr.keyed(run_ebc.ladder_basis(n, d3.SIGN, xr.DEEP)))
    rows = {}
    res = der.solve(en, ks, idx(12), d3.probe_sets(el, 3) + [qel])
    rows["C12"] = d3._vn(res)
    rows["C12'"] = [res[3][0], 0.0, res[3][1], res[3][2], res[3][3], res[3][4]]
    print(json.dumps({"point": "C12", "seconds": round(time.time() - t0, 1)}), flush=True)   # values read after the run
    res = der.solve(en, ks, idx(11), [el, qel])
    rows["C11 (this solve)"] = [res[0][0], 0.0, res[0][1], res[0][2], res[0][3], res[0][4]]
    rows["C11' (this solve)"] = [res[1][0], 0.0, res[1][1], res[1][2], res[1][3], res[1][4]]
    print(json.dumps({"point": "C11 again", "seconds": round(time.time() - t0, 1)}), flush=True)
    out = {"rule": "DX-4 (NOTES.md 8bg)", "points": rows, "consistent": consistent, "store checks": info,
           "k = <p1.p2> (S(14))": ks, "N": {"n12": len(allp), "n12 extra": len(p12)}, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "dx_rule4_points.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


def apply(P3, P4, consistent3, consistent4, eb1):
    """Rule DX-4 (NOTES.md 8bg). P3: DX-3's points (name -> [value, noise, ...]); P4: this rule's new points."""
    F = {n: P3[f"F14_n{n}"][0] for n in range(6, 11)}
    F[11] = P3["C11"][0]
    t = {n: F[n] - F[n - 1] for n in range(7, 12)}
    tmax = max(abs(t[10]), abs(t[11]))
    u_deg = K_DEG * tmax
    D = [P3[f"F14_n10_D{k}"][0] for k in range(4)] + [F[10]]
    d = [D[k] - D[k - 1] for k in range(1, 5)]
    u_dep, r_d, ok_d, _ = xr._part(d, "depth")
    s1 = P3["F12_n10"][0] - P3["F10_n10"][0]
    s2 = F[10] - P3["F12_n10"][0]
    u_psi = 2 * max(abs(s1), abs(s2))
    dq10 = P3["Fq14_n10"][0] - F[10]
    e11 = P3["C11' (second rule pair)"][0] - P3["C11"][0]
    used = [f"F14_n10_D{k}" for k in range(4)] + ["F14_n9", "F14_n10", "F10_n10", "F12_n10"]
    noise = max(P3[k][1] for k in used)
    V = F[11]
    u = u_deg + u_dep + u_psi + abs(e11) + noise
    C12, C12q = P4["C12"][0], P4["C12'"][0]
    t12 = C12 - F[11]
    repro = {"C11": P4["C11 (this solve)"][0] / P3["C11"][0] - 1,
             "C11'": P4["C11' (this solve)"][0] / P3["C11' (second rule pair)"][0] - 1}
    eb1_repro = {"F14_n10": P3["F14_n10"][3] / eb1["F14_n10"][0] - 1, "C11": P3["C11"][3] / eb1["C11"][0] - 1}
    g = {"G1' noise <= 0.1 u": noise <= SHARE * u,
         "G1'' |e11| <= 0.1 u": abs(e11) <= SHARE * u,
         "G2' |t12| <= 1.5 max(|t10|, |t11|)": abs(t12) <= STEP_MAX * tmax,
         "G3 depth ratio < 0.9": bool(ok_d),
         "G4 |dq| at n = 10 <= 1e-8": abs(dq10) <= G4_MAX,
         "G5 every store consistent": all(consistent3.values()) and all(consistent4.values()),
         "G6 |C12 - V| <= u": abs(C12 - V) <= u,
         "G6 |C16 - F(14; 10; D4)| <= u": abs(P3["C16"][0] - F[10]) <= u,
         "G7 seed-11 noise <= 0.1 u": P3["G7 seed-11 noise"][0] <= SHARE * u,
         "G8' |C12' - C12| <= 0.1 u": abs(C12q - C12) <= SHARE * u,
         "G9 E_B reproduced (chi0 alone)": all(abs(v) <= d3.REPRO_MAX for v in eb1_repro.values()),
         "G10 C11 and C11' reproduced": all(abs(v) <= REPRO_MAX for v in repro.values())}
    ok = all(g.values())
    return {"value": V if ok else None, "u": u if ok else None, "rejected V, u": None if ok else [V, u], "guards": g,
            "parts of u": {"degree": u_deg, "depth": u_dep, "psi": u_psi, "e11": abs(e11), "noise": noise},
            "degree steps": {str(n): x for n, x in t.items()}, "t12 (check)": t12, "depth steps": d, "depth ratio": r_d,
            "psi steps": [s1, s2], "dq at n = 10": dq10, "C12 - V": C12 - V, "C12' - C12": C12q - C12,
            "C11 probe noise (reported, not used)": P3["C11"][1], "C12 probe noise (reported, not used)": P4["C12"][1],
            "C11 reproduction (relative)": repro, "G9 reproduction (relative)": eb1_repro}


def main():
    if sys.argv[1] == "points":
        points()
        return
    import eb_rule2
    P3, c3 = {}, {}
    for part in ("main", "psi"):
        with open(os.path.join(OUT, f"dx_rule3_points_{part}.json")) as fh:
            z = json.load(fh)
        P3.update(z["points"])
        c3.update(z["consistent"])
    with open(os.path.join(OUT, "dx_rule4_points.json")) as fh:
        z4 = json.load(fh)
    r = apply(P3, z4["points"], c3, z4["consistent"], eb_rule2.load_eb1_points())
    res = {"rule": "DX-4 (NOTES.md 8bg)", "D_B": r,
           "border coefficients at C12 (d0, d1)": z4["points"]["C12"][4:6],
           "E_B at C12: with chi0 and chi1, with chi0 alone (reported; not part of the rule)": z4["points"]["C12"][2:4]}
    print(json.dumps(res, indent=1, default=str))
    with open(os.path.join(OUT, "dx_rule4.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)


if __name__ == "__main__":
    main()
