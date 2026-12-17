"""R3c (blind checker), run 13: rule ED-1 for E_D (NOTES.md 5ae). The rule was fixed and pushed (f8a03e9, 05:07:54 UTC) before any
solve on its new stores; `apply` applies it as written and reads no published or lead value.

F(p; Omega; m) = E_D with psi = S(p) on the response space spanned by de.de_set(Omega, 5/2, 4/5) (kinds 1 and 3) and the family
K_m of NOTES.md 5aa (g_j chi_y, g_j chi_z, j = 1..m, g_j = (1 + r/2)^-j), every coefficient free; weight 1/3. With A = (E S - H)
pi^2 exact (de.py) on the subset and E psi's energy, F = (1/3)(b^T u - g^T C^-1 g) (ed_trial4.bordered_general, 320-bit arb, one
factorization per subset). Noise of a point: the larger shift under two probes, relative 1e-13 on every input (ed_trial4.probe,
seed 3). A point is stored as [value, noise, sum of the chi_y coefficients, sum of the chi_z coefficients].

Run from the repository root, after the stores of NOTES.md 5ae (ed_store.py) exist:
    python helium/checks/r3c/ed_rule1.py points P        # P = 10, 12, 14, 14c9, 16 -> out/ed_rule1_points_<P>.json
    python helium/checks/r3c/ed_rule1.py apply           # -> out/ed_rule1.json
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
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ec_rule1 as r1  # noqa: E402
import ed_store  # noqa: E402
import ed_trial4  # noqa: E402

OMEGAS = (4, 5, 6, 7, 8)
MS = (1, 2, 3, 4, 5)
G1_MAX = 1e-8         # largest allowed noise of a point used, absolute
G3_TOL = 1e-12        # a step of nested responses may rise by at most this much
G6_MAX = 1e-8         # largest allowed quadrature change dq
COEF_TOL = 0.1        # G7: each coefficient sum at the base point lies within this of 1
SMALL = 0.1           # the psi direction is small if s_max <= SMALL * U_deg
CHECK_NOISE = 0.1     # the noise of the degree and m check points must be at most CHECK_NOISE * u
REPRO_MAX = 1e-13     # G2: reproductions
BETA_REL = 1e-14      # G2: the degree-9 store's beta against the [0, 8] store's
JMAX = {12: 5, 14: 6, 16: 5}


def amatrix(basis, energy):
    import de
    import flint
    H, S = de.build_matrices(basis, 2)
    flint.ctx.prec = 320
    return (flint.arb_mat(S) * flint.arb(energy) - flint.arb_mat(H)) * flint.arb.pi() ** 2


def columns(z, jmax):
    """b, cols (2 jmax, N) ordered [(y, 1), (z, 1), (y, 2), ...], beta (2 jmax,) from an ed_store 'ab' file."""
    cols, beta = [], []
    for j in range(jmax):
        cols += [z["a_y"][j], z["a_z"][j]]
        beta += [z["beta"][j][0], z["beta"][j][1]]
    return z["b"], np.array(cols), np.array(beta)


def new_inputs(p, rule="ladder4q30"):
    """(b, cols, beta, alpha) for psi S(p) on the [0, 8] functions, the energy string, and whether the store is consistent."""
    jmax = JMAX[p]
    z = np.load(ed_store.path(p, rule, "ab", 0, 8, jmax))
    za = np.load(ed_store.path(p, rule, "alpha", jmax=jmax))
    energy = ed_store._energy(p)
    ok = (str(z["energy"]) == energy and str(za["energy"]) == energy
          and json.loads(str(z["keys"])) == ed_store.keys(ed_store.subset(0, 8))
          and json.loads(str(z["family"])) == json.loads(str(za["family"])) == [list(d) for d in ed_store.family(jmax)])
    b, cols, beta = columns(z, jmax)
    return (b, cols, beta, za["alpha"]), energy, ok


def point(res, m):
    """[value, noise, y sum, z sum] of K_m from bordered_general's results (set 0 the value, sets 1, 2 the probes)."""
    r0 = res[0][f"K{m}"]
    noise = max(abs(res[s][f"K{m}"]["value"] - r0["value"]) for s in (1, 2))
    c = r0["coefs"]
    return [r0["value"], noise, float(sum(c[0::2])), float(sum(c[1::2]))]


def solve_named(A, basis, inp, want):
    """want: name -> (omega, m, idx or None); idx None: the functions of basis with total degree <= omega. One factorization
    per distinct subset; the two probe sets are the same for every subset (seed 3, as ed_trial5)."""
    rng = np.random.default_rng(3)
    sets = [inp, ed_trial4.probe(inp, rng), ed_trial4.probe(inp, rng)]
    groups = {}
    for name, (om, m, idx) in want.items():
        idx = tuple(idx if idx is not None else [i for i, (_, f) in enumerate(basis) if f.a + f.b + f.c <= om])
        groups.setdefault(idx, []).append((name, m))
    out = {}
    ms = tuple(range(1, inp[1].shape[0] // 2 + 1))
    for idx, names in groups.items():
        res = ed_trial4.bordered_general(A, list(idx), sets, ms)
        for name, m in names:
            out[name] = point(res, m)
        print(json.dumps({"N": len(idx), "points": [n for n, _ in names]}), flush=True)   # values are read after the run
    return out


def points(which):
    t0 = time.time()
    import de
    rows = {}
    if which == "10":
        import ed_trial3
        import ed_trial5
        full = de.de_set(8, *ed_trial3.PAIR)
        i30, i40 = ed_trial5.inputs("ladder4q30"), ed_trial5.inputs("ladder4q40")
        energy = str(np.load(ed_trial3.spath("ladder4q30", "a"))["energy"])
        A = amatrix(full, energy)
        rows.update(solve_named(A, full, i30, {"F10_O8_m5": (8, 5, None)}))
        rows.update({"Q10": solve_named(A, full, i40, {"Q10": (8, 5, None)})["Q10"]})     # the same probes, on ladder4q40
        with open(os.path.join(OUT, "ed_trial5_run12.json")) as fh:
            rows["F10_O8_m5_5ad"] = [json.load(fh)["rows"]["O8"]["K5"]["value"], 0.0, None, None]
    elif which in ("12", "16"):
        p = int(which)
        inp, energy, ok = new_inputs(p)
        basis = ed_store.subset(0, 8)
        A = amatrix(basis, energy)
        rows.update(solve_named(A, basis, inp, {("F12_O8_m5" if p == 12 else "C16"): (8, 5, None)}))
        rows[f"consistent_{p}"] = [1.0 if ok else 0.0, 0.0, None, None]
    elif which == "14":
        inp, energy, ok = new_inputs(14)
        basis = ed_store.subset(0, 8)
        A = amatrix(basis, energy)
        want = {f"F14_O{o}_m5": (o, 5, None) for o in OMEGAS}
        want.update({f"F14_O8_m{m}": (8, m, None) for m in MS})
        want["Cm6"] = (8, 6, None)
        rows.update(solve_named(A, basis, inp, want))
        rows["consistent_14"] = [1.0 if ok else 0.0, 0.0, None, None]
    elif which == "14c9":
        inp, energy, ok = new_inputs(14)
        z9 = np.load(ed_store.path(14, "ladder4q30", "ab", 9, 9, 6))
        b9, c9, beta9 = columns(z9, 6)
        k8 = ed_store.keys(ed_store.subset(0, 8))
        k9 = json.loads(str(z9["keys"]))
        same = (str(z9["energy"]) == energy and k9 == ed_store.keys(ed_store.subset(9, 9))
                and not {tuple(k) for k in k9} & {tuple(k) for k in k8}
                and bool(np.all(np.abs(beta9 - inp[2]) <= BETA_REL * np.abs(inp[2]))))
        basis = ed_store.subset(0, 8) + ed_store.subset(9, 9)
        joined = (np.concatenate([inp[0], b9]), np.concatenate([inp[1], c9], axis=1), inp[2], inp[3])
        A = amatrix(basis, energy)
        n8 = len(k8)
        rows.update(solve_named(A, basis, joined, {"C9": (9, 5, list(range(len(basis)))),
                                                   "C9_repro8": (8, 5, list(range(n8)))}))
        rows["consistent_14c9"] = [1.0 if (same and ok) else 0.0, 0.0, None, None]
    res = {"rule": "ED-1 (NOTES.md 5ae)", "points": rows, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, f"ed_rule1_points_{which}.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def _fail(out, g):
    out["guards"] = g
    out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
    return out


def apply(P):
    """Rule ED-1. P: name -> [value, noise, y sum, z sum]."""
    need = [f"F14_O{o}_m5" for o in OMEGAS] + [f"F14_O8_m{m}" for m in MS] + \
        ["F10_O8_m5", "F12_O8_m5", "Q10", "F10_O8_m5_5ad", "C16", "C9", "C9_repro8", "Cm6",
         "consistent_12", "consistent_14", "consistent_14c9", "consistent_16"]
    out = {"missing": [k for k in need if k not in P]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {k: P[k][0] for k in P}
    nz = {k: P[k][1] for k in P}
    used = sorted(set([f"F14_O{o}_m5" for o in OMEGAS] + [f"F14_O8_m{m}" for m in MS] + ["F10_O8_m5", "F12_O8_m5", "Q10"]))
    g = {"G1 rounding": all(nz[k] <= G1_MAX for k in used)}
    repro10 = v["F10_O8_m5"] - v["F10_O8_m5_5ad"]
    repro9 = v["C9_repro8"] - v["F14_O8_m5"]
    consistent = all(v[f"consistent_{k}"] == 1.0 for k in ("12", "14", "14c9", "16"))
    g["G2 reproduction"] = abs(repro10) <= REPRO_MAX and abs(repro9) <= REPRO_MAX and consistent
    t = {o: v[f"F14_O{o}_m5"] - v[f"F14_O{o - 1}_m5"] for o in OMEGAS[1:]}
    mu = {m: v[f"F14_O8_m{m}"] - v[f"F14_O8_m{m - 1}"] for m in MS[1:]}
    g["G3 monotone"] = all(x <= G3_TOL for x in list(t.values()) + list(mu.values()))
    T_m, i_m, ok_m = r1.tail(mu, 5, "geo")
    T_deg, i_deg, ok_deg = r1.tail(t, 8, "degree")
    g["G4 m direction"] = ok_m
    g["G5 degree"] = ok_deg
    dq = v["Q10"] - v["F10_O8_m5"]
    g["G6 quadrature"] = abs(dq) <= G6_MAX and nz["Q10"] <= G1_MAX
    ysum, zsum = P["F14_O8_m5"][2], P["F14_O8_m5"][3]
    g["G7 coefficient sums"] = abs(ysum - 1) <= COEF_TOL and abs(zsum - 1) <= COEF_TOL
    s = {1: v["F12_O8_m5"] - v["F10_O8_m5"], 2: v["F14_O8_m5"] - v["F12_O8_m5"]}
    out.update({"degree steps": t, "degree": i_deg, "m steps": mu, "m": i_m, "psi steps": s, "dq": dq,
                "coefficient sums": [ysum, zsum], "reproductions": {"F10 vs 5ad": repro10, "C9 restricted": repro9}})
    if not (ok_deg and ok_m):
        return _fail(out, g)
    U_deg = 2 * abs(t[8]) + abs(T_deg)
    U_m = 2 * abs(mu[5]) + abs(T_m)
    s_max = max(abs(s[1]), abs(s[2]))
    if s_max <= SMALL * U_deg:
        T_psi, U_psi, ok_psi = 0.0, 2 * s_max, True
        i_psi = {"small": True, "s_max": s_max, "U_deg": U_deg}
    elif abs(s[1]) < r1.FLOOR and abs(s[2]) < r1.FLOOR:
        T_psi, U_psi, ok_psi = 0.0, 2 * s_max, True
        i_psi = {"small": False, "converged": True}
    else:
        r_psi = s[2] / s[1] if s[1] != 0 else float("inf")
        ok_psi = s[1] * s[2] > 0 and r_psi < r1.R_MAX
        T_psi = s[2] * r_psi / (1 - r_psi) if ok_psi else None
        U_psi = 2 * abs(s[2]) + abs(T_psi) if ok_psi else None
        i_psi = {"small": False, "r_psi": r_psi}
    g["G8 psi"] = ok_psi
    out["psi"] = i_psi
    if not ok_psi:
        return _fail(out, g)
    d_noise = max(nz[k] for k in used)
    V = v["F14_O8_m5"] + T_deg + T_m + T_psi
    parts = {"degree: 2|t_8| + |T_deg|": U_deg, "m: 2|mu_5| + |T_m|": U_m,
             "psi: " + ("2 s_max" if i_psi.get("small") or i_psi.get("converged") else "2|s2| + |T_psi|"): U_psi,
             "quadrature |dq|": abs(dq), "d_noise": d_noise}
    u = sum(parts.values())
    s3 = v["C16"] - v["F14_O8_m5"]
    t9 = v["C9"] - v["F14_O8_m5"]
    mu6 = v["Cm6"] - v["F14_O8_m5"]
    g["G9 psi check"] = abs(s3) <= U_psi and nz["C16"] <= G1_MAX
    g["G10 degree check"] = -abs(t[8]) <= t9 <= G3_TOL and v["C9"] >= V - u and nz["C9"] <= CHECK_NOISE * u
    g["G11 m check"] = -abs(mu[5]) <= mu6 <= G3_TOL and v["Cm6"] >= V - u and nz["Cm6"] <= CHECK_NOISE * u
    out.update({"T_deg": T_deg, "T_m": T_m, "T_psi": T_psi, "base F(14; 8; 5)": v["F14_O8_m5"], "V": V, "u": u,
                "u parts": parts, "checks": {"s3": s3, "U_psi": U_psi, "noise C16": nz["C16"], "t_9": t9,
                                             "noise C9": nz["C9"], "mu_6": mu6, "noise Cm6": nz["Cm6"], "V - u": V - u},
                "guards": g})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        for k in ("V", "u"):
            out["rejected " + k] = out.pop(k)
        return out
    out["outcome"] = "value"
    return out


def main():
    if sys.argv[1] == "points":
        points(sys.argv[2])
        return
    P = {}
    for w in ("10", "12", "14", "14c9", "16"):
        with open(os.path.join(OUT, f"ed_rule1_points_{w}.json")) as fh:
            P.update(json.load(fh)["points"])
    res = apply(P)
    for key in ("degree steps", "m steps", "psi steps"):
        if key in res:
            res[key] = {str(k): x for k, x in res[key].items()}
    res = {"rule": "ED-1 (NOTES.md 5ae)", "points": P, **res}
    print(json.dumps({k: res[k] for k in res if k != "points"}, indent=1))
    with open(os.path.join(OUT, "ed_rule1.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
