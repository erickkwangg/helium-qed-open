"""R3c (blind checker), run 29: rule DD-3 for D_D (NOTES.md 8bm), the p1.p2 part of PYP16's E_iv (arXiv:1610.04060v1, eq. label
`Eiv`; E_iv = -5 E_D + D_D, NOTES.md 8au). Written knowing every point of rule DD-2 (NOTES.md 8bk, 8bl,
out/dd_rule2_points.json) and pushed before its new points; `apply` applies it as written and reads no published or lead value.

F(p; Omega; m) is rule DD-2's (dd_rule2.ExtDerivD on de.de_set(Omega, 5/2, 4/5) plus K_m[psi] plus K_m[phi1], w = 1/3), and every
DD-2 point is used as it stands. New here: F'(14; Omega; m), the same points with every S(14) input (b, b1, a, m, alpha, mu, beta)
on the second rule, ladder4q40, from stores made in run 29 from run 29's S(14) and phi1 caches, solved on the same exact matrices.
F' - F is the real input error of a point (the other quadrature rule, its own rounding, and the last digits of the rebuilt
states); the probe noise (relative 1e-13 on every element) measures the conditioning of the bordered system and is reported, not
used (NOTES.md 5q; rules DX-4, XBC-3).

Run from the repository root:
    python helium/checks/r3c/dd_rule3.py mats      # exact S, H, K on de_set(10) -> cache/dd_mats_de10.json (no D_D)
    python helium/checks/r3c/dd_rule3.py points    # waits for the ladder4q40 stores, merges them -> out/dd_rule3_points.json
    python helium/checks/r3c/dd_rule3.py apply     # -> out/dd_rule3.json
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
CACHE = os.path.join(HERE, "cache")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import dd_rule2 as r2  # noqa: E402
import dd_sing_store as dss  # noqa: E402

R30, R40 = r2.R30, r2.R40
JMAX = r2.JMAX
O_STAR = r2.O_STAR                         # 10: the base point, as in DD-2
OMEGAS_NEW = (4, 5, 6, 7, 8, 9, 10)        # F'(14; Omega; 8), every subset
M_NEW = (5, 6, 7)                          # F'(14; 10; m), m = 5..7 (m = 8 is the base point)
NC, NF = 3, 2                              # the ladder4q40 stores of run 29: cross in 3 parts, family blocks in 2
# the S(14) points the rule's parts read at Omega >= 8: degree (8, 9, 10), m (5 to 8 at 10; m = 5 for G8 only), psi (14; 8; 8)
E_POINTS = ("F14_O8_m8", "F14_O9_m8", "F14_O10_m8", "F14_O10_m5", "F14_O10_m6", "F14_O10_m7")
E_FRAC = 0.1                               # G1'': e <= E_FRAC * u
REBUILT_REL = 1e-9                         # G5': stores of caches rebuilt in different runs (8bl measured up to 3.3e-10)
REPRO_ABS = r2.REPRO_ABS                   # G7': 1e-12 plus the points' probe noise


def mats_path(omega=O_STAR):
    return os.path.join(CACHE, f"dd_mats_de{omega}.json")


def build_mats(omega=O_STAR):
    """Exact H, S (de.build_matrices) and K (de.build_mp) on de_set(omega), saved as strings (integrals only, no D_D)."""
    import de
    t0 = time.time()
    basis = de.de_set(omega, *dss.PAIR)
    H, S = de.build_matrices(basis, 2)
    K = de.build_mp(basis)
    n = len(basis)
    out = {"keys": dss.keys(basis), "seconds": round(time.time() - t0, 1)}
    for name, M in (("H", H), ("S", S), ("K", K)):
        out[name] = [[str(M[i, j]) for j in range(n)] for i in range(n)]
    tmp = mats_path(omega) + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(out, fh)
    os.replace(tmp, mats_path(omega))
    return n, out["seconds"]


def load_mats(omega=O_STAR):
    import de
    import flint
    with open(mats_path(omega)) as fh:
        d = json.load(fh)
    basis = de.de_set(omega, *dss.PAIR)
    assert d["keys"] == dss.keys(basis), "the saved matrices are not on de_set(omega) in order"
    return basis, tuple(flint.fmpq_mat(d[name]) for name in ("H", "S", "K"))


# ------------------------------------------------------------------------------------------------------------------
# G5' for the new stores


def consistency_new(el, meta, meta_f):
    """The ladder4q40 stores of run 29 (S(14) on de_set(10)): strings equal to each other and to the cache, functions equal to
    de_set(10) in order, b and b1 against rule DD-1's ladder4q40 store (the same rule, an earlier cache) within REBUILT_REL."""
    import de
    import ed_store
    c = {}
    energy = ed_store._energy(14)
    c["energy strings"] = meta["energy"] == meta_f["energy"] == energy
    c["k strings (cross, family)"] = meta["k"] == meta_f["k"]
    c["family strings"] = meta["family"] == meta_f["family"] == json.dumps(ed_store.family(JMAX))
    c["quad strings"] = meta["quad"] == meta_f["quad"] == R40
    c["functions = de_set(10) in order"] = [list(k) for k in el["keys"]] == dss.keys(de.de_set(O_STAR, *dss.PAIR))
    z = np.load(os.path.join(BV, "dd_single_14_de10_ladder4q40.npz"))
    dk = [tuple(k) for k in json.loads(str(z["keys"]))]
    c["dd store functions equal"] = dk == [tuple(k) for k in el["keys"]]
    if c["dd store functions equal"]:
        c["b vs DD-1 ladder4q40 store (norm-relative)"] = float(np.linalg.norm(el["b"] - z["b"]) / np.linalg.norm(z["b"]))
        c["b1 vs DD-1 ladder4q40 store (norm-relative)"] = float(np.linalg.norm(el["b1"] - z["b1"]) / np.linalg.norm(z["b1"]))
    c["k string vs dd store"] = meta["k"] == str(z["p_mean"])
    c["energy vs dd store"] = str(z["energy"]) == energy
    c["b ok"] = bool(c["dd store functions equal"] and c["b vs DD-1 ladder4q40 store (norm-relative)"] <= REBUILT_REL and
                     c["b1 vs DD-1 ladder4q40 store (norm-relative)"] <= REBUILT_REL)
    return {k: (bool(v) if isinstance(v, (bool, np.bool_)) else v) for k, v in c.items()}


def g5_prime(cons2, cons3):
    """G5' (8bm): DD-2's string checks as they were; DD-2's measured differences against stores of earlier caches (DD-1's, ED-2's)
    within REBUILT_REL instead of 1e-13 and 1e-12; the new stores by consistency_new."""
    ok = {}
    for name, c in cons2.items():
        strings = (c["energy strings"] and c["k strings (cross, family)"] and c["family strings"] and
                   c.get("k string vs dd store", True) and c.get("energy vs dd store", True) and c.get("ED-2 stores complete", True))
        diffs = [c[k] for k in ("b vs dd store (norm-relative)", "b1 vs dd store (norm-relative)", "a of K[psi] vs ED-2 (relative)",
                                "beta of K[psi] vs ED-2 (relative)", "b vs ED-2 (norm-relative)",
                                "alpha of K[psi] vs ED-2 (relative)") if k in c]
        ok[f"DD-2 {name}"] = bool(strings and all(d <= REBUILT_REL for d in diffs))
    c = cons3
    ok["new 14 ladder4q40"] = bool(c["energy strings"] and c["k strings (cross, family)"] and c["family strings"] and
                                   c["quad strings"] and c["functions = de_set(10) in order"] and c["k string vs dd store"] and
                                   c["energy vs dd store"] and c["b ok"])
    return ok


# ------------------------------------------------------------------------------------------------------------------
# points


def _loadable(paths):
    for p in paths:
        if not os.path.exists(p):
            return False
        try:
            with np.load(p) as z:
                for key in z.files:
                    z[key]
        except Exception:
            return False
    return True


def merged_inputs(poll=20):
    """Wait for the parts of run 29's ladder4q40 stores, merge them (dd_sing_store's checks), load them."""
    pc = dss.path(14, R40, "cross", JMAX, O_STAR, 0, O_STAR)
    pf = dss.path(14, R40, "family", JMAX)
    parts_c = [dss.path(14, R40, "cross", JMAX, O_STAR, 0, O_STAR, i, NC) for i in range(NC)]
    parts_f = [dss.path(14, R40, "family", JMAX, i=i, n=NF) for i in range(NF)]
    while not ((os.path.exists(pc) or _loadable(parts_c)) and (os.path.exists(pf) or _loadable(parts_f))):
        time.sleep(poll)
    if not os.path.exists(pc):
        dss.merge_cross(14, R40, O_STAR, 0, O_STAR, JMAX, NC)
    if not os.path.exists(pf):
        dss.merge_family(14, R40, JMAX, NF)
    return r2.load_inputs(14, R40, O_STAR, 0, O_STAR)


def points():
    import ed_store
    t0 = time.time()
    while not os.path.exists(mats_path()):
        time.sleep(20)
    basis, mats = load_mats()
    keys = [tuple(k) for k in dss.keys(basis)]
    pos = {k: i for i, k in enumerate(keys)}
    der = r2.ExtDerivD(basis, mats=mats)
    print(json.dumps({"matrices": len(basis), "seconds": round(time.time() - t0, 1)}), flush=True)
    el, meta, meta_f = merged_inputs()
    res = {"rule": "DD-3 (NOTES.md 8bm)", "points": {}, "consistent": consistency_new(el, meta, meta_f)}
    energy = ed_store._energy(14)
    for om in OMEGAS_NEW:
        sel = [i for i, k in enumerate(el["keys"]) if k[1] + k[2] + k[3] <= om]
        idx = [pos[el["keys"][i]] for i in sel]
        subsets = {"m8": r2.SUBSETS["m8"], "psi8": r2.SUBSETS["psi8"], "plain": []}
        if om == O_STAR:
            subsets.update({f"m{j}": r2.SUBSETS[f"m{j}"] for j in M_NEW})
        vals = der.solve(energy, meta["k"], idx, r2.probe_sets(r2.restrict(el, sel)), subsets)
        for name in subsets:
            res["points"][f"F14_O{om}_{name}"] = r2._row(vals, name)
        print(json.dumps({"point": f"F'14_O{om}", "N": len(idx), "seconds": round(time.time() - t0, 1)}), flush=True)
    res["seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(OUT, "dd_rule3_points.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


# ------------------------------------------------------------------------------------------------------------------
# the rule


def apply(P2, cons2, P3, cons3, ed2, dd1):
    """Rule DD-3. P2: rule DD-2's points; P3: the new points F' (name -> [D, probe noise of D, E_D, probe noise of E_D]); cons2,
    cons3: the store checks; ed2, dd1: rule ED-2's and DD-1's stored points."""
    base = r2.apply(P2, cons2, ed2, dd1)          # DD-2's parts, steps and guards on DD-2's points
    parts = base["parts"]
    out = {"degree steps": base["degree steps"], "m steps": base["m steps"], "psi steps": base["psi steps"]}
    V = P2[f"F14_O{O_STAR}_m8"][0] + parts["T_psi"]
    diffs = {k: P3[k][0] - P2[k][0] for k in E_POINTS}
    e = max(abs(x) for x in diffs.values())
    u = parts["degree"] + parts["m"] + parts["psi"] + abs(parts["dq"]) + e
    out.update({"V": V, "u": u, "parts": {"degree": parts["degree"], "m": parts["m"], "psi": parts["psi"], "dq": parts["dq"],
                                          "e (real input error)": e, "T_psi": parts["T_psi"]},
                "real input errors F' - F": diffs})
    g = {}
    g["G1'' real input error"] = e <= E_FRAC * u
    g["G2' check step"] = base["guards"]["G2' check step"]
    g["G3 psi"] = base["guards"]["G3 psi"]
    g["G4 quadrature"] = abs(parts["dq"]) <= r2.DQ_FRAC * u
    g5 = g5_prime(cons2, cons3)
    out["G5' stores"] = g5
    g["G5' stores"] = all(g5.values())
    c11 = P2[f"F14_O{r2.O_CHECK}_m8"][0]
    g["G6 check point"] = abs(c11 - V) <= u
    g["G7 reproductions (DD-2's)"] = base["guards"]["G7 reproductions"]
    # G7': the plain F'(14; 10) reproduces rule DD-1's ladder4q40 point (D_D and E_D)
    d1 = dd1[f"Fq14_O{O_STAR}"]
    p = P3[f"F14_O{O_STAR}_plain"]
    rep = {"D_D": abs(p[0] - d1[0]) - (REPRO_ABS + d1[1] + p[1]), "E_D": abs(p[2] - d1[2]) - (REPRO_ABS + d1[3] + p[3])}
    out["G7' margins (negative = within)"] = rep
    g["G7' DD-1 ladder4q40 point"] = all(x <= 0 for x in rep.values())
    g["G8 m steps"] = base["guards"]["G8 m steps"]
    g = {k: bool(x) for k, x in g.items()}
    out["guards"] = g
    # reported, not part of the rule
    out["reported"] = {
        "probe noise (largest, DD-2's points the parts read)": parts["noise"],
        "probe noise of F'(14; 10; 8)": P3[f"F14_O{O_STAR}_m8"][1],
        "F' - F at every new point (D_D)": {k: P3[k][0] - P2[k][0] for k in P3 if k in P2},
        "F' degree steps": {str(om): P3[f"F14_O{om}_m8"][0] - P3[f"F14_O{om - 1}_m8"][0] for om in OMEGAS_NEW[1:]},
        "C11": c11, "C11 - V": c11 - V,
    }
    out["outcome"] = "value" if all(g.values()) else "no value: " + ", ".join(k for k, x in g.items() if not x)
    if not all(g.values()):
        out["rejected V"], out["rejected u"] = out.pop("V"), out.pop("u")
    return out


def main():
    cmd = sys.argv[1]
    if cmd == "mats":
        print(json.dumps(dict(zip(("functions", "seconds"), build_mats()))), flush=True)
        return
    if cmd == "points":
        points()
        return
    with open(os.path.join(OUT, "dd_rule2_points.json")) as fh:
        p2 = json.load(fh)
    with open(os.path.join(OUT, "dd_rule3_points.json")) as fh:
        p3 = json.load(fh)
    with open(os.path.join(OUT, "ed_rule2_points_14.json")) as fh:
        ed2 = json.load(fh)["points"]
    with open(os.path.join(OUT, "dd_rule1_points_14.json")) as fh:
        dd1 = json.load(fh)["points"]
    res = apply(p2["points"], p2["consistent"], p3["points"], p3["consistent"], ed2, dd1)
    res["rule"] = "DD-3 (NOTES.md 8bm)"
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "dd_rule3.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
