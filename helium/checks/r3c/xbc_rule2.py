"""R3c (blind checker), run 24: rules XBC-2 (for X_B, X_C) and DX-2 (for D_B, D_C), NOTES.md 8aw, written knowing every point
of rule XBC-1 and no point of rule DX-1, and pushed before their new check points.

Both apply the XBC-1 formulas (xbc_rule1.apply_term) to the stored points of XBC-1 or DX-1 (none recomputed), with G1 replaced by
G1' (noise of every point used <= 0.1 u) and two new checks on points computed after the rules were pushed:
  G7: the base point F(14; 10; D4) with two new probes (seed 11): noise <= 0.1 u;
  G8: C11' - C11, every input of the n = 11 point on ladder5 (new ladder5 stores of the 103 functions n = 11 adds), solved on the
      same matrix as C11 in one factorization: |C11' - C11| <= 0.1 u. The same solve reproduces the stored C11 (reported).
DX-2 is used only if DX-1's points fail a guard of DX-1.

Run from the repository root:
    python helium/checks/r3c/xbc_rule2.py checks X|D B|C   # -> out/xbc_rule2_checks_<X|D>_<B|C>.json
    python helium/checks/r3c/xbc_rule2.py apply X|D        # -> out/xbc_rule2.json or out/dx_rule2.json
Every number is an estimate, in units of m alpha^6 per unit m/M, for the atom's level. Nothing here reads a published or lead
value.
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

SHARE = 0.1      # G1', G7, G8: at most this share of u
DTAG = xr.DTAG


def x5_extra_path(term):
    if term == "B":
        return xr.x_path("B", 14, "ladder5", extra=True)
    return os.path.join(BV, f"xbc_C_single_14_P_11{DTAG}_ladder5_extra_n10_b.npz")


def second_path(kind, term, quad="ladder4", extra=False):
    """The second vector of the pair: b_R (kind X) or b1 (kind D)."""
    if kind == "X":
        return xr.r_path(term, 14, quad, extra)
    import dx_rule1
    return dx_rule1.d_path(term, 14, quad, extra)


def _load(path, key):
    z = np.load(path)
    return json.loads(str(z["prims"])), z[key], str(z["energy"]), (str(z["p_mean"]) if "p_mean" in z else None)


def probes(a, b, seed):
    rng = np.random.default_rng(seed)
    out = [(a, b)]
    for _ in range(2):
        out.append((a * (1 + 1e-13 * rng.standard_normal(len(a))), b * (1 + 1e-13 * rng.standard_normal(len(b)))))
    return out


def checks(kind, term):
    """G7's and G8's points for kind X (cross term) or D (p1.p2 part) of term B or C."""
    import run_ebc
    t0 = time.time()
    key2 = "b" if kind == "X" else "b1"
    T = xr.TERMS[term]
    p10, a10, e14, _ = _load(xr.x_path(term, 14), "b")
    _, c10, _, k14 = _load(second_path(kind, term), key2)
    pe_, ae, _, _ = _load(xr.x_path(term, 14, extra=True), "b")
    _, ce, _, _ = _load(second_path(kind, term, extra=True), key2)
    q10, qa10, _, _ = _load(xr.x_path(term, 14, "ladder5"), "b")
    _, qc10, _, _ = _load(second_path(kind, term, "ladder5"), key2)
    qpe, qae, qe14, _ = _load(x5_extra_path(term), "b")
    _, qce, _, _ = _load(second_path(kind, term, "ladder5", extra=True), key2)
    consistent = {"ladder5 n10 prims": q10 == p10, "ladder5 extra prims": qpe == pe_, "ladder5 extra energy": qe14 == e14}
    allp = p10 + pe_
    where = {tuple(p): i for i, p in enumerate(allp)}

    def idx(n):
        return sorted(where[k] for k in xr.keyed(run_ebc.ladder_basis(n, T["sign"], xr.DEEP)))
    A, C = np.concatenate([a10, ae]), np.concatenate([c10, ce])
    QA, QC = np.concatenate([qa10, qae]), np.concatenate([qc10, qce])
    if kind == "X":
        solver = xr.Bilinear(allp, T["sign"], T["w"])
        solve = lambda ix, pairs: solver.solve(e14, ix, pairs)  # noqa: E731
    else:
        import dx_rule1
        solver = dx_rule1.Deriv(allp, T["sign"], T["w"])
        solve = lambda ix, pairs: solver.solve(e14, k14, ix, pairs)  # noqa: E731
    v = solve(idx(10), probes(A, C, 11))
    g7 = {"base": v[0], "noise seed 11": max(abs(x - v[0]) for x in v[1:])}
    v = solve(idx(11), [(A, C), (QA, QC)])
    g8 = {"C11 (ladder4)": v[0], "C11' (ladder5)": v[1], "C11' - C11": v[1] - v[0]}
    res = {"rules": "XBC-2 / DX-2 (NOTES.md 8aw)", "kind": kind, "term": term, "G7": g7, "G8": g8,
           "consistent": consistent, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, f"xbc_rule2_checks_{kind}_{term}.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def apply_term2(P, consistent, chk, stored_c11):
    """XBC-1's formulas with G1' and the checks G7, G8."""
    r = xr.apply_term(P, consistent)
    V, u = (r["value"], r["u"]) if r["value"] is not None else tuple(r["rejected V, u"])
    g = dict(r["guards"])
    noise = r["parts of u"]["noise"]
    del g["G1 noise"]
    g["G1' noise <= 0.1 u"] = noise <= SHARE * u
    g["G7 seed-11 noise <= 0.1 u"] = chk["G7"]["noise seed 11"] <= SHARE * u
    g["G8 |C11' - C11| <= 0.1 u"] = abs(chk["G8"]["C11' - C11"]) <= SHARE * u
    g["G5 consistent"] = g["G5 consistent"] and all(chk["consistent"].values())
    ok = all(g.values())
    out = {k: x for k, x in r.items() if k not in ("value", "u", "rejected V, u", "guards")}
    out.update({"value": V if ok else None, "u": u if ok else None, "rejected V, u": None if ok else [V, u], "guards": g,
                "G7": chk["G7"], "G8": chk["G8"], "C11 reproduced": chk["G8"]["C11 (ladder4)"] - stored_c11})
    return out


def main():
    if sys.argv[1] == "checks":
        checks(sys.argv[2], sys.argv[3])
        return
    kind = sys.argv[2]
    pre = "xbc_rule1" if kind == "X" else "dx_rule1"
    res = {"rule": ("XBC-2" if kind == "X" else "DX-2") + " (NOTES.md 8aw)"}
    for term in ("B", "C"):
        with open(os.path.join(OUT, f"{pre}_points_{term}.json")) as fh:
            z = json.load(fh)
        with open(os.path.join(OUT, f"xbc_rule2_checks_{kind}_{term}.json")) as fh:
            chk = json.load(fh)
        P = {k: tuple(x) for k, x in z["points"].items()}
        r = apply_term2(P, z["consistent"], chk, P["C11"][0])
        r["degree steps"] = {str(k): x for k, x in r["degree steps"].items()}
        res[("X_" if kind == "X" else "D_") + term] = r
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "xbc_rule2.json" if kind == "X" else "dx_rule2.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
