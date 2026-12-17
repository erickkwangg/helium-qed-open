"""R3c (blind checker), run 27: rule XBC-3 for X_B (NOTES.md 8bh), the recoil cross term of PYP16's E_ii (arXiv:1610.04060v1, eq.
label `Eii`; NOTES.md 8au), on rule EB-2's response space: the plain P-even ladder plus chi0 = chi_s'[psi] with a free coefficient.
Written knowing every point of XBC-1, XBC-2, EB-1, EB-2 and DX-3 (and no X_B with chi0), pushed before any of its points.

F(m; n; Dk) = X_B = 2 w [b_R^T c + beta_R d] (w = 2/3) with c, d rule EB-1's bordered response: on run_ebc.ladder_basis(n, +1,
Dk), A = (E S - H) pi^2 exact (pe.py, 320-bit arb), u = A^-1 b, v = A^-1 a, d = -(beta0 + a^T u)/(alpha + a^T v), c = u + v d.
b, a, alpha, beta0 from rule EB-2's stores; b_R from rule XBC-1's stores (run_ebc 'RB'); beta_R = <chi0|d_M H_B psi> from
xb_sing.py (out/xb_beta_r.json). Also returned, as checks (G5): the plain value 2 w b_R^T u (XBC-1's points) and the chi0-only
E_B w [b^T u - (beta0 + a^T u)^2/(alpha + a^T v)] (EB-1's points).

Run from the repository root, after out/xb_beta_r.json holds S10, S12, S14, S16 on ladder4q30 and S14 on ladder4q40:
    python helium/checks/r3c/xbc_rule3.py points     # -> out/xbc_rule3_points.json
    python helium/checks/r3c/xbc_rule3.py apply      # -> out/xbc_rule3.json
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
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import xbc_rule1 as xr  # noqa: E402

W = 2.0 / 3.0
SIGN = +1
K_DEG = 10.0       # u_deg = K_DEG * max(|t9|, |t10|) (no ratio; as rule DX-4)
STEP_MAX = 1.5     # G2'': |t11| <= STEP_MAX * max(|t9|, |t10|)
SHARE = 0.1        # G1', G7, G8
G4_MAX = 1e-8
REPRO_MAX = 1e-12  # G5: plain value against XBC-1's points, chi0-only E_B against EB-1's, beta_B against the EB stores' beta
QS = {"ladder4": "ladder4q30", "ladder5": "ladder4q40"}


def load(m, quad="ladder4", extra=False, betas=None):
    """(prims, inputs dict, consistency dict, energy string) of one store pair and the beta elements of S(m) on the rule."""
    zx, zr = np.load(xr.x_path("B", m, quad, extra)), np.load(xr.r_path("B", m, quad, extra))
    px, pr = json.loads(str(zx["prims"])), json.loads(str(zr["prims"]))
    if betas is None:
        with open(os.path.join(OUT, "xb_beta_r.json")) as fh:
            betas = json.load(fh)
    bt = betas[f"S{m} {QS[quad]}"]
    el = {"b": np.array(zx["b"]), "a": np.array(zx["a_k"]), "bR": np.array(zr["b"]), "alpha": float(zx["alpha"]),
          "beta0": float(zx["beta"]), "betaR": float(bt["beta_R"])}
    c = {"prims equal": px == pr, "energy strings equal": str(zx["energy"]) == str(zr["energy"]) == bt["energy"],
         "beta_B = the EB store's beta": abs(bt["beta_B"] / float(zx["beta"]) - 1) <= REPRO_MAX}
    return px, el, c, str(zx["energy"])


def join(A, B):
    """n = 10 inputs with the n = 11 extra ones (the border scalars must agree: checked)."""
    out = {key: np.concatenate([A[key], B[key]]) for key in ("b", "a", "bR")}
    out.update({key: A[key] for key in ("alpha", "beta0", "betaR")})
    same = all(abs(A[key] / B[key] - 1) <= 1e-13 for key in ("alpha", "beta0", "betaR"))
    return out, bool(same)


def pad(el, n_extra):
    out = dict(el)
    for key in ("b", "a", "bR"):
        out[key] = np.concatenate([el[key], np.zeros(n_extra)])
    return out


def probe_sets(el, seed, count=2):
    rng = np.random.default_rng(seed)
    out = [el]
    for _ in range(count):
        p = {key: el[key] * (1 + 1e-13 * rng.standard_normal(el[key].shape)) for key in ("b", "a", "bR")}
        p.update({key: el[key] * (1 + 1e-13 * rng.standard_normal()) for key in ("alpha", "beta0", "betaR")})
        out.append(p)
    return out


class BorderX(xr.Bilinear):
    """xbc_rule1.Bilinear's exact S, H, with chi0 as one border function."""

    def __init__(self, prims, prec=320):
        super().__init__(prims, SIGN, W, prec)

    def solve_x(self, E_str, idx, sets):
        """For each input set: (X_B with chi0, the plain X_B, E_B with chi0, d)."""
        import flint
        flint.ctx.prec = self.prec
        pi2 = flint.arb.pi() ** 2
        E = flint.arb(E_str)
        n = len(idx)
        M = flint.arb_mat(n, n)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                M[p, q] = (self.S[i, j] * E - self.H[i, j]) * pi2
        A = lambda x: flint.arb(repr(float(x)))  # noqa: E731
        rhs = flint.arb_mat(n, 2 * len(sets))
        for t, el in enumerate(sets):
            for p, i in enumerate(idx):
                rhs[p, 2 * t] = A(el["b"][i])
                rhs[p, 2 * t + 1] = A(el["a"][i])
        X = M.solve(rhs, nonstop=True)
        out = []
        for t, el in enumerate(sets):
            bu, au, av, ru, rv = (flint.arb(0) for _ in range(5))
            for p, i in enumerate(idx):
                u, v = X[p, 2 * t], X[p, 2 * t + 1]
                bi, ai, ri = A(el["b"][i]), A(el["a"][i]), A(el["bR"][i])
                bu += bi * u
                au += ai * u
                av += ai * v
                ru += ri * u
                rv += ri * v
            num = A(el["beta0"]) + au
            den = A(el["alpha"]) + av
            d = -num / den
            x = 2 * self.w * (ru + (rv + A(el["betaR"])) * d)
            out.append((float(x.mid()), float((2 * self.w * ru).mid()), float((self.w * (bu - num * num / den)).mid()),
                        float(d.mid())))
        return out


def _vn(res):
    """[value, noise (larger shift under the two probes), plain value, E_B with chi0, d]."""
    return [res[0][0], max(abs(r[0] - res[0][0]) for r in res[1:3]), res[0][1], res[0][2], res[0][3]]


NEEDED = ("S10 ladder4q30", "S12 ladder4q30", "S14 ladder4q30", "S16 ladder4q30", "S14 ladder4q40")


def _wait_for_betas():
    """Wait until out/xb_beta_r.json holds every beta element the points need (the matrices are built first; run 27)."""
    path = os.path.join(OUT, "xb_beta_r.json")
    while True:
        if os.path.exists(path):
            try:
                with open(path) as fh:
                    betas = json.load(fh)
                if all(k in betas for k in NEEDED):
                    return betas
            except ValueError:
                pass
        time.sleep(10)


def points():
    import run_ebc
    t0 = time.time()
    prims = [json.loads(str(np.load(xr.x_path("B", 14, extra=x))["prims"])) for x in (False, True)]
    der = BorderX(prims[0] + prims[1])
    print(json.dumps({"matrices built": round(time.time() - t0, 1)}), flush=True)
    betas = _wait_for_betas()
    p10, e10, c10, en = load(14, betas=betas)
    pex, eex, cex, enx = load(14, extra=True, betas=betas)
    q10, qe10, qc10, qen = load(14, "ladder5", betas=betas)
    qpx, qex, qcx, qenx = load(14, "ladder5", extra=True, betas=betas)
    allp = p10 + pex
    el, same = join(e10, eex)
    qel, qsame = join(qe10, qex)
    consistent = {f"S14 n10 {k}": v for k, v in c10.items()}
    consistent.update({f"S14 n11 extra {k}": v for k, v in cex.items()})
    consistent.update({f"S14 ladder5 n10 {k}": v for k, v in qc10.items()})
    consistent.update({f"S14 ladder5 n11 extra {k}": v for k, v in qcx.items()})
    with open(os.path.join(HERE, "cache", "2S3_single_14.json")) as fh:
        e_cache = json.load(fh)["energy"]
    consistent.update({"border scalars of the n10 and extra stores equal": same and qsame,
                       "energy of all S(14) stores = cache": {en, enx, qen, qenx} == {e_cache},
                       "ladder5 prims equal": q10 == p10 and qpx == pex,
                       "n11 = ladder_basis(11)": sorted(map(tuple, allp)) == sorted(xr.keyed(run_ebc.ladder_basis(11, SIGN, xr.DEEP))),
                       "n10 = ladder_basis(10), in order": [tuple(p) for p in p10] == xr.keyed(run_ebc.ladder_basis(10, SIGN, xr.DEEP))})
    consistent["matrix prims = the stores' prims"] = prims[0] + prims[1] == allp
    where = {tuple(p): i for i, p in enumerate(allp)}

    def idx(n, deep):
        return sorted(where[k] for k in xr.keyed(run_ebc.ladder_basis(n, SIGN, deep)))
    rows = {}
    for n in xr.NS:
        sets = probe_sets(el, 3)
        if n == 10:
            sets += [qel] + probe_sets(el, 11)[1:]
        res = der.solve_x(en, idx(n, xr.DEEP), sets)
        rows[f"F14_n{n}"] = _vn(res)
        if n == 10:
            rows["Fq14_n10"] = [res[3][0], 0.0, res[3][1], res[3][2], res[3][3]]
            rows["G7 seed-11 noise"] = [max(abs(r[0] - res[0][0]) for r in res[4:6]), 0.0]
        print(json.dumps({"point": f"F14_n{n}", "seconds": round(time.time() - t0, 1)}), flush=True)  # values read after the run
    for k in range(4):
        rows[f"F14_n10_D{k}"] = _vn(der.solve_x(en, idx(10, xr.DEEP[:k]), probe_sets(el, 3)))
    res = der.solve_x(en, idx(11, xr.DEEP), probe_sets(el, 3) + [qel])
    rows["C11"] = _vn(res)
    rows["C11'"] = [res[3][0], 0.0, res[3][1], res[3][2], res[3][3]]
    print(json.dumps({"point": "C11", "seconds": round(time.time() - t0, 1)}), flush=True)
    n10 = list(range(len(p10)))
    for m in (10, 12, 16):
        pm, elm, cm, enm = load(m, betas=betas)
        consistent.update({f"S{m} n10 {k}": v for k, v in cm.items()})
        consistent[f"S{m} prims = S(14)'s"] = pm == p10
        with open(os.path.join(HERE, "cache", f"2S3_single_{m}.json")) as fh:
            consistent[f"S{m} energy = cache"] = json.load(fh)["energy"] == enm
        name = "C16" if m == 16 else f"F{m}_n10"
        rows[name] = _vn(der.solve_x(enm, n10, probe_sets(pad(elm, len(pex)), 3)))
        print(json.dumps({"point": name, "seconds": round(time.time() - t0, 1)}), flush=True)
    out = {"rule": "XBC-3 (NOTES.md 8bh)", "points": rows, "consistent": consistent,
           "N": {"n10": len(p10), "n11 extra": len(pex)}, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "xbc_rule3_points.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


def apply(P, consistent, x1, eb1):
    """Rule XBC-3 (NOTES.md 8bh). P: this rule's points; x1: XBC-1's points for X_B (name -> [value, noise]); eb1: EB-1's."""
    F = {n: P[f"F14_n{n}"][0] for n in xr.NS}
    t = {n: F[n] - F[n - 1] for n in xr.NS[1:]}
    tmax = max(abs(t[9]), abs(t[10]))
    u_deg = K_DEG * tmax
    D = [P[f"F14_n10_D{k}"][0] for k in range(4)] + [F[10]]
    d = [D[k] - D[k - 1] for k in range(1, 5)]
    u_dep, r_d, ok_d, _ = xr._part(d, "depth")
    s1 = P["F12_n10"][0] - P["F10_n10"][0]
    s2 = F[10] - P["F12_n10"][0]
    u_psi = 2 * max(abs(s1), abs(s2))
    dq = P["Fq14_n10"][0] - F[10]
    used = [f"F14_n{n}" for n in xr.NS] + [f"F14_n10_D{k}" for k in range(4)] + ["F10_n10", "F12_n10"]
    noise = max(P[k][1] for k in used)
    V = F[10]
    u = u_deg + u_dep + u_psi + abs(dq) + noise
    t11 = P["C11"][0] - F[10]
    names = [k for k in x1 if k in P]
    plain = {k: P[k][2] / x1[k][0] - 1 for k in names}
    ebr = {k: P[k][3] / eb1[k][0] - 1 for k in ("F14_n10", "C11")}
    cons = dict(consistent)
    cons["plain value = XBC-1's points"] = bool(len(names) >= 14 and all(abs(v) <= REPRO_MAX for v in plain.values()))
    cons["chi0-only E_B = EB-1's points"] = all(abs(v) <= REPRO_MAX for v in ebr.values())
    g = {"G1' noise <= 0.1 u": noise <= SHARE * u,
         "G2'' |t11| <= 1.5 max(|t9|, |t10|)": abs(t11) <= STEP_MAX * tmax,
         "G3 depth ratio < 0.9": bool(ok_d),
         "G4 |dq| <= 1e-8": abs(dq) <= G4_MAX,
         "G5 consistent": all(cons.values()),
         "G6 |C11 - V| <= u": abs(P["C11"][0] - V) <= u,
         "G6 |C16 - V| <= u": abs(P["C16"][0] - V) <= u,
         "G7 seed-11 noise <= 0.1 u": P["G7 seed-11 noise"][0] <= SHARE * u,
         "G8 |C11' - C11| <= 0.1 u": abs(P["C11'"][0] - P["C11"][0]) <= SHARE * u}
    ok = all(g.values())
    return {"value": V if ok else None, "u": u if ok else None, "rejected V, u": None if ok else [V, u], "guards": g,
            "parts of u": {"degree": u_deg, "depth": u_dep, "psi": u_psi, "quadrature": abs(dq), "noise": noise},
            "degree steps": {str(n): x for n, x in t.items()}, "t11 (check)": t11, "depth steps": d, "depth ratio": r_d,
            "psi steps": [s1, s2], "dq": dq, "C11 - V": P["C11"][0] - V, "C16 - V": P["C16"][0] - V,
            "C11' - C11": P["C11'"][0] - P["C11"][0], "C11 probe noise (reported)": P["C11"][1],
            "consistency": cons, "plain reproduction (relative)": plain, "E_B reproduction (relative)": ebr}


def main():
    if sys.argv[1] == "points":
        points()
        return
    import eb_rule2
    with open(os.path.join(OUT, "xbc_rule3_points.json")) as fh:
        z = json.load(fh)
    with open(os.path.join(OUT, "xbc_rule1_points_B.json")) as fh:
        x1 = json.load(fh)["points"]
    r = apply(z["points"], z["consistent"], x1, eb_rule2.load_eb1_points())
    res = {"rule": "XBC-3 (NOTES.md 8bh)", "X_B": r, "coefficient of chi0 at the base": z["points"]["F14_n10"][4]}
    print(json.dumps(res, indent=1, default=str))
    with open(os.path.join(OUT, "xbc_rule3.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)


if __name__ == "__main__":
    main()
