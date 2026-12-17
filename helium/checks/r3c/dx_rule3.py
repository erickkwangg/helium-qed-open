"""R3c (blind checker), run 26: rule DX-3 for D_B (NOTES.md 8be), the p1.p2 part of PYP16's E_ii (arXiv:1610.04060v1, eq. label
`Eii`), on the plain P-even ladder plus chi0 = chi_s'[psi] and chi1 = chi_s'[phi1] (db_sing.py), each with a free coefficient.
Written and pushed before any of its points was formed; `apply` applies it as written and reads no published or lead value.

F(m; n; Dk) = D = w [2 b1e^T ce + ce^T Ke ce] on the bordered system Ae ce = be (w = 2/3), with, on run_ebc.ladder_basis(n, +1, Dk):
A = (E S - H) pi^2 and Kd = (K - k S) pi^2 exact (pe.py, 320-bit arb), b from rule EB-2's stores, b1 from the dx_B stores; and
the border of chi0, chi1 from db_store.py: -a_j and -alpha in A, m_j and mu in Kd, beta[0, j] in b, beta[1, j] in b1. Solved by
the Schur complement on the ladder block (one factorization per subset, every probe set as extra right-hand sides):
u = A^-1 b, v_j = A^-1 a_j, d = -(alpha + a^T v)^-1 (beta0 + a^T u), c = u + v d.
Also returned: the second-order value with both functions (w [b^T c + beta0^T d]) and with chi0 alone (rule EB-1's bordered
form), for guard G9.

Run from the repository root, after the stores of NOTES.md 8be exist:
    python helium/checks/r3c/dx_rule3.py points main    # -> out/dx_rule3_points_main.json (psi = S(14))
    python helium/checks/r3c/dx_rule3.py points psi     # -> out/dx_rule3_points_psi.json (S(10), S(12), S(16))
    python helium/checks/r3c/dx_rule3.py apply          # -> out/dx_rule3.json
Every number is an estimate, in units of m alpha^6 per unit m/M, for the atom's level.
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

import db_store  # noqa: E402
import dx_rule1  # noqa: E402
import xbc_rule1 as xr  # noqa: E402
import xbc_rule2 as x2  # noqa: E402

W = 2.0 / 3.0
SIGN = +1
EL_MAX = 1e-12       # G9: chi0's elements in the new stores against rule EB-2's (relative, max norm)
GREEN_MAX = 1e-6     # G9: Green's identity for the plain-chi couplings of p1.p2 in every store (relative, max norm)
REPRO_MAX = 1e-12    # G9: the chi0-only E_B of this code against rule EB-1's stored points (relative)
QS = {"ladder4": "ladder4q30", "ladder5": "ladder4q40"}


def load(m, quad="ladder4", extra=False):
    """The inputs of one store triple: (prims, dict of arrays, consistency dict). b and the EB-2 chi0 elements from the EB
    store, b1 from the dx_B store, the chi elements from the db store."""
    zx, zd = np.load(xr.x_path("B", m, quad, extra)), np.load(dx_rule1.d_path("B", m, quad, extra))
    zb = np.load(db_store.path(m, 11 if extra else 10, QS[quad], 10 if extra else None))
    px, pd, pb = (json.loads(str(z["prims"])) for z in (zx, zd, zb))
    el = {key: np.array(zb[key]) for key in ("a", "m", "mg", "alpha", "mu", "beta")}
    el["b"], el["b1"] = np.array(zx["b"]), np.array(zd["b1"])
    a_db, al_db, be_db = el["a"][0].copy(), float(el["alpha"][0, 0]), float(el["beta"][0, 0])
    # chi0's own elements are rule EB-2's stored ones (so the chi0-only E_B is EB-1's to the last digit); the new store's
    # recomputation of them is a check
    el["a"][0], el["alpha"][0, 0], el["beta"][0, 0] = np.array(zx["a_k"]), float(zx["alpha"]), float(zx["beta"])
    rel = lambda x, y: float(np.max(np.abs(np.asarray(x) - np.asarray(y))) / np.max(np.abs(np.asarray(y))))  # noqa: E731
    green = max(rel(el["mg"][j], el["m"][j]) for j in range(2))
    info = {"chi0 a rel": rel(a_db, el["a"][0]), "alpha rel": abs(al_db / el["alpha"][0, 0] - 1),
            "beta rel": abs(be_db / el["beta"][0, 0] - 1), "green rel": green}
    c = {"prims equal": px == pd == pb,
         "energy strings equal": str(zx["energy"]) == str(zd["energy"]) == str(zb["energy"]),
         "k strings equal": str(zd["p_mean"]) == str(zb["p_mean"]),
         "chi0 a against EB-2": info["chi0 a rel"] <= EL_MAX,
         "chi0 alpha against EB-2": info["alpha rel"] <= EL_MAX,
         "chi0 beta against EB-2": info["beta rel"] <= EL_MAX,
         "Green's identity": green <= GREEN_MAX}
    c = {k: bool(v) for k, v in c.items()}      # run 26: numpy booleans are not JSON-serializable
    info = {k: float(v) for k, v in info.items()}
    return px, el, c, info, str(zx["energy"]), str(zd["p_mean"])


def join(A, B):
    """The n = 10 inputs joined with the n = 11 extra ones (ladder arrays concatenated; the 2 x 2 blocks from the n = 10 store,
    which must equal the extra store's: checked in `consistent`)."""
    out = {key: np.concatenate([A[key], B[key]], axis=-1) for key in ("a", "m", "mg", "b", "b1")}
    for key in ("alpha", "mu", "beta"):
        out[key] = A[key]
    same = all(np.allclose(A[key], B[key], rtol=1e-13, atol=0) for key in ("alpha", "mu", "beta"))
    return out, same


def probe_sets(el, seed, count=2):
    """[el, then `count` probes: relative 1e-13 on every input element (alpha and mu kept symmetric)]."""
    rng = np.random.default_rng(seed)
    out = [el]
    for _ in range(count):
        p = {}
        for key in ("a", "m", "b", "b1", "beta"):
            p[key] = el[key] * (1 + 1e-13 * rng.standard_normal(el[key].shape))
        for key in ("alpha", "mu"):
            R = rng.standard_normal((2, 2))
            p[key] = el[key] * (1 + 1e-13 * (R + R.T) / 2)
        out.append(p)
    return out


class ExtDeriv(dx_rule1.Deriv):
    """dx_rule1.Deriv's exact S, H, K on the ladder, with the two border functions of DX-3."""

    def __init__(self, prims, prec=320):
        super().__init__(prims, SIGN, W, prec)

    def solve(self, E_str, k_str, idx, sets):
        """For each input set (a dict as `load` gives, over the full prims): (D, E_B with chi0 and chi1, E_B with chi0 alone,
        d0, d1)."""
        import flint
        flint.ctx.prec = self.prec
        pi2 = flint.arb.pi() ** 2
        E, kk = flint.arb(E_str), flint.arb(k_str)
        n = len(idx)
        M = flint.arb_mat(n, n)
        Kd = flint.arb_mat(n, n)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                M[p, q] = (self.S[i, j] * E - self.H[i, j]) * pi2
                Kd[p, q] = (self.K[i, j] - kk * self.S[i, j]) * pi2
        A = lambda x: flint.arb(repr(float(x)))  # noqa: E731
        rhs = flint.arb_mat(n, 3 * len(sets))
        for t, el in enumerate(sets):
            for p, i in enumerate(idx):
                rhs[p, 3 * t] = A(el["b"][i])
                rhs[p, 3 * t + 1] = A(el["a"][0][i])
                rhs[p, 3 * t + 2] = A(el["a"][1][i])
        X = M.solve(rhs, nonstop=True)
        out = []
        for t, el in enumerate(sets):
            col = lambda vec: flint.arb_mat([[A(vec[i])] for i in idx])  # noqa: E731
            u = flint.arb_mat([[X[p, 3 * t]] for p in range(n)])
            v = [flint.arb_mat([[X[p, 3 * t + 1 + j]] for p in range(n)]) for j in range(2)]
            a = [col(el["a"][j]) for j in range(2)]
            m = [col(el["m"][j]) for j in range(2)]
            b, b1 = col(el["b"]), col(el["b1"])
            dot = lambda x, y: (x.transpose() * y)[0, 0]  # noqa: E731
            Sm = flint.arb_mat(2, 2)
            r2 = flint.arb_mat(2, 1)
            for i in range(2):
                r2[i, 0] = A(el["beta"][0, i]) + dot(a[i], u)
                for j in range(2):
                    Sm[i, j] = A(el["alpha"][i, j]) + dot(a[i], v[j])
            d = -(Sm.solve(r2, nonstop=True))
            c = u + v[0] * d[0, 0] + v[1] * d[1, 0]
            Kc = Kd * c
            tot = 2 * (dot(b1, c) + A(el["beta"][1, 0]) * d[0, 0] + A(el["beta"][1, 1]) * d[1, 0]) + dot(c, Kc)
            for j in range(2):
                tot += 2 * dot(c, m[j]) * d[j, 0]
                for i in range(2):
                    tot += d[i, 0] * A(el["mu"][i, j]) * d[j, 0]
            e_both = dot(b, c) + A(el["beta"][0, 0]) * d[0, 0] + A(el["beta"][0, 1]) * d[1, 0]
            au = A(el["beta"][0, 0]) + dot(a[0], u)
            e_chi0 = dot(b, u) - au * au / (A(el["alpha"][0, 0]) + dot(a[0], v[0]))
            out.append((self.w * float(tot.mid()), self.w * float(e_both.mid()), self.w * float(e_chi0.mid()),
                        float(d[0, 0].mid()), float(d[1, 0].mid())))
        return out


def _vn(res):
    """[value, noise (the larger shift under the two probes), E_B both, E_B chi0 alone, d0, d1]."""
    return [res[0][0], max(abs(r[0] - res[0][0]) for r in res[1:3]), res[0][1], res[0][2], res[0][3], res[0][4]]


def _eb_prims(m, extra=False):
    return json.loads(str(np.load(xr.x_path("B", m, extra=extra))["prims"]))


def _wait_for(paths):
    """Wait until every db store exists (the exact matrices are built first, while the stores run; run 26)."""
    while not all(os.path.exists(p) for p in paths):
        time.sleep(15)
    time.sleep(2)


def points_main():
    import run_ebc
    t0 = time.time()
    der = ExtDeriv(_eb_prims(14) + _eb_prims(14, extra=True))
    print(json.dumps({"matrices built": round(time.time() - t0, 1)}), flush=True)
    _wait_for([db_store.path(14, n, q, x) for n, x in ((10, None), (11, 10)) for q in ("ladder4q30", "ladder4q40")])
    p10, e10, c10, i10, en, ks = load(14)
    pex, eex, cex, iex, enx, ksx = load(14, extra=True)
    q10, qe10, qc10, qi10, qen, qks = load(14, "ladder5")
    qpx, qex, qcx, qix, qenx, qksx = load(14, "ladder5", extra=True)
    allp = p10 + pex
    el, same = join(e10, eex)
    qel, qsame = join(qe10, qex)
    consistent = {f"S14 n10 {k}": v for k, v in c10.items()}
    consistent.update({f"S14 n11 extra {k}": v for k, v in cex.items()})
    consistent.update({f"S14 ladder5 n10 {k}": v for k, v in qc10.items()})
    consistent.update({f"S14 ladder5 n11 extra {k}": v for k, v in qcx.items()})
    consistent.update({"2x2 blocks of the n10 and extra stores equal": bool(same and qsame),
                       "energy and k of all S(14) stores equal": len({en, enx, qen, qenx}) == 1 and len({ks, ksx, qks, qksx}) == 1,
                       "ladder5 prims equal": q10 == p10 and qpx == pex,
                       "n11 = ladder_basis(11)": sorted(map(tuple, allp)) == sorted(xr.keyed(run_ebc.ladder_basis(11, SIGN, xr.DEEP))),
                       "n10 = ladder_basis(10), in order": [tuple(p) for p in p10] == xr.keyed(run_ebc.ladder_basis(10, SIGN, xr.DEEP))})
    info = {"S14 n10": i10, "S14 n11 extra": iex, "S14 ladder5 n10": qi10, "S14 ladder5 n11 extra": qix}
    consistent["matrix prims = the stores' prims"] = _eb_prims(14) + _eb_prims(14, extra=True) == allp
    where = {tuple(p): i for i, p in enumerate(allp)}

    def idx(n, deep):
        return sorted(where[k] for k in xr.keyed(run_ebc.ladder_basis(n, SIGN, deep)))
    rows = {}
    for n in xr.NS:
        sets = probe_sets(el, 3)
        if n == 10:
            sets += [qel] + probe_sets(el, 11)[1:]
        res = der.solve(en, ks, idx(n, xr.DEEP), sets)
        rows[f"F14_n{n}"] = _vn(res)
        if n == 10:
            rows["Fq14_n10"] = [res[3][0], 0.0, res[3][1], res[3][2], res[3][3], res[3][4]]
            rows["G7 seed-11 noise"] = [max(abs(r[0] - res[0][0]) for r in res[4:6]), 0.0]
        print(json.dumps({"point": f"F14_n{n}", "seconds": round(time.time() - t0, 1)}), flush=True)  # values read after the run
    for k in range(4):
        rows[f"F14_n10_D{k}"] = _vn(der.solve(en, ks, idx(10, xr.DEEP[:k]), probe_sets(el, 3)))
        print(json.dumps({"point": f"F14_n10_D{k}"}), flush=True)
    res = der.solve(en, ks, idx(11, xr.DEEP), probe_sets(el, 3) + [qel])
    rows["C11"] = _vn(res)
    rows["C11' (second rule pair)"] = [res[3][0], 0.0, res[3][1], res[3][2], res[3][3], res[3][4]]
    print(json.dumps({"point": "C11"}), flush=True)
    out = {"rule": "DX-3 (NOTES.md 8be)", "points": rows, "consistent": consistent, "store checks": info,
           "k = <p1.p2> (S(14))": ks, "N": {"n10": len(p10), "n11 extra": len(pex)}, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "dx_rule3_points_main.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


def points_psi():
    t0 = time.time()
    p14 = _eb_prims(14)
    der = ExtDeriv(p14)
    print(json.dumps({"matrices built": round(time.time() - t0, 1)}), flush=True)
    rows, consistent, info = {}, {}, {}
    for m in (10, 12, 16):
        _wait_for([db_store.path(m, 10, "ladder4q30")])
        pm, elm, cm, im, enm, ksm = load(m)
        consistent.update({f"S{m} n10 {k}": v for k, v in cm.items()})
        consistent[f"S{m} prims = S(14)'s"] = pm == p14
        info[f"S{m}"] = im
        name = "C16" if m == 16 else f"F{m}_n10"
        rows[name] = _vn(der.solve(enm, ksm, list(range(len(p14))), probe_sets(elm, 3)))
        print(json.dumps({"point": name, "seconds": round(time.time() - t0, 1)}), flush=True)
    out = {"rule": "DX-3 (NOTES.md 8be)", "points": rows, "consistent": consistent, "store checks": info,
           "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "dx_rule3_points_psi.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


def apply(P, consistent, eb1):
    """Rule DX-3 (8be): DX-2's guards and formulas (xbc_rule2.apply_term2 on xbc_rule1.apply_term) on this rule's points, and
    G9 (consistency with E_B's rules: the store checks, and the chi0-only E_B against EB-1's stored points)."""
    PP = {k: (v[0], v[1]) for k, v in P.items() if k.startswith(("F", "C"))}
    chk = {"G7": {"base": P["F14_n10"][0], "noise seed 11": P["G7 seed-11 noise"][0]},
           "G8": {"C11 (ladder4)": P["C11"][0], "C11' (ladder5)": P["C11' (second rule pair)"][0],
                  "C11' - C11": P["C11' (second rule pair)"][0] - P["C11"][0]},
           "consistent": {}}
    r = x2.apply_term2(PP, consistent, chk, P["C11"][0])
    repro = {"F14_n10": P["F14_n10"][3] / eb1["F14_n10"][0] - 1, "C11": P["C11"][3] / eb1["C11"][0] - 1}
    g9 = all(abs(v) <= REPRO_MAX for v in repro.values())
    g = dict(r["guards"])
    g["G9 E_B reproduced (chi0 alone)"] = g9
    ok = all(g.values())
    V, u = (r["value"], r["u"]) if r["value"] is not None else tuple(r["rejected V, u"])
    r.update({"value": V if ok else None, "u": u if ok else None, "rejected V, u": None if ok else [V, u], "guards": g,
              "G9 reproduction (relative)": repro})
    return r


def main():
    if sys.argv[1] == "points":
        {"main": points_main, "psi": points_psi}[sys.argv[2]]()
        return
    import eb_rule2
    P, consistent = {}, {}
    for part in ("main", "psi"):
        with open(os.path.join(OUT, f"dx_rule3_points_{part}.json")) as fh:
            z = json.load(fh)
        P.update(z["points"])
        consistent.update(z["consistent"])
    r = apply(P, consistent, eb_rule2.load_eb1_points())
    r["degree steps"] = {str(k): x for k, x in r["degree steps"].items()}
    res = {"rule": "DX-3 (NOTES.md 8be)", "D_B": r,
           "border coefficients at the base (d0, d1)": P["F14_n10"][4:6],
           "E_B with chi0 and chi1 at the base": P["F14_n10"][2]}
    print(json.dumps(res, indent=1, default=str))
    with open(os.path.join(OUT, "dx_rule3.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)


if __name__ == "__main__":
    main()
