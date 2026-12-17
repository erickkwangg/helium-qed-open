"""R3c (blind checker), run 19: groundwork for YP10's ln(k0)_M (arXiv:1001.0406v2, appendix eq. label `be4`) by a central
difference of my photon-energy integral (lk_he.py) under h(lam) = T + V + lam p1.p2 (NOTES.md 8n). No ln k0 is computed here.

To first order, the state of h(lam) is x + lam x'_P (x'_P = -(H - E S)^+ (P - <P> S) x, recoil4.responses) with the level
E + lam <P>; the intermediate-state Hamiltonian is H_P + lam P_P (po_mpol.build_P). `lam_store` writes a store of lk_he's
format with these changes (H, b, norm, D, p2 and E at lam; label LABEL_lamLAM), so lk_he.solve runs on it unchanged, and
lkM = [ln k0(+lam) - ln k0(-lam)] / (2 lam) (next run, under a rule written first; the plumbing is tested in
tests/test_r3c_lkm.py on a tiny case, no helium number).

`dcheck(OMEGA_PSI, LAM)`: a cross-check of two independent codes, no ln k0: the central difference of lk_he's exact D
(= 2 pi Z <delta(r1) + delta(r2)>, rationals) along x +- lam x'_P must equal 2 pi Z times m5rec's dD (the 1D rule and the
bilinear of rule MR5-1) at the same psi.

    python helium/checks/r3c/lkm.py dcheck OMEGA_PSI [LAM]     (-> out/lkm_dcheck_OMEGA_PSI.json)
    python helium/checks/r3c/lkm.py store OMEGA_PSI OMEGA LABEL LAM   (needs lk_he's store; -> cache/lk_LABEL_lamLAM_...)

Run 20 (NOTES.md 8w), the derivative path, one solve per k (needs lk_he's base store):
    python helium/checks/r3c/lkm.py dprep OMEGA_PSI OMEGA LABEL               (P_P, b', n', D(+-lam): cache/lkmd_..._prep.json)
    python helium/checks/r3c/lkm.py dpart OMEGA_PSI OMEGA LABEL I N [K0S]     (f and f' at every N-th k from the I-th)
    python helium/checks/r3c/lkm.py dcombine OMEGA_PSI OMEGA LABEL N [K0S]    (-> out/lkmd_LABEL_psi.._om.._p320_n48_K...json)
"""
import json
import math
import os
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

import lk_he  # noqa: E402
import mpol  # noqa: E402
import po  # noqa: E402
import po_mpol  # noqa: E402
import recoil4  # noqa: E402
from solver import Primitive  # noqa: E402

Z = 2
PREC = 512


def first_order(omega_psi):
    """prims, x (fmpq, the cached 40 digits), x'_P (fmpq, rounded from 512-bit arb), E and <P> (arb)."""
    prims_m, d = mpol.load_psi(omega_psi)
    H, S, _ = recoil4.build_HST(prims_m)
    P = mpol.build_P(prims_m, triplet=True)
    flint.ctx.prec = PREC
    xa = flint.arb_mat([[flint.arb(v)] for v in d["x"]])
    E, res = recoil4.responses(H, S, [P], xa)
    p_mean, xp = res[0][0], res[0][1]
    prims, x, _, _ = lk_he.load_psi(omega_psi)
    xpq = [lk_he.fq(xp[i, 0].mid().str(60, radius=False)) for i in range(len(prims))]
    return prims, x, xpq, E, p_mean


def shifted(x, xp, lam):
    lq = lk_he.fq(lam)
    return [a + lq * b for a, b in zip(x, xp)]


def dcheck(omega_psi, lam="1e-4"):
    t0 = time.time()
    prims, x, xp, E, p_mean = first_order(omega_psi)
    mp.mp.dps = 40
    vals = {}
    for sgn in (1, -1):
        norm, D, p2 = lk_he.exact_psi_terms(prims, shifted(x, xp, ("-" if sgn < 0 else "") + lam))
        vals[sgn] = (mp.mpf(int(D.p)) / int(D.q), mp.mpf(int(p2.p)) / int(p2.q))
    lamf = mp.mpf(lam)
    dD_lk = (vals[1][0] - vals[-1][0]) / (2 * lamf)
    dp2 = (vals[1][1] - vals[-1][1]) / (2 * lamf)
    with open(os.path.join(OUT, f"m5r_point_{omega_psi}_std.json")) as fh:
        dD_m5 = json.load(fh)["values"]["dD"]
    out = {"omega_psi": omega_psi, "lam": lam, "dD_lk_over_2piZ": mp.nstr(dD_lk / (2 * mp.pi * Z), 15),
           "dD_m5rec": dD_m5, "diff": float(dD_lk / (2 * mp.pi * Z) - dD_m5), "d<p^2>/dlam": mp.nstr(dp2, 15),
           "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, f"lkm_dcheck_{omega_psi}.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))
    return out


def lam_store_dict(d, H, b, basis, fo, lam, PP=None):
    """The store dict of lk_he's format for h(lam), from a base store (d, H, b; S is unchanged) and fo = first_order(...).
    PP: p1.p2 in the P basis (built if not given). Returns (new dict, PP)."""
    prims, x, xp, E, p_mean = fo
    lq = lk_he.fq(lam)
    if PP is None:
        PP = po_mpol.build_P(basis, sign=-1, upper_only=True)
    Hl = H + PP * lq
    xl = shifted(x, xp, lam)
    bl = po.b_vector(basis, prims, xl)
    norm, D, p2 = lk_he.exact_psi_terms(prims, xl)
    flint.ctx.prec = PREC
    El = E + flint.arb(lq) * p_mean
    mp.mp.dps = 60
    n = len(basis)
    out = dict(d)
    out.update({"label": f"{d['label']}_lam{lam}", "lam": lam, "E": mp.nstr(mp.mpf(El.mid().str(70, radius=False)), 55,
                                                                             strip_zeros=False),
                "H": [[str(Hl[i, j]) for j in range(n)] for i in range(n)], "b": [str(v) for v in bl],
                "norm": str(norm), "D": str(D), "p2": str(p2)})
    return out, PP


def lam_store(omega_psi, omega, label, lams=("1e-4", "-1e-4")):
    t0 = time.time()
    d, H, _, b = lk_he.load_store(omega_psi, omega, label)
    basis = [Primitive(a, bb, c, lk_he.fq(al), lk_he.fq(be)) for a, bb, c, al, be in d["basis"]]
    fo = first_order(omega_psi)
    PP = None
    for lam in lams:
        out, PP = lam_store_dict(d, H, b, basis, fo, lam, PP)
        out["seconds_lam"] = round(time.time() - t0, 1)
        with open(lk_he._store_path(omega_psi, omega, out["label"]), "w") as fh:
            json.dump(out, fh)
        print(f"store {out['label']} psi {omega_psi} omega {omega} N {d['N']} {out['seconds_lam']} s")


# ---- run 20 (NOTES.md 8w): the derivative path, one solve per k instead of two ----
# f(k; lam) = p2N - k J(k), J = b^T M^-1 b / n, M = H - (E - k) S, along h(lam): H + lam P_P, b + lam b', E + lam <P>, n(lam).
# With y = M^-1 b:  J' = [2 b'^T y - y^T M' y] / n - J n'/n,  M' = P_P - <P> S;  p2N' = 2 b'^T S^-1 b / n - p2N n'/n;
# f' = p2N' - k J'. lkM = [ln k0(+lam) - ln k0(-lam)] / (2 lam) with f(+-lam) = f +- lam f' and the exact D(+-lam) fed to
# lk_he._loops, the same pipeline as the central difference of 8q (which needs two solves per k); the two agree to O(lam^2).


def _dpaths(omega_psi, omega, label, prec, nodes, K0s):
    tagK = "_K" + "-".join(str(k) for k in K0s)
    base = f"lkmd_{label}_psi{omega_psi}_om{omega}_p{prec}_n{nodes}{tagK}"
    # the prep does not depend on K0 (nor on the nodes)
    return base, os.path.join(HERE, "cache", f"lkmd_{label}_psi{omega_psi}_om{omega}_p{prec}_prep.json")


def dprep(omega_psi, omega, label, lam="1e-4", prec=320, nodes=48, K0s=(10000,)):
    """The exact first-order data of a base store (P_P, b', n', D(+-lam), p2(+-lam)), cached for dpart and dcombine."""
    t0 = time.time()
    d, H, S, b = lk_he.load_store(omega_psi, omega, label)
    basis = [Primitive(a, bb, c, lk_he.fq(al), lk_he.fq(be)) for a, bb, c, al, be in d["basis"]]
    prims, x, xp, E, p_mean = first_order(omega_psi)
    PP = po_mpol.build_P(basis, sign=-1, upper_only=True)
    bp = po.b_vector(basis, prims, xp)
    terms = {}
    for s in ("", "-"):
        terms[s or "+"] = lk_he.exact_psi_terms(prims, shifted(x, xp, s + lam))
    lq = lk_he.fq(lam)
    n_p = (terms["+"][0] - terms["-"][0]) / (2 * lq)          # exact: the norm is quadratic in x
    n = len(basis)
    out = {"omega_psi": omega_psi, "omega": omega, "label": label, "lam": lam, "N": n,
           "PP": [[str(PP[i, j]) for j in range(n)] for i in range(n)], "bp": [str(v) for v in bp],
           "n_p": str(n_p), "Ep": p_mean.mid().str(70, radius=False),
           "D+": str(terms["+"][1]), "D-": str(terms["-"][1]), "p2+": str(terms["+"][2]), "p2-": str(terms["-"][2]),
           "seconds": round(time.time() - t0, 1)}
    _, path = _dpaths(omega_psi, omega, label, prec, nodes, K0s)
    with open(path, "w") as fh:
        json.dump(out, fh)
    print(f"dprep {label} psi {omega_psi} omega {omega} N {n} {out['seconds']} s")


class DSolver:
    """f(k) and f'(k) (d/dlam at lam = 0) in arb at prec bits, one solve per k."""

    def __init__(self, d, H, S, b, pr, prec=320):
        flint.ctx.prec = prec
        n = len(pr["bp"])
        PP = flint.fmpq_mat(n, n)
        for i in range(n):
            for j in range(n):
                PP[i, j] = lk_he.fq(pr["PP"][i][j])
        bp = flint.fmpq_mat(n, 1)
        for i in range(n):
            bp[i, 0] = lk_he.fq(pr["bp"][i])
        self.E = flint.arb(lk_he.fq(d["E"]))
        self.nrm = flint.arb(lk_he.fq(d["norm"]))
        self.n_p = flint.arb(lk_he.fq(pr["n_p"]))
        Ep = flint.arb(pr["Ep"])
        self.Ha, self.Sa, self.ba, self.bpa = flint.arb_mat(H), flint.arb_mat(S), flint.arb_mat(b), flint.arb_mat(bp)
        self.Mp = flint.arb_mat(PP) - Ep * self.Sa
        sb = self.Sa.solve(self.ba)
        self.p2N = (self.ba.transpose() * sb)[0, 0] / self.nrm
        self.p2Np = 2 * (self.bpa.transpose() * sb)[0, 0] / self.nrm - self.p2N * self.n_p / self.nrm

    def ff(self, k):
        k = flint.arb(k)
        y = (self.Ha - (self.E - k) * self.Sa).solve(self.ba)
        J = (self.ba.transpose() * y)[0, 0] / self.nrm
        Jp = (2 * (self.bpa.transpose() * y)[0, 0] - (y.transpose() * (self.Mp * y))[0, 0]) / self.nrm \
            - J * self.n_p / self.nrm
        return self.p2N - k * J, self.p2Np - k * Jp


def _keys(K0s, nodes, window=100, npts=9):
    import lk_hyd
    keys = []

    def rec(r, k):
        key = mp.nstr(k, 25)
        if key not in keys:
            keys.append(key)
        return mp.mpf(0)
    mp.mp.dps = 30
    lk_he._loops(mp.mpf(33), K0s, nodes, window, npts, True, rec, lk_hyd)
    return keys


def dpart(omega_psi, omega, label, i, nparts, prec=320, nodes=48, K0s=(10000,)):
    t0 = time.time()
    base, ppath = _dpaths(omega_psi, omega, label, prec, nodes, K0s)
    with open(ppath) as fh:
        pr = json.load(fh)
    d, H, S, b = lk_he.load_store(omega_psi, omega, label)
    keys = _keys(K0s, nodes)
    sol = DSolver(d, H, S, b, pr, prec)
    vals = {}
    for key in keys[i::nparts]:
        f, fp = sol.ff(flint.arb(key))
        vals[key] = [f.str(30, radius=False), float(f.rad()), fp.str(30, radius=False), float(fp.rad())]
    with open(os.path.join(HERE, "cache", f"{base}_{i}of{nparts}.json"), "w") as fh:
        json.dump({"keys": len(keys), "p2N": sol.p2N.str(25, radius=False), "p2Np": sol.p2Np.str(25, radius=False),
                   "f": vals, "seconds": round(time.time() - t0, 1)}, fh)
    print(f"dpart {i} of {nparts}: {len(vals)} of {len(keys)} values, {round(time.time() - t0, 1)} s")


def dcombine(omega_psi, omega, label, nparts, prec=320, nodes=48, K0s=(10000,), outdir=None):
    import lk_hyd
    base, ppath = _dpaths(omega_psi, omega, label, prec, nodes, K0s)
    with open(ppath) as fh:
        pr = json.load(fh)
    d = json.load(open(lk_he._store_path(omega_psi, omega, label)))
    parts = [json.load(open(os.path.join(HERE, "cache", f"{base}_{i}of{nparts}.json"))) for i in range(nparts)]
    given = {}
    for pt in parts:
        given.update(pt["f"])
    assert len(given) == parts[0]["keys"]
    mp.mp.dps = 30
    lam = mp.mpf(pr["lam"])
    tomp = lambda q: mp.mpf(int(lk_he.fq(q).p)) / int(lk_he.fq(q).q)  # noqa: E731
    D0, Dp, Dm = tomp(d["D"]), tomp(pr["D+"]), tomp(pr["D-"])
    res = {}
    for tag, D, sgn in (("0", D0, 0), ("+", Dp, 1), ("-", Dm, -1)):
        fval = lambda r, k, sgn=sgn: mp.mpf(given[mp.nstr(k, 25)][0]) + sgn * lam * mp.mpf(given[mp.nstr(k, 25)][2])  # noqa
        res[tag] = lk_he._loops(D, K0s, nodes, 100, 9, True, fval, lk_hyd)
    out = {"omega_psi": omega_psi, "omega": omega, "label": label, "N": pr["N"], "prec": prec, "nodes": nodes,
           "lam": pr["lam"], "path": "derivative (one solve per k), NOTES.md 8w", "D": mp.nstr(D0, 20),
           "dD/dlam": mp.nstr((Dp - Dm) / (2 * lam), 15), "n_p": mp.nstr(tomp(pr["n_p"]), 15),
           "p2_exact": mp.nstr(tomp(d["p2"]), 20), "p2N": parts[0]["p2N"], "p2N'": parts[0]["p2Np"],
           "d<p2>/dlam": mp.nstr((tomp(pr["p2+"]) - tomp(pr["p2-"])) / (2 * lam), 15)}
    rad_f = max(v[1] for v in given.values())
    rad_fp = max(v[3] for v in given.values())
    for K0 in K0s:
        key = f"K{K0}"
        out[key] = {"lnk0": {m: res["0"][key][m]["lnk0"] for m in res["0"][key] if m.startswith("M")},
                    "lkM": {m: mp.nstr((mp.mpf(res["+"][key][m]["lnk0"]) - mp.mpf(res["-"][key][m]["lnk0"])) / (2 * lam), 12)
                            for m in res["0"][key] if m.startswith("M")},
                    "M1_coef_pm": [res["+"][key]["M1"]["coef"][0], res["-"][key]["M1"]["coef"][0]]}
        out["noise_bound"] = {key: float(mp.mpf(K0) ** 2 * 1000 * rad_fp / D0)}
    out["max_rad_f"], out["max_rad_fp"] = rad_f, rad_fp
    out["seconds"] = [pt["seconds"] for pt in parts]
    tagK = "_K" + "-".join(str(k) for k in K0s)
    path = os.path.join(outdir or OUT, f"lkmd_{label}_psi{omega_psi}_om{omega}_p{prec}_n{nodes}{tagK}.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    if sys.argv[1] in ("dprep", "dpart", "dcombine"):
        a = sys.argv
        if a[1] == "dprep":
            dprep(int(a[2]), int(a[3]), a[4])
        elif a[1] == "dpart":     # dpart OMEGA_PSI OMEGA LABEL I N [K0S]
            dpart(int(a[2]), int(a[3]), a[4], int(a[5]), int(a[6]),
                  K0s=tuple(int(v) for v in a[7].split(",")) if len(a) > 7 else (10000,))
        else:                     # dcombine OMEGA_PSI OMEGA LABEL N [K0S]
            dcombine(int(a[2]), int(a[3]), a[4], int(a[5]),
                     K0s=tuple(int(v) for v in a[6].split(",")) if len(a) > 6 else (10000,))
        sys.exit(0)
    if sys.argv[1] == "dcheck":
        dcheck(int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else "1e-4")
    elif sys.argv[1] == "store":
        lam_store(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], tuple(sys.argv[5:]) or ("1e-4", "-1e-4"))
