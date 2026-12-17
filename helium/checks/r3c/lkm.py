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


if __name__ == "__main__":
    if sys.argv[1] == "dcheck":
        dcheck(int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else "1e-4")
    elif sys.argv[1] == "store":
        lam_store(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], tuple(sys.argv[5:]) or ("1e-4", "-1e-4"))
