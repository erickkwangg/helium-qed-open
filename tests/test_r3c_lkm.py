"""R3c (blind checker), run 19: the two independent dD paths agree on a state with no helium number
(helium/checks/r3c/lkm.py's dcheck idea; m5rec.py's bilinear against lk_he.py's exact D).

The antisymmetrized 1s2s product (Z = 2, no electron repulsion, Omega = 2 on the pair (2, 1)) is the exact lowest ³S level of
its basis. Its first-order response x'_P to p1.p2 (recoil4.responses) gives dD two ways: the central difference of lk_he's
exact rational D = 2 pi Z <delta(r1) + delta(r2)> along x +- lam x'_P, and m5rec's 1D-rule bilinear. They must agree.
"""
import os
import sys

import flint
import mpmath as mp
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import lk_he  # noqa: E402
import lkm  # noqa: E402
import m5rec  # noqa: E402
import mpol  # noqa: E402
import ops  # noqa: E402
import recoil4  # noqa: E402
from solver import hylleraas_set  # noqa: E402


def test_two_dD_paths_agree_on_product_state():
    prims = hylleraas_set(2, "2", "1", True)
    x = [1 if (f.a, f.b, f.c) == (0, 0, 0) else (-1 if (f.a, f.b, f.c) == (0, 1, 0) else 0) for f in prims]
    H, S, _ = recoil4.build_HST(prims, 2, triplet=True, repulsion=False)
    P = mpol.build_P(prims, triplet=True)
    flint.ctx.prec = 256
    xa = flint.arb_mat([[v] for v in x])
    _, res = recoil4.responses(H, S, [P], xa, prec=256)
    xp = [lk_he.fq(res[0][1][i, 0].mid().str(60, radius=False)) for i in range(len(prims))]
    xq = [lk_he.fq(v) for v in x]
    mp.mp.dps = 40
    Ds = {}
    for lam in ("1e-4", "-1e-4"):
        _, D, _ = lk_he.exact_psi_terms(prims, lkm.shifted(xq, xp, lam))
        Ds[lam] = mp.mpf(int(D.p)) / int(D.q)
    dD_exact = (Ds["1e-4"] - Ds["-1e-4"]) / (2 * mp.mpf("1e-4")) / (4 * mp.pi)
    plist = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in prims]
    st = recoil4.make_state(plist, [float(v) for v in x], 2)
    sP = recoil4.make_state(plist, [float(res[0][1][i, 0].mid()) for i in range(len(prims))], 2)
    acc = m5rec.quad_pass(st, sP, ops.rule(nR=10, nq=10, nr=20), lams=(4.0,))
    v = m5rec.assemble(acc, recoil4.delta_bilinear(st, st), recoil4.delta_bilinear(st, sP), acc["norm"], lams=(4.0,))
    assert abs(dD_exact) > 1e-3                      # the check is not empty
    assert float(dD_exact) == pytest.approx(v["dD"], abs=1e-9)


def test_lam_store_plumbing():
    """lkm.lam_store_dict on a tiny case (the product state and a 1-degree P basis; no helium number): lam = 0 gives the base
    store back; lam != 0 changes H by exactly lam P_P, gives D and p2 of the shifted vector, and E + lam <P>."""
    import po
    import po_mpol
    prims = hylleraas_set(2, "2", "1", True)
    x = [1 if (f.a, f.b, f.c) == (0, 0, 0) else (-1 if (f.a, f.b, f.c) == (0, 1, 0) else 0) for f in prims]
    H, S, _ = recoil4.build_HST(prims, 2, triplet=True, repulsion=False)
    P = mpol.build_P(prims, triplet=True)
    flint.ctx.prec = 512
    xa = flint.arb_mat([[v] for v in x])
    E, res = recoil4.responses(H, S, [P], xa, prec=512)
    xq = [lk_he.fq(v) for v in x]
    xp = [lk_he.fq(res[0][1][i, 0].mid().str(60, radius=False)) for i in range(len(prims))]
    fo = (prims, xq, xp, E, res[0][0])
    basis = po.po_set(1, "5/2", "4/5")
    HP, SP = po.build_matrices(basis, 2, sign=-1, lam=1, upper_only=True)
    b = po.b_vector(basis, prims, xq)
    norm, D, p2 = lk_he.exact_psi_terms(prims, xq)
    n = len(basis)
    d = {"label": "T", "N": n, "E": "-2.5", "basis": [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis],
         "H": [[str(HP[i, j]) for j in range(n)] for i in range(n)], "S": [[str(SP[i, j]) for j in range(n)] for i in range(n)],
         "b": [str(v) for v in b], "norm": str(norm), "D": str(D), "p2": str(p2)}
    out0, PP = lkm.lam_store_dict(d, HP, b, basis, fo, "0")
    assert out0["H"] == d["H"] and out0["b"] == d["b"] and out0["D"] == d["D"] and out0["p2"] == d["p2"]
    assert abs(mp.mpf(out0["E"]) + mp.mpf("2.5")) < mp.mpf("1e-50")
    out1, _ = lkm.lam_store_dict(d, HP, b, basis, fo, "1e-4", PP)
    lq = lk_he.fq("1e-4")
    assert all(lk_he.fq(out1["H"][i][j]) - HP[i, j] == lq * PP[i, j] for i in range(n) for j in range(n))
    assert any(PP[i, j] != 0 for i in range(n) for j in range(n))
    _, D1, p21 = lk_he.exact_psi_terms(prims, lkm.shifted(xq, xp, "1e-4"))
    assert out1["D"] == str(D1) and out1["p2"] == str(p21) and out1["D"] != d["D"]
    pm = mp.mpf(res[0][0].mid().str(60, radius=False))
    assert abs(mp.mpf(out1["E"]) - (mp.mpf("-2.5") + mp.mpf("1e-4") * pm)) < mp.mpf("1e-45")
    assert out1["label"] == "T_lam1e-4" and out1["S"] == d["S"]
