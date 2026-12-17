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
