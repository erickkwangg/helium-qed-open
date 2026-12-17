"""R3c (blind checker), run 20: lkm.py's derivative path (NOTES.md 8w) against the central difference of 8q on a tiny case
with no helium number: the antisymmetrized 1s2s product (Z = 2, no electron repulsion) and a small ³P° basis.

DSolver.ff(k) gives f(k) and f'(k) = d f / d lam with one solve; the central difference of lk_he.Solver.f(k) on the +-lam stores
of lkm.lam_store_dict needs two. They must agree to O(lam^2), and f must equal lk_he's f at lam = 0.
"""
import os
import sys

import flint
import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import lk_he  # noqa: E402
import lkm  # noqa: E402
import mpol  # noqa: E402
import po  # noqa: E402
import po_mpol  # noqa: E402
import recoil4  # noqa: E402
from solver import hylleraas_set  # noqa: E402


def _tiny():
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
    # a small P basis with two exponent pairs in both orders, so p1.p2 has something to act on
    basis = (po.po_set(2, "2", "1") + po.po_set(2, "1", "2") + po.po_set(1, "6", "1", max_a=1, max_c=1)
             + po.po_set(1, "1", "6", max_c=1))
    HP, SP = po.build_matrices(basis, 2, sign=-1, lam=1, upper_only=True)
    b = po.b_vector(basis, prims, xq)
    norm, D, p2 = lk_he.exact_psi_terms(prims, xq)
    n = len(basis)
    d = {"label": "T", "N": n, "E": E.mid().str(60, radius=False),
         "basis": [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis],
         "H": [[str(HP[i, j]) for j in range(n)] for i in range(n)], "S": [[str(SP[i, j]) for j in range(n)] for i in range(n)],
         "b": [str(v) for v in b], "norm": str(norm), "D": str(D), "p2": str(p2)}
    return d, HP, SP, b, basis, fo


def _mats(dd):
    n = dd["N"]
    H = flint.fmpq_mat(n, n)
    for i in range(n):
        for j in range(n):
            H[i, j] = lk_he.fq(dd["H"][i][j])
    b = flint.fmpq_mat(n, 1)
    for i in range(n):
        b[i, 0] = lk_he.fq(dd["b"][i])
    return H, b


def test_derivative_path_equals_central_difference():
    d, HP, SP, b, basis, fo = _tiny()
    prims, x, xp, E, p_mean = fo
    PP = po_mpol.build_P(basis, sign=-1, upper_only=True)
    bp = po.b_vector(basis, prims, xp)
    lam = "1e-6"
    terms = {s: lk_he.exact_psi_terms(prims, lkm.shifted(x, xp, s + lam)) for s in ("", "-")}
    n_p = (terms[""][0] - terms["-"][0]) / (2 * lk_he.fq(lam))
    n = len(basis)
    pr = {"PP": [[str(PP[i, j]) for j in range(n)] for i in range(n)], "bp": [str(v) for v in bp], "n_p": str(n_p),
          "Ep": p_mean.mid().str(70, radius=False)}
    bm = flint.fmpq_mat(n, 1)
    for i in range(n):
        bm[i, 0] = b[i]
    ds = lkm.DSolver(d, HP, SP, bm, pr, prec=320)
    base = lk_he.Solver(d, HP, SP, bm, prec=320)
    sol = {}
    for s in ("1e-6", "-1e-6"):
        dd, _ = lkm.lam_store_dict(d, HP, b, basis, fo, s, PP)
        H, bb = _mats(dd)
        sol[s] = lk_he.Solver(dd, H, SP, bb, prec=320)
    mp.mp.dps = 50
    lamf = mp.mpf(lam)
    checked = 0
    for k in ("0.5", "3", "40", "900"):
        f, fp = ds.ff(flint.arb(k))
        f0 = base.f(flint.arb(k))
        assert abs(float((f - f0).mid())) < 1e-40
        cd = (mp.mpf(sol["1e-6"].f(flint.arb(k)).str(45, radius=False))
              - mp.mpf(sol["-1e-6"].f(flint.arb(k)).str(45, radius=False))) / (2 * lamf)
        fpm = mp.mpf(fp.str(45, radius=False))
        assert abs(fpm) > 1e-6                               # not an empty check
        assert abs(fpm - cd) < 1e-9 * max(1, abs(fpm))       # the central difference's lam^2 error is far below this
        checked += 1
    assert checked == 4


def test_derivative_path_wrong_variant_fails():
    """A control: dropping the intermediate-state term y^T M' y (H_P + lam P_P -> H_P) must change f' visibly."""
    d, HP, SP, b, basis, fo = _tiny()
    prims, x, xp, E, p_mean = fo
    PP = po_mpol.build_P(basis, sign=-1, upper_only=True)
    bp = po.b_vector(basis, prims, xp)
    n = len(basis)
    bm = flint.fmpq_mat(n, 1)
    for i in range(n):
        bm[i, 0] = b[i]
    pr = {"PP": [[str(PP[i, j]) for j in range(n)] for i in range(n)], "bp": [str(v) for v in bp], "n_p": "0",
          "Ep": p_mean.mid().str(70, radius=False)}
    zero = {**pr, "PP": [["0"] * n for _ in range(n)], "Ep": "0"}
    a = lkm.DSolver(d, HP, SP, bm, pr, prec=320).ff(flint.arb(3))[1]
    z = lkm.DSolver(d, HP, SP, bm, zero, prec=320).ff(flint.arb(3))[1]
    assert abs(float((a - z).mid())) > 1e-6
