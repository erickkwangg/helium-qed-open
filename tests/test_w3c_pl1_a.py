"""W3c run 24: the delta psi_A part of P_pwf for 2³S (he_pl1_a.py; NOTES.md section 35). On a small psi with a steep
pair in the ³S response basis and in the ³Pᵒ basis: the vector d = <F|grad delta psi_A> by parts against a ³S-side
sum (exact in the integrals for the solved coefficients), the bordered solve against the Galerkin identity built on
[H, R^2] psi = -6 psi - 2 R.grad psi (exact likewise), psi's own residual on its basis, and the rows' sign and size
against the k = 0 value they must approach (about 17 s). The Q part of P_pwf by parts: with Q -> 1 against R3c's exact
b (a few seconds), and against he_pl1_q.py's direct route on three functions (about 30 s, marked slow); A1's Q part
on psi by parts against the value of he_pl1_q.py's route stored in run 22 (a few seconds)."""
import os
import sys

import flint
import mpmath as mp
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_pl1_a as A  # noqa: E402

ea = A.ea
po = A.po


def _case():
    mp.mp.dps = ea.DPS
    ps = ea.PsiSide(2)
    prims = list(ea.hylleraas_set(4, "5/2", "4/5", triplet=True))
    prims += [f for f in ea.hylleraas_set(2, "640", "4/5", triplet=True) if f.a <= 1 and f.c <= 1]
    bA = ea.b_vector(prims, ps)
    ps.e1 = mp.fsum(A.hp._mpf(x) * v for x, v in zip(ps.x, ea.b_vector(ps.basis, ps))) / ps.norm
    rs = A.response_side(ps, prims, bA)
    fb = po.po_set(2, "5/2", "4/5") + po.po_set(2, "4/5", "5/2") + po.po_set(2, "160", "4/5", max_a=1, max_c=1)
    pw = A.pwave_side(ps, fb, prims, rs["c"], ks=["0", "100"])
    return ps, rs, pw


def test_by_parts_galerkin_and_rows():
    ps, rs, pw = _case()
    # he_pl2.integral is cached per process; an earlier test file may have filled it at 40 digits, so the identities,
    # which hold to 1e-46 here when run alone, are asked for 1e-34 only (a wrong term misses by 1e-3 or more: below)
    tol = mp.mpf("1e-34")
    assert abs(rs["s_dot_c"]) < tol                                      # delta psi_A orthogonal to psi
    dr = mp.mpf(pw["d_rho"].str(50, radius=False))
    assert abs(dr + rs["Rgrad_dA"]) < tol * abs(dr)                      # (1) by parts
    assert "y_b" in rs                                                   # R^2 psi lies in S(4)
    gal = (rs["y_b"] - rs["lam"] * rs["y_s"] + rs["R2res_dA"]) / 2
    assert abs(gal - rs["Rgrad_dA"]) < tol * abs(gal)                   # (2) Galerkin
    assert A.own_residual(ps) < mp.mpf("1e-20")                         # psi is the eigenvector of its basis
    # a control: a wrong sign of the residual term breaks (2) by far more than the tolerance
    assert abs((rs["y_b"] - rs["lam"] * rs["y_s"] - rs["R2res_dA"]) / 2 - rs["Rgrad_dA"]) > mp.mpf("1e-3")
    # the rows: T_A,N(0) near 2 d.rho / N (psi's residual apart) and k T_A,N(100) negative, below the basis limit
    t0 = mp.mpf(pw["rows"]["0"].str(30, radius=False))
    assert abs(t0 - 2 * dr / ps.norm) < mp.mpf("0.2") * abs(t0)
    k100 = mp.mpf((flint.arb(100) * pw["rows"]["100"]).str(30, radius=False))
    lim = mp.mpf(pw["lim"].str(30, radius=False))
    assert lim < k100 < 0


def _q_case(omega_psi, fb):
    mp.mp.dps = ea.DPS
    ps = ea.PsiSide(omega_psi)
    ps.register()
    return ps, A.q_side(ps, fb)


def test_q_route_against_exact_b():
    fb = po.po_set(2, "5/2", "4/5") + po.po_set(2, "4/5", "5/2") + po.po_set(2, "640", "4/5", max_a=1, max_c=1)
    ps, (c, bq, Qav) = _q_case(2, fb)
    bex = po.b_vector(fb, ps.basis, ps.x)
    assert max(abs(A.hp._mpf(e) - v) for e, v in zip(bex, bq)) < mp.mpf("1e-34")
    assert -1.2 < Qav < -0.9


@pytest.mark.slow
def test_q_fast_against_slow():
    import he_pl1_q as PQ
    steep = [f for f in po.po_set(2, "640", "4/5", max_a=1, max_c=1) if (f.a, f.b, f.c) == (1, 0, 1)]
    fb = [f for f in po.po_set(1, "5/2", "4/5") if (f.a, f.b, f.c) == (1, 0, 0)]
    fb += [f for f in po.po_set(1, "4/5", "5/2") if (f.a, f.b, f.c) == (0, 0, 1)] + steep
    assert len(fb) == 3
    ps, (c, _, _) = _q_case(1, fb)
    mp.mp.dps = PQ.P.DPS
    slow = PQ.vector(fb, PQ.source_function(PQ.P.fmulmono(ps.fns["ea_psi"], PQ.QMON)))
    assert max(abs(a - b) for a, b in zip(c, slow)) < mp.mpf("1e-34") * max(abs(a) for a in c)


def test_a1q_direct_against_stored_route():
    # he_pl1_q_output.txt (run 22): A1_Q = -16.207707912508791807 at omega_psi 2 by the direct route (40 digits)
    assert abs(A.a1_q(2) - mp.mpf("-16.207707912508791807")) < mp.mpf("1e-17")
