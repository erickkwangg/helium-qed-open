"""W3c run 69: delta psi of helium 2³P for E_L1's P_pwf by YPP18's form (B) (helium/checks/w3c/he_2p_dpsi.py;
helium/checks/w3c/NOTES.md section 83). Blind checker code; the numbers are estimates on finite bases, the checks
compare two routes to the same exact quantity."""
import math
import os
import re
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
W3C = os.path.join(HERE, "..", "helium", "checks", "w3c")
sys.path.insert(0, W3C)


@pytest.fixture(scope="module")
def D():
    import mpmath as mp
    import he_2p_dpsi as mod
    mp.mp.dps = mod.ea.DPS
    return mod


@pytest.mark.slow
def test_code_checks_omega2(D):
    """Overlap against po.py's exact S x, H_B's symmetry between F_i and Phi, x^T b = <Phi|H_B|Phi>, the solve."""
    out = D.check(2)
    assert out["n"] == 90
    assert float(out["sdiff"].str(5, radius=False)) < 1e-45
    assert float(out["sym"].str(5, radius=False)) < 1e-45
    assert float(out["first_diff"].str(5, radius=False)) < 1e-45
    assert float(out["resid"].str(5, radius=False)) < 1e-100


def test_first_order_and_delta(D):
    """<H_B> on the shared states against <H4> by p^4 and delta (Breit left out of both), and <delta(r1)> against run
    39's d = 4 pi <delta(r1) + delta(r2)> (he_2p_b2_output.txt), another code."""
    stored = {}
    text = open(os.path.join(W3C, "he_2p_b2_output.txt"), encoding="utf-8").read()
    for om, d in re.findall(r"omega (\d+): N_P \d+, E \S+; d = (\S+);", text):
        stored[int(om)] = float(d)
    diffs = []
    for om in (2, 3):
        r = D.first(om)
        d1 = float(r["d1"].str(20, radius=False))
        assert abs(8 * math.pi * d1 - stored[om]) < 1e-11
        diffs.append(float(r["diff"].str(10, radius=False)))
        if om == 2:
            assert abs(float(r["HB"].str(20, radius=False)) - (-1.969856258337317)) < 1e-12
            assert abs(float(r["H4_nonbreit"].str(20, radius=False)) - (-2.008870244062509)) < 1e-12
    assert abs(diffs[1]) < abs(diffs[0])


def test_single_omega2(D):
    r = D.single(2, workers=1)
    assert abs(float(r["E2"].str(20, radius=False)) - (-10.64452096846918)) < 1e-12
    assert abs(float(r["E1"].str(20, radius=False)) - (-1.969856258337317)) < 1e-12


def test_stored_ladder_rows():
    """The stored rows on omega 6 with the ratio-4 ladder: the rung steps settle near the ladder's 1/4."""
    text = open(os.path.join(W3C, "he_2p_dpsi_output.txt"), encoding="utf-8").read()
    block = text.split("steep omega_phi 6, omega_resp 6, ladder r4, deg 3, max_c 1:")[1].split("steep omega_phi")[0]
    vals = [float(v) for v in re.findall(r"E'_B (\S+)", block)]
    assert len(vals) == 8
    steps = [b - a for a, b in zip(vals, vals[1:])]
    assert all(s < 0 for s in steps)
    assert 0.2 < steps[-1] / steps[-2] < 0.3


def test_identity_sympy(D):
    """H_A f - H_B f = (Z/2)(1/r1 + 1/r2)(H - E) f for any f (SymPy, the Breit term left out), with two controls."""
    out = D.identity_check()
    assert out["identity"] == 0
    assert out["control: Z/4 for Z/2"] != 0
    assert out["control: 1/r2 dropped"] != 0


def test_a_form_omega2(D):
    """The A-form source by the identity: <F_i|(H - E) Phi> vanishes on Phi's own basis (Galerkin), and E'_A, <H_A>
    on omega 2 as stored."""
    st = D.State(2)
    fb = D.phi_basis(2)
    raw = D.raw_source(fb, st, workers=1)
    sh = D.a_shift(fb, st, workers=1)
    assert max(float(abs(v[0].mid()).str(5, radius=False)) for v in sh) < 1e-20
    rA = D.solve(fb, st, raw, [v[1] for v in sh])
    assert abs(float(rA["E1"].str(20, radius=False)) - (-1.965797838466726)) < 1e-12
    assert abs(float(rA["E2"].str(20, radius=False)) - (-10.61150101366238)) < 1e-12


def test_channel_source_on_steep(D):
    """Run 36's identity (I1), <chi|grad . F> = -<grad chi|F> (R3c's po.b_vector for the right side), exactly on the
    steep primitives that delta psi uses (kappa 8, 512 and 32 768), so the even channels' sources take delta psi as is."""
    from fractions import Fraction
    import flint
    import he_2p_channels as C
    sets = [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))]
    pick = [f for f in D.steep_set("r4", 3, max_c=1) if str(f.beta) in ("8", "512", "32768")]
    basis = C.channel_basis("S", 2, sets)
    B = C.source_matrix("S", basis, pick, "vel")
    for i, g in enumerate(basis):
        bv = C.po.b_vector(pick, [g], [flint.fmpq(1)], s_psi=-1)
        for j in range(len(pick)):
            assert B[i, j] + bv[j] == 0


@pytest.mark.slow
def test_pwf_k0_omega2(D):
    """P_pwf's delta psi part at k = 0 on omega 2 by the channel solves and by the length form, as stored."""
    out = D.pwf_k0(2, workers=1)
    assert abs(float(out["B"]["solve"].str(20, radius=False)) - (-1.2983263450900)) < 1e-11
    assert abs(float(out["B"]["length"].str(20, radius=False)) - (-1.3353491242557)) < 1e-11
    assert abs(float(out["A"]["solve"].str(20, radius=False)) - (-1.3809220123548)) < 1e-11


def test_rgrad_by_parts(D):
    """<Phi|R . grad Phi> = -3 N by parts, on the shared state at omega 3."""
    import mpmath as mp
    st = D.State(3)
    X = (st.vec.V[1], st.vec.V[2])
    val = D.hv.vec_dot(X, D.rgrad(st.vec)) / D.hv.vec_dot(X, X)
    assert abs(val + 3) < mp.mpf(10) ** -40


@pytest.mark.slow
def test_closed_k0_omega2(D):
    """The k = 0 closed forms on omega 2: -2 <dpsi|R . grad Phi>/N equals pwf_k0's length form (the channel route, run
    36's sources and S^-1 l) in both forms, and P_L1(0), the Q part, as stored."""
    out = D.closed_k0(2, workers=1)
    assert abs(float(out["B"]["td"]) - (-1.3353491242557)) < 1e-12
    assert abs(float(out["A"]["td"]) - (-1.4165236431362)) < 1e-12
    assert abs(float(out["pl1"]) - (-5.8663079358549)) < 1e-12
    assert abs(float(out["tq"]) - (-1.0440134315969)) < 1e-12
