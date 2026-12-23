"""W3c run 23: the source vector of delta psi_A for 2³S (he_ea.py; NOTES.md section 34). The combined r1^-3 integral
J against two other routes, lap2 against lap1 mirrored, the normalization of the overlap vector, K1 by parts on a
small psi (steep function included), and E'_A on psi = S(6) with response S(6) against R3c's own P06-form route on
its std quadrature (helium/checks/r3c/run_ea.py, written before W3 started; run in W3c run 23, output in
he_ea_output.txt), three entries of a stored source vector recomputed, and the stored rows against R3c's stored
points. Two tests take about 45 s each, so they are marked slow."""
import os
import sys

import flint
import mpmath as mp
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_ea  # noqa: E402

Q = flint.fmpq


def test_J_against_differences_and_quadrature():
    mp.mp.dps = 50
    for (i, j, k) in [(-2, 0, -1), (-1, 2, 1), (-2, 3, 2)]:
        for A, B in [("5", "8/5"), ("20485/2", "8/5")]:
            ref = he_ea.hp.integral(i, j, k + 2, 0, A, B) - he_ea.hp.integral(i, j + 2, k, 0, A, B)
            assert abs(he_ea.J_exact(i, j, k, A, B) / ref - 1) < mp.mpf("1e-40")
    for (j, k) in [(0, -1), (1, 1)]:
        for A, B in [("5", "8/5"), ("8/5", "5")]:
            assert abs(he_ea.J_exact(-3, j, k, A, B) / he_ea.j3_quad(j, k, A, B) - 1) < mp.mpf("1e-40")


def test_lap2_mirrors_lap1():
    f = he_ea.hp.prim_fn(he_ea.Primitive(2, 1, 3, Q(5, 2), Q(4, 5)))
    d = he_ea.hp.clean(he_ea.hp.fadd(he_ea.lap2(he_ea.swap(f)), he_ea.swap(he_ea.hp.lap1(f)), -1))
    assert all(len(m) == 0 for m in d.values())


def test_normalization_and_K1_by_parts():
    mp.mp.dps = 50
    ps = he_ea.PsiSide(2)
    H, S = he_ea.hp.s_build(ps.basis, 2, triplet=True)
    s = he_ea.s_vector(ps.basis, ps)
    for i in range(len(s)):
        two_sx = 2 * sum(he_ea.hp._mpf(S[i, j]) * he_ea.hp._mpf(ps.x[j]) for j in range(len(ps.x)))
        assert abs(s[i] - two_sx) < mp.mpf("1e-45")
    for prim in [he_ea.Primitive(0, 0, 1, Q(5, 2), Q(4, 5)), he_ea.Primitive(0, 2, 1, Q(10240), Q(4, 5))]:
        assert abs(he_ea.k1_parts_residual(he_ea.basis_fn(prim), ps)) < mp.mpf("1e-45")


@pytest.mark.slow
def test_single6_against_r3c_std_p06():
    """R3c's run_ea.py on 2S3_single_6.json with the std quadrature and P06's form (noise 2e-10 by its own test)."""
    e1, ea = he_ea.single(6)
    assert abs(e1 - mp.mpf("-2.16448354850757")) < mp.mpf("1e-12")
    assert abs(float(ea.mid()) - (-15.520168231076191)) < 1e-9


@pytest.mark.slow
def test_stored_b_rows():
    """Three entries of the stored b (psi = S(8), union R(10; 8) + D5: one of S(10), one steep, the deepest) recomputed,
    and <H_A> from the stored b on psi's own primitives (equal to R3c's std route to 2e-14, he_ea_output.txt)."""
    import json
    mp.mp.dps = 50
    with open(os.path.join(W3C, "he_ea_rows", "b_psi8_R10_8_D5.json")) as fh:
        d = json.load(fh)
    keys = [tuple(k) for k in d["keys"]]
    stored = {k: mp.mpf(v) for k, v in zip(keys, d["b"])}
    ps = he_ea.PsiSide(8)
    ps.register()
    e1 = mp.fsum(he_ea.hp._mpf(x) * stored[he_ea.key(f)] for x, f in zip(ps.x, ps.basis)) / ps.norm
    assert abs(e1 - mp.mpf("-2.164476302637249")) < mp.mpf("1e-14")
    picks = [keys[5], next(k for k in keys if k[3] == "10"), next(k for k in keys if k[3] == "2621440")]
    for k in picks:
        prim = he_ea.Primitive(k[0], k[1], k[2], Q(*map(int, (k[3] + "/1").split("/")[:2])),
                               Q(*map(int, (k[4] + "/1").split("/")[:2])))
        v = he_ea.b_entry(he_ea.basis_fn(prim), ps)
        assert abs(v - stored[k]) <= mp.mpf("1e-40") * max(1, abs(v))


def test_comparisons_with_r3c_stored_points():
    """The stored rows of he_ea_output.txt against R3c's stored points (he_ea.compare, compare_psi): at equal psi and
    response, S(10) on R(10; 8) + D4, R3c's rule EA-3 point A; on R(12; 8) + Dk with psi = S(8), a constant offset from
    R3c's psi = S(14) and the same depth steps."""
    import json
    mine, r3c = he_ea.compare()
    for k in range(6):
        assert abs(mine[(12, k)] - r3c[(12, k)] - 1.458e-5) < 1e-8
    rows, ref = he_ea.compare_psi()
    with open(os.path.join(ROOT, "helium", "checks", "r3c", "out", "ea_rule3.json")) as fh:
        a = json.load(fh)["points"]["A"]["E'_A"]
    assert abs(rows[10][4] - a) < 1e-10
