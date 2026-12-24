"""W3c run 27: the faster, E-independent H_B and Q_B of P_ver (helium/checks/w3c/he_pl1_fast.py).

Each test compares two routes to the same exact quantity (NOTES.md section 38). The small basis is run 26's: psi's
pair in both orders to omega 1 plus steep functions (kappa 40 and 2560 with 4/5), so that every kind of integral the
forms need, steep exponent pairs included, is used.
"""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_pl1_fast as F  # noqa: E402

V, HB, ea, po, hp = F.hv, F.hb, F.ea, F.po, F.hp


def num(x):
    return mp.mpf(x.str(ea.DPS + 5, radius=False)) if isinstance(x, flint.arb) else mp.mpf(x)


@pytest.fixture(scope="module")
def small():
    old_dps, old_prec = mp.mp.dps, flint.ctx.prec
    mp.mp.dps = ea.DPS
    ps = ea.PsiSide(1)
    E = V.fq(ps.E)
    fb = (po.po_set(1, "5/2", "4/5") + po.po_set(1, "4/5", "5/2")
          + po.po_set(1, "40", "4/5", max_a=1, max_c=1) + po.po_set(1, "2560", "4/5", max_a=1, max_c=1))
    HB.install()
    vecs = [V.basis_vec(f) for f in fb]
    pvs = [F.PV(v) for v in vecs]
    yield {"E": E, "fb": fb, "vecs": vecs, "pvs": pvs}
    HB.uninstall()
    mp.mp.dps, flint.ctx.prec = old_dps, old_prec      # rows_on and on_basis leave 320 bits set


def test_elements_meet_run26_route(small):
    """H_B(E) and Q_B(E) from (HB0, Qm, S) against he_pl1_ver's forms with run 26's fast integrals, at psi's E."""
    E, fb, vecs, pvs = small["E"], small["fb"], small["vecs"], small["pvs"]
    n = len(fb)
    _, QB = V.mults(E)
    Em = hp._mpf(E)
    for i, j in [(0, n - 1), (n - 1, n - 3), (n // 2, n - 2), (1, 2), (n - 4, n - 4), (2, n - 1)]:
        parts = V.hb_form(vecs[i], vecs[j], E, parts=True)
        ref_h, ref_q = mp.fsum(parts.values()), V.mult(vecs[i], vecs[j], QB)
        h0, qm, s = (num(x) for x in F.element(pvs[i], pvs[j]))
        h, q = F.combine(h0, qm, s, Em)
        big = max([abs(v) for v in parts.values()] + [abs(ref_q), mp.mpf(1)])
        assert abs(h - ref_h) <= mp.mpf("1e-44") * big
        assert abs(q - ref_q) <= mp.mpf("1e-44") * big


def test_energy_split_holds_at_another_energy(small):
    """The split H_B(E) = HB0 - (E^2/2) S + 2 E Qm is exact for any E, not only psi's: E' = E + 3/10."""
    E, vecs, pvs = small["E"], small["vecs"], small["pvs"]
    E2 = E + flint.fmpq(3, 10)
    _, QB2 = V.mults(E2)
    for i, j in [(0, 3), (len(vecs) - 1, 1)]:
        ref_h, ref_q = V.hb_form(vecs[i], vecs[j], E2), V.mult(vecs[i], vecs[j], QB2)
        h0, qm, s = (num(x) for x in F.element(pvs[i], pvs[j]))
        h, q = F.combine(h0, qm, s, hp._mpf(E2))
        assert abs(h - ref_h) <= mp.mpf("1e-44") * max(1, abs(ref_h))
        assert abs(q - ref_q) <= mp.mpf("1e-44") * max(1, abs(ref_q))


def test_overlap_is_r3c_exact_s(small):
    """S from the accumulated terms against R3c's exact overlap (po.py), every pair of the small basis."""
    fb, pvs = small["fb"], small["pvs"]
    _, S = po.build_matrices(fb, 2, sign=-1, lam=1)
    n = len(fb)
    for i in range(n):
        for j in range(i, n):
            s = num(F.element(pvs[i], pvs[j])[2])
            assert abs(s - hp._mpf(S[i, j])) <= mp.mpf("1e-48") * max(1, abs(s))


def test_rows_meet_run26_build_and_sub_matrices(small):
    """P_ver,N(k) at he_pl1_ver.KS from one E-independent build against he_pl1_ver.on_basis with run 26's builder
    (H_B(E), Q_B(E) built at psi's E); and the sub-matrices of the build equal a build on the sub-basis."""
    fb = small["fb"]
    mats, _ = F.build(fb, workers=2, verbose=False)
    new = F.rows_on(1, fb, mats, label="test")
    old = V.on_basis(1, fb, "test", workers=2, pwf=False, matrices=HB.build)
    for kk in V.KS:
        a = mp.mpf(new["rows"][kk].str(40, radius=False))
        b = mp.mpf(old["rows"][kk].str(40, radius=False))
        assert abs(a - b) <= mp.mpf("1e-30") * max(1, abs(b))
    assert new["serr"] < 1e-40
    idx = [0, 2, len(fb) - 3, len(fb) - 1]
    part = F.sub(mats, idx)
    mats2, _ = F.build([fb[i] for i in idx], workers=1, verbose=False)
    for key in ("HB0", "Qm", "S"):
        for r in range(len(idx)):
            for c in range(len(idx)):
                x, y = mp.mpf(part[key][r][c]), mp.mpf(mats2[key][r][c])
                assert abs(x - y) <= mp.mpf("1e-48") * max(1, abs(x))
