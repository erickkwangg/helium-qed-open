"""W3c run 26: the fast integrals and the grouped builder for P_ver's H_B and Q_B (helium/checks/w3c/he_pl1_hb.py).

Each test compares two routes to the same exact quantity (NOTES.md section 37). The small basis is psi's pair in both
orders to omega 1 plus steep functions (kappa 40 and 2560 with 4/5), so that the r^-2, r1^-2, r2^-2 and Dl^2 / r^3
integrals of steep exponent pairs, and T2(p, -1)'s series, are all used.
"""
import os
import sys
from fractions import Fraction

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

pytestmark = pytest.mark.slow          # about 30 s in full

import mpmath as mp  # noqa: E402

import he_pl1_hb as HB  # noqa: E402

V, ea, po = HB.hv, HB.ea, HB.po


@pytest.fixture(scope="module")
def small():
    mp.mp.dps = ea.DPS
    ps = ea.PsiSide(1)
    E = V.fq(ps.E)
    _, QB = V.mults(E)
    fb = (po.po_set(1, "5/2", "4/5") + po.po_set(1, "4/5", "5/2")
          + po.po_set(1, "40", "4/5", max_a=1, max_c=1) + po.po_set(1, "2560", "4/5", max_a=1, max_c=1))
    yield {"E": E, "QB": QB, "fb": fb}
    HB.uninstall()


def test_t2_series_meets_nsum():
    """T2(p, -1) for y = A/(A + B) < 1/2, summed directly, against he_pl3_sub's mpmath.nsum route at 200 digits."""
    with mp.workdps(200):
        for A, B in (("8/5", "5"), ("33/10", "10245"), ("40/3", "10241/2"), ("1/3", "3")):
            Am, Bm = mp.mpf(Fraction(A).numerator) / Fraction(A).denominator, mp.mpf(Fraction(B).numerator) / Fraction(B).denominator
            assert Am / (Am + Bm) < mp.mpf(1) / 2
            for p in (0, 3, 11, 25):
                a, b = HB._ORIG_T2(p, -1, Am, Bm), HB.t2_fast(p, -1, Am, Bm)
                assert abs(a - b) <= mp.mpf("1e-90") * abs(a)


def test_table_grows_and_stays_exact():
    """A table built small is rebuilt larger when an index needs it; entries equal R3c's exact table at size 80."""
    from integrals import IntegralTable
    HB._TABLES.clear()
    t = HB.table_for("21/5", "13/5", 5)
    assert t.max_index == 24
    big = IntegralTable(HB._fmpq("21/5"), HB._fmpq("13/5"), 80)
    assert t.value(3, 4, 2) == big.value(3, 4, 2)
    t2 = HB.table_for("21/5", "13/5", 40)
    assert t2.max_index >= 48 and t2.value(20, 3, 17) == big.value(20, 3, 17)
    with pytest.raises(ValueError):
        t.value(20, 3, 17)                      # the old small table refuses, it cannot give a wrong value


def test_elements_identical_by_both_routes(small):
    """H_B's four parts and Q_B, psi's pair and steep functions mixed, by run 25's route and with the fast integrals."""
    fb, E, QB = small["fb"], small["E"], small["QB"]
    n = len(fb)
    pairs = [(0, n - 1), (n - 1, n - 3), (n // 2, n - 2), (1, 2), (n - 4, n - 4)]
    out = {}
    for mode in ("old", "fast"):
        (HB.uninstall if mode == "old" else HB.install)()
        out[mode] = []
        for i, j in pairs:
            Vi, Vj = V.basis_vec(fb[i]), V.basis_vec(fb[j])
            parts = V.hb_form(Vi, Vj, E, parts=True)
            out[mode].append([parts[k] for k in sorted(parts)] + [V.mult(Vi, Vj, QB)])
    for a, b in zip(out["old"], out["fast"]):
        for x, y in zip(a, b):
            assert abs(x - y) <= mp.mpf("1e-45") * max(1, abs(x))


def test_grouped_build_meets_row_workers(small):
    """The grouped parallel builder gives run 25's row-worker matrices (old integrals) on the small basis."""
    fb, E, QB = small["fb"], small["E"], small["QB"]
    n = len(fb)
    vecs = [V.basis_vec(f) for f in fb]
    HB.uninstall()
    V._W.update({"vecs": vecs, "E": E, "QB": QB})
    ref = {(i, j): (mp.mpf(h), mp.mpf(q)) for i, j, h, q in V._row_worker(list(range(n)))}
    Hm, Qm = HB.build(fb, vecs, E, QB, workers=2, verbose=False)
    worst = max(max(abs(Hm[i, j] - h), abs(Qm[i, j] - q)) / max(1, abs(h)) for (i, j), (h, q) in ref.items())
    assert worst <= mp.mpf("1e-45")
    assert all(Hm[i, j] == Hm[j, i] for i in range(n) for j in range(n))
