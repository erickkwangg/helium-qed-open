"""W3c run 12: run 11's x1/r1 finding posed in the one-electron model (helium/checks/w3c/hyd_coarse.py, NOTES.md
section 20). One electron only; no helium number. The first test recomputes two rows at k = 1e6, the others read the
committed output.
"""
import os
import sys

import mpmath as mp

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import hyd_adjoint as ha  # noqa: E402
import hyd_coarse as hc  # noqa: E402


def _rows():
    text = open(os.path.join(HERE, "hyd_coarse_output.txt"), encoding="utf-8").read()
    head = text.split("the same rows divided by sqrt(k):")[0]
    out = {}
    for ln in head.splitlines():
        parts = ln.split()
        if len(parts) == 10 and parts[0] in ("coarse", "half"):
            out[(parts[0], parts[1])] = {"limit": float(parts[3]), "dev": [float(x) for x in parts[4:]]}
    return out


def test_ladders_and_sets():
    with mp.workdps(30):
        assert len(hc.zetas(mp.mpf(2))) == 16 and len(hc.zetas(mp.sqrt(2))) == 31
        sets = hc.a0_sets()
        assert len(sets["ladder"]) == 12 and sets["ladder"][-1] == 3072
        assert all(z != hc.Z for z in sets["two"] + sets["ladder"])     # none holds p phi = r-hat exp(-Z r) exactly


def test_recompute_coarse_rows_at_1e6():
    """The coarse rows with the two a = 0 functions and with their ladder, at k = 1e6, against the committed output."""
    rows = _rows()
    with mp.workdps(hc.DPS):
        n, z0, g = ha.hyd_pl2.LADDERS[2]
        ref_funcs = [(1, z) for z in ha.hyd_pl2.ladder(n, z0, g)] + [(0, mp.mpf(z)) for z in ("0.5", "1", "2", "4")]
        ref = ha.kp(ha.build(ref_funcs, hc.Z), hc.Z, "1000000")
        base = [(a, z) for z in hc.zetas(mp.mpf(2)) for a in (1, 2)]
        for name in ("two", "ladder"):
            mats = ha.build(base + [(0, z) for z in hc.a0_sets()[name]], hc.Z)
            dev = ha.kp(mats, hc.Z, "1000000") - ref
            assert abs(dev / rows[("coarse", name)]["dev"][-1] - 1) < 0.01


def test_two_fixed_functions_help_at_small_k_and_hurt_at_large_k():
    """Run 11's helium pattern on the ratio-2 ladder: much better at k = 10, the error then grows about like k
    (a factor 7 or more per decade from 1e4 on) and is larger than without them at 1e6."""
    r = _rows()
    none, two = r[("coarse", "none")]["dev"], r[("coarse", "two")]["dev"]
    assert abs(two[0]) < abs(none[0]) / 100
    assert all(abs(two[i + 1] / two[i]) > 7 for i in (3, 4))
    assert abs(two[-1]) > abs(none[-1])


def test_a_ladder_of_a0_functions_removes_the_error():
    """With a = 0 functions zeta = 1.5 2^j up to kappa_max, the coarse rows are within 1e-11 of the reference at every
    k up to 1e6, at least 1e6 times closer than without them at 1e6."""
    r = _rows()
    lad, none = r[("coarse", "ladder")]["dev"], r[("coarse", "none")]["dev"]
    assert max(abs(x) for x in lad) < 1e-11
    assert abs(lad[-1]) < abs(none[-1]) / 1e6
