"""W3c run 105: run 104's proposal 2 on 2³P's stored P_pwf records, each part's constant read from its rows above rule
HE-E1's tail window (helium/checks/w3c/he_2p_pwf_const.py, NOTES.md section 121). Blind; estimates on finite bases; no
value of E_L1, no QED number."""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_2p_pwf_const as c  # noqa: E402

WIN = (100, 10000)
WIDE = (100, 100000)
WIDE3 = (300, 100000)
EXTRA = ("4 r2xa", "4 r2xa extra1", "4 r2xa extra2", "4 r2xa extra3", "4 r2xa extra4")


@pytest.fixture(scope="module")
def single():
    with mp.workdps(40):
        return c.single(show=False)


@pytest.fixture(scope="module")
def shape():
    with mp.workdps(40):
        return c.shape(show=False)


@pytest.fixture(scope="module")
def steps():
    with mp.workdps(40):
        return c.steps(show=False)


def test_delta_psi_offset_is_the_records_gap(single):
    """Part B (delta psi), D free: d0 by EFGHI+D+d on the window plus the rows to 1e5 is the record's own gap to 1 to 8 %
    on all 14 records, on the window alone 0.83 to 1.00 of it; the fits without d0 are at least 18 times worse in rms
    with the rows above the window, at least 2.5 times on the window alone."""
    for name in c.RECORDS:
        r = single[(name, "B")]
        assert 0.96 < r[("EFGHI+D+d", WIDE)]["d0"] / r["gap"] < 1.08
        assert 0.83 < r[("EFGHI+D+d", WIN)]["d0"] / r["gap"] < 1.00
        for w, factor in ((WIN, 2.5), (WIDE, 18), (WIDE3, 18)):
            assert r[("EFGHI+D+d", w)]["rms"] < r[("EFGHI+D", w)]["rms"] / factor


def test_delta_psi_bias_is_the_forms(single):
    """Along r2xa's extra series (gap 9.2e-5 to 1.3e-5) d0 - gap of part B is the same on every record for a given
    window, and it changes sign with the window: a bias of the fit, not a constant of the rows."""
    for w, lo, hi in ((WIN, -2.2e-6, -2.0e-6), (WIDE, 0.90e-6, 0.98e-6), (WIDE3, 1.8e-6, 1.95e-6)):
        biases = [single[(n, "B")][("EFGHI+D+d", w)]["d0"] - single[(n, "B")]["gap"] for n in EXTRA]
        assert all(lo < b < hi for b in biases), (w, [mp.nstr(b, 4) for b in biases])


def test_q_constant_exceeds_the_delta_psi_gap(single):
    """Part Q on r2xa extra4: d0/gap 0.04 to 0.17 by form and window (gap 5.3e-4), so its constant on the window,
    2.4e-5 to 8.7e-5, is 1.8 to 7 times the delta psi gap there (1.3e-5)."""
    q, b = single[("4 r2xa extra4", "Q")], single[("4 r2xa extra4", "B")]
    vals = [v["d0"] for key, v in q.items() if isinstance(key, tuple) and key[0].endswith("+d")]
    assert len(vals) == 5
    assert all(0.04 < v / q["gap"] < 0.17 for v in vals)
    assert all(1.8 < v / b["gap"] < 7 for v in vals)


def test_delta_psi_shape_is_phis(shape):
    """Part B's fitted D and E-to-I tail are the same on every record (to 0.2 in D, 0.6 in the tail; r2xx, without the
    bottom half-steps, is the farthest), so they are the exact rows' shape; they move with the window (tail -44.7 on
    the window alone, -38.4 with rows to 1e5)."""
    for w, d, t in ((WIN, -324.16, -44.70), (WIDE, -325.53, -38.37)):
        for name in c.RECORDS:
            r = shape[(name, "B")][w]
            assert abs(r["D"] - d) < 0.2 and abs(r["T"] - t) < 0.6, (name, w)


def test_unit_offset_tails(shape):
    """On the 16 nodes' (300, 1e4) a unit offset gets EFGHI's tail 1.365e5 with D fixed (0.88 of G(12)'s 1.554e5) and
    -5.39e5 with D free and no offset term."""
    assert abs(shape["T1"]["EFGHI"] - mp.mpf("136511")) < 2
    assert abs(shape["T1"]["EFGHI+D"] + mp.mpf("539311")) < 2


def test_steps_wide_rows_help_delta_psi_not_q(steps):
    """The extra steps' delta psi d0/Delta gap is 0.999 to 1.0005 on every window; the rows above the window make every
    Q step's +d total per Delta gap more negative than on the window alone, by 60 to 5 300."""
    for (a, b, part), r in steps.items():
        if part == "B" and "extra" in b:
            assert all(0.999 < r[("EFGHI+d", w)]["d0/dg"] < 1.0005 for w in c.STEP_WINDOWS)
        if part == "Q":
            d = r[("EFGHI+d", (300, 10000))]["total/dg"] - r[("EFGHI+d", (300, 100000))]["total/dg"]
            assert 60 < d < 5300, (a, b, mp.nstr(d, 4))


def test_delta_psi_tail_follows_d():
    """With D held fixed, part B's E-to-I tail moves by -3.7 to -5.5 in I1 per unit of D on every window, the same on
    r2xa and r2xa extra4: the window-to-window spread of the D-free fits is D trading with the E-to-I terms."""
    with mp.workdps(40):
        r = c.dfix(show=False)
    for w in c.DFIX_WINDOWS:
        a, b = r[("4 r2xa", "dT/dD", w)], r[("4 r2xa extra4", "dT/dD", w)]
        assert -5.6 < a < -3.6 and abs(a - b) < 1e-2


def test_q_single_readings_match_the_steps():
    """Along r2xa's extra series the Q part's single-record d0 falls by 7.8e-5 to 8.3e-5 from r2xa to extra4, within 3 %
    of the sum of the four steps' d0 on matching windows: the single readings carry the steps' constants."""
    with mp.workdps(40):
        r = c.qchain(show=False)
    for (ws, wt), (a, b) in r.items():
        assert -8.4e-5 < a < -7.7e-5 and abs(a / b - 1) < 0.03, (ws, wt)


def test_g12_omega2_builds():
    """Run 103's two omega 2 builds on G(12)'s nodes (after the first push): part B's d0/gap 0.999 to 1.0001 on every
    node set; part Q's 0.88 to 0.96, with the rows above 1e4 its rms at least 50 times the window's (its top kind); and,
    unlike omega 4's records (r2xa and r2xa extra4 within 0.002), part B's D differs between the two builds by
    0.67 to 2.4 on the node sets."""
    with mp.workdps(40):
        r = c.g12(show=False)
    a, b = c.G12_RECORDS
    for which in c.G12_SETS:
        for name in (a, b):
            B, Q = r[(name, "B", which)], r[(name, "Q", which)]
            assert 0.998 < B["EFGHI+D+d"]["d0"] / B["gap"] < 1.0001
            assert 0.88 < Q["EFGHI+D+d"]["d0"] / Q["gap"] < 0.96
            if which.endswith("above"):
                assert Q["EFGHI+D+d"]["rms"] > 50 * r[(name, "Q", which[:-8])]["EFGHI+D+d"]["rms"]
        assert abs(r[(a, "B", which)]["EFGHI+D+d"]["D"] - r[(b, "B", which)]["EFGHI+D+d"]["D"]) > 0.5


def test_w4_build_on_g12():
    """This run's omega 4 build (r2xa extra1 with G(12)'s 8 window nodes, after the first push): its rows at the 16 nodes
    are the stored record's; on G(12)'s window alone part B's d0 is only 0.63 of its gap (1.04 with the rows above) and
    Q's falls by about as much, so the parts trade their offsets there while the sum's d0 moves by 0.2 %; Q's rms with
    the rows above is at least 80 times the window's."""
    with mp.workdps(40):
        r = c.w4(show=False)
    n = c.W4_RECORDS[0]
    assert r["same"][n] == 0

    def d0(part, which):
        return r[(n, part, which)]["EFGHI+D+d"]["d0"]
    gap_b = r[(n, "B", "G(12)")]["gap"]
    assert 0.62 < d0("B", "G(12)") / gap_b < 0.64 and 1.04 < d0("B", "G(12) + above") / gap_b < 1.05
    trade_b = d0("B", "G(12) + above") - d0("B", "G(12)")
    trade_q = d0("Q", "G(12) + above") - d0("Q", "G(12)")
    assert abs(trade_b + trade_q) < 0.02 * trade_b
    s0, s1 = d0("B+Q", "G(12)"), d0("B+Q", "G(12) + above")
    assert abs(s1 / s0 - 1) < 0.003
    for which in ("G(12)", "all"):
        assert r[(n, "Q", which + " + above")]["EFGHI+D+d"]["rms"] > 80 * r[(n, "Q", which)]["EFGHI+D+d"]["rms"]
