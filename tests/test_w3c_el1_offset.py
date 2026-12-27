"""W3c run 104: whether the offset d0 that rule HE-E3's fitted term finds in rule HE-E1's 2³S rows is in the rows or
only in the fit (helium/checks/w3c/he_el1_offset.py, NOTES.md section 120). Blind; estimates on finite bases; no value of
E_L1 is formed or changed, no QED number."""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1_offset as o  # noqa: E402


def test_stored_high_rows_are_h7s7s_basis_and_psi():
    """Run 28's P_ver,N(0) (exact <P^2>) and run 29's A_A equal set h7s7's (run 33): the same basis and psi."""
    with mp.workdps(30):
        st, _, _, _ = o.h7s7()
        hr, pa, pv, c_n = o.high_rows()
        assert abs(pv["0"] - mp.mpf(st["k0"]["Pver_exact"])) < mp.mpf("1e-15")
        assert pa["a1a"] == st["a1a"][:len(pa["a1a"])] or abs(mp.mpf(pa["a1a"]) - mp.mpf(st["a1a"])) < mp.mpf("1e-25")
        assert mp.mpf("-8.98e-9") < c_n < mp.mpf("-8.96e-9")
        assert all("kPver_N" in hr[k] for k in o.HIGH)


def test_window_fits_reproduce_run_33():
    """EFGHI on h7s7's window gives run 33's printed I1 (-212.635 222 650); EFGHI+d its d0 near 3e-6 and I1 -213.128."""
    with mp.workdps(30):
        fits, _ = o.extrap(show=False)
        assert abs(fits["EFGHI"]["I1"] - mp.mpf("-212.635222650")) < mp.mpf("1e-8")
        assert abs(fits["EFGHI+d"]["I1"] - mp.mpf("-213.128")) < mp.mpf("1e-3")
        assert mp.mpf("2.9e-6") < fits["EFGHI+d"]["d0"] < mp.mpf("3.1e-6")


def test_total_rows_at_1e5_follow_the_plain_fit():
    """At k = 10^5 the rows miss EFGHI's extrapolation by under 6e-7 and EFGHI+d's by -1.8e-6 (most of d0 is not there)."""
    with mp.workdps(30):
        _, out = o.extrap(show=False)
        assert abs(out["100000"]["EFGHI"]) < mp.mpf("6e-7")
        assert mp.mpf("-2.0e-6") < out["100000"]["EFGHI+d"] < mp.mpf("-1.6e-6")
        assert abs(out["100000"]["EFGHI"]) < abs(out["100000"]["EFGHI+d"]) / 3


def test_tq_offset_is_in_the_rows():
    """T_Q of h7s7 on the window plus its stored rows to 10^6: every form with the offset finds d0 = 1.4 to 1.7e-6, and
    every form without it fits at least 30 times worse; T_A's and P_ver's d0 depend on the form."""
    with mp.workdps(30):
        v = o.variants(show=False)
        tq = v["kTQ"]
        d0s = [r["d0"] for r in tq.values() if r["d0"] is not None]
        assert len(d0s) == 5 and all(mp.mpf("1.4e-6") < d < mp.mpf("1.7e-6") for d in d0s)
        assert tq["EFGHI+D"]["rms"] > 30 * tq["EFGHI+D+d"]["rms"]
        assert tq["EFGHI+D+B+C"]["rms"] > 30 * tq["EFGHI+D+B+C+d"]["rms"]
        for p in ("kTA", "kPver_N"):
            ds = [r["d0"] for r in v[p].values() if r["d0"] is not None]
            assert max(ds) - min(ds) > mp.mpf("1e-6")


def test_window_offsets_by_part_and_the_omega_step():
    """On the window alone: T_Q's d0 2.26 to 2.28e-6 on h7s7 and x7 and 1.75e-6 on x8 (the omega step takes 5.1e-7),
    P_ver's -1.6 to -1.7e-6 and -1.2e-6, T_A's -1.0 to -1.1e-6."""
    with mp.workdps(30):
        w = o.window_parts()
        assert all(mp.mpf("2.25e-6") < w[s]["kTQ"]["d0"] < mp.mpf("2.29e-6") for s in ("h7s7", "x7"))
        assert mp.mpf("1.73e-6") < w["x8"]["kTQ"]["d0"] < mp.mpf("1.77e-6")
        step = w["x8"]["kTQ"]["d0"] - w["x7"]["kTQ"]["d0"]
        assert mp.mpf("-5.3e-7") < step < mp.mpf("-4.9e-7")
        assert mp.mpf("-1.7e-6") < w["x7"]["kPver_N"]["d0"] < mp.mpf("-1.55e-6")
        assert mp.mpf("-1.25e-6") < w["x8"]["kPver_N"]["d0"] < mp.mpf("-1.15e-6")
        assert all(mp.mpf("-1.15e-6") < w[s]["kTA"]["d0"] < mp.mpf("-0.95e-6") for s in w)


@pytest.fixture(scope="module")
def build_rows():
    with mp.workdps(30):
        return o.built()


def test_build_reproduces_run_33_and_run_29(build_rows):
    """The build's h7s7 equals run 33's stored h7s7 at the window's 8 nodes and at k = 0, and its rows at k = 10^24 give
    run 29's own limits of T_A and T_Q on half at omega 7 (stored lim_a, lim_q) to 10^-12."""
    with mp.workdps(30):
        d, d0 = o.bsame()
        assert d < mp.mpf("1e-25") and d0 < mp.mpf("1e-25")
        lim = o.blimits()
        pa = o.json.load(open(o.PARTS_HALF))
        st, _ = o.he_el1.load("h7s7")
        assert abs(lim["h7s7"]["kTA"] - (mp.mpf(pa["lim_a"]) - mp.mpf(st["a1a"]))) < mp.mpf("1e-12")
        assert abs(lim["h7s7"]["kTQ"] - (mp.mpf(pa["lim_q"]) - mp.mpf(st["a1q"]))) < mp.mpf("1e-12")


def test_ta_steps_are_offsets_equal_to_own_limit_changes(build_rows):
    """T_A's omega steps on half (psi S(7)) are flat from the window to 10^7 and equal the change of its own limit to 3 %."""
    with mp.workdps(30):
        steps = o.bsteps(show=False)
        lim = o.blimits()
        for i, (a, b) in enumerate((("h5s7", "h6s7"), ("h6s7", "h7s7"))):
            dl = lim[b]["kTA"] - lim[a]["kTA"]
            for kk in ("20000", "1000000", "10000000"):
                assert abs(steps[kk]["kTA"][i] / dl - 1) < mp.mpf("0.03")


def test_tq_offset_on_the_build_rows(build_rows):
    """T_Q of h7s7 on the window plus the build's rows to 10^6: d0 1.5 to 1.65e-6 with and without B's and C's shares
    freed, and the fits without the offset at least 50 times worse; the 6 -> 7 step on the window is flat (-6.6 to
    -6.9e-7) and grows above 10^5 (the top kind)."""
    with mp.workdps(30):
        w = o.bwide(show=False, top="1000000")["h7s7"]["kTQ"]
        for a, b in (("EFGHI+D", "EFGHI+D+d"), ("EFGHI+D+B+C", "EFGHI+D+B+C+d")):
            assert mp.mpf("1.5e-6") < w[b]["d0"] < mp.mpf("1.65e-6")
            assert w[a]["rms"] > 50 * w[b]["rms"]
        steps = o.bsteps(show=False)
        win = [kk for kk in steps if mp.mpf(kk) < 10000]
        assert len(win) == 8 and all(mp.mpf("-6.9e-7") < steps[kk]["kTQ"][1] < mp.mpf("-6.55e-7") for kk in win)
        assert steps["10000000"]["kTQ"][1] < 4 * steps[win[0]]["kTQ"][1]


def test_pver_steps_grow_with_k(build_rows):
    """P_ver's 6 -> 7 step grows from 4e-7 at the window's bottom to 4e-6 at 10^7: the bottom kind, no offset."""
    with mp.workdps(30):
        steps = o.bsteps(show=False)
        ks = sorted(steps, key=lambda s: mp.mpf(s))
        v = [steps[kk]["kPver_N"][1] for kk in ks]
        assert all(b > a for a, b in zip(v, v[1:]))
        assert v[-1] > 6 * v[0]


def test_x8_rows_and_tq_constant():
    """Rule HE-E1's value set x8 itself (build_x8): its rows equal run 33's at the window's 8 nodes; T_Q's constant on the
    window plus its rows to 10^6 is 4.5 to 9 x 10^-7 with and without B's and C's shares freed, the fits without it at
    least 15 times worse; T_A's step x7 -> x8 above the window is flat near -7.9e-8 and x8's own T_A gap +1.09e-7."""
    with mp.workdps(30):
        r = o.x8(show=False)
        assert r["same"] < mp.mpf("1e-25")
        f = r["fits"]
        for a, b in (("EFGHI+D", "EFGHI+D+d"), ("EFGHI+D+B+C", "EFGHI+D+B+C+d")):
            assert mp.mpf("4.5e-7") < f[("1000000", "kTQ", b)]["d0"] < mp.mpf("9e-7")
            assert f[("1000000", "kTQ", a)]["rms"] > 15 * f[("1000000", "kTQ", b)]["rms"]
        assert all(mp.mpf("-8.1e-8") < v["kTA"] < mp.mpf("-7.8e-8") for v in r["step"].values())
        assert mp.mpf("1.0e-7") < r["lim"]["kTA"] < mp.mpf("1.2e-7")
