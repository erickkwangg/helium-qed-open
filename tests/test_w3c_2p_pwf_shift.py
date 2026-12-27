"""W3c run 103: whether P_pwf's basis gap for 2³P is an offset of the rows on rule HE-E1's tail window
(helium/checks/w3c/he_2p_pwf_shift.py, NOTES.md section 119). Blind; estimates on finite bases; no value of E_L1, no QED
number."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_2p_pwf_shift as s  # noqa: E402

W0 = (300, 10000)
ON_WINDOW = (("4 r2", "4 half"), ("4 r2", "4 r2a"), ("4 r2xa", "4 r2xq"), ("4 r2xq", "4 r2xq5"), ("4 r2xq", "4 r2xql"),
             ("4 r2xx", "4 r2xxa"), ("4 r2xa", "4 r2xa extra1"), ("4 r2xa extra1", "4 r2xa extra2"),
             ("4 r2xa extra2", "4 r2xa extra3"), ("4 r2xa extra3", "4 r2xa extra4"), ("4 r2xq", "4 r2xq extra1"))
TOP = (("4 r2a", "4 r2xa"), ("4 r2xa", "4 r2xxa"))


@pytest.fixture(scope="module")
def recs():
    with mp.workdps(40):
        return s.he_records()


def test_records_share_phi_and_delta_psi(recs):
    """The 16 dense records read are on one Phi and one delta psi (equal 'A1 direct'), the run 80 r2 record's T_d limit
    is the run 70 r2 record's (he_2p_pwf_rows/r2_w4.json), and every step's records exist."""
    a1 = {json.dumps(r["a1"], sort_keys=True) for r in recs.values()}
    assert len(recs) == 16 and len(a1) == 1
    r2 = json.load(open(os.path.join(HERE, "he_2p_pwf_rows", "r2_w4.json")))
    ps = json.load(open(os.path.join(HERE, "he_2p_pwf_ps_rows", "r2_w4_dense.json")))
    assert ps["limit"]["B0"] == r2["limit"]["B"] and ps["limit"]["A0"] == r2["limit"]["A"]
    for a, b, _ in s.STEPS:
        assert a in recs and b in recs


def test_proxy_holds_an_offset_exactly():
    """On the 16 nodes the +d forms take a unit offset whole (d0 = 1, no tail); the plain forms extrapolate it."""
    with mp.workdps(40):
        ft = s.fits([(mp.mpf(k), mp.mpf(1)) for k in s.KS16[1:]], s.PROXY_WINDOWS)
        for w in s.PROXY_WINDOWS:
            for f in ("EFGHI+d", "EFGH+d"):
                T, d0 = ft[(f, w)]
                assert abs(d0 - 1) < mp.mpf("1e-25") and abs(T) < mp.mpf("1e-20"), (f, w)
        assert abs(ft[("EFGHI", W0)][0] - mp.mpf("136511.0")) < 1


def test_delta_psi_gap_sits_on_the_window(recs):
    """Section 119: on the bottom, density, below-bottom and extra steps the delta psi part's (forms B and A) Delta Y
    equals its Delta gap on the window, and the fitted offset reads it (d0/Delta gap 0.94 to 1.02); on the top steps it
    lies beyond the window (d0/Delta gap about 0.01), as the model's compact 1s."""
    with mp.workdps(40):
        for a, b in ON_WINDOW:
            for part in ("B", "A"):
                st = s.he_step(recs[a], recs[b], part)
                dg = st["dg"]
                for f in ("EFGHI+d", "EFGH+d"):
                    assert 0.93 < st["fits"][(f, W0)][1] / dg < 1.03, (a, b, part, f)
                assert 0.93 < st["dY"]["10000"] / dg < 1.05 and 0.93 < st["dY"]["100000"] / dg < 1.02
                # with A1 on Phi the step moves the estimate by about K + T1 per Delta gap; the fitted offset by far less
                assert 1.39e5 < st["totals"][("exact", W0)] < 1.53e5
                assert abs(st["totals"][("fitted", W0)]) < 2800
        for a, b in TOP:
            for part in ("B", "A"):
                st = s.he_step(recs[a], recs[b], part)
                assert 0 < st["fits"][("EFGHI+d", W0)][1] / st["dg"] < 0.015, (a, b, part)
                assert st["totals"][("own", W0)] < -1.4e5     # the own limit removes an offset the rows lack


def test_q_gap_lies_mostly_beyond_the_window(recs):
    """The Q part's gap: d0/Delta gap under 0.11 on every step but the extra step on r2xq (0.40 to 0.41), growing along
    r2xa's extra series; the fitted offset's total per Delta gap under 450 in size on every step, under 90 on all but
    the two steps from r2a."""
    with mp.workdps(40):
        series = []
        for a, b, _ in s.STEPS:
            st = s.he_step(recs[a], recs[b], "Q")
            if st is None:
                continue
            r = st["fits"][("EFGHI+d", W0)][1] / st["dg"]
            if (a, b) == ("4 r2xq", "4 r2xq extra1"):
                assert 0.40 < r < 0.41
            else:
                assert 0 < r < 0.11, (a, b)
            if b.startswith("4 r2xa extra"):
                series.append(r)
            assert abs(st["totals"][("fitted", W0)]) < (450 if a == "4 r2a" else 90), (a, b)
        assert len(series) == 4 and series == sorted(series) and 0.028 < series[0] and series[-1] < 0.106


def test_proxy_reads_d0_on_the_model():
    """On run 102's model the 16-node proxy's d0/Delta gap (EFGHI+d on (300, 1e4)) is G(12)'s to 0.003, or to 12 % of
    it where it is under 0.03 (a gap beyond the window), and its EFGHI tail is 0.84 to 0.89 of G(12)'s on every step."""
    res = s.model(workers=1)
    assert len(res) == 39
    with mp.workdps(40):
        for key, v in res.items():
            dg = v["dg"]
            g, p = v["g12_d0"]["EFGHI+d"] / dg, v["proxy"][("EFGHI+d", W0)][1] / dg
            if abs(g) > 0.03:
                assert abs(p - g) < 0.003, key
            else:
                assert abs(p - g) < 0.12 * abs(g), key
            assert 0.84 < v["proxy"][("EFGHI", W0)][0] / v["g12_T"]["EFGHI"] < 0.89, key


def test_ver_bottom_kind_under_the_fitted_offset():
    """P_ver's stored G(12) steps: the bottom kind's A is +27 to +28 with EFGHI and -9.5 to -10.7 with EFGHI+d (the
    model's +28 and -11, section 118), and the fit takes 1.6 to 1.7 times Delta Y at k 9584 for an offset."""
    res = s.ver()
    with mp.workdps(40):
        for label in ("3Pe omega 2 bottom density r2x -> r2xa", "3S omega 4 extra 0 -> 1 on section 111's basis",
                      "3S omega 4 extra 1 -> 2 on section 111's basis"):
            r = res[label]
            assert 26.9 < r["EFGHI"] / r["below"] < 28.0, label
            assert -10.7 < r["EFGHI+d"] / r["below"] < -9.5, label
            assert 1.6 < r["EFGHI+d d0"] / r["dY 1e4"] < 1.75, label
        for label, r in res.items():
            if "c <= 2 and the cap" in label:
                continue    # a mixture at omega 2 (section 117): K negative
            assert r["EFGHI+d"] / r["below"] < 0.1 < 18 < r["EFGHI"] / r["below"], label


def test_model_proxy_rows_match_their_basis():
    """A stored proxy row of the model equals one rebuilt here, and its basis limit is hyd_pl1_ladder's record's."""
    import hyd_pl1_ladder as hl
    import hyd_pwf_tail as pt
    store = json.load(open(s.ROWS))
    key = pt.key_of("2p", 1, "r2")
    name, Z, lab, steep_n, core_n, extra = pt.spec_of(key)
    g = hl.GRows(name, Z, hl.funcs_of(lab, Z, core_n, steep_n, name, extra))
    d, _ = g.parts("1000")
    with mp.workdps(50):
        assert abs(mp.mpf(d.mid().str(50, radius=False)) - mp.mpf(store[key]["rows"]["1000"][0])) < mp.mpf("1e-40")
        low = json.load(open(hl.ROWS))
        model_keys = [k for k in store if not k.startswith("he ")]     # the helium builds of `build` are the others
        assert len(model_keys) == 45
        for k in model_keys:
            assert abs(mp.mpf(store[k]["lim_d"]) - mp.mpf(low[k]["lim_d"])) < mp.mpf("1e-40"), k


def test_2s_rule_step_is_an_offset_and_matches_run_33():
    """2³S, rule HE-E1's step x7 -> x8 (omega 7 -> 8 on halfx, psi S(7)): Delta Y is flat on the window in every part
    (d0/Delta Y(9584) 0.97 to 1.09), and the parts' sums equal run 33's printed I1[x8] - I1[x7] with EFGHI and with
    EFGHI + d0 k^1.5 and its printed d0's difference (he_el1_output.txt), which tests this reader against the rule's."""
    res = s.s2()
    text = open(os.path.join(HERE, "he_el1_output.txt"), encoding="utf-8").read()
    assert "x8    psi S(7) halfx omega 8 N 1066:  Q0 -62.3959980948  Q12 -96.4035896961  T -53.8726206  I1 -212.672208387" in text
    assert "x7    psi S(7) halfx omega 7 N 976:  Q0 -62.3959980204  Q12 -96.401288387  T -53.8429093  I1 -212.640195724" in text
    assert "x8 with EFGHI + d0 k^1.5 (offset removed from k >= 1): I1 -213.128078011, d0 2.756e-6" in text
    assert "x7 with EFGHI + d0 k^1.5 (offset removed from k >= 1): I1 -213.124283547, d0 2.927e-6" in text
    with mp.workdps(40):
        parts = [res[("x7", "x8", p)] for p in s.S2_PARTS]
        for r in parts:
            y9584 = [y for k, y in r["pts"] if abs(k - 9584) < 1][0]
            assert 0.97 < r["d0"] / y9584 < 1.09
        assert abs(mp.fsum(r["EFGHI"] for r in parts) - (mp.mpf("-212.672208387") - mp.mpf("-212.640195724"))) < 2e-9
        assert abs(mp.fsum(r["EFGHI+d"] for r in parts) - (mp.mpf("-213.128078011") - mp.mpf("-213.124283547"))) < 2e-9
        assert abs(mp.fsum(r["d0"] for r in parts) - (mp.mpf("2.756e-6") - mp.mpf("2.927e-6"))) < 1e-9


def test_helium_proxy_on_both_node_sets():
    """After the first push: on two omega 2 builds (r2xa at extra 0 and 1, stored with the 16 nodes and G(12)'s 8 P2
    nodes) the proxy's d0/Delta gap equals G(12)'s to 0.001 in all three parts, the delta psi gap is an offset on the
    window (d0/Delta gap 0.9999; its EFGHI tail per Delta gap on G(12) the unit offset's 1.553e5), the Q gap is 0.73 on
    it, and the proxy's EFGHI tail is 0.878 of G(12)'s."""
    res = s.g12_steps()
    assert len(res) == 3
    with mp.workdps(40):
        for (a, b, part), v in res.items():
            assert abs(v["proxy_d0"] - v["g12_d0"]) < 1e-3, part
            assert 0.875 < v["proxy_T"] / v["g12_T"] < 0.881, part
            if part in ("B", "A"):
                assert 0.999 < v["g12_d0"] < 1.001 and abs(v["g12_T"] / mp.mpf("155400") - 1) < 0.002
            else:
                assert 0.72 < v["g12_d0"] < 0.73
