"""W3c run 101: P_ver's ³S part of 2³P through rule HE-E1's tail estimator (helium/checks/w3c/he_2p_ver_s_tail.py;
NOTES.md section 117). Estimates on finite bases; no integral over k for a value, no value of E_L1, no QED number."""
import os
import sys

import mpmath as mp

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_2p_ver_s_tail as st  # noqa: E402

RESIDUAL4 = ("c2:4 r2xa cap+1 cmax2", "c2:4 r2xa extra1 cap+1 cmax2")
DENSITY4 = ("4 r2x", "4 r2xa")
C2STEP4 = ("4 r2xa", "c2:4 r2xa cap+0 cmax2")
CAPSTEP4 = ("c2:4 r2xa cap+0 cmax2", "c2:4 r2xa cap+1 cmax2")


def test_words_and_keys():
    """The words default to the plain chan_for (raise 0, amax 1, cmax 1), and the keys say so."""
    assert st.words_of([]) == (0, 0, 1, 1)
    assert st.words_of(["extra1", "raise=1", "cmax=2"]) == (1, 1, 1, 2)
    assert st.key_of(2, "r2xa") == "S 2 r2xa cap+0 G12"
    assert st.key_of(2, "r2xa", *st.words_of(["extra1", "raise=1", "cmax=2"])) == "S 2 r2xa extra1 cap+1 cmax2 G12"


def test_sizes_omega2():
    """At omega 2 on r2xa the ³S channel has 176 functions on chan_for, 336 with c <= 2 and the cap (raise 1), and one
    extra power adds 30 to both; at the default words chan_for_cap is chan_for in size."""
    assert st.sizes("r2xa", 2) == (176, 176)
    assert st.sizes("r2xa", 2, ["raise=1", "cmax=2"]) == (176, 336)
    assert st.sizes("r2xa", 2, ["extra1", "raise=1", "cmax=2"]) == (206, 366)


def test_stored_steps_match_run_97():
    """The 16-node table gives run 97's ³S steps at omega 4 (he_2p_ver_pe_v.py gapsS, he_2p_ver_pe_v_output.txt: Delta
    c_S and Delta I1 below 1e4 by the trapezoid), a separate reader of the same records."""
    t = st.stored()
    want = {DENSITY4: ("8.4821e-8", "0.075172"), ("4 r2xa", "4 r2xa extra1"): ("7.8463e-7", "0.085479"),
            ("4 r2xa", "4 r2xq"): ("6.2613e-8", "0.012331"), C2STEP4: ("1.3408e-6", "0.15041"),
            CAPSTEP4: ("1.0744e-7", "0.008908"), RESIDUAL4: ("2.6701e-9", "0.0021212")}
    for step, (dg, di) in want.items():
        assert abs(t[step]["dg"] / mp.mpf(dg) - 1) < mp.mpf("1e-4")
        assert abs(t[step]["trap16"] / mp.mpf(di) - 1) < mp.mpf("1e-4")


def test_stored_kinds_omega4():
    """Section 117: at omega 4 on r2xa the extra step on the c <= 2 and cap basis (Delta g 2.67e-9) is of the bottom
    kind, like the density step r2x -> r2xa: K below 1e4 7.9e5 and 8.9e5 per Delta g, Delta Y growing as k^0.39 and
    k^0.37 from 1e4 to 1e5, 23 times more on [1e4, 1e5] than below, and the 16-node proxy of rule HE-E1's estimator
    (EFGHI on (300, 1e4)) 22 and 25 times the part below 1e4; the c = 2 step is flat (K 1.1e5, k^0.007, proxy 13.6) and
    the cap step small and fast (K 8.3e4, k^0.405, 40 times on [1e4, 1e5], proxy 40)."""
    t = st.stored()
    win = ("proxy", (300, 10000), "EFGHI")
    res, den, c2, cap = t[RESIDUAL4], t[DENSITY4], t[C2STEP4], t[CAPSTEP4]
    for s, k_lo, k_hi, g_lo, g_hi, a_lo, a_hi, p_lo, p_hi in (
            (res, "7.8e5", "8.1e5", "0.38", "0.41", "22.5", "24", "21.5", "23.5"),
            (den, "8.7e5", "9.0e5", "0.36", "0.38", "22.5", "24", "24", "26"),
            (c2, "1.1e5", "1.15e5", "0", "0.02", "9", "9.5", "13", "14"),
            (cap, "8.2e4", "8.4e4", "0.39", "0.42", "39", "41", "39", "41")):
        k = s["trap16"] / s["dg"]
        assert mp.mpf(k_lo) < k < mp.mpf(k_hi)
        assert mp.mpf(g_lo) < s["growth"] < mp.mpf(g_hi)
        assert mp.mpf(a_lo) < s["above"] / s["trap16"] < mp.mpf(a_hi)
        assert mp.mpf(p_lo) < s[win] / s["trap16"] < mp.mpf(p_hi)
    # with the tail the residual extra step is about 0.05 in the integral, against 0.0021 below 1e4 alone
    assert mp.mpf("0.045") < res["trap16"] + res[win] < mp.mpf("0.055")


PLAIN2, EXTRA2 = "S 2 r2xa cap+0 G12", "S 2 r2xa extra1 cap+0 G12"
C2CAP2, C2CAPX2 = "S 2 r2xa cap+1 cmax2 G12", "S 2 r2xa extra1 cap+1 cmax2 G12"


def _records():
    import json
    return json.load(open(st.OUT))


def test_omega2_builds_match_stored_and_gaps():
    """The four omega 2 builds on G(12) (run 101): on chan_for they equal the stored 16-node records "2 r2xa" and "2 r2xa
    extra1" (he_2p_ver_lnk_rows.json) in c_S to every digit and in Y_S at the 16 nodes exactly; the ³S gaps are positive
    and fall from 1.24e-3 (chan_for) to 1.61e-5 (c <= 2, the cap and one extra power)."""
    import json
    allr, plain = _records(), json.load(open(st.vl.OUT))
    for mine, old in ((PLAIN2, "2 r2xa"), (EXTRA2, "2 r2xa extra1")):
        r, s = allr[mine], plain[old]
        assert r["c_L"]["S"] == s["c_L"]["S"] and r["k0"] == s["k0"]
        sk = {e["k"]: e["S"] for e in s["rows"]}
        common = [e for e in r["rows"] if e["k"] in sk]
        assert len(common) == 16 and all(e["S"] == sk[e["k"]] for e in common)
        assert len(r["rows"]) == 52
    g = st.gaps(2)
    assert [g[k][0] for k in (PLAIN2, EXTRA2, C2CAP2, C2CAPX2)] == [176, 206, 336, 366]
    vals = [g[k][1] for k in (PLAIN2, EXTRA2, C2CAP2, C2CAPX2)]
    assert all(v > 0 for v in vals) and all(a > b for a, b in zip(vals, vals[1:]))
    assert abs(vals[0] - mp.mpf("1.2427e-3")) < mp.mpf("1e-7") and abs(vals[3] - mp.mpf("1.6068e-5")) < mp.mpf("1e-9")


def test_omega2_steps_on_g12():
    """Section 117: at omega 2 on G(12), G(12)'s fitted tail (EFGHI on (300, 1e4)) is 1.15 and 1.16 times the 16-node
    proxy's for the plain extra step and for the extra step on the c <= 2 and cap basis (³Pᵉ: 1.06 to 1.18); that step
    has K 2.5e5 below 1e4, Delta Y growing as k^0.33, 20 times more on [1e4, 1e5] than below, and a total 24.7 times
    the part below 1e4; the c <= 2 and cap step at omega 2 moves I1 below 1e4 the other way from its tail (K -2.9e4,
    tail +8.5e5 per Delta g)."""
    t = st.steps(2)
    win = (300, 10000)
    x = t[("r2xa cap+0", "r2xa extra1 cap+0")]
    c = t[("r2xa cap+0", "r2xa cap+1 cmax2")]
    r = t[st.RESIDUAL2]
    assert mp.mpf("5.85e4") < x["g12"] / x["dg"] < mp.mpf("5.95e4")
    assert mp.mpf("1.13") < x[("g12", win, "EFGHI")] / x[("proxy", win, "EFGHI")] < mp.mpf("1.17")
    assert mp.mpf("1.14") < r[("g12", win, "EFGHI")] / r[("proxy", win, "EFGHI")] < mp.mpf("1.18")
    assert mp.mpf("2.50e5") < r["g12"] / r["dg"] < mp.mpf("2.55e5") and mp.mpf("0.32") < r["growth"] < mp.mpf("0.34")
    assert mp.mpf("19.5") < r["above"] / r["g12"] < mp.mpf("20.5")
    assert mp.mpf("24") < (r["g12"] + r[("g12", win, "EFGHI")]) / r["g12"] < mp.mpf("25.5")
    assert c["g12"] < 0 < c[("g12", win, "EFGHI")]
    assert mp.mpf("-3.0e4") < c["g12"] / c["dg"] < mp.mpf("-2.85e4")
    assert mp.mpf("8.3e5") < c[("g12", win, "EFGHI")] / c["dg"] < mp.mpf("8.7e5")


def test_residual_of_rule_basis():
    """Section 117: what section 111's ³S basis at omega 4 on r2xa leaves with the tail, by the extra step's own K_total
    with the omega 2 correction: about 0.08 at extra 0 and 0.02 at extra 1 (EFGHI on (300, 1e4)); over the three forms
    and windows at most 0.104 and 0.028, and at most 0.145 and 0.039 by the largest K_total of the stored omega 4 steps."""
    r = st.residual()
    ga, gb = (r[(n, "gap")] for n in st.RULE4)
    assert abs(ga - mp.mpf("3.636e-9")) < mp.mpf("1e-12") and abs(gb - mp.mpf("9.657e-10")) < mp.mpf("1e-13")
    kp, ratio, kc = r[((300, 10000), "EFGHI")]
    assert mp.mpf("0.075") < ga * kc < mp.mpf("0.081") and mp.mpf("0.019") < gb * kc < mp.mpf("0.022")
    corrected = [r[(w, f)][2] for w in st.pt.WINDOWS for f in st.pt.FORMS]
    assert max(corrected) * ga < mp.mpf("0.105") and max(corrected) * gb < mp.mpf("0.028")
    bounds = [r[("bound", w, f)] for w in st.pt.WINDOWS for f in st.pt.FORMS]
    assert mp.mpf("0.14") < max(bounds) * ga < mp.mpf("0.15") and mp.mpf("0.038") < max(bounds) * gb < mp.mpf("0.040")


def test_shape_against_pe_bottom():
    """Section 117: per unit gap, the extra step on section 111's ³S basis at omega 4 has ³Pᵉ's bottom-kind shape in k:
    its Delta Y/Delta g is 0.74 to 0.60 of that of ³Pᵉ's step r2xa -> set:5,3/5@4 at every node from k = 100 to 1e5 (the
    density step 0.58 to 0.89); the c = 2 step's ratio falls steadily, sevenfold from k = 500 to 1e5, and the cap step's
    changes sign."""
    sh = st.shape()
    hi = {ab: [v for k, v in pts if mp.mpf(k) >= 100] for ab, pts in sh.items()}
    res, den = hi[RESIDUAL4], hi[DENSITY4]
    assert mp.mpf("0.59") < min(res) and max(res) < mp.mpf("0.75")
    assert mp.mpf("0.57") < min(den) and max(den) < mp.mpf("0.90")
    c2, cap = hi[C2STEP4], hi[CAPSTEP4]
    assert c2[3] / c2[-1] > 6 and all(a > b for a, b in zip(c2[3:], c2[4:]))   # from k = 500 on
    assert min(cap) < 0 < max(cap)


def test_omega4_rule_basis_on_g12():
    """Section 117: section 111's ³S basis at omega 4 on r2xa built on G(12) at extra 0 and 1 (790 and 842 functions):
    both records equal the stored 16-node records in c_S and in Y_S at the 16 nodes exactly; their step has K 8.0e5 below
    1e4 by G(12) (0.8 % above the trapezoid), G(12)'s EFGHI tail on (300, 1e4) 1.17 times the proxy's, a total of
    2.16e7 per Delta g (27 times below), so the basis leaves 0.079 at extra 0 and 0.021 at extra 1 with that form, and
    0.005 to 0.028 at extra 1 over the three forms and windows (the omega 2-corrected proxy gave 0.0207)."""
    import json
    allr, c2 = _records(), json.load(open(st.C2_OUT))
    for mine, old in (("S 4 r2xa cap+1 cmax2 G12", "4 r2xa cap+1 cmax2"),
                      ("S 4 r2xa extra1 cap+1 cmax2 G12", "4 r2xa extra1 cap+1 cmax2")):
        r, s = allr[mine], c2[old]
        assert r["c_L"]["S"] == s["c_L"]["S"] and r["k0"] == s["k0"] and r["sizes"] == s["sizes"]
        sk = {e["k"]: e["S"] for e in s["rows"]}
        common = [e for e in r["rows"] if e["k"] in sk]
        assert len(common) == 16 and all(e["S"] == sk[e["k"]] for e in common) and len(r["rows"]) == 52
    t = st.steps(4, st.STEPS4)[st.STEPS4[0]]
    win = (300, 10000)
    assert abs(t["g12"] / t["trap16"] - 1) < mp.mpf("0.01") and mp.mpf("7.95e5") < t["g12"] / t["dg"] < mp.mpf("8.05e5")
    assert mp.mpf("1.15") < t[("g12", win, "EFGHI")] / t[("proxy", win, "EFGHI")] < mp.mpf("1.19")
    tot = (t["g12"] + t[("g12", win, "EFGHI")]) / t["dg"]
    assert mp.mpf("2.14e7") < tot < mp.mpf("2.19e7") and mp.mpf("26.5") < tot / (t["g12"] / t["dg"]) < mp.mpf("27.5")
    r = st.residual()
    ga, gb = (r[(n, "gap")] for n in st.RULE4)
    assert mp.mpf("0.077") < ga * r[("g12 4", win, "EFGHI")] < mp.mpf("0.080")
    assert mp.mpf("0.0205") < gb * r[("g12 4", win, "EFGHI")] < mp.mpf("0.0213")
    terms = [gb * r[("g12 4", w, f)] for w in st.pt.WINDOWS for f in st.pt.FORMS]
    assert mp.mpf("0.005") < min(terms) and max(terms) < mp.mpf("0.028")
    assert abs(r[(win, "EFGHI")][2] / r[("g12 4", win, "EFGHI")] - 1) < mp.mpf("0.02")


def test_omega4_second_extra_step():
    """Section 117, after the first push: on section 111's basis at omega 4 the second extra power (907 functions) takes
    5.8e-10 of the 9.66e-10 left and is of the bottom kind too (K 5.5e5 below 1e4 by G(12), Delta Y growing as k^0.42, 25
    times more on [1e4, 1e5] than below, A 27.8 with EFGHI on (300, 1e4)): 0.0088 with the tail; what it leaves, 3.85e-10
    times that step's K_total, is 0.006 with that form and 0.0014 to 0.008 over the forms and windows."""
    t = st.steps(4, st.STEPS4)[st.STEPS4[1]]
    win = (300, 10000)
    assert abs(t["dg"] - mp.mpf("5.8063e-10")) < mp.mpf("1e-14")
    assert mp.mpf("5.4e5") < t["g12"] / t["dg"] < mp.mpf("5.55e5") and mp.mpf("0.40") < t["growth"] < mp.mpf("0.43")
    assert mp.mpf("24") < t["above"] / t["g12"] < mp.mpf("25.5")
    tot = t["g12"] + t[("g12", win, "EFGHI")]
    assert mp.mpf("27") < tot / t["g12"] < mp.mpf("28.5") and mp.mpf("0.0086") < tot < mp.mpf("0.0091")
    d = st.left()[st.STEPS4[1]]
    assert abs(d["gap"] - mp.mpf("3.8511e-10")) < mp.mpf("1e-14")
    assert mp.mpf("0.0057") < d[(win, "EFGHI")] < mp.mpf("0.0060")
    vals = [d[(w, f)] for w in st.pt.WINDOWS for f in st.pt.FORMS]
    assert mp.mpf("0.0014") < min(vals) and max(vals) < mp.mpf("0.0079")
