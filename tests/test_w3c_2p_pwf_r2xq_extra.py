"""W3c run 90: P_pwf of 2³P at omega 4 on the second bottom step with one extra power (r2xq extra1, a dense build) and
with four extra powers on r2xa (a gaps-only build, replaced by a dense build of the same basis in run 91); the second
bottom step's overlap with the extra power, and the extra series' tail (helium/checks/w3c/he_2p_pwf_gap.py `overlap` and `tail`; NOTES.md section 106). Fast: the stored
rows only (no build)."""
import json
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_channels as C  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402

pg.install()


def _rec(name):
    return json.load(open(pg.OUT))[f"4 {name}"]


def test_tail_reader_on_the_dense_steps():
    """`tail` on run 89's three dense steps on r2xa (no prediction needed): in I1 over [0, 1e4] the delta psi (B) part's
    steps -0.40075, -0.19955, -0.11038 (factors I1 / (k dT at 1e4) 9 905, 9 810, 9 724; ratios 0.498, 0.553), the Q
    part's -0.34905, -0.19840, -0.12354 (9 885, 9 879, 9 851; 0.568, 0.623), their sum's -0.74981, -0.39795, -0.23392
    (0.531, 0.588); geometric tails after extra3 at the largest ratio -0.1366, -0.2039 and -0.3336; the delta psi (B)
    gap x 1e4 on extra3 0.1971."""
    v = pg.extra_tail("r2xa", 3)
    mp.mp.dps = 30
    want = {"B": (("-0.400755", "-0.199552", "-0.110378"), ("9905.39", "9810.21", "9724.26"), "0.553126", "-0.136622"),
            "Q": (("-0.349053", "-0.198396", "-0.123544"), ("9884.99", "9879.08", "9851.15"), "0.622713", "-0.203909"),
            "sum": (("-0.749808", "-0.397949", "-0.233921"), None, "0.587818", "-0.333598")}
    for key, (steps, fac, r, tail) in want.items():
        w = v["parts"][key]
        for n, x in zip((1, 2, 3), steps):
            assert w["steps"][n]["measured"] and abs(w["steps"][n]["I1"] - mp.mpf(x)) < mp.mpf("2e-6"), (key, n)
        if fac:
            for n, x in zip((1, 2, 3), fac):
                assert abs(w["factors"][n] - mp.mpf(x)) < mp.mpf("0.02"), (key, n)
        assert abs(w["r max"] - mp.mpf(r)) < mp.mpf("2e-6") and abs(w["tail"] - mp.mpf(tail)) < mp.mpf("2e-6"), key
        assert abs(w["r max"] - max(w["ratios"].values())) < mp.mpf("1e-25")
        assert abs(w["tail"] - w["steps"][3]["I1"] * w["r max"] / (1 - w["r max"])) < mp.mpf("1e-25")
    assert abs(v["guard B"] - mp.mpf("0.197096")) < mp.mpf("2e-6")


def test_overlap_reader_factors_on_r2x_r2xa():
    """`overlap`'s run 90 fields on run 89's r2x -> r2xa records: each step's I1 over [0, 1e4] over its k dT at k = 1e4
    (delta psi (B): density step 10 400 at extra 0 and 10 395 at extra1, extra step 10 254 on r2x and 9 905 on r2xa;
    Q: 9 912, 9 544, 9 988, 9 885), and the density step at extra1 per node, which is the difference of the extra steps
    (d1 = e1 + d0 - e0 at every node)."""
    v = pg.overlap("r2x", "r2xa", 1)
    mp.mp.dps = 30
    for key, want in (("B", {"d0": "10400.2", "d1": "10394.6", "e0": "10253.8", "e1": "9905.39"}),
                      ("Q", {"d0": "9912.11", "d1": "9544.10", "e0": "9988.02", "e1": "9884.99"})):
        w = v["parts"][key]
        for lab, x in want.items():
            assert abs(w["integral"][lab] / w["k dT at 1e4"][lab] - mp.mpf(x)) < mp.mpf("0.1"), (key, lab)
        d1 = dict(w["nodes d1"])
        assert len(d1) == 14
        for k, d0, e0, e1 in w["nodes"]:
            assert abs(d1[k] - (e1 + d0 - e0)) < mp.mpf("1e-20"), (key, k)


def test_extra4_on_r2xa():
    """The build "4 r2xa extra4" (795, 644 and 1 717 functions, as chan_for gives; same Phi and delta psi as r2xa): the
    delta psi (B) gap 1.3003e-5 (its step 0.588 of the step before, after 0.505 and 0.559), the Q gap 5.327e-4, and the
    Q rows' step at k = 1e4 -8.13e-6 (0.649 of the step before, after 0.569 and 0.624). Run 90 built it at k = 0 and 1e4
    only, and `tail` predicted the step's I1 over [0, 1e4] by extra3's factors as -0.0648 (delta psi (B)) and -0.0801
    (Q). Run 91 (NOTES.md section 107) replaced it by a dense build of the same basis (equal at k = 0 and 1e4 in every
    stored field), which measures -0.06415 and -0.07972: the prediction was 0.97 % and 0.49 % too large, and the factors
    I1 / (k dT at 1e4) fall slowly with N (delta psi 9 905, 9 810, 9 724, 9 630; Q 9 885, 9 879, 9 851, 9 803). The
    summed steps' ratios grow 0.531, 0.588, 0.615, and a geometric tail after extra4 at 0.615 is -0.230 (delta psi (B)
    -0.089 at 0.581, Q -0.145 at 0.645)."""
    mp.mp.dps = 30
    got = {L: len(b) for L, b in C.chan_for(4, pw.SETS, 4, steep=pw.LADDERS["r2xa"]).items()}
    assert got == {"S": 795, "Pe": 644, "De": 1717}
    r, r0 = _rec("r2xa extra4"), _rec("r2xa")
    assert r["extra"] == 4 and r["approx"] is True and r["ladder"] == "r2xa" and r["channels"] == got
    assert tuple(e["k"] for e in r["rows"]) == pg.KS_DENSE
    rk = {e["k"]: e for e in r["rows"]}      # run 90's gaps-only rows, which the dense build reproduces digit for digit
    assert {f: rk["10000"][f] for f in ("B", "A", "Q")} == {"B": "-0.0016011223897556317331",
                                                           "A": "-0.0016009939159006557252",
                                                           "Q": "-0.0015044714361226316978"}
    assert r["A1 direct"] == r0["A1 direct"] and r["E2"] == r0["E2"] and r["N_dpsi"] == 238
    (chk,) = [e["(a)"] for e in r["rows"] if "(a)" in e]
    assert all(abs(float(x)) < 1e-60 for x in chk.values()), chk
    s = pg.extra_series("r2xa", 4)
    assert s["dense"] == {0: True, 1: True, 2: True, 3: True, 4: True}
    assert abs(s["gaps"][4]["B"] - mp.mpf("1.30030e-5")) < mp.mpf("1e-10")
    assert abs(s["gaps"][4]["Q"] - mp.mpf("5.32683e-4")) < mp.mpf("1e-9")
    st = s["steps"][4]
    assert mp.mpf("0.587") < st["B"]["gap ratio"] < mp.mpf("0.589")
    q = [s["steps"][n]["Q"]["k dT at 1e4"] for n in (3, 4)]
    assert abs(q[1] - mp.mpf("-8.13271e-6")) < mp.mpf("1e-11") and mp.mpf("0.648") < q[1] / q[0] < mp.mpf("0.649")
    v3, v = pg.extra_tail("r2xa", 3), pg.extra_tail("r2xa", 4)
    for key, pred, i4, f4, ratios, tail in (
            ("B", "-0.0647803", "-0.0641514", "9629.85", ("0.497941", "0.553126", "0.581200"), "-0.0890275"),
            ("Q", "-0.0801166", "-0.0797229", "9802.74", ("0.568384", "0.622713", "0.645300"), "-0.145039")):
        w = v["parts"][key]
        x = w["steps"][4]
        assert abs(v3["parts"][key]["factors"][3] * st[key]["k dT at 1e4"] - mp.mpf(pred)) < mp.mpf("1e-7"), key
        assert x["measured"] and abs(x["I1"] - mp.mpf(i4)) < mp.mpf("1e-7") and abs(x["I1"] - st[key]["integral"]) < mp.mpf("1e-25")
        assert abs(w["factors"][4] - mp.mpf(f4)) < mp.mpf("0.01") and w["factors"][4] < w["factors"][3] < w["factors"][2]
        for n, want in zip((2, 3, 4), ratios):
            assert abs(w["ratios"][n] - mp.mpf(want)) < mp.mpf("2e-6"), (key, n)
        assert abs(w["tail"] - mp.mpf(tail)) < mp.mpf("2e-6"), key
    w = v["parts"]["sum"]
    assert abs(w["steps"][4]["I1"] - mp.mpf("-0.143874")) < mp.mpf("2e-6") and w["steps"][4]["measured"]
    assert abs(w["r max"] - mp.mpf("0.615054")) < mp.mpf("2e-6") and abs(w["tail"] - mp.mpf("-0.229877")) < mp.mpf("2e-6")
    assert abs(w["total"] - mp.mpf("-1.525553")) < mp.mpf("2e-6") and abs(v["guard B"] - mp.mpf("0.130030")) < mp.mpf("2e-6")


def test_ver_s_extra2_on_r2xa():
    """P_ver's ³S part at omega 4 on r2xa with two extra powers ("4 r2xa extra2", 619 functions as chan_for gives, the
    same Phi; he_2p_ver_pe `series`): in I1 over [0, 1e4] the step extra1 -> 2 is +0.03747, 0.438 of the step extra0 ->
    1 (+0.08548), faster than P_pwf's 0.53; per node from k = 500 to 1e5 it is 0.36 to 0.47 of the step before. c_L rises
    with each power, as a projection's norm must."""
    import he_2p_ver_lnk as vl
    import he_2p_ver_pe as pe
    mp.mp.dps = 30
    got = {L: len(b) for L, b in C.chan_for(4, pw.SETS, 2, steep=pw.LADDERS["r2xa"]).items()}
    v = pe.extra_series(4, "r2xa", 2, "S")
    assert v["sizes"] == {0: 502, 1: 554, 2: got["S"]} and got["S"] == 619
    assert v["c_L"][0] < v["c_L"][1] < v["c_L"][2]
    assert abs(v["steps"][1]["integral"] - mp.mpf("0.0854792")) < mp.mpf("1e-6")
    assert abs(v["steps"][2]["integral"] - mp.mpf("0.0374695")) < mp.mpf("1e-6")
    assert mp.mpf("0.438") < v["steps"][2]["ratio"] < mp.mpf("0.439")
    nr = [r for k, r in v["steps"][2]["node ratios"] if k >= 500]
    assert len(nr) == 10 and mp.mpf("0.36") < min(nr) and max(nr) < mp.mpf("0.47"), nr
    r = json.load(open(vl.OUT))["4 r2xa extra2"]
    assert r["extra"] == 2 and r["S approx"] is True and r["E"] == json.load(open(vl.OUT))["4 r2xa"]["E"]


def test_r2xq_extra1_record():
    """The dense build "4 r2xq extra1" (he_2p_pk_approx.Channels; 698, 618 and 1 774 functions, as chan_for gives): the
    dense k nodes, Phi and delta psi as on r2xq (A1's direct parts and E2 equal), check (a) at k = 1 to 1e-60, and the
    delta psi (B) gap 4.957e-5 (5.150e-5 on r2xa extra1)."""
    got = {L: len(b) for L, b in C.chan_for(4, pw.SETS, 1, steep=pw.LADDERS["r2xq"]).items()}
    assert got == {"S": 698, "Pe": 618, "De": 1774}
    r, r0 = _rec("r2xq extra1"), _rec("r2xq")
    assert r["extra"] == 1 and r["approx"] is True and r["ladder"] == "r2xq" and r["channels"] == got
    assert tuple(e["k"] for e in r["rows"]) == pg.KS_DENSE
    assert r["A1 direct"] == r0["A1 direct"] and r["E2"] == r0["E2"] and r["N_dpsi"] == 238
    (chk,) = [e["(a)"] for e in r["rows"] if "(a)" in e]
    assert all(abs(float(v)) < 1e-60 for v in chk.values()), chk
    mp.mp.dps = 30
    assert abs(pg.gaps(r)["B"] - mp.mpf("4.95677e-5")) < mp.mpf("1e-10")


def test_second_bottom_step_at_extra1():
    """The second bottom step r2xa -> r2xq after one extra power: in I1 over [0, 1e4] delta psi (B) -0.01881 (-0.05831
    at extra 0: an overlap of 0.68 of the density step) and Q -0.02658 (-0.04788: 0.44), together -0.0454, 0.43 of the
    step at extra 0 (-0.1062); the extra step is -0.3613 and -0.3278 on r2xq (-0.4008 and -0.3491 on r2xa), 0.84 to 0.91
    (delta psi) and 0.88 to 0.95 (Q) of it at every node from k = 100 to 1e5. Each step's I1 is 8 927 (the Q part's step at
    extra 0) to 10 171 times its k dT at k = 1e4."""
    v = pg.overlap("r2xa", "r2xq", 1)
    mp.mp.dps = 30
    for key, want, lo, hi in (("B", {"d0": "-0.0583139", "d1": "-0.0188127", "e0": "-0.400755", "e1": "-0.361254",
                                     "both": "-0.419568"}, "0.677", "0.678"),
                              ("Q", {"d0": "-0.0478802", "d1": "-0.0265830", "e0": "-0.349054", "e1": "-0.327756",
                                     "both": "-0.375637"}, "0.444", "0.445")):
        w = v["parts"][key]
        for lab, x in want.items():
            assert abs(w["integral"][lab] - mp.mpf(x)) < mp.mpf("1e-6"), (key, lab, w["integral"][lab])
        assert abs(w["closure"]) < mp.mpf("1e-20") and mp.mpf(lo) < w["overlap / d0"] < mp.mpf(hi), key
        for lab, y in w["k dT at 1e4"].items():
            assert mp.mpf(8920) < w["integral"][lab] / y < mp.mpf(10180), (key, lab)
    for key, lo, hi in (("B", "0.84", "0.91"), ("Q", "0.88", "0.95")):
        rat = [e1 / e0 for k, d, e0, e1 in v["parts"][key]["nodes"] if k >= 100]
        assert len(rat) == 13 and mp.mpf(lo) < min(rat) and max(rat) < mp.mpf(hi), (key, rat)
    d0 = v["parts"]["B"]["integral"]["d0"] + v["parts"]["Q"]["integral"]["d0"]
    d1 = v["parts"]["B"]["integral"]["d1"] + v["parts"]["Q"]["integral"]["d1"]
    assert abs(d1 - mp.mpf("-0.0453957")) < mp.mpf("1e-6") and mp.mpf("0.427") < d1 / d0 < mp.mpf("0.428")


def test_extra5_gaps_only_on_r2xa():
    """The gaps-only build "4 r2xa extra5" (909, 729 and 1 907 functions; same Phi and delta psi): the delta psi (B) gap
    8.885e-6, its steps' ratios 0.504, 0.559, 0.588, 0.614 and the Q rows' steps at k = 1e4 0.569, 0.624, 0.648, 0.687:
    both still grow. Predicted by the last dense step's factors (extra4's since run 91's dense build; run 90 used
    extra3's and got -0.0397, -0.0550 and -0.0947), the step's I1 over [0, 1e4] is -0.0393 (delta psi (B)) and -0.0547
    (Q), -0.0940 together (0.653 of the step before); the five steps add up to -1.620, a geometric tail after extra5 at
    0.653 is -0.177, and the delta psi (B) gap x 1e4 on extra5 is 0.0888."""
    mp.mp.dps = 30
    got = {L: len(b) for L, b in C.chan_for(4, pw.SETS, 5, steep=pw.LADDERS["r2xa"]).items()}
    assert got == {"S": 909, "Pe": 729, "De": 1907}
    r, r0 = _rec("r2xa extra5"), _rec("r2xa")
    assert r["extra"] == 5 and r["approx"] is True and r["channels"] == got and tuple(e["k"] for e in r["rows"]) == pg.KS_GAP
    assert r["A1 direct"] == r0["A1 direct"] and r["E2"] == r0["E2"]
    s = pg.extra_series("r2xa", 5)
    assert abs(s["gaps"][5]["B"] - mp.mpf("8.88481e-6")) < mp.mpf("1e-11")
    for key, want in (("B", ("0.504488", "0.559191", "0.588289", "0.614061")),):
        for n, x in zip((2, 3, 4, 5), want):
            assert abs(s["steps"][n][key]["gap ratio"] - mp.mpf(x)) < mp.mpf("2e-6"), (key, n)
    q = [s["steps"][n]["Q"]["k dT at 1e4"] for n in (1, 2, 3, 4, 5)]
    rq = [q[i + 1] / q[i] for i in range(4)]
    assert all(rq[i] < rq[i + 1] for i in range(3)) and abs(rq[3] - mp.mpf("0.686502")) < mp.mpf("2e-6"), rq
    v = pg.extra_tail("r2xa", 5)
    w = v["parts"]
    assert abs(w["B"]["steps"][5]["I1"] - mp.mpf("-0.0392831")) < mp.mpf("1e-7")
    assert abs(w["Q"]["steps"][5]["I1"] - mp.mpf("-0.0547299")) < mp.mpf("1e-7")
    assert abs(w["sum"]["steps"][5]["I1"] - mp.mpf("-0.0940130")) < mp.mpf("1e-7")
    assert abs(w["sum"]["ratios"][5] - mp.mpf("0.653439")) < mp.mpf("1e-5") and abs(w["sum"]["r max"] - w["sum"]["ratios"][5]) < mp.mpf("1e-25")
    assert abs(w["sum"]["total"] - mp.mpf("-1.619566")) < mp.mpf("2e-6") and abs(w["sum"]["tail"] - mp.mpf("-0.177261")) < mp.mpf("2e-6")
    assert abs(v["guard B"] - mp.mpf("0.0888481")) < mp.mpf("1e-6")


def test_power_law_tail_after_extra5():
    """`tail`'s second model, a power law C n^-p through the last two steps (for ratios that still grow): after extra5,
    p 2.198 (delta psi (B)), 1.686 (Q) and 1.907 (sum), next ratios 0.670, 0.735 and 0.706, tails -0.146, -0.373 and
    -0.474 (run 90, with extra4 predicted: -0.147, -0.375, -0.477), against the geometric -0.062, -0.120 and -0.177.
    After extra3 the same model gave p 1.46, 1.17 and 1.31 and
    tails -0.67, -2.15 and -2.15: p grows with N, so the steps fall faster than a power law. The delta psi (B) power-law tail exceeds that part's
    gap x 1e4 (0.089), which bounds it if its rows keep following its gap to zero. Check: the tail is s_N times
    the sum over n > N of (N/n)^p, by a partial sum and an Euler-Maclaurin remainder."""
    v = pg.extra_tail("r2xa", 5)
    mp.mp.dps = 30
    for key, p, nr, tail in (("B", "2.197915", "0.669833", "-0.145749"), ("Q", "1.685672", "0.735405", "-0.373260"),
                             ("sum", "1.906874", "0.706336", "-0.474295")):
        w = v["parts"][key]
        assert abs(w["power p"] - mp.mpf(p)) < mp.mpf("1e-4") and abs(w["power next ratio"] - mp.mpf(nr)) < mp.mpf("1e-5")
        assert abs(w["power tail"] - mp.mpf(tail)) < mp.mpf("1e-5"), (key, w["power tail"])
        q, m = w["power p"], 4000      # the partial sum to m and an Euler-Maclaurin remainder (mp.nsum is less exact)
        f = (lambda x: (mp.mpf(5) / x) ** q)
        direct = w["steps"][5]["I1"] * (mp.fsum(f(n) for n in range(6, m)) + mp.mpf(5) ** q * mp.mpf(m) ** (1 - q) / (q - 1)
                                        + f(m) / 2 + q * f(m) / m / 12)
        assert abs(direct - w["power tail"]) < mp.mpf("1e-9"), key
    assert -v["parts"]["B"]["power tail"] > v["guard B"] > -v["parts"]["B"]["tail"]
    v3 = pg.extra_tail("r2xa", 3)
    for key, p in (("B", "1.460471"), ("Q", "1.168214"), ("sum", "1.31044")):
        assert abs(v3["parts"][key]["power p"] - mp.mpf(p)) < mp.mpf("1e-5") and v3["parts"][key]["power p"] < v["parts"][key]["power p"]


def test_ver_s_below_10_at_omega_4():
    """P_ver's ³S part at omega 4 on r2xql (r2xq plus 5/4, 5/2 and 5; 718 functions, as chan_for gives; same Phi): the
    step r2xq -> r2xql moves it by +0.01251 in I1 over [0, 1e4], about the second bottom step r2xa -> r2xq (+0.01233;
    ratio 1.015), against +25.1 at omega 2 (run 87). So below 10 the ³S part is small at omega 4."""
    import he_2p_ver_lnk as vl
    import he_2p_ver_pe as pe
    mp.mp.dps = 30
    got = {L: len(b) for L, b in C.chan_for(4, pw.SETS, 0, steep=pw.LADDERS["r2xql"]).items()}
    allr = json.load(open(vl.OUT))
    r, rq = allr["4 r2xql"], allr["4 r2xq"]
    assert r["sizes"] == {"S": got["S"]} and got["S"] == 718 and r["S approx"] is True and not r.get("extra")
    assert r["E"] == rq["E"] and r["<P^2>"] == rq["<P^2>"]
    _, i1, i2 = pe.second(4, "r2xql", "r2xq", "r2xa", "S")
    assert abs(i1 - mp.mpf("0.0123309")) < mp.mpf("1e-6") and abs(i2 - mp.mpf("0.0125104")) < mp.mpf("1e-6")
    assert mp.mpf("1.01") < i2 / i1 < mp.mpf("1.02")


def test_extra6_falls_between_the_two_tail_models():
    """The gaps-only build "4 r2xa extra6" (1 042, 831 and 2 135 functions): the delta psi (B) gap 6.284e-6 (its step
    0.632 of the step before), the Q rows' step at k = 1e4 0.702 of the step before. The summed step's ratio 0.672 lies
    0.35 of the way from the geometric model's prediction after extra5 (0.653) to the power law's (0.706), and the same
    holds for each part (0.30 delta psi, 0.33 Q); so after extra5 the rest lay between the two tails (-0.177 and
    -0.474): step 6 plus either model's tail after extra6 gives -0.193 or -0.354. After extra6: six steps add up to
    -1.683, the tails are -0.129 (geometric, at 0.672) and -0.291 (power law, p 2.18), and the delta psi (B) gap x 1e4,
    0.0628, again lies between that part's two tails (-0.0420, -0.0848). (Run 91: the numbers after extra4's dense build,
    which moved run 90's -0.178, -0.477, -0.194, -0.357, -1.685, -0.130, -0.293, -0.0424 and -0.0857 by up to 0.8 %.)"""
    mp.mp.dps = 30
    got = {L: len(b) for L, b in C.chan_for(4, pw.SETS, 6, steep=pw.LADDERS["r2xa"]).items()}
    assert got == {"S": 1042, "Pe": 831, "De": 2135}
    r, r0 = _rec("r2xa extra6"), _rec("r2xa")
    assert r["extra"] == 6 and r["approx"] is True and r["channels"] == got and tuple(e["k"] for e in r["rows"]) == pg.KS_GAP
    assert r["A1 direct"] == r0["A1 direct"] and r["E2"] == r0["E2"]
    s = pg.extra_series("r2xa", 6)
    assert abs(s["gaps"][6]["B"] - mp.mpf("6.28401e-6")) < mp.mpf("1e-11")
    assert mp.mpf("0.631") < s["steps"][6]["B"]["gap ratio"] < mp.mpf("0.632")
    v5, v6 = pg.extra_tail("r2xa", 5), pg.extra_tail("r2xa", 6)
    for key, frac in (("B", "0.296"), ("Q", "0.326"), ("sum", "0.349")):
        a, b = v5["parts"][key], v6["parts"][key]
        f = (b["ratios"][6] - a["r max"]) / (a["power next ratio"] - a["r max"])
        assert abs(f - mp.mpf(frac)) < mp.mpf("1e-3"), (key, f)
        rest_geo, rest_pow = b["steps"][6]["I1"] + b["tail"], b["steps"][6]["I1"] + b["power tail"]
        assert -a["power tail"] > -rest_pow > -rest_geo > -a["tail"], key
    w = v6["parts"]["sum"]
    assert abs(w["ratios"][6] - mp.mpf("0.671895")) < mp.mpf("2e-6") and abs(w["total"] - mp.mpf("-1.682733")) < mp.mpf("2e-6")
    assert abs(w["tail"] - mp.mpf("-0.129353")) < mp.mpf("2e-6") and abs(w["power tail"] - mp.mpf("-0.291218")) < mp.mpf("1e-5")
    b = v6["parts"]["B"]
    assert abs(v6["guard B"] - mp.mpf("0.0628401")) < mp.mpf("1e-6") and -b["power tail"] > v6["guard B"] > -b["tail"]


def test_below_10_step_at_extra1():
    """The gaps-only build "4 r2xql extra1" (770, 690 and 1 990 functions): the step below 10, r2xq -> r2xql, shrinks
    only to 0.72 (delta psi (B), k dT at 1e4) and 0.84 (Q) of its size at extra 0 with one extra power, so by extra 0's
    factors (9 693 and 9 663) it moves P_pwf by about -0.019 1 and -0.028 1 in I1 below 1e4 (at extra 0 -0.026 4 and
    -0.033 3), -0.047 together, about the second bottom step at extra1 (-0.045). And the extra step on r2xql is 0.98
    of that on r2xq at k = 1e4 for both parts. So the steep pairs below 10 and the extra power fix different errors."""
    mp.mp.dps = 30
    got = {L: len(b) for L, b in C.chan_for(4, pw.SETS, 1, steep=pw.LADDERS["r2xql"]).items()}
    assert got == {"S": 770, "Pe": 690, "De": 1990}
    r = _rec("r2xql extra1")
    assert r["extra"] == 1 and r["approx"] is True and r["channels"] == got and tuple(e["k"] for e in r["rows"]) == pg.KS_GAP
    v = pg.low_extra(1)
    for key, d0, ratio, d1 in (("B", "-0.0264117", "0.7231", "-0.0190978"), ("Q", "-0.0333451", "0.8426", "-0.0280969")):
        w = v["parts"][key]
        assert abs(w["d0"] - mp.mpf(d0)) < mp.mpf("1e-6") and abs(w["d1 predicted"] - mp.mpf(d1)) < mp.mpf("1e-6"), key
        assert abs(w["k dT d1"] / w["k dT d0"] - mp.mpf(ratio)) < mp.mpf("1e-4"), key
    tot = v["parts"]["B"]["d1 predicted"] + v["parts"]["Q"]["d1 predicted"]
    assert mp.mpf("-0.048") < tot < mp.mpf("-0.046")
    e = pg.extra_gaps(("r2xq", "r2xql"), 1)
    for key in ("B", "Q"):
        yq, yl = (dict(e[name]["rows"][key])[mp.mpf(10000)] for name in ("r2xq", "r2xql"))
        assert mp.mpf("0.97") < yl / yq < mp.mpf("0.99"), (key, yl / yq)
