"""W3c run 91: P_pwf's Q part of 2³P at omega 4 on r2xa split by Q's terms, nuclear -(Z/4)(1/r1 + 1/r2) and e-e
1/(2r), with zero to two extra powers on Phi's own exponent sets (helium/checks/w3c/he_2p_pwf_qsplit.py; NOTES.md
section 107); and the dense build of "4 r2xa extra4" that replaced run 90's gaps-only build of the same basis. Fast: the
stored rows only (no build)."""
import json
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_channels as C  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402
import he_2p_pwf_qsplit as qs  # noqa: E402

pg.install()
SPLIT_TOP = 2


def _split(n):
    return json.load(open(qs.OUT))["4 r2xa" + (f" extra{n}" if n else "")]


def test_split_records_add_up_to_the_stored_q_rows():
    """Each split record (r2xa at extra 0 to 2; the channel sizes as chan_for gives) against the record of the same basis
    in he_2p_pwf_gap_rows.json: T_n + T_e equals the stored T_Q at all five nodes (k = 0, 100, 1e3, 1e4, 1e5) to the
    stored 20 digits, the parts' limits add up to the stored Q limit and their direct values to A1's stored Q part (16
    digits); <Q_n> + <Q_e> = <Q> and the channels' N equals the direct N to the working precision."""
    mp.mp.dps = 30
    for n in range(SPLIT_TOP + 1):
        r = _split(n)
        got = {L: len(b) for L, b in C.chan_for(4, pw.SETS, n, steep=pw.LADDERS["r2xa"]).items()}
        assert r["channels"] == got and (r.get("extra") or 0) == n and bool(r.get("approx")) == (n > 0)
        assert tuple(e["k"] for e in r["rows"]) == qs.KS
        c = qs.against_record(r)
        assert [k for k, _ in c["nodes"]] == list(qs.KS), n
        for k, x in c["nodes"]:
            assert abs(x) < mp.mpf("2e-19"), (n, k, x)
        assert abs(c["limit"]) < mp.mpf("1e-13") and abs(c["direct"]) < mp.mpf("1e-13"), n
        assert abs(mp.mpf(r["<w> sum - <Q>"])) < mp.mpf("1e-40") and abs(mp.mpf(r["N channels - N direct"])) < mp.mpf("1e-35")
        assert r["direct"] == _split(0)["direct"] and r["<w>"] == _split(0)["<w>"]


def test_q_gap_and_slow_steps_are_nuclear():
    """On r2xa the Q part's gap (lim k T - direct) is all in Q's nuclear terms: 2.514e-3, 1.284e-3, 8.02e-4 at extra 0,
    1, 2 (its steps' ratio 0.39), against 1.73e-6, 5.8e-7, 3.1e-7 in the e-e term. In the rows the extra steps of k T at
    k = 1e3 to 1e5 are 97 % to 99 % nuclear: at k = 1e4 the nuclear part moves by -3.417e-5 and then -1.981e-5 (ratio
    0.580; 0.50 to 0.58 at every node), the e-e part by -1.137e-6 and then -2.72e-7 (ratio 0.24), and the two add up to
    run 90's Q steps (-3.531e-5, -2.008e-5). The e-e part's steps follow its gap's from k ~ 1e4 on (0.99 to 1.00; 0.90 to
    0.94 of it at 1e3), as delta psi's do; the nuclear part's are 3 % to 4 % of its gap's, whose change sits beyond the
    grid. So Q's slow convergence in powers is its nuclear terms'."""
    v = qs.steps("r2xa", SPLIT_TOP)
    mp.mp.dps = 30
    for n, gn, ge in ((0, "2.51426e-3", "1.72585e-6"), (1, "1.28447e-3", "5.82006e-7"), (2, "8.02265e-4", "3.07024e-7")):
        assert abs(v["gaps"][n]["nuclear"] - mp.mpf(gn)) < mp.mpf("1e-8") and abs(v["gaps"][n]["e-e"] - mp.mpf(ge)) < mp.mpf("1e-11")
    s1, s2 = v["steps"][1], v["steps"][2]
    assert abs(s1["10000"]["nuclear"] - mp.mpf("-3.4174e-5")) < mp.mpf("1e-9") and abs(s1["10000"]["e-e"] - mp.mpf("-1.1373e-6")) < mp.mpf("1e-10")
    assert abs(s2["10000"]["nuclear"] - mp.mpf("-1.9810e-5")) < mp.mpf("1e-9") and abs(s2["10000"]["e-e"] - mp.mpf("-2.721e-7")) < mp.mpf("1e-10")
    g = json.load(open(pg.OUT))
    for n, st in ((1, s1), (2, s2)):
        full = pg.extra_series("r2xa", n)["steps"][n]["Q"]["k dT at 1e4"]
        assert abs(st["10000"]["nuclear"] + st["10000"]["e-e"] - full) < mp.mpf("1e-18"), n
        for k in ("1000", "10000", "100000"):
            assert mp.mpf("0.96") < st[k]["nuclear"] / (st[k]["nuclear"] + st[k]["e-e"]) < mp.mpf("0.99"), (n, k)
            dge = v["gaps"][n]["e-e"] - v["gaps"][n - 1]["e-e"]
            assert abs(st[k]["e-e"] / dge - 1) < mp.mpf("0.015" if k != "1000" else "0.1"), (n, k)
            dgn = v["gaps"][n]["nuclear"] - v["gaps"][n - 1]["nuclear"]
            assert mp.mpf("0.02") < st[k]["nuclear"] / dgn < mp.mpf("0.05"), (n, k)
    rn = [s2[k]["ratio"]["nuclear"] for k in ("100", "1000", "10000", "100000")]
    re = [s2[k]["ratio"]["e-e"] for k in ("1000", "10000", "100000")]
    assert mp.mpf("0.50") < min(rn) and max(rn) < mp.mpf("0.59") and mp.mpf("0.22") < min(re) and max(re) < mp.mpf("0.25"), (rn, re)
    assert g["4 r2xa extra2"]["channels"] == _split(2)["channels"]


def test_low_step_split_records_add_up():
    """Run 92 (section 108): the split records of r2xq and r2xql at extra1 (the channel sizes as chan_for gives) against
    he_2p_pwf_gap_rows.json's records of the same bases: T_n + T_e equals the stored T_Q at every node both hold (all five
    for r2xq extra1, a dense build there; k = 0 and 1e4 for r2xql extra1, a gaps-only build there) to the stored 20
    digits, and the parts' limits and direct values add up to the stored ones, as on r2xa."""
    mp.mp.dps = 30
    allr = json.load(open(qs.OUT))
    for lad, nodes in (("r2xq", list(qs.KS)), ("r2xql", ["0", "10000"])):
        r = allr[f"4 {lad} extra1"]
        got = {L: len(b) for L, b in C.chan_for(4, pw.SETS, 1, steep=pw.LADDERS[lad]).items()}
        assert r["channels"] == got and r["extra"] == 1 and r["approx"] and "others" not in r, lad
        assert tuple(e["k"] for e in r["rows"]) == qs.KS
        c = qs.against_record(r)
        assert [k for k, _ in c["nodes"]] == nodes, lad
        for k, x in c["nodes"]:
            assert abs(x) < mp.mpf("2e-19"), (lad, k, x)
        assert abs(c["limit"]) < mp.mpf("1e-13") and abs(c["direct"]) < mp.mpf("1e-13"), lad
        assert abs(mp.mpf(r["<w> sum - <Q>"])) < mp.mpf("1e-40") and abs(mp.mpf(r["N channels - N direct"])) < mp.mpf("1e-35")
        assert r["direct"] == _split(0)["direct"] and r["<w>"] == _split(0)["<w>"]


def test_low_step_is_nuclear():
    """Run 92 (section 108): the step below 10 (r2xq -> r2xql, steep pairs 5/4, 5/2 and 5 added) at extra1, by Q's terms.
    The nuclear part carries all of it at every node (shares 1.004 to 1.015; the e-e part moves the other way by 0.4 % to
    1.5 %). At k = 1e4 the nuclear part moves k T by -2.9502e-6 and the e-e part by +4.2448e-8, which add up to run 90's
    full Q step (-2.9078e-6); the nuclear step is 0.046 to 0.086 of the extra step 0 -> 1 on r2xa (k = 100 to 1e5). The
    gaps: nuclear 5.18925e-4 -> 5.05511e-4 (the rows' step at 1e4 is 0.22 of the gap's step), e-e 6.19426e-7 ->
    6.62671e-7 (its rows' step at 1e4 is 0.98 of its gap's step, as for the extra steps)."""
    mp.mp.dps = 30
    v = qs.lowstep(("r2xq", "r2xql"), 1)
    for lad, gn, ge in (("r2xq", "5.18925e-4", "6.19426e-7"), ("r2xql", "5.05511e-4", "6.62671e-7")):
        assert abs(v["gaps"][lad]["nuclear"] - mp.mpf(gn)) < mp.mpf("1e-9"), lad
        assert abs(v["gaps"][lad]["e-e"] - mp.mpf(ge)) < mp.mpf("1e-12"), lad
    st = v["step"]
    assert list(st) == ["100", "1000", "10000", "100000"]
    w = st["10000"]
    assert abs(w["nuclear"] - mp.mpf("-2.9502e-6")) < mp.mpf("1e-10") and abs(w["e-e"] - mp.mpf("4.2448e-8")) < mp.mpf("1e-12")
    assert abs(w["nuclear"] + w["e-e"] - w["full Q step"]) < mp.mpf("1e-17")
    for k, x in st.items():
        assert mp.mpf("1.000") < x["share"] < mp.mpf("1.02"), (k, x["share"])
        r = x["nuclear"] / x["extra step on ref"]["nuclear"]
        assert mp.mpf("0.04") < r < mp.mpf("0.09"), (k, r)
    dgn = v["gaps"]["r2xql"]["nuclear"] - v["gaps"]["r2xq"]["nuclear"]
    dge = v["gaps"]["r2xql"]["e-e"] - v["gaps"]["r2xq"]["e-e"]
    assert mp.mpf("0.21") < w["nuclear"] / dgn < mp.mpf("0.23") and mp.mpf("0.97") < w["e-e"] / dge < mp.mpf("0.99")
