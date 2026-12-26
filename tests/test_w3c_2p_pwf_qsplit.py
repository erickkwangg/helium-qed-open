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
