"""W3c run 92: P_pwf of 2³P at omega 4 on r2xa with the channels' steep pairs (kappa, o) also given Phi's third
exponent, o in 3/5, 2 and 5/2 (chan_for's default 3/5 and 2; Phi's own sets are (3/5, 2) and (5/2, 5/2)), with zero and
one extra power on Phi's own exponent sets (helium/checks/w3c/he_2p_pwf_gap.py `otherstep`; NOTES.md section 108).
Fast: the stored rows only (no build)."""
import json
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_channels as C  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402

pg.install()
OTHERS = ("3/5", "2", "5/2")


def test_others_records_are_the_bases_chan_for_gives():
    """Both records hold the channel bases chan_for gives with these others (the old basis plus 192, 192 and 576
    functions in ³S, ³Pᵉ and ³Dᵉ), gaps-only rows (k = 0 and 1e4), and the same Phi and delta psi as "4 r2xa"."""
    g = json.load(open(pg.OUT))
    for n in (0, 1):
        key = "4 r2xa" + (f" extra{n}" if n else "")
        r, b = g[key + " others 3/5,2,5/2"], g[key]
        got = {L: len(f) for L, f in C.chan_for(4, pw.SETS, n, steep=pw.LADDERS["r2xa"], others=OTHERS).items()}
        assert r["channels"] == got and r["others"] == list(OTHERS) and (r.get("extra") or 0) == n and r["approx"]
        assert {L: got[L] - b["channels"][L] for L in got} == {"S": 192, "Pe": 192, "De": 576}
        assert tuple(e["k"] for e in r["rows"]) == pg.KS_GAP
        assert r["A1 direct"] == g["4 r2xa"]["A1 direct"] and r["E2"] == g["4 r2xa"]["E2"]


def test_others_step_is_a_separate_direction():
    """Giving the steep pairs Phi's 5/2 moves P_pwf's rows at k = 1e4 by k dT = -6.2086e-6 (delta psi (B)) and -1.2054e-5
    (Q) at extra 0, and by -4.3009e-6 and -9.7873e-6 at extra1 (0.69 and 0.81 of its size at extra 0); delta psi's step
    follows its gap's (0.97 to 0.98), Q's is 0.13 and 0.30 of its gap's. The extra step 0 -> 1 on the new basis is 0.953
    (delta psi (B)), 0.957 (A) and 0.936 (Q) of that on the old one, so the missing 5/2 is not why the extra steps shrink
    slowly. Estimated in I1 over [0, 1e4] by the dense steps' factors (9 630 to 9 905), the others step is about -0.18 at
    extra 0 and -0.14 at extra1 (delta psi (B) and Q together)."""
    v = pg.others_step("r2xa", OTHERS, 1)
    mp.mp.dps = 30
    want = {0: {"B": ("-6.2086e-6", "-6.3501e-6"), "A": ("-5.7601e-6", "-5.8964e-6"), "Q": ("-1.2054e-5", "-9.6341e-5")},
            1: {"B": ("-4.3009e-6", "-4.4396e-6"), "A": ("-4.0361e-6", "-4.1704e-6"), "Q": ("-9.7873e-6", "-3.2765e-5")}}
    for n, parts in want.items():
        for p, (y, gd) in parts.items():
            w = v["others"][n][p]
            assert abs(w["k dT"] - mp.mpf(y)) < abs(mp.mpf(y)) * mp.mpf("1e-4"), (n, p, w["k dT"])
            assert abs(w["gap difference"] - mp.mpf(gd)) < abs(mp.mpf(gd)) * mp.mpf("1e-4"), (n, p, w["gap difference"])
    for n in (0, 1):
        for p in ("B", "A"):
            assert mp.mpf("0.96") < v["others"][n][p]["k dT"] / v["others"][n][p]["gap difference"] < mp.mpf("0.99"), (n, p)
    st = v["extra"][1]
    for p, (old, new, ratio) in {"B": ("-4.0458e-5", "-3.8551e-5", "0.9528"), "A": ("-4.0188e-5", "-3.8464e-5", "0.9571"),
                                  "Q": ("-3.5311e-5", "-3.3045e-5", "0.9358")}.items():
        assert abs(st[p]["old"] - mp.mpf(old)) < mp.mpf("1e-9") and abs(st[p]["new"] - mp.mpf(new)) < mp.mpf("1e-9"), p
        assert abs(st[p]["ratio"] - mp.mpf(ratio)) < mp.mpf("1e-4"), p
        # bookkeeping: the new extra step is the old one plus the change of the others step
        assert abs(st[p]["new"] - (st[p]["old"] + v["others"][1][p]["k dT"] - v["others"][0][p]["k dT"])) < mp.mpf("1e-18"), p
    lo, hi = (mp.mpf(f) for f in pg.FACTORS)
    for n, (a, b) in ((0, ("-0.181", "-0.175")), (1, ("-0.140", "-0.135"))):
        y = v["others"][n]["B"]["k dT"] + v["others"][n]["Q"]["k dT"]
        assert mp.mpf(a) < y * hi and y * lo < mp.mpf(b), (n, y * lo, y * hi)
