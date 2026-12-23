"""W3c run 13: the S and H elements of the x1/r1 functions (he_x1r1.pair_SH, H on the ket) against a direct route that
shares no code with po.py or he_pl2 (helium/checks/w3c/x1r1_sh_direct.py, NOTES.md section 21). No helium number."""
import os
import sys

import mpmath as mp

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import x1r1_sh_direct as X  # noqa: E402
import he_x1r1 as hx  # noqa: E402


def test_new_new_and_new_old_pairs():
    for f, g in (X.PAIRS[1], X.PAIRS[6]):          # two new functions; a new bra and an old ket with c = 1
        with mp.workdps(hx.NDPS):
            sc, hc = hx.pair_SH(f, hx.ket_actions(g, X.Z, X.LAM))
        sd, hd = X.direct_SH(f, g)
        with mp.workdps(hx.NDPS):
            assert abs(sc - sd) <= mp.mpf(10) ** -40 * abs(sd), (f, g)
            assert abs(hc - hd) <= mp.mpf(10) ** -40 * abs(hd), (f, g)


def test_committed_output_agrees():
    text = open(os.path.join(HERE, "x1r1_sh_direct_output.txt"), encoding="utf-8").read()
    last = [ln for ln in text.splitlines() if ln.startswith("worst relative differences:")][0]
    worst = dict(item.strip().split(" ") for item in last.split(":", 1)[1].split(","))
    assert float(worst["S"]) < 1e-40 and float(worst["H"]) < 1e-40
    assert sum(1 for ln in text.splitlines() if ln.strip().startswith("-1 ")) == len(X.PAIRS)
