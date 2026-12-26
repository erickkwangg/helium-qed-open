"""W3c run 89: whether the extra step (more powers on Phi's own exponent sets in every channel) and the bottom density
step r2x -> r2xa fix the same error of P_pwf and of P_ver's ³Pᵉ part of 2³P at omega 4, and P_pwf's second extra power
on the dense k grid (helium/checks/w3c/he_2p_pwf_gap.py `overlap`, he_2p_ver_pe.py `overlap`; NOTES.md section 105).
Fast: the stored rows only (no build)."""
import json
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_channels as C  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_pwf_gap as pg  # noqa: E402
import he_2p_ver_lnk as vl  # noqa: E402
import he_2p_ver_pe as pe  # noqa: E402

pg.install()


def _rec(name):
    return json.load(open(pg.OUT))[f"4 {name}"]


def test_extra_channel_sizes():
    """chan_for's extra at omega 4: one more power on Phi's own exponent sets gives r2x 482, 402 and 1 126 functions
    (from 430, 369 and 1 054), two give r2xa 619, 518 and 1 438 (from 502, 441 and 1 270)."""
    for lad, ex, want in (("r2x", 0, (430, 369, 1054)), ("r2x", 1, (482, 402, 1126)), ("r2xa", 0, (502, 441, 1270)),
                          ("r2xa", 2, (619, 518, 1438))):
        got = {L: len(b) for L, b in C.chan_for(4, pw.SETS, ex, steep=pw.LADDERS[lad]).items()}
        assert got == dict(zip(("S", "Pe", "De"), want)), (lad, ex)


def test_pwf_extra_records():
    """The dense builds "4 r2x extra1" and "4 r2xa extra2" (he_2p_pk_approx.Channels): their channel sizes, the dense k
    nodes, Phi and delta psi as on r2x and r2xa (A1's direct parts and E2 equal to run 80's "Q rows 4 r2x"), and check
    (a) at k = 1 (the deflated form against approximate plain solves) to 1e-60."""
    recs, _ = pg.records()
    for name, ex, want in (("r2x", 1, (482, 402, 1126)), ("r2xa", 2, (619, 518, 1438))):
        r = _rec(f"{name} extra{ex}")
        assert r["extra"] == ex and r["approx"] is True and r["ladder"] == name
        assert r["channels"] == dict(zip(("S", "Pe", "De"), want))
        assert tuple(e["k"] for e in r["rows"]) == pg.KS_DENSE
        assert r["A1 direct"] == recs["r2x"]["A1 direct"] and r["E2"] == recs["r2x"]["E2"] and r["N_dpsi"] == 238
        (chk,) = [e["(a)"] for e in r["rows"] if "(a)" in e]
        assert all(abs(float(v)) < 1e-60 for v in chk.values()), chk


def test_pwf_overlap_closes():
    """`overlap`'s five integrals close for every part: both = d0 + e1 = e0 + d1 (the trapezoid is linear and the four
    records share the dense nodes), so d0 - d1 = e0 - e1."""
    v = pg.overlap("r2x", "r2xa", 1)
    for key, w in v["parts"].items():
        i = w["integral"]
        assert abs(i["both"] - i["d0"] - i["e1"]) < mp.mpf("1e-20"), key
        assert abs(i["both"] - i["e0"] - i["d1"]) < mp.mpf("1e-20"), key


def test_pwf_extra_and_density_steps_overlap():
    """For P_pwf, as for P_ver (run 88), the extra power and the bottom density step r2x -> r2xa fix mostly the same
    error. Delta psi (B), in I1 over [0, 1e4]: the density step -1.2371 at extra 0 and -0.2457 at extra1, the extra step
    -1.3921 on r2x and -0.4008 on r2xa, both together -1.6378, not the sum -2.6291: an overlap of 0.80 of the density
    step. Q: -0.5665 and -0.1715, -0.7440 and -0.3491, both -0.9155: 0.70. From k = 100 to 1e5 the delta psi part's
    extra step on r2x is 1.00 to 1.15 times its density step at every node, the Q part's 1.15 to 1.33 times."""
    v = pg.overlap("r2x", "r2xa", 1)
    mp.mp.dps = 30
    for key, d0, d1, e0, e1, lo, hi in (("B", "-1.2371", "-0.24572", "-1.3921", "-0.40075", "0.80", "0.81"),
                                        ("Q", "-0.56646", "-0.17148", "-0.74403", "-0.34905", "0.69", "0.70")):
        i = v["parts"][key]["integral"]
        for lab, want in (("d0", d0), ("d1", d1), ("e0", e0), ("e1", e1)):
            assert abs(i[lab] - mp.mpf(want)) < mp.mpf("1e-4"), (key, lab, i[lab])
        assert mp.mpf(lo) < v["parts"][key]["overlap / d0"] < mp.mpf(hi), key
    for key, lo, hi in (("B", "0.99", "1.16"), ("Q", "1.14", "1.34")):
        for k, d, e, _ in v["parts"][key]["nodes"]:
            if k >= 100:
                assert mp.mpf(lo) < e / d < mp.mpf(hi), (key, k, e / d)


def test_pe_extra_and_density_steps_overlap_at_omega_4():
    """At omega 4 P_ver's ³Pᵉ part overlaps as its ³S part does (run 88): in I1 over [0, 1e4] the density step r2x ->
    r2xa is +3.2608 at extra 0 and +0.6807 at extra1, the extra step +2.6718 on r2x (369 -> 402 functions, same Phi) and
    +0.0917 on r2xa, both together +3.3525, not +5.9326: an overlap of 0.79 of the density step. The extra step on r2x is
    0.818 to 0.820 times the density step at every node from k = 100 to 1e5."""
    mp.mp.dps = 30
    v, tab = pe.overlap(4, "r2x", "r2xa", 1, "Pe")
    for lab, want in (("d0", "3.26082"), ("d1", "0.680675"), ("e0", "2.67180"), ("e1", "0.0916537"), ("both", "3.35247")):
        assert abs(v[lab] - mp.mpf(want)) < mp.mpf("1e-5"), (lab, v[lab])
    assert mp.mpf("0.79") < (v["d0"] - v["d1"]) / v["d0"] < mp.mpf("0.80")
    ratios = [e / d for k, d, e in tab if k >= 100]
    assert len(ratios) == 13 and mp.mpf("0.817") < min(ratios) and max(ratios) < mp.mpf("0.821"), ratios
    allr = json.load(open(vl.OUT))
    r, r0 = allr["4 r2x extra1"], allr["4 r2x"]
    assert r["extra"] == 1 and r["sizes"]["Pe"] == 402 and r0["sizes"]["Pe"] == 369
    assert r["E"] == r0["E"] and r["<P^2>"] == r0["<P^2>"]
    assert mp.mpf(r["c_L"]["Pe"]) >= mp.mpf(r0["c_L"]["Pe"])


def test_pwf_extra_series_on_r2xa():
    """P_pwf's extra steps on r2xa at omega 4 fall by about half per power, and the ratio grows. In I1 over [0, 1e4]
    extra0 -> 1 moves the delta psi (B) part by -0.4008 and the Q part by -0.3491, extra1 -> 2 by -0.1996 (ratio 0.50)
    and -0.1984 (0.57), extra2 -> 3 by -0.1104 (0.55) and -0.1235 (0.62). The delta psi (B) gap falls 9.191e-5, 5.150e-5,
    3.111e-5, 1.971e-5, its steps by 0.50 and then 0.56; at k = 1e4 the Q rows' steps are -3.53e-5, -2.01e-5, -1.25e-5
    (ratios 0.57, 0.62). In every step and both parts the step's I1 is 9 724 to 9 906 times its k dT at k = 1e4, so a
    gaps-only build (k = 0 and 1e4) gives it to about 2 %."""
    v = pg.extra_series("r2xa", 3)
    mp.mp.dps = 30
    s1, s2, s3 = (v["steps"][n] for n in (1, 2, 3))
    assert v["dense"] == {0: True, 1: True, 2: True, 3: True}
    for s, b, q in ((s1, "-0.40075", "-0.34905"), (s2, "-0.19955", "-0.19840"), (s3, "-0.11038", "-0.12354")):
        assert abs(s["B"]["integral"] - mp.mpf(b)) < mp.mpf("1e-4") and abs(s["Q"]["integral"] - mp.mpf(q)) < mp.mpf("1e-4")
        for key in ("B", "Q"):
            assert mp.mpf(9700) < s[key]["integral"] / s[key]["k dT at 1e4"] < mp.mpf(9910), key
    assert abs(v["gaps"][3]["B"] - mp.mpf("1.97096e-5")) < mp.mpf("1e-9")
    assert abs(v["gaps"][3]["Q"] - mp.mpf("6.10901e-4")) < mp.mpf("1e-8")
    assert mp.mpf("0.50") < s2["B"]["gap ratio"] < mp.mpf("0.51") and mp.mpf("0.55") < s3["B"]["gap ratio"] < mp.mpf("0.57")
    q = [s["Q"]["k dT at 1e4"] for s in (s1, s2, s3)]
    assert mp.mpf("0.56") < q[1] / q[0] < mp.mpf("0.58") and mp.mpf("0.61") < q[2] / q[1] < mp.mpf("0.63")
    r = _rec("r2xa extra3")
    assert r["extra"] == 3 and r["approx"] is True and r["channels"] == {"S": 699, "Pe": 574, "De": 1562}
    assert tuple(e["k"] for e in r["rows"]) == pg.KS_DENSE
    assert r["A1 direct"] == _rec("r2xa")["A1 direct"] and r["E2"] == _rec("r2xa")["E2"]
