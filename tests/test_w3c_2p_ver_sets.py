"""W3c run 100: the added sets of P_ver's ³Pᵉ and ³Dᵉ bases for 2³P, step by step (helium/checks/w3c/he_2p_ver_sets.py;
NOTES.md section 116). Estimates on finite bases; no integral over k for a value, no value of E_L1, no QED number."""
import os
import sys

import mpmath as mp

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_2p_ver_sets as s  # noqa: E402


def test_records_sizes_and_gaps():
    """Every record of both sequences is stored; the sizes grow by the sets' functions; each build's c_L is the
    projection's (proj, projde: S and b alone; NOTES.md sections 115 and 116) to every stored digit; the gaps are positive
    (c_L(Phi) bounds every basis's c_L from above) and fall along each sequence."""
    pe = s.sequence(s.PE4, "Pe", 4)
    de = s.sequence(s.DE2, "De", 2)
    assert pe["have"] == list(s.PE4) and de["have"] == list(s.DE2)
    assert [pe["sizes"][k] for k in s.PE4] == [441, 476, 511, 546]
    assert [de["sizes"][k] for k in s.DE2] == [345, 365, 425]
    allr = s.records()
    assert allr[s.PE4[2]]["c_L"]["Pe"] == "0.70144234679154478984"  # proj, run 99 (he_2p_ver_pe_tail_output.txt)
    assert allr[s.PE4[3]]["c_L"]["Pe"] == "0.70144234714608952286"
    assert abs(mp.mpf(allr[s.DE2[2]]["c_L"]["De"]) - mp.mpf("1.146160330441456027679")) < mp.mpf("1e-18")  # projde
    for seq in (pe, de):
        g = [seq["gaps"][k] for k in seq["have"]]
        assert all(x > 0 for x in g) and all(a > b for a, b in zip(g, g[1:]))
    assert abs(pe["gaps"][s.PE4[2]] - mp.mpf("5.3093e-10")) < mp.mpf("1e-14")
    assert abs(de["gaps"][s.DE2[2]] - mp.mpf("1.49096e-6")) < mp.mpf("1e-11")


def test_pe4_sub_steps_add_up():
    """On the 16 common nodes the two sub-steps set1 -> set2 -> set3 add up to run 99's step set1 -> set3 (+0.0010867
    below 1e4; every integral here is linear in the rows), and so do the gap steps."""
    pe = s.sequence(s.PE4, "Pe", 4, extra=((s.PE4[1], s.PE4[3]),))
    a, b, c = (pe["steps"][x] for x in ((s.PE4[1], s.PE4[2]), (s.PE4[2], s.PE4[3]), (s.PE4[1], s.PE4[3])))
    assert abs(a["trap16"] + b["trap16"] - c["trap16"]) < mp.mpf("1e-25")
    assert abs(a["above"] + b["above"] - c["above"]) < mp.mpf("1e-25")
    assert abs(a["dg"] + b["dg"] - c["dg"]) < mp.mpf("1e-25")
    assert mp.mpf("0.00108") < c["trap16"] < mp.mpf("0.00110")


def test_pe4_two_set_steps():
    """Section 116: at omega 4 the set (5, 2) moves I1 below 1e4 by +0.00107 (K 7.3e5 per Delta g 1.47e-9) with a flat
    Delta Y (k^0.03, the residual kind), and the set (5/4, 2) by +1.44e-5 on G(12) (K 4.1e4 per Delta g 3.5e-10), with
    Delta Y growing as k^0.53 and 51 times more on [1e4, 1e5] than below 1e4: another kind, of small K; on G(12) rule
    HE-E1's estimator (EFGHI on (300, 1e4)) makes its total 51 times the part below 1e4."""
    pe = s.sequence(s.PE4, "Pe", 4)
    a = pe["steps"][(s.PE4[1], s.PE4[2])]
    b = pe["steps"][(s.PE4[2], s.PE4[3])]
    assert "g12" not in a and "g12" in b
    assert abs(a["dg"] - mp.mpf("1.4683e-9")) < mp.mpf("1e-13") and abs(b["dg"] - mp.mpf("3.5454e-10")) < mp.mpf("1e-14")
    assert mp.mpf("0.00107") < a["trap16"] < mp.mpf("0.00108") and mp.mpf("0.02") < a["growth"] < mp.mpf("0.04")
    assert mp.mpf("1.43e-5") < b["g12"] < mp.mpf("1.46e-5") and abs(b["trap16"] / b["g12"] - 1) < mp.mpf("0.04")
    assert mp.mpf("0.50") < b["growth"] < mp.mpf("0.55") and mp.mpf("49") < b["above"] / b["g12"] < mp.mpf("52")
    tot = (b["g12"] + b[("g12", (300, 10000), "EFGHI")]) / b["g12"]
    assert mp.mpf("50") < tot < mp.mpf("52")
    r = s.residual(pe, (s.PE4[2], s.PE4[3]))
    assert abs(r["gap"] - mp.mpf("1.7638e-10")) < mp.mpf("1e-14")
    assert max(v for k, v in r.items() if isinstance(k, tuple)) < mp.mpf("0.0006")


def test_de2_second_piece():
    """Section 116: at omega 2 the three sets beyond (5, 3/5) fill ³Dᵉ's second piece (Delta g 2.19e-5 of the 2.34e-5
    that set:5,3/5@2 leaves) and move I1 below 1e4 by +0.64 on G(12): K 2.9e4, 22 times smaller than the first set's
    bottom piece (6.35e5) and than ³Pᵉ's first set at omega 2 (6.22e5), with Delta Y growing as k^0.47 and 35 times more
    on [1e4, 1e5] than below 1e4 (the bottom piece: k^0.386 and 23.1)."""
    de = s.sequence(s.DE2, "De", 2)
    first = de["steps"][(s.DE2[0], s.DE2[1])]
    second = de["steps"][(s.DE2[1], s.DE2[2])]
    assert abs(second["dg"] - mp.mpf("2.1889e-5")) < mp.mpf("1e-9")
    assert mp.mpf("0.635") < second["g12"] < mp.mpf("0.642")
    k2, k1 = second["g12"] / second["dg"], first["trap16"] / first["dg"]
    assert mp.mpf("2.9e4") < k2 < mp.mpf("2.95e4") and mp.mpf("6.3e5") < k1 < mp.mpf("6.4e5") and k1 / k2 > 21
    assert mp.mpf("0.46") < second["growth"] < mp.mpf("0.48") and mp.mpf("0.38") < first["growth"] < mp.mpf("0.39")
    assert mp.mpf("34.5") < second["above"] / second["g12"] < mp.mpf("35.5")
    pe = s.sequence(s.PE2_MATCH[0], "Pe", 2)["steps"][s.PE2_MATCH[0]]
    assert abs((pe["trap16"] / pe["dg"]) / k1 - 1) < mp.mpf("0.03")


def test_de2_second_piece_split():
    """Section 116, after the first push: the set (5/4, 2) alone (385 functions; c_De that of projde) takes 94 % of the
    second piece's Delta g and moves I1 below 1e4 by +0.534 on G(12) (K 2.6e4, Delta Y growing as k^0.49: the small kind,
    ³Pᵉ's (5/4, 2) step at omega 4 alike); the sets (5, 2) and (5/2, 2) then add +0.105 (K 7.7e4, k^0.32, a mix); the
    two sub-steps add up to the whole step on G(12)."""
    b = s.sequence(s.DE2B, "De", 2)
    assert b["have"] == list(s.DE2B) and [b["sizes"][k] for k in s.DE2B] == [365, 385, 425]
    rec = s.records()[s.DE2B[1]]
    assert abs(mp.mpf(rec["c_L"]["De"]) - mp.mpf("1.14615897398085400606")) < mp.mpf("1e-18")  # projde, this run
    x, y = b["steps"][(s.DE2B[0], s.DE2B[1])], b["steps"][(s.DE2B[1], s.DE2B[2])]
    z = b["steps"][(s.DE2B[0], s.DE2B[2])]
    assert abs(x["g12"] + y["g12"] - z["g12"]) < mp.mpf("1e-25") and abs(x["dg"] / z["dg"] - mp.mpf("0.938")) < 0.001
    assert mp.mpf("0.530") < x["g12"] < mp.mpf("0.537") and mp.mpf("2.55e4") < x["g12"] / x["dg"] < mp.mpf("2.65e4")
    assert mp.mpf("0.47") < x["growth"] < mp.mpf("0.50")
    assert mp.mpf("0.103") < y["g12"] < mp.mpf("0.107") and mp.mpf("7.6e4") < y["g12"] / y["dg"] < mp.mpf("7.9e4")
    assert mp.mpf("0.30") < y["growth"] < mp.mpf("0.34")
