"""W3b run 2 (exploratory): tests of helium/w3/el2_p3cross.py (the label-cross piece of the one-electron current
of E_L2 of 2^3S on matched pairs of rows). Made-up rows only: they pin the signs and the factors. No published
number is used."""
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium/w3"))
import el2_p3cross as pc  # noqa: E402


def piece(seed, n, scale):
    rng = np.random.default_rng(seed)
    return np.exp(rng.uniform(math.log(0.05), math.log(1e5), n)), scale * rng.normal(size=n)


def pair_from_pieces(direct, cross, k_direct, k_cross, s=1.7):
    """row(-) = direct + cross and row(+) = direct - cross for both parts of the source: the levels of the four
    pieces side by side, with beta = 1 and alpha carrying the weights (alpha = alpha_p3 + alpha_K)."""
    rows = []
    for sign in (1.0, -1.0):
        om, a, ak = [], [], []
        for (w, t), is_cross, is_k in ((direct, False, False), (cross, True, False), (k_direct, False, True),
                                      (k_cross, True, True)):
            t = t * (sign if is_cross else 1.0)
            om += list(w)
            ak += list(t if is_k else 0 * t)
            a += list(t)
        rows.append({"omegas": om, "alpha": a, "alpha_K": ak, "beta": [1.0] * len(om), "s": s})
    return rows


def kp_of(piece_, ks, s=1.7):
    w, t = piece_
    return np.array([-3 * k * np.sum(t / (w + k)) / s for k in ks])


def test_single_level():
    row = {"omegas": [4.0], "alpha": [0.9], "alpha_K": [0.2], "beta": [0.5], "s": 2.0}
    assert pc.kp_part(row, [6.0], "p3")[0] == pytest.approx(-3 * 6 * 0.7 * 0.5 / 10 / 2)
    assert pc.kp_part(row, [6.0], "K")[0] == pytest.approx(-3 * 6 * 0.2 * 0.5 / 10 / 2)
    assert pc.closure_part(row, "p3") == pytest.approx(-3 * 0.7 * 0.5 / 2)
    assert pc.closure_part(row, "K") == pytest.approx(-3 * 0.2 * 0.5 / 2)


def test_half_sums_and_half_differences_of_a_pair_give_the_pieces_back():
    direct, cross = piece(1, 30, 5.0), piece(2, 25, 0.01)          # a large direct piece, a small cross piece
    k_direct, k_cross = piece(3, 20, 0.02), piece(4, 35, 3.0)
    minus, plus = pair_from_pieces(direct, cross, k_direct, k_cross)
    ks = [0.1, 3.0, 100.0, 1e4]
    c, a_n = pc.cross_of_pair(minus, plus, ks, "p3")
    assert c == pytest.approx(kp_of(cross, ks), rel=1e-9, abs=1e-12)
    assert a_n == pytest.approx(-3 * np.sum(cross[1]) / 1.7, rel=1e-9, abs=1e-12)
    d, a_d = pc.direct_of_pair(minus, plus, ks, "K")
    assert d == pytest.approx(kp_of(k_direct, ks), rel=1e-9, abs=1e-12)
    assert a_d == pytest.approx(-3 * np.sum(k_direct[1]) / 1.7, rel=1e-9, abs=1e-12)
    # the other two combinations as well
    assert pc.cross_of_pair(minus, plus, ks, "K")[0] == pytest.approx(kp_of(k_cross, ks), rel=1e-9)
    assert pc.direct_of_pair(minus, plus, ks, "p3")[0] == pytest.approx(kp_of(direct, ks), rel=1e-9)


def test_large_k_form_of_a_piece():
    # k [c(k) - A_N] tends to the piece's own sum of t omega (its strength) when k is far above every level
    direct, cross = piece(5, 10, 1.0), piece(6, 12, 0.1)
    minus, plus = pair_from_pieces(direct, cross, piece(7, 5, 1.0), piece(8, 5, 1.0))
    k = 1e12
    c, a_n = pc.cross_of_pair(minus, plus, [k], "p3")
    strength = 3 * np.sum(cross[1] * cross[0]) / 1.7
    assert k * (c[0] - a_n) == pytest.approx(strength, rel=1e-4)


# ------------------------------------------------------------------------------------------------
# rule FK (the integral to a fixed k with a remainder term)

def test_integral_of_a_row_part_is_the_integral_of_its_k_p():
    row = {"omegas": [0.3, 40.0, 2e4], "alpha": [0.9, -0.4, 0.2], "alpha_K": [0.2, 0.1, -0.3], "beta": [0.5, 0.7, 1.1],
           "s": 2.0}
    for part in ("p3", "K"):
        for K in (10.0, 30.0):
            k = np.linspace(0, K, 200001)
            f = pc.kp_part(row, k, part)
            numeric = float(np.sum((f[1:] + f[:-1]) / 2) * (k[1] - k[0]))
            assert pc.integral_part(row, K, part) == pytest.approx(numeric, rel=1e-8)


def power_law_piece(e=-0.02, lo=1e-3, hi=1e16, n=6000):
    """Levels whose strength density t omega d omega is (e/2) omega^(-3/2) d omega above `lo`: then
    S(k) - D = -(pi e/2)/sqrt(k) [1 + O(sqrt(lo/k))], the form rule FK's remainder term assumes."""
    edges = np.exp(np.linspace(math.log(lo), math.log(hi), n + 1))
    om = np.sqrt(edges[1:] * edges[:-1])
    strength = e * (edges[:-1] ** -0.5 - edges[1:] ** -0.5)          # the integral of (e/2) w^(-3/2) over each cell
    return om, strength / om                                          # (omega, t) with t omega = strength


def test_rule_fk_gives_the_plain_logarithmic_sum_back_for_a_power_law_tail():
    s = 1.7
    cross = power_law_piece()
    other = piece(11, 20, 1.0)
    minus, plus = pair_from_pieces(other, tuple(np.array(x) * s / 3 for x in (cross[0] * 3 / s, cross[1])),
                                   piece(12, 15, 1.0), piece(13, 15, 1.0), s=s)
    w, t = cross[0], cross[1]                      # the piece's own levels and weights (3 alpha beta/s = t)
    lab = {"P3_A_cross": -float(np.sum(t)), "P3_D_cross": float(np.sum(t * w))}
    exact = -pc.C2 * float(np.sum(t * w * np.log(w)))
    for K in (10.0, 30.0, 100.0):
        r = pc.piece_estimate(minus, plus, lab, "p3_cross", K)
        assert r["closure_offset"] == pytest.approx(0, abs=1e-12)
        # the remainder term is a real part of the answer, and with it the cut drops out
        assert abs(pc.C2 * r["remainder"]) > 20 * abs(r["est"] - exact)
        assert r["est"] == pytest.approx(exact, rel=2e-3)


def fk_pair(seed, s=1.3):
    """A made-up pair with every field that rule KD's guards and rule FK read."""
    rng = np.random.default_rng(seed)
    rows = []
    for sign in (1.0, -1.0):
        om = np.exp(rng.uniform(math.log(0.05), math.log(1e6), 40))
        beta = rng.normal(size=40)
        ak = -sign * beta * rng.uniform(0.2, 1.0, 40) / (1 + om)
        a = ak + 0.1 * rng.normal(size=40) / (1 + om) ** 1.5
        rows.append({"omegas": om.tolist(), "alpha": a.tolist(), "alpha_K": ak.tolist(), "beta": beta.tolist(), "s": s})
    params = {"omega_s": 4, "omega_p": 3, "ladder": ["5", "10"], "amax": 1, "cmax": 1, "spectators": ["4/5", "5/2"],
              "order": 4, "points": 1000, "reach": 64.0, "N_P": 40}
    rows[0].update(params, trk=2.0 - 1e-6, check1_b_quadrature_error={"x": 1e-11},
                   check2_J_quadrature_b_relative=[1e-11], check3_J_spectrum_minus_solve_relative=[1e-8])
    rows[1].update(params, trk=2.0 - 1e-6, check1=1e-11, check2=1e-11, check3=1e-8)
    sm, sp = pc.kd.sums(rows[0]), pc.kd.sums(rows[1])
    lab = {"D_direct": 0.5 * (sm["D"] + sp["D"]), "D_cross": 0.5 * (sm["D"] - sp["D"]),
           "A_direct": 0.5 * (sm["A"] + sp["A"]), "A_cross": 0.5 * (sm["A"] - sp["A"]), "norm_rel": 1e-12,
           "P3_A_cross": 0.5 * (pc.closure_part(rows[0], "p3") - pc.closure_part(rows[1], "p3")) + 1e-6,
           "P3_D_cross": 0.01}
    return (rows[0], rows[1]), lab


def test_rule_fk_adds_its_terms_and_refuses_without_a_pair_or_with_a_failed_guard():
    made = {name: fk_pair(20 + i) for i, name in enumerate(pc.FK_PAIRS)}
    pairs = {k: v[0] for k, v in made.items()}
    labels = {k: v[1] for k, v in made.items()}
    lab8 = dict(labels["W10"], P3_D_cross=0.01 * (1 + 1e-6), D_direct=labels["W10"]["D_direct"] * (1 + 1e-6))
    for which in pc.PIECES:
        res = pc.apply_fk(pairs, labels, lab8, which)
        e = {k: pc.piece_estimate(*pairs[k], labels[k], which, 30.0) for k in pairs}
        assert res["value"] == e["W10"]["est"] and res["K"] == 30.0
        t = list(res["terms"].values())
        assert t[0] == pytest.approx(2 * abs(e["W10"]["est"] - e["W8"]["est"]))
        assert t[1] == pytest.approx(2 * abs(e["V10"]["est"] - e["W10"]["est"]))
        assert t[2] == pytest.approx(2 * abs(e["H8"]["est"] - e["W8"]["est"]))
        cuts = [pc.piece_estimate(*pairs["W10"], labels["W10"], which, K)["est"] for K in (10.0, 100.0)]
        assert t[3] == pytest.approx(max(abs(c - e["W10"]["est"]) for c in cuts))
        assert t[4] == pytest.approx(pc.C2 * abs(e["W10"]["S"] - e["W10"]["D"]))
        assert t[4] == pytest.approx(abs(pc.C2 * e["W10"]["remainder"]) / 2)
        assert t[5] == pytest.approx(pc.C2 * 90 * abs(e["W10"]["closure_offset"]))
        assert t[6] > 0 and res["u"] == pytest.approx(sum(t))
        assert "no_value" in pc.apply_fk({k: v for k, v in pairs.items() if k != "V10"}, labels, lab8, which)
        broken = {k: (dict(v[0]), dict(v[1])) for k, v in pairs.items()}
        broken["H8"][1]["check1"] = 1e-8
        assert "check1 (+)" in pc.apply_fk(broken, labels, lab8, which)["no_value"]
    # the K direct piece of rule FK and rule KD's plain sum are the same quantity: on rows with nothing missing
    # and K far above every level, F alone is the plain sum
    (minus, plus), lab = made["W10"]
    far = pc.piece_estimate(minus, plus, lab, "K_direct", 1e10)     # (not higher: A K is subtracted in doubles)
    assert pc.C2 * far["F"] == pytest.approx(pc.kd.pair_estimate(minus, plus, lab)["pure"], rel=1e-4)


def test_stored_record_of_rule_fk_is_what_the_rule_gives_from_the_stored_rows():
    """The stored record (el2_fk_23S.json) is `read`'s on the stored pairs; skipped until the rule is applied."""
    import json
    record = pc.HERE / "el2_fk_23S.json"
    if not record.exists():
        pytest.skip("rule FK has not been applied yet")
    stored = json.loads(record.read_text())["pieces"]
    pairs = {n: (pc.kd.load_minus(n), pc.kd.load_plus(n)) for n in pc.FK_PAIRS}
    labels = {n: pc.kd.label_strengths(p[0]["omega_s"], 10) for n, p in pairs.items()}
    for which in pc.PIECES:
        res = pc.apply_fk(pairs, labels, pc.kd.label_strengths(10, 8), which)
        assert res["value"] == pytest.approx(stored[which]["rule"]["value"], rel=1e-10)
        assert res["u"] == pytest.approx(stored[which]["rule"]["u"], rel=1e-8)
        # the value is the pair W10 at the cut 30, and the two pieces have the sizes the record's text gives
        assert res["K"] == 30.0 and res["value"] == pytest.approx(stored[which]["table"]["W10"]["30"]["est"], rel=1e-10)
    assert stored["K_direct"]["rule"]["value"] == pytest.approx(-0.02954, abs=1e-5)
    assert stored["p3_cross"]["rule"]["value"] == pytest.approx(-0.01475, abs=1e-5)


def test_strength_check_helpers_on_an_exact_square_root_law():
    """el2_fk_dcheck.py: for S(k) = D - E/sqrt(k) the distance to D falls by sqrt(3) from k = 10 to 30, the x for
    that factor is 1, and x_for_factor inverts fall for any trial strength."""
    import el2_fk_dcheck as dc
    d, e = 0.0174, 0.018
    s10, s30 = d - e / math.sqrt(10), d - e / math.sqrt(30)
    assert dc.fall(s10, s30, d) == pytest.approx(math.sqrt(3), rel=1e-12)
    assert dc.x_for_factor(s10, s30, d, math.sqrt(3)) == pytest.approx(1.0, rel=1e-12)
    for x in (0.9, 1.05):
        assert dc.x_for_factor(s10, s30, d, dc.fall(s10, s30, x * d)) == pytest.approx(x, rel=1e-10)
    # a strength taken too large makes the distance fall more slowly, one taken too small faster
    assert dc.fall(s10, s30, 1.05 * d) < math.sqrt(3) < dc.fall(s10, s30, 0.95 * d)
