"""W3 run 20: nested selections of one family's functions from one build (helium/w3/el3_p_chain.py).

The tests use made-up matrices, lists of basis functions and the stored readings; none forms an E0(K), a fit of
a row or a value of E_L3, and none compares anything with a published number.
"""
import json
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el3_p_chain as ch  # noqa: E402
import el3_p_pl3 as drv  # noqa: E402

CHAIN_ROWS = ROOT / "helium/w3/el3_p_chain_rows"


def test_one_cholesky_gives_the_spectrum_of_every_leading_block():
    """The fact the script rests on: with M the inverse Cholesky factor of the whole overlap matrix, the leading
    block of M H M^T and the first entries of M v are those of the leading blocks themselves."""
    import flint
    import el2_pl2
    rng = np.random.default_rng(20)
    n = 14
    A = rng.integers(-5, 6, size=(n, n))
    S = A @ A.T + 3 * np.eye(n, dtype=int)
    H = rng.integers(-9, 10, size=(n, n))
    H = H + H.T
    Sq = flint.fmpq_mat(n, n, [flint.fmpq(int(x), 7) for x in S.ravel()])
    Hq = flint.fmpq_mat(n, n, [flint.fmpq(int(x), 3) for x in H.ravel()])
    v = [rng.normal(size=n), rng.normal(size=n)]
    cuts = [5, 9, 14]
    got, info = ch.chain_spectra(Sq, Hq, 0.37, v, cuts)
    assert info["orthonormality"] < 1e-100
    for k, (om, proj) in zip(cuts, got):
        Sk = flint.fmpq_mat(k, k, [Sq[i, j] for i in range(k) for j in range(k)])
        Hk = flint.fmpq_mat(k, k, [Hq[i, j] for i in range(k) for j in range(k)])
        om_ref, proj_ref, _ = el2_pl2.spectrum(Hk, Sk, flint.arb("0.37"), [list(x[:k]) for x in v])
        assert np.allclose(om, om_ref, rtol=1e-12, atol=1e-12)
        for a, b in zip(proj, proj_ref):
            assert np.allclose(np.abs(a), np.abs(b), rtol=1e-9, atol=1e-11)
            # the response is the same: sum of squared projections over (omega + k)
            assert abs(np.sum(a**2 / (om + 2.0)) / np.sum(b**2 / (om_ref + 2.0)) - 1) < 1e-11
    # at 256 bits the doubles are the same
    got256, _ = ch.chain_spectra(Sq, Hq, 0.37, v, cuts, prec=256)
    assert all(np.allclose(a[0], b[0], rtol=1e-13, atol=1e-13) for a, b in zip(got, got256))


def small_family(tmax=6):
    spec = {"Fo": list(ch.BASE_SPEC["Fo"])}
    base = drv.families(3, ["5"], which=("Fo",), rung_spec=spec)["Fo"]
    full = drv.families(3, ["5"], which=("Fo",), rung_spec=spec, bulk_spec={"Fo": [["5/2", "5/2", f"any:any:{tmax}"]]})["Fo"]
    return base, full


def as_entries(basis):
    return [(kind, f.a, f.b, f.c, str(f.alpha), str(f.beta)) for kind, f in basis]


@pytest.mark.parametrize("text", ["t", "c", "a", "b", "a:t<=5", "t:c<=1", "c:kind=112", "a:c<=2,t<=5", "t:a<=1,c<=1,kind=111",
                                  "t:a<=1,b<=1", "c:b<=0,kind=111"])
def test_every_cut_of_a_chain_is_the_family_that_its_rule_builds(text):
    base, full = small_family()
    assert full[:len(base)] == base and len(full) == len(base) + 2 * sum((t + 1) * (t + 2) // 2 for t in (4, 5, 6))
    entries = as_entries(full)
    order, cuts = ch.chain_order(entries, len(base), text, 6)
    assert order[:len(base)] == list(range(len(base))) and len(set(order)) == len(order)
    assert cuts and all(a["N"] < b["N"] for a, b in zip(cuts, cuts[1:])) and cuts[-1]["N"] == len(order)
    for cut in cuts:
        fam = drv.families(3, ["5"], which=("Fo",), rung_spec={"Fo": list(ch.BASE_SPEC["Fo"])},
                           bulk_spec={"Fo": [["5/2", "5/2", cut["rule"]]]})["Fo"]
        assert set(as_entries(fam)) == {entries[i] for i in order[:cut["N"]]} and len(fam) == cut["N"]


@pytest.mark.parametrize("text", ["t", "c", "a", "t:c<=1", "c:t<=5,kind=111"])
@pytest.mark.parametrize("rule,caps,per_power", [("any:any:6:1", [("a", "<=", 1)], lambda t: 2 * t + 1),
                                                 ("any:any:6:1:any:1", [("a", "<=", 1), ("b", "<=", 1)], lambda t: 4)])
def test_cuts_of_a_superset_built_with_caps_carry_the_caps_in_their_rules(text, rule, caps, per_power):
    """superset --rule any:any:6:1 holds only the functions with the power of electron 1 at most 1 (with the
    sixth field: of both electrons at most 1, four functions of each kind per total power); every cut of a
    chain on it is the family of a rule with those caps."""
    spec = {"Fo": list(ch.BASE_SPEC["Fo"])}
    base = drv.families(3, ["5"], which=("Fo",), rung_spec=spec)["Fo"]
    full = drv.families(3, ["5"], which=("Fo",), rung_spec=spec, bulk_spec={"Fo": [["5/2", "5/2", rule]]})["Fo"]
    assert full[:len(base)] == base and len(full) == len(base) + 2 * sum(per_power(t) for t in (4, 5, 6))
    entries = as_entries(full)
    order, cuts = ch.chain_order(entries, len(base), text, 6, caps=caps)
    if len(caps) == 2 and text == "t:c<=1":
        # all three powers at most 1: nothing of total power 4 or more is left, so the chain has no cut
        assert cuts == [] and order == list(range(len(base)))
        return
    assert cuts and cuts[-1]["N"] == len(order)
    for cut in cuts:
        assert cut["rule"].split(":")[3] in ("0", "1") and len(cut["rule"].split(":")) == 5 + (len(caps) - 1)
        fam = drv.families(3, ["5"], which=("Fo",), rung_spec=spec, bulk_spec={"Fo": [["5/2", "5/2", cut["rule"]]]})["Fo"]
        assert set(as_entries(fam)) == {entries[i] for i in order[:cut["N"]]} and len(fam) == cut["N"]


def test_chain_rules_and_filters():
    assert ch.parse_chain("T:c<=1,kind=111") == ("t", [("c", "<=", 1), ("kind", "=", "111")])
    assert ch.rule_of("t", 7, [("c", "<=", 1)], 10) == "any:any:7:any:1"
    assert ch.rule_of("c", 2, [("t", "<=", 8), ("kind", "=", "112")], 10) == "112k:any:8:any:2"
    assert ch.rule_of("a", 0, [], 10) == "any:any:10:0:any"
    assert ch.rule_of("t", 7, [("b", "<=", 1)], 10) == "any:any:7:any:any:1"       # the sixth field caps electron 2
    assert ch.rule_of("b", 0, [("a", "<=", 1)], 10) == "any:any:10:1:any:0"
    for bad in ("x", "t:c<1", "t:kindd=1", "t:q<=2"):
        with pytest.raises(ValueError):
            ch.parse_chain(bad)
    # the stored upper triangle
    n = 5
    tri = [(i, j) for i in range(n) for j in range(i, n)]
    assert all(tri[ch.tri_index(i, j, n)] == (min(i, j), max(i, j)) for i in range(n) for j in range(n))


def test_reading_of_one_added_pole():
    """A cut that adds one pole of weight -0.3 sigma^2 at omega_0 to the base: the change of kPt is
    -0.3 sigma^2 k/(omega_0 + k), and k_half is omega_0."""
    om0, sg0 = np.array([0.5, 3.0, 40.0]), np.array([0.1, -0.2, 0.05])
    om, sg = np.append(om0, 61.0), np.append(sg0, 0.02)
    r = ch.reading("Fo", om, sg, om0, sg0)
    want = -0.3 * 0.02**2 * ch.KS / (61.0 + ch.KS)
    assert np.allclose(r["dkPt"], want, rtol=1e-9, atol=0)
    assert abs(r["dclosure"] / (-0.3 * 0.02**2) - 1) < 1e-9 and abs(r["lowest_omega"] - 0.5) < 1e-15
    assert abs(ch.ex.k_half({"families": {"Fo": {"omegas": om.tolist(), "sigma": sg.tolist()}}},
                            {"families": {"Fo": {"omegas": om0.tolist(), "sigma": sg0.tolist()}}}, "Fo", top=1e9) / 61.0 - 1) < 1e-6


def stored():
    return sorted(CHAIN_ROWS.glob("*.json"))


@pytest.mark.parametrize("path", stored(), ids=lambda p: p.stem)
def test_stored_chains_add_weight_cut_by_cut_and_agree_on_the_whole_set(path):
    d = json.loads(path.read_text())
    assert d["driver"] == "el3_p_chain.py" and "no value" in d["label"]
    assert abs(d["norm_check"]) < 1e-7 and abs(d["L2"] - 2) < 1e-10 and d["split_error"] < 1e-12
    whole = []
    for c in d["chains"]:
        # the factor is used in doubles: 1e-40 is far below their rounding (the chains to power 24 reach 9e-49
        # at 256 bits and give the same doubles at 512, S6_Fo_b55_T24a2b2_p512.json)
        assert c["orthonormality"] < 1e-40 and c["base"]["N"] == d["base_N"]
        ns = [d["base_N"]] + [x["N"] for x in c["cuts"]]
        assert all(a < b for a, b in zip(ns, ns[1:])) and ns[-1] == c["N"] <= d["superset_N"]
        closure = [c["base"]["closure_SS"]] + [x["closure_SS"] for x in c["cuts"]]
        lowest = [c["base"]["lowest_omega"]] + [x["lowest_omega"] for x in c["cuts"]]
        # each cut holds the one before: the squared norm of the projection grows, the lowest state does not rise,
        # and the family never holds more than its direct part of <S|S>
        assert all(b >= a * (1 - 1e-11) for a, b in zip(closure, closure[1:])) and closure[-1] <= d["direct_SS"] * (1 + 1e-9)
        # (the eigenvalues come from eigh in doubles on a spectrum that reaches 1e8, so a lowest omega is good
        # to about 1e-8 only: two orderings of one set of functions differ by that much)
        assert all(b <= a + 1e-7 for a, b in zip(lowest, lowest[1:]))
        for x in c["cuts"]:
            assert x["negative_omegas"] == 0 and x["dclosure"] <= 1e-12
            assert abs(x["dkPt"][-1] - x["dclosure"]) < 0.2 * abs(x["dclosure"]) + 1e-7
        if c["N"] == d["superset_N"]:
            whole.append(c["cuts"][-1])
    # every chain that ends with the whole superset describes the same space; the orderings differ by the
    # rounding of eigh in doubles (measured: 1.5e-9 in kPt, 5e-8 in a fitted limit)
    for x in whole[1:]:
        assert np.allclose(x["dkPt"], whole[0]["dkPt"], rtol=1e-6, atol=2e-8)
        assert abs(x["fitted_LW_G9"] - whole[0]["fitted_LW_G9"]) < 1e-6 and abs(x["lowest_omega"] - whole[0]["lowest_omega"]) < 1e-7


def test_the_chain_by_total_power_gives_run_19s_rows_again():
    """The cuts at total power 4, 6 and 8 of the 3F^o chain are the families of run 19's partial rows
    S6_Fo_dp35_T4_b55_4, _6, _8, each built by el3_p_pl3.build on its own: the same readings."""
    path = CHAIN_ROWS / "S6_Fo_b55_T10.json"
    if not path.exists():
        pytest.skip("the stored chain file of run 20 is not there")
    import el3_p_explore_run19 as ex
    d = json.loads(path.read_text())
    chain = next(c for c in d["chains"] if c["chain"] == "t")
    by = {x["value"]: x for x in chain["cuts"]}
    steps = {s["row"]: s for s in ex.bulk_steps()}
    for power, added in ((4, 30), (6, 128), (8, 290)):
        s, x = steps[f"S6_Fo_dp35_T4_b55_{power}"], by[power]
        assert x["N"] - d["base_N"] == added == s["N"][1] - s["N"][0] and x["rule"] == f"any:any:{power}:any:any"
        assert np.allclose(x["dkPt"], s["dkPt"], rtol=1e-6, atol=5e-9)        # measured: 5e-10 at most
        assert abs(x["lowest_omega"] - s["lowest_omega"][1]) < 1e-7 and abs(chain["base"]["lowest_omega"] - s["lowest_omega"][0]) < 1e-7
        assert abs(x["fitted_LW_G9"] - s["fitted_LW_G9"]) < 1e-6 and abs(x["fitted_L_M"] - s["fitted_L_M"]) < 1e-6
        assert abs(x["dE0_3000"] - s["dE0_3000"]) < 1e-6                       # measured: 1e-8


def test_run_20_the_two_selections_of_3Po_hold_the_same_weight_and_the_offset_is_below_the_u_of_A3():
    """Differences of stored partial rows and one pointwise reading (el3_p_explore_run20.py); no E0(K), no fit of
    a row, no value. The 3P^o family with both of run 19's selections holds each of them, so it holds at least
    the weight of either; it holds far less than their sum (the two pick up the same weight). The steps are the
    same at the states Omega = 6 and 10. On the whole row at Omega = 10 with the three odd families enlarged the
    offset of run 18 is below rule A3P's u for A_3."""
    import el3_p_explore_run20 as ex20
    steps = {(s["base"], s["row"], s["family"]): s for s in ex20.ex.bulk_steps(ex20.PAIRS)}
    both = steps[("S6_Po_dp35_T4", "S6_Po_dp35_T4_b55_6_b1s6", "Po")]
    one = steps[("S6_Po_dp35_T4", "S6_Po_dp35_T4_b55_6", "Po")]
    two = steps[("S6_Po_dp35_T4", "S6_Po_dp35_T4_b1s6", "Po")]
    assert both["dclosure"] <= min(one["dclosure"], two["dclosure"]) + 1e-12 < 0
    assert abs(both["dkPt"][-1]) < 0.75 * abs(one["dkPt"][-1] + two["dkPt"][-1])
    for fam, lo in (("Po", both), ("Do", steps[("S6_Do_dp35_T2", "S6_Do_dp35_T2_b55_6", "Do")])):
        hi = steps[("S10_PoDoFo_dp35", "S10_PoDo_dp35_b55_6_b1s6", fam)]
        assert abs(hi["dkPt"][-1] / lo["dkPt"][-1] - 1) < 1e-2 and hi["negative_omegas"] == 0
    offs = ex20.offsets()
    assert len(offs) >= 3
    k = list(ex20.ex.KOFF)
    at = [o["offset"][k.index(1e4)] for o in offs]
    assert all(b < a for a, b in zip(at, at[1:])) and at[-1] > 0
    _, cu = drv.constants()
    assert at[0] > 3 * cu["A3"] and at[2] < cu["A3"]
    # every whole row passes the built-in checks of its parts
    for o in offs:
        assert o["checks"]["check3"] < 1e-7 and abs(o["checks"]["trk"] - 2) < 1e-3
        assert o["checks"]["negative_omegas"] == {"Po": 0, "Do": 0, "Fo": 0, "Se": 1, "Pe": 0, "De": 0}


def test_run_20_the_cuts_at_high_powers_of_r12_are_read_only_as_far_as_two_quadrature_orders_agree():
    """The chains of 3F^o's second pair to total power 24 (powers of both electrons capped), at quadrature orders
    8 and 10 with the same exact matrices (el3_p_explore_run20.chain_summary; differences of partial rows, no
    value). Up to power 18 the two orders agree on the fitted limit to 2e-5; from there the difference grows by a
    factor of 4 to 5 per power and at power 20 it is more than half of the step itself, so those cuts are not
    read. The exact part at 512 bits in place of 256 changes nothing: the limit is in the source vectors, which
    are quadratures in doubles. Inside the range that is read the steps keep falling slowly (each at least 0.75
    of the one before): the direction is not closed at power 18."""
    import el3_p_explore_run20 as ex20
    _, out = ex20.chain_summary()
    wide, narrow = out[("S6_Fo_b55_T24a2b2", "t")], out[("S6_Fo_b55_T24a2b2", "t:a<=1,b<=1")]
    assert (wide["clean_to"], narrow["clean_to"]) == (18, 19)
    p = wide["powers"]
    assert max(wide["gap"][:p.index(18) + 1]) < 2e-5 and max(narrow["gap"][:p.index(19) + 1]) < 2e-5
    assert wide["gap"][p.index(20)] > 2e-4 and wide["gap"][p.index(24)] > 5e-2
    growth = [b / a for a, b in zip(wide["gap"][p.index(16):], wide["gap"][p.index(17):p.index(23)])]
    assert all(2.5 < g < 6 for g in growth)
    assert out["precision"] < 1e-12
    f = wide["fitted_8"][:p.index(18) + 1]
    steps = [b - a for a, b in zip(f, f[1:])]
    assert all(0.75 * a < b < a for a, b in zip(steps, steps[1:])) and steps[-1] > 5e-4
    # with both electrons capped at 2 the pair holds, at power 14, the fitted limit of the set capped on electron
    # 1 only (594 functions against 198) to 1e-4
    alone = out[("S6_Fo_b55_T14a2", "t")]
    assert abs(alone["fitted"][-1] - wide["fitted_8"][p.index(14)]) < 1e-4


def test_run_20_the_source_vectors_of_two_quadrature_orders_differ_far_above_rounding():
    """What limits the cuts at high powers of r12 (the test above): the source vectors of the superset to power 24
    at quadrature orders 8 and 10, compared entry by entry (el3_p_explore_run20.vector_orders; the supersets are
    outside the repository, the comparison is stored). At every total power the relative difference is between
    1e-12 and 1e-8, far above the rounding of doubles, and it grows with the power: the error is the quadrature
    rule's."""
    import el3_p_explore_run20 as ex20
    d = json.loads(ex20.VECTORS.read_text())
    assert d["orders"] == [8, 10] and d["superset_N"] == 982 and d["base_N"] == 604 and "no value" in d["label"]
    assert abs(d["norm_check"][0]) < 1e-11 and abs(d["norm_check"][1]) < 1e-12
    for v in d["vectors"].values():
        powers = sorted(v["added"], key=int)
        assert powers == [str(t) for t in range(4, 25)]
        assert all(1e-12 < v["added"][t]["median"] <= v["added"][t]["largest"] < 1e-8 for t in powers)
        assert v["added"]["24"]["median"] > 10 * v["added"]["4"]["median"]
        assert 1e-12 < v["base"]["median"] < 1e-10
    assert ex20.vector_summary()
