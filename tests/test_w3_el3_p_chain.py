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
    fam = d["family"]
    even = fam in drv.EVEN                  # run 22: the weights (2/10) alpha_u alpha_v of an even family have no sign
    key = "uv" if even else "SS"
    for c in d["chains"]:
        # the factor is used in doubles: 1e-40 is far below their rounding (the chains to power 24 reach 9e-49
        # at 256 bits and give the same doubles at 512, S6_Fo_b55_T24a2b2_p512.json)
        assert c["orthonormality"] < 1e-40 and c["base"]["N"] == d["base_N"]
        ns = [d["base_N"]] + [x["N"] for x in c["cuts"]]
        assert all(a < b for a, b in zip(ns, ns[1:])) and ns[-1] == c["N"] <= d["superset_N"]
        closure = [c["base"]["closure_" + key]] + [x["closure_" + key] for x in c["cuts"]]
        lowest = [c["base"]["lowest_omega"]] + [x["lowest_omega"] for x in c["cuts"]]
        if not even:
            # each cut holds the one before: the squared norm of the projection grows, and the family never holds
            # more than its direct part of <S|S>
            assert all(b >= a * (1 - 1e-11) for a, b in zip(closure, closure[1:])) and closure[-1] <= d["direct_SS"] * (1 + 1e-9)
        # the lowest state does not rise (the eigenvalues come from eigh in doubles on a spectrum that reaches
        # 1e8, so a lowest omega is good to about 1e-8 only: two orderings of one set of functions differ by that much)
        assert all(b <= a + (1e-6 if fam == "Po" else 1e-7) for a, b in zip(lowest, lowest[1:]))
        for x in c["cuts"]:
            if fam == "Se":                 # the 2^3S state lies below 2^3P: one negative omega, and only one
                assert x["negative_omegas"] == 1 and -0.05 < x["lowest_omega"] < -0.03
            elif fam == "Po":               # the 2^3P state itself, at zero within the rounding of eigh in doubles
                # (measured: -3e-10 to +2e-7 on a spectrum that reaches 1e9), on either side
                assert x["negative_omegas"] <= 1 and abs(x["lowest_omega"]) < 1e-6
            else:
                assert x["negative_omegas"] == 0
            if not even:
                assert x["dclosure"] <= 1e-12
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
    """The source vectors of the superset to power 24 at quadrature orders 8 and 10, compared entry by entry
    (el3_p_explore_run20.vector_orders; the supersets are outside the repository, the comparison is stored). At
    every total power the relative difference is between 1e-12 and 1e-8, far above the rounding of doubles, and
    it grows with the power: this difference is the quadrature rule's error.
    Run 20 took it for what limits the cuts at high powers of r12 (the test above). Run 21 found that wrong: the
    rule's error is common to nearly dependent functions and is not amplified; the rounding of the sums is (the
    test of run 21 at the end of this file)."""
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


# ------------------------------------------------------------------------------------------------
# Run 21: the guard for nearly dependent families (the noise of the source vector; NOTES.md section 29)
# ------------------------------------------------------------------------------------------------
def hilbert_chain(n=9, n0=3):
    """A made-up nearly dependent family: the monomials x^0 .. x^(n-1) on [0, 1] (the overlap is the Hilbert
    matrix, exact; H is the multiplication by x, whose pseudo-energies lie between 0 and 1), E = -1/2, and the
    source vector of the function 1/(1 + x) by a midpoint sum."""
    import flint
    S = flint.fmpq_mat(n, n, [flint.fmpq(1, i + j + 1) for i in range(n) for j in range(n)])
    H = flint.fmpq_mat(n, n, [flint.fmpq(1, i + j + 2) for i in range(n) for j in range(n)])
    x = (np.arange(20000) + 0.5) / 20000
    v = np.array([np.mean(x**i / (1 + x)) for i in range(n)])
    return S, H, v, list(range(n0, n + 1))


def test_linear_readings_are_the_readings_of_a_cut_against_its_base():
    """The guard propagates changes of weights through el3_p_pl3.linear_readings. On made-up poles it gives what
    `reading` gives for a cut against a base: both are linear in the weights -(3/10) sigma^2."""
    rng = np.random.default_rng(21)
    om0, sg0 = np.sort(rng.uniform(0.1, 50, 6)), rng.normal(size=6)
    om, sg = np.sort(rng.uniform(0.1, 5000, 9)), rng.normal(size=9)
    r = ch.reading("Fo", om, sg, om0, sg0)
    lr = drv.linear_readings(np.concatenate([om, om0]), np.concatenate([-0.3 * sg**2, 0.3 * sg0**2]), ch.KS)
    assert np.allclose(r["dkPt"], lr["kPt"], rtol=1e-12, atol=1e-12)
    for a, b in (("dclosure", "closure"), ("dE0_3000", "E0_3000"), ("fitted_LW_G9", "fitted_LW_G9"), ("fitted_L_M", "fitted_L_M")):
        assert abs(r[a] - lr[b]) < 1e-10 * max(1.0, abs(r[a]))
    # and a change of the projections: the linear and the quadratic part together are the change of the reading
    dsg, dsg0 = 1e-3 * rng.normal(size=9), 1e-3 * rng.normal(size=6)
    poles, changes = ch.reading_change(om, sg, [dsg], om0, sg0, [dsg0])
    r2 = ch.reading("Fo", om, sg + dsg, om0, sg0 + dsg0)
    both = drv.linear_readings(poles, changes[0][0] + changes[0][1], ch.KS)
    assert np.allclose(np.array(r2["dkPt"]) - np.array(r["dkPt"]), both["kPt"], rtol=1e-9, atol=1e-12)
    assert abs((r2["fitted_LW_G9"] - r["fitted_LW_G9"]) - both["fitted_LW_G9"]) < 1e-9 * abs(r["fitted_LW_G9"])
    # an even family's weights (2/10) alpha_u alpha_v
    lin, quad = drv.weight_changes(sg, dsg, om, 2 * dsg, factor=0.2)
    assert np.allclose(lin + quad, 0.2 * ((sg + dsg) * (om + 2 * dsg) - sg * om), rtol=1e-12, atol=1e-15)


def test_the_noise_of_a_nearly_dependent_family_is_the_exactly_known_one():
    """On the Hilbert matrix the closure's noise is known in closed form from the exact inverse: for independent
    errors eps v_i xi_i of the vector, the part linear in the error has the variance
    4 eps^2 sum_i v_i^2 (g_i - g0_i)^2 with g = S^-1 v of the cut and g0 of the base, and the quadratic part has
    the mean eps^2 sum_i v_i^2 [(S^-1)_ii - (S0^-1)_ii] (times the -(3/10) of the weights). The chain's Monte
    Carlo estimate (many draws here) gives both; the quadratic part grows by orders of magnitude from cut to cut."""
    import flint
    S, H, v, cuts = hilbert_chain()
    eps, draws = 1e-9, 600
    noise = drv.noise_vectors(v, eps, draws, seed=3)
    spectra, info = ch.chain_spectra(S, H, -0.5, [v] + noise, cuts, prec=512)
    om0, sg0, d0 = spectra[0][0], spectra[0][1][0], spectra[0][1][1:]
    n0 = cuts[0]
    S0inv = flint.fmpq_mat(n0, n0, [S[i, j] for i in range(n0) for j in range(n0)]).inv()
    g0 = np.array([float(sum(S0inv[i, j] * flint.fmpq(*float(v[j]).as_integer_ratio()) for j in range(n0))) for i in range(n0)])
    seen = []
    for k, (om, proj) in zip(cuts[1:], spectra[1:]):
        poles, changes = ch.reading_change(om, proj[0], proj[1:], om0, sg0, d0)
        nz = drv.noise_summary(poles, changes, ch.KS)
        Sinv = flint.fmpq_mat(k, k, [S[i, j] for i in range(k) for j in range(k)]).inv()
        g = np.array([float(sum(Sinv[i, j] * flint.fmpq(*float(v[j]).as_integer_ratio()) for j in range(k))) for i in range(k)])
        g[:n0] -= g0
        diag = np.array([float(Sinv[i, i]) for i in range(k)])
        diag[:n0] -= np.array([float(S0inv[i, i]) for i in range(n0)])
        linear = 0.3 * 2 * eps * np.sqrt(np.sum(v[:k]**2 * g**2))
        bias = -0.3 * eps**2 * np.sum(v[:k]**2 * diag)
        assert abs(nz["bias"]["closure"] / bias - 1) < 0.15, (k, nz["bias"]["closure"], bias)
        # the root mean square of the whole change: the linear part and the quadratic part, whose own root mean
        # square lies between its mean (many directions) and sqrt(3) times it (one nearly dependent direction)
        low, high = np.hypot(linear, bias), np.hypot(linear, np.sqrt(3) * bias)
        assert 0.85 * low < nz["rms"]["closure"] < 1.15 * high, (k, nz["rms"]["closure"], linear, bias)
        assert nz["bias"]["closure"] < 0 and nz["largest"]["closure"] >= nz["rms"]["closure"]
        seen.append((nz["rms"]["closure"], abs(bias)))
    # the part linear in the error grows slowly (the projection of a smooth function has moderate coefficients);
    # the quadratic part, the spurious weight, is multiplied by more than 10 by each further monomial and takes
    # over at the last cut
    assert all(b[1] > 10 * a[1] for a, b in zip(seen, seen[1:])) and seen[-1][1] > 1e5 * seen[0][1]
    assert seen[0][0] > 1e4 * seen[0][1] and seen[-1][0] < 3 * seen[-1][1] and seen[-1][0] > 5 * seen[0][0]
    # the same seed gives the same draws; another size of the error scales them
    again = drv.noise_vectors(v, eps, 3, seed=3)
    assert all(np.array_equal(a, b) for a, b in zip(again, noise[:3]))
    assert np.allclose(drv.noise_vectors(v, 10 * eps, 3, seed=3)[2], 10 * noise[2], rtol=1e-12)


def test_a_cut_is_read_only_while_noise_and_gap_stay_below_a_share_of_its_step():
    cuts = [{"value": 4, "fitted_LW_G9": 0.0100, "noise": {"rms": {"fitted_LW_G9": 1e-6}}},
            {"value": 5, "fitted_LW_G9": 0.0150, "noise": {"rms": {"fitted_LW_G9": 1e-5}}, "gap": {"fitted_LW_G9": -2e-4}},
            {"value": 6, "fitted_LW_G9": 0.0180, "noise": {"rms": {"fitted_LW_G9": 2e-4}}},
            {"value": 7, "fitted_LW_G9": 0.0380, "noise": {"rms": {"fitted_LW_G9": 2e-4}}}]
    assert ch.mark_read(cuts) == 5 and [c["read"] for c in cuts] == [True, True, False, False]
    cuts[1]["gap"]["fitted_LW_G9"] = -3e-4                    # the measured gap alone stops the reading
    assert ch.mark_read(cuts) == 4 and [c["read"] for c in cuts] == [True, False, False, False]
    # each measure alone (a cut without the measure is passed over); the marks stay as they were
    assert ch.mark_read(cuts, use=("noise",), mark=False) == 5 and ch.mark_read(cuts, use=("gap",), mark=False) is None
    cuts[0]["gap"] = {"fitted_LW_G9": 1e-7}
    assert ch.mark_read(cuts, use=("gap",), mark=False) == 4
    assert [c["read"] for c in cuts] == [True, False, False, False]
    plain = [{"value": 4, "fitted_LW_G9": 0.01}]
    assert ch.mark_read(plain) is None and "read" not in plain[0]


def made_up_superset(v, n0=3):
    """The Hilbert chain as a superset file of el3_p_chain.py: three base functions and one added function for
    each total power 4, 5, ... (the made-up functions carry only powers of r12)."""
    S, H, _, _ = hilbert_chain(len(v), n0)
    n = len(v)
    tri = lambda A: [(int(A[i, j].p), int(A[i, j].q)) for i in range(n) for j in range(i, n)]  # noqa: E731
    basis = [("111", 0, 0, i, "5/2", "5/2") for i in range(n0)] + [("111", 0, 0, 4 + i, "5/2", "5/2") for i in range(n - n0)]
    return {"header": {"state": "made up", "omega_s": 0, "N_state": 1, "omega": 0, "spectators": ["none"], "order": 8,
                       "points": 20000, "norm_check": 0.0},
            "family": "Fo", "pair": ["5/2", "5/2"], "tmax": 3 + n - n0, "n0": n0, "rule": "any:any:%d" % (3 + n - n0),
            "caps": [], "basis": basis, "S": tri(S), "H": tri(H), "vectors": {"S": np.asarray(v, float)},
            "direct": {"SS": 1.0}, "unit": 1.0, "contraction": 1, "E_str": "-0.5", "seconds": {"vectors": 0.0, "matrices": 0.0}}


def test_the_guard_of_a_chain_on_a_made_up_superset(tmp_path):
    """The whole path of `chain` with the guard, on the Hilbert chain: a second vector of the same functions
    (--second) and model errors (--noise-eps). (a) `gap` is the change of each reading when the second vector is
    used in place of the first: the same chain run on the second vector gives it by subtraction. (b) With
    --noise-eps second the model errors have the sizes of the entries' differences. (c) Every cut is marked read
    or not, the limits by each measure alone are stored, and the table prints them."""
    import argparse
    import pickle
    S, H, v, cuts = hilbert_chain()
    rng = np.random.default_rng(8)
    v2 = v * (1 + 1e-7 * rng.standard_normal(v.size))
    paths = []
    for name, vec in (("first", v), ("second", v2)):
        paths.append(tmp_path / f"{name}.pkl")
        paths[-1].write_bytes(pickle.dumps(made_up_superset(vec)))

    def run(cache, second, eps, out):
        return ch.chains(argparse.Namespace(cache=str(cache), chain=["t"], workers=1, prec=256, noise_eps=eps, noise_draws=8,
                                            second=second and str(second), append=False, out=str(tmp_path / out)))

    a = run(paths[0], paths[1], "1e-9", "a.json")["chains"][0]
    b = run(paths[1], None, "0", "b.json")["chains"][0]
    assert len(a["cuts"]) == len(cuts) - 1 and "noise" not in b and "read_to" not in b and "read" not in b["cuts"][0]
    assert a["noise"] == {"eps": 1e-9, "draws": 8, "seed": drv.NOISE_SEED} and a["second"]["order"] == 8
    for x, y in zip(a["cuts"], b["cuts"]):
        assert x["rule"] == y["rule"] and isinstance(x["read"], bool)
        for key, name in (("fitted_LW_G9", "fitted_LW_G9"), ("fitted_L_M", "fitted_L_M"), ("dE0_3000", "E0_3000"), ("dclosure", "closure")):
            # (the subtraction of two readings is good to the rounding of the fits, about 1e-13 here)
            assert abs((y[key] - x[key]) - x["gap"][name]) < 5e-12 + 1e-3 * abs(x["gap"][name]), (x["value"], key)
        assert np.allclose(np.array(y["dkPt"]) - np.array(x["dkPt"]), x["gap"]["kPt"], rtol=1e-3, atol=5e-12)
        assert x["noise"]["rms"]["fitted_LW_G9"] > 0 and x["noise"]["bias"]["closure"] < 0
    assert set(a["read_to_by"]) == {"noise", "gap"} and a["read_to"] in [None] + [c["value"] for c in a["cuts"]]
    # the model with the entries' own differences as sizes: the same order of magnitude as the measured gap of
    # the closure at the last cut, where one nearly dependent direction holds the error
    c = run(paths[0], paths[1], "second", "c.json")["chains"][0]
    assert c["noise"]["eps"] == "second"
    last = c["cuts"][-1]
    assert 0.03 < last["noise"]["rms"]["closure"] / abs(last["gap"]["closure"]) < 30
    with pytest.raises(ValueError, match="needs --second"):
        run(paths[0], None, "second", "d.json")
    text = ch.table(tmp_path / "a.json")
    assert "guard" in text and "noise" in text and "gap" in text and "read to t = " in text
    other = made_up_superset(v[:-1])
    (tmp_path / "other.pkl").write_bytes(pickle.dumps(other))
    with pytest.raises(ValueError, match="other functions"):
        run(paths[0], tmp_path / "other.pkl", "1e-9", "e.json")


def test_run_21_the_rounding_of_the_sums_limits_the_cuts_and_the_rules_own_error_does_not():
    """Run 20's chain of 3F^o's second pair to total power 24, read with the guard (el3_p_explore_run21.summary;
    differences of partial rows and of source vectors, no value). The source vector was computed four times: at
    quadrature orders 8 and 10, each summed in two orders.
    (a) Two summations of one rule differ by rounding (below 1e-15 of an entry); the two orders differ by 1e-12
        to 1e-8, a million times more.
    (b) If the difference between the orders were independent from entry to entry, the cuts would be useless
        from power 10 on: that model overshoots the measured change between the orders by more than 100 at
        every power and by more than 1e8 at power 18. The rule's error is common to nearly dependent functions.
    (c) The same rule summed in another order changes the fitted limit by 1e-5 at power 18 and by more than
        0.01 at power 24: 0.1 to 2 of what the other order does, so that change is rounding too. Independent
        errors of the size of the entries' differences give it within a factor of 50 at every power from 8 on.
    (d) Two builds of order 10 against the same order 8: the changes agree where they are small (to 3 % up to
        power 7: the rule's error, below 1e-8) and differ by more than a quarter of their size from power 16 on.
    (e) The guard's default, independent errors of 5e-16 of each entry, is within a factor of 5 of the measured
        change between two summations at every power from 10 to 20, and reads the chain as far as run 20 read it
        by comparing two orders: to power 18, and to 19 with both electrons' powers capped at 1."""
    import el3_p_explore_run21 as ex21
    d = json.loads(ex21.VECTORS.read_text())
    assert d["superset_N"] == 982 and d["base_N"] == 604 and "no value" in d["label"]
    for pair, low, high in (("o8:o8b", 1e-17, 1e-15), ("o10:o10b", 1e-17, 1e-15), ("o8:o10", 1e-12, 1e-8), ("o8b:o10b", 1e-12, 1e-8)):
        assert not d["pairs"][pair]["same_bits"]
        assert all(low < v["median"] < high for v in d["pairs"][pair]["added"].values()), pair
    s = ex21.summary("t")
    p = s["order"]["powers"]
    assert p == list(range(4, 25))
    ratio = {k: np.array(v["noise"]) / np.abs(np.array(v["gap"])) for k, v in s.items()}
    gap = {k: np.abs(np.array(v["gap"])) for k, v in s.items()}
    for key in ("order", "order_sizes"):                                                         # (b)
        assert ratio[key].min() > 100 and ratio[key][p.index(18)] > 1e8
        assert s[key]["read_to_noise"] in (9, 10) and s[key]["read_to_gap"] == 18
    assert s["order"]["eps"] == 1e-10 and s["order_sizes"]["eps"] == "second"
    for key in ("sum8", "sum10"):                                                                # (c)
        assert gap[key][p.index(10)] < 1e-8 and 5e-6 < gap[key][p.index(18)] < 5e-5 and gap[key][p.index(24)] > 1e-2
        assert 0.3 < ratio[key][p.index(8):].min() and ratio[key][p.index(8):].max() < 50
        assert s[key]["read_to_noise"] == 18 and s[key]["read_to_gap"] in (18, 19)
    # the change of order is itself rounding at high powers: from power 20 to 23 the two summations of order 10
    # differ by 0.5 to 2 of the change from order 8 to (one of) them, and the two summations of order 8 by 0.1
    # to 1.5 of the change from order 8 to the other one
    for t in (20, 21, 22, 23):
        assert 0.5 < gap["sum10"][p.index(t)] / gap["order"][p.index(t)] < 2
        assert 0.1 < gap["sum8"][p.index(t)] / gap["order_b"][p.index(t)] < 1.5
    a, b = np.array(s["order"]["gap"]), np.array(s["order_b"]["gap"])                            # (d)
    rel = np.abs(a - b) / np.maximum(np.abs(a), np.abs(b))
    assert rel[:p.index(8)].max() < 0.03 and np.abs(a[:p.index(8)]).max() < 1e-8 and rel[p.index(16):].min() > 0.25
    assert s["order_b"]["eps"] == drv.NOISE_EPS == 5e-16                                         # (e)
    flat = np.array(s["order_b"]["noise"])
    for key in ("sum8", "sum10"):
        r = flat[p.index(10):p.index(20) + 1] / gap[key][p.index(10):p.index(20) + 1]
        assert 0.2 < r.min() and r.max() < 5, (key, r)
    assert 1e-5 < flat[p.index(18)] < 3e-5 and flat[p.index(24)] > 0.1
    assert s["order_b"]["read_to_noise"] == 18 and ex21.summary("t:a<=1,b<=1")["order_b"]["read_to_noise"] == 19
    # every file holds run 20's cuts: the fitted limits to power 18 agree with run 20's stored chain to 3e-5
    import el3_p_explore_run20 as ex20
    old = [c["fitted_LW_G9"] for c in ex20.chain("S6_Fo_b55_T24a2b2", "t")["cuts"]]
    for key, v in s.items():
        assert max(abs(x - y) for x, y in zip(v["fitted"][:p.index(18) + 1], old)) < 3e-5, key
    assert max(abs(x - y) for x, y in zip(s["order"]["fitted"], old)) < 1e-7        # the same bits of the order-8 vector
    assert ex21.main()


def test_run_21_the_second_pair_of_3Do_needs_high_powers_of_r12_and_more_of_the_electrons_than_3Fo():
    """3D^o's functions on the pair (5/2, 5/2), read with the guard on (differences of partial rows at the
    state Omega = 6; no value). (a) The chain tool on this family gives run 19's partial row again: the cut at
    total power 6 of every function of the pair is S6_Do_dp35_T2_b55_6, built on its own. (b) At total power 8
    a cap of 2 on the power of r12 holds half of the weight; a cap of 2 on either electron's power holds 89 to
    90 % (in 3F^o 98 to 99 %), a cap of 4 at least 98 %. (c) With both electrons capped at 2 the direction is
    read to total power 16: +0.00152 in the fitted limit, the last steps each 0.8 to 0.9 of the one before, the
    noise below 0.2 % of every step; its cuts to power 8 are those of the full superset under the same caps."""
    d = json.loads((CHAIN_ROWS / "S6_Do_b55_T8.json").read_text())
    assert d["family"] == "Do" and d["base_N"] == 280 and d["superset_N"] == 425
    chains = {c["chain"]: c for c in d["chains"]}
    full = chains["t"]["cuts"]
    rows = ROOT / "helium/w3/el3_p_pl3_rows"
    row, base = (json.loads((rows / f"{n}.json").read_text()) for n in ("S6_Do_dp35_T2_b55_6", "S6_Do_dp35_T2"))
    cut6 = next(c for c in full if c["value"] == 6)
    assert cut6["N"] == row["families"]["Do"]["N"] == 344 and cut6["rule"] == "any:any:6:any:any"                # (a)
    assert abs(cut6["fitted_LW_G9"] - drv.fitted_step(row, base, "LW", "G9", family="Do")) < 1e-7
    assert abs(cut6["dE0_3000"] - drv.PREF * (drv.low_integral(row, 3000, family="Do") - drv.low_integral(base, 3000, family="Do"))) < 1e-7

    def share(text, value):
        return next(c for c in chains[text]["cuts"] if c["value"] == value)["dkPt"][-1] / full[-1]["dkPt"][-1]

    assert abs(full[-1]["dkPt"][-1] + 2.566e-5) < 1e-8 and abs(full[-1]["fitted_LW_G9"] - 0.001215) < 1e-6      # (b)
    assert 0.45 < share("c", 2) < 0.55 and 0.90 < share("c", 4) < 0.95 and share("c", 6) > 0.99
    assert 0.87 < share("a", 2) < 0.90 and 0.89 < share("b", 2) < 0.92
    assert share("a", 4) > 0.98 and share("b", 4) > 0.98 and 0.78 < share("t:a<=2,b<=2", 8) < 0.82
    assert all(c["read"] for ch in d["chains"] for c in ch["cuts"])
    g = json.loads((CHAIN_ROWS / "S6_Do_b55_T16a2b2_guard.json").read_text())                                    # (c)
    t = next(c for c in g["chains"] if c["chain"] == "t")
    f = [c["fitted_LW_G9"] for c in t["cuts"]]
    steps = [b - a for a, b in zip(f, f[1:])]
    assert [c["value"] for c in t["cuts"]] == list(range(4, 17)) and abs(f[-1] - 0.001518) < 2e-6
    assert all(0.8 < b / a < 0.9 for a, b in zip(steps[-4:], steps[-3:]))
    assert t["read_to"] == 16 and t["read_to_by"] == {"noise": 16, "gap": 16}
    assert all(max(c["noise"]["rms"]["fitted_LW_G9"], abs(c["gap"]["fitted_LW_G9"])) < 0.002 * s for c, s in zip(t["cuts"][1:], steps))
    for x, y in zip(chains["t:a<=2,b<=2"]["cuts"], t["cuts"]):
        assert x["rule"] == y["rule"] and x["N"] - 280 == y["N"] - 280 and abs(x["fitted_LW_G9"] - y["fitted_LW_G9"]) < 1e-7


def test_run_21_addendum_in_3Do_caps_of_3_on_the_electrons_hold_what_caps_of_4_hold():
    """3D^o's second pair to total power 16 with both electrons' powers capped at 4 (585 functions in all;
    differences of partial rows at the state Omega = 6; no value), with the chains capped at (4, 3), (3, 3) and
    (2, 2) read from the same build. Caps of 4 hold 98 % of what every function holds at power 8; caps of 3
    hold the fitted limit of the caps of 4 to 2e-5 at power 16, caps of 2 fall short by 1.3e-4. The steps fall
    by 0.8 to 0.9 per power at the end, every cut is read, and the chain capped at (2, 2) is the one of the
    superset that was built with those caps."""
    d = json.loads((CHAIN_ROWS / "S6_Do_b55_T16a4b4_guard.json").read_text())
    chains = {c["chain"]: c for c in d["chains"]}
    wide, mid, narrow = (chains[k]["cuts"] for k in ("t", "t:a<=3,b<=3", "t:a<=2,b<=2"))
    assert d["superset_N"] == 585 and d["base_N"] == 280 and [c["value"] for c in wide] == list(range(4, 17))
    assert abs(wide[-1]["fitted_LW_G9"] - 0.001647) < 2e-6 and abs(wide[-1]["dkPt"][-1] + 2.833e-5) < 1e-8
    assert abs(mid[-1]["fitted_LW_G9"] - wide[-1]["fitted_LW_G9"]) < 2e-5 and mid[-1]["N"] - 280 == 204
    assert abs(chains["t:b<=3"]["cuts"][-1]["fitted_LW_G9"] - wide[-1]["fitted_LW_G9"]) < 1e-5
    assert 1.0e-4 < wide[-1]["fitted_LW_G9"] - narrow[-1]["fitted_LW_G9"] < 1.5e-4
    full = next(c for c in json.loads((CHAIN_ROWS / "S6_Do_b55_T8.json").read_text())["chains"] if c["chain"] == "t")["cuts"][-1]
    w8 = next(c for c in wide if c["value"] == 8)
    assert 0.975 < w8["fitted_LW_G9"] / full["fitted_LW_G9"] < 0.99 and 0.975 < w8["dkPt"][-1] / full["dkPt"][-1] < 0.99
    old = next(c for c in json.loads((CHAIN_ROWS / "S6_Do_b55_T16a2b2_guard.json").read_text())["chains"] if c["chain"] == "t")["cuts"]
    assert all(a["N"] == b["N"] and abs(a["fitted_LW_G9"] - b["fitted_LW_G9"]) < 1e-7 for a, b in zip(old, narrow))
    f = [c["fitted_LW_G9"] for c in wide]
    steps = [b - a for a, b in zip(f, f[1:])]
    assert all(0.8 < b / a < 0.9 for a, b in zip(steps[-5:], steps[-4:]))
    assert all(ch["read_to"] == 16 for ch in d["chains"])
    assert all(max(c["noise"]["rms"]["fitted_LW_G9"], abs(c["gap"]["fitted_LW_G9"])) < 0.01 * s for c, s in zip(wide[1:], steps))


# ------------------------------------------------------------------------------------------------
# Run 22: the chain tool for 3P^o and the even families (NOTES.md section 30)
# ------------------------------------------------------------------------------------------------
OTHER_FOUR = {"Po": "1k:any:6", "Se": "any:any:6", "Pe": "any:any:6", "De": "any:any:6"}


def other_family(fam, rule):
    spec = {fam: list(ch.BASE_SPEC[fam])}
    base = drv.families(3, ["5"], which=(fam,), rung_spec=spec)[fam]
    full = drv.families(3, ["5"], which=(fam,), rung_spec=spec, bulk_spec={fam: [["5/2", "5/2", rule]]})[fam]
    return spec, base, full


@pytest.mark.parametrize("text", ["t", "c", "a", "b", "t:a<=1,b<=2", "c:t<=5", "t:c<=2"])
@pytest.mark.parametrize("fam", sorted(OTHER_FOUR))
def test_run_22_every_cut_of_a_chain_of_the_other_four_families_is_the_family_that_its_rule_builds(fam, text):
    """As for 3D^o and 3F^o: the first N functions of a chain are the family that el3_p_pl3.py build makes with
    --bulk-spec FAMILY 5/2 5/2 and the cut's rule. For 3P^o the superset holds the plain functions only (the
    channel 1k), and every cut's rule carries that channel."""
    spec, base, full = other_family(fam, OTHER_FOUR[fam])
    assert full[:len(base)] == base and len(full) > len(base)
    entries = as_entries(full)
    caps = [("kind", "=", "1")] if fam == "Po" else []
    order, cuts = ch.chain_order(entries, len(base), text, 6, caps=caps)
    assert order[:len(base)] == list(range(len(base))) and len(set(order)) == len(order)
    assert cuts and all(a["N"] < b["N"] for a, b in zip(cuts, cuts[1:])) and cuts[-1]["N"] == len(order)
    for cut in cuts:
        assert (cut["rule"].split(":")[0] == "1k") == (fam == "Po")
        got = drv.families(3, ["5"], which=(fam,), rung_spec=spec, bulk_spec={fam: [["5/2", "5/2", cut["rule"]]]})[fam]
        assert set(as_entries(got)) == {entries[i] for i in order[:cut["N"]]} and len(got) == cut["N"]


def test_run_22_a_superset_of_3Po_with_q1_functions_on_the_pair_is_refused():
    """With the d-wave vector q1 on the pair, which q1 functions a family holds depends on its plain functions
    (a q1 function is left out where the four plain functions it is a combination of are there): the rule
    any:any:6 holds fewer q1 functions than the rule any:any:5 does at total power 3, so the smaller family is
    not a part of the larger one and a chain could not read it. `superset` asks for the plain functions."""
    import argparse
    spec, base, full6 = other_family("Po", "any:any:6")
    _, _, full5 = other_family("Po", "any:any:5")
    q6 = {e for e in as_entries(full6[len(base):]) if e[0] == "q1"}
    q5 = {e for e in as_entries(full5[len(base):]) if e[0] == "q1"}
    assert q5 - q6, "the smaller selection holds q1 functions that the larger one leaves out"
    args = argparse.Namespace(family="Po", omega_s=6, omega=3, rungs=["5"], pair=["5/2", "5/2"], tmax=6, rule="any:any:6",
                              spectator=[], order=8, chunk=10000, workers=1, matrices_from=None, out="/nonexistent/x.pkl")
    with pytest.raises(ValueError, match="plain functions only"):
        ch.superset(args)
    args.family = "Xx"
    with pytest.raises(ValueError, match="one of"):
        ch.superset(args)
    assert set(ch.BASE_SPEC) == set(drv.ODD + drv.EVEN)


def test_run_22_the_reading_of_an_even_family_is_linear_in_the_weights_of_u_and_v():
    """An even family's weights are (2/10) alpha_u alpha_v, of either sign, and 3S^e has a pole below zero (the
    2^3S state): the low integral is the principal value. `reading` on made-up poles against the linear readings
    of the weights, and `reading_change` with changes of both vectors."""
    rng = np.random.default_rng(22)
    om0 = np.concatenate([[-0.04], np.sort(rng.uniform(0.1, 50, 5))])
    om = np.concatenate([[-0.041], np.sort(rng.uniform(0.1, 5000, 8))])
    u0, v0, u, v = rng.normal(size=6), rng.normal(size=6), rng.normal(size=9), rng.normal(size=9)
    r = ch.reading("Se", om, (u, v), om0, (u0, v0))
    lr = drv.linear_readings(np.concatenate([om, om0]), np.concatenate([0.2 * u * v, -0.2 * u0 * v0]), ch.KS)
    assert np.allclose(r["dkPt"], lr["kPt"], rtol=1e-12, atol=1e-12)
    for a, b in (("dclosure", "closure"), ("dE0_3000", "E0_3000"), ("fitted_LW_G9", "fitted_LW_G9"), ("fitted_L_M", "fitted_L_M")):
        assert abs(r[a] - lr[b]) < 1e-10 * max(1.0, abs(r[a]))
    assert abs(r["dclosure"] - 0.2 * (np.sum(u * v) - np.sum(u0 * v0))) < 1e-14 and r["lowest_omega"] == -0.041
    assert ch.plain_closure("Se", (u, v)) == float(np.sum(u * v)) and ch.plain_closure("Fo", u) == float(np.sum(u**2))
    assert ch.vector_names("Se") == ("u", "v") and ch.vector_names("Po") == ("S",)
    # changes of both vectors: the linear and the quadratic part together are the change of the reading
    du, dv, du0, dv0 = (1e-3 * rng.normal(size=n) for n in (9, 9, 6, 6))
    poles, changes = ch.reading_change(om, (u, v), [(du, dv)], om0, (u0, v0), [(du0, dv0)], even=True)
    r2 = ch.reading("Se", om, (u + du, v + dv), om0, (u0 + du0, v0 + dv0))
    both = drv.linear_readings(poles, changes[0][0] + changes[0][1], ch.KS)
    assert np.allclose(np.array(r2["dkPt"]) - np.array(r["dkPt"]), both["kPt"], rtol=1e-9, atol=1e-12)
    assert abs((r2["fitted_LW_G9"] - r["fitted_LW_G9"]) - both["fitted_LW_G9"]) < 1e-9 * abs(r["fitted_LW_G9"])
    assert abs((r2["dE0_3000"] - r["dE0_3000"]) - both["E0_3000"]) < 1e-9 * abs(r["dE0_3000"])
    # the quadratic part alone is (2/10) du dv on the cut's poles and minus that on the base's
    assert np.allclose(changes[0][1], np.concatenate([0.2 * du * dv, -0.2 * du0 * dv0]), rtol=1e-12, atol=0)


def made_up_even_superset(u, v, n0=3):
    """The Hilbert chain as a superset file of an even family: two source vectors, u and v."""
    cache = made_up_superset(u, n0)
    cache["family"] = "Se"
    cache["basis"] = [("d",) + tuple(e[1:]) for e in cache["basis"]]
    cache["vectors"] = {"u": np.asarray(u, float), "v": np.asarray(v, float)}
    cache["direct"] = {"uv": 1.0}
    return cache


def test_run_22_the_guard_of_a_chain_of_an_even_family_on_a_made_up_superset(tmp_path):
    """The whole path of `chain` for an even family, on the Hilbert chain with two vectors (the midpoint sums of
    1/(1 + x) and of 1/(2 + x) against the monomials). (a) The readings are those of the weights
    (2/10) alpha_u alpha_v, from spectra computed here on their own. (b) `gap` is the change of each reading when
    BOTH vectors of the second superset are used: the same chain run on the second superset gives it by
    subtraction. (c) The noise changes both vectors: it is not the noise of u alone. (d) The file stores
    closure_uv and direct_uv, and the table prints them."""
    import argparse
    import pickle
    S, H, u, cuts = hilbert_chain()
    x = (np.arange(20000) + 0.5) / 20000
    v = np.array([np.mean(x**i / (2 + x)) for i in range(u.size)])
    rng = np.random.default_rng(9)
    u2, v2 = u * (1 + 1e-7 * rng.standard_normal(u.size)), v * (1 + 1e-7 * rng.standard_normal(v.size))
    paths = []
    for name, (a, b) in (("first", (u, v)), ("second", (u2, v2)), ("u_only", (u2, v))):
        paths.append(tmp_path / f"{name}.pkl")
        paths[-1].write_bytes(pickle.dumps(made_up_even_superset(a, b)))

    def run(cache, second, eps, out):
        return ch.chains(argparse.Namespace(cache=str(cache), chain=["t"], workers=1, prec=256, noise_eps=eps, noise_draws=8,
                                            second=second and str(second), append=False, out=str(tmp_path / out)))

    fa = run(paths[0], paths[1], "1e-9", "a.json")
    a = fa["chains"][0]
    b = run(paths[1], None, "0", "b.json")["chains"][0]
    assert fa["direct_uv"] == 1.0 and "direct_SS" not in fa and "closure_uv" in a["base"] and "closure_SS" not in a["cuts"][0]
    # (a) against spectra computed on their own
    spectra, _ = ch.chain_spectra(S, H, -0.5, [u, v], cuts, prec=256)
    om0, (pu0, pv0) = spectra[0]
    for cut, (om, (pu, pv)) in zip(a["cuts"], spectra[1:]):
        want = ch.reading("Se", om, (pu, pv), om0, (pu0, pv0))
        assert np.allclose(cut["dkPt"], want["dkPt"], rtol=1e-9, atol=1e-13)
        assert abs(cut["fitted_LW_G9"] - want["fitted_LW_G9"]) < 1e-9 * abs(want["fitted_LW_G9"]) + 1e-13
        assert abs(cut["closure_uv"] / float(np.sum(pu * pv)) - 1) < 1e-9
    # (b) the gap, by subtraction of two chains
    for p, q in zip(a["cuts"], b["cuts"]):
        assert p["rule"] == q["rule"] and isinstance(p["read"], bool)
        for key, name in (("fitted_LW_G9", "fitted_LW_G9"), ("fitted_L_M", "fitted_L_M"), ("dE0_3000", "E0_3000"), ("dclosure", "closure")):
            assert abs((q[key] - p[key]) - p["gap"][name]) < 5e-12 + 1e-3 * abs(p["gap"][name]), (p["value"], key)
        assert p["noise"]["rms"]["fitted_LW_G9"] > 0
    # (c) the gap with a second superset that differs in u only is another one, and so is the noise of a chain
    # whose v carries no error (a superset whose two vectors are scaled copies would have the same draws for both)
    c = run(paths[0], paths[2], "1e-9", "c.json")["chains"][0]
    assert abs(c["cuts"][-1]["gap"]["closure"] - a["cuts"][-1]["gap"]["closure"]) > 0.05 * abs(a["cuts"][-1]["gap"]["closure"])
    assert c["cuts"][-1]["noise"] == a["cuts"][-1]["noise"]              # the noise model does not look at the second
    d = run(paths[0], paths[2], "second", "d.json")["chains"][0]          # sizes from the differences: v has none
    assert d["cuts"][-1]["noise"]["rms"]["closure"] != a["cuts"][-1]["noise"]["rms"]["closure"]
    assert all(abs(x) < 1e-300 for x in [d["cuts"][-1]["noise"]["bias"]["closure"]])   # du dv = 0 when dv = 0
    # (d)
    text = ch.table(tmp_path / "a.json")
    assert "<u|v>" in text and "guard" in text and "read to t = " in text


def test_run_22_the_second_pair_of_3Po_follows_the_slow_law_and_the_even_families_only_scatter():
    """The stored chains of run 22 (el3_p_explore_run22.summary; NOTES.md 30): the pair (5/2, 5/2) to total power
    16 with both electrons' powers capped at 4, in 3P^o and in the three even families. Differences of partial
    rows at the state Omega = 6 and of two summations of the source vectors; no E0(K), no fit of a row, no value.
    (a) 3P^o: every cut adds weight, at low photon energy (k_half below 3.5; 3F^o: 48 to 88), and a fitted limit
    with the linear term rises to +0.001 145 at power 16 by steps that still fall slowly; caps of 3 on both
    electrons hold that limit (+0.001 139) with nine tenths of the weight, caps of 2 do not (+0.000 911); a cap of
    2 on the power of r12 holds three fifths of the weight at total power 8. (b) The even families: no cut moves
    a fitted limit by more than 0.002, the cuts from power 10 on take both signs, and the three selections differ
    by 0.0005 (3S^e), 0.0013 (3P^e), 0.0019 (3D^e): a scatter, no slow law. Together they change kPt at k = 100
    by less than 1e-6 (the offset of run 18 was 4.4e-4). (c) The guard: the noise model lies within a factor of 6
    of the measured gap on the 3P^o cuts from power 10 on, and both stay below 1e-7 there and 5e-6 everywhere."""
    import el3_p_explore_run22 as r22
    s = r22.summary()
    if set(s) != {"Po", "Se", "Pe", "De"}:
        pytest.skip("the stored chain files of run 22 are not all there")
    t44, t33, t22, byc = (s["Po"]["chains"][k] for k in ("t", "t:a<=3,b<=3", "t:a<=2,b<=2", "c:t<=8"))
    # (a)
    for e in (t44, t33, t22):
        assert e["values"] == list(range(4, 17)) and e["read_to"] == 16
        assert all(b < a < 0 for a, b in zip(e["kPt"], e["kPt"][1:])) and all(st > 0 for st in e["step"])
        assert all(k is not None and k < 3.5 for k in e["k_half"])
        assert max(e["noise"]) < 1e-7 and max(e["gap"]) < 1e-7
        late = [n / g for v, n, g in zip(e["values"], e["noise"], e["gap"]) if v >= 10]
        assert 0.3 < min(late) and max(late) < 6
    assert abs(t44["fitted"][-1] - 0.001145) < 2e-6 and abs(t33["fitted"][-1] - 0.001139) < 2e-6
    assert abs(t22["fitted"][-1] - 0.000911) < 2e-6
    assert abs(t44["kPt"][-1] / -4.652e-5 - 1) < 1e-3
    assert abs(t33["kPt"][-1] / t44["kPt"][-1] - 0.899) < 2e-3 and abs(t22["kPt"][-1] / t44["kPt"][-1] - 0.567) < 2e-3
    assert all(abs(a - b) < 4e-5 for v, a, b in zip(t44["values"], t44["fitted"], t33["fitted"]) if v >= 8)
    # the steps fall slowly and unevenly: the guesses of what lies beyond power 16 scatter
    assert all(0.55 < b / a < 1.25 for a, b in zip(t44["step"][6:], t44["step"][7:]))
    assert abs(t44["tails"]["geometric"] - 7.3e-5) < 3e-6 and abs(t44["tails"]["power_law"] - 1.15e-4) < 5e-6
    assert abs(t44["tails"]["geometric6"] - 1.03e-4) < 3e-6 and abs(t33["tails"]["geometric6"] - 2.26e-4) < 5e-6
    assert abs(t33["tails"]["geometric"] - 7.0e-4) < 2e-5 and t33["tails"]["exponent"] < 1
    share = [k / byc["kPt"][-1] for k in byc["kPt"]]
    assert byc["values"] == list(range(9)) and abs(share[2] - 0.599) < 5e-3 and abs(share[4] - 0.920) < 5e-3
    assert abs(byc["fitted"][2] - 0.000083) < 2e-6 and abs(byc["fitted"][-1] - 0.000777) < 2e-6
    # (b)
    low = 0.0
    for fam, spread in (("Se", 4.9e-4), ("Pe", 1.30e-3), ("De", 1.89e-3)):
        res = s[fam]
        assert res["even"] and abs(res["spread_all"] / spread - 1) < 0.03, (fam, res["spread_all"])
        late = []
        for text in ("t", "t:a<=3,b<=3", "t:a<=2,b<=2"):
            e = res["chains"][text]
            assert e["values"] == list(range(4, 17)) and e["tails"] is None
            assert max(abs(f) for f in e["fitted"]) < 2e-3 and max(abs(k) for k in e["kPt"]) < 1.5e-5
            assert max(e["noise"]) < 5e-6 and max(e["gap"]) < 5e-6
            late += [f for v, f in zip(e["values"], e["fitted"]) if v >= 10]
        assert min(late) < 0 < max(late)
        low += res["chains"]["t"]["kPt_100"][-1]
    assert abs(low) < 1e-6
    assert s["Se"]["chains"]["t"]["negative_omegas"] == [1] and abs(s["Se"]["chains"]["t"]["lowest_omega"] + 0.042065) < 1e-6


@pytest.mark.parametrize("fam,base,row", [("Po", "S6_Po_dp35_T4", "S6_Po_dp35_T4_b55_16a3b3"),
                                          ("Pe", "S6_Pe_pp35_T4", "S6_Pe_pp35_T4_b55_16a3b3")])
def test_run_22_a_row_built_on_its_own_is_the_cut_of_the_chain(fam, base, row):
    """The new paths of the chain tool against the row driver, end to end: el3_p_pl3.py build made a partial row
    of the 3P^o family and one of the 3P^e family with --bulk-spec FAMILY 5/2 5/2 and the rule of the chain's cut
    at total power 16 with both electrons' powers capped at 3. The driver selects the functions by another
    route, solves each family on its own and, for the even family, forms alpha_u and alpha_v in its own code.
    Against run 18's row of the same family the step is the chain's cut (measured: 5e-9 and 2e-10 in the fitted
    limit, 4e-10 and 1e-11 in kPt), and check 7 of the row is the chain's noise. Differences of partial rows;
    no E0(K), no fit of a row, no value."""
    import el3_p_explore_run19 as ex
    rows = ROOT / "helium/w3/el3_p_pl3_rows"
    chain_file = CHAIN_ROWS / f"S6_{fam}_b55_T16a4b4_guard.json"
    if not ((rows / f"{row}.json").exists() and chain_file.exists()):
        pytest.skip("the stored row or chain of run 22 is not there")
    ra, rb = (json.loads((rows / f"{n}.json").read_text()) for n in (base, row))
    d = json.loads(chain_file.read_text())
    cut = next(c for c in d["chains"] if c["chain"] == "t:a<=3,b<=3")["cuts"][-1]
    assert cut["value"] == 16 and cut["rule"] == ("1k" if fam == "Po" else "any") + ":any:16:3:any:3"
    assert rb["bulk_spec"] == {fam: [["5/2", "5/2", cut["rule"]]]} and rb["families"][fam]["N"] == cut["N"]
    assert rb["rung_spec"] == ra["rung_spec"] == {fam: ch.BASE_SPEC[fam]} and ra["families"][fam]["N"] == d["base_N"]
    assert (rb["omega_s"], rb["points"], rb["order"]) == (d["omega_s"], d["points"], d["order"]) == (6, ra["points"], 8)
    ks = np.array(d["ks"])
    dk = ex.family_kpt(rb, fam, ks) - ex.family_kpt(ra, fam, ks)
    assert np.allclose(dk, cut["dkPt"], rtol=1e-6, atol=5e-9)
    assert abs(drv.fitted_step(rb, ra, "LW", "G9", family=fam) - cut["fitted_LW_G9"]) < 1e-7
    assert abs(drv.fitted_step(rb, ra, "L", "M", family=fam) - cut["fitted_L_M"]) < 1e-6
    e0 = drv.PREF * (drv.low_integral(rb, 3000, family=fam) - drv.low_integral(ra, 3000, family=fam))
    assert abs(e0 - cut["dE0_3000"]) < 1e-7
    chk = drv.checks(rb)
    assert chk["norm"] < 1e-10 and chk["check3"] < 5e-9 and chk["negative_omegas"][fam] == 0
    # check 7 (the family under an error of its vectors) against the chain's noise (the cut minus the base under
    # the same error): the base's own noise is far below, so the two agree (measured: to 5 and 4 digits)
    nz = rb["families"][fam]["noise"]["rms"]["fitted_LW_G9"]
    assert 0.5 < nz / cut["noise"]["rms"]["fitted_LW_G9"] < 2 and chk["noise_fitted_LW_G9"] == nz < 1e-6
    if fam == "Po":         # the reference state inside the family, at zero within the rounding of eigh
        assert abs(chk["reference"]["omega"]) < 1e-6 and abs(chk["reference"]["W"]) < 1e-10


def test_run_22_the_offset_at_the_state_omega_10_falls_by_half_with_the_values_3Fo_family():
    """One more partial row: the 3F^o family proposed for the value (its second pair to total power 18 with both
    electrons' powers capped at 2; 874 functions) with the state at Omega = 10. A pointwise reading on the whole
    row (run 18's diagnostic: kPt minus our large-k form minus the scaled He+ remainder; no fit, no E0(K), no
    value): the offset falls from 0.98e-4 (the pair to power 8, run 20) to 0.50e-4 at k = 1e4, a third of rule
    A3P's u for A_3, and stays positive at every k (the odd families' weights have one sign, so a larger family
    can only lower it). The family's step is the one measured with the state at Omega = 6."""
    import el3_p_explore_run19 as ex
    import el3_p_explore_run22 as r22
    off = r22.offsets()
    if len(off) < 2:
        pytest.skip("the stored rows at the state Omega = 10 are not all there")
    before, after = (np.array(o["offset"]) for o in off[:2])
    assert list(ex.KOFF) == [100, 300, 1000, 3000, 1e4, 3e4, 1e5]
    assert off[1]["N"] == {"Po": 584, "Do": 344, "Fo": 874, "Se": 478, "Pe": 253, "De": 483}
    assert abs(before[4] - 0.981e-4) < 1e-6 and abs(after[4] - 0.505e-4) < 1e-6
    assert all(0 < a < b for a, b in zip(after, before)) and all(0.29e-4 < v < 0.58e-4 for v in after[1:])
    assert after[4] < 0.35 * 1.45e-4
    rows = ROOT / "helium/w3/el3_p_pl3_rows"

    def step(base, row):
        ra, rb = (json.loads((rows / f"{n}.json").read_text()) for n in (base, row))
        return ex.family_kpt(rb, "Fo", ex.KS) - ex.family_kpt(ra, "Fo", ex.KS), drv.fitted_step(rb, ra, "LW", "G9", family="Fo"), rb

    k10, f10, r10 = step("S10_PoDoFo_dp35", "S10_Fo_dp35_T4_b55_18a2b2")
    k6, f6, r6 = step("S6_Fo_dp35_T4", "S6_Fo_dp35_T4_b55_18a2b2")
    assert r10["bulk_spec"] == r6["bulk_spec"] == {"Fo": [["5/2", "5/2", "any:any:18:2:any:2"]]}
    assert (r10["omega_s"], r6["omega_s"], r10["families"]["Fo"]["N"]) == (10, 6, 874)
    assert np.allclose(k10, k6, rtol=1e-3, atol=1e-9) and abs(f10 - f6) < 5e-5 and abs(f10 - 0.032933) < 2e-6
    chk = drv.checks(r10)
    assert chk["norm"] < 1e-10 and chk["check3"] < 1e-9 and 0.5e-5 < chk["noise_fitted_LW_G9"] < 3e-5


def test_run_22_addendum_the_offset_at_the_state_omega_10_with_the_values_three_odd_families():
    """Addendum: one more partial row, the 3P^o and 3D^o families proposed for the value (the pair to total power
    16 with both electrons' powers capped at 3: 660 and 484 functions) with the state at Omega = 10. On the whole
    row with the value's 3F^o family the offset (run 18's pointwise diagnostic; no fit, no E0(K), no value) is
    0.43e-4 at k = 1e4, three tenths of rule A3P's u for A_3. The two families lower it by 0.025e-4 (3P^o) and
    0.051e-4 (3D^o) from the row before, and it stays positive at every k. The even families and the rungs are
    those of run 18's merged row at that state (3S^e there with 478 functions, not the 599 of the chain's base).
    Each family's step is the one measured with the state at Omega = 6 (3P^o: the row; 3D^o: the chain's cut),
    to 1 %."""
    import el3_p_explore_run19 as ex
    import el3_p_explore_run22 as r22
    off = r22.offsets()
    if len(off) != 3:
        pytest.skip("the stored rows at the state Omega = 10 are not all there")
    before, after = (np.array(o["offset"]) for o in off[1:])
    assert off[2]["N"] == {"Po": 660, "Do": 484, "Fo": 874, "Se": 478, "Pe": 253, "De": 483}
    assert abs(before[4] - 0.505e-4) < 1e-6 and abs(after[4] - 0.429e-4) < 1e-6
    assert all(0 < a < b for a, b in zip(after, before)) and all(0.25e-4 < v < 0.50e-4 for v in after[1:])
    assert after[4] < 0.30 * 1.45e-4
    rows = ROOT / "helium/w3/el3_p_pl3_rows"

    def load(name):
        return json.loads((rows / f"{name}.json").read_text())

    new, old, base = load("S10_PoDo_dp35_T4_b55_16a3b3"), load("S10_PoDo_dp35_b55_6_b1s6"), load("S10_PoDoFo_dp35")
    assert (new["omega_s"], new["points"], new["order"]) == (10, base["points"], 8)
    assert new["bulk_spec"] == {"Po": [["5/2", "5/2", "1k:any:16:3:any:3"]], "Do": [["5/2", "5/2", "any:any:16:3:any:3"]]}
    assert new["rung_spec"] == {f: ch.BASE_SPEC[f] for f in ("Po", "Do")} == {f: base["rung_spec"][f] for f in ("Po", "Do")}
    # the offset's change is the two families' change of kPt, nothing else
    k4 = np.array([1e4])
    d = {f: float((ex.family_kpt(new, f, k4) - ex.family_kpt(old, f, k4))[0]) for f in ("Po", "Do")}
    assert abs(d["Po"] + 2.45e-6) < 2e-8 and abs(d["Do"] + 5.09e-6) < 2e-8
    assert abs((after[4] - before[4]) - (d["Po"] + d["Do"])) < 1e-9
    # each family's step from run 18's selection, against the same step with the state at Omega = 6
    f10 = {f: drv.fitted_step(new, base, "LW", "G9", family=f) for f in ("Po", "Do")}
    p6 = drv.fitted_step(load("S6_Po_dp35_T4_b55_16a3b3"), load("S6_Po_dp35_T4"), "LW", "G9", family="Po")
    chains = json.loads((CHAIN_ROWS / "S6_Do_b55_T16a4b4_guard.json").read_text())
    cut = next(c for c in chains["chains"] if c["chain"] == "t:a<=3,b<=3")["cuts"][-1]
    assert cut["rule"] == "any:any:16:3:any:3" and cut["N"] == new["families"]["Do"]["N"] == 484
    assert abs(f10["Po"] - 0.001147940) < 1e-8 and abs(f10["Po"] / p6 - 1) < 0.01
    assert abs(f10["Do"] - 0.001632585) < 1e-8 and abs(f10["Do"] / cut["fitted_LW_G9"] - 1) < 0.01
    ks = np.array(chains["ks"])
    assert np.allclose(ex.family_kpt(new, "Do", ks) - ex.family_kpt(base, "Do", ks), cut["dkPt"], rtol=2e-3, atol=1e-8)
    chk = drv.checks(new)
    assert chk["norm"] < 1e-10 and chk["check3"] < 5e-9 and chk["negative_omegas"] == {"Po": 0, "Do": 0}
    assert chk["noise_fitted_LW_G9"] < 1e-6
    assert abs(chk["reference"]["omega"]) < 1e-6 and abs(chk["reference"]["W"]) < 1e-10
    # the 3S^e family of the whole rows at Omega = 10 is run 18's earlier selection (478 functions); with the state
    # at Omega = 6 the selection of the chains' base and of the value's row (599) differs from it by +2.6e-6 in kPt
    # at k = 1e4, which is what the offset above would gain (an estimate from the smaller state)
    se4, se5 = load("S6_Se_pp35_T4"), load("S6_Se_pp35_T5")
    assert (se4["families"]["Se"]["N"], se5["families"]["Se"]["N"]) == (478, 599)
    assert se4["rung_spec"]["Se"] == ["any:any:2", "dk:3/5:4:any:2"] and se5["rung_spec"]["Se"] == ch.BASE_SPEC["Se"]
    assert load("S10_O3_sel_merged")["rung_spec"]["Se"] == se4["rung_spec"]["Se"]
    assert abs(float((ex.family_kpt(se5, "Se", k4) - ex.family_kpt(se4, "Se", k4))[0]) - 2.57e-6) < 2e-8
