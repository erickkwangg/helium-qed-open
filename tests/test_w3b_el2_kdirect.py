"""W3b run 2 (exploratory): tests of helium/w3/el2_kdirect.py, rule KD (the direct label piece of the K term of
E_L2 of 2^3S from matched pairs of rows). The fast tests use made-up rows: they pin the signs, the factors and
the guards of the rule and use no published number. One slow test builds a tiny matched pair."""
import copy
import json
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el2_kdirect as kd  # noqa: E402

PARAMS = {"omega_s": 4, "omega_p": 3, "ladder": ["5", "10"], "amax": 1, "cmax": 1, "spectators": ["4/5", "5/2"],
          "order": 4, "points": 1000, "reach": 64.0}


def made_up_row(seed, n=40, sign=1.0):
    rng = np.random.default_rng(seed)
    om = np.exp(rng.uniform(math.log(0.05), math.log(1e6), n))
    beta = rng.normal(size=n)
    alpha_k = -sign * beta * rng.uniform(0.2, 1.0, n) / (1 + om)          # t omega falls off: a convergent strength
    return {"omegas": om.tolist(), "alpha_K": alpha_k.tolist(), "beta": beta.tolist(), "s": 1.3}


def own_labels(minus, plus):
    """The label strengths that the two rows' own sums stand for (so that nothing is missing)."""
    sm, sp = kd.sums(minus), kd.sums(plus)
    return {"D_direct": 0.5 * (sm["D"] + sp["D"]), "D_cross": 0.5 * (sm["D"] - sp["D"]),
            "A_direct": 0.5 * (sm["A"] + sp["A"]), "A_cross": 0.5 * (sm["A"] - sp["A"]), "norm_rel": 1e-12}


def made_up_pair(seed, shift=0.0):
    """A pair with every field the guards read. The '+' strengths have the other sign, as in the atom."""
    minus, plus = made_up_row(seed), made_up_row(seed + 1000, sign=-1.0)
    plus["omegas"] = [w * math.exp(shift) for w in plus["omegas"]]
    plus["alpha_K"] = [a * math.exp(-shift) for a in plus["alpha_K"]]
    minus.update(PARAMS, N_P=40, trk=2.0 - 1e-6, check1_b_quadrature_error={"5, 4/5": 1e-11},
                 check2_J_quadrature_b_relative=[1e-11, -2e-11], check3_J_spectrum_minus_solve_relative=[1e-8])
    plus.update(PARAMS, N_P=40, trk=2.0 - 2e-6, check1=2e-11, check2=3e-11, check3=2e-8)
    return minus, plus


def test_sums_of_a_single_level():
    row = {"omegas": [7.0], "alpha_K": [-0.5], "beta": [0.4], "s": 1.5}
    t = 3 * (-0.5) * 0.4 / 1.5
    s = kd.sums(row)
    assert s["A"] == pytest.approx(-t) and s["D"] == pytest.approx(7 * t)
    assert s["L"] == pytest.approx(7 * t * math.log(7)) and s["M"] == pytest.approx(math.log(7))
    assert kd.partial(row, 7.0) == pytest.approx(s["L"]) and kd.partial(row, 7.1) == 0.0


def test_two_levels_give_the_formula_of_the_docstring():
    # row(-) = direct + cross, row(+) = direct - cross: one level each, strengths D_- and D_+
    minus = {"omegas": [3.0], "alpha_K": [-1.0], "beta": [1.0], "s": 3.0}       # D_- = -3, at omega = 3
    plus = {"omegas": [5.0], "alpha_K": [0.7], "beta": [1.0], "s": 3.0}         # D_+ = +3.5, at omega = 5
    lab = own_labels(minus, plus)
    assert lab["D_direct"] == pytest.approx(0.25) and lab["D_cross"] == pytest.approx(-3.25)
    e = kd.pair_estimate(minus, plus, lab)
    direct = -(kd.C2 / 2) * (-3 * math.log(3) + 3.5 * math.log(5))
    cross = -(kd.C2 / 2) * (-3 * math.log(3) - 3.5 * math.log(5))
    assert e["est"] == pytest.approx(direct, rel=1e-13) and e["pure"] == pytest.approx(direct, rel=1e-13)
    assert e["est_cross"] == pytest.approx(cross, rel=1e-13)
    assert e["missing_weight"] == pytest.approx(0, abs=1e-14)


def test_ratio_form_is_the_pure_sum_when_nothing_is_missing_and_the_mean_logarithm_form_otherwise():
    minus, plus = made_up_row(1), made_up_row(2, sign=-1.0)
    lab = own_labels(minus, plus)
    e = kd.pair_estimate(minus, plus, lab)
    assert e["est"] == pytest.approx(e["pure"], rel=1e-12)
    assert e["est_cross"] == pytest.approx(e["pure_cross"], rel=1e-12)
    assert e["D_direct_N"] == pytest.approx(lab["D_direct"]) and e["A_cross_N"] == pytest.approx(lab["A_cross"])
    other = dict(lab, D_direct=lab["D_direct"] * 1.07, D_cross=lab["D_cross"] * 0.98)      # strengths not the rows' own
    e2 = kd.pair_estimate(minus, plus, other)
    want = -kd.C2 * (other["D_direct"] * (e2["M_minus"] + e2["M_plus"]) / 2
                     + other["D_cross"] * (e2["M_minus"] - e2["M_plus"]) / 2)
    assert e2["est"] == pytest.approx(want, rel=1e-12)
    assert e2["missing_weight"] > 0
    # direct + cross is the K part of the antisymmetric row alone, in el2_split.py's ratio form
    assert e2["est"] + e2["est_cross"] == pytest.approx(
        -kd.C2 * (other["D_cross"] + other["D_direct"]) * e2["M_minus"], rel=1e-12)


def test_a_partner_with_the_opposite_source_has_no_direct_piece():
    # the frozen-core picture: if row(+) is row(-) with the K source's sign turned, everything is "cross"
    minus = made_up_row(3)
    plus = copy.deepcopy(minus)
    plus["alpha_K"] = [-a for a in minus["alpha_K"]]
    lab = own_labels(minus, plus)
    e = kd.pair_estimate(minus, plus, lab)
    assert abs(lab["D_direct"]) < 1e-12 * abs(lab["D_cross"])
    assert abs(e["pure"]) < 1e-12 * abs(e["pure_cross"])
    assert e["pure_cross"] == pytest.approx(-kd.C2 * kd.sums(minus)["L"], rel=1e-12)


def test_split_by_energy_adds_up():
    minus, plus = made_up_row(4), made_up_row(5, sign=-1.0)
    lab = own_labels(minus, plus)
    e = kd.pair_estimate(minus, plus, lab)
    d0, c0 = kd.above_pair(minus, plus, lab, 0.0)
    assert d0 == pytest.approx(e["est"], rel=1e-12) and c0 == pytest.approx(e["est_cross"], rel=1e-12)
    assert kd.above_pair(minus, plus, lab, 1e9) == (0.0, 0.0)
    # the part above w and the part below w add up to the whole, for both labels
    w = 40.0
    below = []
    for row in (minus, plus):
        r = copy.deepcopy(row)
        keep = [i for i, x in enumerate(row["omegas"]) if x < w]
        for k in ("omegas", "alpha_K", "beta"):
            r[k] = [row[k][i] for i in keep]
        below.append(-(kd.C2 / 2) * kd.sums(r)["L"])
    d1, c1 = kd.above_pair(minus, plus, lab, w)
    assert d1 + (below[0] + below[1]) == pytest.approx(e["pure"], rel=1e-10)
    assert c1 + (below[0] - below[1]) == pytest.approx(e["pure_cross"], rel=1e-10)


def test_guards_pass_on_a_clean_pair_and_each_one_can_fail():
    minus, plus = made_up_pair(6)
    lab = own_labels(minus, plus)
    assert all(ok for _, _, ok in kd.guards(minus, plus, lab).values())

    def failing(change):
        m, p, la = copy.deepcopy(minus), copy.deepcopy(plus), dict(lab)
        change(m, p, la)
        return {k for k, (_, _, ok) in kd.guards(m, p, la).items() if not ok}

    assert failing(lambda m, p, la: p.update(check1=2e-9)) == {"check1 (+)"}
    assert failing(lambda m, p, la: m.update(check2_J_quadrature_b_relative=[-2e-7])) == {"check2 (-)"}
    assert failing(lambda m, p, la: p.update(check3=2e-7)) == {"check3 (+)"}
    assert failing(lambda m, p, la: p.update(ladder=["5", "15"])) == {"matched"}
    assert failing(lambda m, p, la: p.update(points=999)) == {"matched"}
    assert failing(lambda m, p, la: p.update(N_P=41)) == {"matched"}
    assert failing(lambda m, p, la: p.update(trk=2.0 - 2e-4)) == {"TRK - 2 (+)"}
    assert failing(lambda m, p, la: la.update(norm_rel=2e-8)) == {"norm of the label row"}
    assert "D_direct of the pair, relative" in failing(lambda m, p, la: la.update(D_direct=la["D_direct"] * 1.2))
    assert "A_direct of the pair, relative" in failing(lambda m, p, la: la.update(A_direct=la["A_direct"] * 1.1))
    bad = failing(lambda m, p, la: p["omegas"].__setitem__(0, -0.01))
    assert "all omega positive" in bad


def test_rule_adds_its_terms_and_takes_the_fallback_only_without_v10():
    pairs = {name: made_up_pair(10 + i, shift=0.01 * i) for i, name in enumerate(("W10", "W8", "H8", "V10", "P5"))}
    labels = {k: own_labels(*v) for k, v in pairs.items()}
    lab8 = dict(labels["W10"], D_direct=labels["W10"]["D_direct"] * (1 + 1e-6))
    res = kd.apply_rule(pairs, labels, lab8)
    e = {k: kd.pair_estimate(*pairs[k], labels[k])["est"] for k in pairs}
    assert res["value"] == e["W10"] and res["used"] == ["W10", "W8", "H8", "V10"]
    t = list(res["terms"].values())
    assert t[0] == pytest.approx(2 * abs(e["W10"] - e["W8"])) and t[1] == pytest.approx(2 * abs(e["V10"] - e["W10"]))
    assert t[2] == pytest.approx(2 * abs(e["H8"] - e["W8"]))
    assert t[3] == pytest.approx(0, abs=1e-12) and t[4] == pytest.approx(0, abs=1e-12)     # nothing is missing here
    assert t[5] == pytest.approx(abs(e["W10"] - kd.pair_estimate(*pairs["W10"], lab8)["est"])) and t[5] > 0
    assert res["u"] == pytest.approx(sum(t))
    no_v10 = {k: v for k, v in pairs.items() if k != "V10"}
    res2 = kd.apply_rule(no_v10, labels, lab8)
    assert "fallback" in res2["which_b"] and list(res2["terms"].values())[1] == pytest.approx(2 * abs(e["W8"] - e["P5"]))
    assert "no_value" in kd.apply_rule({k: v for k, v in pairs.items() if k not in ("V10", "P5")}, labels, lab8)
    assert "no_value" in kd.apply_rule({k: v for k, v in pairs.items() if k != "H8"}, labels, lab8)
    # one failing guard on a pair that is used: no value
    broken = copy.deepcopy(pairs)
    broken["H8"][1]["check2"] = 1e-6
    assert "check2 (+)" in kd.apply_rule(broken, labels, lab8)["no_value"]
    # a failing guard on P5 does not matter when V10 is there
    broken = copy.deepcopy(pairs)
    broken["P5"][1]["check2"] = 1e-6
    assert kd.apply_rule(broken, labels, lab8)["value"] == e["W10"]


def test_names_point_to_stored_rows_and_the_family_is_rebuilt_from_their_fields():
    for name, stem in kd.NAMES.items():
        assert (kd.MINUS_ROWS / f"{stem}.json").exists(), name
    minus = kd.load_minus("P5")
    assert len(kd.plus_basis(minus)) == minus["N_P"] == 528
    assert all(k in minus for k in kd.MATCH_KEYS)
    for omega in (8, 10):
        for order in (8, 10):
            lab = kd.label_strengths(omega, order)
            tg = kd.targets(lab)
            assert tg["D_minus"] < 0 < tg["D_plus"] and tg["A_minus"] > 0 > tg["A_plus"]
            assert abs(lab["norm_rel"]) < 1e-8


def test_stored_record_is_what_the_rule_gives_from_the_stored_rows():
    """Once the rows exist: the stored record is `read`'s. Skipped until then."""
    record = kd.HERE / "el2_kdirect_23S.json"
    if not record.exists():
        pytest.skip("rule KD has not been applied yet")
    stored = json.loads(record.read_text())
    pairs = {n: (kd.load_minus(n), kd.load_plus(n)) for n in kd.NAMES if kd.plus_path(n).exists()}
    labels = {n: kd.label_strengths(p[0]["omega_s"], 10) for n, p in pairs.items()}
    res = kd.apply_rule(pairs, labels, kd.label_strengths(10, 8))
    if "value" in stored["rule"]:
        assert res["value"] == pytest.approx(stored["rule"]["value"], rel=1e-12)
        assert res["u"] == pytest.approx(stored["rule"]["u"], rel=1e-12)
    else:
        assert "no_value" in res


@pytest.mark.slow
def test_a_tiny_matched_pair_through_the_build_function():
    """build_plus_row on a tiny family: its partner on the antisymmetric functions is sym_p.signed_row with
    sigma = -1 on the same primitives; the pair is matched and its direct sums have the size of the state's."""
    import el2_helium as el2
    import el2_pl2
    import sym_p
    from states import solve_state
    st = solve_state("2^3S", 4)
    params = dict(PARAMS, ladder=["5", "10", "20", "40"], order=6)
    basis = el2_pl2.family_basis(params["omega_p"], params["ladder"], 1, 1, ("4/5", "5/2"), False)
    rule = el2.steep_rule(params["order"], el2_pl2.steep_radii(params["ladder"], 64.0))
    minus = sym_p.signed_row(st, basis, rule, -1, workers=2)
    minus.update(params, N_P=len(basis), points=minus["points"])
    plus = kd.build_plus_row(minus, workers=2, state=st)
    assert plus["sigma"] == 1 and plus["N_P"] == len(basis) and plus["points"] == minus["points"]
    minus.update(check1_b_quadrature_error={"all": minus["check1"]}, check2_J_quadrature_b_relative=[minus["check2"]],
                 check3_J_spectrum_minus_solve_relative=[minus["check3"]])
    assert kd.matched(minus, plus)
    sm, sp = kd.sums(minus), kd.sums(plus)
    assert sm["positive"] and sp["positive"] and sm["D"] < 0 < sp["D"]
    # the pair's direct sums are small beside each row's own (the K term is almost all "cross")
    assert abs(sm["D"] + sp["D"]) < 0.02 * abs(sm["D"])
    assert abs(sm["A"] + sp["A"]) < 0.02 * abs(sm["A"])
