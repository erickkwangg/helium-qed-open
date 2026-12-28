"""W3b run 1 (item 4, exploratory): tests of helium/w3/el_p_labels.py, the label strengths of P_L2 of 2^3P by
quadrature. No number here is tested against a published one: the tests are identities, run 29's code for the
S state, and the stored direct rows of the same state."""
import json
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el_p_labels as lp  # noqa: E402


@pytest.fixture(scope="module")
def small_p():
    from states import solve_state
    return solve_state("2^3P", 4)


def test_the_s_state_through_label_sums_is_run_29s_label_row():
    """`label_sums` holds run 29's integrands: on a small 2^3S state it gives `el2_split.label_row` back."""
    import el2_split
    from states import solve_state
    st = solve_state("2^3S", 4)
    mine, theirs = lp.label_row(st, "S", 3), el2_split.label_row(st, 3)
    for k in ("A_cross", "A_direct", "D_cross", "D_direct", "D_cross_nuclear", "P3_A_cross", "P3_D_cross",
              "P3_D_cross_nuclear", "zero_check", "norm_rel"):
        assert abs(mine[k] - theirs[k]) <= 1e-12 * max(1.0, abs(theirs[k])), k
    # the nuclear parts add up as the whole strengths do
    assert abs(mine["D_cross_nuclear"] + mine["D_direct_nuclear"]
               - el2_split.direct_row(st, 3)["D_K2"]) <= 1e-12


def test_the_two_labels_add_up_on_a_small_p_state(small_p):
    """Identity (i) and (v) hold point by point, so at any order: against el2_p_split.direct_row and el2_p_a2.row_p."""
    import el2_p_a2
    import el2_p_split
    lab = lp.label_row(small_p, "P", 3)
    d = el2_p_split.direct_row(small_p, 3)
    a2 = el2_p_a2.row_p(small_p, 3)
    assert abs(lab["A_cross"] + lab["A_direct"] - d["A_K"]) <= 1e-12
    assert abs(lab["D_cross"] + lab["D_direct"] - d["D_K2"]) <= 1e-12
    assert abs(lab["P3_A_cross"] - 0.5 * a2["cross"]) <= 1e-12
    assert abs(lab["norm_rel"] - d["norm_rel"]) <= 1e-13


@pytest.mark.slow
def test_identities_on_a_small_p_state(small_p):
    """Identities (ii) to (iv) to the accuracy of order 6 (the smoke run of the script: 3e-8 to 2e-7). About ten
    seconds, so it runs with the slow set; the production rows carry the same identities as guards."""
    lab = lp.label_row(small_p, "P", 6)
    assert abs(lab["norm_rel"]) <= 1e-5
    for k in ("D_direct_nuclear", "P3_D_cross_nuclear", "zero_check"):
        assert abs(lab[k]) <= 1e-5, k
    total = lab["D_cross"] + lab["D_direct"]
    assert abs(lab["D_cross_nuclear"] - total) <= 1e-5
    # sizes: the direct K strength and the one-electron current's cross strength are small beside D_K2
    assert total < 0 and abs(lab["D_direct"]) < 0.02 * abs(total) and abs(lab["P3_D_cross"]) < 0.02 * abs(total)


def made_up(shift=0.0, bad=None):
    rows, direct, a2 = [], [], []
    for (om, n), eps in zip(lp.PAIRS, (3e-5, 1e-7, 0.0)):
        r = {"omega": om, "order": n, "norm_rel": 1e-11, "A_cross": 0.7 + eps, "A_direct": 0.02 - eps,
             "D_cross": -5.8 + eps + shift, "D_direct": 0.04 - eps, "D_cross_nuclear": -5.76,
             "D_direct_nuclear": 1e-11, "P3_A_cross": -0.12 + eps, "P3_D_cross": 0.03 + 2 * eps,
             "P3_D_cross_nuclear": 1e-11, "zero_check": 1e-11}
        if bad and (om, n) == (10, 10):
            r[bad] = 1e-6
        rows.append(r)
        direct.append({"omega": om, "order": n, "A_K": 0.72, "D_K2": -5.76})
        a2.append({"omega": om, "order": n, "cross": 2 * r["P3_A_cross"]})
    return rows, direct, a2


def test_rule_lp_arithmetic():
    res = lp.apply_rule(*made_up())
    assert res["guards_pass"] and res["values"] is not None
    v = res["values"]["P3_D_cross"]
    # value = the row (10, 12); u = 2 |row(10, 10) - row(8, 10)| + |row(10, 12) - row(10, 10)|
    assert abs(v["value"] - 0.03) < 1e-15
    assert abs(v["u"] - (2 * abs(2e-7 - 6e-5) + 2e-7)) < 1e-15
    assert abs(res["values"]["D_cross"]["u"] - (2 * abs(1e-7 - 3e-5) + 1e-7)) < 1e-14


@pytest.mark.parametrize("bad", ["norm_rel", "D_direct_nuclear", "P3_D_cross_nuclear", "zero_check"])
def test_rule_lp_gives_no_value_when_a_guard_fails(bad):
    res = lp.apply_rule(*made_up(bad=bad))
    assert not res["guards_pass"] and res["values"] is None


def test_rule_lp_gives_no_value_when_the_labels_do_not_add_up_or_a_row_is_missing():
    assert lp.apply_rule(*made_up(shift=1e-8))["values"] is None
    rows, direct, a2 = made_up()
    res = lp.apply_rule(rows[:2], direct, a2)
    assert res["values"] is None and res["missing_rows"] == [[10, 12]]
    assert lp.apply_rule(rows, direct, a2[:1])["values"] is None       # rule A2P's row missing: the guard cannot pass


def test_verdict_is_the_section_2_rule():
    assert lp.verdict(1.0, 0.1, 1.15, 0.05) == "agree"
    assert lp.verdict(1.0, 0.1, 1.3, 0.05) == "in between"
    assert lp.verdict(1.0, 0.1, 1.5, 0.05) == "disagree"


# ---------------------------------------------------------------------------------------------------------
# the stored rows and the stored outcome

def _stored(name):
    f = W3 / name
    if not f.exists():
        pytest.skip(f"{name} is not built")
    return json.loads(f.read_text())


def test_stored_outcome_is_the_rule_on_the_stored_rows():
    out = _stored("el_p_labels_23P.json")
    direct = json.loads((W3 / "el2_p_split_direct.json").read_text())["rows"]
    a2 = json.loads((W3 / "el2_a2_g3_23P.json").read_text())["rows"]
    res = lp.apply_rule(lp.stored_rows(), direct, a2)
    assert res["guards_pass"] == out["guards_pass"]
    if out["values"] is None:
        assert res["values"] is None
        return
    for q in lp.QUANTITIES:
        assert res["values"][q]["value"] == out["values"][q]["value"]
        assert res["values"][q]["u"] == out["values"][q]["u"]
    v = out["values"]
    d = {(r["omega"], r["order"]): r for r in direct}[(10, 12)]
    assert abs(v["D_cross"]["value"] + v["D_direct"]["value"] - d["D_K2"]) <= 1e-10
    assert abs(v["A_cross"]["value"] + v["A_direct"]["value"] - d["A_K"]) <= 1e-10


def test_stored_comparison_uses_the_stored_values():
    cmp_ = _stored("el_p_labels_compare.json")
    out = _stored("el_p_labels_23P.json")
    import el_cross_strengths as ecs
    c = ecs.combos(ecs.operators("2^3P"))
    for q, name in (("D_cross", "D_K_cross"), ("D_direct", "D_K_direct")):
        row = cmp_["rows"][name]
        assert row["ours"] == out["values"][q]["value"] and row["operators"] == c[name][0]
        assert row["verdict"] == lp.verdict(row["ours"], row["u"], row["operators"], row["u_operators"])
    co = cmp_["coefficients"]
    assert abs(co["sum"] - (co["K_cross"] + co["L3_cross_Z_operators"] + co["P3_cross"])) < 1e-15
    assert np.isclose(co["model_K"] + co["model_L3"], co["model"], rtol=0, atol=1e-14)
