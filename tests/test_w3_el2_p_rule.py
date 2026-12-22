"""W3 run 15: rule E2P (helium/w3/el2_p_rule.py) for E_L2 of 2^3P. The rule's functions are tested on rows that are
NOT rows of 2^3P: a stored 2^3S row rewritten in the layout of el2_p_pl2.py (rule E2a's and rule E3b's tested code
must be returned), and made-up changes of it (a known change of the fitted limit must be returned). The tests of
the stored result at the end read el2_23P.json and form nothing new."""
import copy
import json
import pathlib
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow          # 26 s: every test needs the exact He+ tail at the twelve K of the grids

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
sys.path.insert(0, str(W3))
import el2_p_pl2 as m  # noqa: E402
import el2_p_rule as rule  # noqa: E402


@pytest.fixture(scope="module")
def s_row():
    return json.loads((W3 / "el2_pl2_rows" / "S8_P4.json").read_text())


@pytest.fixture(scope="module")
def cs():
    import el2_rule
    return el2_rule.load_constants()


def _fake(row, extra=(), trial=False, **over):
    """A 2^3S row in the layout of a row of el2_p_pl2.py: its poles in the 3S^e family (c_f = 3, so alpha * 27), one
    pole at the 2^3S - 2^3P gap with no weight, empty 3P^e and 3D^e families, and the fields the guards read.
    extra: further poles (omega, alpha, beta) of the 3S^e family."""
    part = {"check1_b_quadrature_error": 1e-11, "check2_J_quadrature_b_relative": 1e-10}
    if not trial:
        part["check3_J_spectrum_minus_solve_relative"] = [1e-9, -2e-9, 1e-10]
    fam = {"S": dict(part, N=375, omegas=[-0.042065] + list(row["omegas"]) + [e[0] for e in extra],
                     alpha=[0.0] + [27 * a for a in row["alpha"]] + [e[1] for e in extra],
                     beta=[0.0] + list(row["beta"]) + [e[2] for e in extra]),
           "Pe": dict(part, N=189, omegas=[1.4], alpha=[0.0], beta=[0.0]),
           "D": dict(part, N=417, omegas=[0.08], alpha=[0.0], beta=[0.0])}
    out = {"s": row["s"], "A2_own": 42.68, "A2_own_guards": {"norm_rel": -9e-9, "T_minus_exact": 5e-8}, "families": fam,
           "kgrid": m.KGRID, "omega_s": 8, "N_state": 495, "state_sets": rule.STANDARD_SETS + [["1", "1"]], "omega": 4,
           "steep_omega": 4, "rungs": m.LADDER, "order": 8, "cross": False, "amax": 1, "cplus": 0, "spectators": [],
           "omega_family": {}}
    out.update(over)
    return out


def test_estimator_is_rule_E2a_s_with_rule_E3b_s_fit_on_a_2S_row(s_row, cs):
    """est, the forms and check C5 of rule E2P against the tested code of rules E2a (E0, form L, check C5) and E3b
    (the forms with the linear term) on a stored 2^3S row."""
    import el2_rule
    import el3_rule_b
    c, _ = cs
    fake = _fake(s_row)
    g9 = rule.GRIDS["G9"]
    assert g9 == el3_rule_b.G9 and rule.GRIDS["wide"] == el3_rule_b.WIDE
    for form in ("LW", "QW"):
        want = el3_rule_b.fit_w(g9, [el2_rule.e0(s_row, K, c) for K in g9], form)[0]
        assert rule.est(fake, c, form, "G9") == pytest.approx(want, abs=1e-8)
    assert rule.est(fake, c, "L", "M") == pytest.approx(el2_rule.est(s_row, c), abs=1e-8)
    assert rule.est(fake, c, "Q", "M") == pytest.approx(el2_rule.fit(s_row, c, "M", "Q")[0], abs=1e-8)
    for kw in ({}, {"drop_last": True}, {"free": (0,)}):
        got, want = rule.c5(fake, c, **kw), el2_rule.c5(s_row, c, **kw)
        assert got.keys() == want.keys()
        for k in got:
            assert got[k] == pytest.approx(want[k], rel=1e-6, abs=1e-9)
    forms, dA = rule.variants(fake, c)
    assert list(forms) == ["LW on G9", "QW on G9", "LW on M", "LW on hi", "LW on 300...5000", "A1", "A7"]
    assert forms["A1"] == pytest.approx(el2_rule.est(s_row, el2_rule.moved(c, "A2", dA["A alone free"])), abs=1e-8)
    assert forms["A7"] == pytest.approx(el2_rule.est(s_row, el2_rule.moved(c, "A2", dA["joint fit"])), abs=1e-8)
    # with the linear term a constant in k P_N drops out: A_2 does not enter est
    assert rule.est(fake, rule.moved(c, "A2", 1e-3), "LW", "G9") == pytest.approx(rule.est(fake, c), abs=1e-7)


def _rows(s_row, changes=None):
    """Thirteen made-up rows under the rule's names: the 2^3S row, each with its own extra pole."""
    changes = changes or {}
    rows = {}
    for i, (key, name) in enumerate(rule.NEED.items()):
        extra = [(0.5 + i, 1e-3 * (i - 6), 0.7)]
        rows[name] = _fake(s_row, extra=extra, trial=key in rule.TRIAL_ROWS)
    rows[rule.NEED["V"]].update(omega_s=12, N_state=910, state_sets=rule.STANDARD_SETS, omega=5, steep_omega=5)
    for f, n in zip(("S", "Pe", "D"), (525, 266, 598)):
        rows[rule.NEED["V"]]["families"][f]["N"] = n
    for name, fn in changes.items():
        fn(rows[name])
    return rows


def _pole_shift(i, s, form="LW", grid="G9"):
    """The change of a fitted limit from the extra pole of made-up row number i: the fit of its low integral."""
    Ks = rule.GRIDS[grid]
    r = 1e-3 * (i - 6) * 0.7 / (9 * s)
    return m.fit(Ks, [-m.PREF * r * float(m.pv_kernel(0.5 + i, K)) for K in Ks], form)[0]


def test_rule_on_made_up_rows(s_row, cs, monkeypatch):
    c, cu = cs
    monkeypatch.setitem(rule.LIMITS, "delta", 1e9)        # G5 is tested below; a 2^3S row is not its subject
    res = rule.apply_rule(_rows(s_row), c, cu)
    assert "why" not in res, res.get("why")
    keys = list(rule.NEED)
    shift = {k: _pole_shift(i, s_row["s"]) for i, k in enumerate(keys)}
    base = rule.est(_fake(s_row), c)
    assert res["value"] == res["est_V"] == pytest.approx(base + shift["V"], abs=1e-7)
    b = res["budget"]
    assert res["u"] == pytest.approx(sum(b.values()), rel=1e-12)
    t1, t2 = 2 * abs(shift["S12"] - shift["S10"]), 2 * abs(shift["T"] - shift["S12"])
    assert b["(a) the state"] == pytest.approx(max(t1, t2), abs=1e-7) and t1 != t2
    for name, row, frm in rule.FAMILY_STEPS:
        assert b[name] == pytest.approx(2 * abs(shift[row] - shift[frm]), abs=1e-7)
    assert b["(c) quadrature order"] == pytest.approx(abs(shift["q10"] - shift["q8"]), abs=1e-7)
    forms = res["forms"]
    assert b["(f) forms and grids"] == pytest.approx(max(forms.values()) - min(forms.values()), rel=1e-12)
    assert forms["LW on G9"] == res["value"]
    cal = json.loads((W3 / "el2_estimator_test.json").read_text())
    assert b["(t) estimator on the exactly known case"] == max(abs(cal[k]["LW on G9 minus exact"]) for k in ("0.98", "1.01", "1.02"))
    assert 0 < b["(t) estimator on the exactly known case"] < 0.01
    assert b["(g) constants"] >= 0 and b["(h) E_L2(He+)"] == pytest.approx(0.9887e-12, rel=0.02)
    assert len(b) == 12


@pytest.mark.parametrize("guard, name, change", [
    ("G1", "S6_O6_s5", lambda r: r["families"]["D"].update(check2_J_quadrature_b_relative=4.6e-4)),
    ("G1", "S12_O5", lambda r: r["families"]["S"].pop("check3_J_spectrum_minus_solve_relative")),
    ("G2", "S8t_1_1_O4", lambda r: r.update(A2_own_guards={"norm_rel": 8.3e-6, "T_minus_exact": 7.9e-5})),
    ("G3", "S10_O4", lambda r: r["families"]["S"]["omegas"].__setitem__(1, -0.5)),
    ("G3", "S12_O4", lambda r: r["families"]["S"]["omegas"].__setitem__(0, -0.0431)),
    ("G6", "S12_O5", lambda r: r.update(omega=4)),
    ("G6", "S8t_1_1_O4", lambda r: r.update(state_sets=rule.STANDARD_SETS + [["5/2", "2"]])),
])
def test_a_failed_guard_gives_no_value(s_row, cs, monkeypatch, guard, name, change):
    c, cu = cs
    monkeypatch.setitem(rule.LIMITS, "delta", 1e9)
    res = rule.apply_rule(_rows(s_row, {name: change}), c, cu)
    assert res["value"] is None and res["u"] is None and list(res["why"]) == [guard]


def test_missing_row_residual_and_delta_guards(s_row, cs, monkeypatch):
    c, cu = cs
    rows = _rows(s_row)
    short = {k: v for k, v in rows.items() if k != "S8t_1_1_O4"}
    assert rule.apply_rule(short, c, cu) == {"value": None, "why": {"missing rows": ["S8t_1_1_O4"]}}
    monkeypatch.setitem(rule.LIMITS, "delta", 1e9)
    monkeypatch.setitem(rule.LIMITS, "residual", 1e-12)
    assert list(rule.apply_rule(rows, c, cu)["why"]) == ["G4"]
    monkeypatch.setitem(rule.LIMITS, "residual", 2e-3)
    monkeypatch.setitem(rule.LIMITS, "delta", 1e-9)
    assert list(rule.apply_rule(rows, c, cu)["why"]) == ["G5"]
    # Delta is linear in the row's own A_2: k times the change
    row = copy.deepcopy(rows["S12_O5"])
    d0 = rule.delta(row, c)
    row["A2_own"] += 1e-3
    assert np.allclose(np.array(rule.delta(row, c)) - d0, [-0.3, -1.0, -3.0], atol=1e-6)


def test_the_rule_names_rows_that_the_driver_can_build():
    """The new rows' shapes are what el2_p_pl2.families gives for the options the rule states."""
    for key, omega in (("V", 5), ("T", 4)):
        fams = m.families(omega, m.LADDER)
        assert [len(fams[f]) for f in ("S", "Pe", "D")] == rule.EXPECT[key]["N"]
    assert set(rule.NEW) == set(rule.EXPECT) and not set(rule.NEW) & set(rule.TRIAL_ROWS)
    trial = {p.stem for p in (W3 / "el2_p_trial_rows").glob("*.json")}
    driver = {p.stem for p in (W3 / "el2_p_pl2_rows").glob("*.json")}
    for key, name in rule.NEED.items():
        if key in rule.TRIAL_ROWS:
            assert name in trial
        elif key not in rule.NEW:
            assert name in driver
    assert not trial & driver


# ------------------------------------------------------------------------------------------------
# The stored result of the rule (el2_23P.json): read, and formed again from the stored rows
# ------------------------------------------------------------------------------------------------
STORED = W3 / "el2_23P.json"


@pytest.fixture(scope="module")
def stored():
    if not STORED.exists():
        pytest.skip("rule E2P has not been applied yet")
    return json.loads(STORED.read_text())


def test_stored_result_is_the_rule_applied_to_the_stored_rows(stored):
    c, cu = m.constants()
    assert stored["rows_needed"] == rule.NEED and stored["constants"] == c and stored["limits"] == rule.LIMITS
    again = rule.apply_rule(rule.load_rows(), c, cu)
    got = stored["rule"]
    assert ("why" in again) == ("why" in got)
    for key in ("value", "u", "est_V", "sum_of_budget"):
        if got[key] is None:
            assert again[key] is None
        else:
            assert again[key] == pytest.approx(got[key], abs=1e-9)
    assert again["budget"] == pytest.approx(got["budget"], abs=1e-9)
    assert again["forms"] == pytest.approx(got["forms"], abs=1e-9)
    assert got["sum_of_budget"] == pytest.approx(sum(got["budget"].values()), rel=1e-12)


def test_stored_rows_of_the_rule_are_the_bases_it_names(stored):
    rows = rule.load_rows()
    for key in rule.NEW:
        row = rows[rule.NEED[key]]
        assert rule.shape(row) == rule.EXPECT[key]
        assert row["driver"] == "el2_p_pl2.py" and row["check3_prec"] == 512
    # the value's row and the row T have the states the rule names: the energies of run 14's rows and scan
    assert rows["S12_O5"]["E"] == pytest.approx(rows["S12_O4"]["E"], abs=1e-13)
    scan = json.loads((W3 / "state_p_scan_rows" / "O8_1_1.json").read_text())
    assert rows["S8t_1_1_O4"]["E"] == pytest.approx(scan["E"], abs=1e-12)


# ------------------------------------------------------------------------------------------------
# The exactly known case: term (t) of the rule, and the cases computed after the comparison
# ------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("file, lam", [("el2_estimator_test.json", 1.01), ("el2_estimator_test_after.json", 0.85)])
def test_exact_case_is_formed_again(file, lam):
    import el2_estimator_test as t
    stored = json.loads((W3 / file).read_text())["%.2f" % lam]
    assert stored["exact"] == pytest.approx(t.exact_e(lam), rel=1e-13)
    g9 = rule.GRIDS["G9"]
    E, coef, _ = m.fit(g9, [t.e0(lam, K) for K in g9], "LW")
    assert E - t.exact_e(lam) == pytest.approx(stored["LW on G9 minus exact"], abs=1e-7)
    assert coef[1] == pytest.approx(stored["LW on G9 p"], abs=1e-5)


def test_term_t_was_calibrated_below_the_size_of_the_rows_remainder(stored):
    """What run 15 found after the comparison (NOTES.md 23e(i)): the rule read cases with |p| <= 2.5, the value's
    row has p = 28; at that size the form's error on the exactly known case is about 0.034, not 0.0029."""
    cal = json.loads((W3 / "el2_estimator_test.json").read_text())
    after = json.loads((W3 / "el2_estimator_test_after.json").read_text())
    p_row = stored["rule"]["fit_LW_on_G9"]["coefficients E, p, q, s, m"][1]
    assert max(abs(cal[k]["LW on G9 p"]) for k in rule.CAL_LAMS) < 2.5 < 28 < p_row < 28.3
    assert stored["rule"]["budget"]["(t) estimator on the exactly known case"] == pytest.approx(0.0029, abs=5e-5)
    lo, hi = after["0.90"], after["0.85"]
    assert lo["LW on G9 p"] < p_row < hi["LW on G9 p"]
    w = (p_row - lo["LW on G9 p"]) / (hi["LW on G9 p"] - lo["LW on G9 p"])
    at_row = lo["LW on G9 minus exact"] + w * (hi["LW on G9 minus exact"] - lo["LW on G9 minus exact"])
    assert at_row == pytest.approx(0.0345, abs=5e-4)
    u_would_be = stored["rule"]["u"] - stored["rule"]["budget"]["(t) estimator on the exactly known case"] + at_row
    assert u_would_be == pytest.approx(0.238, abs=1e-3)
