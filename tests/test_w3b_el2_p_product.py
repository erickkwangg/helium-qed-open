"""W3b item 3 (run 6): RV1's limit test of N4 on a product state (helium/w3/el2_p_product.py): the exact
1s.np state without repulsion, the families, rule PS on synthetic rows with a known answer, and the stored
rows and result. Exploratory (D-007). No published number is read."""
import json
import math
import pathlib
import sys
import types

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3",):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))
import el2_p_pl2 as ep  # noqa: E402
import el2_p_product as pp  # noqa: E402
import el2_p_split as es  # noqa: E402

T = 3.677275770280571                 # ln 2 + our own ln k_0 (pp.target(); a slow test recomputes it)
X = {2: -0.027572, 3: -0.018664, 4: -0.014054}


# ------------------------------------------------------------------------------------------------
# the state

@pytest.mark.parametrize("n", [2, 3, 4, 5])
def test_product_state_is_the_exact_eigenvector(n):
    st = pp.product_state(n)
    assert abs(float(st.energy.mid()) - float(pp.exact_energy(n))) < 1e-30
    xs = [float(v.mid()) for v in st.x]
    idx = {(f.a, f.b, f.c): i for i, f in enumerate(st.basis)}
    lead = xs[idx[(0, 0, 0)]]
    for a, coeff in enumerate(pp.series_coefficients(n)):              # the confluent series of the np orbital
        assert xs[idx[(a, 0, 0)]] / lead == pytest.approx(float(coeff), abs=1e-20)
    for (a, b, c), i in idx.items():                                   # nothing on the 1s electron or on r12
        if b or c:
            assert abs(xs[i] / lead) < 1e-20
    assert float(st.exact["T"].mid()) == pytest.approx(-float(pp.exact_energy(n)), abs=1e-25)       # virial
    assert float(st.exact["Q53"].mid()) == pytest.approx(0.5 * 2 * (1 + 1 / n**2), abs=1e-25)       # <1/r> = Z, Z/n^2
    assert float(st.Q1().mid()) == pytest.approx(16.0, abs=1e-25)      # 4 pi |1s(0)|^2 / 2: the p electron has none
    assert float(st.Q3().mid()) == pytest.approx(32 / n**2, abs=1e-25)


def test_exact_constants():
    assert pp.exact_energy(2) == -pp.Fraction(5, 2)
    assert pp.frozen_core_strength(2) == -pp.Fraction(32, 3)
    assert pp.frozen_core_strength(3) == -pp.Fraction(128, 27)
    assert [float(c) for c in pp.series_coefficients(4)] == pytest.approx([1.0, -0.5, 0.05])


# ------------------------------------------------------------------------------------------------
# the families

def _key(fams):
    return {k: [(kind, f.a, f.b, f.c, str(f.alpha), str(f.beta)) for kind, f in v] for k, v in fams.items()}


def test_families_are_w3s_with_the_outer_exponent_swapped():
    rungs = ["5", "40"]
    assert _key(pp._families("3/5", 3, rungs)) == _key(ep.families(3, rungs))
    assert _key(pp._families("3/5", 3, rungs, cross=True, cplus=1)) == _key(ep.families(3, rungs, cross=True, cplus=1))
    fams = _key(pp.product_families(3, 3, rungs))
    exps = {e for v in fams.values() for row in v for e in row[4:]}
    assert exps == {"2/3", "2", "5/2", "5", "40"}                       # 3/5 is gone, Z/n stands in its place
    w3 = _key(ep.families(3, rungs))
    assert {k: len(v) for k, v in fams.items()} == {k: len(v) for k, v in w3.items()}


# ------------------------------------------------------------------------------------------------
# rule PS on rows whose answer is known

def _fake_row(n, om, L, D, kappa=9.0, bad=False):
    """Two made-up poles (omega = 1 and e^kappa) with strength D and mean logarithm L exactly."""
    w2 = math.exp(kappa)
    t2 = L * D / (w2 * kappa)
    t1 = D - t2 * w2
    fam = {"N": 2, "omegas": [1.0, w2], "alpha_K": [t1, t2], "beta": [1.0, 1.0],
           "check1_b_quadrature_error": 1e-3 if bad else 1e-12, "check2_J_quadrature_b_relative": 1e-12,
           "check3_J_spectrum_minus_solve_relative": [1e-12, 1e-12, 1e-12]}
    return {"families": {"D": fam}, "s": 1 / 3, "E": float(pp.exact_energy(n)), "n": n, "omega": om}


def _setup(shift=0.0, e=0.0, c=2.0, bad4=False, step=0.0):
    rows, direct = {}, []
    for n in pp.NS:
        L = T + shift + c * X[n] * (1 + e / n**2)
        D = float(pp.frozen_core_strength(n)) / (1 - X[n])
        for om in (4, 3):
            rows[(n, om)] = _fake_row(n, om, L + (step if om == 3 else 0.0), D, bad=(bad4 and n == 4))
        t = rows[(n, 4)]["families"]["D"]["alpha_K"]
        direct.append({"n": n, "order": 10, "norm_rel": 1e-11, "A_K": -(t[0] + t[1]), "D_K2": D,
                       "x": 1 - float(pp.frozen_core_strength(n)) / D})
    return rows, direct


def test_fake_row_has_the_sums_it_claims():
    s = es.k_sums(_fake_row(3, 4, 3.5, -4.6))
    assert s["ratio"] == pytest.approx(3.5, abs=1e-12) and s["D_K_N"] == pytest.approx(-4.6, abs=1e-12)


def test_rule_returns_the_limit_when_the_law_holds():
    res = pp.apply_rule(*_setup(), T)
    assert res["used"].startswith("rule PS") and not res["why"]
    assert res["value"] == pytest.approx(T, abs=1e-12)
    assert res["three_point"]["L_inf"] == pytest.approx(T, abs=1e-11) and abs(res["three_point"]["e"]) < 1e-9
    assert res["u_terms"]["a_rows"] == pytest.approx(0, abs=1e-12) and res["u_terms"]["b_law"] < 1e-11
    assert res["weights"]["3"] + res["weights"]["4"] == pytest.approx(1)
    assert res["reading"] == "the limit test passes" and res["ln2_slip_excluded"] is True


def test_rule_with_a_next_term_charges_it_and_the_three_point_solve_removes_it():
    res = pp.apply_rule(*_setup(e=1.0), T)
    assert res["three_point"]["L_inf"] == pytest.approx(T, abs=1e-10)
    assert res["three_point"]["e"] == pytest.approx(1.0, abs=1e-8)
    assert abs(res["value"] - T) == pytest.approx(res["u_terms"]["b_law"], abs=1e-10)
    assert abs(res["value"] - T) <= res["u"]


def test_rule_sees_a_planted_slip_of_ln2():
    res = pp.apply_rule(*_setup(shift=math.log(2)), T)
    assert res["value"] - T == pytest.approx(math.log(2), abs=1e-10)
    assert res["reading"] == "the limit test fails" and res["ln2_slip_excluded"] is False


def test_rule_charges_the_rows_steps_with_the_weights():
    res = pp.apply_rule(*_setup(step=0.001), T)
    w = res["weights"]
    assert res["u_terms"]["a_rows"] == pytest.approx((abs(w["3"]) + abs(w["4"])) * 0.002, rel=1e-6)
    assert abs(w["3"]) + abs(w["4"]) > 5                               # the extrapolation amplifies the rows' u


def test_fallback_when_n4_fails_a_guard_and_no_value_when_a_lower_row_is_missing():
    res = pp.apply_rule(*_setup(bad4=True), T)
    assert res["used"].startswith("FALLBACK") and res["pair"] == [2, 3] and "three_point" not in res
    assert res["value"] == pytest.approx(T, abs=1e-12) and set(res["u_terms"]) == {"a_rows", "c_variable_doubled"}
    assert "4" in res["why"] and "check1" in res["why"]["4"][0]
    rows, direct = _setup()
    del rows[(3, 3)]
    res = pp.apply_rule(rows, direct, T)
    assert res["value"] is None and res["ln2_slip_excluded"] is False and "3" in res["why"]


def test_two_point_and_three_point_formulas():
    L = {n: 1.0 + 3.0 * X[n] * (1 + 0.7 / n**2) for n in pp.NS}
    l3, c3, e3 = pp.three_point(L, X)
    assert (l3, c3, e3) == pytest.approx((1.0, 3.0, 0.7), abs=1e-9)
    L0 = {n: 1.0 + 3.0 * X[n] for n in pp.NS}
    for pair in ((3, 4), (2, 3)):
        v, w = pp.two_point(L0, X, pair)
        assert v == pytest.approx(1.0, abs=1e-12) and sum(w.values()) == pytest.approx(1.0)


# ------------------------------------------------------------------------------------------------
# the stored numbers

def test_direct_rows_follow_the_law_in_the_strength():
    rows = json.loads((W3 / "el2_p_product_direct.json").read_text())["rows"]
    d = {(r["n"], r["order"]): r for r in rows}
    for n in (2, 3, 4):
        r = d[(n, 10)]
        assert abs(r["norm_rel"]) < 1e-8 and r["Q3"] == pytest.approx(32 / n**2, abs=1e-12)
        assert r["x"] == pytest.approx(X[n], abs=1e-6)
        assert r["D_K2"] == pytest.approx(d[(n, 12)]["D_K2"], abs=5e-8)          # the quadrature order
        assert r["D_fc"] == pytest.approx(float(pp.frozen_core_strength(n)))
    scaled = [d[(n, 12)]["x_scaled"] for n in (2, 3, 4, 5, 6)]
    steps = [b - a for a, b in zip(scaled, scaled[1:])]
    assert all(s > 0 for s in steps) and all(b < a for a, b in zip(steps, steps[1:]))     # it settles from below
    assert -0.0600 < scaled[-1] < -0.0570
    # x n^3/(n^2 - 1) = c (1 + e/n^2) from n = 5 and 6 gives n = 3 and 4 back to 1 % and n = 2 to 4 %
    ce = (scaled[3] - scaled[4]) / (1 / 25 - 1 / 36)
    c = scaled[4] - ce / 36
    assert c + ce / 16 == pytest.approx(scaled[2], rel=0.01) and c + ce / 9 == pytest.approx(scaled[1], rel=0.02)
    assert c + ce / 4 == pytest.approx(scaled[0], rel=0.05)


def test_stored_result_is_the_rule_on_the_stored_rows():
    path = W3 / "el2_p_product.json"
    if not path.exists():
        pytest.skip("rule PS has not been applied yet")
    stored = json.loads(path.read_text())
    direct = json.loads((W3 / "el2_p_product_direct.json").read_text())["rows"]
    res = pp.apply_rule(pp.load_rows(), direct, stored["target"])
    assert stored["target"] == pytest.approx(T, abs=1e-12)
    assert res["used"] == stored["used"] and res["reading"] == stored["reading"]
    assert res["ln2_slip_excluded"] == stored["ln2_slip_excluded"]
    if stored["value"] is not None:
        assert res["value"] == pytest.approx(stored["value"], abs=1e-12)
        assert res["u"] == pytest.approx(stored["u"], abs=1e-12)
        assert sum(res["u_terms"].values()) == pytest.approx(res["u"])
    for key, row in pp.load_rows().items():
        assert row["driver"] == "el2_p_product.py" and row["n"] == key[0] and row["omega"] == key[1]
        assert abs(row["E"] - float(pp.exact_energy(key[0]))) < 1e-12
        assert row["trk"] == pytest.approx(2.0, abs=1e-5)              # Thomas-Reiche-Kuhn holds without W


def test_stored_ps2_result_is_the_fallback_formula_with_the_new_row():
    path = W3 / "el2_p_product_ps2.json"
    if not path.exists():
        pytest.skip("rule PS2 has not been applied yet")
    stored = json.loads(path.read_text())
    direct = json.loads((W3 / "el2_p_product_direct.json").read_text())["rows"]
    rows = pp.load_rows(pp.PS2_LEVELS)
    assert set(rows) == {(2, 4), (2, 3), (3, 5), (3, 4)}
    res = pp.apply_rule(rows, direct, stored["target"], levels=pp.PS2_LEVELS, name="rule PS2")
    assert res["used"] == stored["used"] == "rule PS2 (n = 2, 3; rule PS's fallback formula)"
    assert not res["why"] and res["pair"] == [2, 3] and set(res["u_terms"]) == {"a_rows", "c_variable_doubled"}
    assert res["value"] == pytest.approx(stored["value"], abs=1e-12) and res["u"] == pytest.approx(stored["u"], abs=1e-12)
    assert res["reading"] == stored["reading"] and res["ln2_slip_excluded"] == stored["ln2_slip_excluded"]
    # the formula, by hand: the two-point extrapolation in x and its u
    L, Ls, x = res["L"], res["L_step"], res["x"]
    w3 = x["2"] / (x["2"] - x["3"])
    assert res["value"] == pytest.approx((1 - w3) * L["2"] + w3 * L["3"], abs=1e-12)
    for k in ("2", "3"):
        assert res["u_n"][k] == pytest.approx(2 * abs(L[k] - Ls[k]) + res["u_missing_weight"][k], abs=1e-12)
    assert res["u_terms"]["a_rows"] == pytest.approx(abs(1 - w3) * res["u_n"]["2"] + abs(w3) * res["u_n"]["3"], abs=1e-12)
    assert res["u_terms"]["c_variable_doubled"] == pytest.approx(2 * abs(res["value"] - res["L_inf_alt"]), abs=1e-12)
    # the two rules share n = 2's rows and n = 3's row at Omega = 4
    ps = json.loads((W3 / "el2_p_product.json").read_text())
    assert ps["L"]["2"] == pytest.approx(L["2"], abs=1e-12) and ps["L"]["3"] == pytest.approx(Ls["3"], abs=1e-12)
    assert ps["used"].startswith("FALLBACK") and ps["reading"] == "undecided" and ps["u"] > 1


def test_check3_of_n4_fails_only_at_the_photon_energy_next_to_its_pole():
    """NOTES 44k (an addendum): 4p lies (Z^2/2)(1/9 - 1/16) above 3s and 3d, so the 3S^e and 3D^e families have a
    level 0.0028 from check 3's lowest photon energy, k = 0.1. The check fails there and nowhere else."""
    gap = 0.1 - 2 * (1 / 9 - 1 / 16)
    for om in (4, 3):
        row = json.loads((W3 / "el2_p_product_rows" / f"n4_O{om}.json").read_text())
        assert row["kcheck"] == [0.1, 100.0, 1e4]
        c3 = {f: p["check3_J_spectrum_minus_solve_relative"] for f, p in row["families"].items()}
        for fam in ("S", "D"):
            assert min(abs(w + 0.1) for w in row["families"][fam]["omegas"]) == pytest.approx(gap, abs=1e-5)
            assert abs(c3[fam][1]) < 1e-9 and abs(c3[fam][2]) < 1e-11
        assert abs(c3["S"][0]) > 1e-6                                   # the failure rule PS's guard saw
        assert all(abs(v) < 1e-8 for v in c3["Pe"])                     # no such level in 3P^e
        assert min(abs(w + 0.1) for w in row["families"]["Pe"]["omegas"]) > 1.0
    for key in ("n2_O4", "n3_O4", "n3_O5"):                             # the states of the values: no level near k = 0.1
        row = json.loads((W3 / "el2_p_product_rows" / f"{key}.json").read_text())
        for p in row["families"].values():
            assert min(abs(w + 0.1) for w in p["omegas"]) > 0.09
            assert all(abs(v) < 1e-8 for v in p["check3_J_spectrum_minus_solve_relative"])


@pytest.mark.slow
def test_target_is_our_own_lnk0_plus_ln2():
    assert pp.target() == pytest.approx(T, abs=1e-12)
    assert T == pytest.approx(math.log(2) + 2.984128556, abs=2e-7)     # ln k_0 of hydrogen 1s, 2.984 128 556


@pytest.mark.slow
def test_smoke_row_runs_w3s_builder_without_repulsion_and_restores_it():
    """A tiny row (n = 2, Omega = 2, rungs 5 and 40): the signatures of H = T - Z V. Without repulsion 1s2s is
    degenerate with 1s2p (with it, 2^3S lies 0.042 below 2^3P), the lowest 3D^e level is 1s3d at
    (Z^2/2)(1/4 - 1/9) and the lowest 3P^e level is 2p2p at 3/2."""
    import pfam
    import states
    keep = (states.solve_state, pfam.exact_components, ep.families)
    args = types.SimpleNamespace(n=2, omega=2, rungs=["5", "40"], order=8, workers=1, check3_prec=0, out=None,
                                 third=None, steep_omega=None, amax=1, cplus=0, cross=False, spectator=[],
                                 omega_family=[])
    row = pp.build(args)
    assert (states.solve_state, pfam.exact_components, ep.families) == keep
    assert row["E"] == pytest.approx(-2.5, abs=1e-14) and row["trk"] == pytest.approx(2.0, abs=1e-6)
    fam = row["families"]
    assert abs(fam["S"]["lowest_omega"]) < 1e-9
    assert 0.5 * 4 * (1 / 4 - 1 / 9) <= fam["D"]["lowest_omega"] < 0.2790
    assert 1.5 <= fam["Pe"]["lowest_omega"] < 1.51
    s = es.k_sums(row)
    assert s["A_K_N"] == pytest.approx(1.294048400, rel=1e-3)          # the direct A_K of the state (order 10)
    assert math.isfinite(s["ratio"])
