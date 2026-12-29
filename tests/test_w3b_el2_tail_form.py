"""Tests of helium/w3/el2_tail_form.py (W3b run 3, exploratory): the derived large-k tail of three pieces of P_L2,
the readings beside the stored rows and rule FK2. No published number is used."""
import json
import math
import pathlib
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
sys.path.insert(0, str(W3))
import el2_kdirect as kd  # noqa: E402
import el2_p3cross as fk  # noqa: E402
import el2_tail_form as tf  # noqa: E402


def test_identities_hold():
    assert all(tf.commutator_identities().values())
    assert all(tf.pointwise_identities().values())
    assert all(v == 1 for v in tf.base_transforms().values())
    assert tf.cusp_model()[1]


def test_q_integrals_and_coefficients():
    c = tf.cached_coefficients()
    assert sp.simplify(c["K_direct, one pairing, per |a|^2"] - sp.Rational(8, 3) * sp.pi) == 0
    assert sp.simplify(c["p3_cross, one pairing, per |a|^2"] - sp.Rational(4, 3) * sp.pi) == 0
    assert sp.simplify(c["K_all, one nucleus-electron pair, per Z^2 psi0^2 tr M"] + 2 * sp.sqrt(2) * sp.pi / 3) == 0
    forms, (q3, q6t, zz) = tf.tail_coefficients()
    assert sp.simplify(forms["K_direct"] + sp.Rational(4, 3) * q6t) == 0
    assert sp.simplify(forms["p3_cross"] + sp.Rational(2, 3) * q6t) == 0
    assert sp.simplify(forms["K_all"] - 4 * sp.sqrt(2) * zz**2 * q3 / 3) == 0
    # the two pieces' tails stand as 2 to 1, and both are negative for a positive Q_6T
    assert sp.simplify(forms["K_direct"] / forms["p3_cross"]) == 2


def test_s_wave_part_in_position_space():
    """A second route for one part of the q integral of K_direct: its l = 0 part. In position space the l = 0 part of
    (1/2) K a is (2/3) a/r, minus its Laplacian is (8 pi/3) a delta^3(r), and the l = 0 part of X g is (a/3)/r, on
    which the free resolvent gives u = (1 - exp(-sqrt(k) r))/(k r) with u(0) = 1/sqrt(k): (8 pi/9)|a|^2/sqrt(k).
    In q space the same part is the product of the two angular averages."""
    r, k = sp.symbols("r k", positive=True)
    u = (1 - sp.exp(-sp.sqrt(k) * r)) / (k * r)
    assert sp.simplify(-(sp.diff(u, r, 2) + 2 * sp.diff(u, r) / r) + k * u - 1 / r) == 0
    assert sp.limit(u, r, 0) == 1 / sp.sqrt(k)
    position = sp.Rational(8, 3) * sp.pi * sp.Rational(1, 3) / sp.sqrt(k)
    ft_K, ft_rar, _ = tf.transforms()
    avg = lambda m: (m.applyfunc(tf.sphere) / (4 * sp.pi))                               # noqa: E731
    xf0 = avg(sp.Rational(1, 2) * ft_K) * tf.AV
    xg0 = avg(ft_rar)
    q_space = (xf0.T * xg0)[0] * 4 * sp.pi / (2 * sp.pi)**3 * sp.integrate(1 / (tf.Q**2 + k), (tf.Q, 0, sp.oo))
    assert sp.simplify(q_space / (tf.AV.T * tf.AV)[0] - position) == 0


def test_remainder_two_points_is_exact_for_its_form():
    E, C, Dp, D = -0.04, -0.02, 0.03, 0.0266
    S = lambda k: D + E / math.sqrt(k) + (C * math.log(k) + Dp) / k                     # noqa: E731
    k = sp.Symbol("k", positive=True)
    for K in (10.0, 30.0, 100.0):
        rem, c, g, rem0 = tf.remainder_two_points(K, S(K), S(K / 3), D, E)
        exact = float(sp.integrate((E / sp.sqrt(k) + (C * sp.log(k) + Dp) / k) / k, (k, K, sp.oo)))
        assert abs(rem - exact) < 1e-12
        assert abs(c - C) < 1e-12 and abs(g - (C * math.log(K) + Dp)) < 1e-12
        assert abs(rem0 - (rem - C / K)) < 1e-14


def test_free_fit_recovers_its_form():
    ks = (1e2, 1e3, 1e4)
    ys = [35.0 + (-40.0 * math.log(k) + 30.0) / math.sqrt(k) for k in ks]
    e, c, d = tf.free_fit(ks, ys)
    assert abs(e - 35.0) < 1e-9 and abs(c + 40.0) < 1e-8 and abs(d - 30.0) < 1e-7


def test_numbers_are_the_stored_ones_and_follow_from_h3():
    stored = json.loads((W3 / "el2_tail_form.json").read_text())
    assert all(stored["checks"].values()) and tf.derive_checks_pass()
    for state in ("23S", "23P"):
        num, own = tf.numbers(state)
        for name, val in num.items():
            assert abs(val - stored["numbers"][state]["E"][name]) < 1e-12
        assert abs(num["K_direct"] + 4 * own["Q6T"] / 3) < 1e-14
        assert abs(num["p3_cross"] + 2 * own["Q6T"] / 3) < 1e-14
        assert abs(num["K_all"] - 4 * math.sqrt(2) * 4 * own["Q3"] / 3) < 1e-12
    # the state's own Q_3 of the label rows (quadrature) is H3's exact one
    direct = json.loads((W3 / "el2_split_direct.json").read_text())["rows"][-1]
    assert abs(direct["Q3"] / tf.own_values("23S")["Q3"] - 1) < 1e-7


def _pairs():
    pairs = {n: (kd.load_minus(n), kd.load_plus(n)) for n in kd.NAMES if kd.plus_path(n).exists()}
    return pairs, {n: kd.label_strengths(p[0]["omega_s"], 10) for n, p in pairs.items()}


def test_rule_fk2_record_is_reproduced_from_the_stored_rows():
    stored = json.loads((W3 / "el2_fk2_23S.json").read_text())
    pairs, labels10 = _pairs()
    num = tf.numbers("23S")[0]
    for which in fk.PIECES:
        res = tf.apply_fk2(pairs, labels10, kd.label_strengths(10, 8), which, num[which], num["K_all"], tf.q6t_relative_u("23S"))
        rec = stored["pieces"][which]["rule"]
        assert abs(res["value"] - rec["value"]) < 1e-10 and abs(res["u"] - rec["u"]) < 1e-10
        assert abs(sum(res["terms"].values()) - res["u"]) < 1e-15
        # the rule's value lies inside rule FK's u of rule FK's value, and its u is the smaller one
        old = json.loads((W3 / "el2_fk_23S.json").read_text())["pieces"][which]["rule"]
        assert abs(res["value"] - old["value"]) < old["u"] and res["u"] < old["u"]
    assert abs(stored["readings"]["P_L2_cross_finite_part"] - 9.6373) < 5e-4


def test_rule_fk2_guards():
    pairs, labels10 = _pairs()
    num = tf.numbers("23S")[0]
    args = (labels10, kd.label_strengths(10, 8), "K_direct", num["K_direct"], num["K_all"], 0.0)
    assert tf.DROPPED_GUARD in kd.guards(*pairs["W10"], labels10["W10"])
    assert "no_value" in tf.apply_fk2({k: v for k, v in pairs.items() if k != "H8"}, *args)
    assert "no_value" in tf.apply_fk2(pairs, *args, checks_ok=False)
    broken = dict(pairs)
    minus, plus = pairs["W10"]
    broken["W10"] = (minus, dict(plus, trk=2.01))
    assert "guards failed" in tf.apply_fk2(broken, *args)["no_value"]


def test_known_case_is_closer_with_the_derived_tail():
    pairs, labels10 = _pairs()
    e_all = tf.numbers("23S")[0]["K_all"]
    for K in (10.0, 30.0, 100.0, 1000.0):
        r = tf.known_case2(pairs["W10"][0], labels10["W10"], K, e_all)
        assert abs(r["error"]) < 0.25 * abs(r["rule_FK_error"])
    r30 = tf.known_case2(pairs["W10"][0], labels10["W10"], 30.0, e_all)
    assert abs(r30["error_over_remainder"]) < 0.05


def test_free_fit_of_the_known_case_brackets_the_derived_coefficient():
    stored = json.loads((W3 / "el2_tail_rows.json").read_text())["known_case"]["23S"]
    rel = [f["relative"] for row in stored["rows"].values() for f in row["fits"]]
    assert min(rel) < 0 < max(rel) and max(abs(x) for x in rel) < 0.011
    # recomputed for one row
    import el2_split as es
    row = kd.load_minus("W10")
    tr = tf.TRIPLES[0]
    e_fit = tf.free_fit(tr, tf.y_own(es.kp_k(row, np.array(tr)), es.k_sums(row), tr))[0]
    assert abs(e_fit - stored["rows"]["W10"]["fits"][0]["E"]) < 1e-6


@pytest.mark.slow
def test_leading_forms_on_the_model():
    assert all(tf.leading_forms_on_the_model().values())


def test_logreading_record_is_reproduced_and_inside_the_rule_u():
    rec = json.loads((W3 / "el2_fk2_logreading.json").read_text())["pieces"]
    analog = json.loads((W3 / "el2_tail_hydrogen.json").read_text())["logarithm"]
    num = tf.numbers("23S")[0]
    minus, plus = kd.load_minus("W10"), kd.load_plus("W10")
    lab = kd.label_strengths(10, 10)
    for which in fk.PIECES:
        row = rec[which]["rows"]["30"]
        assert abs(row["C_analog"] - analog[which]["C_prime_from_last_fit"]) < 1e-12
        r = tf.estimate2(minus, plus, lab, which, 30.0, num[which])
        est3 = kd.C2 * (r["F"] + 2 * num[which] / math.sqrt(30.0) + (r["G"] + row["C_analog"]) / 30.0)
        assert abs(est3 - row["est3"]) < 1e-10 and abs(r["est"] - row["est2"]) < 1e-10
        assert abs(row["shift"]) < 0.1 * rec[which]["u_of_rule_FK2"]


def test_kpart_reading_is_reproduced_and_the_rows_agree():
    """The reading added after the run's record: rule FK2's estimator on the K part as a whole of each stored row."""
    import el2_split as es
    rec = json.loads((W3 / "el2_tail_kpart.json").read_text())["states"]
    s = rec["23S"]
    # the five rows agree far better than their plain sums or ratio forms do
    assert s["spread_est2"]["1000.0"] < 2e-4 and s["spread_est2"]["3000.0"] < 5e-4
    assert s["spread_plain"] > 0.02 and s["spread_ratio_form"] > 0.02
    # every row's est2 at K = 3000 lies inside run 29's u of run 29's value
    run29 = json.loads((W3 / "el2_split_23S.json").read_text())["value"]
    for row in s["rows"].values():
        assert abs(row["est2"]["3000.0"] - run29["E_L2_K"]) < run29["u"]
    # one cell recomputed
    row = kd.load_minus("W10")
    tg = kd.targets(kd.label_strengths(10, 10))
    est, _ = tf.kpart_estimate(lambda k: float(es.kp_k(row, [k])[0]), lambda K: fk.integral_part(row, K, "K"),
                               tg["A_minus"], tg["D_minus"], tf.numbers("23S")[0]["K_all"], 3000.0)
    assert abs(est - s["rows"]["W10"]["est2"]["3000.0"]) < 1e-9
    # 2^3P: the rows agree to 2e-3 at K = 1000 and lie above run 30's value there (its own reading said it leans low)
    p = rec["23P"]
    run30 = json.loads((W3 / "el2_p_split_23P.json").read_text())["rule"]
    assert p["spread_est2"]["1000.0"] < 2e-3
    assert all(run30["value"] < r["est2"]["1000.0"] < run30["value"] + run30["u"] for r in p["rows"].values())
