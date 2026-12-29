"""W3b item 1 (run 5): rule FK3 for the finite part of the label-cross part of E_L3 of 2^3S
(helium/w3/el3_cross_rule.py). Exploratory (D-007). No published number is read."""
import json
import math
import pathlib
import re
import sys
from fractions import Fraction

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))
import el3_cross_rule as rule  # noqa: E402


def _grid(lo, hi, q=1.02):
    n = int(math.log(hi / lo) / math.log(q))
    om = lo * q ** (np.arange(n) + 0.5)
    return om, om * math.log(q)                       # points and d(omega) of a geometric grid


def _synthetic(cuts=None):
    """Three channels with a known finite part. 'Nuclear' weights with a tail like omega^(-5/2) (they give
    A + D/k + E/k^(3/2)), in the E1E3 channel only; and in every channel weights w_ch omega^(-3/2) above omega = 4,
    with w_ch = -B_ch/pi and sum B_ch = 0, on one common grid, so that they cancel pole by pole in the sum.
    cuts: {channel: energy above which that channel's omega^(-3/2) weights are left out} (the 'rows')."""
    B = {"E2": -0.0092, "E1E3": 0.0163, "M1": -0.0071}
    om_n, d_n = _grid(0.5, 1e12)
    w_n = -1.3 * 2.0 * om_n ** 0.5 / (om_n + 4.0) ** 3 * d_n * 4.0          # density ~ omega^(1/2)/(omega + 4)^3
    om_e, d_e = _grid(4.0, 1e12)
    ch = {}
    for name, b in B.items():
        w = (-b / math.pi) * om_e ** -1.5 * d_e
        keep = om_e < cuts[name] if cuts else np.ones_like(om_e, bool)
        ch[name] = (om_e[keep], w[keep])
    full_e = {name: float(np.sum((-b / math.pi) * om_e ** -1.5 * d_e)) for name, b in B.items()}
    ch["E1E3"] = (np.concatenate([ch["E1E3"][0], om_n]), np.concatenate([ch["E1E3"][1], w_n]))
    A = dict(full_e)
    A["E1E3"] += float(np.sum(w_n))
    c = {"A": A, "A_cross": sum(A.values()), "B": B, "D": -float(np.sum(w_n * om_n)), "u_D": 0.0}
    exact = float(np.sum(w_n * om_n * np.log(om_n)))                         # the omega^(-3/2) weights cancel pole by pole
    return ch, c, exact


def test_the_closed_forms_of_the_completion():
    w, om0 = 0.003, 27.0
    ks = np.array([0.5, 30.0, 4000.0])
    om, d = _grid(om0, 1e14, 1.001)
    direct = np.array([np.sum(w * om ** -1.5 * d * k / (om + k)) for k in ks])
    assert np.allclose(rule.comp_response(ks, w, om0), direct, rtol=2e-6)
    # its integral by a fine trapezoid in sqrt(k)
    s = np.linspace(0.0, math.sqrt(500.0), 200001)
    f = rule.comp_response(np.maximum(s, 1e-12) ** 2, w, om0) * 2 * s
    assert rule.comp_integral(500.0, w, om0) == pytest.approx(float(np.sum((f[1:] + f[:-1]) / 2) * (s[1] - s[0])), rel=1e-8)
    # large k: the closure and the B/sqrt(k) term
    k = 1e9
    assert rule.comp_response(k, w, om0) == pytest.approx(2 * w / math.sqrt(om0) - math.pi * w / math.sqrt(k), rel=1e-6)


def test_big_f_of_one_pole_tends_to_w_omega_ln_omega():
    ch = {"E2": (np.array([7.0]), np.array([0.3]))}
    F = rule.big_f(ch, None, 1e9, 0.3, -0.3 * 7.0)
    assert F == pytest.approx(0.3 * 7.0 * math.log(7.0), rel=1e-6)


def test_the_estimator_on_a_synthetic_case_with_a_known_answer():
    """The pipeline (completion, F, form Q on GK) on synthetic channels: with all weights present, and with each
    channel's omega^(-3/2) weights cut at a different energy, as on the rows (25, 29 and 300)."""
    ch, c, exact = _synthetic()
    full = rule.fit_form(rule.GRIDS["GK"], [rule.big_f(ch, None, K, c["A_cross"], c["D"]) for K in rule.GRIDS["GK"]])[0]
    assert abs(full - exact) < 0.02 * abs(exact) + 0.01
    cut, c2, _ = _synthetic({"E2": 29.0, "E1E3": 25.0, "M1": 300.0})
    comp = rule.completion(cut, c2)
    for name, target in (("E2", 29.0), ("E1E3", 25.0), ("M1", 300.0)):
        assert comp[name]["omega_ch"] == pytest.approx(target, rel=0.03)
    got = rule.est(cut, c2)[0]
    assert abs(got - full) < 0.01                                           # the completion gives the uncut answer back
    without = rule.est(cut, c2, with_completion=False)[0]
    assert abs(without - full) > 0.1                                        # and it matters


def test_a_wrong_sign_of_a_closure_defect_is_caught():
    cut, c2, _ = _synthetic({"E2": 29.0, "E1E3": 25.0, "M1": 300.0})
    c2 = dict(c2, A=dict(c2["A"], E2=c2["A"]["E2"] - 0.01))
    assert math.isnan(rule.completion(cut, c2)["E2"]["omega_ch"])


def test_the_constants_are_the_stored_ones():
    c = rule.constants(10)
    lab = json.loads((W3 / "el3_m1_labels.json").read_text())["rows"][-1]
    assert c["A_cross"] == pytest.approx(lab["A3"]["cross"], rel=1e-12)
    assert sum(c["B"].values()) == pytest.approx(0.0, abs=1e-17)
    bee = json.loads((W3 / "el3_tail_number.json").read_text())["rows"][1]["Q6T(b^2)"] * 4 / 15
    assert c["B"]["E2"] + c["B"]["E1E3"] == pytest.approx(bee, rel=1e-12) and c["B"]["M1"] == pytest.approx(-bee, rel=1e-12)
    assert c["D_Z"] == pytest.approx(-1.2362334, abs=1e-6)
    assert c["D"] == pytest.approx(c["D_Z"] + sum(c["D_free_terms"].values()), rel=1e-14)
    assert c["u_D"] == pytest.approx(abs(rule.PTP_LEADING) / 2, rel=1e-4)


def test_the_two_channel_factors_are_the_derived_densities():
    """B_E2 = -(6/10) c(s, s) and B_E1E3 = +(4/10) c(U, w) for a parallel to b, over 4 pi (Q_6T(b^2) = 4 pi int b^2 a^2);
    the densities are read from el3_tail_form.json if it stores them, else from its text output."""
    text = (W3 / "el3_tail_form.txt").read_text()
    m1 = re.search(r"c\(s, s\)\s*:\s*alpha = (\d+)\*pi/(\d+),\s*beta = (-?\d+)\*pi/(\d+)", text)
    m2 = re.search(r"c\(U, w\)\s*:\s*alpha = (\d+)\*pi/(\d+),\s*beta = (-?\d+)\*pi/(\d+)", text)
    css = Fraction(int(m1.group(1)), int(m1.group(2))) + Fraction(int(m1.group(3)), int(m1.group(4)))
    cuw = Fraction(int(m2.group(1)), int(m2.group(2))) + Fraction(int(m2.group(3)), int(m2.group(4)))
    assert Fraction(-6, 10) * css / 4 == Fraction(-26, 75) and Fraction(4, 10) * cuw / 4 == Fraction(46, 75)
    assert rule.B_FACTORS == {"E2": -26 / 75, "E1E3": 46 / 75, "M1": -4 / 15}
    assert Fraction(-26, 75) + Fraction(46, 75) == Fraction(4, 15)


def test_the_q10_term_of_d_free_is_read_from_n2s_output():
    """(3/4)(T_2 + T_4), electron-electron part, at N2's first check point (|r1 - r2| = 23): 1/(5 r^4)."""
    text = (ROOT / "helium" / "derivation" / "n2" / "n2_l3_cross_output.txt").read_text()
    t2 = Fraction(re.search(r"T2 ee : ours = \[(-?\d+/\d+)", text).group(1))
    t4 = Fraction(re.search(r"T4 ee : ours = \[(-?\d+/\d+)", text).group(1))
    assert "r1=(-12, -12, -6), r2=(6, 2, -3)" in text
    r2 = (-12 - 6) ** 2 + (-12 - 2) ** 2 + (-6 + 3) ** 2
    assert r2 == 23 ** 2 and Fraction(3, 4) * (t2 + t4) * r2 ** 2 == Fraction(1, 5)


def test_the_leading_order_bracket_of_the_unevaluated_term():
    text = (ROOT / "helium" / "derivation" / "n2" / "n2_l3_cross_output.txt").read_text()
    q18 = float(re.search(r"Q18_0 = ([0-9.e+-]+)\)", text).group(1))
    assert rule.PTP_LEADING == pytest.approx(32 * (q18 - 1 / 486), rel=1e-9) and -0.0124 < rule.PTP_LEADING < -0.0122


RESULT = W3 / "el3_cross_23S.json"


@pytest.mark.skipif(not RESULT.is_file(), reason="rule FK3 not applied yet")
def test_the_stored_result_is_the_rule_on_the_stored_rows():
    stored = json.loads(RESULT.read_text())["rule"]
    again = rule.apply_rule()
    assert (stored["value"] is None) == (again["value"] is None)
    assert again["est_V"] == pytest.approx(stored["est_V"], rel=1e-9)
    assert again["sum_of_budget_I"] == pytest.approx(stored["sum_of_budget_I"], rel=1e-6)
    if stored["value"] is not None:
        assert stored["value"] == pytest.approx(rule.PREF * stored["I"], rel=1e-12)
        assert stored["u"] == pytest.approx(rule.PREF * sum(stored["budget_I"].values()), rel=1e-12)
