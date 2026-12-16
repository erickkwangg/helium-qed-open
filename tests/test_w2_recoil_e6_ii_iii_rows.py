"""Task R3 (W2), run 18: the stored points of E_ii and E_iii of the alpha^6 m^2/M correction of
helium 2^3S (helium/w2/recoil_e6_ii_iii_rows/), the rule applied to them, and the stored values.
Reads files only. Estimates."""

import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

import recoil_e6_ii_iii as r23  # noqa: E402

H, T = 0.01, 0.001
SIZES = {"B": {4: 57, 6: 134, 8: 260}, "C": {4: 48, 6: 118, 8: 235}}


def _points():
    return r23.load_points(r23.ROW_DIR)


def _row(points, omega_s, name, nm, omega_p):
    return points[omega_s][name]["rows"][nm]["by_omega_P"][str(omega_p)]


def _value(points, omega_s, name, nm, omega_p, key="transformed"):
    return float(_row(points, omega_s, name, nm, omega_p)[key])


def test_every_production_point_is_stored_with_the_rules_settings():
    points = _points()
    assert r23.PRODUCTION == {10: ((4, 6, 8), ("k0", "k1", "k-1", "k2", "k-2", "t1", "t-1")),
                              12: ((4, 6, 8), ("k0", "k1", "k-1"))}
    for omega_s, (omega_ps, names) in r23.PRODUCTION.items():
        assert set(points[omega_s]) == set(names)
        for name in names:
            p = points[omega_s][name]
            assert p["quadrature_n"] == 8 and p["rule"] == "log" and p["omega_P"] == list(omega_ps)
            kind, mult, t, kappa = r23.parse_point(name)
            assert p["t"] == str(t) and p["kappa"] == str(kappa)
            for nm in r23.NAMES:
                for op in omega_ps:
                    assert _row(points, omega_s, name, nm, op)["N_P"] == SIZES[nm][op]
    assert points[10]["k0"]["N_S"] == 411 and points[12]["k0"]["N_S"] == 658


def test_kappa_zero_is_run6s_stored_row():
    """At t = kappa = 0 the new code must return run 6's transformed sum of the same bases (log rule,
    order 8), which is stored with twelve decimals; the terms are summed in another order here."""
    points = _points()
    store = json.loads(r23.SSO_STORE.read_text())["rows"]
    seen = 0
    for nm in r23.NAMES:
        stored = {(r["omega_S"], r["omega_P"]): float(r["transformed"]) for r in store[nm]
                  if r["quadrature_n"] == 8 and r["rule"] == "log"}
        for omega_s, (omega_ps, _) in r23.PRODUCTION.items():
            for op in omega_ps:
                if (omega_s, op) in stored:
                    assert abs(_value(points, omega_s, "k0", nm, op) - stored[(omega_s, op)]) < 2e-12
                    seen += 1
    assert seen == 8          # Omega_P = 6 and 8 for both S bases and both operators; run 6 has no row of Omega_P = 4


def test_plain_sum_lies_above_the_transformed_one_and_both_fall_with_the_basis():
    points = _points()
    for nm in r23.NAMES:
        for omega_s, (omega_ps, names) in r23.PRODUCTION.items():
            for name in names:
                plain = [_value(points, omega_s, name, nm, op, "plain") for op in omega_ps]
                smooth = [_value(points, omega_s, name, nm, op, "smooth_second_order") for op in omega_ps]
                for op, pl in zip(omega_ps, plain):
                    assert pl > _value(points, omega_s, name, nm, op)
                assert plain == sorted(plain, reverse=True) and smooth == sorted(smooth, reverse=True)


def test_stretched_states_follow_the_exact_law():
    """A known answer: under H + t T, E_X(t) (1 + t)^5 = E_X(0). In the fixed bases of Omega_S = 10 the
    transformed sums follow it at t = +-1/1000 to 6e-7, 8e-8 and 2e-8 for Omega_P = 4, 6, 8."""
    points = _points()
    for nm in r23.NAMES:
        for op, bound in ((4, 6e-7), (6, 8e-8), (8, 2.2e-8)):
            e0 = _value(points, 10, "k0", nm, op)
            dev = {s: _value(points, 10, f"t{s}", nm, op) / e0 * (1 + s * T) ** 5 - 1 for s in (1, -1)}
            assert max(abs(v) for v in dev.values()) < bound, (nm, op, dev)
            assert dev[1] * dev[-1] < 0                      # odd in t: an error of the slope


def test_hellmann_feynman_of_the_perturbed_states():
    points = _points()
    hf = r23.hellmann_feynman(points[10])
    assert hf is not None and abs(float(hf)) < 2e-10
    assert r23.hellmann_feynman(points[12]) is None          # three points only
    assert abs(float(points[10]["k0"]["p1p2_exact"]) - float(points[12]["k0"]["p1p2_exact"])) < 1e-12


def test_the_four_forms_of_the_cross_sum():
    """Plain, two half-transformed and the transformed cross sum are one number in a complete basis.
    All are negative for both operators; the plain one creeps towards the transformed one; the
    transformed one has all but stopped moving; <g|U_d> equals <U|g_d> to the quadrature's error."""
    points = _points()
    for nm, step in (("B", 5e-8), ("C", 1.2e-8)):
        for omega_s in (10, 12):
            x = [_value(points, omega_s, "k0", nm, op, "cross_transformed") for op in (4, 6, 8)]
            plain = [_value(points, omega_s, "k0", nm, op, "cross_plain") for op in (4, 6, 8)]
            assert all(v < 0 for v in x + plain)
            assert abs(x[2] - x[1]) < step and abs(x[2] - x[1]) < abs(x[1] - x[0]) / 10
            gaps = [abs(p - t) for p, t in zip(plain, x)]
            assert gaps == sorted(gaps, reverse=True) and gaps[2] > 30 * 2e-5      # the plain sum is far from converged
            for key in ("cross_half_left", "cross_half_right"):
                assert abs(_value(points, omega_s, "k0", nm, 8, key) - x[2]) < 4e-5
            block = points[omega_s]["k0"]["rows"][nm]
            gud, ugd = float(block["gud"]), float(block["ugd"])
            assert abs(gud - ugd) < 5e-9 * abs(gud)


def test_the_rule_gives_the_stored_values():
    points = _points()
    stored = json.loads(r23.OUT_JSON.read_text())
    expected = {"B": ("0.0444620541175", "2.36e-5"), "C": ("-0.00244081687526", "9.9e-6")}
    for nm in r23.NAMES:
        res = r23.apply_rule(points, nm)
        part = r23.PART[nm]
        assert res["bad"] == [] and res["value_row"] == (12, 8) and res["scaling_row"] == (10, 8)
        assert r23.mp.nstr(res["value"], 12) == stored["values"][part] == expected[nm][0]
        assert r23.mp.nstr(res["u"], 3) == stored["u"][part] == expected[nm][1]
        assert abs(res["value"] - (res["S"] + res["M"] + res["X"])) < 1e-25
        # the largest term of u is the distance of the half-transformed forms from the transformed one
        assert max(res["u_X_terms"], key=res["u_X_terms"].get) == "half_forms"
        assert float(res["u_X_terms"]["half_forms"]) > 0.7 * float(res["u"])
    b, c = r23.apply_rule(points, "B"), r23.apply_rule(points, "C")
    assert abs(float(b["S"]) - 0.093610380635) < 1e-12 and abs(float(c["S"]) - 0.00553877487) < 1e-12
    assert abs(float(b["M"]) + 0.002853026272) < 1e-12 and abs(float(c["M"]) - 0.005795381265) < 1e-12
    assert abs(float(b["X"]) + 0.046295300245) < 1e-12 and abs(float(c["X"]) + 0.013774973010) < 1e-12


def test_what_the_sign_of_the_cross_part_of_H_C_does():
    """A recorded observation, not a claim (NOTES.md 24e). With the operators as PYP16 prints them, our
    E_iii = S + M + X = -0.002 441. The same three numbers with the sign of X reversed give 0.025 109,
    which is PYP16's printed 0.025 11 within its rounding. For E_ii the printed sign gives the printed
    value, and the reversed sign is far from it. Whether our sign or the paper's number is wrong is
    not known; the blind checker and the expert have to look."""
    points = _points()
    b, c = r23.apply_rule(points, "B"), r23.apply_rule(points, "C")
    printed = {"B": 0.04446, "C": 0.02511}                  # PYP16 Table 3 (target records of T-003)
    assert abs(float(b["value"]) - printed["B"]) < 5e-6
    assert abs(float(b["S"] + b["M"] - b["X"]) - printed["B"]) > 0.09
    assert abs(float(c["value"]) - printed["C"]) > 0.027
    assert abs(float(c["S"] + c["M"] - c["X"]) - printed["C"]) < 5e-6
    assert abs(float(c["value"]) - printed["C"] - 2 * float(c["X"])) < 5e-6


def test_one_diagnostic_pair_outside_the_rule():
    """kappa = +-2h at Omega_S = 12, run after the comparison and stored under names the rule does not
    read (NOTES.md 24h). With it the five-point derivative exists at the value's bases: it lies
    1.08e-6 (B) and 7.8e-7 (C) below the three-point one, which is what the rule's term for the
    difference formula, taken from Omega_S = 10, allows. It changes no value and no u."""
    points = _points()
    assert set(points[12]) == {"k0", "k1", "k-1"}            # the rule's loader does not see the pair
    both = dict(points[12])
    for name in ("k2", "k-2"):
        both[name] = json.loads((r23.ROW_DIR / f"diagnostic_s12_{name}.json").read_text())
        assert both[name]["point"] == name and both[name]["omega_S"] == 12 and both[name]["quadrature_n"] == 8
    for nm, m5, gap in (("B", -0.0028541030418, -1.0768e-6), ("C", 0.0057946059165, -7.7535e-7)):
        q = r23.row_quantities(both, nm, 8)
        assert abs(float(q["M_five"]) - m5) < 1e-12
        assert abs(float(q["M_five"] - q["M_three"]) - gap) < 2e-10
        q10 = r23.row_quantities(points[10], nm, 8)
        assert abs(float(q10["M_five"] - q10["M_three"]) - float(q["M_five"] - q["M_three"])) < 1e-9
        res = r23.apply_rule(points, nm)
        assert abs(float(res["u_M_terms"]["difference_formula"]) - abs(gap)) < 1e-9
    assert abs(float(r23.hellmann_feynman(both))) < 2e-10
