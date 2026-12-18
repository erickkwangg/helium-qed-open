"""Task R3d (W2), item 1: E_i on one more basis with the vectors over the basis in long double
(helium/w2/recoil_e6_i_ld.py). The long-double basis functions against the stored double ones,
the exact hand-over to the solve, and rule 3 on rows made from stored numbers. No published number
enters these tests."""

import copy
import json
import pathlib
import sys

import flint
import numpy as np
import pytest

W2 = pathlib.Path(__file__).resolve().parents[1] / "helium" / "w2"
sys.path.insert(0, str(W2))
import recoil_e6_i_ld as m  # noqa: E402
import recoil_e6_i_value as rv  # noqa: E402

LD = np.longdouble


def _stored():
    return {tag: m.load(tag, m.STORED_DIR) for tag in list(rv.POINTS) + list(rv.NOISE) + list(rv.POINTS2)}


def _inputs():
    ea = json.loads((W2 / "ea_prime_third_23S.json").read_text())
    e4 = float(json.loads((W2 / "eq_23S.json").read_text())["values"]["E4"])
    run9 = {r["omega"]: float(r["EA_prime_transformed"]) for r in ea["rows"] if r.get("quadrature_n") == 10}
    return float(ea["values"]["EA_prime"]), float(ea["u"]["EA_prime"]), e4, run9


def _made_up_new(stored, run9):
    """Rows for the rule made from stored numbers: Omega = 12 'gives' what the stored rows of Omega = 10,
    order 10 hold (with N at rest put on run 9's row of Omega = 12), the control repeats the stored rows of
    Omega = 8, and the noise tests show nothing."""
    quiet = {"largest": {"N_transformed": 0.0, "X_Y_both": 0.0}}
    new = {"o12_n10_rest": copy.deepcopy(stored["o10_n10_rest"]), "o12_n10_k1": copy.deepcopy(stored["o10_n10_k1"]),
           "o12_n10_k-1": copy.deepcopy(stored["o10_n10_k-1"]),
           "o8_n8_rest": copy.deepcopy(stored["o8_n8_rest"]), "o8_n8_k1": copy.deepcopy(stored["o8_n8_k1"])}
    new["o12_n10_rest"]["N_transformed"] = run9[12]
    for tag in ("o12_n10_rest", "o12_n10_k1"):
        new[tag]["noise"], new[tag]["noise_reported"] = copy.deepcopy(quiet), copy.deepcopy(quiet)
    return new


def _rule(new, stored=None):
    stored = stored or _stored()
    ea_prime, u_ea, e4, run9 = _inputs()
    return m.apply_rule3(new, stored, ea_prime, u_ea, e4, run9[12], run9[10])


def test_the_long_double_basis_functions_are_the_stored_ones():
    import recoil_e5  # noqa: F401  (puts the solver's modules on the path)
    import spin_second_order as sso
    from states import STATE_SETUPS, build_basis

    basis = build_basis("S", STATE_SETUPS["2^3S"]["sets"], 4)
    rng = np.random.default_rng(5)
    r1, r2 = rng.uniform(0.05, 5.0, 300), rng.uniform(0.05, 5.0, 300)
    r12 = np.abs(r1 - r2) + rng.uniform(0.05, 0.95, 300) * (r1 + r2 - np.abs(r1 - r2))
    prim = sso.Primitives.of_state(basis, np.ones(len(basis)), -1)
    pv = prim.values(r1, r2, r12)
    pv = pv[:, 0::2] - pv[:, 1::2]
    phi = m.BasisLD(basis).values(r1, r2, r12)
    assert phi.dtype == LD and phi.shape == pv.shape == (300, len(basis))
    assert np.max(np.abs(phi.astype(float) - pv) / np.abs(pv).max(axis=0)) < 1e-13
    # antisymmetric: exchanging the electrons changes the sign, exactly
    assert np.all(m.BasisLD(basis).values(r2, r1, r12) == -phi)


def test_integer_powers_by_products_keep_long_double_digits():
    a = np.array([LD(1) + LD(2) ** -40, LD(3) / LD(7)], dtype=LD)
    P = m.BasisLD._powers(a, 5)
    assert P.dtype == LD and np.all(P[:, 0] == 1) and np.all(P[:, 1] == a)
    # (1 + e)^2 = 1 + 2e + e^2: double would return 1 + 2e only if it kept e at all; e = 2^-40 squared is 2^-80
    assert P[0, 2] - LD(1) == LD(2) ** -39        # 2^-80 is below long double's last bit, 2^-39 is kept
    assert float(P[0, 2]) - 1.0 == 2.0**-39
    assert abs(P[1, 5] - (LD(3) / LD(7)) ** 5) < LD(10) ** -18


def test_a_long_double_enters_the_solve_exactly():
    from ea_prime import to_arb

    old = flint.ctx.prec
    flint.ctx.prec = 256
    try:
        v = LD(1) + LD(2) ** -60                  # not a double
        assert float(v) == 1.0
        assert (to_arb(v) - 1) * flint.arb(2) ** 60 == 1
    finally:
        flint.ctx.prec = old


class _State:
    def __init__(self, x, energy):
        self.x, self.energy = x, energy


def test_the_solve_with_all_right_hand_sides_at_once_equals_the_stored_one():
    import recoil_e6_i_cross as rc

    S = flint.fmpq_mat([[2, 1, 0], [1, 3, 1], [0, 1, 4]])
    H = flint.fmpq_mat([[-1, 2, 0], [2, 1, 1], [0, 1, 5]])
    old = flint.ctx.prec
    flint.ctx.prec = 256
    try:
        # the lowest state of (H, S), from the double-precision solution polished by one exact step
        w, v = np.linalg.eig(np.linalg.solve(np.array(S.tolist(), float), np.array(H.tolist(), float)))
        k = int(np.argmin(w.real))
        state = _State([flint.arb(float(c)) for c in v[:, k].real], flint.arb(float(w[k].real)))
        rng = np.random.default_rng(2)
        vec = {name: rng.standard_normal(3) for name in ("a", "b", "c")}
        lefts, rights = vec, {"b": vec["b"], "c": vec["c"]}
        stored = rc.reduced_bilinear(S, H, state, lefts, rights, prec=256)
        new = m.reduced_bilinear_ld(S, H, state, {k: v.astype(LD) for k, v in lefts.items()},
                                    {k: v.astype(LD) for k, v in rights.items()}, prec=256)
        for pair, value in stored[0].items():
            assert abs(new[0][pair] - value) < 1e-13 * max(1.0, abs(value))
        assert new[1] == pytest.approx(stored[1], rel=1e-13) and new[2] == pytest.approx(stored[2], rel=1e-15)
        with m.long_double_solve():
            assert rc.reduced_bilinear is m.reduced_bilinear_ld
        assert rc.reduced_bilinear is not m.reduced_bilinear_ld
    finally:
        flint.ctx.prec = old


def test_no_value_while_a_row_is_missing():
    stored = _stored()
    new = _made_up_new(stored, _inputs()[3])
    del new["o12_n10_k-1"]
    out = _rule(new, stored)
    assert out["value"] is None and out["missing"] == ["o12_n10_k-1"]


def test_fed_the_stored_rows_the_rule_returns_rule_2s_value_and_only_the_stored_terms_of_u():
    stored = _stored()
    ea_prime, u_ea, _, run9 = _inputs()
    out = _rule(_made_up_new(stored, run9), stored)
    rule2 = json.loads((W2 / "e6_recoil_i_23S.json").read_text())
    assert all(out["guards"].values())
    assert out["value"] == pytest.approx(float(rule2["values"]["E_i"]), abs=1e-10)
    two = rule2["rule_outcome"]
    r_x = stored["noise_o10_rest"]["largest"]["X_Y_both"]
    r_n = stored["noise_o10_k1"]["largest"]["N_transformed"]
    # no step between the 'new' and the stored rows: what is left of the basis terms is the stored rounding, doubled
    assert out["u_X_Y_terms"]["basis"] == pytest.approx(2 * r_x) and out["u_M_terms"]["basis"] == pytest.approx(200 * r_n)
    assert out["u_X_Y_terms"]["forms"] == pytest.approx(two["u_X_Y_terms"]["forms"])
    assert out["u_X_Y_terms"]["quadrature"] == pytest.approx(two["u_X_Y_terms"]["quadrature"])
    assert out["u_M_terms"]["five-point"] == pytest.approx(two["u_M_terms"]["five-point"])
    assert out["u_M_terms"]["quadrature"] == pytest.approx(two["u_M_terms"]["quadrature"])
    assert out["u_M_terms"]["stretching"] == pytest.approx(two["u_M_terms"]["stretching"])
    assert out["u"] == pytest.approx(u_ea + out["u_X_Y"] + out["u_M"])
    assert out["u_M"] == pytest.approx(sum(out["u_M_terms"].values()))
    # the addendum's terms are zero here: the made-up row at rest sits on run 9's row
    assert out["u_X_Y_terms"]["point values (addendum)"] == 0.0 and out["u_M_terms"]["point values (addendum)"] == 0.0


def test_the_addendum_adds_the_distance_from_run_9s_row_and_a_hundred_times_it():
    stored = _stored()
    run9 = _inputs()[3]
    base = _rule(_made_up_new(stored, run9), stored)
    new = _made_up_new(stored, run9)
    new["o12_n10_rest"]["N_transformed"] -= 4e-9
    out = _rule(new, stored)
    assert out["value"] == base["value"]                # N at rest enters no value
    assert out["u_X_Y_terms"]["point values (addendum)"] == pytest.approx(4e-9, rel=1e-6)
    assert out["u_M_terms"]["point values (addendum)"] == pytest.approx(4e-7, rel=1e-6)
    assert out["u"] - base["u"] == pytest.approx(4e-9 + 4e-7, rel=1e-6)


def test_a_step_from_the_stored_basis_and_the_noise_enter_u_as_the_rule_says():
    stored = _stored()
    run9 = _inputs()[3]
    base = _rule(_made_up_new(stored, run9), stored)
    new = _made_up_new(stored, run9)
    new["o12_n10_k1"]["N_transformed"] += 4e-7          # M rises by 4e-7/(2h) = 2e-5
    new["o12_n10_rest"]["X_Y_both"] += 3e-5
    new["o12_n10_k1"]["noise"]["largest"]["N_transformed"] = 2e-9
    new["o12_n10_rest"]["noise"]["largest"]["X_Y_both"] = 5e-9
    out = _rule(new, stored)
    assert out["M"] - base["M"] == pytest.approx(2e-5, rel=1e-6)
    assert out["u_M_terms"]["basis"] - base["u_M_terms"]["basis"] == pytest.approx(4e-5, rel=1e-6)
    assert out["u_M_terms"]["noise"] == pytest.approx(2e-7)
    assert out["u_X_Y_terms"]["basis"] - base["u_X_Y_terms"]["basis"] == pytest.approx(6e-5, rel=1e-6)
    assert out["u_X_Y_terms"]["noise"] == 5e-9
    assert out["value"] - base["value"] == pytest.approx(5e-5, rel=1e-6)
    assert out["u"] > base["u"]


def test_a_spoiled_control_stops_the_rule():
    stored = _stored()
    run9 = _inputs()[3]
    for tag, key in (("o8_n8_rest", "N_transformed"), ("o8_n8_k1", "N_transformed"), ("o8_n8_rest", "X_Y_both")):
        new = _made_up_new(stored, run9)
        new[tag][key] += 1e-7
        out = _rule(new, stored)
        assert out["guards"]["G1 control"] is False and out["value"] is None
        assert sum(not v for v in out["guards"].values()) == 1


def test_the_controls_limits_are_the_stored_noise_tests():
    stored = _stored()
    ctl = m.control(_made_up_new(stored, _inputs()[3]), stored)
    assert ctl["holds"] and all(v == 0.0 for v in ctl["found"].values())
    assert ctl["limits"] == {"N at rest": stored["noise_o10_rest"]["largest"]["N_transformed"],
                             "N at kappa = +h": stored["noise_o10_k1"]["largest"]["N_transformed"],
                             "X_Y at rest": stored["noise_o10_rest"]["largest"]["X_Y_both"]}
    assert all(1e-8 < v < 1e-7 for v in ctl["limits"].values())


def test_a_row_far_from_run_9s_row_stops_the_rule():
    stored = _stored()
    run9 = _inputs()[3]
    new = _made_up_new(stored, run9)
    new["o12_n10_rest"]["N_transformed"] += 3e-6
    out = _rule(new, stored)
    assert out["guards"]["run 9's row of Omega = 12, order 10"] is False and out["value"] is None


@pytest.mark.slow
def test_the_new_loop_reproduces_the_stored_point_on_the_smallest_basis():
    """Omega = 4, order 4 (about half a minute): the new loop in double and in long double against
    recoil_e6_i_cross.point, at rest and at kappa = 1/100."""
    from fractions import Fraction

    import recoil_e6_i_cross as rc

    for kappa in (0, Fraction(1, 100)):
        a = rc.point(4, n=4, kappa=kappa, log=lambda s: None)
        b = m.point_ld(4, n=4, kappa=kappa, arithmetic="double", log=lambda s: None)
        c = m.point_ld(4, n=4, kappa=kappa, noise_test=True, log=lambda s: None)
        for key, value in a.items():
            if isinstance(value, float) and key != "ortho_check":
                assert abs(b[key] - value) < 1e-11 and abs(c[key] - value) < 1e-11, key
        assert c["noise"]["largest"]["N_transformed"] < 1e-12 and c["noise_reported"]["largest"]["N_transformed"] < 1e-12


def test_the_report_can_be_written_from_rows_on_disk(tmp_path, monkeypatch, capsys):
    stored = _stored()
    new = _made_up_new(stored, _inputs()[3])
    for tag, row in new.items():
        (tmp_path / f"{tag}.json").write_text(json.dumps(row))
    monkeypatch.setattr(m, "ROW_DIR", tmp_path)
    data = m.assemble(write=False)
    text = capsys.readouterr().out
    rule2 = json.loads((W2 / "e6_recoil_i_23S.json").read_text())
    assert data["values"]["E_i"] == rule2["values"]["E_i"]
    # the stored value of rule 2 is rounded to ten decimals, so the printed difference is its rounding
    assert abs(float(text.split("rule 3 minus rule 2: ")[1].split()[0])) < 1e-10
    assert "guards: G1 control: holds" in text and "FAILS" not in text and "NO VALUE" not in text
    # with rule 2's own E_i the recoil row's sum would not move; its u would change by the two u's difference
    effect = data["recoil_row_effect"]
    assert effect["sum"] == pytest.approx(effect["stored_sum"], abs=1e-9) and "NOT formed again" in text
    assert effect["u"] - effect["stored_u"] == pytest.approx(float(data["u"]["E_i"]) - float(rule2["u"]["E_i"]), abs=2e-6)
    assert effect["stored_kHz"] == pytest.approx(-29.975896, abs=1e-5)       # the stored row, in kHz
    (tmp_path / "o12_n10_k1.json").unlink()
    data = m.assemble(write=False)
    assert "values" not in data and "NO VALUE: missing: o12_n10_k1" in capsys.readouterr().out


def test_the_stored_outcome_follows_from_the_stored_rows_by_the_rule(capsys):
    data = m.assemble(write=False)
    text = capsys.readouterr().out
    stored = json.loads(m.OUT_JSON.read_text())
    assert data == stored and text == m.OUT_TXT.read_text()
    out = stored["rule_outcome"]
    assert out["missing"] == [] and len(out["guards"]) == 6 and all(out["guards"].values())
    assert stored["values"] == {"E_i": "1.1900512809", "X_Y": "-16.1288924441", "M": "0.1291286920"}
    assert stored["u"] == {"E_i": "6.12e-05", "X_Y": "3.17e-05", "M": "2.81e-05"}
    assert out["value"] == pytest.approx(-out["E_A_prime"] + out["M"] + out["X_Y"], abs=1e-15)
    assert out["u"] == pytest.approx(out["u_E_A_prime"] + out["u_X_Y"] + out["u_M"], rel=1e-12)


def test_what_the_new_rows_say():
    """Pins of the outcome that the notes quote (NOTES.md 29c): estimates, not exact."""
    out = json.loads(m.OUT_JSON.read_text())["rule_outcome"]
    rule2 = json.loads((W2 / "e6_recoil_i_23S.json").read_text())
    # the control: long-double vectors reproduce the stored double rows of Omega = 8 far inside the limits
    assert max(abs(v) for v in out["control"]["found"].values()) < 1e-11 < 1e-8 < min(out["control"]["limits"].values())
    # the two code paths for N at rest agree to 1e-9 at Omega = 12 (7e-9 at Omega = 10 with double vectors)
    assert abs(out["checks"]["N(o12_n10_rest) - run 9's row"]) < 1e-9
    assert 7e-9 < abs(out["checks"]["N(stored o10_n10_rest) - run 9's row of Omega = 10"]) < 8e-9
    # M fell from Omega = 10 to 12, by less than a twentieth of the step before it; X_Y moved by 6e-7
    assert out["M3"]["o12_n10"] - out["M3"]["o10_n10"] == pytest.approx(-7.468e-6, abs=2e-9)
    assert out["M3"]["o10_n8"] - out["M3"]["o8_n8"] == pytest.approx(1.7996e-4, abs=1e-8)
    assert out["X_Y"] - out["X_Y_stored_o10_n10"] == pytest.approx(5.72e-7, abs=2e-9)
    # u: the one-sided forms of X_Y and the basis step of M are the two largest terms
    assert out["u_X_Y_terms"]["forms"] == pytest.approx(2.85e-5, rel=0.01) and out["u_M_terms"]["basis"] == pytest.approx(2.23e-5, rel=0.01)
    assert out["u_X_Y_terms"]["forms"] + out["u_M_terms"]["basis"] > 0.8 * out["u"]
    # the noise test at 1e-17 moves the sums about a hundred times more than at 1e-18 (it goes with the square)
    for key in ("X_Y at rest", "N at rest", "N at kappa = +h"):
        assert 40 < out["noise_reported"][key] / out["noise_rule"][key] < 110
    # against rule 2: 6.9e-6 lower, inside rule 2's u, with a u 6.7 times smaller
    assert out["value"] - float(rule2["values"]["E_i"]) == pytest.approx(-6.90e-6, abs=1e-8)
    assert abs(out["value"] - float(rule2["values"]["E_i"])) < float(rule2["u"]["E_i"])
    assert float(rule2["u"]["E_i"]) / out["u"] == pytest.approx(6.75, abs=0.05)


def test_the_comparison_table_holds_the_new_row_beside_rule_2s():
    table = (W2 / "compare_w2_output.txt").read_text().splitlines()
    new = [line for line in table if line.startswith("E_i, R3d")]
    old = [line for line in table if line.startswith("E_i of E^(6,1)")]
    assert len(new) == 1 and len(old) == 1 and table.index(new[0]) == table.index(old[0]) + 1
    assert "  agree  [" in new[0] and "PYP16 Table 3" in new[0] and new[0].split("[")[1] == old[0].split("[")[1]


def test_the_stored_diagnostic_follows_from_the_stored_rows_and_enters_nothing(capsys):
    """The two diagnostics outside the rule (NOTES.md 29e): Omega = 10 with long-double vectors, and
    Omega = 12 at order 8. They are reported; the rule does not read them."""
    out = m.diagnostic(write=False)
    text = capsys.readouterr().out
    assert out == json.loads(m.DIAG_JSON.read_text()) and text == m.DIAG_TXT.read_text()
    assert not any("diagnostic" in tag for tag in m.POINTS) and "diagnostic" not in json.dumps(json.loads(m.OUT_JSON.read_text()))
    ld = out["long double minus stored double, Omega = 10, order 10"]
    noise = out["stored noise tests of Omega = 10 (1e-15 on the double vectors)"]
    # the stored double-precision rows of Omega = 10 were sound: off by less than their noise tests, M by 1e-8
    assert abs(ld["N at rest"]) < 8e-9 and abs(ld["N at kappa = +h"]) < 4e-10 and abs(ld["N at kappa = -h"]) < 4e-10
    assert abs(ld["X_Y (both sides)"]) < 8e-10 and abs(ld["M (three-point)"]) < 1.1e-8
    assert all(abs(ld[k]) < noise[k] for k in ("N at rest", "N at kappa = +h", "X_Y (both sides)"))
    # so M's fall from Omega = 10 to 12 is not their rounding
    step = out["step Omega = 10 to 12"]
    assert step["M, between long-double rows"] == pytest.approx(-7.479e-6, abs=2e-9)
    assert step["M, against the stored double row (the rule's)"] == pytest.approx(-7.468e-6, abs=2e-9)
    assert step["X_Y, between long-double rows"] == pytest.approx(5.73e-7, abs=2e-9)
    # the quadrature step from order 8 to 10 is the same at Omega = 12 as at Omega = 10, where the rule took it
    q = out["quadrature step, order 8 to 10"]
    assert q["X_Y at Omega = 12 (long double)"] == pytest.approx(q["X_Y at Omega = 10 (stored; the rule's term)"], rel=0.01)
    assert q["M at Omega = 12 (long double)"] == pytest.approx(q["M at Omega = 10 (stored; the rule's term)"], rel=0.03)
    assert q["N at rest at Omega = 12 (long double)"] == pytest.approx(q["N at rest at Omega = 10 (stored)"], rel=0.01)
