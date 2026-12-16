"""Tests for task R3 (W2), run 9: the third term taken out of E'_A's second-order sum
(helium/w2/ea_prime.py --third, ea_prime_third_23S.py; NOTES.md section 15). All physics numbers are
estimates.
"""
import json
import math
import pathlib
import sys
from decimal import Decimal

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "h5"))

import ea_prime as ea  # noqa: E402
import ea_prime_third_23S as third  # noqa: E402

D = Decimal


def test_identity_for_any_u_with_the_projected_resolvent():
    """The identity behind the transformed sums (NOTES.md 11c, 12c, 15a), on matrices: for an exact
    eigenvector psi of a symmetric H, any f orthogonal to psi and ANY vector U, with g = (H - E) U,
        f.G'.f = (f - g).G'.(f - g) - 2 U'.f + U'.g,     U' = U - psi (psi.U),
    where G' is (E - H)^-1 on the complement of psi. U need not be of the form Q psi."""
    rng = np.random.default_rng(9)
    n = 14
    a = rng.standard_normal((n, n))
    h = a + a.T
    w, v = np.linalg.eigh(h)
    energy, psi = w[0], v[:, 0]
    proj = np.eye(n) - np.outer(psi, psi)
    resolvent = proj @ np.linalg.pinv(proj @ (energy * np.eye(n) - h) @ proj) @ proj
    hp = rng.standard_normal(n)
    f = hp - psi * (psi @ hp)
    u = rng.standard_normal(n)
    g = (h - energy * np.eye(n)) @ u
    up = u - psi * (psi @ u)
    lhs = f @ resolvent @ f
    rhs = (f - g) @ resolvent @ (f - g) - 2 * up @ f + up @ g
    assert abs(lhs) > 0.1 and abs(lhs - rhs) < 1e-10 * max(1.0, abs(lhs))
    assert abs(psi @ g) < 1e-12                       # <psi|g> = 0 for the exact state


def test_third_term_parts_are_the_covariances_they_claim_to_be():
    """ea_prime.third_term_parts on a made-up grid: X_f3 = <U3'|H'_A psi - <H'_A> psi> and
    X_g3 = <Q' psi|g3> + <U3'|g> + <U3'|g3>, with U3' = U3 - <U3> psi and Q' = Q - <Q>, all means taken
    in the same quadrature; and the check columns."""
    rng = np.random.default_rng(2)
    m = 40
    w = rng.random(m)
    psi, u3, ha, q, g, g3, inv = (rng.standard_normal(m) for _ in range(7))
    integral = lambda x, y: float(np.sum(w * x * y))
    s = integral(psi, psi)
    sums = {"u3": integral(psi, u3), "u3f": integral(u3, ha), "fpw": integral(psi, ha), "qfpw": integral(q * psi, ha),
            "u3gq": integral(u3, g), "qg3": integral(q * psi, g3), "u3g3": integral(u3, g3), "g3": integral(psi, g3),
            "inv": integral(psi, psi * inv), "u3d": integral(psi, u3), "f": integral(psi, ha) + 0.25,
            "qf": integral(q * psi, ha) - 0.5}
    qbar, psi_g = integral(psi, q * psi) / s, integral(psi, g) / s
    parts = ea.third_term_parts(sums, s, qbar, psi_g)
    u3p = u3 - sums["u3"] / s * psi
    qp = (q - qbar) * psi
    hr = sums["fpw"] / s
    assert parts["X_f3"] == pytest.approx(integral(u3p, ha - hr * psi) / s, abs=1e-12)
    assert parts["X_g3"] == pytest.approx((integral(qp, g3) + integral(u3p, g) + integral(u3p, g3)) / s, abs=1e-12)
    c = parts["third"]
    assert c["Q_g3"] == pytest.approx(integral(qp, g3) / s, abs=1e-12)
    assert c["U3_g"] == pytest.approx(integral(u3p, g) / s, abs=1e-12)
    assert c["U3_mean_minus_virial"] == pytest.approx(sums["u3"] / s - 0.5 * sums["inv"] / s, abs=1e-12)   # Z/4 = 1/2
    assert c["U3_mean_minus_h5"] == 0.0 and c["psi_g3"] == pytest.approx(sums["g3"] / s)
    assert c["H_A_prime_by_parts"] - c["H_A_prime_pointwise"] == pytest.approx(0.25 / s)
    assert c["Q_f_pointwise_minus_by_parts"] == pytest.approx(0.5 / s + qbar * 0.25 / s)


def test_third_term_vectors_by_a_second_route_and_in_blocks(monkeypatch):
    """ea_prime.vectors_regularized_ld(third=True) on a few points of log_rule (Omega = 4): the vectors
    b and gv are those of the call without the third term; gv3 = <Phi_n|g3> and the new integrals equal
    sums formed point by point with ea_pointwise.third_term (run 8's stored, tested function) and
    spin_second_order.Primitives; and two blocks of points add up to the whole."""
    import ea_pointwise as epw
    import spin_second_order as sso
    from states import solve_state

    st = solve_state("2^3S", 4)
    full = ea.log_rule(4)
    pick = np.sort(np.random.default_rng(5).choice(full[0].size, 90, replace=False))
    points = tuple(a[pick] for a in full)
    monkeypatch.setattr(ea, "log_rule", lambda n: points)
    energy = st.energy.mid()
    b0, gv0, sums0 = ea.vectors_regularized_ld(st, energy, n=4, chunk=17, mu=ea.MU_EE)
    b, gv, gv3, sums = ea.vectors_regularized_ld(st, energy, n=4, chunk=17, mu=ea.MU_EE, third=True)
    assert np.array_equal(b, b0) and np.array_equal(gv, gv0) and gv3.dtype == np.longdouble
    assert all(sums[k] == sums0[k] for k in sums0)
    # the second route: one point at a time
    r1, r2, r12, w = points
    pw = epw.PointwiseState(st)
    pairs = [epw.third_term(pw, *p) for p in zip(r1, r2, r12)]
    u3, g3 = np.array([p[0] for p in pairs]), np.array([p[1] for p in pairs])
    fields = pw.fields(r1, r2, r12)
    pv = sso.Primitives.of_state(st.basis, np.ones(len(st.basis)), -1).values(r1, r2, r12)
    phi = pv[:, 0::2] - pv[:, 1::2]
    scale = 1 / (2 * math.pi**2)
    ref = phi.T @ (w * g3) * scale
    assert float(np.max(np.abs(ref))) > 0
    assert float(np.max(np.abs(gv3 - ref)) / np.max(np.abs(ref))) < 1e-10
    for key, value in (("u3", np.sum(w * fields["psi"] * u3)), ("u3f", np.sum(w * u3 * fields["HA"])),
                       ("fpw", np.sum(w * fields["psi"] * fields["HA"])), ("u3g3", np.sum(w * u3 * g3)),
                       ("g3", np.sum(w * fields["psi"] * g3)),
                       ("inv", np.sum(w * fields["psi"] ** 2 * (1 / r1 + 1 / r2)))):
        assert sums[key] == pytest.approx(float(value) * scale, rel=1e-9, abs=1e-13), key
    assert sums["u3d"] == pytest.approx(sums["u3"], rel=1e-12)        # U3 from H5's derivatives of psi
    # blocks of points
    halves = [ea.vectors_regularized_ld(st, energy, n=4, chunk=17, mu=ea.MU_EE, third=True, part=(k, 2)) for k in (0, 1)]
    for i, whole in enumerate((b, gv, gv3)):
        total = halves[0][i] + halves[1][i]
        assert float(np.max(np.abs(total - whole)) / np.max(np.abs(whole))) < 1e-15
    for key in sums:
        assert halves[0][3][key] + halves[1][3][key] == pytest.approx(sums[key], rel=1e-12, abs=1e-15), key
    # without basis functions the integrals are the same and the vectors are zero
    bz, _, gz, sums_psi = ea.vectors_regularized_ld(st, energy, n=4, chunk=17, mu=ea.MU_EE, third=True, with_basis=False)
    assert not bz.any() and not gz.any() and all(sums_psi[k] == sums[k] for k in sums)


def _row(omega, n, value, second, **checks):
    c = {"U3_mean_minus_virial": 1e-10, "psi_g3": 1e-8, "Q_g3": 0.05, "U3_g": 0.05}
    c.update(checks)
    return {"omega": omega, "N": 1, "quadrature_n": n, "third": True, "psi_only": False, "mu": -0.25,
            "arithmetic": "longdouble", "EA_prime_transformed": value, "smooth_second_order": second,
            "expectation_part": "0", "EA_prime_two_terms": value, "smooth_second_order_two_terms": second,
            "H_A_prime": json.loads((W2 / "eq_23S.json").read_text())["values"]["E4"], "psi_g": 1e-8,
            "Q_g": "1", "Q_g_check": "1", "checks_third": c}


def test_rule_guard_and_criterion_on_made_up_rows(monkeypatch):
    """ea_prime_third_23S.apply_rule and is_project_row on made-up rows: the value is the row of the
    largest Omega at its highest order; u is twice the basis step at that order plus twice the step to
    the highest order run (at the largest Omega that has both) plus the rounding term; no value without
    a rounding test or with one above the guard; and the value is the project's row only if its u is
    smaller than the u of both older values."""
    rows = [_row(6, 10, "-17.100000", "-0.030"), _row(6, 12, "-17.100002", "-0.030"),
            _row(10, 10, "-17.200000", "-0.031"), _row(12, 10, "-17.200010", "-0.032"), _row(4, 8, "-17.0", "-0.02")]
    data = {"rows": rows}
    monkeypatch.setattr(third, "rounding_term", lambda omega: None)
    assert third.apply_rule(data) is None and not third.is_project_row(data)
    monkeypatch.setattr(third, "rounding_term", lambda omega: D("2e-6"))
    assert third.apply_rule(data) is None
    monkeypatch.setattr(third, "rounding_term", lambda omega: D("1e-9") if omega == 12 else None)
    value, u, parts = third.apply_rule(data)
    assert value == D("-17.200010") and (parts["omega"], parts["n"], parts["omega_prev"]) == (12, 10, 10)
    assert (parts["omega_quadrature"], parts["orders"]) == (6, (10, 12))
    assert u == 2 * D("0.000010") + 2 * D("0.000002") + D("1e-9") and all(parts["checks"].values())
    others = [D(json.loads((W2 / f).read_text())["u"]["EA_prime"]) for f in third.OTHER_VALUES]
    assert u < min(others) and third.is_project_row(data)
    # a larger basis step: u above the one-term value's u, so not the project's row
    data2 = {"rows": rows[:3] + [_row(12, 10, "-17.200040", "-0.032")] + rows[4:]}
    assert third.apply_rule(data2)[1] > min(others) and not third.is_project_row(data2)
    # a failing check: the rule still reports, but the value cannot be the project's row
    data3 = {"rows": rows[:3] + [_row(12, 10, "-17.200010", "-0.032", U3_mean_minus_virial=1e-6)] + rows[4:]}
    assert not third.apply_rule(data3)[2]["checks"]["U3_mean"] and not third.is_project_row(data3)
    data4 = {"rows": rows[:3] + [_row(12, 10, "-17.200010", "-0.0305")] + rows[4:]}      # the second-order part rises
    assert not third.apply_rule(data4)[2]["checks"]["second_order_falls"]


def test_run10_rule_on_made_up_rows(monkeypatch, tmp_path):
    """The rule of run 10 (docstring of ea_prime_third_23S.py): a value whose own row has Omega >= 14 is judged
    by Hylleraas' principle at ONE state (the stored fixed-state test of that row against the next smaller
    basis) instead of the row-to-row check; below Omega = 14 nothing changes. Made-up rows."""
    rows = [_row(6, 10, "-17.100000", "-0.030"), _row(6, 12, "-17.100002", "-0.030"),
            _row(10, 10, "-17.200000", "-0.031"), _row(12, 10, "-17.200010", "-0.0305")]   # 10 -> 12: it rises
    new = _row(14, 10, "-17.200011", "-0.03049")                                           # 12 -> 14: it rises again
    monkeypatch.setattr(third, "rounding_term", lambda omega: D("1e-9"))
    path = tmp_path / "fixed.json"
    monkeypatch.setattr(third, "FIXED_STATE", path)

    def store(**changes):
        t = {"omega_state": 14, "omega_small": 12, "quadrature_n": 10, "large_minus_small": -2e-8,
             "check_against_second_order_energy": 1e-22, "second_order_large_basis": "-0.03049"}
        t.update(changes)
        path.write_text(json.dumps({"rows": [t]}))

    # below Omega = 14 the row-to-row check stands, whatever the fixed-state file holds
    store(omega_state=12, omega_small=10, second_order_large_basis="-0.0305")
    old = third.apply_rule({"rows": rows})[2]["checks"]
    assert old["second_order_falls"] is False and "second_order_falls_at_fixed_state" not in old
    assert third.valid_value({"rows": rows}) is None
    # with a row of Omega = 14 and no fixed-state test of it: no value
    data = {"rows": rows + [new]}
    checks = third.apply_rule(data)[2]["checks"]
    assert checks["second_order_falls_at_fixed_state"] is False and "second_order_falls" not in checks
    assert third.valid_value(data) is None
    # with the test stored and passed: the value is the new row, u from its step, the quadrature step and rounding
    store()
    value, u, parts = third.valid_value(data)
    assert value == D("-17.200011") and (parts["omega"], parts["omega_prev"], parts["n"]) == (14, 12, 10)
    assert u == 2 * D("0.000001") + 2 * D("0.000002") + D("1e-9") and parts["fixed_state_step"] == -2e-8
    assert [str(s) for s in parts["second_order_steps"]] == ["-0.001", "0.0005", "0.00001"]   # reported, no condition
    assert third.is_project_row(data)
    # it fails if the second-order part rises at the fixed state, if the constrained code did not return the
    # row's own second-order part, if the stored test belongs to another row, or without a rounding test
    for bad in ({"large_minus_small": 3e-9}, {"check_against_second_order_energy": 1e-9},
                {"second_order_large_basis": "-0.0304"}, {"omega_small": 10}, {"quadrature_n": 8}):
        store(**bad)
        assert third.valid_value(data) is None
    store()
    monkeypatch.setattr(third, "rounding_term", lambda omega: None if omega == 14 else D("1e-9"))
    assert third.apply_rule(data) is None
    # the other checks still have to hold
    monkeypatch.setattr(third, "rounding_term", lambda omega: D("1e-9"))
    data5 = {"rows": rows + [_row(14, 10, "-17.200011", "-0.03049", psi_g3=1e-5)]}
    assert third.valid_value(data5) is None and third.valid_value(data) is not None


def test_run11_rule_on_made_up_rows(monkeypatch, tmp_path):
    """The rule of run 11 (docstring of ea_prime_third_23S.py) on made-up rows. It applies as soon as the store
    holds a row of Omega = 13: the value is that row (a row of Omega = 14 is not used); u is twice the step from
    Omega = 12, plus twice the larger quadrature step, plus the two rounding terms; no value without the jobs
    fixed in advance or with a rounding term above the guard; and three checks compare a step at Omega = 13
    with the same step one basis earlier."""
    rows = [_row(6, 10, "-17.100000", "-0.030"), _row(6, 12, "-17.100002", "-0.030"),
            _row(10, 10, "-17.200000", "-0.031"), _row(12, 10, "-17.200010", "-0.0305"),
            _row(14, 10, "-17.200100", "-0.0309")]                       # the row of Omega = 14: never used
    new = _row(13, 10, "-17.200006", "-0.03051")
    rows[3]["expectation_part"], new["expectation_part"] = "-17.1", "-17.2"
    fixed, exp13, exp12, coef = (tmp_path / f for f in ("fixed.json", "e13.json", "e12.json", "c13.json"))
    monkeypatch.setattr(third, "FIXED_STATE", fixed)
    monkeypatch.setattr(third, "EXPECTATION", {13: exp13, 12: exp12})
    monkeypatch.setattr(third, "COEFFICIENTS", {13: coef})
    monkeypatch.setattr(third, "rounding_term", lambda omega: D("1e-9") if omega == 13 else D("3e-6") if omega == 14 else None)

    def store(fall=-2e-8, fall_prev=-7e-8, second="-0.03051", q13="-17.2000030", q12="-17.10000295", draws=(4e-9, -6e-9)):
        tests = [{"omega_state": 13, "omega_small": 12, "quadrature_n": 10, "large_minus_small": fall,
                  "check_against_second_order_energy": 1e-22, "second_order_large_basis": second},
                 {"omega_state": 12, "omega_small": 10, "quadrature_n": 10, "large_minus_small": fall_prev,
                  "check_against_second_order_energy": 1e-22, "second_order_large_basis": "-0.0305"}]
        fixed.write_text(json.dumps({"rows": tests}))
        for path, omega, value in ((exp13, 13, q13), (exp12, 12, q12)):
            r = dict(_row(omega, 12, "0", "0"), psi_only=True, expectation_part=value)
            path.write_text(json.dumps({"rows": [r]}))
        coef.write_text(json.dumps({"rows": [{"omega": 13, "draws": [{"expectation_part": d} for d in draws]}]}))

    # without a row of Omega = 13 the older rules stand: the largest Omega is 14, its rounding term is above the guard
    store()
    assert third.apply_rule({"rows": rows}) is None
    data = {"rows": rows + [new]}
    value, u, parts = third.valid_value(data)
    assert value == D("-17.200006") and (parts["run"], parts["omega"], parts["omega_prev"], parts["n"]) == (11, 13, 12, 10)
    assert parts["step_basis"] == D("0.000004") and parts["step_before"] == D("-0.000010")
    # quadrature step: the larger of -3.0e-6 (Omega = 13, expectation part) and -2e-6 (the rows of Omega = 6)
    assert parts["quadrature_top"] == D("-0.0000030") and parts["quadrature_six"] == D("-0.000002")
    assert u == 2 * D("0.000004") + 2 * D("0.0000030") + D("1e-9") + D("6e-9") and all(parts["checks"].values())
    assert third.is_project_row(data) and "run 11" in third.table(data) and "u = 1.4e-5" in third.table(data)
    # the smaller quadrature step at Omega = 13: the rule takes that of Omega = 6
    store(q13="-17.2000010", q12="-17.1000010")
    assert third.valid_value(data)[1] == 2 * D("0.000004") + 2 * D("0.000002") + D("1e-9") + D("6e-9")
    # each new check, and the check at a fixed state
    for bad, name in (({"fall": -9e-8}, "fixed_state_fall_not_larger"), ({"q12": "-17.1000029"}, "quadrature_step_regular"),
                      ({"fall": 1e-9}, "second_order_falls_at_fixed_state"), ({"second": "-0.0306"}, "second_order_falls_at_fixed_state")):
        store(**bad)
        checks = third.apply_rule(data)[2]["checks"]
        assert not checks[name] and third.valid_value(data) is None and not third.is_project_row(data), name
        assert "NONE" in third.table(data) and f"{name} FAILS" in third.table(data)
    store()
    far = {"rows": rows + [_row(13, 10, "-17.200021", "-0.03051", expectation_part="-17.2")]}     # a step of 1.1e-5 > 1.0e-5
    assert not third.apply_rule(far)[2]["checks"]["row_step_not_larger"] and third.valid_value(far) is None
    worse = {"rows": rows + [dict(new, checks_third=dict(new["checks_third"], psi_g3=1e-5))]}
    assert not third.apply_rule(worse)[2]["checks"]["psi_g3"] and third.valid_value(worse) is None
    # the guard on each rounding term, and the jobs that must exist
    store(draws=(4e-9, -2e-6))
    assert third.apply_rule(data) is None and "NONE" in third.table(data)
    store(draws=(4e-9,))
    assert third.apply_rule(data) is None
    store()
    monkeypatch.setattr(third, "rounding_term", lambda omega: D("2e-6"))
    assert third.apply_rule(data) is None
    monkeypatch.setattr(third, "rounding_term", lambda omega: None)
    assert third.apply_rule(data) is None
    monkeypatch.setattr(third, "rounding_term", lambda omega: D("1e-9"))
    assert third.valid_value(data) is not None
    for path in (exp13, exp12, coef):
        text = path.read_text()
        path.unlink()
        assert third.apply_rule(data) is None
        path.write_text(text)
    fixed.unlink()
    assert third.valid_value(data) is None and not third.apply_rule(data)[2]["checks"]["second_order_falls_at_fixed_state"]


def test_run9_stored_rows_and_what_the_rule_makes_of_them():
    """What NOTES.md section 15 says about the stored rows of run 9 (estimates)."""
    import ea_prime_ee_23S as ee

    full = third.load()
    assert third.table(full) == (W2 / "ea_prime_third_23S.txt").read_text()
    data = {"rows": [r for r in full["rows"] if r["omega"] <= 12]}     # run 9's rows (run 10 added Omega = 14)
    rows = {(r["omega"], r["quadrature_n"]): r for r in data["rows"]}
    # the rows the rule needs, as fixed in advance; the order-8 rows "for the table only" were not run
    assert set(rows) == {(6, 10), (6, 12), (10, 10), (12, 10)}
    assert all(r["third"] is True and r["mu"] == -0.25 and r["arithmetic"] == "longdouble" for r in data["rows"])
    assert rows[(12, 10)]["blocks"] == 2 and all("blocks" not in rows[k] for k in ((6, 10), (6, 12), (10, 10)))
    val = lambda k, key="EA_prime_transformed": D(rows[k][key])
    # the by-product without U3 at Omega = 6, order 10 is run 8's stored two-term row, digit for digit
    two = {(r["omega"], r["quadrature_n"]): r for r in ee.load()["rows"]}
    assert val((6, 10), "EA_prime_two_terms") == D(two[(6, 10)]["EA_prime_transformed"])
    assert abs(val((6, 10), "smooth_second_order_two_terms") - D(two[(6, 10)]["smooth_second_order"])) < D("1e-12")
    # with the third term the second-order part is 0.039 instead of 0.068, and from Omega = 6 to 10 to 12 it
    # moves by -1.2e-5 and then by +3.7e-8; without it, by -4.6e-5 and -6.9e-6 (NOTES.md 15b)
    s3 = [val((o, 10), "smooth_second_order") for o in (6, 10, 12)]
    s2 = [val((o, 10), "smooth_second_order_two_terms") for o in (6, 10, 12)]
    assert D("-1.3e-5") < s3[1] - s3[0] < D("-1.1e-5") and D("3e-8") < s3[2] - s3[1] < D("4.5e-8")
    assert D("-5e-5") < s2[1] - s2[0] < D("-4e-5") and D("-8e-6") < s2[2] - s2[1] < D("-6e-6")
    # the row moves by +8.2e-7 from Omega = 10 to 12 and by -5.3e-7 from order 10 to 12
    assert D("7e-7") < val((12, 10)) - val((10, 10)) < D("9e-7")
    assert D("-6e-7") < val((6, 12)) - val((6, 10)) < D("-5e-7")
    # in every basis the three-term row lies below the two-term row, and the gap closes as the basis grows
    gaps = [val((o, 10)) - val((o, 10), "EA_prime_two_terms") for o in (6, 10, 12)]
    assert gaps[0] < gaps[1] < gaps[2] < D("-2.9e-5")
    # the checks that use no reference value
    for r in data["rows"]:
        c = r["checks_third"]
        assert abs(c["U3_mean_minus_virial"]) < 2e-11 and abs(c["U3_mean_minus_h5"]) < 1e-12
        assert abs(c["Q_f_pointwise_minus_by_parts"]) < 1e-10 and abs(c["psi_g3"]) < 1e-7 and abs(r["psi_g"]) < 1e-9
    top = rows[(12, 10)]["checks_third"]
    assert abs(top["Q_g3"] - top["U3_g"]) < 1e-8
    # the rule: the rounding test passes the guard, and one check that must hold fails (the second-order part
    # rises from Omega = 10 to 12). So no value is stored, and the project's E'_A row stays run 8's
    assert third.rounding_term(12) is not None and third.rounding_term(12) <= third.GUARD
    value, u, parts = third.apply_rule(data)
    assert (parts["omega"], parts["n"], parts["omega_prev"], parts["omega_quadrature"], parts["orders"]) == (12, 10, 10, 6, (10, 12))
    assert parts["checks"] == {"H_A_prime": True, "psi_g": True, "psi_g3": True, "U3_mean": True, "second_order_falls": False}
    assert value == val((12, 10)) and u < D("1e-5")                      # the rule's arithmetic, for information
    # (run 10: this stays so for run 9's rows; the store now also holds a row of Omega = 14, judged by the
    # rule of run 10, see test_run10_stored_row_and_the_rule)
    assert third.valid_value(data) is None and not third.is_project_row(data)


def test_run9_stored_diagnostics():
    """NOTES.md 15b: the noise test on the stored vectors of the Omega = 12 row (ea_prime_third_noise.py), and
    the expectation values alone at Omega = 12, order 12 (ea_prime.py --third --psi-only)."""
    stored = {(r["omega"], r["quadrature_n"]): r for r in third.load()["rows"]}
    noise = json.loads((W2 / "ea_prime_third_noise.json").read_text())["rows"][0]
    assert (noise["omega"], noise["N"], noise["quadrature_n"], noise["blocks"]) == (12, 658, 10, 2)
    assert all((W2 / "ea_prime_third_blocks" / f"o12n10_p{k}.npz").exists() for k in (0, 1))
    # the stored blocks, solved again by the diagnostic script, give the stored row's second-order part
    assert abs(D(noise["second_order"]) - D(stored[(12, 10)]["smooth_second_order"])) < D("1e-13")
    ch = noise["changes"]
    assert sorted(ch) == ["1e-16", "1e-17", "1e-18"] and all(len(v) == 2 for v in ch.values())
    assert all(c < 0 for cs in ch.values() for c in cs)                  # every draw lowers the second-order part
    # roughly quadratic in eps: below 1e-9 at 1e-18, between 1e-8 and 1e-7 at 1e-17, above 1e-7 at 1e-16
    assert max(abs(c) for c in ch["1e-18"]) < 1e-9 < 1e-8 < min(abs(c) for c in ch["1e-17"])
    assert max(abs(c) for c in ch["1e-17"]) < 1e-7 < min(abs(c) for c in ch["1e-16"])
    # so noise at the size of long-double rounding cannot make a rise of 3.7e-8 (the failed check, 15d)
    rise = D(stored[(12, 10)]["smooth_second_order"]) - D(stored[(10, 10)]["smooth_second_order"])
    assert rise > 40 * D(repr(max(abs(c) for c in ch["1e-18"]))) > 0
    psi = json.loads((W2 / "ea_prime_third_expectation_23S.json").read_text())["rows"][0]
    assert psi["psi_only"] is True and (psi["omega"], psi["quadrature_n"], psi["chunk"]) == (12, 12, 3000)
    assert "EA_prime_transformed" not in psi and "blocks" not in psi
    # the quadrature step of the expectation part is the same at Omega = 12 as at Omega = 6, where the rule takes it
    step12 = D(psi["expectation_part"]) - D(stored[(12, 10)]["expectation_part"])
    step6 = D(stored[(6, 12)]["expectation_part"]) - D(stored[(6, 10)]["expectation_part"])
    assert D("-5.4e-7") < step12 < D("-5.3e-7") and abs(step12 - step6) < D("2e-9")


def test_run9_fixed_state_diagnostic():
    """NOTES.md 15g (ea_prime_third_fixed_state.py): for ONE state, that of Omega = 12, the second-order part
    in the Omega = 10 sub-basis and in the full basis, from the stored blocks. Hylleraas' principle holds:
    it falls. The rise between the rows of Omega = 10 and 12 is the change of the state."""
    stored = {(r["omega"], r["quadrature_n"]): r for r in third.load()["rows"]}
    tests = json.loads((W2 / "ea_prime_third_fixed_state.json").read_text())["rows"]
    d = [t for t in tests if t["omega_state"] == 12][0]
    assert (d["omega_state"], d["N"], d["quadrature_n"], d["omega_small"], d["N_small"]) == (12, 658, 10, 10, 411)
    large, small = D(d["second_order_large_basis"]), D(d["second_order_small_basis_same_state"])
    # in the full basis the constrained solve is the row's own solve
    assert abs(large - D(stored[(12, 10)]["smooth_second_order"])) < D("1e-13")
    assert abs(d["check_against_second_order_energy"]) < 1e-18 and abs(d["lambda_large"]) < 1e-18
    assert abs(d["constraint_small"]) < 1e-50 and abs(d["constraint_large"]) < 1e-50
    # at a fixed state the second-order part falls when the basis grows, by 7.0e-8
    assert D("-7.1e-8") < large - small < D("-6.9e-8")
    assert d["large_minus_small"] == pytest.approx(float(large - small), abs=1e-15)
    # the change of the state, at the fixed smaller basis, raises it by 1.07e-7; the two add up to the rows' +3.7e-8
    state_effect = small - D(stored[(10, 10)]["smooth_second_order"])
    rise = D(stored[(12, 10)]["smooth_second_order"]) - D(stored[(10, 10)]["smooth_second_order"])
    assert D("1.0e-7") < state_effect < D("1.1e-7") and abs(rise - (state_effect + (large - small))) < D("1e-13")
    # the rule's outcome is not changed by this diagnostic: its check compares rows, and still fails
    assert third.valid_value({"rows": [r for r in third.load()["rows"] if r["omega"] <= 12]}) is None


def test_run10_stored_row_and_the_rule():
    """What NOTES.md section 16 says about the row of Omega = 14 (run 10) and what the rule of run 10 makes of
    it: NO value, because the rounding test at Omega = 14 is above the guard fixed in advance (estimates)."""
    full = third.load()
    assert third.table(full) == (W2 / "ea_prime_third_23S.txt").read_text()
    data = {"rows": [r for r in full["rows"] if r["omega"] != 13]}       # run 10's rows (run 11 added Omega = 13)
    rows = {(r["omega"], r["quadrature_n"]): r for r in data["rows"]}
    assert set(rows) == {(6, 10), (6, 12), (10, 10), (12, 10), (14, 10)}
    top = rows[(14, 10)]
    assert (top["N"], top["blocks"], top["chunk"], top["arithmetic"], top["third"]) == (988, 8, 250, "longdouble", True)
    assert all((W2 / "ea_prime_third_blocks" / f"o14n10_p{k}.npz").exists() for k in range(8))
    val = lambda k, key="EA_prime_transformed": D(rows[k][key])
    # the row moves by -2.5e-6 from Omega = 12 to 14, three times the step before it (+8.2e-7) and of the other
    # sign: second-order part -4.2e-7 (the step before: +3.7e-8), expectation part -2.0e-6 (before: +7.8e-7)
    assert D("-2.6e-6") < val((14, 10)) - val((12, 10)) < D("-2.4e-6")
    assert D("-4.4e-7") < val((14, 10), "smooth_second_order") - val((12, 10), "smooth_second_order") < D("-4.1e-7")
    assert D("-2.1e-6") < val((14, 10), "expectation_part") - val((12, 10), "expectation_part") < D("-2.0e-6")
    # where the expectation part moves: in the pieces that hold U3 and g3 (formed at the points in double precision):
    # X_f3 by +1.0e-6 (the step before: -3.8e-8). The two pieces of run 5, Q_f and Q_g, move by 1e-8 and 3e-10
    assert D("9.5e-7") < val((14, 10), "X_f3") - val((12, 10), "X_f3") < D("1.05e-6")
    assert abs(val((12, 10), "X_f3") - val((10, 10), "X_f3")) < D("5e-8")
    assert abs(val((14, 10), "Q_f") - val((12, 10), "Q_f")) < D("2e-8") and abs(val((14, 10), "Q_g") - val((12, 10), "Q_g")) < D("1e-9")
    # the checks that are zero for an eigenfunction are 50 to 380 times worse than at Omega = 12
    c14, c12 = top["checks_third"], rows[(12, 10)]["checks_third"]
    assert 100 < abs(c14["psi_g3"] / c12["psi_g3"]) < 200 and abs(c14["psi_g3"]) > 1e-8
    assert 100 < abs((c14["Q_g3"] - c14["U3_g"]) / (c12["Q_g3"] - c12["U3_g"])) < 200
    assert 40 < abs(c14["U3_mean_minus_h5"] / c12["U3_mean_minus_h5"]) < 60
    assert 300 < abs(c14["Q_f_pointwise_minus_by_parts"] / c12["Q_f_pointwise_minus_by_parts"]) < 450
    # the integration by parts that holds for any psi still holds: the quadrature of the point integrals is not the cause
    assert abs(c14["U3_mean_minus_virial"]) < 2e-11
    # the rounding test at Omega = 14: two summation orders differ by 2.4e-6, ABOVE the guard (at Omega = 12: 5.8e-10)
    rounding = third.rounding_term(14)
    assert D("2.3e-6") < rounding < D("2.4e-6") and rounding > third.GUARD and third.rounding_term(12) < D("1e-9")
    # so the rule of run 10 gives no value from these rows, and the project's E'_A row stayed run 8's
    # (run 11: this test first also said that the store holds no value and that e6_total_23S.json names the
    # two-term sum. Run 11 added a row of Omega = 13 and a value by a rule of its own:
    # test_run11_stored_row_and_the_rule)
    assert third.apply_rule(data) is None and third.valid_value(data) is None and not third.is_project_row(data)
    # the fixed-state test of this row against the basis of Omega = 12 (a subset: 658 of 988 functions) holds, as it
    # must; the fall, 3.9e-7, is five times that of the step before (7.0e-8), where it should have been smaller
    tests = json.loads((W2 / "ea_prime_third_fixed_state.json").read_text())["rows"]
    t = [x for x in tests if x["omega_state"] == 14][0]
    assert (t["N"], t["quadrature_n"], t["omega_small"], t["N_small"]) == (988, 10, 12, 658)
    assert abs(D(t["second_order_large_basis"]) - val((14, 10), "smooth_second_order")) < D("1e-13")
    assert -4.0e-7 < t["large_minus_small"] < -3.8e-7 and abs(t["check_against_second_order_energy"]) < 1e-18
    assert third.fixed_state_check(top, 12) == (True, t["large_minus_small"])


def test_run11_stored_row_and_the_rule():
    """What NOTES.md section 17 says about the row of Omega = 13 (run 11) and what the rule of run 11 makes of
    it: a value, E'_A = -17.189815033 with u = 1.36e-6, which by run 9's criterion is the project's E'_A row
    (estimates)."""
    import e6_total_23S as e6

    data = third.load()
    rows = {(r["omega"], r["quadrature_n"]): r for r in data["rows"]}
    assert set(rows) == {(6, 10), (6, 12), (10, 10), (12, 10), (13, 10), (14, 10)}
    top = rows[(13, 10)]
    assert (top["N"], top["blocks"], top["chunk"], top["arithmetic"], top["third"]) == (812, 8, 250, "longdouble", True)
    assert all((W2 / "ea_prime_third_blocks" / f"o13n10_p{k}.npz").exists() for k in range(8))
    val = lambda k, key="EA_prime_transformed": D(rows[k][key])
    # the row moves by -9.7e-8 from Omega = 12 (the step before: +8.2e-7): second-order part -2.7e-8, expectation
    # part -7.0e-8
    step = val((13, 10)) - val((12, 10))
    assert D("-9.8e-8") < step < D("-9.6e-8") and abs(step) < abs(val((12, 10)) - val((10, 10))) / 8
    assert D("-2.7e-8") < val((13, 10), "smooth_second_order") - val((12, 10), "smooth_second_order") < D("-2.6e-8")
    assert D("-7.1e-8") < val((13, 10), "expectation_part") - val((12, 10), "expectation_part") < D("-7.0e-8")
    # X_f3 moves by +5.8e-9 from Omega = 12 to 13: its unexplained step of +1.0e-6 at Omega = 14 (NOTES.md 16d)
    # lies wholly between Omega = 13 and 14
    assert abs(val((13, 10), "X_f3") - val((12, 10), "X_f3")) < D("6e-9")
    assert val((14, 10), "X_f3") - val((13, 10), "X_f3") > D("9.9e-7")
    # the checks that are zero for an eigenfunction lie between those of Omega = 12 and 14
    c, c12, c14 = (rows[(o, 10)]["checks_third"] for o in (13, 12, 14))
    assert abs(c12["psi_g3"]) < abs(c["psi_g3"]) < 1.1e-9 < abs(c14["psi_g3"])
    assert abs(c12["Q_g3"] - c12["U3_g"]) < abs(c["Q_g3"] - c["U3_g"]) < 3.1e-8 < abs(c14["Q_g3"] - c14["U3_g"])
    assert abs(c["U3_mean_minus_virial"]) < 2e-11 and abs(c["Q_f_pointwise_minus_by_parts"]) < 2e-10
    # the jobs fixed in advance are stored
    psi = third.expectation_only(13)
    assert (psi["N"], psi["quadrature_n"], psi["chunk"], psi["psi_only"]) == (812, 12, 3000, True)
    co = json.loads(third.COEFFICIENTS[13].read_text())["rows"]
    assert len(co) == 1 and (co[0]["omega"], co[0]["N"], co[0]["quadrature_n"], co[0]["wrapper_minus_state"]) == (13, 812, 6, 0)
    assert [round(d["expectation_part"] * 1e8, 1) for d in co[0]["draws"]] == [7.9, 2.4]
    # the rule of run 11: every check holds, and the value is the row
    value, u, parts = third.valid_value(data)
    assert parts["run"] == 11 and value == val((13, 10)) and len(parts["checks"]) == 8 and all(parts["checks"].values())
    assert parts["step_basis"] == step and parts["rounding"] == third.rounding_term(13)
    assert D("7.9e-8") < parts["coefficients"] < D("8.0e-8") and parts["coefficients"] == third.coefficient_term(13)
    # the quadrature step at Omega = 13 is -5.42e-7; at Omega = 12 and 6 it is -5.33e-7 and -5.34e-7; the rule takes the largest
    assert D("-5.42e-7") < parts["quadrature_top"] < D("-5.41e-7") and parts["step_quadrature"] == parts["quadrature_top"]
    assert D("8e-9") < abs(parts["quadrature_top"] - parts["quadrature_prev"]) < D("9e-9") < third.STEP_TOLERANCE
    # at the fixed state of Omega = 13 the second-order part falls by 1.7e-8 from the basis of Omega = 12; one
    # basis earlier the fall was 7.0e-8
    assert -1.8e-8 < parts["fixed_state_step"] < -1.7e-8 and -7.1e-8 < parts["fixed_state_step_prev"] < -6.9e-8
    assert third.fixed_state_check(top, 12) == (True, parts["fixed_state_step"])
    assert u == 2 * abs(step) + 2 * abs(parts["quadrature_top"]) + parts["rounding"] + parts["coefficients"]
    assert data["values"]["EA_prime"] == f"{value:.9f}" == "-17.189815033" and data["u"]["EA_prime"] == f"{u:.2e}" == "1.36e-6"
    assert third.table(data) == (W2 / "ea_prime_third_23S.txt").read_text()
    # its u is smaller than that of both older values, so by run 9's criterion it is the project's E'_A row
    others = [D(json.loads((W2 / f).read_text())["u"]["EA_prime"]) for f in third.OTHER_VALUES]
    assert u < min(others) / 40 and third.is_project_row(data) and e6.ea_prime_source() == "ea_prime_third_23S.json"
    assert json.loads((W2 / "e6_total_23S.json").read_text())["EA_prime_source"] == "ea_prime_third_23S.json"
    # the new value lies 4.8e-5 below the two-term value (0.43 of that value's u) and 7.4e-5 below the one-term
    # value (1.35 of its u: that u, twice a basis step, did not cover what the one-term sum still lacked)
    ratios = [abs(value - D(json.loads((W2 / f).read_text())["values"]["EA_prime"])) / D(json.loads((W2 / f).read_text())["u"]["EA_prime"])
              for f in third.OTHER_VALUES]
    assert third.OTHER_VALUES == ("ea_prime_ee_23S.json", "ea_prime_23S.json")
    assert D("0.42") < ratios[0] < D("0.44") and D("1.3") < ratios[1] < D("1.4")
    # the row of Omega = 14, which the rule does not use, fails each of the three new checks, as the rule's text says
    assert abs(val((14, 10)) - val((12, 10))) > abs(val((12, 10)) - val((10, 10)))
    assert abs(third.fixed_state_fall(14, 12, 10)) > abs(parts["fixed_state_step_prev"])
    psi14 = json.loads((W2 / "ea_prime_third_expectation_o14_23S.json").read_text())["rows"][0]
    assert abs(D(psi14["expectation_part"]) - val((14, 10), "expectation_part") - parts["quadrature_prev"]) > third.STEP_TOLERANCE
    assert third.rounding_term(14) > third.GUARD


def test_run11_diagnostics_outside_the_rule():
    """NOTES.md 17e: the row of Omega = 13 at quadrature order 8 (four blocks), and the noise test on the stored
    vectors of the order-10 row (ea_prime_third_noise.py). Both were run after the value was pushed and compared;
    neither enters the rule."""
    stored = {(r["omega"], r["quadrature_n"]): r for r in third.load()["rows"]}
    d = json.loads((W2 / "ea_prime_third_order8_o13_23S.json").read_text())["rows"][0]
    assert (d["omega"], d["N"], d["quadrature_n"], d["blocks"], d["arithmetic"], d["third"]) == (13, 812, 8, 4, "longdouble", True)
    assert all((W2 / "ea_prime_third_blocks" / f"o13n8_p{k}.npz").exists() for k in range(4))
    assert (13, 8) not in stored                                           # it is not a row of the rule's store
    # the second-order part moves by +1.9e-5 from order 6 to 8 and by +2.0e-8 from order 8 to 10: a thousand times
    # less. The rule of run 11 takes its quadrature step from the expectation part alone; this supports that at
    # the value's own Omega (run 10 had shown it at Omega = 12: +1.7e-8)
    step_8_10 = D(stored[(13, 10)]["smooth_second_order"]) - D(d["smooth_second_order"])
    tests = json.loads((W2 / "ea_prime_noise.json").read_text())["summation_order_longdouble_third"]["rows"]
    step_6_8 = D(d["smooth_second_order"]) - D([t for t in tests if t["omega"] == 13][0]["second_order_a"])
    assert D("1.9e-8") < step_8_10 < D("2.0e-8") and D("1.91e-5") < step_6_8 < D("1.92e-5")
    # the expectation part moves by -1.145e-5 from order 8 to 10, as in the smaller bases
    assert D("-1.15e-5") < D(stored[(13, 10)]["expectation_part"]) - D(d["expectation_part"]) < D("-1.14e-5")
    # noise on the stored right-hand side: every draw lowers the second-order part; at eps = 1e-18 by 1.1e-7 and
    # 1.2e-7, between Omega = 12 (below 1e-9) and Omega = 14 (above 4e-7), and above the rule's term A (7.2e-9)
    n13, n12, n14 = (json.loads((W2 / f).read_text())["rows"][0] for f in
                     ("ea_prime_third_noise_o13.json", "ea_prime_third_noise.json", "ea_prime_third_noise_o14.json"))
    assert (n13["omega"], n13["N"], n13["quadrature_n"], n13["blocks"]) == (13, 812, 10, 8)
    assert abs(D(n13["second_order"]) - D(stored[(13, 10)]["smooth_second_order"])) < D("1e-13")
    assert all(c < 0 for cs in n13["changes"].values() for c in cs)
    small = [abs(c) for c in n13["changes"]["1e-18"]]
    assert max(abs(c) for c in n12["changes"]["1e-18"]) < 1e-9 < 1.0e-7 < min(small) < max(small) < 1.3e-7
    assert max(small) < 4e-7 < min(abs(c) for c in n14["changes"]["1e-18"])
    assert max(small) > 10 * float(third.rounding_term(13))
    # even that size, were it the true rounding error, is less than a tenth of the value's u
    assert max(small) < float(third.valid_value(third.load())[1]) / 10


def test_run10_stored_diagnostics_of_the_row_of_omega_14():
    """NOTES.md 16d: why the row of Omega = 14 is not usable. (1) Noise on its stored vectors
    (ea_prime_third_noise.py): ten thousand to a hundred thousand times the effect at Omega = 12. (2) The
    expectation values alone at order 12 (ea_prime.py --third --psi-only): the step from order 10 is not the
    -5.3e-7 of Omega = 6 and 12. (3) Every coefficient of psi moved by one unit in its last place
    (ea_prime_third_coefficients.py)."""
    stored = {(r["omega"], r["quadrature_n"]): r for r in third.load()["rows"]}
    n14 = json.loads((W2 / "ea_prime_third_noise_o14.json").read_text())["rows"][0]
    n12 = json.loads((W2 / "ea_prime_third_noise.json").read_text())["rows"][0]
    assert (n14["omega"], n14["N"], n14["quadrature_n"], n14["blocks"]) == (14, 988, 10, 8)
    assert abs(D(n14["second_order"]) - D(stored[(14, 10)]["smooth_second_order"])) < D("1e-13")
    assert all(c < 0 for cs in n14["changes"].values() for c in cs)
    for eps in ("1e-18", "1e-17", "1e-16"):
        ratio = min(abs(c) for c in n14["changes"][eps]) / max(abs(c) for c in n12["changes"][eps])
        assert ratio > 500                                   # the smallest effect at 14 against the largest at 12
    # noise of ten times long double's rounding already costs 5e-7 to 3e-5 at Omega = 14
    assert 4e-7 < min(abs(c) for c in n14["changes"]["1e-18"]) and max(abs(c) for c in n14["changes"]["1e-18"]) < 3e-5
    psi = json.loads((W2 / "ea_prime_third_expectation_o14_23S.json").read_text())["rows"][0]
    assert psi["psi_only"] is True and (psi["omega"], psi["quadrature_n"], psi["chunk"]) == (14, 12, 3000)
    step14 = D(psi["expectation_part"]) - D(stored[(14, 10)]["expectation_part"])
    step6 = D(stored[(6, 12)]["expectation_part"]) - D(stored[(6, 10)]["expectation_part"])
    assert D("-1.2e-6") < step14 < D("-1.1e-6") and D("-5.4e-7") < step6 < D("-5.3e-7")
    # the piece with g3 differs by 6.6e-7 between the two orders (at Omega = 12: 9e-10); X_f3 is the same at both
    assert D("-7e-7") < D(psi["X_g3"]) - D(stored[(14, 10)]["X_g3"]) < D("-6e-7")
    assert abs(D(psi["X_f3"]) - D(stored[(14, 10)]["X_f3"])) < D("2e-8")
    co = {r["omega"]: r for r in json.loads((W2 / "ea_prime_third_coefficients.json").read_text())["rows"]}
    assert sorted(co) == [12, 14] and all(r["quadrature_n"] == 6 and r["wrapper_minus_state"] == 0 for r in co.values())
    big = lambda o, k: max(abs(d[k]) for d in co[o]["draws"])
    small = lambda o, k: min(abs(d[k]) for d in co[o]["draws"])
    # one unit in the last place of every coefficient: the expectation part moves by -6.5e-7 and -7.4e-7 at
    # Omega = 14, and by at most 1.8e-9 at Omega = 12
    assert 6e-7 < small(14, "expectation_part") and big(14, "expectation_part") < 8e-7 and big(12, "expectation_part") < 2e-9
    # almost all of it in the piece with g3; <psi|g3> moves by 1.0e-8 and 1.3e-8, the size of that check in the row
    assert small(14, "X_g3") > 6e-7 and 9e-9 < small(14, "psi_g3") < big(14, "psi_g3") < 1.5e-8
    assert abs(stored[(14, 10)]["checks_third"]["psi_g3"]) < 1.5e-8
    # X_f3 moves by less than 2e-8: so this does NOT explain its step of +1.0e-6 from Omega = 12 (NOTES.md 16d)
    assert big(14, "X_f3") < 2e-8
    # the probe for the next run (NOTES.md 16f): the rounding test at Omega = 13 is far inside the guard. (Run 11:
    # this test first also said that no row of Omega = 13 exists; run 11 computed one, under a rule pushed before it)
    assert D("7e-9") < third.rounding_term(13) < D("8e-9")


def test_run10_row_of_omega_12_at_order_8():
    """NOTES.md 16g: the row of Omega = 12 at quadrature order 8 (a diagnostic outside every rule; four blocks).
    The second-order part moves by 9.2e-6 from order 6 to 8 and by 1.7e-8 from order 8 to 10, so at order 10 its
    quadrature error is negligible at Omega = 12; the expectation part moves by -1.146e-5 from order 8 to 10, as
    in the smaller bases."""
    stored = {(r["omega"], r["quadrature_n"]): r for r in third.load()["rows"]}
    d = json.loads((W2 / "ea_prime_third_order8_o12_23S.json").read_text())["rows"][0]
    assert (d["omega"], d["N"], d["quadrature_n"], d["blocks"], d["arithmetic"], d["third"]) == (12, 658, 8, 4, "longdouble", True)
    assert all((W2 / "ea_prime_third_blocks" / f"o12n8_p{k}.npz").exists() for k in range(4))
    assert (12, 8) not in stored                                           # it is not a row of the rule's store
    step_8_10 = D(stored[(12, 10)]["smooth_second_order"]) - D(d["smooth_second_order"])
    assert D("1.6e-8") < step_8_10 < D("1.7e-8")
    tests = json.loads((W2 / "ea_prime_noise.json").read_text())["summation_order_longdouble_third"]["rows"]
    order6 = D([t for t in tests if t["omega"] == 12][0]["second_order_a"])
    assert D("9.1e-6") < D(d["smooth_second_order"]) - order6 < D("9.3e-6")
    step_e = D(stored[(12, 10)]["expectation_part"]) - D(d["expectation_part"])
    assert D("-1.15e-5") < step_e < D("-1.14e-5")
    assert abs(d["checks_third"]["psi_g3"]) < 2e-10 and abs(d["checks_third"]["Q_g3"] - d["checks_third"]["U3_g"]) < 3e-9
