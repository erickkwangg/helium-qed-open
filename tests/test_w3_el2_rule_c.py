"""W3 run 5: tests of the logic of rule E2c (helium/w3/el2_rule_c.py) on synthetic rows. The estimator itself is
rule E2a's and is tested in test_w3_el2_pl2.py. No helium value is tested against a published number."""
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))

EST = {"S10_P7_low_r12": 100.001, "S10_P6_low_r12": 100.0, "S12_P6_low_r12": 100.0004,
       "S10_P6_low_r12_a2": 100.002, "S10_P6_low_r12_c2": 100.003, "S10_P6_low_r12_half": 99.9985,
       "S10_P6_low3_r12": 100.0015, "S10_P6_low_r12_x": 100.005, "S10_P6_low_r12_sp4": 100.0005,
       "S10_P6_low": 99.999, "S8_P5": 99.9, "S8_P5_n10": 99.90001}
FORM_SHIFT = {("M", "L"): 0.0, ("M", "Q"): -0.004, ("lo", "L"): 0.002, ("hi", "L"): -0.001}


def rows():
    import el2_rule_c as rc
    out = {}
    for key, name in rc.NEED.items():
        shape = dict(rc.EXPECT[key]) if key in rc.EXPECT else {"omega_s": 8, "omega_p": 5, "amax": 1, "cmax": 1,
                                                                "ladder": list(rc.DENSE),
                                                                "order": 10 if name.endswith("n10") else 8}
        out[name] = {"name": name, **shape,
                     "check1_b_quadrature_error": {"pair": 2e-11},
                     "check2_J_quadrature_b_relative": [1e-11, -3e-10],
                     "check3_J_spectrum_minus_solve_relative": [2e-9]}
    return out


@pytest.fixture
def rule(monkeypatch):
    import el2_rule_c as rc

    def fit(row, c, grid="M", form="L"):
        return EST[row["name"]] + FORM_SHIFT[(grid, form)], [0.0] * 4, [1e-5] * 7

    monkeypatch.setattr(rc.e2a, "fit", fit)
    monkeypatch.setattr(rc.e2a, "est", lambda row, c: fit(row, c)[0] + c.get("shift", 0.0))
    monkeypatch.setattr(rc.e2a, "c5", lambda row, c, drop_last=False, free=(0, 1, 2, 3): {k: 0.0 for k in "ABCD"})
    monkeypatch.setattr(rc.e2a, "e0", lambda row, K, c: 0.0)
    monkeypatch.setattr(rc.e2a, "moved", lambda c, name, du: {**c, "shift": du})
    monkeypatch.setattr(rc.el2_tail, "rho", lambda b2: 1.0)
    return rc


C = {"A2": 1.0, "B2": 1.0, "C2": 1.0, "D2": 1.0}
CU = {"A2": 1e-4, "B2": 0.0, "C2": 0.0, "D2": 2e-4}


def test_value_and_budget(rule):
    out = rule.apply_rule(rows(), C, CU)
    assert out["value"] == EST["S10_P7_low_r12"] and "why" not in out       # the value is row V, not shifted
    b = out["budget"]
    assert b["(a) Omega_P"] == pytest.approx(2 * 0.001)
    assert b["(b) Omega_S"] == pytest.approx(2 * 0.0004)
    assert b["(c) quadrature order"] == pytest.approx(1e-5)
    assert b["(d) powers a"] == pytest.approx(2 * 0.002)
    assert b["(e) ladder density"] == pytest.approx(2 * 0.0015)             # a step down counts like a step up
    assert b["(l) low end"] == pytest.approx(2 * 0.0015)
    assert b["(t) ladder top"] == pytest.approx(2 * 0.001)
    assert b["(r) powers of r12"] == pytest.approx(2 * 0.003)
    assert b["(x) 'x' channel"] == pytest.approx(2 * 0.005)
    assert b["(s) spectator"] == pytest.approx(2 * 0.0005)
    assert b["(f) tail forms and grids"] == pytest.approx(0.006)            # +0.002 against -0.004
    assert b["(g) constants"] == pytest.approx(3e-4)
    assert out["u"] == pytest.approx(sum(b.values())) and len(b) == 13
    assert out["steps_signed"]["half-step ladder at W"] == pytest.approx(-0.0015)
    assert out["steps_signed"]["ladder top (W - notop)"] == pytest.approx(0.001)
    assert out["second_milestone_u_at_most_0.035"] is False
    small = dict(EST)

    def fit(row, c, grid="M", form="L"):                                    # every step and spread ten times smaller
        return 100 + (small[row["name"]] - 100) / 10 + FORM_SHIFT[(grid, form)] / 10, [0.0] * 4, [1e-5] * 7

    rule.e2a.fit = fit
    rule.e2a.est = lambda row, c: fit(row, c)[0] + c.get("shift", 0.0)
    assert rule.apply_rule(rows(), C, CU)["second_milestone_u_at_most_0.035"] is True


def test_missing_wrong_and_noisy_rows_give_no_value(rule):
    r = rows()
    del r["S10_P6_low_r12_x"]
    out = rule.apply_rule(r, C, CU)
    assert out["value"] is None and out["why"]["missing rows"] == ["S10_P6_low_r12_x"]
    for name, key, bad in (("S10_P6_low_r12", "ladder", rule.R[:-1]), ("S10_P6_low_r12_x", "xchannel", False),
                           ("S10_P6_low_r12_sp4", "spectators", ["4/5", "5/2"]), ("S10_P6_low_r12_a2", "amax", 1),
                           ("S12_P6_low_r12", "omega_s", 10), ("S10_P7_low_r12", "order", 10)):
        r = rows()
        r[name][key] = bad                                                  # guard G4: not the basis the rule names
        out = rule.apply_rule(r, C, CU)
        assert out["value"] is None and out["u"] is None and name in out["why"]["wrong row"][0]
    r = rows()
    r["S10_P6_low_r12_half"]["check3_J_spectrum_minus_solve_relative"] = [2e-7]     # guard G1, check 3
    out = rule.apply_rule(r, C, CU)
    assert out["value"] is None and "S10_P6_low_r12_half" in out["why"]["G1"][0]
    r = rows()
    r["S10_P6_low_r12_half"]["check2_J_quadrature_b_relative"] = [5e-8]             # inside rule E2b's limit
    assert rule.apply_rule(r, C, CU)["value"] == EST["S10_P7_low_r12"]


def test_rule_names_limits_and_ladders():
    import el2_pl2
    import el2_rule_c as rc
    assert rc.G1_LIMITS == (1e-9, 1e-7, 1e-7)                               # rule E2b's
    assert set(rc.EXPECT) == set(rc.NEW) and len(rc.NEW) == 10
    assert rc.e2a.GRIDS["M"] == [200, 300, 500, 700, 1000, 1500, 2000]      # the estimator is rule E2a's
    assert rc.DENSE == el2_pl2.LADDER and rc.HALF == ["5"] + el2_pl2.LADDER_HALF + rc.TOP
    sizes = {"V": 864, "W": 688, "S12": 688, "a2": 870, "c2": 870, "half": 1048, "low3": 768, "x": 1208,
             "sp4": 948, "notop": 608}                                      # the sizes the rule's docstring states
    for k, want in rc.EXPECT.items():
        fs = el2_pl2.family_basis(want["omega_p"], want["ladder"], want["amax"], want["cmax"],
                                  tuple(want["spectators"]), want["xchannel"])
        assert len(fs) == sizes[k]
        assert [float(eval(x)) for x in want["ladder"]] == sorted(float(eval(x)) for x in want["ladder"])
