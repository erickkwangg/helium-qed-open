"""W3 run 4: tests of the logic of rule E2b (helium/w3/el2_rule_b.py) on synthetic rows. The estimator itself is
rule E2a's and is tested in test_w3_el2_pl2.py. No helium value is tested against a published number."""
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))

EST = {"S10_P8": 100.004, "S10_P7": 100.001, "S10_P6": 99.99, "S12_P6": 99.9895, "S8_P6": 100.02,
       "S8_P6_a2": 100.023, "S8_P6_c2": 100.0205, "S8_P6_half": 100.018, "S8_P6_r12": 100.027,
       "S8_P5": 99.9, "S8_P5_n10": 99.90001}
SHAPE = {"S10_P8": (10, 8, 1, 1, 10), "S10_P7": (10, 7, 1, 1, 10), "S10_P6": (10, 6, 1, 1, 10),
         "S12_P6": (12, 6, 1, 1, 10), "S8_P6": (8, 6, 1, 1, 10), "S8_P6_a2": (8, 6, 2, 1, 10),
         "S8_P6_c2": (8, 6, 1, 2, 10), "S8_P6_half": (8, 6, 1, 1, 19), "S8_P6_r12": (8, 6, 1, 1, 12),
         "S8_P5": (8, 5, 1, 1, 10), "S8_P5_n10": (8, 5, 1, 1, 10)}
FORM_SHIFT = {("M", "L"): 0.0, ("M", "Q"): -0.004, ("lo", "L"): 0.002, ("hi", "L"): -0.001}


def rows():
    out = {}
    for name, (os_, op, a, c, rungs) in SHAPE.items():
        out[name] = {"name": name, "omega_s": os_, "omega_p": op, "amax": a, "cmax": c, "ladder": ["k"] * rungs,
                     "order": 10 if name.endswith("n10") else 8,
                     "check1_b_quadrature_error": {"pair": 2e-11},
                     "check2_J_quadrature_b_relative": [1e-11, -3e-10],
                     "check3_J_spectrum_minus_solve_relative": [2e-9]}
    return out


@pytest.fixture
def rule(monkeypatch):
    import el2_rule_b as rb

    def fit(row, c, grid="M", form="L"):
        return EST[row["name"]] + FORM_SHIFT[(grid, form)], [0.0] * 4, [1e-5] * 7

    monkeypatch.setattr(rb.e2a, "fit", fit)
    monkeypatch.setattr(rb.e2a, "est", lambda row, c: fit(row, c)[0] + c.get("shift", 0.0))
    monkeypatch.setattr(rb.e2a, "c5", lambda row, c, drop_last=False, free=(0, 1, 2, 3): {k: 0.0 for k in "ABCD"})
    monkeypatch.setattr(rb.e2a, "e0", lambda row, K, c: 0.0)
    monkeypatch.setattr(rb.e2a, "moved", lambda c, name, du: {**c, "shift": du})
    monkeypatch.setattr(rb.el2_tail, "rho", lambda b2: 1.0)
    return rb


C = {"A2": 1.0, "B2": 1.0, "C2": 1.0, "D2": 1.0}
CU = {"A2": 1e-4, "B2": 0.0, "C2": 0.0, "D2": 2e-4}


def test_value_and_budget(rule):
    out = rule.apply_rule(rows(), C, CU)
    assert out["value"] == EST["S10_P8"] and "why" not in out
    b = out["budget"]
    assert b["(a) Omega_P"] == pytest.approx(2 * 0.003)
    assert b["(b) Omega_S"] == pytest.approx(2 * 0.0005)
    assert b["(c) quadrature order"] == pytest.approx(1e-5)
    assert b["(d) powers a"] == pytest.approx(2 * 0.003)
    assert b["(e) ladder density"] == pytest.approx(2 * 0.002)          # a step down counts like a step up
    assert b["(t) ladder top"] == pytest.approx(2 * 0.007)
    assert b["(r) powers of r12"] == pytest.approx(2 * 0.0005)
    assert b["(f) tail forms and grids"] == pytest.approx(0.006)        # +0.002 against -0.004
    assert b["(g) constants"] == pytest.approx(3e-4)
    assert out["u"] == pytest.approx(sum(b.values())) and len(b) == 10
    assert out["steps_signed"]["half-step ladder at S8/P6"] == pytest.approx(-0.002)
    assert out["second_milestone_u_at_most_0.035"] is False


def test_missing_wrong_and_noisy_rows_give_no_value(rule):
    r = rows()
    del r["S8_P6_half"]
    out = rule.apply_rule(r, C, CU)
    assert out["value"] is None and out["why"]["missing rows"] == ["S8_P6_half"]
    r = rows()
    r["S8_P6_r12"]["ladder"] = ["k"] * 11                               # not the basis the rule names
    out = rule.apply_rule(r, C, CU)
    assert out["value"] is None and out["u"] is None and "S8_P6_r12" in out["why"]["wrong row"][0]
    r = rows()
    r["S12_P6"]["check2_J_quadrature_b_relative"] = [2e-7]              # guard G1, check 2
    out = rule.apply_rule(r, C, CU)
    assert out["value"] is None and "S12_P6" in out["why"]["G1"][0]
    r = rows()
    r["S8_P6_half"]["check2_J_quadrature_b_relative"] = [5e-8]          # allowed by E2b's limit, not by E2a's
    assert rule.apply_rule(r, C, CU)["value"] == EST["S10_P8"]


def test_rule_names_and_limits():
    import el2_rule_b as rb
    assert rb.G1_LIMITS == (1e-9, 1e-7, 1e-7)
    assert {rb.NEED[k] for k in rb.NEW} == {"S10_P8", "S12_P6", "S8_P6_a2", "S8_P6_c2", "S8_P6_half", "S8_P6_r12"}
    assert set(rb.EXPECT) == set(rb.NEW)
    assert rb.e2a.GRIDS["M"] == [200, 300, 500, 700, 1000, 1500, 2000]   # the estimator is rule E2a's


def test_beta_l2_formula_and_one_electron_check():
    """el2_beta: for one electron beta_L2 is the same at Z = 1 and Z = 2 and equals pi E_L2 of hydrogen (run 1's
    numbers); the helium formula is the docstring's; no E2b value means no beta."""
    import json
    import math
    import el2_beta
    chk = el2_beta.one_electron_check()
    e1 = float(json.loads((ROOT / "helium/w3/hydrogen_el_Z1.json").read_text())["parts"]["E_L2"]["value"])
    assert abs(chk[1] - math.pi * e1) < 1e-12 and abs(chk[2] - chk[1]) < 1e-10
    lz = math.log(4.0)
    assert el2_beta.beta_l2(10.0, 3.0, -2.0, 0.5, 2) == pytest.approx(
        (10.0 + 4 / (3 * math.pi) * (1.5 * lz * lz - 2.0 * lz)) / 4.0)
    assert el2_beta.delta_from_b2(-4 * math.sqrt(2) * 4 * math.pi * 0.7, 2) == pytest.approx(0.7)
    d2 = {"B2": {"value": -4 * math.sqrt(2) * 4 * math.pi * 0.5, "u": 0.0}, "C2": {"value": 3.0, "u": 0.0},
          "D2": {"value": -2.0, "u": 0.01}}
    out = el2_beta.apply_rule({"rule": {"value": 10.0, "u": 0.2}}, d2)
    assert out["value"] == pytest.approx(el2_beta.beta_l2(10.0, 3.0, -2.0, 0.5, 2))
    assert out["u"] == pytest.approx((0.2 + 4 / (3 * math.pi) * lz * 0.01) / 4.0)
    assert el2_beta.apply_rule({"rule": {"value": None, "u": None}}, d2)["value"] is None


def test_explore_fit_with_p_held(monkeypatch):
    """el2_explore_run4 (exploratory tables): the three-parameter fit with p held returns the constant of
    synthetic data of form L when p is the true one, and moves by the expected amount when it is not."""
    import math
    import el2_explore_run4 as ex
    truth = {"E": 335.0, "p": 30.0, "q": -7.0, "s": -15.0}

    def fake(row, K, c):
        x = K ** -0.5
        return truth["E"] - truth["p"] * x - x * x * (truth["q"] + truth["s"] * math.log(K))

    monkeypatch.setattr(ex.e2a, "e0", fake)
    E, resid = ex.fit_p_fixed(None, None, truth["p"])
    assert abs(E - truth["E"]) < 1e-9 and resid < 1e-9
    E2, resid2 = ex.fit_p_fixed(None, None, truth["p"] + 1.0)
    assert 0.005 < E2 - truth["E"] < 0.02 and resid2 > 1e-5     # p off by 1 shifts E by about 0.010
    assert set(ex.BASES.values()) <= {"S10_P6", "S10_P7", "S8_P6", "S8_P5", "S8_P6_r12", "S8_P6_low"}


def test_family_options_of_run_4():
    """el2_pl2.family_basis: the defaults are run 3's family; the options add what they say and nothing twice."""
    import el2_pl2
    L = el2_pl2.LADDER
    base = el2_pl2.family_basis(6)
    assert len(base) == 568 and len(el2_pl2.family_basis(4)) == 310
    key = lambda f: (f.a, f.b, f.c, str(f.alpha), str(f.beta))      # noqa: E731
    low = el2_pl2.family_basis(6, ["5"] + L)
    sp4 = el2_pl2.family_basis(6, L, 1, 1, ("4/5", "5/2", "4"))
    x = el2_pl2.family_basis(6, L, 1, 1, ("4/5", "5/2"), True)
    top = el2_pl2.family_basis(6, L + ["10240", "20480"])
    for fs, n in ((low, 608), (sp4, 768), (x, 968), (top, 648)):
        keys = {key(f) for f in fs}
        assert len(fs) == n == len(keys) and {key(f) for f in base} <= keys
    extra = [f for f in x if key(f) not in {key(g) for g in base}]
    assert all(str(f.alpha) in ("4/5", "5/2") and float(f.beta.p) / float(f.beta.q) >= 10 and f.b <= 1 and f.c <= 1
               for f in extra)
