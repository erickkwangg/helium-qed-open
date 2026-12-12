"""Tests for helium/approaches/a3_design.py (task A3, the H-B analysis plan).

The key property: the design calculation must not depend on the published all-order
VALUES of YPP22a Tables 1-3 (only on the Z grid and the uncertainties), so that writing
the plan did not look at the analysis. We garble every value and check the output is
unchanged. We also check the fit weights and the committed output.
"""

import contextlib
import csv
import importlib.util
import io
import pathlib
import random
import shutil

import mpmath as mp

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "helium" / "approaches" / "a3_design.py"
OUTPUT = ROOT / "helium" / "approaches" / "a3_design_output.txt"
PLAN = ROOT / "helium" / "approaches" / "A3_hb_analysis_plan.md"
ALLORDER = (
    "YPP22a_table1_screened_self_energy.csv",
    "YPP22a_table2_screened_vacuum_polarization.csv",
    "YPP22a_table3_two_photon_exchange.csv",
)


def load():
    spec = importlib.util.spec_from_file_location("a3_design", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(module):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        module.main()
    return buf.getvalue()


def garble_digits(text, rng):
    return "".join(str(rng.randint(0, 9)) if ch.isdigit() else ch for ch in text)


def test_output_does_not_depend_on_allorder_values(tmp_path):
    module = load()
    reference = run(module)
    rng = random.Random(7)
    data = tmp_path / "data"
    shutil.copytree(module.DATA, data)
    for name in ALLORDER:
        path = data / name
        with open(path, newline="") as fh:
            rows = list(csv.DictReader(fh))
            fields = list(rows[0].keys())
        for row in rows:
            row["value"] = garble_digits(row["value"], rng)
            # Keep the number of printed decimals (Table 2's rounding unit), change every digit.
            row["printed"] = garble_digits(row["printed"], rng)
        with open(path, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    module.DATA = data
    assert run(module) == reference


def test_intercept_weights_reproduce_polynomials():
    module = load()
    pts = module.point_uncertainties("2^3S_1")
    xs = [p[1] for p in pts]
    us = [p[3] for p in pts]
    for degree in (1, 2, 3):
        c = module.parameter_weights(xs, us, module.poly_basis(degree))
        for k in range(degree + 1):
            moment = sum(ci * x**k for ci, x in zip(c, xs))
            assert abs(moment - (1 if k == 0 else 0)) < mp.mpf(10) ** -30


def test_targets_and_gap_values():
    module = load()
    _, two_loop_s, t_s = module.target("2^3S_1")
    _, two_loop_p, t_p0 = module.target("2^3P_0")
    assert abs(two_loop_s - mp.mpf("-21.55447") / mp.pi**2 * mp.mpf(9) / 8) < mp.mpf(10) ** -30
    assert abs(two_loop_p - mp.mpf("-21.55447") / mp.pi**2) < mp.mpf(10) ** -30
    assert abs(t_s - mp.mpf("2.778015")) < mp.mpf("0.000001")
    assert abs(t_p0 - mp.mpf("1.795124")) < mp.mpf("0.000001")
    d_s, _ = module.D_STAR["S"]
    assert abs(d_s + mp.mpf("0.1095")) < mp.mpf("0.0001")


def test_committed_output_is_current():
    assert run(load()) == OUTPUT.read_text()


def test_plan_has_required_sections():
    text = PLAN.read_text()
    for needle in (
        "eq:ma7nlog",
        "Decision rule",
        "Admissible",
        "u_model",
        "Gap-sized",
        "What R2 must not do",
        "Expected precision",
        "Where R2 runs",
        "| X7 |",
        "Review record",
    ):
        assert needle in text, needle


def test_admissible_set_and_joint_design():
    module = load()
    results = {state: module.design(state) for state in module.STATES}
    admissible = [(rng.split(" ")[0], form.split(":")[0]) for rng, form in module.admissible_set(results)]
    assert admissible == [("A", "F1"), ("A", "F2"), ("A", "G2"), ("B", "F1")]
    linear = module.joint_design(results)
    # Plan section 8: under the linear rule a gap-sized deviation cannot reach "disagree",
    # and O5 is impossible even with u_model = 0.
    assert linear["disagree_min"] > abs(linear["d_bar"])
    assert linear["u_bar"] > linear["o5_needs_u_below"]
    assert abs(linear["u_model_room"] - mp.mpf("0.0056")) < mp.mpf("0.0001")
    quadrature = module.joint_design(results, quadrature=True)
    assert quadrature["u_bar"] < quadrature["o5_needs_u_below"]
    # Cold-review point 1: X1 recomputes V with its own (quadrature) U_min.
    admissible_x1 = [(rng.split(" ")[0], form.split(":")[0])
                     for rng, form in module.admissible_set(results, quadrature=True)]
    assert admissible_x1 == [("A", "F1"), ("A", "F2"), ("A", "G2"), ("B", "F1"),
                             ("B", "F2"), ("B", "G2"), ("C", "F1")]
    # Cold-review point 7: the O1 window stays open while the mean u_model is below 0.012.
    assert abs(linear["o1_needs_u_below"] - mp.mpf("0.0596")) < mp.mpf("0.0001")
    assert abs(linear["o1_u_model_room"] - mp.mpf("0.0122")) < mp.mpf("0.0001")
    # Cold-review point 3: with the gap uncertainties added linearly, section 8's conclusions hold.
    lin_gap = module.joint_design(results, d_star_table=module.D_STAR_LINEAR)
    assert lin_gap["disagree_min"] > abs(lin_gap["d_bar"])
    assert lin_gap["u_bar"] > lin_gap["o5_needs_u_below"]
    assert abs(lin_gap["u_model_room"] - mp.mpf("0.0050")) < mp.mpf("0.0001")


def test_wichmann_kroll_bound():
    """Cold-review point 14: YPP22a's bound, 1e-5 in G_vpscr at Z = 40, is 1.17e-4 in G_nlog."""
    module = load()
    assert abs(module.wk_bound_in_g() - mp.mpf("1.17e-4")) < mp.mpf("0.01e-4")


def test_review_record_is_complete():
    text = PLAN.read_text()
    assert "still running" not in text
    assert "will be added here" not in text


PLAN_STATES = {"2³S₁": "2^3S_1", "2³P₀": "2^3P_0", "2³P₂": "2^3P_2"}


def _within_rounding(printed, value):
    """True if the decimal string `printed` is `value` rounded to the digits shown."""
    decimals = len(printed.split(".")[1]) if "." in printed else 0
    return abs(mp.mpf(printed) - value) <= mp.mpf(5) * mp.mpf(10) ** -(decimals + 1) + mp.mpf(10) ** -12


def test_plan_precision_table_matches_design():
    """Every number in the plan's section 8 table is the design output, rounded as printed."""
    module = load()
    section = PLAN.read_text().split("## 8.")[1].split("## 9.")[0]
    rows = {}
    for line in section.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if cells and cells[0] in PLAN_STATES:
            rows[cells[0]] = cells[1:]
    assert set(rows) == set(PLAN_STATES)
    for label, state in PLAN_STATES.items():
        _, results, _, _, _ = module.design(state)
        r = next(r for r in results if (r["range"], r["d"]) == module.PRIMARY)
        # columns: u_data (A-F2), u_coef, u_T, U_min, |D*|/U_min, quadrature u_data (X1)
        expected = [r["u_data"], r["u_coef"], r["u_t"], r["u_min"], r["ratio"], r["sigma"]]
        for printed, value in zip(rows[label], expected):
            assert _within_rounding(printed, value), (label, printed, mp.nstr(value, 6))
