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
