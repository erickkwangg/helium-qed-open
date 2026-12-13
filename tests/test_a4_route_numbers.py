"""Tests for helium/approaches/a4_route_numbers.py and helium/approaches/A4_routes.md (task A4).

As for A3: the design numbers must not depend on the published all-order VALUES of YPP22a
Tables 1-3 (only on the Z grid and the uncertainties). We garble every value and check the
output is unchanged. We also check the committed output, a few hand-checkable numbers, and
the task's "Done when" (every route has its four items; a justified recommendation).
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
SCRIPT = ROOT / "helium" / "approaches" / "a4_route_numbers.py"
OUTPUT = ROOT / "helium" / "approaches" / "a4_route_numbers_output.txt"
DOC = ROOT / "helium" / "approaches" / "A4_routes.md"
ALLORDER = (
    "YPP22a_table1_screened_self_energy.csv",
    "YPP22a_table2_screened_vacuum_polarization.csv",
    "YPP22a_table3_two_photon_exchange.csv",
)


def load():
    spec = importlib.util.spec_from_file_location("a4_route_numbers", SCRIPT)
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


def test_committed_output_is_current():
    assert run(load()) == OUTPUT.read_text()


def test_output_does_not_depend_on_allorder_values(tmp_path):
    module = load()
    reference = run(module)
    rng = random.Random(11)
    data = tmp_path / "data"
    shutil.copytree(module.a3.DATA, data)
    for name in ALLORDER:
        path = data / name
        with open(path, newline="") as fh:
            rows = list(csv.DictReader(fh))
            fields = list(rows[0].keys())
        for row in rows:
            row["value"] = garble_digits(row["value"], rng)
            row["printed"] = garble_digits(row["printed"], rng)  # keeps Table 2's number of decimals
        with open(path, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    module.a3.DATA = data
    assert run(module) == reference


def test_gap_units():
    g = load().gap_units()
    assert abs(g["gap"] - mp.mpf("0.4772")) < mp.mpf("1e-10")
    assert abs(g["gap7"] - mp.mpf("3.505")) < mp.mpf("0.001")
    assert abs(g["gap8"] - 480) < 1
    # 1 hartree = 2 R_inf c; the gap relative to |E_NR(2^3S)| is about 3.3e-11.
    assert abs(g["rel"] - mp.mpf("3.33e-11")) < mp.mpf("0.01e-11")
    assert abs(g["ppb_mhz"] / g["gap"] - 30) < mp.mpf("0.1")


def test_no_new_points_reproduces_a3_primary_data_uncertainty():
    module = load()
    # A3 section 8: u_data of the primary fit A-F2 (linear) is 0.0355, 0.0510, 0.0487.
    for state, expected in (("2^3S_1", "0.0355"), ("2^3P_0", "0.0510"), ("2^3P_2", "0.0487")):
        u_lin, _, _, _, _ = module.fit_uncertainty(state, [], [])
        assert abs(u_lin - mp.mpf(expected)) < mp.mpf("0.00006")


def test_precise_low_z_points_shrink_and_imprecise_ones_do_not_help():
    module = load()
    state = "2^3S_1"
    base = module.u_total(state, [], mp.mpf(1))
    assert module.u_total(state, [2, 3, 4, 5, 6, 7, 8, 9], mp.mpf("0.001")) < base / 5
    # Points as imprecise as the Z = 10 point (in absolute terms) make the linear sum larger.
    pts = module.a3.point_uncertainties(state)
    z10 = [p for p in pts if p[0] == 10][0]
    abs10 = z10[3] * z10[1] ** 2
    new_z = [5, 6, 7, 8, 9]
    u_lin, _, u_log, _, _ = module.fit_uncertainty(state, new_z, [abs10 / (z * module.a3.ALPHA) ** 2 for z in new_z])
    assert u_lin + u_log + module.a3.target_uncertainty(state) > base


def test_document_covers_every_route_and_recommends():
    text = DOC.read_text(encoding="utf-8")
    routes = text.split("## 2. The routes")[1].split("## 3. Comparison")[0]
    for heading in ("### Route (i):", "### Route (ii):", "### Route (iii):", "### Route (iv):", "### Other routes found"):
        assert heading in routes, heading
    for route in ("### Route (i):", "### Route (ii):", "### Route (iii):", "### Route (iv):"):
        part = routes.split(route)[1].split("### ")[0]
        for item in ("establish", "risk", "ompute", "ime to a first result"):
            assert item in part, (route, item)
    assert "## 4. Recommended order of work" in text
    assert "**Why this order and not another.**" in text
    # Every number quoted from the design table must be in the script output.
    out = OUTPUT.read_text()
    for number in ("0.0227", "0.0184", "0.025", "0.0506", "0.295", "0.419", "0.403", "6.67e-12", "14.31",
                   "90.0 times", "1/8.2", "1/36.0", "1/83.0", "| 3 | 0.0273 | 0.0287 |", "| 3.51 | 223.0 |"):
        assert number in out, number


def test_two_photon_alternative_and_slope_sensitivity():
    module = load()
    out = run(module)
    # Dividing the two-photon-exchange part of every point's uncertainty by 3 brings the mean
    # U_min (with the a20-a60 roundings) below goal 1 = |mean D*|/3.
    assert "| 3 | 0.0273 | 0.0287 | 0.0088 |" in out
    # The slope is much more sensitive to an unrepresented x^2 L^2 term than the intercept.
    assert "| 2^3S_1 | x^2 L^2 | -0.093 | 3.51 | 223.0 |" in out

