"""Checks for task A1's arithmetic on published numbers (helium/approaches/a1_gap_arithmetic.py).

These test the arithmetic only. The inputs are published values (claims T-001, T-003 and the
quoted values listed in helium/approaches/A1_anatomy.md section 8); no QED is computed.
"""

from fractions import Fraction
import importlib.util
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "helium" / "approaches" / "a1_gap_arithmetic.py"
OUTPUT = ROOT / "helium" / "approaches" / "a1_gap_arithmetic_output.txt"


def load():
    spec = importlib.util.spec_from_file_location("a1_gap_arithmetic", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_gap_is_exact_difference_of_published_values():
    _, numbers = load().report()
    assert numbers["gap"] == Fraction("1152842742.7082") - Fraction("1152842742.231")


def test_unit_matches_table_ratio():
    module = load()
    _, numbers = module.report()
    d = module.gather()
    ratio = d["E7_MHz_S"] / d["t5"][("E7 total", "2^3S")]
    # 2 R_inf c alpha^5 against the rounded table ratio: agree to the table's 6 digits.
    assert abs(float(numbers["unit"] / ratio) - 1) < 5e-6


def test_gap_in_alpha7_units():
    _, numbers = load().report()
    assert abs(float(numbers["gap7"]) - 3.505) < 0.0005


def test_table5_terms_add_up_to_total():
    t5 = load().gather()["t5"]
    for state in ("2^3S", "2^3P", "He+(1S)"):
        parts = sum(t5[(label, state)] for label in ("E_L", "E_SE", "E_VP", "E_rad2", "E_rad3", "E_exch"))
        assert abs(parts - t5[("E7 total", state)]) <= Fraction("0.002")


def test_committed_output_is_current():
    text, _ = load().report()
    assert OUTPUT.read_text(encoding="utf-8") == text + "\n"
