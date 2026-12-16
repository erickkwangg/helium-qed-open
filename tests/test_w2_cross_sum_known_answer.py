"""Task R3 (W2), run 19: the known answer for run 18's cross-sum code
(helium/w2/cross_sum_known_answer.py): <f|G|(H - E)W> = -<f|W> and <(H - E)W|G|f_d> = -<W|f_d>.
The stored tables are read here; one tiny run from start to end is marked slow. No published
number is used. Estimates (double-precision quadrature)."""
import json
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

FORMS = ("left_plain", "left_transformed", "right_plain", "right_transformed")
# relative bounds at Omega_P = 8: {stored file: {form: bound}}; the measured values are in NOTES.md 25b
BOUNDS = {"cross_sum_known_answer.json": {"left_plain": 5e-7, "left_transformed": 2e-7,
                                          "right_plain": 4e-6, "right_transformed": 2e-7},
          "cross_sum_known_answer_order10.json": {"left_plain": 5e-8, "left_transformed": 2e-9,
                                                  "right_plain": 5e-8, "right_transformed": 1e-9}}


def _exact(block, form):
    return float(block["exact_left" if form.startswith("left") else "exact_right"])


@pytest.mark.parametrize("name", sorted(BOUNDS))
def test_stored_identities_close(name):
    data = json.loads((W2 / name).read_text())
    assert data["omega_S"] == 8 and data["omega_P"] == [4, 6, 8]
    assert data["quadrature_n"] == (10 if "order10" in name else 8)
    for op in ("B", "C"):
        block = data["rows"][op]
        for form in FORMS:
            exact = _exact(block, form)
            assert exact < 0
            err = {k: abs(float(row[form + "_error"])) for k, row in block["by_omega_P"].items()}
            assert err["8"] < BOUNDS[name][form] * abs(exact), (op, form, err["8"] / abs(exact))
            assert err["8"] < err["4"] / 10, (op, form, err)                 # the error falls with the basis
            value = float(block["by_omega_P"]["8"][form])
            assert abs(value - exact - float(block["by_omega_P"]["8"][form + "_error"])) < 1e-15


def test_order_10_removes_the_floor_of_order_8():
    """At order 8 the right-hand forms stop near 1e-6 and 1e-7; at order 10 they are fifty times
    smaller or better, so the floor is quadrature and not the cross-sum code."""
    o8 = json.loads((W2 / "cross_sum_known_answer.json").read_text())["rows"]
    o10 = json.loads((W2 / "cross_sum_known_answer_order10.json").read_text())["rows"]
    for op in ("B", "C"):
        for form in ("right_plain", "right_transformed"):
            a = abs(float(o8[op]["by_omega_P"]["8"][form + "_error"]))
            b = abs(float(o10[op]["by_omega_P"]["8"][form + "_error"]))
            assert b < a / 50, (op, form, a, b)
        for key in ("exact_left", "exact_right"):
            assert abs(float(o8[op][key]) - float(o10[op][key])) < 2e-8 * abs(float(o10[op][key]))


@pytest.mark.slow
def test_one_tiny_run_from_start_to_end():
    import cross_sum_known_answer as cka

    out = cka.known_answer(4, (2, 4), n=6, log=lambda text: None)
    for op in ("B", "C"):
        block = out["rows"][op]
        for form in FORMS:
            exact = _exact(block, form)
            e2 = abs(float(block["by_omega_P"]["2"][form + "_error"]))
            e4 = abs(float(block["by_omega_P"]["4"][form + "_error"]))
            assert e4 < 1e-3 * abs(exact), (op, form, e4 / abs(exact))
            assert e4 < e2, (op, form, e2, e4)
