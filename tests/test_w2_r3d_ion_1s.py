"""Task R3d (W2), item 2: E_v + E_vi of a hydrogen-like 1s ion (helium/w2/recoil_e6_ion_1s.py).
Exact SymPy; no published number enters these tests."""

import json
import pathlib
import sys

import pytest
import sympy as sp

W2 = pathlib.Path(__file__).resolve().parents[1] / "helium" / "w2"
sys.path.insert(0, str(W2))
import recoil_e6_ion_1s as ion  # noqa: E402
import w2_formulas as fm  # noqa: E402

Z = ion.Z


@pytest.fixture(scope="module")
def result():
    return ion.compute()


def test_the_two_parts_cancel_exactly_for_every_charge(result):
    assert sp.simplify(result["E_v"] + sp.Rational(7, 8) * Z**6) == 0
    assert sp.simplify(result["E_vi"] - sp.Rational(7, 8) * Z**6) == 0
    assert result["sum"] == 0


def test_the_stored_files_are_what_the_script_computes(result):
    stored = json.loads((W2 / "recoil_e6_ion_1s.json").read_text())
    assert stored["exact"] is True
    assert sp.simplify(sp.sympify(stored["E_v"], locals={"Z": Z}) - result["E_v"]) == 0
    assert sp.simplify(sp.sympify(stored["E_vi"], locals={"Z": Z}) - result["E_vi"]) == 0
    assert stored["E_v_plus_E_vi"] == "0"
    assert (stored["E_v_Z2"], stored["E_vi_Z2"]) == ("-56", "56")
    text = (W2 / "recoil_e6_ion_1s.txt").read_text()
    assert "E_v + E_vi (1s ion) = 0" in text


def test_six_operators_survive_and_only_with_electron_2_removed():
    assert ion.check_forms() == [1, 11, 22, 34, 36, 42]
    assert all(gone == 2 for _, gone in ion.survivors())
    # every operator the two formulas use is in the transcription
    used = set(fm.e6_recoil_ev_coefficients(sp.Symbol("E"), sp.Symbol("E4"))) | set(fm.EVI_OPERATORS)
    assert used <= set(ion.OPERATORS)
    assert sorted(ion.OPERATORS) == list(range(1, 51))


def test_every_other_operator_vanishes_for_a_stated_reason():
    reasons = set()
    for index, op in ion.OPERATORS.items():
        for gone in (1, 2):
            form, why = ion.remove_electron(op, gone)
            if form is None:
                reasons.add(why.split(" R^")[0])
            else:
                assert (index, gone) in {(i, 2) for i in ion.ONE_ELECTRON}
    assert reasons == {"a delta function where the removed electron has no density",
                       "a momentum of the removed electron", "the kernel falls as"}


def test_the_rule_refuses_what_it_does_not_cover():
    with pytest.raises(ValueError):          # direction-dependent, does not fall off
        ion.remove_electron(ion._op(r1=-2, r2=0), 2)
    with pytest.raises(ValueError):          # grows with the distance
        ion.remove_electron(ion._op(r1=-3, r2=1), 2)
    with pytest.raises(ValueError):          # a relative momentum without the delta function
        ion.remove_electron(ion._op(mom=("p", "p"), r1=-1), 2)


def test_a_wrong_written_form_is_caught(monkeypatch):
    monkeypatch.setitem(ion.ONE_ELECTRON, 42, ("bilinear", sp.eye(3) / ion.r**3))
    with pytest.raises(AssertionError):
        ion.check_forms()
    monkeypatch.setitem(ion.ONE_ELECTRON, 42, ("scalar", 1 / ion.r**2))
    with pytest.raises(AssertionError):
        ion.check_forms()


def test_the_stretched_state_solves_the_perturbed_ion_and_the_inputs_are_the_known_ones():
    assert sp.simplify(ion.stretch_check() + Z**2 / (2 * (1 + ion.t))) == 0
    inputs = ion.ion_inputs()
    assert inputs["E"] == -Z**2 / 2
    assert sp.simplify(inputs["E4"] - fm.dirac_1s_coefficient(4)) == 0       # the Dirac term of 1s
    assert inputs["dE"] == Z**2 / 2
    assert (inputs["S4"], inputs["X4"], inputs["dE4"]) == (Z**4, -Z**4, 0)   # run 16's exact check, again


def test_the_recoil_change_of_each_survivor_is_its_count_of_inverse_lengths(result):
    """A second route to delta_M <Q>: an operator with k inverse lengths changes by -k times its
    value when the ion is stretched. k from the transcription: momenta + 3 for a delta - degree."""
    found = ion.survivors()
    for index, (value, slope) in result["one_electron"].items():
        form = found[(index, 2)]
        k = form["momenta"] + (3 if form["delta"] else 0) - form["degree"]
        assert sp.simplify(slope + k * value) == 0, index


def test_known_one_electron_values():
    zeta = ion.zeta
    assert sp.simplify(ion.NORM - sp.pi / zeta**3) == 0
    assert sp.simplify(ion.one_electron_value(1) - 4 * zeta**3) == 0          # 4 pi |phi(0)|^2
    assert sp.simplify(ion.one_electron_value(11) - 2 * zeta**2) == 0         # <1/r^2>
    assert sp.simplify(ion.laplacian(ion.PHI).subs(ion.SPHERICAL) / ion.PHI - (zeta**2 - 2 * zeta / ion.r)) == 0


def test_the_cancellation_is_not_automatic(result):
    assert sp.simplify(ion.compute(weight=sp.Integer(1))["sum"] - Z**6 / 4) == 0
    # one coefficient of E_vi changed by hand: the sum no longer vanishes
    q = dict(result["Q"])
    q[42] = 0
    inp = result["inputs"]
    changed = fm.e6_recoil_evi(q, inp["E"], inp["E4"], inp["dE"], inp["dE4"], charge=Z)
    assert sp.simplify(result["E_v"] + changed) != 0
