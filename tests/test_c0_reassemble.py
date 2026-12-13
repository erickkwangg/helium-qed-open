"""Tests for check C0 (helium/checks/c0/): PYP21 Table 5 re-assembled from the printed formulas.

They check that the committed output is what the script prints, the classification of every
Table 5 entry, the traced causes (beta sign, the 1/pi of PYP21r line 2215, the spin rows counted
twice, last-digit cases), that the check is sensitive (a perturbed input or coefficient is
caught), the consistency of the inputs taken from outside PYP21, and the mechanical second
reading of the formulas (rerun only if the LaTeX sources are on disk).
"""

from decimal import Decimal
import importlib.util
import pathlib
import sys

import pytest
import sympy as sp
from flint import arb

ROOT = pathlib.Path(__file__).resolve().parents[1]
C0 = ROOT / "helium" / "checks" / "c0"


def load(name):
    sys.path.insert(0, str(C0))
    spec = importlib.util.spec_from_file_location(name, C0 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


c0 = load("c0_reassemble")
fm = load("formulas")
TEXT, ROWS = c0.run()


def status(rows):
    return {(r[0], r[1]): (r[5], r[6], r[7]) for r in rows}


def test_committed_output_matches_script():
    assert (C0 / "c0_reassemble_output.txt").read_text(encoding="utf-8") == TEXT


def test_every_table5_entry_is_covered():
    for rows in ROWS.values():
        assert len(rows) == 26  # 9 rows x 3 columns, minus He - He+ for He+
        assert len({(r[0], r[1]) for r in rows}) == 26


def test_pass1_as_printed_mismatches():
    bad = {k for k, v in status(ROWS["as_printed"]).items() if not v[0]}
    assert bad == {
        ("E_L", "He+(1S)"), ("E_SE", "2^3S"), ("E_SE", "2^3P"), ("E_VP", "2^3S"), ("E_VP", "He+(1S)"),
        ("E_rad2", "2^3S"), ("E_rad2", "He+(1S)"), ("E_exch", "2^3P"), ("E7", "2^3S"), ("E7", "2^3P"),
        ("E7", "He+(1S)"), ("E7_MHz", "2^3P"), ("E7_MHz", "He+(1S)"), ("He-He+_MHz", "2^3S"),
        ("He-He+_MHz", "2^3P"),
    }


def test_pass3_accounts_for_every_entry():
    st = status(ROWS["spin2"])
    assert all(rep or trn for rep, rnd, trn in st.values())
    last_digit = {k for k, (rep, rnd, trn) in st.items() if not rep}
    assert last_digit == {("E_VP", "2^3S"), ("E_rad2", "2^3S"), ("E_rad2", "He+(1S)"),
                          ("E_exch", "2^3P"), ("E7", "He+(1S)")}
    for row in ROWS["spin2"]:
        if (row[0], row[1]) in last_digit:  # within one unit of the last printed digit
            assert abs(row[2].mid() - arb(row[4])) < arb("0.001")


def test_spin_rows_explain_E_SE_exactly():
    """The E_SE mismatch of pass 2 equals the sum of the spin rows of Tables 2-3, within rounding."""
    inp, t5, _ = c0.load_inputs(c0.load_records())
    for st in c0.STATES:
        ours = c0.evaluate_state(inp, st, False)["E_SE"]
        printed = arb(t5[(c0.T5_ROWS["E_SE"], st)]["value"])
        spin = sum((arb(v) for v in inp[st]["spin_rows"]), arb(0))
        residual = (printed - ours) - spin
        assert abs(residual.mid()) < arb("0.0008")
        assert abs(spin.mid()) > arb("0.005")  # and the effect is not a rounding artefact


def test_beta_sign_and_vp_pi():
    printed = c0.evaluate_heplus(False, corrected=False)
    fixed = c0.evaluate_heplus(False, corrected=True)
    assert abs(printed["E_L"].mid() - arb("-785.107")) > 1000
    assert abs(fixed["E_L"].mid() - arb("-785.107")) < arb("0.0005")
    assert abs(printed["E_VP"].mid() - arb("-34.716")) > 50
    assert abs(fixed["E_VP"].mid() - arb("-34.716")) < arb("0.0005")


def test_exch_row_includes_its_prefactor():
    inp, t5, _ = c0.load_inputs(c0.load_records())
    a = c0.evaluate_state(inp, "2^3S", False)["E_exch"]
    b = c0.evaluate_state(inp, "2^3S", False, variant="exch_reading_B")["E_exch"]
    assert abs(a.mid() - arb("-10.639")) < arb("0.0005")
    assert abs(b.mid() - arb("-10.639")) > arb("0.05")


@pytest.mark.parametrize("q,delta", [("Q52", "0.005"), ("Q3", "0.001"), ("Q10", "0.005")])  # shifts E_exch by about 0.003
def test_a_perturbed_input_is_caught(q, delta):
    inp, t5, _ = c0.load_inputs(c0.load_records())
    inp["2^3S"][q] = str(Decimal(inp["2^3S"][q]) + Decimal(delta))
    e = c0.evaluate_state(inp, "2^3S", True)["E_exch"]
    rep, _, trn = c0.compare(e, c0.evaluate_state(inp, "2^3S", False)["E_exch"], "-10.639")
    assert not (rep or trn)


def test_a_wrong_coefficient_is_caught():
    inp, t5, _ = c0.load_inputs(c0.load_records())
    original = fm.EXCH_FIRST
    try:
        c0.fm.EXCH_FIRST = original.subs(sp.Rational(44, 45), sp.Rational(43, 45))
        e = c0.evaluate_state(inp, "2^3S", True)["E_exch"]
        rep, _, trn = c0.compare(e, e, "-10.639")
        assert not (rep or trn)
    finally:
        c0.fm.EXCH_FIRST = original


def test_external_inputs_agree_with_pyp21():
    inp, _, t6 = c0.load_inputs(c0.load_records())
    c = c0.constants(False)
    unit_a4 = 2 * arb("3.2898419602508") * arb(10)**9 * c["alpha"]**2
    for st in c0.STATES:
        env = c0.state_env(inp, st, False)
        assert abs((env["E0"] - (-2 * env["Q53"] + env["Q7"] / 2)).mid()) < arb("1.25e-6")
        e4 = arb(-2) + arb(t6[st]) / unit_a4
        assert abs((env["E4"] - e4).mid()) < arb("5e-9")


def test_hydrogenic_constants():
    c = c0.constants(False)
    assert abs((c["a4"] - arb("0.517479061")).mid()) < arb("1e-9")
    bracket = c0.to_arb(fm.RAD3_BRACKET, c)
    assert abs(bracket.mid() - arb("0.4175037696")) < arb("1e-9")
    hp = c0.evaluate_heplus(False, corrected=True)
    a60 = (hp["E_L"] + hp["E_SE"]) / (arb(64) / arb.pi()) + (2 * c["lnZa"])**2 - (arb(28) / 3 * arb.const_log2() - arb(21) / 20) * (-2 * c["lnZa"])
    assert abs(a60.mid() - arb("-30.92414946")) < arb("1e-7")


def test_formula_transcription_second_reading():
    out = (C0 / "check_formula_transcription_output.txt").read_text(encoding="utf-8")
    assert "12 of 12 formulas agree exactly." in out
    assert out.count("matches the recorded SHA-256") == 2
    tex = pathlib.Path("/tmp/c0src/pyp21/hea7lamb_v2.tex")
    texr = pathlib.Path("/tmp/c0src/pyp21r/hela7rad_corrected2.tex")
    if not (tex.exists() and texr.exists()):
        pytest.skip("arXiv LaTeX sources not on disk; see check_formula_transcription.py")
    chk = load("check_formula_transcription")
    assert chk.main(str(tex), str(texr)) == out


def test_doubling_only_the_QD_rows_does_not_fit():
    """Q'_D = 2 Q_D makes the D rows look ambiguous; doubling only them does not give Table 5."""
    inp, t5, _ = c0.load_inputs(c0.load_records())
    assert len(inp["2^3S"]["spin_rows_D"]) == 1 and len(inp["2^3P"]["spin_rows_D"]) == 3
    for st in c0.STATES:
        e = c0.evaluate_state(inp, st, True, "D_rows_twice")["E_SE"]
        m = c0.evaluate_state(inp, st, False, "D_rows_twice")["E_SE"]
        rep, _, trn = c0.compare(e, m, t5[(c0.T5_ROWS["E_SE"], st)]["value"])
        assert not (rep or trn)
