"""Tests for task R3 (W2), run 1: the published formulas as code (helium/w2/w2_formulas.py), the
pseudostate Bethe logarithm (bethe_log.py, hydrogen_bethe.py, run_bethe_log.py), the first-order
pieces (first_order.py) and the comparison rule (compare_w2.py). All physics numbers are estimates.
"""
import json
import pathlib
import sys
from decimal import Decimal
from fractions import Fraction

import mpmath
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

import bethe_log as bl  # noqa: E402
import compare_w2 as cw  # noqa: E402
import first_order as fo  # noqa: E402
import w2_formulas as fm  # noqa: E402
import hydrogen_bethe as hb  # noqa: E402
import run_bethe_log as rb  # noqa: E402

# (8 b_1s + b_2s)/9 + ln 4 with the hydrogen values of Drake and Swainson (1990), see hydrogen_bethe.py
TEST_CASE_EXPECTED = (8 * mpmath.mpf(hb.REFERENCE["1s"]) + mpmath.mpf(hb.REFERENCE["2s"])) / 9 + mpmath.log(4)


def test_gradient_kernel_is_the_expected_laurent_polynomial():
    """The SymPy-derived kernel equals z1 (grad1 + grad2)_z phi / phi averaged over rotations:
    (a/r1 - al) r1/3 + (b/r2 - be) (r1^2 + r2^2 - r12^2)/(6 r2); the r12 derivative has cancelled."""
    r1, r2, r12 = sp.symbols("r1 r2 r12", positive=True)
    _, _, _, _, _, ap, bp, cp, alp, bep = bl._SYM
    kernel = sum(c * r1**p * r2**q * r12**s for c, p, q, s in bl.gradient_terms())
    expected = (ap / r1 - alp) * r1 / 3 + (bp / r2 - bep) * (r1**2 + r2**2 - r12**2) / (6 * r2)
    assert sp.simplify(kernel - expected) == 0
    assert not kernel.has(cp)


def test_formulas():
    assert fm.dirac_1s_coefficient(6) == -fm.Z**6 / 16
    assert fm.dirac_1s_coefficient(4) == -fm.Z**4 / 8
    # E5 is linear in ln k0 with slope -(4 Z / 3) D
    assert sp.simplify(sp.diff(fm.e5_triplet(), fm.lnk0) + sp.Rational(4, 3) * fm.Z * fm.D) == 0
    # conversion factors: 2 R_inf c alpha^(n-2), R_inf c and 1/alpha of PYP21's Table 6 caption
    mpmath.mp.dps = 30
    two_ry = 2 * mpmath.mpf("3.2898419602508e15") / 10**6
    a = 1 / mpmath.mpf("137.035999206")
    for n in (4, 5, 6):
        assert abs(mpmath.mpf(sp.N(fm.mhz_per_unit(n), 25)) / (two_ry * a ** (n - 2)) - 1) < mpmath.mpf(10) ** -20
    # the radiative constants, evaluated independently in mpmath
    D = mpmath.mpf("0.3")
    er1 = 4 * (mpmath.mpf(427) / 96 - 2 * mpmath.log(2)) * mpmath.pi * D
    er2 = 2 * (-9 * mpmath.zeta(3) / (4 * mpmath.pi**2) - mpmath.mpf(2179) / 648 / mpmath.pi**2
               + 3 * mpmath.log(2) / 2 - mpmath.mpf(10) / 27) * mpmath.pi * D
    assert abs(mpmath.mpf(sp.N(fm.er1_triplet().subs({fm.Z: 2, fm.D: sp.Rational(3, 10)}), 25)) - er1) < 1e-20
    assert abs(mpmath.mpf(sp.N(fm.er2_triplet().subs({fm.Z: 2, fm.D: sp.Rational(3, 10)}), 25)) - er2) < 1e-20


def test_hydrogen_ladder_reproduces_the_known_bethe_logarithm():
    r = hb.hydrogen_bethe("1s", 1, (1, 2), (2, 1), 20, 4, prec=256)
    assert abs(float(r["lnk0"]) - float(hb.REFERENCE["1s"])) < 1e-4
    assert abs(1 - float(r["D"] / r["D_exact"])) < 1e-5          # sum rule D = 2 Z^4
    assert abs(r["checks"]["closure_rel"]) < 1e-15 and abs(r["checks"]["first_moment_rel"]) < 1e-15
    # the Z scaling: ln k0 in units of Z^2 Ry does not depend on Z
    r2 = hb.hydrogen_bethe("1s", 2, (1, 1), (2, 1), 20, 4, prec=256)
    assert abs(float(r2["lnk0"]) - float(r["lnk0"])) < 1e-12


def test_lanczos_solver_agrees_with_the_eigen_decomposition():
    """The tridiagonal route (lanczos.py: Lanczos recurrence, then the integral over k of a continued
    fraction) gives the same sums as the eigen-decomposition: hydrogen 1s, and the smallest committed
    helium row (convergence data, not a result)."""
    qr = hb.hydrogen_bethe("1s", 1, (1, 2), (2, 1), 20, 5, prec=256)
    lz = hb.hydrogen_bethe("1s", 1, (1, 2), (2, 1), 20, 5, prec=256, solver="lanczos")
    assert abs(float(lz["lnk0"] - qr["lnk0"])) < 1e-18      # the eigen-decomposition is good to about 1e-23 here
    assert abs(float((lz["D"] - qr["D"]) / qr["D"])) < 1e-18
    assert abs(float((lz["P2"] - qr["P2"]) / qr["P2"])) < 1e-18
    assert abs(lz["checks"]["trace_rel"]) < 1e-40 and abs(lz["checks"]["trace2_rel"]) < 1e-40
    assert abs(lz["checks"]["trapezoid_rel"]) < 1e-20
    with pytest.raises(ValueError):
        hb.hydrogen_bethe("2s", 1, (1, 4), (2, 1), 6, 3, prec=128, solver="lanczos")
    # the committed comparison on longer ladders (lanczos_check.py; 40 s, so not rerun here)
    out = (W2 / "lanczos_check_output.txt").read_text().splitlines()
    diffs = [float(line.split("difference = ")[1].split(",")[0]) for line in out if line.startswith("  difference")]
    assert len(diffs) == 3 and max(abs(x) for x in diffs) < 1e-20 and abs(diffs[2]) < 1e-60
    row = next(r for r in json.loads((W2 / "bethe_helium_runs.json").read_text())["runs"] if r["n_p"] == 118)
    p_basis = rb.helium_basis(row["steps"], row["ratio"], row["omega_sec"], row["omega_bulk"])
    res = rb.bethe_logarithm([(Fraction(5, 2), Fraction(4, 5)), (4, 4)], row["omega_s"], p_basis,
                             prec=row["prec"], log=lambda *a: None, solver="lanczos")
    assert res["n_p"] == 118
    assert abs(mpmath.mpf(res["lnk0"]) - mpmath.mpf(row["lnk0"])) < mpmath.mpf(10) ** -17
    assert abs(mpmath.mpf(res["D"]) - mpmath.mpf(row["D"])) < mpmath.mpf(10) ** -16


def test_two_electron_test_case_short_ladder():
    """Z = 2 without repulsion, 8-step ladder: closure <P^2> = 5 and the sum rule D -> 36 test the
    exact gradient vector and the normalization; ln k0 is within the ladder's truncation error."""
    res = rb.test_case(steps=8, prec=256, log=lambda *a: None)
    assert abs(float(res["P2"]) - 5) < 1e-5
    assert abs(float(res["D"]) / 36 - 1) < 2e-2
    assert abs(float(res["lnk0"]) - float(TEST_CASE_EXPECTED)) < 0.2
    assert abs(res["checks"]["closure_rel"]) < 1e-15


def test_committed_test_case_full_ladder():
    res = json.loads((W2 / "bethe_test_case.json").read_text())
    assert abs(mpmath.mpf(res["lnk0"]) - TEST_CASE_EXPECTED) < 2e-7
    assert abs(float(res["P2"]) - 5) < 1e-12
    assert abs(float(res["D"]) / 36 - 1) < 1e-8


def test_first_order_file_is_consistent():
    data = json.loads((W2 / "first_order_23S.json").read_text())
    q1 = sp.Float(data["Q1"], 30)
    q9 = sp.Float(data["Q9"], 17)
    again = fo.pieces(q1, q9)
    for key, value in data["values"].items():
        assert abs(sp.Float(value, 30) - again[key]) < sp.Float("1e-15"), key   # Q9 is stored as a double
    # He+(1s): D = 8/pi; the log coefficient of E5 is (4 Z / 3) D
    assert abs(sp.Float(data["values"]["E5_log_coefficient_ion"], 30) - sp.N(sp.Rational(8, 3) * 8 / sp.pi, 30)) < sp.Float("1e-24")
    # the energies of the runs decrease with the basis size (variational)
    energies = [Decimal(r["E"]) for r in data["runs"]]
    assert all(b < a for a, b in zip(energies, energies[1:]))


def test_comparison_rule():
    d = Decimal
    assert cw.verdict(d("1.0000"), d("0.001"), d("1.0005"), d("0.0005")) == "agree"
    assert cw.verdict(d("1.0000"), d("0.0001"), d("1.0005"), d("0.0001")) == "in between"
    assert cw.verdict(d("1.0000"), d("0.0001"), d("1.0010"), d("0.0001")) == "disagree"
    records = cw.load_targets()
    k19 = cw.find(records, "K19", "row '2', column 'n^3S'", state="n^3S")
    assert k19["printed"] == "4.364036820476(1)"
    assert cw.reference_uncertainty(k19) == (d("0.000000000001"), "printed")
    er1 = cw.find(records, "P06", "row '$E_{R1}$'")
    assert er1["printed"] == "3.625397"
    assert cw.reference_uncertainty(er1) == (d("5E-7"), "half last digit")
    e5 = cw.find(records, "PYP21", "row '$\\alpha^5$' in the 2^3S block, column '(m/M)^0'")
    assert e5["printed"] == "3999.431"


def test_own_hydrogen_value_and_helium_convergence_file():
    h = json.loads((W2 / "hydrogen_1s.json").read_text())
    assert abs(float(h["values"]["lnk0_1s"]) - float(hb.REFERENCE["1s"])) < float(h["u"]["lnk0_1s"]) < 1e-7
    runs = json.loads((W2 / "bethe_helium_runs.json").read_text())
    assert "NOT a result" in runs["label"]
    for row in runs["runs"]:
        assert abs(row["checks"]["closure_rel"]) < 1e-30 and abs(row["checks"]["first_moment_rel"]) < 1e-30
        assert abs(row["omega_min"] - 0.042065) < 5e-6          # the 2^3S - 2^3P interval in hartree
    assert len(runs["runs"]) == 7
    # runs with the Lanczos solver: its own checks, and the same digits where a basis was run both ways
    assert "NOT a result" in runs["lanczos_label"]
    both_ways = 0
    for row in runs["lanczos_runs"]:
        assert row["solver"] == "lanczos"
        assert abs(row["checks"]["trace_rel"]) < 1e-40 and abs(row["checks"]["trace2_rel"]) < 1e-40
        assert abs(row["checks"]["trapezoid_rel"]) < 1e-25
        for other in runs["runs"]:
            if all(other[k] == row[k] for k in ("steps", "ratio", "omega_sec", "omega_bulk", "omega_s", "prec")):
                both_ways += 1
                assert abs(Decimal(other["lnk0"]) - Decimal(row["lnk0"])) < Decimal("1e-17")
                assert abs(Decimal(other["D"]) - Decimal(row["D"])) < Decimal("1e-16")
    assert both_ways == 2


def test_committed_text_outputs_regenerate(capsys):
    import assemble_e5

    for module, name in ((assemble_e5, "e5_formula_check_output.txt"), (cw, "compare_w2_output.txt")):
        committed = (W2 / name).read_text()
        try:
            module.main()
            assert (W2 / name).read_text() == committed
        finally:
            (W2 / name).write_text(committed)
    capsys.readouterr()
    # run 1 left two rows open (ln k0 and m alpha^5); run 2 filled them and added E^(4) and E_Q;
    # run 3 enlarged u of ln k0 by run 2's rule (one more Omega_bulk step), verdicts unchanged
    # run 12: the recoil rows were added. The three nonrelativistic ones have values; the m alpha^5 and
    # m alpha^6 recoil rows are listed as not computed (NOTES.md 18). Before run 12 this count was 0
    # run 13: the m alpha^5 recoil row has a value (NOTES.md 19d); the m alpha^6 recoil row has none
    # run 20: the m alpha^6 recoil row has a value too (the seven parts together; e6_recoil_total_23S.py;
    # NOTES.md 26g): no row of the table is without a value
    assert committed.count("not computed yet") == 0
    e61_row = [line.split() for line in committed.splitlines() if line.startswith("E^(6), (m/M)^1")]
    assert len(e61_row) == 1 and e61_row[0][2] == "-0.029975896000000" and e61_row[0][8] == "agree"
    # seven rows since run 5 (E'_A added); nine since run 6 (E_B and E_C added); thirteen since run 7
    # (E_D, and the m alpha^6 subtotal, total and total in MHz formed from the stored rows)
    # run 11: fifteen rows. The project's E'_A row is now the sum with three terms taken out (Omega = 13); the
    # sums with two terms and with one term follow it as cross-checks (NOTES.md 17). Fourteen rows agree
    # run 12: eighteen rows with a value. The three new ones (E^(2) at (m/M)^1, ^2, ^3) agree, so seventeen agree
    # run 13: one more row, E_vii of the m alpha^6 recoil correction (PYP16 Table 3), which agrees: eighteen agree
    # run 13, later: the m alpha^5 recoil row, c0 + c1 y with our own y, agrees: nineteen agree. Its U is
    # 1.6e-3 MHz, three times the reference's half last digit, so it is a weak statement (NOTES.md 19d)
    # run 14: y under a second rule, in a family with r12 on the rungs (recoil_y2.py; NOTES.md 20). Its u
    # is the smaller one, so by the criterion fixed before its runs it is the project's m alpha^5 recoil
    # row, with U = 9.9e-4 MHz, twice the reference's half last digit; run 13's row follows it as a
    # cross-check. Both agree: twenty agree
    # run 15: one more row, E_v of the m alpha^6 recoil correction (PYP16 Table 3; recoil_e6_v.py;
    # NOTES.md 21), which agrees with U = 9.5e-6, twice the reference's half last digit: twenty-one agree.
    # Two of the seven parts of that correction have a value; the row itself still has none
    # run 16: one more row, E_vi of the same correction (PYP16 Table 3; recoil_e6_vi.py; NOTES.md 22),
    # which agrees with U = 6.3e-6: twenty-two agree. Three of the seven parts have a value; E_v and
    # E_vi cancel to 2 %, and their sum is checked below against the sum of the two printed values
    # run 16, later: the m alpha^4 recoil row, a by-product (delta_M E^(4) in MHz; the ion's term is
    # exactly zero), added after the rule of recoil_e6_vi.py and labelled so: twenty-three agree
    # run 17: one more row, E_iv of the same correction (PYP16 Table 3; recoil_e6_iv.py; NOTES.md 23): the
    # first-order change of run 7's E_D under P^2/2. It agrees with U = 6.6e-6: twenty-four agree. Four of
    # the seven parts have a value
    # run 18: two more rows, E_ii and E_iii of the same correction (PYP16 Table 3; recoil_e6_ii_iii.py;
    # NOTES.md 24). E_ii agrees with U = 2.9e-5: twenty-five agree. For E_iii the rule's word is
    # 'disagree', the first in this table: ours is -0.002 441 against the printed 0.025 11. That is the
    # arithmetic of the rule, not a confirmed disagreement (the table's footer says so; the blind
    # checker and the expert have not looked, and the error may be ours). Six of the seven parts have a value
    # run 20: one more row, E_i, the last of the seven parts (PYP16 Table 3; recoil_e6_i_cross.py,
    # recoil_e6_i_value.py; NOTES.md 26). The first rule gave no value (a guard of the agent's failed on
    # the row of Omega = 8); the row is the outcome of rule 2, on new rows of quadrature order 10. It
    # agrees with U = 4.2e-4, eighty times the reference's half last digit: twenty-six agree. All seven
    # parts have a value; the row 'E^(6), (m/M)^1' itself is still not formed
    # run 20, later: the m alpha^6 recoil row itself, the sum of the seven parts in MHz, agrees: twenty-seven
    # agree. The row cannot tell our E_iii from the printed one (0.07 kHz against a last digit of 1 kHz)
    # task R3d, run 1 (2026-12-18): two more rows, 'E^(4), R3d' and 'E_Q, R3d': the largest basis behind
    # the m alpha^4 row and E_Q recomputed in long double under run 2's rule (eq_23S_ld.py; NOTES.md 28).
    # Both agree: twenty-nine agree. Run 2's rows keep their names and their values
    # task R3d, run 2 (2026-12-18): one more row, 'E_i, R3d': E_i on one more basis (Omega = 12, vectors in
    # long double) under rule 3 (recoil_e6_i_ld.py; NOTES.md 29). It agrees with U = 6.6e-5: thirty agree.
    # Rule 2's row keeps its name and its value
    assert committed.count(" agree ") == 30 and "inconclusive" not in committed
    r3d = {line.split("  ")[0]: line.split() for line in committed.splitlines() if ", R3d" in line.split("  ")[0]}
    assert sorted(r3d) == ["E^(4), R3d", "E_Q, R3d", "E_i, R3d"]
    assert r3d["E_i, R3d"][2:9] == ["1.190051280900000", "6.1e-5", "1.19005", "5.0e-6", "+1.28e-6", "6.6e-5", "agree"]
    assert r3d["E^(4), R3d"][2:9] == ["-57629.311672372494000", "2.4e-4", "-57629.312", "5.0e-4", "+3.28e-4", "7.4e-4", "agree"]
    assert r3d["E_Q, R3d"][2:9] == ["13.052109061696922", "2.8e-9", "13.052109", "5.0e-7", "+6.17e-8", "5.0e-7", "agree"]
    run2_e4 = [line.split() for line in committed.splitlines() if line.startswith("E^(4), (m/M)^0")]
    assert len(run2_e4) == 1 and run2_e4[0][2] == "-57629.322664637200000"
    ei_row = [line.split() for line in committed.splitlines() if line.startswith("E_i of E^(6,1)")]
    assert len(ei_row) == 1 and ei_row[0][3] == "1.190058176700000" and ei_row[0][9] == "agree"
    assert ei_row[0][4:9] == ["4.1e-4", "1.19005", "5.0e-6", "+8.18e-6", "4.2e-4"]
    rows_with_word = [line for line in committed.splitlines() if "  disagree  [" in line]
    assert len(rows_with_word) == 1 and rows_with_word[0].startswith("E_iii of E^(6,1)")
    assert "is the arithmetic of the rule only" in committed and "the error may be ours" in committed
    eii_row = [line.split() for line in committed.splitlines() if line.startswith("E_ii of E^(6,1)")]
    assert len(eii_row) == 1 and eii_row[0][3] == "0.044462054117500" and eii_row[0][9] == "agree"
    assert eii_row[0][4:9] == ["2.4e-5", "0.04446", "5.0e-6", "+2.05e-6", "2.9e-5"]
    eiii_row = [line.split() for line in committed.splitlines() if line.startswith("E_iii of E^(6,1)")]
    assert len(eiii_row) == 1 and eiii_row[0][3] == "-0.002440816875260" and eiii_row[0][9] == "disagree"
    assert eiii_row[0][4:9] == ["9.9e-6", "0.02511", "5.0e-6", "-2.76e-2", "1.5e-5"]
    eiv_row = [line.split() for line in committed.splitlines() if line.startswith("E_iv of E^(6,1)")]
    assert len(eiv_row) == 1 and eiv_row[0][3] == "0.018480338050500" and eiv_row[0][9] == "agree"
    assert eiv_row[0][4:9] == ["1.6e-6", "0.01848", "5.0e-6", "+3.38e-7", "6.6e-6"]
    e41 = [line.split() for line in committed.splitlines() if line.startswith("E^(4), (m/M)^1")]
    assert len(e41) == 1 and e41[0][2] == "4.283953183135200" and e41[0][8] == "agree"
    assert e41[0][3:8] == ["5.8e-5", "4.284", "5.0e-4", "-4.68e-5", "5.6e-4"]
    evi_row = [line.split() for line in committed.splitlines() if line.startswith("E_vi of E^(6,1)")]
    assert len(evi_row) == 1 and evi_row[0][3] == "56.945687469119630" and evi_row[0][9] == "agree"
    assert evi_row[0][4:9] == ["1.3e-6", "56.94569", "5.0e-6", "-2.53e-6", "6.3e-6"]
    assert sum(line.startswith("E_vii of E^(6,1)") and " agree " in line for line in committed.splitlines()) == 1
    ev_row = [line.split() for line in committed.splitlines() if line.startswith("E_v of E^(6,1)")]
    assert len(ev_row) == 1 and ev_row[0][3] == "-58.048062116781870" and ev_row[0][9] == "agree"
    assert ev_row[0][4:9] == ["4.5e-6", "-58.04806", "5.0e-6", "-2.12e-6", "9.5e-6"]
    e51 = [line.split() for line in committed.splitlines() if line.startswith("E^(5), (m/M)^1")]
    assert len(e51) == 1 and e51[0][2] == "-0.799704315249000" and e51[0][8] == "agree"
    assert e51[0][3:8] == ["4.9e-4", "-0.800", "5.0e-4", "+2.96e-4", "9.9e-4"]
    run13 = [line.split() for line in committed.splitlines() if line.startswith("E^(5,1), run 13")]
    assert len(run13) == 1 and run13[0][3] == "-0.799735420388000" and run13[0][9] == "agree"
    assert run13[0][4:9] == ["1.1e-3", "-0.800", "5.0e-4", "+2.65e-4", "1.6e-3"]
    lines = committed.splitlines()
    at = [i for i, line in enumerate(lines) if line.startswith("E^(5), (m/M)^1")][0]
    assert lines[at + 1].startswith("E^(5,1), run 13") and lines[at + 2].startswith("E^(6), (m/M)^1")
    recoil = [line for line in committed.splitlines() if line.startswith("E^(2), (m/M)^")]
    assert len(recoil) == 3 and all(" agree " in line for line in recoil)
    # run 8: the E'_A sum with one term taken out is kept as a cross-check. It is the only row that is
    # 'in between' (NOTES.md 14f), and still is after run 11
    between = [line for line in committed.splitlines() if " in between " in line]
    assert len(between) == 1 and between[0].startswith("E'_A, one term")
    ea = [line for line in committed.splitlines() if line.startswith("E'_A")]
    assert [line.split("  ")[0] for line in ea] == ["E'_A", "E'_A, two terms", "E'_A, one term"]
    assert "-17.189815033" in ea[0] and " agree " in ea[0] and " agree " in ea[1]


# ------------------------------------------------------------------------------------------------
# run 2: E_Q and E4, product rungs and the hydrogen-like tail correction

def test_eq_formula_reproduces_the_published_p_state_values():
    """P06 eq. (8) as code, fed with the published Table I values of 2^3P and 2^1P_1, gives the
    published E_Q of both states within the rounding of the inputs (published numbers only)."""
    import check_eq_formula as ce

    committed = (W2 / "check_eq_formula_output.txt").read_text()
    try:
        assert ce.main() is True
        assert (W2 / "check_eq_formula_output.txt").read_text() == committed
    finally:
        (W2 / "check_eq_formula_output.txt").write_text(committed)
    assert committed.count("consistent") == 2 and "NOT consistent" not in committed
    # a wrong coefficient is caught: change one term's factor and the 2^3P value moves by far more than the bound
    Q = {k: sp.Symbol(k) for k in fm.EQ_OPERATORS}
    E, E4 = sp.symbols("E E4")
    expr = fm.eq_first_order(Q, E, E4, sigma=1, charge=2)
    assert sp.diff(expr, Q["Q15"]) == 8 and sp.diff(expr, Q["Q28"]) == -1 and sp.diff(expr, Q["Q30"]) == sp.Rational(1, 8)
    assert sp.diff(expr, Q["Q23"]) == sp.Rational(52, 32) and sp.diff(expr, Q["Q6T"]) == -sp.Rational(1, 24)
    assert sp.simplify(sp.diff(expr, E4) - Q["Q7"] / 2) == 0
    singlet = fm.eq_first_order(Q, E, E4, sigma=-3, charge=2)
    assert sp.diff(singlet, Q["Q6T"]) == 0 and sp.diff(singlet, Q["Q23"]) == 1 and sp.diff(singlet, Q["Q25"]) == -sp.Rational(1, 32)


def test_e4_formula_on_a_hydrogenic_product():
    """e4_triplet_s on numbers of an uncorrelated 1s2s product without repulsion would need Q's we do
    not have; instead check its algebra: it is linear in the orbit-orbit value with slope -1/2 and in
    Q1 with slope Z/4, and <p1^4 + p2^4> = 4 (<V^2> - 3 E^2) - 2 Q27 is what it uses."""
    Q = {k: sp.Symbol(k) for k in fm.EQ_OPERATORS}
    E, oo = sp.symbols("E oo")
    e4 = fm.e4_triplet_s(Q, E, oo, charge=fm.Z)
    assert sp.diff(e4, oo) == -sp.Rational(1, 2) and sp.diff(e4, Q["Q1"]) == fm.Z / 4
    v2 = 2 * fm.Z**2 * (Q["Q11"] + Q["Q12"]) - 4 * fm.Z * Q["Q13"] + Q["Q8"]
    assert sp.expand(e4 - (-(4 * (v2 - 3 * E**2) - 2 * Q["Q27"]) / 8 + fm.Z / 4 * Q["Q1"] - oo / 2)) == 0
    # one electron in 1s, charge Z (no second electron, no orbit-orbit term): <p^4> = 4 <(E - V)^2> with
    # E = -Z^2/2, <1/r^2> = 2 Z^2, <4 pi delta> = 4 Z^3 gives the Dirac alpha^4 term -Z^4/8
    one = -(4 * (fm.Z**2 * 2 * fm.Z**2 - 3 * (fm.Z**2 / 2) ** 2)) / 8 + fm.Z / 8 * 4 * fm.Z**3
    assert sp.simplify(one - fm.dirac_1s_coefficient(4)) == 0


def test_product_rungs_and_the_tail_correction():
    import ladder_reference as lr

    full = rb.helium_basis(3, 2, 3, 4)
    prod = rb.helium_basis_product(3, 2, 3, 4, 0, 4, 3, 0)
    common = rb.helium_basis_product(3, 2, 3, 4, 0, 4, 3, 0, common="1/2")
    assert len(full) == 70 + 3 * 2 * 20 and len(prod) == len(common) == 70 + 3 * 2 * 20
    def frac(q):
        return Fraction(int(q.p), int(q.q))

    ladder = sorted({frac(f.alpha) for f in common if frac(f.beta) == Fraction(4, 5) and f.a == 4 and f.b == 3})
    assert ladder == [Fraction(1, 2), 1, 2]
    assert {frac(f.alpha) for f in common if frac(f.beta) == 2 and f.a == 4 and f.b == 3} == set(ladder)
    assert max(f.a for f in prod) == 4 and max(f.c for f in prod if frac(f.alpha) == 8) == 0
    # the correction is an identity for the hydrogen-like state itself
    row = lr.ladder_row(8, 5, prec=192)
    mpmath.mp.dps = 30
    l_b = mpmath.mpf(row["lnk0_basis_units_Z2Ry"]) + mpmath.log(4)
    value, corr = lr.corrected(mpmath.nstr(l_b, 28), row, hb.REFERENCE["1s"])
    assert abs(value - (mpmath.mpf(hb.REFERENCE["1s"]) + mpmath.log(4))) < mpmath.mpf(10) ** -24
    assert 0 < float(row["eta"]) < 0.02 and corr > 0
    # the committed reference rows: eta falls by 4 per two rungs (the 1/alpha_top law of NOTES.md 5a)
    rows = {r["steps"]: r for r in json.loads((W2 / "ladder_reference.json").read_text())["rows"]
            if r["powers"] == 5 and r["alpha0"] == "1/2"}
    for n in (12, 14, 16, 18, 20):
        assert abs(float(rows[n]["eta"]) / float(rows[n + 2]["eta"]) - 4) < 0.01


def test_run2_result_files_are_consistent():
    """eq_23S.json, bethe_log_23S.json and e5_23S.json follow from their inputs by the stated rules."""
    import assemble_e5
    import bethe_log_23S as b23
    import eq_23S
    import tail_corrected as tc

    # E4 and E_Q: every row recomputed from the stored operator values; u is twice the last change (+ quadrature)
    eq = json.loads((W2 / "eq_23S.json").read_text())
    orbit = json.loads((W2 / "orbit_orbit_23S.json").read_text())["runs"]
    for stored in eq["rows"]:
        again = eq_23S.row(stored["omega"], orbit[str(stored["omega"])])
        assert again["E4"] == stored["E4"] and again["E_Q"] == stored["E_Q"]
        # the new quadrature path equals H5's; at Omega = 18 both carry rounding noise (H5's own orders 10 and 12
        # differ by 4e-11 there, and its quadrature of the exactly known Q7 is off by 5e-10)
        assert abs(stored["Q24_check_minus_H5"]) < (1e-12 if stored["omega"] <= 16 else 1e-10)
    last, prev = eq["rows"][-1], eq["rows"][-2]
    assert last["omega"] == 18 and prev["omega"] == 16
    assert eq["values"]["E_Q"] == last["E_Q"] and eq["values"]["E4"] == last["E4"]
    for key in ("E4", "E_Q"):
        assert float(eq["u"][key]) >= 2 * abs(float(last[key]) - float(prev[key])) * (1 - 1e-2)
    # the helium Bethe logarithm: the main run's tail-corrected value, and the budget
    b = json.loads((W2 / "bethe_log_23S.json").read_text())
    runs = tc.corrected_runs()
    main_run, value = b23.pick(runs, steps=18, bmax=b["main_run"]["bmax"])
    assert abs(value - mpmath.mpf(b["values"]["lnk0"])) < mpmath.mpf(10) ** -14
    assert set(b["changes"]) == {"B", "n", "C", "Omega_bulk", "Omega_S"}
    total = sum(2 * abs(mpmath.mpf(c["change"])) for c in b["changes"].values()) + mpmath.mpf(b["u_hydrogen"])
    assert abs(total / mpmath.mpf(b["u"]["lnk0"]) - 1) < 1e-2
    # the ladder direction is converged far below the other directions (the tail correction works)
    assert abs(mpmath.mpf(b["changes"]["n"]["change"])) < 1e-8
    v14 = b23.pick(runs, steps=14, bmax=3)[1]
    v18 = b23.pick(runs, steps=18, bmax=3)[1]
    assert abs(v14 - v18) < 1e-7
    raw = {r["steps"]: mpmath.mpf(r["lnk0"]) for r, _ in runs
           if (r["bmax"], r["cmax"], r["omega_bulk"], r["omega_s"], r["common_ladder"]) == (3, 0, 4, 8, "1/2")}
    assert abs(raw[14] - raw[18]) > 2e-3                           # the uncorrected values differ by far more
    # four extra diffuse rungs (ladder from 1/32, same top exponent as the 14-rung ladder) change nothing
    low = [v for r, v in runs if r["common_ladder"] == "1/32"]
    assert len(low) == 1 and abs(low[0] - v14) < 1e-8
    # every stored product run passed the solver's own checks
    for r in json.loads((W2 / "bethe_helium_runs.json").read_text())["product_runs"]:
        assert abs(r["checks"]["trace_rel"]) < 1e-40 and abs(r["checks"]["trace2_rel"]) < 1e-40
        assert abs(r["checks"]["trapezoid_rel"]) < 1e-25
    # m alpha^5 from our own ln k0
    e5 = json.loads((W2 / "e5_23S.json").read_text())
    val, u, mhz, slope = assemble_e5.assemble(Decimal(b["values"]["lnk0"]), Decimal(b["u"]["lnk0"]),
                                              hydrogen=(b["hydrogen_lnk0_1s"], b["u_hydrogen"]))
    assert abs(val * mhz - Decimal(e5["values"]["E5_MHz"])) < Decimal("1e-9")
    assert abs(u * mhz - Decimal(e5["u"]["E5_MHz"])) < Decimal("1e-9")
    # own hydrogen value (six powers, long ladders): inside its u of the literature value, and u < 1e-9
    h = json.loads((W2 / "hydrogen_1s_long.json").read_text())
    assert abs(float(h["values"]["lnk0_1s"]) - float(hb.REFERENCE["1s"])) < float(h["u"]["lnk0_1s"]) < 1e-9


# ------------------------------------------------------------------------------------------------
# run 3: the exact <(p1 + p2)^2> of the S state, the response J(k) of a basis and the sum-rule deficits

def test_exact_p2_and_the_cut_integral():
    import flint
    import response as rs

    # the solvable case (Z = 2, no repulsion, exact 1s2s product): <P^2> = Z^2 (1 + 1/4) = 5
    basis, xs, s, energy = rb.solve_s_state([(2, 1)], 1, 2, False, Fraction(-2501, 1000), 256)
    p2, norm = rs.p2_exact(basis, xs, prec=256)
    old = flint.ctx.prec
    flint.ctx.prec = 256
    try:
        assert abs(float((p2 - 5).mid())) < 1e-20
        assert abs(float(((norm - s) / s).mid())) < 1e-60          # the same norm as the solver's x^T S x
    finally:
        flint.ctx.prec = old
    # Gauss-Legendre nodes, and the cut integral of a single state against its closed form
    mpmath.mp.dps = 40
    nodes, weights = rs._gauss_legendre(rs.NODES)
    assert len(set(mpmath.nstr(x, 20) for x in nodes)) == rs.NODES
    assert abs(sum(weights) - 2) < mpmath.mpf(10) ** -35
    assert abs(sum(w * x**22 for x, w in zip(nodes, weights)) - mpmath.mpf(2) / 23) < mpmath.mpf(10) ** -35
    omega, cuts = mpmath.mpf(3) / 2, [mpmath.mpf(10) ** e for e in (0, 3, 6)]
    got = rs.cut_integrals(([omega], [], mpmath.mpf(1)), [(omega, mpmath.mpf(1))], cuts)[0]
    for K in cuts:
        assert abs(got[K] - omega * (mpmath.log(1 + K) - mpmath.log((omega + K) / omega))) < mpmath.mpf(10) ** -20


def test_response_grows_with_the_basis(tmp_path):
    """J_b(k) = b^T (K + k S)^-1 b is variational: a basis that contains another gives a larger J at
    every k >= 0, and sum w = P2_b stays below the exact <P^2> of the S state. Small bases, real code."""
    import response as rs

    small = rb.helium_basis_product(2, 2, 3, 2, 0, 2, 1, 0, common="1/2")
    large = rb.dedupe(small + rb.pstate_set(2, 4, 4))
    assert len(small) == 20 + 2 * 2 * 6 and len(large) == len(small) + 10
    tris = []
    for name, p_basis in (("small", small), ("large", large)):
        res = rb.bethe_logarithm([(Fraction(5, 2), Fraction(4, 5)), (4, 4)], 2, p_basis, prec=256, log=lambda *_: None,
                                 solver="lanczos", dump=tmp_path / f"{name}.json")
        assert abs(res["checks"]["trace_rel"]) < 1e-40
        tris.append(rs.load_tridiagonal(tmp_path / f"{name}.json"))
    mpmath.mp.dps = 40
    for k in (mpmath.mpf(10) ** e for e in (-3, -1, 0, 1, 3, 6)):
        assert rs.resolvent(tris[1], k) > rs.resolvent(tris[0], k) > 0
    basis, xs, s, energy = rb.solve_s_state([(Fraction(5, 2), Fraction(4, 5)), (4, 4)], 2, 2, True,
                                            Fraction(-2175, 1000), 256)
    p2 = mpmath.mpf(rs.p2_exact(basis, xs, prec=256)[0].str(30, radius=False))
    assert tris[0][2] < tris[1][2] < p2                              # closure from below


def test_run3_committed_files():
    import response as rs

    mpmath.mp.dps = 40
    # exact P2 of the S state: the code's norm equals the solver's, and the value is stable in Omega_S
    p2 = {r["omega_s"]: r for r in json.loads((W2 / "p2_exact_23S.json").read_text())["rows"]}
    assert set(p2) == {8, 12, 14}
    assert all(abs(r["norm_check"]) < 1e-60 for r in p2.values())
    assert abs(mpmath.mpf(p2[14]["P2"]) - mpmath.mpf(p2[12]["P2"])) < 1e-10 > abs(mpmath.mpf(p2[12]["P2"]) - mpmath.mpf(p2[8]["P2"])) / 10
    # the table regenerates, and every stored basis obeys sum w = P2_b < P2 (a strict inequality)
    rows, text = rs.closure_table()
    assert text == (W2 / "closure_output.txt").read_text()
    assert len(rows) >= 15 and all(dp > 0 for _, dp, _, _, _ in rows)
    # run 2's main-line bases miss the same 1.377e-6 of <P^2> at 14, 18 and 22 rungs: not a ladder effect
    main = {r["steps"]: dp for r, dp, _, _, _ in rows
            if (r["bmax"], r["cmax"], r["omega_bulk"], r["omega_s"], r["common_ladder"]) == (3, 0, 4, 8, "1/2")
            and not r.get("extra_sets")}
    assert set(main) == {14, 18, 22}
    assert all(abs(v - mpmath.mpf("1.3773e-6")) < 2e-10 for v in main.values())
    # the response file: nested bases, J grows at every grid point
    resp = json.loads((W2 / "response_23S.json").read_text())["rows"]
    assert len(resp) >= 3
    for lo, hi in zip(resp, resp[1:]):
        assert lo["run"]["n_p"] < hi["run"]["n_p"] and lo["k"] == hi["k"]
        assert all(mpmath.mpf(b) > mpmath.mpf(a) for a, b in zip(lo["J"], hi["J"]))


def test_run3_top_replaced_table():
    """The stored table of response.top_replaced (it needs the tridiagonal matrices, which are not
    committed): what the notes say about it follows from its rows."""
    import bethe_log_23S as b23
    import tail_corrected as tc

    mpmath.mp.dps = 30
    rows = json.loads((W2 / "top_replaced_23S.json").read_text())["rows"]
    val = {(r["name"], r["K"]): mpmath.mpf(r["lnk0_K"]) for r in rows}
    left = {(r["name"], r["K"]): mpmath.mpf(r["unaccounted_D"]) for r in rows}
    bulk = [val[(f"n14_b3_c0_bulk{o}_s8", "1.0e+5")] for o in (4, 6, 8, 10)]
    steps = [b - a for a, b in zip(bulk, bulk[1:])]
    assert all(0 < s < 5e-7 for s in steps)                        # monotonic, a few 1e-7
    runs = tc.corrected_runs()
    old = [b23.pick(runs, steps=14, bmax=3, omega_bulk=o)[1] for o in (4, 6, 8, 10)]
    assert min(abs(b - a) for a, b in zip(old, old[1:])) > 3e-6    # run 2's formula: 1e-5 scatter
    # 22 rungs: the K dependence dies out, and the limit is run 2's value for the same basis
    k22 = [val[("n22_b3_c0_bulk4_s8", f"1.0e+{e}")] for e in (7, 8, 9, 10)]
    d = [b - a for a, b in zip(k22, k22[1:])]
    assert d[0] < d[1] < d[2] < 0 and abs(d[2]) < 5e-9
    assert abs(k22[-1] - b23.pick(runs, steps=22, bmax=3)[1]) < 5e-9
    # below the ladder's top the 14-, 18- and 22-rung ladders give the same number
    assert abs(val[("n14_b3_c0_bulk4_s8", "1.0e+4")] - val[("n22_b3_c0_bulk4_s8", "1.0e+4")]) < 1e-8
    assert abs(val[("n18_b3_c0_bulk4_s8", "1.0e+6")] - val[("n22_b3_c0_bulk4_s8", "1.0e+6")]) < 1e-9
    # the sectors with the S basis' own exponents and the matched spectators close the sum rule for D
    assert abs(left[("sp3_img7", "1.0e+5")]) < abs(left[("sp3_img6", "1.0e+5")]) < abs(left[("xall_6", "1.0e+5")]) \
        < abs(left[("n14_b3_c0_bulk10_s8", "1.0e+5")]) < abs(left[("n14_b3_c0_bulk4_s8", "1.0e+5")])
    assert abs(left[("sp3_img7", "1.0e+5")]) < 2e-6
    assert abs(val[("sp3_img7", "1.0e+5")] - val[("sp3_img6", "1.0e+5")]) < 2e-7


# ------------------------------------------------------------------------------------------------
# run 4: r12 powers on the low rungs only, the exact matrices on several cores, and the first
# convergence steps of the basis family of NOTES.md 9h

def test_low_rung_r12_option():
    """--cmax-low/--low-below: c <= C on the product rungs with alpha below the limit, c <= cmax above."""
    def frac(q):
        return Fraction(int(q.p), int(q.q))

    kw = dict(common="1/2", spectators=["4/5", "5/2", "4"])
    base = rb.helium_basis_product(14, 2, 3, 4, 0, 4, 3, 0, **kw)
    low = rb.helium_basis_product(14, 2, 3, 4, 0, 4, 3, 0, cmax_low=1, low_below="64", **kw)
    bulk = 2 * 35                                                 # the two bulk sets of Omega_bulk = 4
    assert len(base) == bulk + 14 * 3 * 20 and len(low) == len(base) + 7 * 3 * 20
    assert set(base) <= set(low)                                  # nested: J must grow (response.py)
    rungs_with_c = {frac(f.alpha) for f in low[bulk:] if f.c == 1}
    assert rungs_with_c == {Fraction(1, 2) * 2**j for j in range(7)} and max(rungs_with_c) < 64
    assert max(f.c for f in low[bulk:]) == 1 and all(f.c == 0 for f in base[bulk:])
    for beta in (Fraction(4, 5), Fraction(5, 2), Fraction(4)):
        assert sum(1 for f in low[bulk:] if frac(f.beta) == beta and f.c == 1) == 7 * 20
    with pytest.raises(ValueError):
        rb.helium_basis_product(3, 2, 3, 4, 0, 4, 3, 0, cmax_low=1, **kw)


def test_parallel_builders_equal_the_serial_ones():
    """parallel_build.py returns the same exact rationals as the serial builders, and a run with
    --workers 2 returns the same numbers as a run with one process."""
    import parallel_build as pb
    from pstate import build_components_p
    from solver import hylleraas_set

    p_basis = rb.dedupe(rb.helium_basis_product(2, 2, 3, 2, 0, 2, 1, 0, common="1/2", spectators=["4/5", "5/2", "4"],
                                                cmax_low=1, low_below="1") + rb.pstate_set(2, 4, 4))
    s_basis = []
    for al, be in ((Fraction(5, 2), Fraction(4, 5)), (4, 4)):
        s_basis += hylleraas_set(2, al, be, triplet=True)
    groups = pb.row_groups(p_basis)
    assert groups[0][0] == 0 and groups[-1][1] == len(p_basis)
    assert all(a[1] == b[0] for a, b in zip(groups, groups[1:])) and len(groups) >= 9
    serial = build_components_p(p_basis)
    g_serial = bl.gradient_matrix(p_basis, s_basis)
    for workers in (1, 2):
        got = pb.components_p(p_basis, workers=workers)
        assert all(a == b for a, b in zip(serial, got))
        assert pb.gradient_matrix(p_basis, s_basis, workers=workers) == g_serial
    sets = [(Fraction(5, 2), Fraction(4, 5)), (4, 4)]
    one = rb.bethe_logarithm(sets, 2, p_basis, prec=256, log=lambda *_: None, solver="lanczos")
    two = rb.bethe_logarithm(sets, 2, p_basis, prec=256, log=lambda *_: None, solver="lanczos", workers=2)
    assert all(one[key] == two[key] for key in ("lnk0", "N", "D", "P2", "E0", "n_p"))


def test_run4_family_steps():
    """The convergence steps of the 9h family at 14 rungs (convergence data, not a result): the table
    regenerates from the committed rows, the re-run of the reference point reproduces run 3's rows,
    the checks of the rule hold for every row, and the steps are what NOTES.md section 10 says."""
    import family_steps as fs

    mpmath.mp.dps = 30
    rows, text = fs.table()
    assert text == (W2 / "family_steps_output.txt").read_text()
    values, both, same = fs._values()
    assert len(both) == 3 and all(same)                            # K = 1e4, 1e5, 1e6 of the reference point
    step = {(r["from"], r["to"]): r["step"] for r in rows}
    for r in rows:
        assert all(c["p2_deficit"] > 0 and c["trace"] < 1e-30 for c in r["checks"].values())
        if r["J_min_rel_growth"] is not None:
            assert r["J_min_rel_growth"][0] > 0 and r["J_min_rel_growth"][1] == 61
    # (run 5's step B 3 -> 4 at Omega_S = 12 has no J comparison: run 4 did not keep its smaller row's matrix)
    nested = [r for r in rows if r["direction"] != "Omega_S" and r["from"] != "sp3_img6"
              and (r["from"], r["to"]) != ("sp3_img7_s12", "sp3_img7_b4_s12")]
    assert nested and all(r["J_min_rel_growth"] is not None and r["n_p"][0] < r["n_p"][1] for r in nested)
    K, lo, hi = fs.RULE_K, "1.0e+4", "1.0e+6"
    # Omega_x: two steps of the same size, so this direction is not converging yet
    x67, x78 = step[("sp3_img6", "sp3_img7")][K], step[("sp3_img7", "sp3_img8")][K]
    assert mpmath.mpf("1.2e-7") < x78 < x67 < mpmath.mpf("1.4e-7")
    # B and Omega_S: steps of 1e-6 that grow with K (they change the high-energy part of the response)
    b = step[("sp3_img7", "sp3_img7_b4")]
    assert mpmath.mpf("0.9e-6") < b[K] < mpmath.mpf("1.1e-6") and 0 < b[lo] < b[K] < b[hi]
    s = step[("sp3_img7", "sp3_img7_s12")]
    assert mpmath.mpf("-1.6e-6") < s[K] < mpmath.mpf("-1.4e-6") and s[hi] < s[K] < s[lo] < 0
    # so run 3's number 4.364 036 81 (reference point minus a borrowed offset) was not converged: the
    # larger S state alone moves the reference point by more than 100 times its distance from K19's value
    assert abs(s[K]) > 100 * mpmath.mpf("1e-8")
    # Omega_S is closed at 12: the next step is 500 times smaller, so 8 -> 12 was the error of the Omega_S = 8 state
    s14 = step[("sp3_img7_s12", "sp3_img7_s14")]
    assert 0 < s14[lo] < s14[K] < s14[hi] < mpmath.mpf("5e-9") and abs(s[K] / s14[K]) > 400
    # Omega_x does not depend on Omega_S: the same step with the larger S state
    x12 = step[("sp3_img7_s12", "sp3_img8_s12")]
    assert all(abs(x12[k] - step[("sp3_img7", "sp3_img8")][k]) < mpmath.mpf("1e-9") for k in (lo, K, hi))
    # C = 1 on the rungs below 64: a step of 1.2e-6, and the P^2 sum rule closes to 1e-9
    c = step[("sp3_img7", "sp3_img7_c1")]
    assert mpmath.mpf("1.1e-6") < c[K] < mpmath.mpf("1.3e-6") and 0 < c[lo] < c[K] < c[hi]
    deficit = {r["to"]: r["checks"][r["to"]]["p2_deficit"] for r in rows}
    assert deficit["sp3_img7_c1"] < mpmath.mpf("1.2e-9") < mpmath.mpf("1e-8") < deficit["sp3_img7_b4"] < deficit["sp3_img8"]
    assert {r["direction"] for r in rows} >= {"B", "C", "Omega_x", "Omega_S"}
    assert len([r for r in rows if r["direction"] != "B at Omega_S = 12"]) == 7      # run 4's seven steps


def test_spectator_function_of_the_s_state():
    """NOTES.md 10d: the spectator powers b <= B of a rung miss a fraction eps(B) of g0(r) = psi(0, r, r),
    which falls by about 100 per power; the stored table regenerates (Omega_S = 8 row recomputed here)."""
    import spectator_function as sf

    rows, text = sf.table(omegas=(8,), prec=256)
    stored = (W2 / "spectator_function_output.txt").read_text().splitlines()
    assert text.splitlines() == stored[:5]
    eps = rows[8]["eps"]
    assert rows[8]["degree"] == 8 and len(eps) == 9
    assert all(a > 30 * b > 0 for a, b in zip(eps[:7], eps[1:8]))  # falls fast and stays positive
    assert abs(eps[3] / mpmath.mpf("1.35e-6") - 1) < 0.01 and abs(eps[4] / mpmath.mpf("1.25e-8") - 1) < 0.01
    assert abs(eps[8]) < mpmath.mpf(10) ** -60                     # b <= Omega_S holds g0 exactly
    # a function outside the span is seen as such, and one inside gives zero (the least-squares code)
    mpmath.mp.dps = 100
    inside = {(2, Fraction(4, 5)): mpmath.mpf(3), (0, Fraction(4)): mpmath.mpf(-1)}
    assert abs(sf.missing_fraction(inside, 2)) < mpmath.mpf(10) ** -60
    assert sf.missing_fraction(inside, 1) > mpmath.mpf("1e-3")


# ------------------------------------------------------------------------------------------------
# run 5: E'_A = <H'_A G' H'_A> (ea_prime.py): the second-order solver, the algebra of the
# transformed sum, and the committed convergence table

def test_second_order_solver_on_an_exact_identity():
    """ea_prime.second_order_energy: if H' psi = (H - E) phi with phi in the basis (coefficients y),
    the perturbed function is -(phi - <phi> psi) exactly, so <H' G' H'> = -y^T (H - E S) y / s and
    <H'> = 0. Exact matrices, arb arithmetic, no quadrature."""
    import flint

    import ea_prime as ea
    from rayleigh import build_components
    from states import solve_state

    st = solve_state("2^3S", 4, prec=256)
    comp = build_components(st.basis, triplet=True)
    H = comp.T - 2 * comp.V + comp.W
    old = flint.ctx.prec
    flint.ctx.prec = 256
    try:
        y = flint.arb_mat([[flint.arb((7 * k) % 11 - 5) / (3 + k % 4)] for k in range(len(st.basis))])
        A = flint.arb_mat(H) - flint.arb_mat(comp.S) * st.energy
        b = A * y
        expect = -(y.transpose() * A * y)[0, 0] / st.s
        value, mean, ortho = ea.second_order_energy(comp.S, H, st.x, st.energy,
                                                    [b[k, 0] for k in range(len(st.basis))], prec=256)
        assert float(expect.mid()) < -1                                  # E - H is negative off psi
        assert float(abs((value - expect) / expect).upper()) < 1e-40
        assert float(abs(mean).upper()) < 1e-15 and float(abs(ortho).upper()) < 1e-15
    finally:
        flint.ctx.prec = old


def test_transformed_second_order_sum_algebra():
    """NOTES.md 11c in exact arithmetic. (1) For a symmetric matrix H with eigenvector psi, any
    symmetric Q and any f orthogonal to psi: with g = (H - E) Q psi and ft = f - g,
    <f|G'|f> = <ft|G'|ft> - 2 <psi|(Q - <Q>)|f> + <psi|(Q - <Q>)|g>.
    (2) For Q = lam ln r in three dimensions: lap Q = lam/r^2, grad Q = lam rhat/r,
    [-lap/2, Q] F = -(lap Q) F/2 - grad Q . grad F, and lap(Q F) as ea_prime.vectors_regularized uses it."""
    n = 5
    H = sp.Matrix(n, n, lambda i, j: sp.Rational((3 * i + 5 * j + i * j) % 7 - 3, 2 + (i + j) % 3) if i <= j else 0)
    H = H + H.T
    Q = sp.Matrix(n, n, lambda i, j: sp.Rational((2 * i + 3 * j + 1) % 5 - 2, 1 + (i * j) % 4) if i <= j else 0)
    Q = Q + Q.T
    E = sp.Rational(-7, 3)
    for j in range(n):                                     # make psi = e_0 an exact eigenvector
        H[0, j] = H[j, 0] = 0
    H[0, 0] = E
    psi = sp.eye(n)[:, 0]
    f = sp.Matrix([0] + [sp.Rational(k + 1, k + 3) for k in range(n - 1)])
    A = (E * sp.eye(n) - H)[1:, 1:]

    def G(v):
        return sp.Matrix([0] + list(A.solve(sp.Matrix(v[1:]))))

    g = (H - E * sp.eye(n)) * Q * psi
    ft = f - g
    shifted = Q - (psi.T * Q * psi)[0, 0] * sp.eye(n)
    lhs = (f.T * G(f))[0, 0]
    rhs = (ft.T * G(ft))[0, 0] - 2 * (psi.T * shifted * f)[0, 0] + (psi.T * shifted * g)[0, 0]
    assert lhs == rhs and lhs != (ft.T * G(ft))[0, 0] and (psi.T * g)[0, 0] == 0

    x, y, z, lam = sp.symbols("x y z lam", real=True)
    r = sp.sqrt(x**2 + y**2 + z**2)
    F = sp.Function("F")(x, y, z)
    q = lam * sp.log(r)

    def lap(u):
        return sum(sp.diff(u, v, 2) for v in (x, y, z))

    def dot(u, v):
        return sum(sp.diff(u, c) * sp.diff(v, c) for c in (x, y, z))

    assert sp.simplify(lap(q) - lam / r**2) == 0
    assert all(sp.simplify(sp.diff(q, c) - lam * c / r**2) == 0 for c in (x, y, z))
    commutator = -lap(q * F) / 2 + q * lap(F) / 2
    assert sp.simplify(commutator - (-lap(q) * F / 2 - dot(q, F))) == 0
    assert sp.simplify(lap(q * F) - (q * lap(F) + 2 * dot(q, F) + F * lam / r**2)) == 0
    # why lam = Z^2/2: with Kato's cusp, psi = psi0 (1 - Z r1) near a nucleus, the two terms of H'_A psi
    # that are singular like 1/r1^2 there, -(1/2)(Z/r1)^2 psi - (Z/4)(d psi/d r1)/r1^2, sum to
    # -(Z^2/4) psi0/r1^2, and [H, Q] psi starts with -(lam/2) psi0/r1^2
    Zs, rr, psi0 = sp.symbols("Z r psi0", positive=True)
    cusp = psi0 * (1 - Zs * rr)
    singular = -(Zs / rr) ** 2 * cusp / 2 - (Zs / 4) * sp.diff(cusp, rr) / rr**2
    assert sp.limit(singular * rr**2, rr, 0) == -Zs**2 * psi0 / 4
    assert sp.solve(sp.Eq(-lam / 2, -Zs**2 / 4), lam) == [Zs**2 / 2]


def test_run5_ea_prime_table():
    """The committed rows of E'_A (estimates): the table regenerates, and what NOTES.md 11b to 11e say
    follows from the rows."""
    import ea_prime_23S as e23

    D = Decimal
    data = e23.load()
    assert e23.table(data) == (W2 / "ea_prime_23S.txt").read_text()
    rows = {(r["rule"], r["omega"], r["quadrature_n"]): r for r in data["rows"]}
    # 11b: the plain sum falls with Omega, slowly, and lies far above the transformed one
    plain = [D(rows[("log", o, 8)]["EA_prime_plain"]) for o in (4, 6, 8)]
    assert plain[0] > plain[1] > plain[2] > D("-16") and plain[1] - plain[2] > D("0.3")
    # 0.99 at Omega = 10; 0.80 at Omega = 12, the row added in run 6 (NOTES.md 12a)
    assert all(D(r["EA_prime_plain"]) > D(r["EA_prime_transformed"]) + D("0.8") for r in data["rows"])
    # 11c: the transformed sum of the same bases agrees to a few 1e-4 from Omega = 6 on; its
    # second-order part is small; the three pieces add up
    t = {o: D(rows[("log", o, 8)]["EA_prime_transformed"]) for o in (4, 6, 8)}
    assert abs(t[8] - t[6]) < D("5e-4") and abs(t[6] - t[4]) < D("1e-2")
    for r in data["rows"]:
        total = D(r["smooth_second_order"]) - 2 * D(r["Q_f"]) + D(r["Q_g"])
        assert abs(total - D(r["EA_prime_transformed"])) < D("1e-9")
        assert D("-0.08") < D(r["smooth_second_order"]) < D("-0.07")
    # 11d: H5's rule does not converge for the logarithmic integrals (seen without any reference value,
    # against 4 <1/r1^2> of H5's own table); the rule with more panels at the nuclei does
    q11 = e23.q11_h5()
    sym = [D(rows[("symmetric", 4, n)]["EA_prime_transformed"]) for n in (6, 8, 10)]
    assert sym[1] - sym[0] < D("-2e-3") and sym[2] - sym[1] < D("-8e-4")
    for o in (6, 8):
        assert abs(D(rows[("symmetric", o, 6)]["Q_g"]) - 4 * q11[o]) > D("4e-3")
        assert abs(D(rows[("log", o, 8)]["Q_g"]) - 4 * q11[o]) < D("2e-5")
    log4 = [D(rows[("log", 4, n)]["EA_prime_transformed"]) for n in (6, 8, 10)]
    assert abs(log4[2] - log4[1]) < D("2e-5") < abs(log4[1] - log4[0]) < D("5e-4")
    # 11e: the rule applied to the rows, its checks on the rows it uses, and the value in the file
    e4 = D(json.loads((W2 / "eq_23S.json").read_text())["values"]["E4"])
    value, u, parts = e23.apply_rule(data)
    used = [rows[("log", parts["omega"], parts["n"])], rows[("log", parts["omega_prev"], parts["n"])]]
    used += [rows[("log", parts["omega_quadrature"], n)] for n in parts["orders"]]
    for r in used:
        assert abs(D(r["H_A_prime"]) - e4) < D("1e-4") and abs(r["psi_g"]) < 1e-6
    assert data["values"]["EA_prime"] == f"{value:.9f}" and D(data["u"]["EA_prime"]) == D(f"{u:.2e}")
    # run 6: u also holds the measured rounding term of the value's basis (1.2e-3 at Omega = 12 in
    # double precision); run 8: measured in the arithmetic of the value's row (long double from then on)
    assert u == 2 * abs(parts["step_basis"]) + 2 * abs(parts["step_quadrature"]) + parts["rounding"]
    assert parts["rounding"] == e23.rounding_term(parts["omega"], parts["arithmetic"]) and e23.rounding_term(6) == 0
    assert D("1e-5") < u < D("3e-3") and D("-17.20") < value < D("-17.18")


def test_run5_b_direction_with_the_larger_s_state():
    """NOTES.md 11a (convergence data, not a result): with Omega_S = 12 the step B 3 -> 4 is the same as
    with Omega_S = 8, and B 4 -> 5 is about a hundred times smaller, as the missing fraction of the
    spectator function (NOTES.md 10d: 1.35e-6, 1.25e-8) predicted before the run."""
    import family_steps as fs

    mpmath.mp.dps = 30
    rows, _ = fs.table()
    step = {(r["from"], r["to"]): r for r in rows}
    b34, b45 = step[("sp3_img7_s12", "sp3_img7_b4_s12")], step[("sp3_img7_b4_s12", "sp3_img7_b5_s12")]
    old = step[("sp3_img7", "sp3_img7_b4")]
    K, lo, hi = fs.RULE_K, "1.0e+4", "1.0e+6"
    assert all(abs(b34["step"][k] - old["step"][k]) < mpmath.mpf("1e-8") for k in (lo, K, hi))
    assert mpmath.mpf("5e-9") < b45["step"][lo] < b45["step"][K] < b45["step"][hi] < mpmath.mpf("2e-8")
    assert 80 < b34["step"][K] / b45["step"][K] < 130                 # eps(3)/eps(4) = 108
    assert (b34["n_p"], b45["n_p"]) == ((1250, 1456), (1456, 1663))
    assert b34["J_min_rel_growth"] is None                            # the smaller row's matrix was not kept
    assert b45["J_min_rel_growth"][0] > 0 and b45["J_min_rel_growth"][1] == 61
    for r in (b34, b45):
        assert all(c["p2_deficit"] > 0 and c["trace"] < 1e-30 for c in r["checks"].values())
    assert len(rows) == 9


def test_log_rule_is_h5_rule_with_more_panels():
    """ea_prime.log_rule with H5's own panel fractions returns symmetric_rule's points and weights; with
    its default fractions it only adds points (4% at order 4), all of them close to a nucleus."""
    import numpy as np

    import ea_prime as ea
    import quadrature as qd

    h5 = qd.symmetric_rule(4)
    same = ea.log_rule(4, fractions=(1e-3, 0.01, 0.05, 0.3, 0.7))
    assert all(np.array_equal(a, b) for a, b in zip(h5[:4], same))
    more = ea.log_rule(4)
    assert 1.03 < more[0].size / h5[0].size < 1.06
    # both rules integrate a smooth function alike: exp(-2 r1 - 2 r2) over both electrons' space gives pi^2
    f_old = float(np.sum(h5[3] * np.exp(-2 * h5[0] - 2 * h5[1])))
    f_new = float(np.sum(more[3] * np.exp(-2 * more[0] - 2 * more[1])))
    assert abs(f_new / f_old - 1) < 1e-6 and abs(f_new / mpmath.pi**2 - 1) < 1e-4
    assert min(more[0].min(), more[1].min()) < h5[0].min()


# ------------------------------------------------------------------------------------------------
# run 7: the m alpha^6 subtotal and total formed from the stored rows

def test_run7_e6_total_is_the_sum_of_the_stored_rows():
    """e6_total_23S.json holds what e6_total_23S.py makes of the stored rows today; the layout is the
    one of P06 Table II (subtotal = E_Q + E'_A + E_B + E_C + E_D + 4; total = subtotal + E_R1 + E_R2),
    and u is the linear sum."""
    import e6_total_23S as e6

    parts, subtotal, u_subtotal, total, u_total = e6.totals()
    stored = json.loads((W2 / "e6_total_23S.json").read_text())
    assert stored["values"]["E6_subtotal"] == f"{subtotal:.9f}" and stored["u"]["E6_subtotal"] == f"{u_subtotal:.2e}"
    assert stored["values"]["E6_total"] == f"{total:.9f}" and stored["u"]["E6_total"] == f"{u_total:.2e}"
    by_hand = sum(parts[k][0] for k in ("E_Q", "E'_A", "E_B", "E_C", "E_D")) + 4
    assert by_hand == subtotal and total == subtotal + parts["E_R1"][0] + parts["E_R2"][0]
    assert u_total == sum(u for _, u in parts.values()) and u_subtotal < u_total
    assert -fm.dirac_1s_coefficient(6).subs(fm.Z, 2) == 4
    mhz = Decimal(stored["MHz_per_unit"])
    assert abs(mhz - Decimal(str(sp.N(fm.mhz_per_unit(6), 20)))) < Decimal("1e-15")
    assert stored["values"]["E6_MHz"] == f"{total * mhz:.6f}" and stored["u"]["E6_MHz"] == f"{u_total * mhz:.2e}"
    # almost all of u is the E'_A row's (NOTES.md 12a): the other six terms together give less than 1e-6
    assert u_total - parts["E'_A"][1] < Decimal("1e-6")


# ------------------------------------------------------------------------------------------------
# run 8: the right-hand side of E'_A's second-order part in long double, and the amended rule

def test_run8_long_double_vectors_equal_the_double_precision_ones(monkeypatch):
    """ea_prime.vectors_regularized_ld is vectors_regularized with the basis functions and their sums
    in long double: on a few thousand points of log_rule the two give the same vectors and the same
    integrals, to the rounding of double precision (Omega = 4)."""
    import numpy as np

    import ea_prime as ea
    from states import solve_state

    st = solve_state("2^3S", 4)
    full = ea.log_rule(4)
    pick = slice(0, None, max(1, full[0].size // 4000))
    monkeypatch.setattr(ea, "log_rule", lambda n: tuple(a[pick] for a in full))
    b, gv, sums = ea.vectors_regularized(st, st.energy.mid(), n=4, rule="log")
    b_ld, gv_ld, sums_ld = ea.vectors_regularized_ld(st, st.energy.mid(), n=4, rule="log", chunk=97)
    assert b_ld.dtype == np.longdouble and gv_ld.dtype == np.longdouble and b_ld.shape == b.shape == (48,)
    assert float(np.max(np.abs(b_ld - b)) / np.max(np.abs(b))) < 1e-12
    assert float(np.max(np.abs(gv_ld - gv)) / np.max(np.abs(gv))) < 1e-12
    assert float(np.max(np.abs(b))) > 0 and float(np.max(np.abs(gv))) > 0
    for key, value in sums.items():
        assert sums_ld[key] == pytest.approx(float(value), rel=1e-11, abs=1e-14), key


def test_run8_long_double_goes_into_arb_exactly():
    """ea_prime.to_arb: a long double becomes the exact sum of two doubles (no digits lost on the way
    into the 512-bit solve); floats and arbs pass through unchanged."""
    import flint
    import numpy as np

    import ea_prime as ea

    old = flint.ctx.prec
    flint.ctx.prec = 512
    try:
        v = np.longdouble(1) / np.longdouble(3)
        hi = float(v)
        lo = float(v - np.longdouble(hi))
        a = ea.to_arb(v)
        assert a.is_exact() and (a - flint.arb(hi) - flint.arb(lo)).is_zero()
        if np.finfo(np.longdouble).nmant > 52:               # x86-64: 63; where long double is double, lo = 0
            assert lo != 0 and Fraction(hi) + Fraction(lo) != Fraction(hi)
        f = ea.to_arb(0.1)
        assert f.is_exact() and (f - flint.arb(0.1)).is_zero()
        assert ea.to_arb(a) is a
    finally:
        flint.ctx.prec = old


def test_run8_rule_uses_a_long_double_row_only_if_it_passes_the_guard(monkeypatch):
    """ea_prime_23S (rule amended in run 8, before the rows): a long-double row replaces the
    double-precision row of the same Omega and order only if its rounding test exists and is at most
    1e-6; otherwise the rule gives what it gave without the row (run 6's value and u)."""
    import ea_prime_23S as e23

    D = Decimal
    stored = e23.load()
    data = {"rows": [dict(r) for r in stored["rows"] if r.get("arithmetic", "double") == "double"], "plain_rows": []}
    before = e23.apply_rule(data)
    assert (f"{before[0]:.6f}", f"{before[1]:.1e}") == ("-17.190130", "2.0e-3")       # run 6 (NOTES.md 12a)
    old_row = [r for r in data["rows"] if (r["omega"], r["quadrature_n"], r["rule"]) == (12, 8, "log")][0]
    data["rows"].append(dict(old_row, arithmetic="longdouble", EA_prime_transformed="-17.000000000000"))
    original = e23.rounding_term
    for term, used in ((None, False), (D("2e-6"), False), (D("1e-6"), True), (D("1e-9"), True)):
        monkeypatch.setattr(e23, "rounding_term",
                            lambda omega, arithmetic="double", term=term: original(omega) if arithmetic == "double" else term)
        value, u, parts = e23.apply_rule(data)
        if used:
            assert value == D("-17.000000000000") and parts["arithmetic"] == "longdouble" and parts["rounding"] == term
            assert u == 2 * abs(parts["step_basis"]) + 2 * abs(parts["step_quadrature"]) + term
        else:
            assert (value, u) == before[:2] and parts["arithmetic"] == "double"
    assert e23.GUARD == D("1e-6")


def test_run8_stored_rows_of_the_repair_and_of_the_two_term_sum():
    """What NOTES.md section 14 says about the stored rows of run 8 (estimates)."""
    import e6_total_23S as e6
    import ea_prime_23S as e23
    import ea_prime_ee_23S as ee

    D = Decimal
    one = e23.load()
    assert e23.table(one) == (W2 / "ea_prime_23S.txt").read_text()
    rows = {(r["omega"], r["quadrature_n"], r.get("arithmetic", "double")): r for r in one["rows"] if r["rule"] == "log"}
    second = lambda key: D(rows[key]["smooth_second_order"])
    # 14a: in long double the two summation orders at Omega = 12 agree to 1e-9 (double: 1.2e-3), far inside the guard
    assert e23.rounding_term(12, "longdouble") < D("1e-9") < e23.GUARD < D("1e-3") < e23.rounding_term(12)
    # the double-precision row of Omega = 10 was sound (2e-7), the one of Omega = 12 was not (above 1e-4)
    assert abs(second((10, 8, "longdouble")) - second((10, 8, "double"))) < D("2e-7")
    assert abs(second((12, 8, "longdouble")) - second((12, 8, "double"))) > D("1e-4")
    # the repaired second-order part falls with Omega, by less at each step
    steps = [second((b, 8, "longdouble" if b >= 10 else "double")) - second((a, 8, "longdouble" if a >= 10 else "double"))
             for a, b in ((6, 8), (8, 10), (10, 12))]
    assert all(s < 0 for s in steps) and abs(steps[0]) > abs(steps[1]) > abs(steps[2]) > D("1e-5")
    # the rule now uses the long-double rows
    value, u, parts = e23.apply_rule(one)
    assert parts["arithmetic"] == "longdouble" and parts["omega"] == 12 and parts["rounding"] == e23.rounding_term(12, "longdouble")
    assert one["values"]["EA_prime"] == f"{value:.9f}" and one["u"]["EA_prime"] == f"{u:.2e}"

    # 14c: the sum with two terms taken out
    two = ee.load()
    assert ee.table(two) == (W2 / "ea_prime_ee_23S.txt").read_text()
    r2 = {(r["omega"], r["quadrature_n"]): r for r in two["rows"]}
    assert set(r2) == {(4, 8), (6, 8), (8, 8), (10, 8), (6, 10)}                # the rows fixed in advance
    assert all(r["mu"] == -0.25 and r["arithmetic"] == "longdouble" for r in two["rows"])
    s2 = [D(r2[(o, 8)]["smooth_second_order"]) for o in (4, 6, 8, 10)]
    assert all(a > b for a, b in zip(s2, s2[1:]))                                  # Hylleraas: it falls
    # its steps are about half the steps of the sum with one term at the same bases: twice as fast,
    # not the factor of a hundred that E_B and E_D gained (NOTES.md 14d; 14e names what is left)
    for mine, theirs in ((s2[2] - s2[1], steps[0]), (s2[3] - s2[2], steps[1])):
        assert abs(theirs) / 3 < abs(mine) < abs(theirs) / 2
    # in every basis the two-term sum lies below the one-term sum (both lie above the exact value)
    for o in (4, 6, 8, 10):
        assert D(r2[(o, 8)]["EA_prime_transformed"]) < D(rows[(o, 8, "longdouble" if o >= 10 else "double")]["EA_prime_transformed"])
    # the check without a reference value: <(Q - <Q>) g> against <|grad Q|^2>/2, to the order-8 quadrature error
    assert all(abs(D(r["Q_g"]) - D(r["Q_g_check"])) < D("3e-5") for r in two["rows"] if r["omega"] >= 6)
    assert all(abs(r["psi_g"]) < 1e-6 for r in two["rows"])
    value2, u2, parts2 = ee.apply_rule(two)
    assert all(parts2["checks"].values()) and parts2["omega"] == 10 and parts2["rounding"] <= ee.GUARD
    assert two["values"]["EA_prime"] == f"{value2:.9f}" and two["u"]["EA_prime"] == f"{u2:.2e}"
    # it is the less sharp of the two (its u is twice a basis step from Omega = 8, the other's from Omega = 10),
    # and the two values differ by less than either u
    assert u < u2 < 3 * u and abs(value2 - value) < u
    # the two-term value was the project's E'_A row from run 8 (decided before its rows existed) until run 10,
    # when the three-term sum gave a value with a smaller u (the criterion of run 9; tests/test_w2_ea_third.py)
    assert e6.ea_prime_source() in ("ea_prime_ee_23S.json", "ea_prime_third_23S.json")
