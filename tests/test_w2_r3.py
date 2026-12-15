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
    # run 1 left two rows open (ln k0 and m alpha^5); run 2 filled them and added E^(4) and E_Q
    assert committed.count("not computed yet") == 0
    assert committed.count(" agree ") == 6 and "disagree" not in committed and "inconclusive" not in committed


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
