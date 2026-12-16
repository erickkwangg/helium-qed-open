"""Tests for task R3 (W2), run 12: the recoil rows that need the wave function only
(helium/w2/recoil_e5.py, the recoil formulas of helium/w2/w2_formulas.py; NOTES.md section 18).
All physics numbers are estimates.
"""
import json
import math
import pathlib
import sys
from fractions import Fraction

import flint
import mpmath
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

import recoil_e5 as rc  # noqa: E402
import w2_formulas as fm  # noqa: E402
from solver import Primitive, build_matrices  # noqa: E402
from states import TripletState  # noqa: E402


# ------------------------------------------------------------------------------------------------
# the formula

def test_recoil_formula_reproduces_hydrogen():
    """PPY17's delta_M H^(5), read as E^(5,1) = 2 <H^(5) G' delta_M H> + <delta_M H^(5)>, gives for
    hydrogen-like 1s exactly the reduced-mass derivative of the leading shift plus the Salpeter
    recoil correction (Eides, Grotch and Shelyuto, arXiv:hep-ph/0002158), for every Z, alpha and
    ln k0(1s)."""
    b = sp.symbols("b", real=True)
    assert fm.recoil_check_hydrogen_1s(b) == 0
    values = fm.hydrogenic_1s_recoil_inputs()
    Z = fm.Z
    assert sp.simplify(values[fm.D] - Z**3 / sp.pi) == 0
    assert sp.simplify(values[fm.dD] + 3 * Z**3 / sp.pi) == 0
    assert values[fm.dlnk0] == -1 and values[fm.dR3] == 0
    assert sp.simplify(sp.expand_log(values[fm.RN3] + 4 * Z**3 * sp.log(2 * Z), force=True)) == 0
    # a wrong constant is caught: 62/3 -> 61/3 leaves Z^5/(9 pi)
    wrong = fm.e5_recoil_hydrogenic_1s(b) - Z**2 / 9 * values[fm.D]
    right = fm.e5_recoil_hydrogenic_1s(b)
    assert sp.simplify(wrong - right + Z**5 / (9 * sp.pi)) == 0


def test_nuclear_araki_sucher_of_1s_by_its_definition():
    """The by-parts form used for hydrogen-like 1s against the cutoff definition (PPY17 lines 298
    to 306 with r -> r1): int_{r > eps} rho/r dr + rho(0)(gamma + ln eps), rho = 4 Z^3 exp(-2 Z r)."""
    mpmath.mp.dps = 30
    for z in (1, 2):
        closed = float(fm.hydrogenic_1s_recoil_inputs()[fm.RN3].subs(fm.Z, z))
        eps = mpmath.mpf(10) ** -12
        cutoff = 4 * z**3 * (mpmath.e1(2 * z * eps) + mpmath.euler + mpmath.log(eps))
        assert abs(cutoff - closed) < 1e-9
        assert abs(closed + 4 * z**3 * math.log(2 * z)) < 1e-12


def test_recoil_formula_structure():
    """The pieces of E^(5,1): the delta_M ln k0 term is the ln k0 derivative of H^(5); the
    second-order part is H^(5) with the changed expectation values; the hydrogen-like m/M series."""
    e51 = fm.e5_recoil_triplet()
    assert sp.simplify(sp.diff(e51, fm.dlnk0) - sp.diff(fm.e5_triplet(), fm.lnk0)) == 0
    assert sp.simplify(sp.diff(e51, fm.dD) - sp.diff(fm.e5_triplet(), fm.D)) == 0
    assert sp.simplify(sp.diff(e51, fm.dR3) - sp.diff(fm.e5_triplet(), fm.R3)) == 0
    assert sp.simplify(sp.diff(e51, fm.RN3) + sp.Rational(7, 6) * fm.Z**2 / sp.pi) == 0
    assert [fm.nonrelativistic_recoil_hydrogenic(k) for k in (1, 2, 3)] == [fm.Z**2 / 2, -fm.Z**2 / 2, fm.Z**2 / 2]
    assert fm.MASS_RATIO == sp.Rational("7294.29954142")


# ------------------------------------------------------------------------------------------------
# the numerics

def test_five_point_formulas_are_exact_on_a_quartic():
    h = Fraction(1, 7)
    f = lambda x: 5 + 2 * x + 3 * x**2 + 4 * x**3 + 9 * x**4      # noqa: E731
    d = rc.five_point([f(k * h) for k in (-2, -1, 0, 1, 2)], h)
    assert d["d1"] == 2 and d["d2"] == 6 and d["d3"] == 24
    assert d["d1_three"] == 2 + 4 * h**2          # the three-point formula's own error, h^2 f'''/6


def _made_up_state():
    """An antisymmetrized state without r12: sum x_f [r1^a r2^b exp(-al r1 - be r2) - (1 <-> 2)]."""
    q = flint.fmpq
    basis = [Primitive(0, 0, 0, q(2), q(3, 5)), Primitive(1, 0, 0, q(5, 2), q(1)), Primitive(0, 2, 0, q(3), q(7, 5))]
    x = flint.arb_mat([[1], [flint.arb("-0.4")], [flint.arb("0.25")]])
    _, S = build_matrices(basis, 2, triplet=True)
    return TripletState("made up", "S", basis, x, S=S, prec=128)


def _analytic_nuclear_araki_sucher(state):
    """<P(1/r1^3)> of a state without r12, term by term: the density of r1 is a sum of
    r^n exp(-L r); its regularized integral of 1/r is (n - 1)!/L^n for n >= 1 and -ln L for n = 0."""
    mpmath.mp.dps = 30
    terms = []
    for c, f in zip(state.x, state.basis):
        assert f.c == 0
        c = mpmath.mpf(float(c.mid()))
        al, be = (mpmath.mpf(int(v.p)) / int(v.q) for v in (f.alpha, f.beta))
        terms += [(c, f.a, f.b, al, be), (-c, f.b, f.a, be, al)]
    moment = lambda n, lam: mpmath.factorial(n) / lam ** (n + 1)      # noqa: E731
    num = den = mpmath.mpf(0)
    for c1, p1, q1, a1, b1 in terms:
        for c2, p2, q2, a2, b2 in terms:
            n, lam = p1 + p2, a1 + a2
            other = moment(q1 + q2 + 2, b1 + b2)
            reg = mpmath.factorial(n - 1) / lam**n if n >= 1 else -mpmath.log(lam)
            num += c1 * c2 * reg * other
            den += c1 * c2 * moment(n + 2, lam) * other
    return float(num / den)


def test_nuclear_araki_sucher_against_a_closed_form():
    """The new operator on a made-up state without r12, where the answer is a finite sum: the
    triangle rule with the sides' roles exchanged, and its regularization, converge to it.
    Measured in run 12 (relative error): -2.1e-4 at order 4, -7.9e-7 at order 6, -1.4e-9 at order 8;
    the quadrature norm is off by -3.4e-5, -1.3e-7, -2.1e-10 at the same orders."""
    st = _made_up_state()
    exact = _analytic_nuclear_araki_sucher(st)
    assert abs(exact + 41.01800994563973) < 1e-12
    exact_norm = 2 * math.pi**2 * float(st.s.mid())
    coarse, fine = rc.nuclear_araki_sucher(st, 4), rc.nuclear_araki_sucher(st, 6)
    assert 1e-4 < abs(coarse["value"] / exact - 1) < 4e-4
    assert abs(fine["value"] / exact - 1) < 2e-6
    assert abs(fine["norm"] / exact_norm - 1) < 1e-6
    # the plain rule on the same state: its norm, and the same <1/r1> as the shell density gives
    sums = rc.density_sums(st, 6)
    assert abs(sums["norm"] / exact_norm - 1) < 1e-6
    assert abs(fine["Q53"] / sums["Q53"] - 1) < 1e-6


def test_small_row_checks_itself():
    """A tiny basis that means nothing: the exact overlap matrices of the two builders agree (or
    matrices() raises), Hellmann-Feynman holds to the five-point formula's own error, and E' is
    half the exact <P^2>."""
    row = rc.compute_row(2, order=4, order_low=3, log=lambda *a, **k: None)
    assert row["N"] == 13
    assert abs(row["checks"]["hellmann_feynman"]) < 1e-12
    assert abs(float(row["E_d1"]) - float(row["P2_exact"]) / 2) < 1e-12
    assert abs(float(row["E_d1"]) - float(row["E_d1_three"])) < 1e-6       # h^2 E'''/6
    # the three scaling deviations change sign with t (a first-order defect of the basis)
    s = row["checks"]["scaling"]
    for key in ("E", "Q1", "Q9"):
        assert s["plus"][key] * s["minus"][key] < 0


def test_rule_gives_no_value_without_its_rows_or_with_a_failed_check():
    good = {"hellmann_feynman": 1e-15, "norm": 1e-12, "Q53": 1e-12, "shell_norm": 1e-12, "shell_Q53": 1e-12,
            "scaling_derivative_error": {"E": 1e-9, "Q1": 1e-8, "Q9": 1e-7}}

    def row(omega, shift, checks=good):
        return {"omega": omega, "N": 1, "E_d1": f"{2 + shift + 1e-12:.15f}", "E_d1_three": str(2 + shift + 1e-9),
                "P2_exact": f"{4 + 2 * shift:.15f}",
                "E_d2": str(-4 + shift), "E_d3": str(14 + shift), "Q1": str(16 + shift), "Q1_d1": str(-49 + shift),
                "Q1_d1_three": str(-49 + shift + 1e-7), "Q9": 0.03 + shift, "Q9_low": 0.03 + shift + 1e-10,
                "Q9_d1": -0.12 + shift, "Q9_d1_low": -0.12 + shift + 1e-9, "RN1": -23 + shift,
                "RN1_low": -23 + shift + 1e-8, "checks": checks}

    assert rc.apply_rule({8: row(8, 0), 10: row(10, 0)})[0] is None
    bad = dict(good, norm=3e-8)
    assert rc.apply_rule({10: row(10, 0), 12: row(12, 1e-6, bad)})[0] is None
    q, u, note = rc.apply_rule({8: row(8, 1e-3), 10: row(10, 0), 12: row(12, 1e-6)})
    assert note == "the row of Omega = 12" and abs(float(q["E21"]) - 2.000001) < 1e-12
    # E^(2,1) is <P^2>/2; its u is twice the step plus the Hellmann-Feynman difference (the amendment
    # of run 12), and not the three-point formula's error (1e-9 in these made-up rows)
    assert abs(float(u["E21"]) - (2e-6 + 1e-12)) < 1e-14
    assert abs(float(u["RN1"]) - (2e-6 + 1e-8)) < 1e-12
    # Q1': twice the step, the five-point term, and the scaling term times Q1
    assert abs(float(u["dQ1"]) - (2e-6 + 1e-7 + 1e-8 * 16.000001)) < 1e-11


# ------------------------------------------------------------------------------------------------
# the stored rows and what the rule makes of them (run 12)

def _stored():
    data = json.loads((W2 / "recoil_e5_23S.json").read_text())
    return data, {r["omega"]: r for r in data["rows"]}


def test_stored_rows_pass_their_checks_and_the_rule_gives_the_stored_values():
    data, rows = _stored()
    assert sorted(rows) == [8, 10, 12] and [rows[o]["N"] for o in (8, 10, 12)] == [235, 411, 658]
    for r in rows.values():
        assert (r["h"], r["t"], r["order"], r["order_low"]) == ("1/10000", "1/1000", 14, 10)
        assert rc.checks_hold(r)
        # each row file is the row in the assembled file
        assert json.loads((W2 / "recoil_rows" / f"o{r['omega']}.json").read_text()) == r
        c = r["checks"]
        assert abs(c["hellmann_feynman"]) < 1e-14
        assert max(abs(c[k]) for k in ("norm", "Q53", "shell_norm", "shell_Q53")) < 1e-12
    q, u, note = rc.apply_rule(rows)
    assert note == data["rule_outcome"] == "the row of Omega = 12"
    for key in ("E21", "E22", "E23", "Q1", "dQ1", "Q9", "dQ9", "RN1"):
        assert abs(float(q[key]) - float(data["values"][key])) <= 1e-13 * abs(float(q[key]))
        assert abs(float(u[key]) - float(data["u"][key])) <= 5e-3 * float(u[key])
    # the scaling law holds better with every basis: the error of a derivative, relative to the quantity
    for key in ("E", "Q1", "Q9"):
        errs = [rows[o]["checks"]["scaling_derivative_error"][key] for o in (8, 10, 12)]
        assert errs[0] > errs[1] > errs[2] or errs[2] < 1e-9
    # the exact scaling part is most of each derivative: Q1' = -3 Q1 + (mass polarization)
    assert abs(float(data["values"]["dQ1"]) + 3 * float(data["values"]["Q1"])) < 0.05
    assert abs(float(data["values"]["dQ9"]) + 3 * float(data["values"]["Q9"])) < 0.01

    # the stored values (run 12), and what is NOT stored: no value of the m alpha^5 recoil row
    v, e = data["values"], data["e5_recoil"]
    assert v["E21"].startswith("2.1826715089428") and v["E22"].startswith("-2.2476101415")
    assert v["E23"].startswith("2.37481978") and v["dQ1"].startswith("-49.748907")
    assert v["dQ9"].startswith("-0.1213547558") and v["RN1"].startswith("-23.0225351")
    assert v["E21_MHz"].startswith("164775.35413") and v["E22_MHz"].startswith("-30.620076")
    assert v["E23_MHz"].startswith("0.00635443")
    assert e["c0_MHz"].startswith("-0.78791855") and e["c1_MHz"].startswith("-2.46835087")
    assert float(e["u_c0_MHz"]) < 2e-4
    assert not any(k.startswith("E51") for k in v) and "not computed" in e["what"]
    # c1 is -(4 Z/3) D: the coefficient of ln k0 in the infinite-mass row, by construction
    assert abs(float(e["c1"]) + 4 * 2 / 3 * float(v["Q1"]) / (2 * math.pi)) < 1e-12


def test_formula_check_is_labelled_and_regenerates(capsys):
    """The formula check of the m alpha^5 recoil row uses a PUBLISHED Bethe-logarithm coefficient
    (K19 Table 2); its output says so and is not a row of the comparison table."""
    import compare_w2 as cw
    import recoil_e5_formula_check as fc

    committed = (W2 / "recoil_e5_formula_check_output.txt").read_text()
    try:
        fc.main()
        assert (W2 / "recoil_e5_formula_check_output.txt").read_text() == committed
    finally:
        (W2 / "recoil_e5_formula_check_output.txt").write_text(committed)
    capsys.readouterr()
    assert "NOT the gate comparison" in committed and "K19" in committed
    assert str(fc.K19_A1_23S) == "0.004785558"
    # the comparison table lists the m alpha^6 recoil row as not computed. Until run 13 the m alpha^5
    # recoil row was listed so too; it now has a value, from this project's own y (NOTES.md 19d),
    # and the formula check above, with K19's printed y, is still not a row of the table
    table = (W2 / "compare_w2_output.txt").read_text()
    # run 20: the m alpha^6 recoil row has a value (the seven parts together; NOTES.md 26g)
    line = [ln for ln in table.splitlines() if ln.startswith("E^(6), (m/M)^1")]
    assert len(line) == 1 and "not computed yet" not in line[0]
    line = [ln for ln in table.splitlines() if ln.startswith("E^(5), (m/M)^1")]
    assert len(line) == 1 and "not computed yet" not in line[0]
    assert (W2 / "e5_recoil_23S.json").exists() and (W2 / "e6_recoil_23S.json").exists()
    # run 13 added one row after these five: E_vii, a part of the m alpha^6 recoil correction;
    # run 15 one more: E_v, another of its seven parts; run 16 one more: E_vi, and the m alpha^4
    # recoil row before the m alpha^5 one; run 17 one more: E_iv; run 18 two more: E_ii and E_iii;
    # run 20 one more: E_i, the last of the seven parts
    assert [r[0] for r in cw.ROWS[-13:]] == ["E^(2), (m/M)^1", "E^(2), (m/M)^2", "E^(2), (m/M)^3", "E^(4), (m/M)^1",
                                            "E^(5), (m/M)^1", "E^(6), (m/M)^1", "E_vii of E^(6,1)",
                                            "E_v of E^(6,1)", "E_vi of E^(6,1)", "E_iv of E^(6,1)",
                                            "E_ii of E^(6,1)", "E_iii of E^(6,1)", "E_i of E^(6,1)"]


# ------------------------------------------------------------------------------------------------
# the kinetic-scale option of the Bethe-logarithm driver (run 12; NOTES.md 18h)

def test_kinetic_scale_is_an_exact_rescaling_of_the_basis():
    """H = s T + V in a basis whose exponents are all divided by s is the unscaled problem with every
    length multiplied by s: E -> E/s, D -> D/s^3 and ln k0 -> ln k0 - ln s, to the arithmetic's
    precision, in any basis however small. This tests the option, not the atom."""
    import run_bethe_log as rb
    from pstate import pstate_set

    def run(scale, **kwargs):
        s = Fraction(scale)
        s_sets = [(Fraction(5, 2) / s, Fraction(4, 5) / s), (Fraction(4) / s, Fraction(4) / s)]
        p_basis = []
        for al, be in ((Fraction(3, 5), Fraction(2)), (Fraction(2), Fraction(3, 5)),
                       (Fraction(8), Fraction(4, 5)), (Fraction(32), Fraction(4, 5))):
            p_basis += pstate_set(2, al / s, be / s)
        return rb.bethe_logarithm(s_sets, 3, p_basis, prec=256, solver="lanczos", log=lambda *a, **k: None, **kwargs)

    plain = run(1)
    assert run(1, kinetic_scale=1) == plain                  # the default changes nothing
    scaled = run(2, kinetic_scale=2)
    assert abs(float(scaled["E0"]) * 2 - float(plain["E0"])) < 1e-13
    assert abs(float(scaled["D"]) * 8 - float(plain["D"])) < 1e-11
    assert abs(float(scaled["lnk0"]) - float(plain["lnk0"]) + math.log(2)) < 1e-12
    # without rescaling the basis the same option gives a different, basis-limited answer
    unscaled = run(1, kinetic_scale=2)
    assert abs(float(unscaled["lnk0"]) - float(plain["lnk0"]) + math.log(2)) > 1e-6


def test_stored_scaling_test_of_the_bethe_logarithm():
    """bethe_scaling_test.json: the derived fields follow from the stored ln k0 values, and the file
    says that it is convergence data. Its numbers are a finding (NOTES.md 18h), not a requirement:
    nothing here asks the errors to be small."""
    stored = json.loads((W2 / "bethe_scaling_test.json").read_text())
    assert "Convergence data, no value" in stored["label"]
    assert len(stored["rows"]) >= 2
    with mpmath.workdps(30):
        for row in stored["rows"]:
            t = mpmath.mpf(row["t"])
            l0, lp, lm = (mpmath.mpf(row["lnk0"][tag]) for tag in ("0", "p", "m"))
            derivative = (lp - lm) / (2 * t)
            error = mpmath.mpf(row["lnk0_derivative_error"])
            assert abs(derivative - mpmath.mpf(row["lnk0_derivative"])) < mpmath.mpf(10) ** -10
            dev_p, dev_m = lp - l0 + mpmath.log(1 + t), lm - l0 + mpmath.log(1 - t)
            assert abs(abs(dev_p - dev_m) / (2 * t) - error) < error / 1000
            assert abs(abs(derivative + 1) - error) < mpmath.mpf(10) ** -5      # the exact derivative is -1
