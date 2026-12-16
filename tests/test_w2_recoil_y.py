"""Task R3 (W2), run 13: the exact matrix of p1.p2, the driver's option for it, and the rule for y.

Estimates throughout; the matrix elements are exact rationals. See helium/w2/mass_polarization.py,
helium/w2/recoil_y.py and helium/w2/NOTES.md section 19.
"""

import itertools
import json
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

import mass_polarization as mp  # noqa: E402
import recoil_y  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pstate import _PElements, build_components_p, kinetic_terms, pstate_set  # noqa: E402
from response import _P2Elements  # noqa: E402
from solver import Primitive, _Elements  # noqa: E402

PRIMS = [Primitive(a, b, c, to_fmpq(al), to_fmpq(be)) for (a, b, c, al, be) in
         [(0, 0, 0, 2, Fraction(3, 5)), (1, 0, 1, Fraction(1, 2), 2), (2, 1, 2, 3, Fraction(4, 5)),
          (0, 2, 3, Fraction(5, 2), 1), (1, 1, 1, 1, 1)]]


def test_the_two_forms_of_the_kernel_give_the_same_element():
    """int grad1 F . grad2 G = int grad2 F . grad1 G, exactly, with every power of r12 up to 3:
    an error in a term with r12 would break it (grad1 r12 = -grad2 r12)."""
    el = _PElements(6)
    forms = [mp.P1P2Elements(el, form) for form in ("12", "21", "sym")]
    seen_nonzero = 0
    for f, g in itertools.product(PRIMS, PRIMS):
        for kind in ("direct", "exchange"):
            v12, v21, vs = (e.pair(f, g, kind) for e in forms)
            assert v12 == v21 == vs
            seen_nonzero += v12 != 0
    assert seen_nonzero > 40


def test_the_scalar_kernel_equals_p2_half_minus_t():
    """The same SymPy route, without the factor z, against two older codes: run 3's kernel of
    P^2 = (p1 + p2)^2 and the solver's hand-typed kinetic kernel. p1.p2 = P^2/2 - T, exactly."""
    el, solver_el, p2_el = _PElements(6), _Elements(6), _P2Elements(24)
    nonzero = 0
    for f, g in itertools.product(PRIMS, PRIMS):
        _, twice_p2 = p2_el.pair(f, g)            # 2 <(grad1 + grad2) f . (grad1 + grad2) g>
        _, kinetic, _, _ = solver_el.pair(f, g)
        reference = twice_p2 / 4 - kinetic
        nonzero += reference != 0                 # it vanishes for a pair without r12 (the angle averages out)
        for form in ("sym", "12", "21"):
            assert mp.scalar_pair(el, f, g, form) == reference
    assert nonzero == 24


def _radial(expr, r):
    return sp.integrate(sp.expand(expr), (r, 0, sp.oo))


def test_elements_without_r12_against_one_electron_integrals():
    """F = z1 f(r1) g(r2), G = z2 u(r1) v(r2): <F|p1.p2|G> = sum_i <d_i(z f)|u> <g|d_i(z v)>, and only
    i = z survives: (4 pi)^2 X(f, u) X(v, g) with X(f, u) = int r^2 (f + r f'/3) u dr. The direct
    element (G = z1 u v) vanishes by parity. The normalization is taken from the direct overlap,
    (4 pi)^2/3 int r^4 f u dr int r^2 g v dr."""
    r = sp.symbols("r", positive=True)
    el = _PElements(6)
    me = mp.P1P2Elements(el)
    cases = [((1, 2, 2, Fraction(3, 5)), (2, 0, Fraction(1, 2), 3)), ((0, 0, 4, Fraction(4, 5)), (3, 1, 1, 2)),
             ((2, 1, Fraction(5, 2), 1), (0, 3, 2, Fraction(7, 3)))]
    for (a, b, al, be), (ap, bp, alp, bep) in cases:
        F, G = Primitive(a, b, 0, to_fmpq(al), to_fmpq(be)), Primitive(ap, bp, 0, to_fmpq(alp), to_fmpq(bep))
        f, g = r**a * sp.exp(-sp.Rational(al) * r), r**b * sp.exp(-sp.Rational(be) * r)
        u, v = r**ap * sp.exp(-sp.Rational(alp) * r), r**bp * sp.exp(-sp.Rational(bep) * r)
        x_fu = _radial(r**2 * (f + r * sp.diff(f, r) / 3) * u, r)
        x_vg = _radial(r**2 * (v + r * sp.diff(v, r) / 3) * g, r)
        overlap = _radial(r**4 * f * u, r) * _radial(r**2 * g * v, r) / 3
        expected = sp.nsimplify(x_fu * x_vg / overlap)
        code_overlap = el.pair(F, G, "direct")[0]
        ratio = me.pair(F, G, "exchange") / code_overlap
        assert sp.Rational(int(ratio.p), int(ratio.q)) == expected and expected != 0
        assert me.pair(F, G, "direct") == 0


def test_the_kernel_needs_no_larger_integral_table_than_the_tests_reach():
    """Powers of the kernel: an index beyond the table raises (integrals.IntegralTable), so a too
    small table cannot give a wrong number; this pins the range the kernel asks for."""
    powers = {(p, q, s) for kind in ("direct", "exchange") for _, p, q, s in mp.p1p2_terms(kind)}
    assert max(max(t) for t in powers) == 4 and min(min(t) for t in powers) == -2
    assert max(max(p, q, s) for kind in ("direct", "exchange") for _, p, q, s in kinetic_terms(kind)) == 4


def test_components_p_keeps_the_four_matrices_and_adds_a_symmetric_fifth():
    basis = pstate_set(2, Fraction(3, 5), 2) + pstate_set(1, 2, Fraction(3, 5))
    S, T, V, W, M = mp.components_p(basis)
    S0, T0, V0, W0 = build_components_p(basis)
    assert (S, T, V, W) == (S0, T0, V0, W0)
    assert M == M.transpose() and M != 0 * M
    assert mp.components_p(basis, workers=2) == (S, T, V, W, M)


def test_the_driver_option_follows_hellmann_feynman_and_leaves_the_default_alone():
    """Tiny basis. dE0/dkappa at kappa = 0 is <p1.p2> of the unperturbed vector (exact matrix), and
    the run without the option returns the same numbers as before the option existed."""
    import run_bethe_log as rb
    from rayleigh import build_components

    sets, omega_s = [(Fraction(5, 2), Fraction(4, 5)), (4, 4)], 3
    p_basis = rb.helium_basis_product(3, 4, 2, 2, 0, 2, 1, 0, common="1/2")
    quiet = lambda *a, **k: None  # noqa: E731
    kappa = Fraction(1, 1000)
    runs = {k: rb.bethe_logarithm(sets, omega_s, p_basis, prec=256, solver="lanczos", log=quiet, mass_polarization=k)
            for k in (kappa, -kappa, 0)}
    plain = rb.bethe_logarithm(sets, omega_s, p_basis, prec=256, solver="lanczos", log=quiet)
    assert plain == runs[0]
    s_basis, x, norm, _ = rb.solve_s_state(sets, omega_s, 2, True, Fraction(-2175, 1000), 256)
    M = mp.matrix_s(s_basis, build_components(s_basis, triplet=True))
    flint.ctx.prec = 256
    try:
        xa = flint.arb_mat([[v] for v in x])
        expectation = float(((xa.transpose() * flint.arb_mat(M) * xa)[0, 0] / norm).mid())
    finally:
        flint.ctx.prec = 53
    slope = (mpmath.mpf(runs[kappa]["E0"]) - mpmath.mpf(runs[-kappa]["E0"])) / (2 * mpmath.mpf(1) / 1000)
    assert abs(float(slope) - expectation) < 1e-7 and 0.002 < expectation < 0.02
    assert runs[kappa]["lnk0"] != runs[-kappa]["lnk0"]


def _pair(d_lnk0, d_D="0.0546136", check=1e-40, error=None):
    out = {"d_lnk0": d_lnk0, "d_D": d_D, "solver_checks_max": check}
    if error is not None:
        out["d_lnk0_error"] = error
    return out


def _made_up(**changes):
    pairs = {"r14": _pair("0.004700"), "r18": _pair("0.004780"), "r22": _pair("0.004786"), "c14": _pair("0.004701"),
             "x14": _pair("0.004698"), "s14": _pair("0.0047005"), "k14": _pair("0.0047003"), "t22": None}
    pairs.update(changes)
    return pairs


def test_the_rule_on_made_up_pairs():
    outcome, value, details = recoil_y.apply_rule(_made_up(), "0.0273068", "1.2e-4")
    assert outcome == "the value of r22" and value["y"] == mpmath.mpf("0.004786")
    expected_u = 2 * 6e-6 + 2 * 1e-6 + 2 * 2e-6 + 2 * 5e-7 + 3e-7 + 1.2e-4
    assert abs(float(value["u_y"]) - expected_u) < 1e-12
    assert details["scaling_source"].startswith("c18")
    # the optional scaling pair replaces the stored 18-rung term
    _, value, details = recoil_y.apply_rule(_made_up(t22=_pair("-0.99999", error="1.0e-5")), "0.0273068", "1.2e-4")
    assert abs(float(value["u_y"]) - (expected_u - 1.2e-4 + 1.0e-5)) < 1e-12 and details["scaling_source"].startswith("t22")


def test_the_rule_gives_no_value_when_a_guard_fails():
    for changes, word in (({"s14": None}, "missing"), ({"r22": _pair("0.004900")}, "ladder step grows"),
                          ({"r22": _pair("0.004786", d_D="0.0560")}, "sum rule"),
                          ({"r22": _pair("0.004786", check=1e-20)}, "solver check")):
        outcome, value, _ = recoil_y.apply_rule(_made_up(**changes), "0.0273068", "1.2e-4")
        assert value is None and outcome.startswith("no value") and word in outcome


def test_the_queue_holds_the_runs_the_rule_names():
    assert set(recoil_y.REQUIRED) | {"t22"} == set(recoil_y.FAMILIES)
    for name in recoil_y.FAMILIES:
        plus, minus = recoil_y.command(name, "p"), recoil_y.command(name, "m")
        assert plus[:-3] == minus[:-3] and "--common-ladder" in plus and plus[plus.index("--prec") + 1] == "320"
    assert "--mass-polarization=2/100" in recoil_y.command("k14", "p")
    assert "--kinetic-scale=999/1000" in recoil_y.command("t22", "m")
    assert recoil_y.command("c14", "p")[-7:-3] == ["--cmax-low", "1", "--low-below", "8"]


# ---------------------------------------------------------------------------------------------
# E_vii, the contact part of the m alpha^6 recoil correction (PYP16)

def test_e_vii_coefficients_against_p06_and_against_hydrogen():
    """H_10 and H_11 of PYP16 are the operators of P06's E_R1 and E_R2 (two papers, one group).
    The printed H_8 and the vacuum-polarization part of the printed H_9 give, on hydrogen-like 1s,
    the hydrogen results divided by pi: an open question, stated in NOTES.md 19."""
    import w2_formulas as fm

    h8, h9, h10, h11 = fm.e6_recoil_contact_coefficients()
    assert sp.simplify(h10 * fm.D - fm.er1_triplet()) == 0
    assert sp.simplify(h11 * fm.D - fm.er2_triplet()) == 0
    assert fm.e6_recoil_contact_hydrogen_check() == (1 / sp.pi, 1 / sp.pi)
    g8, g9, g10, g11 = fm.e6_recoil_contact_coefficients(hydrogen_pi=True)
    assert sp.simplify(g8 / h8) == sp.pi and sp.simplify(g9 / h9) == sp.pi and (g10, g11) == (h10, h11)
    # the split of the printed H_9 into electron-line and vacuum-polarization parts is exact
    assert sp.Rational(35, 36) == sp.Rational(3, 4) + sp.Rational(2, 9)
    assert sp.Rational(448, 27) == 14 + sp.Rational(70, 27)
    electron_line = sp.Rational(3, 4) - 14 / sp.pi**2 - 2 * sp.log(2) + 6 * sp.zeta(3) / sp.pi**2
    vacuum_polarization = sp.Rational(2, 9) - sp.Rational(70, 27) / sp.pi**2
    assert sp.simplify(h9 / fm.Z**2 - electron_line - vacuum_polarization) == 0
    assert abs(float(electron_line) + 1.324) < 1e-3          # the review's older numerical value: -1.374
    # hydrogen-like 1s: the radiative operators carry the reduced-mass factor (m_r/m)^3, dD = -3 D
    ion = fm.e6_recoil_contact_hydrogenic_1s()
    assert sp.simplify(ion - ((h8 + h9) - 3 * (h10 + h11)) * fm.Z**3 / sp.pi) == 0


def test_printed_h8_and_the_whole_printed_h9_against_a_second_source():
    """Run 14. CODATA 2010 (arXiv:1203.5425v1, eq. labels err60etc, errd60s and radrec) prints the
    pure-recoil coefficient 4 ln 2 - 7/2 of (Z alpha)^6/n^3 and the radiative-recoil bracket
    6 zeta(3) - 2 pi^2 ln 2 + 35 pi^2/36 - 448/27 of alpha (Z alpha)^5/(pi^2 n^3). The second,
    divided by pi^2, is the whole bracket that PYP16 prints in H_9, so the hydrogen check now
    reaches all of H_9 and not only its vacuum-polarization part. Both printed operators give the
    hydrogen result divided by pi. Still an open question and not a claim of an error (NOTES.md 19f,
    20)."""
    import w2_formulas as fm

    assert fm.e6_recoil_contact_codata_check() == (1 / sp.pi, 1 / sp.pi)
    _, h9, _, _ = fm.e6_recoil_contact_coefficients()
    bracket = (6 * sp.zeta(3) - 2 * sp.pi**2 * sp.log(2) + sp.Rational(35, 36) * sp.pi**2
               - sp.Rational(448, 27)) / sp.pi**2
    assert sp.simplify(h9 / fm.Z**2 - bracket) == 0
    assert abs(float(bracket) + 1.36449) < 1e-5


def test_stored_e_vii_regenerates_and_keeps_the_two_forms_apart():
    import recoil_e6_vii

    data = json.loads((W2 / "e6_recoil_vii_23S.json").read_text())
    recoil = json.loads((W2 / "recoil_e5_23S.json").read_text())
    value = recoil_e6_vii.evaluate(recoil["values"]["Q1"], recoil["values"]["dQ1"], False)[0]
    assert abs(value - mpmath.mpf(data["values"]["E_vii"])) < 1e-10
    assert abs(float(data["values"]["E_vii"]) + 11.8671546) < 1e-7 and 4e-5 < float(data["u"]["E_vii"]) < 7e-5
    parts = data["as_printed"]
    assert abs(float(parts["recoil_operators_H8_H9"]) + float(parts["radiative_operators_H10_H11"])
               - float(data["values"]["E_vii"])) < 1e-9
    other = data["with_pi_in_H8_H9_NOT_COMPARED"]
    assert abs(float(other["E_vii"]) + 14.1429556) < 1e-6 and abs(float(other["minus_as_printed_kHz"]) + 5.82126) < 1e-4
    assert set(data["values"]) == {"E_vii"}                      # the form with pi is not a value of the table
    assert data["hydrogen_1s_ratio_printed_to_literature"] == {"H8_pure_recoil": "1/pi", "H9_vacuum_polarization_part": "1/pi"}
    own = data["from_the_papers_own_table_1"]
    assert abs(float(own["2^3S"]["as_printed"]) - float(own["2^3S"]["table_3_prints"])) < 1e-5
    assert abs(float(own["2^3P"]["as_printed"]) - float(own["2^3P"]["table_3_prints"])) < 2e-4
    assert abs(float(own["2^3P"]["with_pi"]) - float(own["2^3P"]["table_3_prints"])) > 0.5
    # the companion paper on singlet states: its own printed inputs give its printed E_vii with
    # the operators as printed, to the last printed digit, and not with H_8 and H_9 times pi
    singlets = data["from_the_singlet_papers_own_tables"]
    assert set(singlets) == {"1^1S", "2^1S", "2^1P"}
    for row in singlets.values():
        assert abs(float(row["as_printed"]) - float(row["table_prints"])) < 1e-5
        assert abs(float(row["with_pi"]) - float(row["table_prints"])) > 0.05
    assert abs(float(singlets["1^1S"]["with_pi_minus_as_printed_kHz"]) + 66.371) < 1e-3
    for state, (q1, q2, dq1, dq2, _) in recoil_e6_vii.SINGLET_PAPER.items():
        again = recoil_e6_vii.evaluate_singlet(q1, q2, dq1, dq2, False)
        assert abs(again - mpmath.mpf(singlets[state]["as_printed"])) < 1e-6


# ---------------------------------------------------------------------------------------------
# The stored runs, the rule applied to them, and the row

def _stored():
    return json.loads((W2 / "e5_recoil_23S.json").read_text())


def test_stored_pairs_and_rule_outcome_regenerate():
    data = _stored()
    pairs = {name: recoil_y.pair(name) for name in recoil_y.FAMILIES}
    assert {n: p for n, p in pairs.items() if p is not None} == data["pairs"]
    recoil = json.loads((W2 / "recoil_e5_23S.json").read_text())
    scaling = {r["name"]: r for r in json.loads((W2 / "bethe_scaling_test.json").read_text())["rows"]}
    outcome, value, details = recoil_y.apply_rule(pairs, recoil["values"]["dQ1_mass_polarization"],
                                                  scaling["c18"]["lnk0_derivative_error"])
    assert outcome == data["rule_outcome"] and details == data["rule_details"]
    assert (value is None) == ("values" not in data)
    for name in recoil_y.REQUIRED:
        assert name in data["pairs"] and data["pairs"][name]["solver_checks_max"] < 1e-30
    # every pair is symmetric about the unperturbed atom and uses one basis for both signs
    assert all(p["perturbation"] in ("mass_polarization", "kinetic_scale") for p in data["pairs"].values())


def test_stored_row_is_c0_plus_c1_y():
    data = _stored()
    if "values" not in data:
        pytest.skip("the rule gave no value")
    e5 = json.loads((W2 / "recoil_e5_23S.json").read_text())["e5_recoil"]
    y, u_y = mpmath.mpf(data["values"]["y"]), mpmath.mpf(data["u"]["y"])
    assert abs(y - mpmath.mpf(data["pairs"]["r22"]["d_lnk0"])) < 1e-12
    row = mpmath.mpf(e5["c0_MHz"]) + mpmath.mpf(e5["c1_MHz"]) * y
    u_row = mpmath.mpf(e5["u_c0_MHz"]) + abs(mpmath.mpf(e5["c1_MHz"])) * u_y
    assert abs(row - mpmath.mpf(data["values"]["E51_MHz"])) < 1e-10
    assert abs(u_row / mpmath.mpf(data["u"]["E51_MHz"]) - 1) < 0.01


def test_sum_rule_derivative_against_each_runs_own_s_basis():
    """A diagnostic that no rule reads.  The S states of the runs are those of run 12's rows at
    Omega = 8 (235 functions) and 10 (411), so each run's sum-rule derivative can be set against
    Z times the mass-polarization part of Q1' of its OWN S basis.  The excess is 0.30 to 0.33 % for
    the families without r12 on the rungs, whatever the S basis and the ladder; it falls with the
    bulk sets and GROWS when r12 is put on the low rungs.  Not understood (NOTES.md 19c)."""
    own = {}
    for omega in (8, 10, 12):
        row = json.loads((W2 / "recoil_rows" / f"o{omega}.json").read_text())
        own[row["N"]] = 2 * (mpmath.mpf(row["Q1_d1"]) + 3 * mpmath.mpf(row["Q1"]))
    assert sorted(own) == [235, 411, 658]
    assert abs(own[235] - mpmath.mpf("0.0545478122")) < 1e-9 and abs(own[411] - mpmath.mpf("0.0546202909")) < 1e-9
    excess = {}
    for name in ("r14", "r18", "r22", "c14", "x14", "s14"):
        plus = json.loads((W2 / "recoil_y_runs" / f"{name}_p.json").read_text())
        minus = json.loads((W2 / "recoil_y_runs" / f"{name}_m.json").read_text())
        derivative = (mpmath.mpf(plus["D"]) - mpmath.mpf(minus["D"])) * 50
        excess[name] = float(derivative / own[plus["n_s"]] - 1)
    assert all(0.0030 < excess[name] < 0.0033 for name in ("r14", "r18", "r22", "s14"))
    assert 0.0021 < excess["x14"] < 0.0023 and 0.0048 < excess["c14"] < 0.0050


def test_diagnostic_pair_with_r12_on_six_rungs():
    """A diagnostic OUTSIDE the rule, run after the step of c14 was seen (NOTES.md 19c): the family r14
    with one power of r12 on the six lowest rungs (alpha < 32; 870 functions) instead of the four of
    c14.  Its y is back at r14's to 2e-7, and its sum-rule derivative is within 0.04 % of Z dQ1 of its
    own S basis, the best of all families.  So the step of c14 (1.28e-4) does not persist.  The rule
    does not read this pair, and the u of the rule is not changed by it."""
    assert not any(name.startswith("diagnostic") for name in recoil_y.FAMILIES)
    plus = json.loads((W2 / "recoil_y_runs" / "diagnostic_c32_p.json").read_text())
    minus = json.loads((W2 / "recoil_y_runs" / "diagnostic_c32_m.json").read_text())
    for key in ("steps", "ratio", "omega_sec", "omega_bulk", "omega_s", "prec", "amax", "bmax", "cmax",
                "common_ladder", "n_s", "n_p"):
        assert plus[key] == minus[key]
    assert (plus["mass_polarization"], minus["mass_polarization"]) == ("1/100", "-1/100")
    assert (plus["steps"], plus["n_s"], plus["n_p"], plus["cmax_low"], plus["low_below"]) == (14, 235, 870, 1, "32")
    y = (mpmath.mpf(plus["lnk0"]) - mpmath.mpf(minus["lnk0"])) * 50
    stored = json.loads((W2 / "e5_recoil_23S.json").read_text())["pairs"]
    r14, c14 = mpmath.mpf(stored["r14"]["d_lnk0"]), mpmath.mpf(stored["c14"]["d_lnk0"])
    assert abs(y - mpmath.mpf("0.004788013727")) < 1e-11
    assert abs(y - r14) < 2e-7 and abs(c14 - r14) > 1.2e-4
    row = json.loads((W2 / "recoil_rows" / "o8.json").read_text())
    own = 2 * (mpmath.mpf(row["Q1_d1"]) + 3 * mpmath.mpf(row["Q1"]))
    derivative = (mpmath.mpf(plus["D"]) - mpmath.mpf(minus["D"])) * 50
    assert abs(derivative / own - 1) < 4e-4
    assert max(abs(plus["checks"]["trapezoid_rel"]), abs(minus["checks"]["trapezoid_rel"])) < 1e-30
