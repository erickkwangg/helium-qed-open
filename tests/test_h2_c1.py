"""Tests for task H2, run 1 (helium/derivation/c1-coefficient/): exact leading-order (hydrogenic)
expectation values, the transcription and power counting of YPP23 eq:3, and the committed outputs.
"""

import contextlib
import importlib.util
import io
import pathlib
import sys

import sympy as sp
from sympy import Rational as R

ROOT = pathlib.Path(__file__).resolve().parents[1]
H2 = ROOT / "helium" / "derivation" / "c1-coefficient"
sys.path.insert(0, str(H2))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, H2 / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


h = _load("hydrogenic_lo")


def test_normalization_and_first_order_energy_two_routes():
    # textbook J - K for the triplets at Z = 1: 17/81 - 16/729 and 59/243 - 112/6561
    for st, e1 in (("S", R(137, 729)), ("P", R(1481, 6561))):
        assert h.expect(st, sp.Integer(1)) == 1
        assert h.expect(st, 1 / h.r) == e1
        assert h.expect_slater(st, 1, 1) == e1


def test_closed_forms():
    # one-electron values: <1/r^2> = 2, 1/4, 1/12 (1s, 2s, 2p); <1/r> = 1, 1/4; |phi(0)|^2 = 1/pi, 1/(8 pi)
    assert h.expect("S", 1 / h.r1**2) == R(9, 8)
    assert h.expect("P", 1 / h.r1**2) == R(25, 24)
    assert h.expect("S", 1 / h.r1) == R(5, 8)
    assert h.expect("P", 1 / (h.r1 * h.r2)) == R(1, 4)
    # 1s2s exchange: <1s|1/r|2s>^2 = 32/729
    assert h.expect("S", 1 / (h.r1 * h.r2)) == R(1, 4) - R(32, 729)
    assert h.expect_delta_r1("S", 1) == R(9, 4)
    assert h.expect_delta_r1("P", 1) == 2
    assert h.expect_delta_r1("S", 1 / h.r2) == R(49, 108)
    assert h.expect_delta_r1("P", 1 / h.r2) == R(1, 2)


def test_q6t_against_radial_formula():
    X = sp.symbols("X", positive=True)
    A = h.R20(X) * sp.diff(h.R10(X), X) - h.R10(X) * sp.diff(h.R20(X), X)
    q6t_s = sp.simplify(R(1, 2) * sp.integrate(sp.expand(X**2 * A**2), (X, 0, sp.oo)))
    phi = h.R10(X) / sp.sqrt(4 * sp.pi)
    g = h.R21(X) / X * sp.sqrt(R(3, 4) / sp.pi)
    a = g * sp.diff(phi, X) - phi * sp.diff(g, X)
    dens = (X**2 * a**2 - 2 * X * phi * g * a + 3 * phi**2 * g**2) / 3
    q6t_p = sp.simplify(2 * sp.pi * sp.integrate(sp.expand(4 * sp.pi * X**2 * dens), (X, 0, sp.oo)))
    assert q6t_s == R(1, 162) == h.q6t("S")
    assert q6t_p == R(13, 486) == h.q6t("P")


def test_slater_route_agrees_for_q13_q14():
    for st in ("S", "P"):
        assert sp.simplify(h.expect_slater(st, 1 / h.r1, 1) - h.expect(st, 1 / (h.r1 * h.r))) == 0
        assert sp.simplify(h.expect_slater(st, 1 / h.r1, 1 / h.r2) - h.expect(st, 1 / (h.r1 * h.r2 * h.r))) == 0


def test_numeric_quadrature_agrees_for_log_valued_operators():
    num = _load("check_lo_numeric")
    for st in ("S", "P"):
        for name in ("Q16", "Q18", "Q62"):
            op, _ = h.MULTIPLICATIVE[name]
            exact = float(sp.N(h.expect(st, op), 30))
            assert abs(num.numeric_expect(st, op, 24, 48) - exact) < 1e-11


def test_triangle_integral_refuses_a_log_term():
    # 1/r^2 gives a 1/r term after the measure: route 1 must refuse it, not return a wrong number
    try:
        h.expect("S", 1 / h.r**2)
    except ValueError as err:
        assert "logarithm" in str(err)
    else:
        raise AssertionError("expected a refusal")


def _run_c1_parts():
    c1 = _load("c1_parts")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        c1.main(None)
    return c1, buf.getvalue()


def test_c1_parts_regenerates_committed_output_and_key_numbers():
    c1, out = _run_c1_parts()
    committed = (H2 / "c1_parts_output.txt").read_text().splitlines()
    fresh = out.splitlines()
    assert len(committed) == len(fresh)
    for a, b in zip(committed, fresh):
        if a.startswith("1a."):  # the committed output includes the mechanical reading (needs the source)
            assert a.endswith(": 0") and b.startswith("1a.")
            continue
        assert a == b
    assert "26 monomials have the same coefficient in both papers." in out
    assert "other differences: 0" in out
    assert "= -0.0708894204839716" in out and "= -0.0787709954018111" in out
    assert "= -0.279191291179 " in out and "= -0.296162954994 " in out  # leftover ln Z, NOTES.md 5


def test_power_counting_classes():
    c1 = _load("c1_parts")
    groups = c1.terms_by_power(c1.E71 * 3 * sp.pi)
    p5 = {sp.sstr(m) for m, _ in groups[5]}
    assert p5 == {"Q14*Z**2", "Q16*Z**2", "E0*Q13*Z", "Q1*Q7*Z", "Q3*Z", "Q18*Z", "Q24*Z", "Q62*Z", "E4*Q7", "Q6T"}
    assert {sp.sstr(m) for m, _ in groups[4]} == {"Q17*Z", "Q10"}
    assert len(groups[6]) == 15
    # c0^(7,2) = -Q1_0/(2 pi), Table 2: -0.358099 and -0.318310
    assert abs(float(-R(9, 4) / (2 * sp.pi)) + 0.358099) < 5e-7
    assert abs(float(-2 / (2 * sp.pi)) + 0.318310) < 5e-7


def test_dalgarno_lewis_functions_closed_forms():
    # dl_function_s itself asserts the radial equation, the R(0)/r source and orthogonality exactly;
    # here: the closed forms recorded in NOTES.md section 4
    fo = _load("first_order_delta")
    r, g, ln = fo.r, sp.EulerGamma, sp.log
    u1, ab1 = fo.dl_function_s(1, h.R10, R(-1, 2))
    u2, ab2 = fo.dl_function_s(2, h.R20, R(-1, 8))
    e1 = u1 * sp.exp(r) - (2 / r + 10 - 4 * g - 4 * ln(2) - 4 * r - 4 * ln(r))
    e2 = u2 * sp.exp(r / 2) - (1 / r + R(3, 2) - 2 * g - 2 * ln(r) + r * (g - R(13, 4) + ln(r)) + r**2 / 4) / sp.sqrt(2)
    assert sp.simplify(sp.expand(sp.expand_log(sp.expand(e1), force=True))) == 0
    assert sp.simplify(sp.expand(sp.expand_log(sp.expand(e2), force=True))) == 0
    assert (ab1, ab2) == (2, R(1, 4))
    # general solver, a = 1/r: s and p waves (u_2p is the first p-wave function used)
    v1, _ = fo.dl_function(1, 0, h.R10, R(-1, 2), 1 / r)
    v2, _ = fo.dl_function(2, 1, h.R21, R(-1, 8), 1 / r)
    assert sp.simplify(v1 * sp.exp(r) - (3 - 2 * r)) == 0
    assert sp.simplify(v2 * sp.exp(r / 2) - sp.sqrt(6) * (5 * r - r**2) / 24) == 0


def test_first_order_delta_regenerates_output_and_matches_drake():
    fo = _load("first_order_delta")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        fo.main()
    assert buf.getvalue() == (H2 / "first_order_delta_output.txt").read_text()
    # Drake 1988 via YPP23 line 562: -0.211484 (2^3S), -0.085951 (2^3P), printed to six decimals
    d1 = [float(line.split("=")[1].split("(")[0]) for line in buf.getvalue().splitlines() if "delta_1 = -" in line]
    assert len(d1) == 2
    assert abs(d1[0] - (-0.211484)) < 5e-7 and abs(d1[1] - (-0.085951)) < 5e-7
    # a = 1/r: the first-order coefficient equals the exact Hellmann-Feynman value -e1/2
    hf = [line for line in buf.getvalue().splitlines() if "-e1/2 = -" in line]
    assert len(hf) == 2
    for line in hf:
        a56 = float(line.split("(40 nodes),")[1].split("(56)")[0])
        assert abs(a56 - float(line.rsplit("=", 1)[1])) < 1e-13
