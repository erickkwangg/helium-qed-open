"""W3c run 12: the a and b entries of the x1/r1 functions (he_x1r1.py, NOTES.md section 19) against a direct route, on
product states of two s orbitals (helium/checks/w3c/prod_aentry.py, NOTES.md section 20). No helium number.

The code (he_pl2.a_vector: kinetic part by parts, Breit part by the Sack-monopole quadrature; po.b_vector) and the
direct route (kinetic part and b as exact one-electron radial integrals; Breit part in Hylleraas coordinates with the
r12 and the radial-scale integrals exact and one numerical integral left) share no formula. Old functions (a >= 0) are
the control. Part 2: he_pl2's t quadrature for the r1^-2 integrals with powers of r12 (which psi's r12 terms bring in)
against a one-dimensional formula of the same route. About 15 s.
"""
import os
import sys

import mpmath as mp

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import prod_aentry as P  # noqa: E402
import he_pl2  # noqa: E402
import po  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402


def _rat(x):
    return mp.mpf(int(x.p)) / int(x.q)


def _check(state, fs):
    A, B = P.STATES[state]
    basis, xs = P.code_psi(A, B)
    with mp.workdps(he_pl2.DPS):
        _, L1, u, w = he_pl2.psi_functions(basis, xs)
        parts = he_pl2.a_vector(fs, L1, u, w, parts=True)
        bv = po.b_vector(fs, basis, xs)
        for f, (kc, bc), bcode in zip(fs, parts, bv):
            kd, bd = P.direct_kin_b(f, A, B)
            assert bcode == to_fmpq(f"{bd.p}/{bd.q}"), f          # b: exact on both sides
            assert abs(kc - _rat(kd)) <= mp.mpf(10) ** -30 * abs(_rat(kd)), f
            brd = P.direct_breit(f, A, B)
            assert abs(bc - brd) <= mp.mpf(10) ** -20 * abs(brd), f
            assert abs(bc) > mp.mpf(10) ** -9                         # the Breit part is not trivially zero


def test_product_state_1s2s_new_and_old_functions():
    fs = [Primitive(-1, 1, 0, to_fmpq("3"), to_fmpq("4/5")), Primitive(-1, 3, 0, to_fmpq("6"), to_fmpq("5/2")),
          Primitive(0, 1, 0, to_fmpq("4/5"), to_fmpq("5/2"))]
    _check("1s2s", fs)


def test_product_state_mixed_new_function():
    """Orbitals with phi(0) != 0 and three powers, so the r1-hat / r1^2 source near the nucleus is present."""
    _check("mixed", [Primitive(-1, 2, 0, to_fmpq("3"), to_fmpq("5/2"))])


def test_committed_output_agrees():
    """prod_aentry_output.txt: all 36 entries agree, kinetic to 1e-30, Breit to 1e-20, b exactly (relative)."""
    text = open(os.path.join(HERE, "prod_aentry_output.txt"), encoding="utf-8").read()
    last = [ln for ln in text.splitlines() if ln.startswith("worst relative differences:")][0]
    worst = dict(item.strip().split(" ") for item in last.split(":", 1)[1].split(","))
    assert float(worst["kin"]) < 1e-30 and float(worst["br"]) < 1e-20 and float(worst["b"]) == 0.0
    rows = [ln for ln in text.splitlines() if ln.strip().startswith("-1 ")]
    assert len(rows) == 2 * 14                                         # 14 x1/r1 functions in each of two states


def test_r1_minus2_integrals_with_r12_powers():
    """he_pl2.integral (t quadrature) against prod_aentry.direct_I, a few of part 2's cases, moderate and steep pair."""
    for A, B in P.I_PAIRS:
        for case in ((-2, 1, 2, 0), (-2, 3, 4, 0), (1, -2, 3, 0), (-2, 1, -3, 2), (1, -2, 2, 2)):
            code = he_pl2.integral(*case, A, B)
            dv = P.direct_I(*case, A, B)
            assert abs(code - dv) <= mp.mpf(10) ** -25 * abs(dv), (A, B, case)


def test_committed_part2_agrees():
    text = open(os.path.join(HERE, "prod_aentry_output.txt"), encoding="utf-8").read()
    last = [ln for ln in text.splitlines() if ln.startswith("part 2: ") and "worst" in ln][0]
    assert last.startswith("part 2: 72 integrals")
    assert float(last.rsplit(" ", 1)[1]) < 1e-25
