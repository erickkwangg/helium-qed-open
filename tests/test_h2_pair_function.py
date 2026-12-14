"""Tests for task H2, run 2: the first-order pair function in the state's own partial wave
(helium/derivation/c1-coefficient/pair_function.py). Small bases only (about 1 minute in total).
"""

import importlib.util
import pathlib
import re
import sys

import pytest
from flint import fmpq

ROOT = pathlib.Path(__file__).resolve().parents[1]
H2 = ROOT / "helium" / "derivation" / "c1-coefficient"
sys.path.insert(0, str(H2))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, H2 / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


pf = _load("pair_function")


def test_two_electron_integral_engine():
    # K (closed-form two-region sums) against SymPy's own nested integration of the same kernel
    import sympy as sp
    x, y = sp.symbols("x y", positive=True)
    for a, b, m1, m2, k in ((2, 2, 2, 2, 0), (3, 2, 2, 1, 0), (2, 4, 3, 1, 1), (5, 3, 1, 3, 1)):
        g1, g2 = sp.Rational(m1, 2), sp.Rational(m2, 2)
        inner_lo = sp.integrate(y ** (b + k) * sp.exp(-g2 * y), (y, 0, x))
        inner_hi = sp.integrate(y ** (b - k - 1) * sp.exp(-g2 * y), (y, x, sp.oo))
        tot = sp.integrate(sp.expand(x ** (a - k - 1) * sp.exp(-g1 * x) * inner_lo
                                     + x ** (a + k) * sp.exp(-g1 * x) * inner_hi), (x, 0, sp.oo))
        val = pf.K(a, b, m1, m2, k)
        assert sp.nsimplify(tot) == sp.Rational(int(val.p), int(val.q))


@pytest.mark.parametrize("state", ["3S", "3P"])
def test_exact_identities_at_small_basis(state):
    sol = pf.solve_first_order(state, 6, 6, 3)  # also asserts <psi_0|psi_1> = 0 exactly
    assert sol["E1"] == pf.E1_EXACT[state]
    # Hellmann-Feynman: first-order coefficient of <1/r1> is -E1/2, exactly
    assert pf.first_order_coefficient(sol, pf.OPERATORS["Q53 = 1/r1"][0])[1] == -pf.E1_EXACT[state] / 2
    # virial theorem: first-order coefficient of <p1^2> is -E1, exactly, in all three forms
    for op in [pf.OPERATORS["p1^2"][0]] + list(pf.P2_FORMS.values()):
        assert pf.first_order_coefficient(sol, op)[1] == -pf.E1_EXACT[state]


@pytest.mark.parametrize("state", ["3S", "3P"])
def test_leading_order_values_agree_with_sympy_and_hydrogenic_lo(state):
    sol = pf.solve_first_order(state, 2, 2)
    h = _load("hydrogenic_lo")
    st = "S" if state == "3S" else "P"
    from_lo = {"Q1 = 4 pi delta(r1)": h.expect_delta_r1(st, 1), "Q3 = 4 pi delta(r1)/r2": h.expect_delta_r1(st, 1 / h.r2),
               "Q11 = 1/r1^2": h.expect(st, 1 / h.r1**2), "Q12 = 1/(r1 r2)": h.expect(st, 1 / (h.r1 * h.r2)),
               "Q15 = 1/(r1^2 r2)": h.expect(st, 1 / (h.r1**2 * h.r2)), "Q53 = 1/r1": h.expect(st, 1 / h.r1)}
    for name, (op, _k) in pf.OPERATORS.items():
        A0 = pf.first_order_coefficient(sol, op)[0]
        lo = pf.leading_order_sympy(state, op)
        assert int(A0.p) == int(lo.p) and int(A0.q) == int(lo.q), name
        if name in from_lo:
            assert from_lo[name] == lo, name


def test_wrong_exchange_sign_is_caught(monkeypatch):
    # control: the 3P exchange term enters with -1/3. With +1/3 the model is the singlet 1s2p 1P
    # (J + K instead of J - K); E1 must then differ from 1481/6561 and Q1's A_1 must move.
    good = pf.first_order_coefficient(pf.solve_first_order("3P", 4, 4), pf.OPERATORS["Q1 = 4 pi delta(r1)"][0])[1]
    orig = pf.Channel.t_v

    def bad(self, P, Q):
        d = pf.K(P[1] + Q[1] + 2, P[3] + Q[3] + 2, P[2] + Q[2], P[4] + Q[4], 0)
        x = pf.K(P[1] + Q[3] + 2, P[3] + Q[1] + 2, P[2] + Q[4], P[4] + Q[2], 1)
        return d + x / 3 if self.state == "3P" else orig(self, P, Q)

    monkeypatch.setattr(pf.Channel, "t_v", bad)
    sol = pf.solve_first_order("3P", 4, 4)
    assert sol["E1"] != pf.E1_EXACT["3P"]
    bad_a1 = pf.first_order_coefficient(sol, pf.OPERATORS["Q1 = 4 pi delta(r1)"][0])[1]
    assert abs(float(bad_a1 - good)) > 1e-3


def _committed_rows(state):
    text = (H2 / "pair_function_output.txt").read_text()
    block = text.split(f"== {state} ")[1].split("== ")[0]
    out, name = {}, None
    for line in block.splitlines():
        if line.startswith("  ") and not line.startswith("    "):
            name = line.strip()
        m = re.match(r"\s+A_1 by basis: (.*)", line)
        if m:
            out[name] = [float(v) for v in m.group(1).split(", ")]
    return out


@pytest.mark.parametrize("state,index,basis", [("3S", 1, (16, 0)), ("3P", 0, (16, 8))])
def test_committed_output_rows_reproduce(state, index, basis):
    assert pf.BASES[state][index] == basis
    rows = _committed_rows(state)
    sol = pf.solve_first_order(state, basis[0], basis[0], basis[1])
    for name, (op, _k) in pf.OPERATORS.items():
        A1 = float(pf.first_order_coefficient(sol, op)[1])
        assert f"{A1:.12f}" == f"{rows[name][index]:.12f}", name


def test_committed_estimates_match_run1_within_their_uncertainty():
    # the one-body values must agree with run 1's independent Dalgarno-Lewis values within 2 u
    text = (H2 / "pair_function_output.txt").read_text()
    pairs = re.findall(r"estimate (-?\d+\.\d+) \(u = ([\d.e+-]+)\);  run 1 \(DL functions\): (-?\d+\.\d+)", text)
    assert len(pairs) == 4
    for est, u, ref in pairs:
        assert abs(float(est) - float(ref)) <= 2 * float(u) + 1e-10
    assert "DIFFERENT" not in text
    # Hellmann-Feynman (1/r) and the virial theorem (p^2 in three forms), for both states
    assert text.count("equal as rationals at every basis: True") == 8


def test_fmpq_is_exact():
    assert fmpq(1, 3) * 3 == 1


def test_c1_first_order_coefficients_and_p5_consistency():
    import sympy as sp
    c1fo = _load("c1_first_order")
    c1, x0, x1 = c1fo.z5_coefficient_symbolic()
    cp = c1fo.cp
    # exact coefficients of the five unknown pieces
    want = {x1[cp.E4]: sp.Rational(5, 3) / sp.pi, x0[cp.Q24]: sp.Rational(4, 3) / sp.pi,
            x1[cp.Q51]: sp.Rational(11, 30) / sp.pi, x1[cp.Qt57]: 1 / sp.pi, x1[cp.S_HR]: sp.Rational(2, 3) / sp.pi}
    for sym, coef in want.items():
        got = sp.diff(c1, sym).subs({s: 0 for s in x1.values()}).subs(x0[cp.E0], sp.Rational(-5, 8))
        assert sp.simplify(got - coef) == 0, sym
    # with every first-order coefficient set to zero, what is left is the p = 5 part at leading order:
    # run 1's c1_parts.py printed -0.103113 (2^3S) and -0.144938 (2^3P) for it, without Q24
    lo = cp.leading_values()
    for st, ref in (("S", -0.103113), ("P", -0.144938)):
        e = c1.subs({s: 0 for s in x1.values()}).subs({x0[s]: v for s, v in lo[st].items()}).subs(x0[cp.Q24], 0)
        assert abs(float(e) - ref) < 1e-6, (st, float(e))


def test_c1_first_order_regenerates_committed_output():
    import contextlib
    import io
    c1fo = _load("c1_first_order")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        c1fo.main()
    assert buf.getvalue() == (H2 / "c1_first_order_output.txt").read_text()
