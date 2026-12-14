"""Tests for task H2, run 3: E4_1 (Breit energy), Q51_1 and Qt57_1 (helium/derivation/c1-coefficient/).

Small bases only, plus checks of the committed outputs (about 1 minute in total).
"""

import importlib.util
import pathlib
import re
import sys

import mpmath as mp
import pytest
import sympy as sp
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
bf = _load("breit_first_order")
qt = _load("qt57_first_order")
cmp_ = _load("breit_compare_yp10")


@pytest.mark.parametrize("state", ["3S", "3P"])
def test_breit_leading_order_both_routes_exact(state):
    a0, rows = bf.run_state(state, [(4, 0), (6, 2)])
    oo0 = sp.Integer(0) if state == "3S" else sp.Rational(160, 6561)
    e40_a, e40_b, e41_a, e41_b, explicit = bf.combine(state, a0, rows[-1][2], oo0)
    assert e40_a == e40_b == bf.E4_0_EXACT[state]
    assert explicit == (sp.Rational(1, 81) if state == "3S" else sp.Rational(155, 6561))
    # the two routes already agree roughly at this tiny basis (they converge to the same limit)
    assert abs(float(e41_a - e41_b)) < 5e-3


def test_breit_control_wrong_darwin_sign_fails():
    # control: flipping the sign of the (pi Z/2) delta term breaks E4_0 = -21/128, so the check can fail
    a0, _ = bf.run_state("3S", [(2, 0)])
    A = {k: bf.to_sym(v) for k, v in a0.items()}
    wrong = -A["P4 = <p1^2 psi|p1^2 psi>"] / 4 - A["Q1 = 4 pi delta(r1)"] / 4
    assert wrong != bf.E4_0_EXACT["3S"]


def test_orbit_orbit_leading_order_exact():
    assert bf.orbit_orbit_lo("3S", quad=False)[0] == 0
    assert bf.orbit_orbit_lo("3P", quad=False)[0] == sp.Rational(160, 6561)


def test_breit_output_agrees_with_yp10():
    ours = cmp_.read_ours()
    c1_centroid = (cmp_.YP10_C1["2^3P_0"] + 3 * cmp_.YP10_C1["2^3P_1"] + 5 * cmp_.YP10_C1["2^3P_2"]) / 9
    for st, pub in (("3S", cmp_.YP10_C1["2^3S"]), ("3P", c1_centroid)):
        v, u = ours[st]
        assert abs(v - pub) <= u + 5e-9, (st, v, pub, u)
    c0 = (cmp_.YP10_C0["2^3P_0"] + 3 * cmp_.YP10_C0["2^3P_1"] + 5 * cmp_.YP10_C0["2^3P_2"]) / 9
    assert c0 == sp.Rational(-55, 384)


def test_q51_rule_and_values():
    op = [(fmpq(1), ("pdp",), pf.ONE)]
    s = pf.solve_first_order("3S", 4, 4, 2)
    assert pf.first_order_coefficient(s, op) == (0, 0)
    p = pf.solve_first_order("3P", 4, 4, 2)
    a0, a1 = pf.first_order_coefficient(p, op)
    assert a0 == fmpq(1, 16)
    assert -0.2 < float(a1) < -0.1
    text = (H2 / "q51_first_order_output.txt").read_text()
    m = re.search(r"Q51_1 estimate (-?\d+\.\d+) \(u = ([\d.e+-]+)\)", text)
    assert abs(float(m.group(1)) + 0.16038267) < 1e-6 and float(m.group(2)) < 1e-5


def test_qt57_closed_forms_and_scaling():
    mp.mp.dps = 30
    worst = max(abs(num - closed) for _, _, num, closed in qt.check_closed_forms())
    assert worst < 1e-9
    for _, direct, pred in qt.check_scaling():
        assert abs(direct - pred) < 1e-6 * abs(pred)


@pytest.mark.parametrize("state,exact", [("3S", 4 * sp.log(2) - sp.Rational(67, 16)),
                                         ("3P", 4 * sp.log(2) - sp.Rational(191, 48))])
def test_qt57_leading_order_exact(state, exact):
    sol = pf.solve_first_order(state, 3, 3)
    parts = {part: pf.first_order_coefficient(sol, op)[0] for part, op in qt.OPS.items()}
    assert sp.simplify(qt.combine(parts) - exact) == 0


def test_c1_first_order_has_only_s_hr_left():
    c1 = _load("c1_first_order")
    import io
    import contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        c1.main()
    out = buf.getvalue()
    assert out.count("2/(3*pi) * S_HR_1") == 2
    for sym in ("E4_1", "Q51_1", "Qt57_1"):
        assert f"* {sym}" not in out
    assert out == (H2 / "c1_first_order_output.txt").read_text()


def test_s_hr_leading_order_small_basis_and_reading():
    sh = _load("s_hr_lo")
    v, m = sh.s0_for_basis("3S", 4, 0)
    assert m == 16 and abs(float(v) - 3.1943843078) < 1e-9
    # the other reading (H_R' acting on the intermediate state) gives a different, basis-growing number
    ch = pf.Channel("3S")
    B = ch.basis(4, 4, 0)
    other = [ch.form("op", ch.psi0, b, sh.HP) for b in B]
    mine = [ch.form("op", b, ch.psi0, sh.HP) for b in B]
    assert other != mine


def test_c0_check_against_ypp23():
    sh = _load("s_hr_lo")
    known, coef = sh.c0_known("3S")
    assert abs(float(known) - 1.142855127) < 1e-8
    assert sp.simplify(coef - sp.Rational(2, 3) / sp.pi) == 0
    text = (H2 / "s_hr_lo_output.txt").read_text()
    got = [float(x) for x in re.findall(r"c/n \+ d/n\^2 model\);.*c0\^\(7,1\) = (-?\d+\.\d+)", text)]
    assert len(got) == 2
    assert abs(got[0] - 1.913246) < 1e-3  # 2^3S, YPP23 Table 2
    assert abs(got[1] - (1.705367 + 2 * 1.695420) / 3) < 1e-3  # 2^3P centroid (judgment, see s_hr_lo.py)
