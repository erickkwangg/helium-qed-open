"""R3c (blind checker), run 19: tests of the assembly of the m alpha^5 recoil row (helium/checks/r3c/m5r_row.py).

Made-up inputs only; no helium value is used or seen here.
- m5r_row.parts equals run 18's SymPy form of YP10's E_1 + E_2 + E_3 (derive_m5_recoil.e51_yp10, checked there against
  PPY17) at random inputs, with L = ln alpha^-2 = -2 ln alpha and the p1.p2 cross term written out.
- One-electron inputs (the He⁺(1s) values) make the row He minus He⁺ vanish.
- The linear u propagation picks up each input's partial derivative.
"""
import os
import sys

import mpmath as mp
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_m5_recoil as dm  # noqa: E402
import m5r_row  # noqa: E402


def test_parts_equal_yp10_form():
    vals = {"Z": 2, "D": mp.mpf("2.7"), "A": mp.mpf("-31.3"), "R3": mp.mpf("0.039"), "dD": mp.mpf("0.41"),
            "dR3": mp.mpf("-0.013"), "lk": mp.mpf("4.36"), "lkM": mp.mpf("0.11"), "la": mp.log(mp.mpf("0.0073"))}
    A1, B1 = m5r_row.parts(vals["Z"], vals["D"], vals["A"], vals["R3"], vals["dD"], vals["dR3"], vals["lk"], vals["lkM"])
    L = -2 * vals["la"]
    cp = (sp.Rational(4, 3) * dm.Z * (sp.Rational(19, 30) - 2 * dm.la - dm.lk) * sp.Symbol("dD")
          - sp.Rational(7, 6) / sp.pi * sp.Symbol("dR3"))
    expr = dm.e51_yp10().subs(dm.CP, cp)
    sub = {dm.Z: vals["Z"], dm.D: vals["D"], dm.A: vals["A"], dm.R3: vals["R3"], sp.Symbol("dD"): vals["dD"],
           sp.Symbol("dR3"): vals["dR3"], dm.lk: vals["lk"], dm.lkM: vals["lkM"], dm.la: vals["la"],
           dm.lZ: mp.log(vals["Z"])}
    ref = sp.N(expr.subs({k: sp.Float(str(v), 30) for k, v in sub.items()}), 25)
    assert abs(mp.mpf(str(ref)) - (A1 + B1 * L)) < mp.mpf("1e-18")


def test_ion_inputs_give_zero_row():
    Z = mp.mpf(2)
    inp = {"D": Z ** 3 / mp.pi, "A": -4 * Z ** 3 * mp.log(2 * Z), "R3": 0, "dD": 0, "dR3": 0,
           "lk": m5r_row.LNK0_1S_H + 2 * mp.log(Z), "lkM": 0}
    u = {k: 0 for k in inp}
    A1, B1, uA, uB, _ = m5r_row.row(inp, u)
    assert abs(A1) < mp.mpf("1e-25") and abs(B1) < mp.mpf("1e-25")


def test_u_propagation():
    inp = {"D": mp.mpf("2.7"), "A": mp.mpf("-31.3"), "R3": mp.mpf("0.039"), "dD": mp.mpf("0.41"), "dR3": mp.mpf("-0.013"),
           "lk": mp.mpf("4.36"), "lkM": mp.mpf("0.11")}
    u = {k: 0 for k in inp}
    u["lkM"] = mp.mpf("1e-3")
    _, _, uA, uB, det = m5r_row.row(inp, u)
    # d A1 / d lkM = -(4Z/3) D
    assert abs(det["u_contrib"]["lkM"][0] - mp.mpf(8) / 3 * inp["D"] * mp.mpf("1e-3")) < mp.mpf("1e-12")
    assert abs(uB) < mp.mpf("1e-20")


def test_ion_part_against_egs():
    """The He⁺(1s) part (YP10's E_1 + E_2 for one electron) equals the first-order m/M expansion of EGS's one-loop S-state
    term and its (Z alpha)^5 recoil term (arXiv:hep-ph/0002158v1; derive_m5_ion.py); both controls must differ."""
    import derive_m5_ion
    ok, ctrl = derive_m5_ion.check()
    assert ok
    assert not any(ctrl.values())
