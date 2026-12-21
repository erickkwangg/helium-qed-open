"""W3 run 5: tests of rule D3 (helium/w3/el3_d3.py), the constants B_3, C_3, D_3 of P_L3 from YPP18's formulas in
PYP21 Table 4's operators. No helium value is tested against a published number."""
import json
import math
import pathlib
import sys

import pytest
import sympy as sp

pytestmark = pytest.mark.slow          # about 20 s on an idle runner (SymPy integrals), more under load

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))


def test_d3_one_electron_limit():
    """The reading of YPP18's printed D_3 in el3_d3.py: with the exact values of a hydrogen-like 1s state
    (SymPy; the two-electron operators set to zero; Q51 = 0 by the L = 0 rule) the formula, halved because it
    counts two electrons, is run 1's exact D_3 of hydrogen_el.py, Z^6 (24 ln 2 + 16 ln Z - 10). B_3 and C_3 the
    same way. <1/r^3> by its definition, gamma f(0) - int f' ln r dr."""
    import el3_d3
    import hydrogen_el as hel

    r = sp.symbols("r", positive=True)
    for Z in (1, 2, 3):
        Zs = sp.Integer(Z)
        dens = Zs**3 * sp.exp(-2 * Zs * r) / sp.pi                     # psi^2
        f = 4 * sp.pi * dens                                           # <g> = int f g r^2 dr
        q = dict.fromkeys(el3_d3.INPUTS, sp.Integer(0))
        q["Q1"] = 4 * sp.pi * dens.subs(r, 0)
        q["Q11"] = sp.integrate(f, (r, 0, sp.oo))
        q["Q56"] = sp.EulerGamma * f.subs(r, 0) - sp.integrate(sp.diff(f, r) * sp.log(r), (r, 0, sp.oo))
        q["Q22"] = sp.integrate(4 * sp.pi * Zs**2 * dens, (r, 0, sp.oo))       # <p (1/r^2) p>, |grad psi|^2 = Z^2 psi^2
        got = el3_d3.d3(-Zs**2 / 2, Zs, q, sp.log(2)) / 2
        want = hel.constants(Z)[3]
        assert sp.simplify(sp.expand_log(got - want["D"], force=True)) == 0
        assert abs(float(got - Zs**6 * (24 * sp.log(2) + 16 * sp.log(Zs) - 10))) < 1e-12
        assert sp.simplify(2 * sp.sqrt(2) * Zs**2 * q["Q1"] - want["B"]) == 0   # B_3 per electron
        assert sp.simplify(-2 * Zs**3 * q["Q1"] - want["C"]) == 0               # C_3 per electron


def test_d3_budget_is_linear_and_constants_scale():
    """The coefficients of rule D3 reproduce the value (the formula is linear in the inputs, E apart); B_3 and C_3
    are the stated multiples of B_2 and C_2 of rule D2 (-2 and -4: both are multiples of the same <delta>)."""
    import el2_d2
    import el3_d3

    for state in ("2^3S", "2^3P"):
        out = el3_d3.helium_constants(state)
        total = sum(v["value"] * v["coefficient"] for v in out["inputs"].values())
        assert out["D3"]["value"] == pytest.approx(total, rel=1e-12)
        assert out["D3"]["u"] == pytest.approx(sum(out["D3"]["budget"].values()))
        assert set(out["D3"]["budget"]) == set(el3_d3.INPUTS) | {"E"}
        d2 = el2_d2.helium_constants(state)
        assert out["B3"]["value"] == pytest.approx(-2 * d2["B2"]["value"], rel=1e-14)
        assert out["C3"]["value"] == pytest.approx(-4 * d2["C2"]["value"], rel=1e-14)
        E = out["E"]
        q = {k: v["value"] for k, v in out["inputs"].items()}
        h = 1e-6                                                         # the coefficient of E in the budget
        dE = (el3_d3.d3(E + h, 2.0, q, math.log(2)) - el3_d3.d3(E - h, 2.0, q, math.log(2))) / (2 * h)
        uE = 2 * abs(E - float([r_["E"] for r_ in json.loads(
            (ROOT / "helium/checks/h5" / f"results_h5_{state.replace('^', '')}.json").read_text())["runs"]
            if r_["omega"] == 16][0]))
        assert out["D3"]["budget"]["E"] == pytest.approx(abs(dE) * uE, rel=1e-5, abs=1e-18)
