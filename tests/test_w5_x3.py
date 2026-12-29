"""Tests of W5 run 9: stage D3 part 2b, X3 = -<H'^(4) Q'>, the Y1 identity and the first-order leftover of the
second-order terms (helium/w5/d3_x3.py), and stage D8 part 2c, the hydrogen-like nS limit of E_VP's Uehling
electron-nucleus term from our own operators (helium/w5/d8_vp_hydrogen.py); with their comparisons (compare_d3c.py,
compare_d8d.py). Also stage D9 part 3 (d9_vp_qbasis.py, compare_d9c.py), task step 4 (d11_rad23.py, compare_d11.py) and
stage D3 part 2c, the product-state test of the leftover's two-electron bookkeeping (d3_product_test.py)."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import compare_d3c  # noqa: E402
import compare_d8d  # noqa: E402
import d3_second_order as d3  # noqa: E402
import d3_x3  # noqa: E402


def test_committed_leftover():
    res = json.loads((W5 / "d3_x3.json").read_text())
    assert res["leftover_d_dim"] == {
        "pi Z delta(r1)": "2*E0 + Ev_inv_r", "pi Z delta(r1)/r2": "-2", "u1^2 Z/r1": "1", "u1 Z^2/r1^2": "2",
        "[Z^2/r1^4]_eps": "-1/4", "Y1": "-1", "p1^2 (Z/r1) p2^2": "-1/2", "p1^i (Z/r1) X^ij p2^j": "1"}
    assert res["coefficient_of_Z2_r4_eps"] == "-1/4"
    assert res["X1"] == "-4*E0*E4 + 2*E4*Ev_inv_r"
    assert res["one_electron"]["equals_helium_reduced"] is True
    assert res["checks"]["ee_gradient_sum"] == "0"
    assert res["checks"]["delta_coefficient_equals_part_2a"] is True


def test_derivation_parts_on_exact_points():
    pts = d3.exact_points()
    lines = []
    X3a, chk = d3_x3.part_a(pts, lines.append)
    assert chk["A1"] and chk["A2"] and chk["A2_negative_control_fails"] and chk["A3_fit"]
    assert X3a == {"u1^2 Z/r1": 1, "u1 Z^2/r1^2": 2, "[Z/r1]^3_eps": 1, "[Z^2/r1^4]_eps": sp.Rational(1, 2),
                   "Z r1.r/(r1^3 r^3)": sp.Rational(-1, 2), "p1^2 (Z/r1) p2^2": sp.Rational(-1, 2)}
    assert d3_x3.part_b(lines.append) == {"pi Z delta(r1)/r2": -d3.Z}
    X3c, chkc = d3_x3.part_c(pts, lines.append)
    assert X3c == {"p1^i (Z/r1) X^ij p2^j": 1} and chkc["negative_control_fails"]
    ident, chkd = d3_x3.part_d(pts, lines.append)
    assert ident == {"k_r3": -2, "k_Y": -2} and chkd["negative_control_fails"]


def test_a_wrong_identity_is_caught():
    """The Y1 identity with the wrong coefficient of [Z/r]^3 must not close with any divergence."""
    f, Z, E0 = d3.f, d3.Z, d3.E0
    r1, r2, r12 = d3.r1, d3.r2, d3.r12
    F = Z**2 / r1**2
    g1 = [sp.diff(f, c) for c in d3.C1]
    g2 = [sp.diff(f, c) for c in d3.C2]
    Y1_int = (E0 + Z / r2 - 1 / r12) * F * f**2 - sum(x**2 for x in g2) * F / 2 - sum(x**2 for x in g1) * F / 2
    c1, c2, c3, cr = sp.symbols("c1 c2 c3 cr")
    lhs = f**2 * Z**2 / r1**4 + 1 * f**2 * Z**3 / r1**3 + 2 * Y1_int      # -1 instead of -2 for [Z/r]^3
    J1 = [c1 * f * F * x + c2 * f**2 * sp.diff(F, c) for x, c in zip(g1, d3.C1)]
    J2 = [c3 * F * f * x for x in g2]
    expr = lhs - sum(sp.diff(J1[i], d3.C1[i]) for i in range(3)) - sum(sp.diff(J2[i], d3.C2[i]) for i in range(3)) \
        - cr * F * f * d3.H0mE0(f)
    eqs = []
    for p in d3.exact_points()[:2]:
        derivs = sorted(expr.atoms(sp.Derivative), key=sp.default_sort_key)
        rep = {dd: sp.Symbol(f"D{k}") for k, dd in enumerate(derivs)}
        e = sp.expand(expr.xreplace(rep).xreplace({f: sp.Symbol("F")}).subs(p))
        eqs += sp.Poly(e, *[sp.Symbol(f"D{k}") for k in range(len(derivs))], sp.Symbol("F"), E0).coeffs()
    assert not sp.solve(eqs, [c1, c2, c3, cr], dict=True)


def test_scripts_reproduce_committed_outputs(tmp_path):
    """Both derivations re-run in a temporary copy and give the committed JSON exactly."""
    names = ["d3_second_order.py", "d3_second_order.json", "d3_x3.py", "d3_ddim_r4.json", "d7_hydrogen_shr.json",
             "d7_hydrogen_ops.json", "d8_vp_en_assembly.json", "d8_vp_highenergy.json", "d8_vp_hydrogen.py"]
    for n in names:
        shutil.copy(W5 / n, tmp_path / n)
    for script, out in (("d3_x3.py", "d3_x3.json"), ("d8_vp_hydrogen.py", "d8_vp_hydrogen.json")):
        subprocess.run([sys.executable, str(tmp_path / script)], check=True, capture_output=True, cwd=tmp_path)
        assert json.loads((tmp_path / out).read_text()) == json.loads((W5 / out).read_text())


def test_hydrogen_limit_values():
    res = json.loads((W5 / "d8_vp_hydrogen.json").read_text())
    for st, v in res["states"].items():
        assert v["V61"] == "-2/15" and v["pole"] == "0"
    assert sp.simplify(sp.sympify(res["states"]["1s"]["V60"]) - sp.Rational(4, 15) * (sp.log(2) - sp.Rational(1289, 420))) == 0
    assert sp.sympify(res["states"]["2s"]["V60"]) == sp.Rational(-743, 900)


def test_hydrogen_limit_is_sensitive_to_the_leftover(tmp_path):
    """A wrong coefficient of Z^2/r^4 in the one-electron leftover changes the 1S and 2S constants (the check is not vacuous)."""
    names = ["d3_second_order.json", "d3_ddim_r4.json", "d7_hydrogen_shr.json", "d7_hydrogen_ops.json",
             "d8_vp_en_assembly.json", "d8_vp_highenergy.json", "d8_vp_hydrogen.py"]
    for n in names:
        shutil.copy(W5 / n, tmp_path / n)
    x3 = json.loads((W5 / "d3_x3.json").read_text())
    x3["one_electron"]["leftover_d_dim"]["p Z^2/r^2 p"] = "-1/2"
    (tmp_path / "d3_x3.json").write_text(json.dumps(x3))
    subprocess.run([sys.executable, str(tmp_path / "d8_vp_hydrogen.py")], check=True, capture_output=True, cwd=tmp_path)
    bad = json.loads((tmp_path / "d8_vp_hydrogen.json").read_text())
    assert sp.sympify(bad["states"]["2s"]["V60"]) != sp.Rational(-743, 900)


def test_comparisons_reproduced():
    for mod, out, n in ((compare_d3c, "compare_d3c_output.txt", "33 of 33 rows equal."),
                        (compare_d8d, "compare_d8d_output.txt", "26 of 26 rows equal.")):
        text = (W5 / out).read_text()
        assert n in text and "DIFFER" not in text
    r = subprocess.run([sys.executable, str(W5 / "compare_d3c.py")], check=True, capture_output=True, text=True)
    assert "33 of 33 rows equal." in r.stdout
    r = subprocess.run([sys.executable, str(W5 / "compare_d8d.py")], check=True, capture_output=True, text=True)
    assert "26 of 26 rows equal." in r.stdout


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_d3c.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d8d.check_sources(os.environ["W5_SOURCES"]) == []


# ---------------------------------------------------------------------------------------------- D9 part 3

def test_vp_qbasis_committed_and_reproduced(tmp_path):
    import compare_d9c  # noqa: E402
    res = json.loads((W5 / "d9_vp_qbasis.json").read_text())
    assert res["coefficients"]["Q6T"] == "13/126"           # VP3: half the printed 13/63
    assert res["pref_SHR_times_pi"] == "-2/15"
    w5 = tmp_path / "helium" / "w5"          # the script finds C8's module at <root>/helium/checks/c8
    c8 = tmp_path / "helium" / "checks" / "c8"
    w5.mkdir(parents=True)
    c8.mkdir(parents=True)
    shutil.copy(ROOT / "helium" / "checks" / "c8" / "c8_hydrogenic.py", c8 / "c8_hydrogenic.py")
    for n in ["d3_second_order.json", "d3_x3.json", "d8_vp_en_assembly.json", "d8_vp_highenergy.json",
              "d8_vp_lowenergy.json", "d9_vp_qbasis.py"]:
        shutil.copy(W5 / n, w5 / n)
    subprocess.run([sys.executable, str(w5 / "d9_vp_qbasis.py")], check=True, capture_output=True, cwd=tmp_path)
    assert json.loads((w5 / "d9_vp_qbasis.json").read_text()) == res
    r = subprocess.run([sys.executable, str(W5 / "compare_d9c.py")], check=True, capture_output=True, text=True)
    assert "21 of 22 rows equal." in r.stdout and "DIFFER: Q6T (391)" in r.stdout
    assert r.stdout.count("DIFFER") == 2       # the Q6T row and its summary line
    assert "21 of 22 rows equal." in (W5 / "compare_d9c_output.txt").read_text()
    if os.environ.get("W5_SOURCES"):
        assert compare_d9c.check_sources(os.environ["W5_SOURCES"]) == []


def test_vp_qbasis_monomial_map():
    import d9_vp_qbasis as d9
    s1, s2, s12 = d9.s1, d9.s2, d9.s12
    assert d9.mono_to_Q(s1 * s2**2) == {"Q15": 1}            # 1/(r1 r2^2) -> Q15 by 1 <-> 2 symmetry
    assert d9.mono_to_Q(3 * s2 * s12 + s1 * s12) == {"Q13": 4}
    with pytest.raises(KeyError):
        d9.mono_to_Q(s1**3)                                   # no Table 4 operator used here for 1/r1^3


# ---------------------------------------------------------------------------------------------- step 4

def test_rad23_committed_and_reproduced(tmp_path):
    import compare_d11  # noqa: E402
    res = json.loads((W5 / "d11_rad23.json").read_text())
    assert res["per_electron_coefficient"] == {"rad2": "B50*Z**2/pi", "rad3": "C40*Z/pi**2"}
    assert res["helium_operator"] == {"rad2": "B50*Q1*Z**2/(2*pi**2)", "rad3": "C40*Q1*Z/(2*pi**3)"}
    assert res["ee_power_counting"] == {"2": [[1, 0]], "3": [[0, 0]]}
    shutil.copy(W5 / "d11_rad23.py", tmp_path / "d11_rad23.py")
    subprocess.run([sys.executable, str(tmp_path / "d11_rad23.py")], check=True, capture_output=True, cwd=tmp_path)
    assert json.loads((tmp_path / "d11_rad23.json").read_text()) == res
    r = subprocess.run([sys.executable, str(W5 / "compare_d11.py")], check=True, capture_output=True, text=True)
    assert "3 of 3 rows equal." in r.stdout and "DIFFER" not in r.stdout
    if os.environ.get("W5_SOURCES"):
        assert compare_d11.check_sources(os.environ["W5_SOURCES"]) == []


# ---------------------------------------------------------------------------------------------- stage D3 part 2c

def test_product_state_additivity_committed_and_reproduced(tmp_path):
    res = json.loads((W5 / "d3_product_test.json").read_text())
    assert res["all_pass"] is True and res["hr_cross_cancels"] is True and res["delta_r1_over_r2_cancels"] is True
    assert len(res["pairs"]) == 8 and set(res["pairs"].values()) == {"0"}
    assert set(res["K_hydrogenic"].values()) == {"0"}
    assert res["symbolic_difference_is_minus4_eb_Ka_plus_ea_Kb"] is True
    assert len(res["negative_controls_1s_2s"]) == 6 and "0" not in res["negative_controls_1s_2s"].values()
    for n in ["d3_x3.json", "d7_hydrogen_ops.json", "d3_second_order.json", "d3_product_test.py"]:
        shutil.copy(W5 / n, tmp_path / n)
    subprocess.run([sys.executable, str(tmp_path / "d3_product_test.py")], check=True, capture_output=True, cwd=tmp_path)
    assert json.loads((tmp_path / "d3_product_test.json").read_text()) == res


def test_product_state_test_catches_a_changed_leftover():
    """A coefficient of the committed leftover changed by 1/3 must break the product identity."""
    import d3_product_test as pt
    x3 = json.loads((W5 / "d3_x3.json").read_text())
    ops = json.loads((W5 / "d7_hydrogen_ops.json").read_text())
    x1, L = pt.ee_off(x3, sp.Rational(1, 2))
    a, b = pt.orbital("1s", ops), pt.orbital("3s", ops)
    assert sp.simplify(pt.two_electron(x1, L, a, b) - pt.one_electron(x3, a) - pt.one_electron(x3, b)) == 0
    for k in ("p1^2 (Z/r1) p2^2", "u1^2 Z/r1", "u1 Z^2/r1^2", "Y1", "pi Z delta(r1)/r2"):
        bad = dict(L)
        bad[k] = bad[k] + sp.Rational(1, 3)
        assert sp.simplify(pt.two_electron(x1, bad, a, b) - pt.one_electron(x3, a) - pt.one_electron(x3, b)) != 0, k
