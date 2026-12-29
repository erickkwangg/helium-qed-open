"""Tests of W5 run 10, stage D1: the one-loop form factors F1, F2 to q^4 with their 1/eps and O(eps) terms
(helium/w5/d1_form_factors.py), and their comparison with PYP21r Appendix A (helium/w5/compare_d1.py); and stage D2
part 1, the spin-independent alpha^5 self-energy operator in d dimensions (helium/w5/d2_h5_se.py, compare_d2.py), and
part 2, the static spin-independent NRQED Hamiltonian through 1/m^4 on the energy shell (d2_static_p4.py, compare_d2b.py)."""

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

import compare_d1  # noqa: E402
import compare_d2  # noqa: E402
import compare_d2b  # noqa: E402
import d1_form_factors as d1  # noqa: E402
import d2_h5_se as d2  # noqa: E402
import d2_static_p4 as d2b  # noqa: E402

eps = d1.eps


def test_trace_routine_against_dirac_matrices():
    assert d1.check_traces_d4()


def test_trace_rules_in_D_dimensions():
    a, b = d1.idx("a"), d1.idx("b")
    D = d1.Dsym
    assert d1.trace((a, a)) == 4 * D
    assert sp.expand(d1.trace((a, b, a, b)) - 4 * D * (2 - D)) == 0
    p = d1.vec(p=1)
    pp = d1.vec(pp=1)
    # gamma^a pslash gamma_a = (2 - D) pslash
    assert sp.expand(d1.trace((a, p, a, pp)) - (2 - D) * 4 * d1.dot_symbol("p", "pp")) == 0
    with pytest.raises(ValueError):
        d1.trace((a, p, b, pp))  # indices not contracted


def test_denominators_and_projection_matrix():
    assert d1.denominators_check()
    Mx = d1.basis_projections()
    assert Mx[0, 2] == 0 and Mx[1, 2] == 0 and Mx[2, 0] == 0 and Mx[2, 1] == 0
    assert sp.factor(Mx[:2, :2].det() - 2 * d1.Q * (d1.Dsym - 2) * (d1.Q - 4) ** 2) == 0


def test_committed_expansions():
    res = json.loads((W5 / "d1_form_factors.json").read_text())
    assert res["all_checks_pass"] is True and all(res["checks"].values())
    loc = {"epsilon": eps}
    f1 = {k: sp.sympify(v, locals=loc) for k, v in res["F1_minus_F1_0"].items()}
    f2 = {k: sp.sympify(v, locals=loc) for k, v in res["F2"].items()}
    assert sp.simplify(f2["Q^0"] - (sp.Rational(1, 2) + 2 * eps)) == 0
    assert sp.simplify(f1["Q^1"] - (-sp.Rational(1, 8) - 1 / (6 * eps) - eps / 2)) == 0
    exact = {k: sp.sympify(v, locals=loc) for k, v in res["exact_in_eps"]["F2"].items()}
    assert sp.simplify(exact["Q^0"] - (1 + 2 * eps) / (2 * (1 - 2 * eps))) == 0


def test_lowest_order_rederived(monkeypatch):
    """F2(0) and F1(0) from the Feynman rules at order Q^0 only (fast)."""
    monkeypatch.setattr(d1, "ORDER_Q", 0)
    c1, c2, c3, const_vertex = d1.form_factors()
    assert sp.simplify(-c2[0] - (1 + 2 * eps) / (2 * (1 - 2 * eps))) == 0
    f10 = sp.series(sp.together(c1[0] + c2[0]), eps, 0, 1).removeO()
    assert sp.simplify(f10 - (sp.Rational(3, 4) / eps + 1)) == 0
    assert all(sp.simplify(v) == 0 for v in c3.values())


@pytest.mark.slow
def test_whole_derivation_reproduces_its_json(tmp_path):
    shutil.copy(W5 / "d1_form_factors.py", tmp_path / "d1_form_factors.py")
    subprocess.run([sys.executable, "-I", str(tmp_path / "d1_form_factors.py")], check=True, capture_output=True)
    new = json.loads((tmp_path / "d1_form_factors.json").read_text())
    old = json.loads((W5 / "d1_form_factors.json").read_text())
    assert new == old


def test_comparison_reproduced():
    stored = json.loads((W5 / "compare_d1.json").read_text())
    assert stored["n_equal"] == stored["n_rows"] == 5
    ours = json.loads((W5 / "d1_form_factors.json").read_text())
    loc = {"epsilon": eps}
    for (ff, n), printed in compare_d1.PRINTED.items():
        o = sp.sympify((ours["F1_minus_F1_0"] if ff == "F1" else ours["F2"])[f"Q^{n}"], locals=loc)
        assert sp.simplify(o - printed) == 0


def test_static_vertex_reduction():
    """Spin-averaged ubar' Gamma^0 u in the Breit frame: 1 - |q|^2 (1/8 + F1'(0) + kappa/4) + O(|q|^4)."""
    ser, qq, F1, F2 = d2.spin_independent_vertex((0, 1, 1))
    F1p, kap = sp.symbols("F1p kappa")
    full = sp.expand(sp.series(sp.expand(ser.subs({F1: 1 - F1p * qq**2, F2: kap})), qq, 0, 3).removeO())
    assert sp.simplify(full.coeff(qq, 0) - 1) == 0
    assert sp.simplify(full.coeff(qq, 2) + sp.Rational(1, 8) + F1p + kap / 4) == 0


def test_d2_committed_and_rederived(tmp_path):
    res = json.loads((W5 / "d2_h5_se.json").read_text())
    assert res["all_checks_pass"] is True and all(res["checks"].values())
    assert res["E_H0_spin_independent_exact"] == "-1/(6*epsilon)"
    for name in ("d2_h5_se.py",):
        shutil.copy(W5 / name, tmp_path / name)
    for name in ("d1_form_factors.json", "d3_second_order.json"):
        shutil.copy(W5 / name, tmp_path / name)
    subprocess.run([sys.executable, "-I", str(tmp_path / "d2_h5_se.py")], check=True, capture_output=True)
    assert json.loads((tmp_path / "d2_h5_se.json").read_text()) == res


def test_d2_sensitive_to_the_form_factors(tmp_path):
    """A wrong O(eps) term in F2(0) leaves an O(eps) remainder in E_H0's coefficient: the exact -1/(6 eps) is a test."""
    shutil.copy(W5 / "d2_h5_se.py", tmp_path / "d2_h5_se.py")
    shutil.copy(W5 / "d3_second_order.json", tmp_path / "d3_second_order.json")
    d1j = json.loads((W5 / "d1_form_factors.json").read_text())
    d1j["exact_in_eps"]["F2"]["Q^0"] = "1/2"  # drop F2(0)'s eps dependence
    (tmp_path / "d1_form_factors.json").write_text(json.dumps(d1j))
    subprocess.run([sys.executable, "-I", str(tmp_path / "d2_h5_se.py")], capture_output=True)
    res = json.loads((tmp_path / "d2_h5_se.json").read_text())
    assert res["E_H0_spin_independent_exact"] != "-1/(6*epsilon)"


def test_d2_comparison_reproduced():
    stored = json.loads((W5 / "compare_d2.json").read_text())
    assert stored["n_equal"] == stored["n_rows"] == 4


def test_d2b_rederived_and_compared(tmp_path):
    res = json.loads((W5 / "d2_static_p4.json").read_text())
    assert res["all_checks_pass"] is True
    for name in ("d2_static_p4.py", "d2_h5_se.py", "d1_form_factors.json"):
        shutil.copy(W5 / name, tmp_path / name)
    subprocess.run([sys.executable, "-I", str(tmp_path / "d2_static_p4.py")], check=True, capture_output=True)
    assert json.loads((tmp_path / "d2_static_p4.json").read_text()) == res
    stored = json.loads((W5 / "compare_d2b.json").read_text())
    assert stored["n_equal"] == stored["n_rows"] == 3


def test_d2b_reduction_sees_the_pauli_term():
    """The kappa part of the {p^2, nabla^2 V} coefficient (-kappa/16) comes only from the F2 vertex: without it the
    coefficient is the tree value -3/64."""
    sol, fits, (F1p, F1pp, F2p, kap), tree_ok = d2b.reduce_on_shell()
    assert fits and tree_ok
    anti = sp.expand(-sol[sp.Symbol("a3")] / 2)
    assert sp.expand(anti.subs(kap, 0) + sp.Rational(3, 64)) == 0
    assert sp.expand(anti.coeff(kap) + sp.Rational(1, 16)) == 0


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_d1.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d2.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d2b.check_sources(os.environ["W5_SOURCES"]) == []
