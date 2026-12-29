"""Tests of W5 run 11, stage D6 part 1: E_9 (the Feynman-gauge electron-electron amplitude with the form-factor
slopes), E_10 and E_11 (helium/w5/d6_e9_e11.py), and their comparison with PYP21r (helium/w5/compare_d6.py)."""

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

import compare_d6  # noqa: E402
import d6_e9_e11 as d6  # noqa: E402

EPS = d6.EPS


def test_clifford_and_dirac_matrices():
    for d in (3, 4, 5):
        gens = d6.clifford(d)          # asserts {s^i, s^j} = 2 delta^ij inside
        g0, gs = d6.dirac(gens)        # asserts the Dirac algebra inside
        assert len(gs) == d
    with pytest.raises(ValueError):
        d6.clifford(6)


def test_bilinears_in_d3_and_d4():
    assert d6.check_bilinears(d6.clifford(3))
    assert d6.check_bilinears(d6.clifford(4))


def test_kernel_d3_reproduces_the_committed_coefficients():
    ours = json.loads((W5 / "d6_e9_e11.json").read_text())
    assert ours["all_checks_pass"] is True and all(ours["checks"].values())
    r = d6.reduce_kernel(d6.clifford(3))
    assert all(r["checks"].values())
    loc = {"F1p": d6.F1p, "F1pp": d6.F1pp, "F2p": d6.F2p}
    k = ours["ee_kernel_over_e2"]
    for key, name in (("a0", "const"), ("a1", "q^2"), ("a2", "P1.P2"), ("c", "sigma1^ik sigma2^jk q^i q^j")):
        assert sp.expand(r[key] - sp.sympify(k[name], locals=loc)) == 0


def test_negative_control_wrong_sign_of_the_pauli_term():
    """With the F2 term's sign flipped, the static-nucleus check against D2 part 2 must fail (kappa/4 -> -kappa/4)."""
    gens = d6.clifford(3)
    p, pf = d6.vec("p", 3), d6.vec("pf", 3)
    J, T = d6.bilinears(gens, pf, p, 2)
    qq = d6.ETA ** 2 * sum((pf[k] - p[k]) ** 2 for k in range(3))
    qsym = sum((pf[k] - p[k]) ** 2 for k in range(3))
    d2b = json.loads((W5 / "d2_static_p4.json").read_text())
    loc = {"F1p": d6.F1p, "F1pp": d6.F1pp, "F2p": d6.F2p, "kappa": d6.KAP}
    c_n2 = sp.sympify(d2b["general"]["nabla^2 V"], locals=loc)
    for sign, expect_equal in ((1, True), (-1, False)):
        vert = (1 - d6.F1p * qq) * J[0] - sign * ((d6.KAP - d6.F2p * qq) / 4) * T[0]
        vsi = sp.expand(d6.trunc(vert, 2).trace() / 2)
        coeff = -sp.cancel(sp.expand(vsi.coeff(d6.ETA, 2)) / qsym)
        assert (sp.expand(coeff - c_n2) == 0) is expect_equal


def test_committed_laurent_forms_and_rows():
    ours = json.loads((W5 / "d6_e9_e11.json").read_text())
    loc = {"epsilon": EPS}
    for key, exact in ours["H9_exact"].items():
        lau = sp.expand(sp.series(sp.sympify(exact, locals=loc), EPS, 0, 2).removeO())
        assert sp.expand(lau - sp.sympify(ours["H9_laurent_eps1"][key], locals=loc)) == 0
    # H_10 and H_11 from D2 part 2 and D1, recomputed here
    ff = d6.form_factors()
    d2b = json.loads((W5 / "d2_static_p4.json").read_text())
    floc = {"F1p": d6.F1p, "F1pp": d6.F1pp, "F2p": d6.F2p, "kappa": d6.KAP}
    c_n4 = sp.sympify(d2b["general"]["nabla^4 V"], locals=floc)
    c10 = sp.expand(8 * c_n4)
    assert sp.expand(c10 - (d6.F1p + 4 * d6.F1pp + 2 * d6.F2p)) == 0
    assert sp.simplify(c10.subs(ff) - sp.sympify(ours["H10"]["coefficient_exact"], locals=loc)) == 0
    assert sp.simplify(-d6.KAP.subs(ff) - sp.sympify(ours["H11"]["coefficient_exact"], locals=loc)) == 0
    # the leading (alpha^5) term is the F1' contact term with its pole -4/(3 eps), kept out of H_9
    lead = sp.expand(sp.series(4 * (-2 * d6.F1p).subs(ff), EPS, 0, 1).removeO())
    assert sp.expand(lead - (1 + sp.Rational(4, 3) / EPS)) == 0


def test_rewrite_identity():
    assert d6.rewrite_check()


def test_comparison_reproduced():
    stored = json.loads((W5 / "compare_d6.json").read_text())
    assert stored["n_equal"] == stored["n_rows"] == 16
    assert all(eq for _name, eq in compare_d6.printed_bilinears_d3())


@pytest.mark.slow
def test_whole_derivation_reproduces_its_json(tmp_path):
    for f in ("d6_e9_e11.py", "d1_form_factors.json", "d2_static_p4.json", "d2_h5_se.json"):
        shutil.copy(W5 / f, tmp_path / f)
    subprocess.run([sys.executable, "-I", str(tmp_path / "d6_e9_e11.py")], check=True, capture_output=True)
    new = json.loads((tmp_path / "d6_e9_e11.json").read_text())
    old = json.loads((W5 / "d6_e9_e11.json").read_text())
    assert new == old


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_d6.check_sources(os.environ["W5_SOURCES"]) == []
