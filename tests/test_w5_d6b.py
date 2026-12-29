"""Tests of W5 run 11, stage D6 part 1b: E_14 from the Dirac spinors (helium/w5/d6_e14.py) and its comparison with
PYP21r (helium/w5/compare_d6b.py)."""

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

import compare_d6b  # noqa: E402
import d6_e14 as e14  # noqa: E402
import d6_e9_e11 as d6  # noqa: E402


def test_kernel_reproduces_the_committed_numerator():
    ours = json.loads((W5 / "d6_e14.json").read_text())
    assert ours["all_checks_pass"] is True and all(ours["checks"].values())
    num, (P1, P2, q) = e14.kernel_e14_d3()
    S = d6.clifford(3)
    A = sp.expand(num.trace() / 4)
    Daa = sp.expand(sum((num * d6.kron(S[a], S[a])).trace() / 4 for a in range(3)))
    basis = e14.quartic_basis(P1, P2, q)
    si = e14.match(A, basis, P1 + P2 + q)
    ss = e14.match(Daa, basis, P1 + P2 + q)
    loc = {"kappa": d6.KAP}
    stored = ours["numerator_over_e2_kappa_symbolic"]
    assert {k: str(v) for k, v in si.items()} == stored["spin_independent"]
    assert {k: sp.sympify(str(v), locals=loc) for k, v in ss.items()} == \
        {k: sp.sympify(v, locals=loc) for k, v in stored["Daa_spin_spin_trace"].items()}


def test_isotropic_average_in_d3_and_d4():
    assert e14.isotropic_average_check(3)
    assert e14.isotropic_average_check(4)


def test_negative_control_one_diagram_only():
    """With only one of the two diagrams the spin-independent coefficient halves, so the doubling is real."""
    gens = d6.clifford(3)
    P1, P2, q = d6.vec("P1_", 3), d6.vec("P2_", 3), d6.vec("q", 3)
    p1 = [P1[k] - q[k] / 2 for k in range(3)]
    p1f = [P1[k] + q[k] / 2 for k in range(3)]
    p2 = [P2[k] + q[k] / 2 for k in range(3)]
    p2f = [P2[k] - q[k] / 2 for k in range(3)]
    J2, _ = d6.bilinears(gens, p2f, p2, 2)
    _, T1 = d6.bilinears(gens, p1f, p1, 2)
    two = lambda M: M.applyfunc(lambda x: sp.expand(x).coeff(d6.ETA, 2) * d6.ETA ** 2)  # noqa: E731
    one = ((-d6.KAP / 4) * d6.kron(two(T1[0]), two(J2[0]))).applyfunc(lambda x: sp.expand(x).coeff(d6.ETA, 4))
    full, _ = e14.kernel_e14_d3()
    q2 = sum(c ** 2 for c in q)
    assert sp.expand(full.trace() / 4 - d6.KAP * q2 ** 2 / 16) == 0
    assert sp.expand(one.trace() / 4 - d6.KAP * q2 ** 2 / 32) == 0


def test_comparison_reproduced():
    stored = json.loads((W5 / "compare_d6b.json").read_text())
    assert stored["n_equal"] == stored["n_rows"] == 4 and stored["extra_terms"] == []
    assert compare_d6b.printed_numerator_equal()


@pytest.mark.slow
def test_whole_derivation_reproduces_its_json(tmp_path):
    for f in ("d6_e14.py", "d6_e9_e11.py", "d1_form_factors.json"):
        shutil.copy(W5 / f, tmp_path / f)
    subprocess.run([sys.executable, "-I", str(tmp_path / "d6_e14.py")], check=True, capture_output=True)
    assert json.loads((tmp_path / "d6_e14.json").read_text()) == json.loads((W5 / "d6_e14.json").read_text())


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_d6b.check_sources(os.environ["W5_SOURCES"]) == []
