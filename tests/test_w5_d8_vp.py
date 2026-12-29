"""Tests for W5 stage D8, part 1 (helium/w5/d8_vp_lowenergy.py) and its comparison (compare_d8.py).

Fast tests check the committed outputs and small pieces of the derivation; one slow test re-runs
the whole derivation (about a minute) and checks that it reproduces the committed JSON exactly.
Set W5_SOURCES to a directory with pyp21r/hela7rad_corrected2.tex and pyp21/hea7lamb_v2.tex to
also check the cited source lines.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import d8_vp_lowenergy as d8  # noqa: E402


def test_committed_coefficients():
    res = json.loads((W5 / "d8_vp_lowenergy.json").read_text())
    assert res["uehling_moments"] == ["1/15", "1/140", "1/945"]
    assert res["ee_leading_delta_coefficient_alpha2"] == "4/15"
    assert sp.Rational(res["ee_pdp_coefficient_alpha2_total"]) == sp.Rational(26, 63)
    parts = {k.split()[0]: sp.Rational(v) for k, v in res["ee_pdp_coefficient_parts"].items()}
    assert parts == {"m1": sp.Rational(16, 45), "m2": sp.Rational(2, 35)}
    Z = sp.Symbol("Z", positive=True)
    assert sp.simplify(sp.sympify(res["en_leading_kernel_alpha2"], locals={"Z": Z}) + 4 * Z / 15) == 0
    assert sp.simplify(sp.sympify(res["en_q2_kernel_coefficient_alpha2"], locals={"Z": Z}) - 13 * Z / 210) == 0


def test_uehling_moments_recomputed():
    assert d8.uehling_moments(2) == [sp.Rational(1, 15), sp.Rational(1, 140)]


def test_vertex_nonrelativistic_form():
    """Gamma^0 = 1 - q^2/8 + (i/4) sigma.(p' x p) and Gamma^i = P^i + (i/2)(sigma x q)^i to second order."""
    p, pf = d8.vec("p"), d8.vec("pf")
    G = d8.vertex(pf, p, 2)
    eta = d8.ETA
    q = [pf[k] - p[k] for k in range(3)]
    q2 = sum(c ** 2 for c in q)
    cross = [pf[1] * p[2] - pf[2] * p[1], pf[2] * p[0] - pf[0] * p[2], pf[0] * p[1] - pf[1] * p[0]]
    want0 = sp.eye(2) * (1 - eta ** 2 * q2 / 8) + sp.I / 4 * eta ** 2 * sum((cross[k] * d8.SIG[k] for k in range(3)), sp.zeros(2))
    assert (G[0] - want0).applyfunc(sp.expand) == sp.zeros(2)
    P = [(p[k] + pf[k]) / 2 for k in range(3)]
    sxq = [
        d8.SIG[1] * q[2] - d8.SIG[2] * q[1],
        d8.SIG[2] * q[0] - d8.SIG[0] * q[2],
        d8.SIG[0] * q[1] - d8.SIG[1] * q[0],
    ]
    for i in range(3):
        first = G[i + 1].applyfunc(lambda x: sp.expand(x).coeff(eta, 1))
        want = sp.eye(2) * P[i] + sp.I / 2 * sxq[i]
        assert (first - want).applyfunc(sp.expand) == sp.zeros(2)


def test_triplet_reduction_rules():
    """The bilinear rule gives q^2 -> -2 p.p' and P1.P2 -> -p.p'/2 on a triplet centroid."""
    P, pr, prf = d8.vec("P"), d8.vec("pr"), d8.vec("prf")
    q = [prf[k] - pr[k] for k in range(3)]
    q2 = sp.expand(sum(c ** 2 for c in q))
    c, dropped = d8.triplet_centroid_pdp(q2, P, pr, prf)
    assert c == -2 and not d8.check_dropped_vanish(dropped, P, pr, prf)
    P1 = [P[k] / 2 + (pr[k] + prf[k]) / 2 for k in range(3)]
    P2 = [P[k] / 2 - (pr[k] + prf[k]) / 2 for k in range(3)]
    c2, _ = d8.triplet_centroid_pdp(sp.expand(sum(P1[k] * P2[k] for k in range(3))), P, pr, prf)
    assert c2 == sp.Rational(-1, 2)


def test_triplet_projector():
    PT, s1s2 = d8.triplet_projector()
    assert (PT * PT - PT).applyfunc(sp.simplify) == sp.zeros(4)
    assert PT.trace() == 3
    assert sp.simplify((PT * s1s2).trace() / 3) == 1   # sigma1.sigma2 = 1 on triplets


def test_comparison_output():
    text = (W5 / "compare_d8_output.txt").read_text()
    assert "all fragments found" in text
    for name in ("H_L1^ee", "H_L2^ee", "H_VP^ee"):
        line = [ln for ln in text.splitlines() if name in ln][0]
        assert "1/2" in line and "differ" in line
    for name in ("uehling m1", "uehling m2", "en leading kernel", "en q^2 kernel"):
        line = [ln for ln in text.splitlines() if ln.startswith(name)][0]
        assert line.split()[-4] == "equal" or " equal " in line
    assert "-0.000923 (ours)" in text and "-0.002546 (ours)" in text


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="needs the arXiv sources (W5_SOURCES)")
def test_source_lines():
    import compare_d8
    assert compare_d8.check_sources(os.environ["W5_SOURCES"]) == []


@pytest.mark.slow
def test_full_derivation_reproduces_committed_json(tmp_path):
    committed = (W5 / "d8_vp_lowenergy.json").read_text()
    out = subprocess.run([sys.executable, str(W5 / "d8_vp_lowenergy.py")], capture_output=True, text=True,
                         timeout=900, cwd=tmp_path)
    assert out.returncode == 0, out.stderr
    assert (W5 / "d8_vp_lowenergy.json").read_text() == committed


# ------------------------------------------------------------------------------------------------
# Stage D9, part 1 (helium/w5/d9_spin_traces.py) and its comparison (compare_d9.py)

def test_d9_spin_factors_recomputed():
    import d9_spin_traces as d9
    assert d9.spin_factor(d9.S[0], d9.S[0]) == sp.Rational(2, 3)
    assert d9.spin_factor(d9.A[1], d9.A[1]) == sp.Rational(1, 3)
    assert d9.spin_factor(d9.S[0], d9.A[0]) == 0
    E = d9.symmetric_traceless_basis()
    XT = sum((E[4][a, b] * d9.T[a][b] for a in range(3) for b in range(3)), sp.zeros(4))
    assert d9.spin_factor(XT, XT) == sp.Rational(1, 3)


def test_d9_committed_outputs():
    res = json.loads((W5 / "d9_spin_traces.json").read_text())
    assert (res["f_B"], res["f_C"], res["f_D"], res["Qprime_D_over_Q_D"]) == ("2/3", "1/3", "1/3", "2")
    text = (W5 / "compare_d9_output.txt").read_text()
    assert "all fragments found" in text
    assert "perturbation theory gives: True" in text
    assert "2^3S: Table 5 - (rows as derived) = -0.004092; the Q_B and Q_C rows sum to -0.004063" in text
    assert "2^3P: Table 5 - (rows as derived) = -0.036749; the Q_B and Q_C rows sum to -0.037201" in text
