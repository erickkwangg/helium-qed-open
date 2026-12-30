"""Tests for W5 stage D2, part 4 (helium/w5/d2_onshell_coulomb2.py): the on-shell second-order amplitude
in two static fields from the Dirac equation with the Pauli term, and its comparison (compare_d2d.py) with
the static part of PYP21r's delta H_1, the E^2 contact term included.

Fast tests read the committed outputs and re-run cheap parts: the textbook first-order vertex, the printed
one-field vertex on the energy shell, and the second-order identity T2_D = T2_FW at two exact rational
points from the stored Dirac numerators, with two negative controls that must fail. The slow tests re-run
the derivation (about a minute) and the comparison (about 3 minutes) in a temporary folder; the
derivation must reproduce the committed JSON exactly and its output up to the timing lines. No test
rewrites a committed file.
"""

import json
import os
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import d2_onshell_coulomb2 as dd  # noqa: E402
import compare_d2d as cmp  # noqa: E402

ETA, KAP = dd.ETA, dd.KAP


def _derivation():
    return json.loads((W5 / "d2_onshell_coulomb2.json").read_text())


def _comparison():
    return json.loads((W5 / "compare_d2d.json").read_text())


def test_committed_derivation():
    res = _derivation()
    assert len(res["checks"]) == 10 and all(ok for _, ok in res["checks"])
    assert res["contact_Z_eta2"]["over_q1.q2"] == "-(kappa + 1)**2/4"
    assert res["contact_Z_eta2"]["sx"] == res["contact_Z_eta2"]["sy"] == res["contact_Z_eta2"]["sz"] == "0"
    assert sorted(res["orders"]) == ["12", "21"]
    for rec in res["orders"].values():
        assert sorted(rec["N_D"], key=int) == ["0", "1", "2", "3", "4"]
        assert rec["N_D"]["0"] == ["2", "0", "0", "0"]
    txt = (W5 / "d2_onshell_coulomb2_output.txt").read_text()
    assert "checks: 10 passed, 0 failed" in txt and "No printed expression" in txt


def test_committed_comparison():
    res = _comparison()
    assert len(res["rows"]) == 14 and all(ok for _, ok in res["rows"])
    assert res["negative_controls"] == {"without_line_302_term_differs": True, "kappa_coefficient_2_differs": True}
    assert all(x == "0" for v in res["residual_T2D_minus_T2FW"].values() for x in v)
    txt = (W5 / "compare_d2d_output.txt").read_text()
    assert "Rows: 14 of 14 equal. Negative controls: 2 of 2 differ as they must." in txt
    assert "DIFFERENT" not in txt


def test_textbook_vertex_and_printed_vertex_on_shell():
    p, pf, _q1, _q2 = dd.kinematics()
    U = dd.U(pf, p)
    W = cmp.W(pf, p)
    cu, cw = dd.pauli_components(U), dd.pauli_components(W)
    q = [pf[j] - p[j] for j in range(3)]
    qxp = cmp.cross(q, p)
    want = [1 - (1 + 2 * KAP) * cmp.dot(q, q) * ETA ** 2 / 8] + \
        [sp.I * (1 + 2 * KAP) * qxp[k] * ETA ** 2 / 4 for k in range(3)]
    assert all(sp.expand(dd.trunc_scalar(cu[k], 2) - want[k]) == 0 for k in range(4))
    for n in (0, 2, 4):
        assert all(sp.expand(cu[k].coeff(ETA, n) - cw[k].coeff(ETA, n)) == 0 for k in range(4))
    # a wrong spin-orbit factor (1 + kappa) in place of (1 + 2 kappa) must not reproduce the textbook vertex
    bad = 1 - (1 + KAP) * cmp.dot(q, q) * ETA ** 2 / 8
    assert sp.expand(dd.trunc_scalar(cu[0], 2) - bad) != 0


def _identity_at(point, off_shell_term=True, contact_kappa_coeff=1):
    """T2_D - T2_FW per eta order (-2..2) at an exact rational point, from the stored Dirac numerators."""
    loc = {str(s): s for s in (dd.P1, dd.P2, dd.Q3, dd.A1, dd.A2, dd.A3, KAP)}
    res = _derivation()
    p, pf, q1, q2 = [[sp.sympify(c).subs(point) for c in v] for v in dd.kinematics()]
    diffs = {n: [0, 0, 0, 0] for n in range(-2, 3)}
    for name, qa in (("12", q1), ("21", q2)):
        rec = res["orders"][name]
        D = sp.sympify(rec["D_over_eta2"], locals=loc).subs(point)
        k = [p[j] + qa[j] for j in range(3)]
        NFW = (cmp.W(pf, k, off_shell_term) * cmp.W(k, p, off_shell_term)).applyfunc(sp.expand)
        NFW = (NFW * cmp.inv_F(p, k)).applyfunc(lambda x: dd.trunc_scalar(x, 4))
        cf = dd.pauli_components(NFW)
        for m in range(5):
            for c in range(4):
                nd = sp.sympify(rec["N_D"][str(m)][c], locals=loc).subs(point)
                diffs[m - 2][c] += sp.expand((nd - cf[c].coeff(ETA, m)) / D)
    contact = -(KAP ** 2 + contact_kappa_coeff * KAP + 1) * cmp.dot(q1, q2) / 4
    diffs[2][0] -= contact
    return {n: [sp.expand(x) for x in v] for n, v in diffs.items()}


POINTS = [
    {dd.P1: sp.Rational(3, 7), dd.P2: sp.Rational(-2, 5), dd.Q3: sp.Rational(5, 3),
     dd.A1: sp.Rational(1, 4), dd.A2: sp.Rational(-3, 2), dd.A3: sp.Rational(2, 9)},
    {dd.P1: sp.Rational(-5, 2), dd.P2: sp.Rational(1, 3), dd.Q3: sp.Rational(-4, 5),
     dd.A1: sp.Rational(7, 6), dd.A2: sp.Rational(2, 7), dd.A3: sp.Rational(-1, 8)},
]


@pytest.mark.parametrize("point", POINTS)
def test_second_order_identity_at_rational_points(point):
    diffs = _identity_at(point)
    assert all(x == 0 for v in diffs.values() for x in v)


def test_negative_controls_at_a_rational_point():
    d1 = _identity_at(POINTS[0], off_shell_term=False)
    assert any(x != 0 for x in d1[2]) and all(x == 0 for n in (-2, -1, 0, 1) for x in d1[n])
    d2 = _identity_at(POINTS[0], contact_kappa_coeff=2)
    assert sp.expand(d2[2][0]).coeff(KAP, 1) != 0


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert cmp.check_sources(os.environ["W5_SOURCES"]) == []


def _strip_timing(text):
    return [ln for ln in text.splitlines() if not ln.startswith(("runtime", "amplitude built"))]


@pytest.mark.slow
def test_derivation_rerun_reproduces_committed(tmp_path):
    dd.CHECKS.clear()
    dd.main(outdir=tmp_path)
    assert json.loads((tmp_path / "d2_onshell_coulomb2.json").read_text()) == _derivation()
    assert _strip_timing((tmp_path / "d2_onshell_coulomb2_output.txt").read_text()) == \
        _strip_timing((W5 / "d2_onshell_coulomb2_output.txt").read_text())


@pytest.mark.slow
def test_comparison_rerun_reproduces_committed(tmp_path):
    res = cmp.main(["--outdir", str(tmp_path)])
    stored = _comparison()
    assert res["rows"] == [[n, ok] for n, ok in stored["rows"]]
    assert res["residual_T2D_minus_T2FW"] == stored["residual_T2D_minus_T2FW"]
    assert res["negative_controls"] == stored["negative_controls"]
