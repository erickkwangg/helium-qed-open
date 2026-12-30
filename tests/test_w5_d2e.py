"""Tests for W5 stage D2, part 5 (helium/w5/d2_onshell_seagull.py): the on-shell second-order amplitude in
one static field and one transverse photon from the Dirac equation with the Pauli term, and its comparison
(compare_d2e.py) with delta H_1's one-field terms and its seagull term.

Fast tests read the committed outputs and re-run cheap parts: the textbook photon vertex, and the
second-order identity T2_D = T2_FW at an exact rational point from the stored Dirac numerators, with the
negative controls. The slow tests re-run the derivation (about 2 minutes) in a temporary folder, which must
reproduce the committed JSON exactly, and the comparison's main identity (several minutes). No test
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

import d2_onshell_coulomb2 as c2  # noqa: E402
import d2_onshell_seagull as sg  # noqa: E402
import compare_d2d  # noqa: E402
import compare_d2e as ce  # noqa: E402

ETA, KAP, I = c2.ETA, c2.KAP, sp.I


def _derivation():
    return json.loads((W5 / "d2_onshell_seagull.json").read_text())


def _comparison():
    return json.loads((W5 / "compare_d2e.json").read_text())


def test_committed_derivation():
    res = _derivation()
    assert len(res["checks"]) == 7 and all(ok for _, ok in res["checks"])
    assert res["contact_Z_eta1_over_sigma.(q x eps)"] == "-I*(kappa + 1)/2"
    assert res["contact_Z_eta1"]["1"] == "0"
    assert sorted(res["orders"]) == ["C_first", "g_first"]
    txt = (W5 / "d2_onshell_seagull_output.txt").read_text()
    assert "checks: 7 passed, 0 failed" in txt and "No printed expression" in txt


def test_committed_comparison():
    res = _comparison()
    assert len(res["rows"]) == 7 and all(ok for _, ok in res["rows"])
    assert res["negative_controls"] == {"seagull_1_plus_kappa_differs": True, "no_seagull_differs": True,
                                        "literal_line_296_differs": True}
    assert all(x == "0" for v in res["residual_T2D_minus_T2FW"].values() for x in v)
    txt = (W5 / "compare_d2e_output.txt").read_text()
    assert "Rows: 7 of 7 equal. Negative controls: 3 of 3 differ as they must." in txt and "DIFFERENT" not in txt


def test_textbook_photon_vertex():
    p, _pf, _q, k, eps = sg.kinematics()
    pk = [p[j] + k[j] for j in range(3)]
    cg = c2.pauli_components(sg.sandwich(pk, sg.photon_vertex(k, eps, sg.omega(p, pk)), p))
    kxe = [k[1] * eps[2] - k[2] * eps[1], k[2] * eps[0] - k[0] * eps[2], k[0] * eps[1] - k[1] * eps[0]]
    want = [-sum((p[j] + pk[j]) * eps[j] for j in range(3)) / 2] + [-(I / 2) * (1 + KAP) * kxe[j] for j in range(3)]
    assert all(sp.expand(cg[j].coeff(ETA, 1) - want[j]) == 0 for j in range(4))
    # g = 2 (no kappa) must not pass (sigma_x part; k x eps has no z part here)
    assert sp.expand(cg[1].coeff(ETA, 1) + (I / 2) * kxe[0]) != 0


POINT = {sg.P1: sp.Rational(2, 3), sg.P2: sp.Rational(-1, 4), sg.P3: sp.Rational(5, 7), sg.A1: sp.Rational(-3, 5),
         sg.A2: sp.Rational(1, 2), sg.A3: sp.Rational(4, 3), sg.K3: sp.Rational(-2, 9), sg.E1: sp.Rational(3, 2),
         sg.E2: sp.Rational(-5, 4)}


def _identity_at(point, seagull_coeff=2, with_seagull=True, hermitian=True):
    """T2_D - T2_FW per eta order (-1..1) at an exact rational point, from the stored Dirac numerators."""
    loc = {str(s): s for s in ce.GEN_SYMS}
    res = _derivation()
    p, pf, q, k, eps = [[sp.sympify(c).subs(point) for c in v] for v in sg.kinematics()]
    w = sp.expand(sg.omega(*[[sp.sympify(c) for c in v] for v in sg.kinematics()[:2]]).subs(point))
    qxe = [q[1] * eps[2] - q[2] * eps[1], q[2] * eps[0] - q[0] * eps[2], q[0] * eps[1] - q[1] * eps[0]]
    C = [0] + [-(I / 4) * (1 + seagull_coeff * KAP) * qxe[j] for j in range(3)] if with_seagull else [0] * 4
    diffs = {n: [0, 0, 0, 0] for n in (-1, 0, 1)}
    for name in ("C_first", "g_first"):
        rec = res["orders"][name]
        D = sp.sympify(rec["D_over_eta2"], locals=loc).subs(point)
        if name == "C_first":
            kint = [p[j] + q[j] for j in range(3)]
            N = ce.W_photon(pf, kint, k, eps, w, hermitian) * compare_d2d.W(kint, p)
            invF = compare_d2d.inv_F(p, kint)
        else:
            kint = [p[j] + k[j] for j in range(3)]
            N = compare_d2d.W(pf, kint) * ce.W_photon(kint, p, k, eps, w, hermitian)
            invF = compare_d2d.inv_F(pf, kint)
        cf = c2.pauli_components((N.applyfunc(sp.expand) * invF).applyfunc(lambda x: c2.trunc_scalar(x, 3)))
        for m in range(1, 4):
            for c in range(4):
                nd = sp.sympify(rec["N_D"][str(m)][c], locals=loc).subs(point)
                diffs[m - 2][c] += sp.expand((nd - cf[c].coeff(ETA, m)) / D)
    for c in range(4):
        diffs[1][c] -= C[c]
    return {n: [sp.expand(x) for x in v] for n, v in diffs.items()}


def test_identity_and_controls_at_a_rational_point():
    d = _identity_at(POINT)
    assert all(x == 0 for v in d.values() for x in v)
    assert any(x != 0 for x in _identity_at(POINT, seagull_coeff=1)[1])
    assert any(x != 0 for x in _identity_at(POINT, with_seagull=False)[1])
    assert any(x != 0 for v in _identity_at(POINT, hermitian=False).values() for x in v)


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert ce.compare_d2c.check_sources(os.environ["W5_SOURCES"]) == []
    assert ce.compare_d2d.check_sources(os.environ["W5_SOURCES"]) == []


@pytest.mark.slow
def test_derivation_rerun_reproduces_committed(tmp_path):
    sg.CHECKS.clear()
    sg.main(outdir=tmp_path)
    assert json.loads((tmp_path / "d2_onshell_seagull.json").read_text()) == _derivation()


@pytest.mark.slow
def test_comparison_main_identity_symbolic():
    _data, dirac = ce.load_dirac()
    diffs, divisible = ce.t2_difference(dirac)
    assert all(divisible.values())
    assert all(x == 0 for v in diffs.values() for x in v)
