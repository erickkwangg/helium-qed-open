"""Tests for W5 stage D10, part 4 (helium/w5/d10_e9_boundstate.py): E_9's photon energy in a bound
state, Coulomb against Feynman gauge off the energy shell.

Fast tests read the committed output and re-run the cheap parts: the expectation-value algebra with
its negative controls (and a wrong sign that must fail), the link to part 2's stored differences,
and the exactly solvable model's symmetric state with its non-eigenstate control. The slow tests
re-run the operator identities on a generic function (about 40 s on a loaded runner) and the whole
script (under a minute unloaded) in a temporary folder, which must reproduce the committed JSON and
output exactly; no test rewrites a committed file.
"""

import json
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import d10_e9_boundstate as d10c  # noqa: E402


def _stored():
    return json.loads((W5 / "d10_e9_boundstate.json").read_text())


def test_committed_result():
    res = _stored()
    assert all(ok for _, ok in res["checks"]) and len(res["checks"]) == 54
    names = [n for n, _ in res["checks"]]
    for must in ("E_9: Coulomb - Feynman in the atom = F1p/|q|^2 [H0, [H0, V1 V2]] (both diagrams)",
                 "E_9: its expectation value in an eigenstate is 0",
                 "[H0,[H0,V2]] = [T,[T,V2]] - i V2 q.grad_2 W (the force on electron 2)",
                 "part 2, d = 3, (a): stored difference = 2 F1p x plane-wave kernel of a commutator with H0",
                 "part 2, d = 4, (d): stored difference = 2 F1p x plane-wave kernel of a commutator with H0",
                 "negative control: in a non-eigenstate <(b)> differs from <(c)>"):
        assert must in names
    assert res["algebra"]["differences_from_c"] == {"a": "[H0, [H0,V1] V2]", "b": "[H0, V1 [H0,V2]]",
                                                    "d": "(1/4)[H0, [H0, V1 V2]]"}
    model = res["model"]["psi_S (symmetric, E0 = 3/2)"]
    assert model["<(c)> = <(a)> = <(b)> = <(d)>"] == "-q**2*exp(-q**2/4)/4"
    assert model["free minus bound"] == "q**2*exp(-q**2/4)"
    txt = (W5 / "d10_e9_boundstate_output.txt").read_text()
    assert "54 checks, all pass." in txt and "FAIL" not in txt


def test_algebra_and_controls():
    d10c.CHECKS.clear()
    out = d10c.algebra_part()
    assert all(ok for _, ok in d10c.CHECKS) and len(d10c.CHECKS) == 16
    assert out["expectation_value_in_an_eigenstate"] == "0 for every form's difference from (c)"
    # a wrong identity must not pass: (b) against +[H0,V1][H0,V2] (the sign of (c) flipped)
    H, V1, V2, comm, ev = d10c.H, d10c.V1, d10c.V2, d10c.comm, d10c.ev
    wrong = sp.expand(ev(V1 * comm(H, comm(H, V2))) - ev(comm(H, V1) * comm(H, V2)))
    assert wrong != 0
    # and the rule <[H0, Y]> = 0 needs the eigenstate: as an operator it is not zero
    assert sp.expand(comm(H, V1 * comm(H, V2))) != 0


def test_link_to_part2():
    d10c.CHECKS.clear()
    QV, Q2 = d10c.QV, d10c.Q2
    P1 = sp.symbols("p1x p1y p1z", real=True)
    P2 = sp.symbols("p2x p2y p2z", real=True)
    k = dict(om1=sum(P1[i] * QV[i] for i in range(3)) + Q2 / 2,
             om2=sum(P2[i] * QV[i] for i in range(3)) - Q2 / 2, P1=P1, P2=P2)
    out = d10c.with_part2(k)
    assert all(ok for _, ok in d10c.CHECKS) and len(d10c.CHECKS) == 10
    assert out["3"]["b"] == "2 F1p/|q|^2 x kernel of [H0, V1 [H0,V2]]"
    assert out == _stored()["part2_differences_as_commutators"]


def test_model_symmetric_state_and_control():
    Hm, V1m, V2m, cm, gev = d10c.Hm, d10c.V1m, d10c.V2m, d10c.cm, d10c.gaussian_ev
    x1, q = d10c.x1, d10c.q
    C1m, C2m = cm(Hm, V1m), cm(Hm, V2m)
    form_b = lambda g: V1m(Hm(C2m(g)) - C2m(Hm(g)))     # noqa: E731
    form_c = lambda g: -C1m(C2m(g))                      # noqa: E731
    psi = d10c.GAUSS
    assert sp.simplify(Hm(psi) - sp.Rational(3, 2) * psi) == 0
    vb, vc = gev(sp.Integer(1), form_b), gev(sp.Integer(1), form_c)
    assert sp.simplify(vb - vc) == 0
    assert sp.simplify(vc + q ** 2 * sp.exp(-q ** 2 / 4) / 4) == 0
    # not an eigenstate: (1 + x1) psi_S; the equality must fail
    vb2, vc2 = gev(1 + x1, form_b), gev(1 + x1, form_c)
    assert sp.simplify(vb2 - vc2) != 0


@pytest.mark.slow
def test_operator_identities_generic_function():
    d10c.CHECKS.clear()
    s2, _k = d10c.operator_part()
    assert all(ok for _, ok in d10c.CHECKS) and len(d10c.CHECKS) == 14
    assert s2 == _stored()["operators"]


@pytest.mark.slow
def test_rerun_reproduces_committed(tmp_path):
    d10c.CHECKS.clear()
    d10c.main(outdir=tmp_path)
    assert json.loads((tmp_path / "d10_e9_boundstate.json").read_text()) == _stored()
    assert (tmp_path / "d10_e9_boundstate_output.txt").read_text() == \
        (W5 / "d10_e9_boundstate_output.txt").read_text()
