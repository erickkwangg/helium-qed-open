"""Tests for W5 stage D10, part 3 (helium/w5/d10_vp_boundstate.py): the bound-state (time-ordered)
form of the dressed Coulomb line's q0^2 for E_VP's electron-electron operator.

Fast tests read the committed output and re-run the cheap parts: the expectation-value identities
(noncommutative algebra) with their negative controls, the eigenstate rule itself, the vanishing
double commutator with its negative control, and the link to part 1's stored result. The slow test
re-runs the whole script (about 20 s, more on a loaded runner) in a temporary folder and checks
that it reproduces the committed JSON and output exactly; no test rewrites a committed file.
"""

import json
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import d10_vp_boundstate as d10b  # noqa: E402


def _stored():
    return json.loads((W5 / "d10_vp_boundstate.json").read_text())


def test_committed_result():
    res = _stored()
    assert res["prescription_from_bound_state"].startswith("c: q0^2 = q01 q02")
    assert res["with_part1"]["coulomb_gauge_bound_state_pdp_coefficient_alpha2"] == "26/63"
    assert all(ok for _, ok in res["checks"]) and len(res["checks"]) == 42
    names = [n for n, _ in res["checks"]]
    for must in ("(I1) <V2 (E0-H) V1> + <V1 (E0-H) V2> = -<[V2,[H,V1]]>",
                 "[V2, [H0, V1]] = 0 for any multiplicative W",
                 "bound state = covariant with q0^2 -> q01 q02 (prescription (c))",
                 "negative control: a momentum-dependent H0 term makes [V2, [H0, V1]] nonzero"):
        assert must in names
    assert res["time_orderings"]["pair_sum_q0_coefficients"][:4] == ["-2*w/E", "0", "-2*w/E**3", "0"]
    assert res["time_orderings"]["uehling_moments"] == ["1/15", "1/140"]
    txt = (W5 / "d10_vp_boundstate_output.txt").read_text()
    assert "42 checks, all pass." in txt and "FAIL" not in txt


def test_eigenstate_rule():
    H, V1, V2, E0 = d10b.H, d10b.V1, d10b.V2, d10b.E0
    assert d10b.ev(H * V1) == E0 * V1
    assert d10b.ev(V1 * H ** 2) == E0 ** 2 * V1
    assert d10b.ev(V1 * H * V2) == V1 * H * V2          # H in the middle is not touched
    assert d10b.ev(H) == E0


def test_identities_and_controls():
    d10b.CHECKS.clear()
    out = d10b.algebra_part()
    assert all(ok for _, ok in d10b.CHECKS) and len(d10b.CHECKS) == 6
    assert out["I2"] == "<V2 (E0-H0)^2 V1> = -<[H0,V2][H0,V1]>"
    # a wrong identity must not pass: the sign of (I2) flipped
    H, V1, V2, E0 = d10b.H, d10b.V1, d10b.V2, d10b.E0
    wrong = sp.expand(d10b.ev(V2 * (E0 - H) ** 2 * V1) - d10b.ev(d10b.comm(H, V2) * d10b.comm(H, V1)))
    assert wrong != 0


def test_double_commutator_and_control():
    V1op, V2op = d10b.vertex(+1), d10b.vertex(-1, X=d10b.X2)
    C1 = d10b.commH(V1op)
    assert d10b.zero(V2op(C1(d10b.PHI)) - C1(V2op(d10b.PHI)))
    C1m = d10b.commH(V1op, momentum_dependent=True)
    assert not d10b.zero(V2op(C1m(d10b.PHI)) - C1m(V2op(d10b.PHI)))


def test_link_to_part1():
    d10b.CHECKS.clear()
    out = d10b.with_part1()
    assert out["coulomb_gauge_bound_state_pdp_coefficient_alpha2"] == "26/63"
    assert all(ok for _, ok in d10b.CHECKS) and len(d10b.CHECKS) == 4


@pytest.mark.slow
def test_rerun_reproduces_committed(tmp_path):
    d10b.CHECKS.clear()
    d10b.main(outdir=tmp_path)
    assert json.loads((tmp_path / "d10_vp_boundstate.json").read_text()) == _stored()
    assert (tmp_path / "d10_vp_boundstate_output.txt").read_text() == \
        (W5 / "d10_vp_boundstate_output.txt").read_text()
