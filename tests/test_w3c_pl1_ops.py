"""W3c run 22: E_L1 groundwork for helium 2³S (he_pl1_ops.py; NOTES.md section 33). YPP18's two regularized forms of
H4 and the double commutator behind P_L1(0), in SymPy on a generic function of six coordinates; the delta-function
parts; the averages on psi against the stored outputs. The controls (deliberately wrong coefficients) take about 20 s
and are marked slow."""
import math
import os
import re
import sys

import pytest
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_pl1_ops as M  # noqa: E402


@pytest.mark.parametrize("name", ["A", "B", "k0"])
def test_identity_exact(name):
    """Each residual is zero after expansion: (A) up to terms in g = (H - E) f, (B) and k0 for every f."""
    fn = {"A": M.residual_A, "B": M.residual_B, "k0": M.residual_k0}[name]
    worst, nd = M.max_coefficient(fn())
    assert worst == 0 and nd == 1


def test_delta_parts_leave_only_ee_contact():
    """Both identities leave + pi d3(r) f and nothing at the nuclei."""
    A, B = M.delta_parts()
    assert list(A) == [0, 0, 1] and list(B) == [0, 0, 1]


@pytest.mark.slow
@pytest.mark.parametrize("name", list(M.CONTROLS))
def test_controls_fail(name):
    """A wrong coefficient in H_A, H_B or the double commutator leaves coefficients of order 1."""
    worst, nd = M.max_coefficient(M.CONTROLS[name][1]())
    assert worst > sp.Rational(1, 10)


def _stored(om):
    text = open(os.path.join(W3C, "he_pl1_ops_output.txt"), encoding="utf-8").read()
    block = text.split(f"omega_psi {om} ")[1].split("omega_psi")[0]
    return {k: float(v) for k, v in re.findall(r"^\s+(\w+)\s+(-?[\d.]+(?:e-?\d+)?)\s*$", block, re.M)}


def test_on_psi_matches_stored_and_relations():
    """on_psi(5) gives the stored rows; P_L1(0) = -(5/4)<p^2> - 2<1/r>, B1 = sqrt2 Z^2 d0/2, C1 = Z^3 d0/2, and d0 is
    he_d2.py's stored value (run 6)."""
    o = M.on_psi(5)
    s = _stored(5)
    for k in ("E", "r1m1", "rm1", "p2", "PL1_0", "d0", "B1", "C1"):
        assert abs(float(o[k]) - s[k]) < 1e-12 * (1 + abs(s[k]))
    assert abs(float(o["PL1_0"]) - (-1.25 * float(o["p2"]) - 2 * float(o["rm1"]))) < 1e-13
    assert abs(float(o["B1"]) - math.sqrt(2) * 4 * float(o["d0"]) / 2) < 1e-11
    assert abs(float(o["C1"]) - 8 * float(o["d0"]) / 2) < 1e-11
    d2 = open(os.path.join(W3C, "he_d2_output.txt"), encoding="utf-8").read()
    blk = d2.split("omega_psi 5 ")[1].split("omega_psi")[0]
    assert abs(float(re.search(r"d0\s+(\S+)", blk).group(1)) - float(o["d0"])) < 1e-12


def test_k0_target_settles():
    """The stored P_L1(0) on psi settles in omega_psi (steps under 1e-5 from 6 to 8) and the virial ratio tends to 1."""
    v = {om: _stored(om) for om in (6, 7, 8)}
    assert abs(v[7]["PL1_0"] - v[6]["PL1_0"]) < 1e-5 and abs(v[8]["PL1_0"] - v[7]["PL1_0"]) < 1e-6
    assert abs(v[8]["virial"] - 1) < 1e-7


def test_k0_is_minus_run5_pl2_identity():
    """P_L1(0) = -(1/2)<[R,[R,H4]]> and run 5's P_L2(0) = +(1/2)<[R,[R,H4]]> (he_pl2_output.txt, 'identity') are
    opposite on the same psi, at omega_psi = 3 to 7."""
    text = open(os.path.join(W3C, "he_pl2_output.txt"), encoding="utf-8").read()
    ident = {int(m.group(1)): float(m.group(2)) for m in
             re.finditer(r"omega_psi (\d) omega \d N \d+.*?\nP\(0\): identity (\S+)", text)}
    assert set(ident) >= {3, 4, 5, 6, 7}
    for om in (3, 4, 5, 6, 7):
        assert abs(_stored(om)["PL1_0"] + ident[om]) < 1e-13
