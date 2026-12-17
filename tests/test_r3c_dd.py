"""R3c (blind checker), run 25: tests of the D_D machinery (helium/checks/r3c/dd_store.py, dd_rule1.py; NOTES.md 8ba), the p1.p2
part of PYP16's E_iv on the plain 3D-even basis.

(1) dd_store.b_vectors equals run_ed.b_vector for each state, in one pass (small state, tiny basis, small rule).
(2) dd_rule1.DerivD's analytic derivative equals a central difference of E_D(lambda) = w b(lambda)^T A(lambda)^-1 b(lambda),
    A(lambda) = ((E + lambda k) S - H - lambda K) pi^2, b(lambda) = b + lambda b1, on a tiny 3D-even basis with de.py's exact
    S, H and K and made-up b, b1, E, k; its plain value is w b^T A^-1 b; with -K the difference does not match.
(3) dd_rule1.apply on made-up points: a geometric series gives a value with V = base + tail; a ratio above 9/10 fails G2;
    a broken reproduction of trial 5u fails G6; a check point beyond u fails G5. No helium number.
"""
import os
import sys

import flint
import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import dd_rule1  # noqa: E402
import dd_store  # noqa: E402
import de  # noqa: E402
import ops  # noqa: E402
import run_ed  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402


def _f(M):
    return np.array([[float(flint.arb(M[i, j]).mid()) for j in range(M.ncols())] for i in range(M.nrows())])


def test_b_vectors_equal_run_ed(tmp_path):
    st = ops.load_state(small_state(tmp_path, omega=2))
    other = dict(st)
    other["groups"] = [(al, be, 0.5 * C + 0.1) for al, be, C in st["groups"]]
    basis = de.de_set(1, "5/2", "4/5")
    q = ops.rule(nR=4, nq=4, nr=6, q_levels=8)
    bb = dd_store.b_vectors([st, other], basis, q, chunk=777)
    for row, s in zip(bb, (st, other)):
        ref = run_ed.b_vector(s, basis, q)
        assert np.max(np.abs(row - ref)) <= 1e-13 * np.max(np.abs(ref))
    assert np.max(np.abs(bb[0] - bb[1])) > 1e-6 * np.max(np.abs(bb[0]))


def test_derivative_against_central_difference():
    basis = de.de_set(1, "5/2", "4/5")
    H, S = de.build_matrices(basis, 2)
    K = de.build_mp(basis)
    der = dd_rule1.DerivD(basis, mats=(H, S, K))
    Hf, Sf, Kf = _f(H), _f(S), _f(K)
    E, k = -2.1752293782, 0.0074421318
    rng = np.random.default_rng(5)
    b, b1 = rng.standard_normal(len(basis)), rng.standard_normal(len(basis))
    e_plain, D = der.solve(repr(E), repr(k), list(range(len(basis))), [(b, b1)])[0]
    w = dd_rule1.W

    def ED(lam, Kuse):
        A = ((E + lam * k) * Sf - Hf - lam * Kuse) * np.pi ** 2
        bl = b + lam * b1
        return w * bl @ np.linalg.solve(A, bl)
    assert e_plain == pytest.approx(ED(0.0, Kf), rel=1e-10)
    h = 1e-5
    fd = (ED(h, Kf) - ED(-h, Kf)) / (2 * h)
    assert D == pytest.approx(fd, rel=1e-6)
    fd_wrong = (ED(h, -Kf) - ED(-h, -Kf)) / (2 * h)
    assert abs(D - fd_wrong) > 1e-3 * abs(D)


def _made_up(ratio=0.6, c11_shift=0.0, repro_shift=0.0):
    P = {}
    vinf, c = 0.0123, 1e-4
    F = {o: vinf - c * ratio ** o for o in range(4, 12)}
    for o, x in F.items():
        P[f"F14_O{o}"] = [x, 1e-13, -0.004, 1e-15]
    P["F14_O11"][0] += c11_shift
    base = F[10]
    P["Fq14_O10"] = [base + 1e-13, 0.0, -0.004, 0.0]
    P["F10_O10"] = [base - 3e-10, 1e-13, -0.004, 1e-15]
    P["F12_O10"] = [base - 1e-10, 1e-13, -0.004, 1e-15]
    P["F16_O10"] = [base + 3e-11, 1e-13, -0.004, 1e-15]
    E5u = {o: -0.003 + 1e-5 * o for o in (4, 5, 6, 7, 8)}
    for o, x in E5u.items():
        P[f"F10_O{o}"] = [0.01, 1e-13, x + repro_shift, 1e-15]
    cons = {"14: keys de11 q30": True, "14: b vs ED-2 (norm-relative)": 1e-17, "14: b vs ED-2 shared functions": 572,
            "psi: S10 keys": True, "psi: S10 b vs ED-2 (norm-relative)": 2e-17, "psi: S10 b vs ED-2 shared functions": 330}
    return P, cons, E5u, base


def test_apply_value_on_a_geometric_series():
    P, cons, E5u, base = _made_up()
    out = dd_rule1.apply(P, cons, E5u)
    assert out["outcome"] == "value", out
    assert all(x is True for x in out["guards"].values())
    assert out["V"] == pytest.approx(base + out["T_deg"], rel=1e-14)
    assert out["T_deg"] > 0 and out["u"] > abs(out["T_deg"])
    assert abs(0.0123 - out["V"]) <= out["u"]


def test_apply_rejects_slow_ratio_reproduction_and_check():
    P, cons, E5u, _ = _made_up(ratio=0.95)
    assert dd_rule1.apply(P, cons, E5u)["guards"]["G2 degree"] is False
    P, cons, E5u, _ = _made_up(repro_shift=1e-11)
    out = dd_rule1.apply(P, cons, E5u)
    assert out["guards"]["G6 consistent"] is False and out["value"] is None
    P, cons, E5u, _ = _made_up(c11_shift=1e-3)
    out = dd_rule1.apply(P, cons, E5u)
    assert out["guards"]["G5 checks"] is False and out["value"] is None
    P, cons, E5u, _ = _made_up()
    cons["psi: S10 b vs ED-2 (norm-relative)"] = 1e-12
    assert dd_rule1.apply(P, cons, E5u)["guards"]["G6 consistent"] is False


def test_eiv_row_form():
    import eiv_row
    out = eiv_row.form({"V": -0.004, "u": 3e-6}, {"value": 0.001, "u_value": 2e-5})["E_iv"]
    assert out["value"] == pytest.approx(0.02 + 0.001, rel=1e-14) and out["u"] == pytest.approx(1.5e-5 + 2e-5, rel=1e-14)
    assert eiv_row.form({"V": -0.004, "u": 3e-6}, {"value": None})["E_iv"]["value"] is None
    # run 28: rule DD-2's value replaces DD-1's when DD-2 gives one, and only then
    dd1 = {"value": 0.001, "u_value": 2e-5}
    out = eiv_row.form({"V": -0.004, "u": 3e-6}, dd1, {"outcome": "value", "V": -0.0008, "u": 4e-6})["E_iv"]
    assert out["value"] == pytest.approx(0.02 - 0.0008, rel=1e-14) and out["u"] == pytest.approx(1.5e-5 + 4e-6, rel=1e-14)
    assert "D_D (DD-2)" in out["parts"]
    out = eiv_row.form({"V": -0.004, "u": 3e-6}, dd1, {"outcome": "no value: G1 noise", "rejected V": -0.0008})["E_iv"]
    assert out["value"] == pytest.approx(0.021, rel=1e-14) and "D_D (DD-1)" in out["parts"]
    # run 29: rule DD-3's value comes first when DD-3 gives one, and only then
    dd2 = {"outcome": "no value: G1 noise", "rejected V": -0.0008}
    out = eiv_row.form({"V": -0.004, "u": 3e-6}, dd1, dd2, {"outcome": "value", "V": -0.00075, "u": 5e-7})["E_iv"]
    assert out["value"] == pytest.approx(0.02 - 0.00075, rel=1e-14) and out["u"] == pytest.approx(1.5e-5 + 5e-7, rel=1e-14)
    assert "D_D (DD-3)" in out["parts"]
    out = eiv_row.form({"V": -0.004, "u": 3e-6}, dd1, dd2, {"outcome": "no value: G1'' real input error"})["E_iv"]
    assert out["value"] == pytest.approx(0.021, rel=1e-14) and "D_D (DD-1)" in out["parts"]
