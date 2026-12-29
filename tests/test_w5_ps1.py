"""Tests of W5 run 6: the source vectors of the Q_B and Q_C spin rows of 2^3P (helium/w5/ps_sources.py) and
rule PS1 (helium/w5/ps1_spin_rows_p.py), with its comparison (compare_ps1.py)."""

import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import ps1_spin_rows_p as ps1  # noqa: E402
import ps_sources as ps  # noqa: E402


def test_split_is_an_orthogonal_decomposition():
    rng = np.random.default_rng(1)
    F, G = rng.standard_normal((5, 3, 3)), rng.standard_normal((5, 3, 3))
    trF, aF, SF = ps.split(F)
    trG, aG, SG = ps.split(G)
    anti = np.einsum("jik,nk->nji", ps.EPS, aF)          # A^{ji} = eps^{jik} a^k
    rebuilt = anti + SF.reshape(5, 3, 3) + trF[:, None, None] * np.eye(3)[None] / 3
    assert np.allclose(rebuilt, F)
    # sum_ji F'G = 2 a'.a + S'.S + tr' tr / 3
    lhs = np.einsum("nji,nji->n", F, G)
    rhs = 2 * np.einsum("nk,nk->n", aF, aG) + np.einsum("nc,nc->n", SF, SG) + trF * trG / 3
    assert np.allclose(lhs, rhs)
    assert np.allclose(np.einsum("njj->n", SF.reshape(5, 3, 3)), 0)
    assert np.allclose(SF.reshape(5, 3, 3), SF.reshape(5, 3, 3).transpose(0, 2, 1))


def test_unit_tensors_on_a_known_function():
    """F of r1 x grad1 / r1^3 on Psi^i = r1^i f(r2): (r1 x grad1 r1^i)^j / r1^3 = eps^{jai} r1^a / r1^3."""
    rng = np.random.default_rng(2)
    x1, x2 = rng.standard_normal((4, 3)), rng.standard_normal((4, 3))
    xr = x1 - x2
    r1, r2, r12 = (np.linalg.norm(v, axis=1) for v in (x1, x2, xr))
    grad = np.zeros((4, 3, 6))
    for i in range(3):
        grad[:, i, i] = 1.0                               # grad1 of r1^i; f = 1
    F = ps.unit_tensors(grad, x1, x2, xr, r1, r2, r12, 1)
    want = np.einsum("jai,na->nji", ps.EPS, x1) / r1[:, None, None] ** 3
    assert np.allclose(F["N"], want)
    # E: r x (grad1 - grad2) r1^i / r^3 = eps^{jai} r^a / r^3 (grad2 of r1^i is zero)
    assert np.allclose(F["E"], np.einsum("jai,na->nji", ps.EPS, xr) / r12[:, None, None] ** 3)
    # the vector part of the nuclear unit: a^k = (1/2) eps^{kji} eps^{jai} r1^a / r1^3 = -r1^k / r1^3
    _, a, S = ps.split(F["N"])
    assert np.allclose(a, -x1 / r1[:, None] ** 3)
    assert np.allclose(S, 0)


def test_hermiticity_route_on_a_small_basis():
    """The 3P^o source vectors directly and by Hermiticity (<B|F[Psi]> = -<F[B]|Psi>) agree on a tiny basis;
    the quadrature gives the state's norm."""
    import sp1_shr_p as sp1
    st, S, H = sp1.solve_p(1)
    dbasis = ps.d_basis(1)
    vec, herm, sums = ps.source_vectors(st, dbasis, n=5, chunk=4000, hermiticity=True)
    for u in ps.UNITS:
        scale = np.max(np.abs(vec[("B", "P", u)]))
        assert scale > 0
        assert np.max(np.abs(herm[u] - vec[("B", "P", u)])) <= 1e-4 * scale
    assert abs(sums["norm"] / (3 * float(st.s.mid())) - 1) < 1e-3


def test_power_tail():
    # a 1/Omega sequence: the tail after Omega = 10 is 4 |D10|, p = 1
    v = [1 + 2.0 / o for o in (6, 8, 10)]
    tail, p = ps1.power_tail(*v)
    assert abs(p - 1) < 1e-9 and abs(tail - 4 * abs(v[2] - v[1])) < 1e-12
    v = [3 - 5.0 * o**-2.5 for o in (6, 8, 10)]
    tail, p = ps1.power_tail(*v)
    assert abs(p - 2.5) < 1e-8 and abs(tail - 5.0 * 10**-2.5) < 1e-12
    assert ps1.power_tail(1.0, 2.0, 2.9) == (None, None)       # does not shrink fast enough for any p > 0
    assert ps1.power_tail(1.0, 2.0, 1.5) == (None, None)       # changes sign


def _fake_rows(tmp_path, factor):
    base = {"N": 1, "N_d": 1, "E": "-2.13", "chunk": ps1.CHUNK, "noise_eps": ps1.NOISE_EPS, "norm_ratio": 1.0,
            "hermiticity_max_dev": 0.0, "hermiticity_scale": 1.0, "seconds": 0}
    for (o, d, n), herm in ps1.PRODUCTION.items():
        f = factor(o, n)
        rows = {x: {"row": -0.01 * f, "row_noise": -0.01 * f, "asymmetry": 0.0, "QQ": -1.0, "QpQp": -1.0,
                    "QpQ": -0.9} for x in ps1.ROWS}
        e = dict(base, omega=o, omega_d=d, quadrature_n=n, hermiticity=herm, rows=rows)
        if not herm:
            e["hermiticity_max_dev"] = None
        (tmp_path / ps1.row_file((o, d, n)).name).write_text(json.dumps(e))


def test_rule_on_synthetic_rows(tmp_path):
    _fake_rows(tmp_path, lambda o, n: 1 - 1.0 / o + (1e-4 if n == 10 else 0))
    out, _ = ps1.apply_rule(ps1.load_rows(tmp_path))
    assert all(out["checks"].values())
    r = out["rows"]["3Po"]
    d10 = -0.01 * (1.0 / 8 - 1.0 / 10)
    assert r["has_value"] and math.isclose(r["parts"]["basis"], 4 * abs(d10), rel_tol=1e-9)
    assert math.isclose(r["parts"]["order"], 2 * 0.01 * 1e-4, rel_tol=1e-6)
    assert math.isclose(out["sum"]["value"], 4 * r["value"]) and math.isclose(out["sum"]["u"], 4 * r["u"])
    # steps that do not shrink: check 6 fails, no value
    _fake_rows(tmp_path, lambda o, n: {6: 1.0, 8: 1.1, 10: 1.2}[o])
    out, _ = ps1.apply_rule(ps1.load_rows(tmp_path))
    assert not out["rows"]["3Po"]["has_value"] and not out["sum"]["has_value"]


def test_rule_refuses_missing_or_foreign_rows(tmp_path):
    _fake_rows(tmp_path, lambda o, n: 1.0 - 1.0 / o)
    (tmp_path / ps1.row_file(ps1.VALUE_ROW).name).unlink()
    with pytest.raises(SystemExit):
        ps1.load_rows(tmp_path)
    with pytest.raises(SystemExit):
        ps1.run_row(7, 5, 8, False, tmp_path / "x.json")         # not a production row


def _committed():
    return (W5 / "ps1_value.json").exists() and all((W5 / "ps1_rows" / ps1.row_file(k).name).exists()
                                                     for k in ps1.PRODUCTION)


@pytest.mark.skipif(not _committed(), reason="rule PS1's rows and value are not committed yet")
def test_committed_value_and_comparison_are_reproduced():
    out, lines = ps1.apply_rule(ps1.load_rows())
    assert out == json.loads((W5 / "ps1_value.json").read_text())
    assert "\n".join(lines) + "\n" == (W5 / "ps1_value_output.txt").read_text()
    res = subprocess.run([sys.executable, str(W5 / "compare_ps1.py")], capture_output=True, text=True, check=True)
    committed = (W5 / "compare_ps1_output.txt").read_text().splitlines()
    produced = res.stdout.splitlines()
    # the committed output was made with --sources; that one line is the only difference allowed
    assert [x for x in committed if not x.startswith("Source lines")] == produced


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    import compare_ps1
    assert compare_ps1.check_sources(os.environ["W5_SOURCES"]) == []


# ---------------------------------------------------------------- rule PS2 (the Q_D rows)

import ps2_qd_rows_p as ps2  # noqa: E402


def test_qd_tensor_and_its_split():
    """Q_D is symmetric and traceless, equals (delta/r^3 - 3 r r/r^5)/2, and Q_D x Psi splits exactly (identity
    `30`, W3's el3_p_sym.parts) with the factors 20/3, 6, 1."""
    import el3_p_sym as eps
    rng = np.random.default_rng(3)
    x = rng.standard_normal((6, 3))
    r = np.linalg.norm(x, axis=1)
    Q = ps.qd_tensor(x, r)
    want = 0.5 * (np.eye(3)[None] / r[:, None, None] ** 3 - 3 * np.einsum("ni,nj->nij", x, x) / r[:, None, None] ** 5)
    assert np.allclose(Q, want)
    assert np.allclose(np.einsum("nii->n", Q), 0) and np.allclose(Q, Q.transpose(0, 2, 1))
    psi = rng.standard_normal((6, 3))
    X = np.einsum("nij,nk->nijk", Q, psi)
    T1, T2, T3 = eps.parts(X)
    assert np.allclose(eps.rebuild(T1, T2, T3), X)
    lhs = np.einsum("nijk,nijk->n", X, X)
    rhs = (ps.QD_FACTOR["3Po"] * np.einsum("ni,ni->n", T1, T1) + ps.QD_FACTOR["3Do"] * np.einsum("nij,nij->n", T2, T2)
           + ps.QD_FACTOR["3Fo"] * np.einsum("nijk,nijk->n", T3, T3))
    assert np.allclose(lhs, rhs)


def test_ps2_refuses_missing_or_foreign_rows(tmp_path):
    with pytest.raises(SystemExit):
        ps2.load_rows(tmp_path)
    with pytest.raises(SystemExit):
        ps2.run_row(7, 5, 3, 8, tmp_path / "x.json")


def _committed2():
    return (W5 / "ps2_value.json").exists() and all((W5 / "ps2_rows" / ps2.row_file(k).name).exists()
                                                     for k in ps2.PRODUCTION)


@pytest.mark.skipif(not _committed2(), reason="rule PS2's rows and value are not committed yet")
def test_ps2_committed_value_and_comparison_are_reproduced():
    out, lines = ps2.apply_rule(ps2.load_rows())
    assert out == json.loads((W5 / "ps2_value.json").read_text())
    assert "\n".join(lines) + "\n" == (W5 / "ps2_value_output.txt").read_text()
    res = subprocess.run([sys.executable, str(W5 / "compare_ps2.py")], capture_output=True, text=True, check=True)
    committed = (W5 / "compare_ps2_output.txt").read_text().splitlines()
    assert [x for x in committed if not x.startswith("Source lines")] == res.stdout.splitlines()


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_ps2_cited_source_lines():
    import compare_ps2
    assert compare_ps2.check_sources(os.environ["W5_SOURCES"]) == []
