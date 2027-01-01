"""Tests of stage D12 (helium/w5/d12_qd_uc.py, W5 run 78): an explicit u for the Q_D sources of the 2^3P spin rows.
Fast: the coefficients by a second route (the eigenvalues of -lap on degree-0 harmonics, by hand), the identity on a
few components, the field form against M A for a linear Psi, the trace with the cusp term, the symmetries, the residual's
scaling on one model at two distances, that a wrong u is caught (a scaled u leaves a 1/r^2 term), the readings on
made-up rows, the T1 part against el3_p_sym.parts, and the committed output. One slow test reruns the whole stage.
Run 90: two fast tests that E_MODEL is the record's 53-bit value, whatever precision is current at import."""

import json
import math
import sys
from itertools import product
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
for sub in ("helium/w5", "helium/w3", "helium/w2", "helium/wavefunctions", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))

import d12_qd_uc as D  # noqa: E402

OUT_JSON = W5 / "d12_qd_uc.json"
OUT_TXT = W5 / "d12_qd_uc_output.txt"


def test_constants():
    assert D.COEFFS == {"a": sp.Rational(1, 8), "b": sp.Rational(-1, 8), "c": sp.Rational(-1, 8)}
    assert D.DPS == 50 and D.Z == 2
    assert D.TS == ("1e-2", "1e-3", "1e-4", "1e-5")
    assert set(D.MODELS) == {"F1", "F2"}


def test_e_model_is_the_records_53_bit_value():
    """Run 90: E_MODEL is -2.133 rounded to 53 bits (the nearest double), the value the committed record was made
    with: its E_model field, printed at 50 digits, is that value."""
    assert D.E_MODEL._mpf_[3] <= 53
    assert D.E_MODEL == mp.mpf(-2.133)
    with mp.workdps(D.DPS):
        assert str(D.E_MODEL) == json.loads(OUT_JSON.read_text())["E_model"]


def test_e_model_does_not_depend_on_the_precision_at_import():
    """Run 90: CI imports many modules first, and one left mpmath at more digits; E_MODEL was then parsed at that
    precision, which moved one model-check number of the rerun by a unit in its last digit (the value lies 0.0006
    of a unit from the rounding midpoint). Imported after mp.dps = 50, E_MODEL must still be the 53-bit value."""
    import subprocess
    code = ("import sys, mpmath as mp; mp.mp.dps = 50; sys.path.insert(0, sys.argv[1]); "
            "import d12_qd_uc as D; print(repr(D.E_MODEL._mpf_))")
    out = subprocess.run([sys.executable, "-c", code, str(W5)], capture_output=True, text=True, check=True)
    with mp.workprec(53):
        expected = mp.mpf("-2.133")._mpf_
    assert out.stdout.strip() == repr(expected) == repr(D.E_MODEL._mpf_)


def test_coefficients_by_a_second_route():
    """-lap of a degree-0 harmonic Y_L(n) is L(L+1) Y_L/r^2 (checked here on n^l and on the L = 3 part of n n n);
    writing M and S in those harmonics gives three equations, solved here without the script's linear system."""
    x, y, z = sp.symbols("x y z", real=True)
    r = sp.sqrt(x**2 + y**2 + z**2)
    n = (x / r, y / r, z / r)
    lap = lambda f: sum(sp.diff(f, v, 2) for v in (x, y, z))
    assert sp.simplify(-lap(n[0]) - 2 * n[0] / r**2) == 0                       # L = 1
    y3 = n[0] * n[1] * n[2]                                                      # an L = 3 component (traces vanish)
    assert sp.simplify(-lap(y3) - 12 * y3 / r**2) == 0
    a, b, c = sp.symbols("a b c")
    # n^i n^j n^l = Y3 + (1/5)(d^ij n^l + d^il n^j + d^jl n^i), so -lap r^2 M has
    #   d^ij n^l: 2a - 2b,  (d^il n^j + d^jl n^i): 2c - 2b,  n^i n^j n^l: 12 b;  S has 1/2, 0, -3/2
    sol = sp.solve([2 * a - 2 * b - sp.Rational(1, 2), 2 * c - 2 * b, 12 * b + sp.Rational(3, 2)], [a, b, c])
    assert sol == {a: D.COEFFS["a"], b: D.COEFFS["b"], c: D.COEFFS["c"]}


@pytest.mark.parametrize("ijl", [(0, 0, 0), (0, 1, 2), (2, 2, 1), (1, 0, 1)])
def test_identity_on_components(ijl):
    i, j, l = ijl
    r, n = D._n()
    d = sp.eye(3)
    a, b, c = D.COEFFS.values()
    M = a * d[i, j] * n[l] + b * n[i] * n[j] * n[l] + c * (d[i, l] * n[j] + d[j, l] * n[i])
    S = sp.Rational(1, 2) * (d[i, j] * n[l] - 3 * n[i] * n[j] * n[l]) / r**2
    assert sp.simplify(-D._lap(M) - S) == 0


def _linear_model(A, B=None):
    """Psi^k = r^l A^{lk} (+ |r| r^l B^{lk}) with r = r1 - r2, and its gradients, as plain callables."""
    def psi(*q):
        rv = [q[i] - q[3 + i] for i in range(3)]
        rr = mp.sqrt(sum(v * v for v in rv))
        out = [sum(rv[l] * A[l][k] for l in range(3)) for k in range(3)]
        if B is not None:
            out = [out[k] + rr * sum(rv[l] * B[l][k] for l in range(3)) for k in range(3)]
        return out

    def grad(*q):
        rv = [q[i] - q[3 + i] for i in range(3)]
        rr = mp.sqrt(sum(v * v for v in rv))
        g = []
        for k in range(3):
            row = []
            for i in range(3):
                dri = A[i][k]
                if B is not None:
                    dri += rv[i] / rr * sum(rv[l] * B[l][k] for l in range(3)) + rr * B[i][k]
                row.append(dri)
            g.append(row + [-v for v in row])                    # d/dr1 = d_r, d/dr2 = -d_r
        return g
    return psi, grad


def test_field_form_equals_M_A_for_a_linear_psi():
    mp.mp.dps = 30
    rng = np.random.default_rng(1)
    A = [[mp.mpf(float(v)) for v in row] for row in rng.normal(size=(3, 3))]
    f_psi, f_grad = _linear_model(A)
    q = [mp.mpf(v) for v in ("0.3", "-0.1", "0.4", "0.1", "0.2", "-0.25")]
    _, U = D._tensors(f_psi, f_grad, q, False)
    rv = [q[i] - q[3 + i] for i in range(3)]
    rr = mp.sqrt(sum(v * v for v in rv))
    n = [v / rr for v in rv]
    a, b, c = (mp.mpf(1) / 8, -mp.mpf(1) / 8, -mp.mpf(1) / 8)
    for i, j, k in product(range(3), repeat=3):
        dij = 1 if i == j else 0
        MA = sum((a * dij * n[l] + b * n[i] * n[j] * n[l] + c * ((i == l) * n[j] + (j == l) * n[i])) * A[l][k]
                 for l in range(3))
        assert abs(U[i, j, k] - MA) < mp.mpf("1e-25")


def test_trace_with_the_cusp_term_by_sympy():
    out = D.part_field_form(log=lambda *_: None)
    assert out == {"field_form_equals_MA": True, "trace_with_cusp_is_O_r": True,
                   "trace_with_cusp": "-(1/4) r^l B^{lk}"}


def test_symmetries():
    out = D.symmetry_check(log=lambda *_: None)
    assert set(out) == {"exchange_odd", "parity_odd", "rotation"}
    assert max(out.values()) < 1e-30


def _max_residual(f_psi, f_grad, t, region, mode, direction=("1", "2", "-2")):
    mp.mp.dps = D.DPS
    t = mp.mpf(t)
    m = D._unit(direction)
    if region == "coalescence":
        R = [mp.mpf(v) for v in D.R_FIXED]
        q = [R[i] + t * m[i] / 2 for i in range(3)] + [R[i] - t * m[i] / 2 for i in range(3)]
    else:
        q = [t * m[i] for i in range(3)] + [mp.mpf(v) for v in D.R2_FIXED]
    rho = D.residual(f_psi, f_grad, q, mode, t * mp.mpf("1e-8"))
    return float(max(abs(v) for v in rho.values()))


def test_residual_scaling_on_one_model():
    f_psi, f_grad = D._model_functions(D.MODELS["F1"])
    x3, x4 = (_max_residual(f_psi, f_grad, t, "coalescence", "none") for t in ("1e-3", "1e-4"))
    assert 0.9 < (x4 * 1e-8) / (x3 * 1e-6) < 1.1 and x4 * 1e-8 > 0.05            # X ~ 1/t^2
    u3, u4 = (_max_residual(f_psi, f_grad, t, "coalescence", "uD") for t in ("1e-3", "1e-4"))
    assert 0.9 < (u4 * 1e-4) / (u3 * 1e-3) < 1.1                                  # u_D leaves ~ 1/t
    assert u4 * 1e-8 < 1e-3 * x4 * 1e-8                                           # no 1/t^2 left
    n3, n4 = (_max_residual(f_psi, f_grad, t, "nucleus", "U") for t in ("1e-3", "1e-4"))
    assert 0.8 < (n4 * 1e-8) / (n3 * 1e-6) < 1.25                                 # without w: 1/r1^2
    w3, w4 = (_max_residual(f_psi, f_grad, t, "nucleus", "uD") for t in ("1e-3", "1e-4"))
    assert w4 * 1e-4 < 0.2 * w3 * 1e-3                                            # with w: bounded


def test_a_wrong_u_is_caught(monkeypatch):
    """u_D scaled by 0.9 leaves a tenth of X's 1/r^2 term: the residual check has teeth."""
    f_psi, f_grad = D._model_functions(D.MODELS["F1"])
    good = _max_residual(f_psi, f_grad, "1e-4", "coalescence", "uD")
    x = _max_residual(f_psi, f_grad, "1e-4", "coalescence", "none")
    orig = D._tensors

    def scaled(*args, **kw):
        X, U = orig(*args, **kw)
        return X, {key: 0.9 * v for key, v in U.items()}
    monkeypatch.setattr(D, "_tensors", scaled)
    bad = _max_residual(f_psi, f_grad, "1e-4", "coalescence", "uD")
    assert bad > 100 * good
    assert 0.08 < bad / x < 0.12


def _rows(values_t1, values_t2):
    return [{"t": t, "max_abs": 1.0, "max_abs_t1": 1.0, "t1_times": a, "t2_times": b,
             "T1_t1_times": a, "T1_t2_times": b} for t, a, b in zip(D.TS, values_t1, values_t2)]


def test_readings_on_made_up_rows():
    settle = _rows([10, 100, 1000, 10000], [0.1, 0.1, 0.1, 0.1])        # a 1/t^2 term
    one_over_t = _rows([0.06, 0.06, 0.06, 0.06], [6e-4, 6e-5, 6e-6, 6e-7])
    bounded = _rows([1e-3, 1e-4, 1e-5, 1e-6], [1e-5, 1e-7, 1e-9, 1e-11])
    good = {"coalescence/none": settle, "coalescence/U": one_over_t, "coalescence/uD": one_over_t,
            "nucleus/none": bounded, "nucleus/U": settle, "nucleus/uD": bounded}
    r = D.readings({"F": good})["F"]
    assert all(r.values()) and len(r) == 8
    bad = dict(good, **{"coalescence/uD": settle})                          # u_D leaving 1/t^2
    r = D.readings({"F": bad})["F"]
    assert not r["coalescence: u_D leaves at most t^-1"] and not r["coalescence: T1 part of u_D's rho at most t^-1"]
    bad = dict(good, **{"nucleus/uD": settle})
    assert not D.readings({"F": bad})["F"]["nucleus: u_D leaves at most t^-1"]
    bad = dict(good, **{"nucleus/U": bounded})                              # then the reading 'w needed' fails
    assert not D.readings({"F": bad})["F"]["nucleus: U_tl leaves t^-2 (w needed)"]


def test_t1_part_matches_el3_p_sym():
    import el3_p_sym as eps
    rng = np.random.default_rng(3)
    X = rng.normal(size=(3, 3, 3))
    X = X + X.transpose(1, 0, 2)
    X -= np.einsum("ij,k->ijk", np.eye(3), np.einsum("llk->k", X)) / 3       # symmetric traceless in (i, j)
    T1, _, _ = eps.parts(X[None])
    mine = D.t1_part({(i, j, k): X[i, j, k] for i, j, k in product(range(3), repeat=3)})
    assert np.allclose(T1[0], mine, rtol=0, atol=1e-14)


def test_committed_record():
    out = json.loads(OUT_JSON.read_text())
    assert out["stage"] == "D12" and out["run"] == 78 and out["all_pass"] is True
    assert out["ansatz"]["solution"] == {"a": "1/8", "b": "-1/8", "c": "-1/8"} and out["ansatz"]["rank"] == 3
    assert out["ansatz"]["identity_all_27"] and out["ansatz"]["traceless"] and out["ansatz"]["symmetric"]
    assert out["ansatz"]["control_QB_E_k"] == ["1"]
    assert out["field_form"]["field_form_equals_MA"] and out["field_form"]["trace_with_cusp_is_O_r"]
    assert max(out["symmetries"].values()) < 1e-30
    assert set(out["readings"]) == {"F1", "F2"}
    assert all(all(r.values()) for r in out["readings"].values())
    for name in ("F1", "F2"):
        mc = out["model_check"][name]
        x = mc["coalescence/none"][-1]["t2_times"]
        u = mc["coalescence/uD"][-1]["t2_times"]
        assert x > 0.1 and u < 1e-5 * x                    # the 1/r^2 term is gone at t = 1e-5
    txt = OUT_TXT.read_text()
    assert "all parts pass: True" in txt and "solution [{a: 1/8, b: -1/8, c: -1/8}]" in txt


@pytest.mark.slow
def test_whole_stage_reproduces_the_committed_record(tmp_path, monkeypatch):
    monkeypatch.setattr(D, "OUT_JSON", tmp_path / "d12.json")
    assert D.main() == 0
    new = json.loads((tmp_path / "d12.json").read_text())
    old = json.loads(OUT_JSON.read_text())
    for key in ("ansatz", "field_form", "symmetries", "model_check", "readings", "all_pass", "u_D", "models",
                "E_model", "dps"):
        assert new[key] == old[key], key
