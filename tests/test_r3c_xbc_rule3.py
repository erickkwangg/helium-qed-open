"""R3c (blind checker), run 27: rule XBC-3 for X_B (helium/checks/r3c/xbc_rule3.py, NOTES.md 8bh).

1. BorderX.solve_x equals the dense float formula 2 w b_R,e^T A_e^-1 b_e on a small ladder with made-up border elements
   (A_e = [[A, -a], [-a^T, -alpha]], b_e = [b; beta0], b_R,e = [b_R; beta_R]); its plain value equals 2 w b_R^T A^-1 b, and its
   chi0-only E_B equals w b_e^T A_e^-1 b_e.
2. The rule on made-up points: a passing set gives V = F(14; 10; D4) and u = the sum of its parts; each new check fails alone.
Nothing here reads a published or lead value, and no X_B of a real basis is formed.
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import run_ebc  # noqa: E402
import xbc_rule1 as xr  # noqa: E402
import xbc_rule3 as x3  # noqa: E402


def test_solve_x_equals_dense_formula():
    import flint
    basis = run_ebc.ladder_basis(2, +1, ())
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    der = x3.BorderX(prims)
    n = len(prims)
    E = "-2.1752293782"
    flint.ctx.prec = 128
    pi2 = float((flint.arb.pi() ** 2).mid())
    S = np.array([[float(der.S[i, j].mid()) for j in range(n)] for i in range(n)])
    H = np.array([[float(der.H[i, j].mid()) for j in range(n)] for i in range(n)])
    A = (float(E) * S - H) * pi2
    rng = np.random.default_rng(5)
    el = {"b": rng.standard_normal(n), "a": rng.standard_normal(n), "bR": rng.standard_normal(n), "alpha": 3.7,
          "beta0": 0.8, "betaR": -0.45}
    Ae = np.block([[A, -el["a"][:, None]], [-el["a"][None, :], -np.array([[el["alpha"]]])]])
    be = np.concatenate([el["b"], [el["beta0"]]])
    bRe = np.concatenate([el["bR"], [el["betaR"]]])
    ce = np.linalg.solve(Ae, be)
    ref_x = 2 * x3.W * bRe @ ce
    ref_plain = 2 * x3.W * el["bR"] @ np.linalg.solve(A, el["b"])
    ref_eb = x3.W * be @ ce
    x, plain, eb, d = der.solve_x(E, list(range(n)), [el])[0]
    assert x == pytest.approx(ref_x, rel=1e-9)
    assert plain == pytest.approx(ref_plain, rel=1e-9)
    assert eb == pytest.approx(ref_eb, rel=1e-9)
    assert d == pytest.approx(ce[-1], rel=1e-9)
    # a subset solve is the same formula on the sub-block
    idx = list(range(0, n, 2))
    sub = {k: (v[idx] if isinstance(v, np.ndarray) else v) for k, v in el.items()}
    Ae2 = np.block([[A[np.ix_(idx, idx)], -sub["a"][:, None]], [-sub["a"][None, :], -np.array([[el["alpha"]]])]])
    ce2 = np.linalg.solve(Ae2, np.concatenate([sub["b"], [el["beta0"]]]))
    x2 = der.solve_x(E, idx, [el])[0][0]
    assert x2 == pytest.approx(2 * x3.W * np.concatenate([sub["bR"], [el["betaR"]]]) @ ce2, rel=1e-9)


def _made_up(t9=-2e-7, t10=-1e-7, t11=-5e-8, dq11=1e-12, c16=3e-8):
    V = -0.0463
    F = {10: V, 9: V - t10, 8: V - t10 - t9}
    F[7], F[6] = F[8] + 4e-7, F[8] + 1.2e-6
    P = {f"F14_n{n}": [F[n], 1e-10, F[n] + 1e-5, -0.0187, 1.0] for n in xr.NS}
    for k, dv in enumerate((8e-7, 2e-7, 5e-8, 1.2e-8)):
        P[f"F14_n10_D{k}"] = [V - sum((8e-7, 2e-7, 5e-8, 1.2e-8)[k:]), 1e-10, -0.04, -0.0187, 1.0]
    P["F10_n10"] = [V - 9e-8, 1e-10, -0.04, -0.0187, 1.0]
    P["F12_n10"] = [V - 4e-8, 1e-10, -0.04, -0.0187, 1.0]
    P["Fq14_n10"] = [V + 1e-11, 0.0, -0.04, -0.0187, 1.0]
    P["G7 seed-11 noise"] = [2e-10, 0.0]
    P["C11"] = [V + t11, 1e-6, -0.04, -0.0187, 1.0]
    P["C11'"] = [V + t11 + dq11, 0.0, -0.04, -0.0187, 1.0]
    P["C16"] = [V + c16, 1e-10, -0.04, -0.0187, 1.0]
    x1 = {k: [P[k][2]] for k in P if k.startswith(("F", "C")) and k != "C11'"}
    eb1 = {"F14_n10": [-0.0187], "C11": [-0.0187]}
    return P, {"made up": True}, x1, eb1


def test_rule_passes_and_u_is_the_sum_of_its_parts():
    P, c, x1, eb1 = _made_up()
    r = x3.apply(P, c, x1, eb1)
    assert all(r["guards"].values()), r["guards"]
    assert r["value"] == P["F14_n10"][0]
    assert r["parts of u"]["degree"] == pytest.approx(10 * 2e-7, rel=1e-9)
    assert r["u"] == pytest.approx(sum(r["parts of u"].values()), rel=1e-12)


def test_rule_fails_on_each_new_check():
    for kw, guard in ((dict(t11=-3.1e-7), "G2'' |t11| <= 1.5 max(|t9|, |t10|)"),
                      (dict(dq11=3e-7), "G8 |C11' - C11| <= 0.1 u"),
                      (dict(c16=5e-6), "G6 |C16 - V| <= u")):
        P, c, x1, eb1 = _made_up(**kw)
        r = x3.apply(P, c, x1, eb1)
        assert r["value"] is None and not r["guards"][guard], (guard, r["guards"])
    P, c, x1, eb1 = _made_up()
    x1["F14_n8"] = [x1["F14_n8"][0] * (1 + 1e-9)]
    r = x3.apply(P, c, x1, eb1)
    assert r["value"] is None and not r["guards"]["G5 consistent"]
