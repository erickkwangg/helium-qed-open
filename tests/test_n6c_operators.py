"""Task N6c, step 4 (start, checker): kernel algebra of the transcribed alpha^6 operators and their frozen-core limits."""

import json
import pathlib

import sympy as sp

D = pathlib.Path(__file__).resolve().parents[1] / "helium" / "derivation" / "n6c"


def test_kernel_algebra():
    X = sp.symbols("x1:4", real=True)
    r = sp.sqrt(sum(v**2 for v in X))
    rh = [v / r for v in X]
    d = sp.eye(3)
    A = sp.Matrix(3, 3, lambda i, j: d[i, j] + rh[i] * rh[j])
    assert sp.simplify(A * A - sp.Matrix(3, 3, lambda i, j: d[i, j] + 3 * rh[i] * rh[j])) == sp.zeros(3, 3)
    K = sp.Matrix(3, 3, lambda i, j: (X[i] * X[j] - 3 * d[i, j] * r**2) / r)
    assert [sp.simplify(sum(sp.diff(K[i, j], X[j]) for j in range(3))) for i in range(3)] == [0, 0, 0]


def test_committed_limits():
    res = json.loads((D / "n6c_operators.json").read_text())
    assert res["classT_frozen_limit"] == "Z**2/4"
    assert res["dHA_first_term_frozen_limit"] == "Z**2/12"
