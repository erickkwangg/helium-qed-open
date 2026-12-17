"""R3c (blind checker), run 28: rule DD-2's solver and rule (NOTES.md 8bk). dd_rule2.ExtDerivD (Schur complement in arb, any subset
of the border) equals the dense float formula on a tiny 3D-even basis with made-up border elements, and its derivative equals a
central difference; the rule on made-up points gives a value, and no value when the unseen check step grows."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import dd_rule2  # noqa: E402
import de  # noqa: E402


def _dense(A, Kd, el, J, w):
    n = A.shape[0]
    k = len(J)
    Ae = np.zeros((n + k, n + k))
    Ke = np.zeros((n + k, n + k))
    Ae[:n, :n], Ke[:n, :n] = A, Kd
    for x, jx in enumerate(J):
        Ae[:n, n + x] = Ae[n + x, :n] = -el["a"][jx]
        Ke[:n, n + x] = Ke[n + x, :n] = el["m"][jx]
        for y, jy in enumerate(J):
            Ae[n + x, n + y] = -el["alpha"][jx, jy]
            Ke[n + x, n + y] = el["mu"][jx, jy]
    be = np.concatenate([el["b"], el["beta"][0][J]])
    b1e = np.concatenate([el["b1"], el["beta"][1][J]])
    c = np.linalg.solve(Ae, be)

    def E(lam):
        bl = be + lam * b1e
        return w * bl @ np.linalg.solve(Ae - lam * Ke, bl)
    return w * (2 * b1e @ c + c @ Ke @ c), w * be @ c, E


def _setup():
    basis = de.de_set(1, "5/2", "4/5")
    der = dd_rule2.ExtDerivD(basis)
    n = len(basis)
    import flint
    pi2 = float(flint.arb.pi().mid()) ** 2
    f = lambda M: np.array([[float(M[i, j].mid()) for j in range(n)] for i in range(n)])  # noqa: E731
    S, H, K = f(der.S), f(der.H), f(der.K)
    E, k = "-2.1752", "0.0074"
    A = (float(E) * S - H) * pi2
    Kd = (K - float(k) * S) * pi2
    rng = np.random.default_rng(5)
    nf = 4
    X = rng.standard_normal((nf, nf))
    Y = rng.standard_normal((nf, nf))
    el = {"b": rng.standard_normal(n), "b1": rng.standard_normal(n), "a": 0.3 * rng.standard_normal((nf, n)),
          "m": 0.1 * rng.standard_normal((nf, n)), "alpha": X @ X.T + 30 * np.eye(nf), "mu": 0.1 * (Y + Y.T),
          "beta": rng.standard_normal((2, nf))}
    return der, A, Kd, el, E, k, n


def test_solver_against_the_dense_formula_and_a_central_difference():
    der, A, Kd, el, E, k, n = _setup()
    idx = list(range(1, n))
    sub = dict(el)
    sub["b"], sub["b1"] = el["b"][idx], el["b1"][idx]
    sub["a"], sub["m"] = el["a"][:, idx], el["m"][:, idx]
    subsets = {"all": [0, 1, 2, 3], "two": [0, 2], "one": [3], "plain": []}
    res = der.solve(E, k, idx, dd_rule2.probe_sets(sub), subsets)
    Ai, Ki = A[np.ix_(idx, idx)], Kd[np.ix_(idx, idx)]
    for name, J in subsets.items():
        D, Ev, Ef = _dense(Ai, Ki, sub, J, dd_rule2.W)
        assert res[0][name][0] == pytest.approx(D, rel=1e-9)
        assert res[0][name][1] == pytest.approx(Ev, rel=1e-9)
        h = 1e-5
        assert D == pytest.approx((Ef(h) - Ef(-h)) / (2 * h), rel=1e-6)
        shift = max(abs(r[name][0] - res[0][name][0]) for r in res[1:])
        assert 0 < shift < 1e-9 * abs(res[0][name][0])


def test_family_columns():
    assert dd_rule2.family_cols(2) == [0, 1, 2, 3, 16, 17, 18, 19]
    assert dd_rule2.SUBSETS["psi8"] == list(range(16))
    assert dd_rule2.SUBSETS["m8"] == list(range(32))


def _made_up():
    """Points of a series whose steps turn and shrink, as D_B's did (8bf), every guard passing."""
    base = -0.0008
    steps = {5: -2e-5, 6: -6e-6, 7: -1.5e-6, 8: 4e-7, 9: 5e-7, 10: 4e-7, 11: 3e-7}
    P, v = {}, base - sum(steps.values())
    vals = {4: v}
    for om in range(5, 12):
        v += steps[om]
        vals[om] = v
    for om, x in vals.items():
        P[f"F14_O{om}_m8"] = [x, 1e-10, -0.0038, 1e-11]
        P[f"F14_O{om}_psi8"] = [0.0, 0.0, -0.0038 - 1e-6 * om, 1e-12]
        P[f"F14_O{om}_plain"] = [-0.0007 - 1e-6 * om, 1e-12, -0.0036 - 1e-6 * om, 1e-12]
    for m, d in ((5, 3e-8), (6, 2e-8), (7, 1e-8)):
        P[f"F14_O10_m{m}"] = [vals[10] + d, 1e-10, 0.0, 0.0]
    P["F10_O8_m8"] = [vals[8] - 2e-9, 1e-10, 0.0, 0.0]
    P["F12_O8_m8"] = [vals[8] - 1e-9, 1e-10, 0.0, 0.0]
    P["F14_O8_m8"] = [vals[8], 1e-10, 0.0, 0.0]
    P["F10_O6_m8"] = [vals[6] - 2e-9, 1e-10, 0.0, 0.0]
    P["Fq10_O6_m8"] = [vals[6] - 2e-9 + 1e-12, 1e-10, 0.0, 0.0]
    ed2 = {f"F14_O{om}_m8": [-0.0038 - 1e-6 * om, 1e-12, 1.0, 1.0] for om in range(4, 11)}
    dd1 = {f"F14_O{om}": [-0.0007 - 1e-6 * om, 1e-12, -0.0036 - 1e-6 * om, 1e-12] for om in range(4, 12)}
    cons = {"14 ladder4q30": {"energy strings": True, "k strings (cross, family)": True, "family strings": True,
                              "b ok": True, "elements ok": True}}
    return P, cons, ed2, dd1, vals


def test_rule_on_made_up_points():
    P, cons, ed2, dd1, vals = _made_up()
    out = dd_rule2.apply(P, cons, ed2, dd1)
    assert out["outcome"] == "value", out["guards"]
    assert out["V"] == pytest.approx(vals[10], rel=1e-14)
    u_deg = 10 * 5e-7
    u_m = 2 * 1e-8
    assert out["parts"]["degree"] == pytest.approx(u_deg, rel=1e-6)
    assert out["parts"]["m"] == pytest.approx(u_m, rel=1e-6)
    assert out["parts"]["psi"] == pytest.approx(2 * 1e-9, rel=1e-3)
    assert out["u"] == pytest.approx(u_deg + u_m + 2e-9 + 1e-12 + 1e-10, rel=1e-3)


@pytest.mark.parametrize("what", ["check grows", "repro", "store", "m grows"])
def test_rule_fails(what):
    P, cons, ed2, dd1, vals = _made_up()
    if what == "check grows":
        P["F14_O11_m8"][0] = vals[10] + 8e-7          # |t_11| = 8e-7 > 1.5 x 5e-7
    elif what == "repro":
        ed2["F14_O7_m8"][0] += 1e-9
    elif what == "store":
        cons["14 ladder4q30"]["elements ok"] = False
    else:
        P["F14_O10_m5"][0] = vals[10] + 2e-10          # mu_6 = mu_7 = -5e-11, mu_8 = -1e-10: the last m step doubles
        P["F14_O10_m6"][0] = vals[10] + 1.5e-10
        P["F14_O10_m7"][0] = vals[10] + 1e-10
    out = dd_rule2.apply(P, cons, ed2, dd1)
    assert out["outcome"].startswith("no value")
