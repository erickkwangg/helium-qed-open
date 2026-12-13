"""Tests for task X1, step 1 (helium/derivation/a7-nonradiative/x1/).

They check the building blocks of the kernel algebra (angular averages in d dimensions, the
polarization sum, the radial integral and its normalization), the two eigenstate identities the
derivation starts from (on a random finite matrix model), that the derivation is sensitive to
its inputs, and that the committed output is what low_energy.py prints.
"""

import importlib.util
import pathlib
import sys

import numpy as np
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
X1 = ROOT / "helium" / "derivation" / "a7-nonradiative" / "x1"


def load(name):
    sys.path.insert(0, str(X1))
    spec = importlib.util.spec_from_file_location(name, X1 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


kn = load("kernels")
dimreg = load("dimreg")
le = load("low_energy")


def test_angular_average_rank2_and_rank4():
    a, b, n = kn.vec("Q"), kn.vec("s"), kn.vec("n")
    expr = kn.dot(n, a) * kn.dot(n, b)
    assert sp.simplify(kn.angular_average(expr) - kn.dot(a, b) / kn.d) == 0
    expr4 = kn.dot(n, a) ** 4
    want = 3 * kn.dot(a, a) ** 2 / (kn.d * (kn.d + 2))
    assert sp.simplify(kn.angular_average(expr4) - want) == 0
    # odd powers average to zero
    assert kn.angular_average(kn.dot(n, a) ** 3) == 0


def test_polarization_sum_is_transverse_projector():
    e1, e2, n, a, b = (kn.vec(x) for x in ("e1", "e2", "n", "Q", "s"))
    got = kn.polarization_sum(kn.dot(e1, a) * kn.dot(e2, b))
    want = kn.dot(a, b) - kn.dot(n, a) * kn.dot(n, b)
    assert sp.expand(got - want) == 0
    # the angular average of the projector's trace part is (d-1)/d
    avg = kn.angular_average(kn.polarization_sum(kn.dot(e1, a) * kn.dot(e2, a)))
    assert sp.simplify(avg - (kn.d - 1) / kn.d * kn.dot(a, a)) == 0


def test_radial_integral_normalization():
    pole, fin = dimreg.finite_part(dimreg.radial_log_integral())
    assert sp.simplify(pole - 1 / (8 * sp.pi**2)) == 0
    assert sp.simplify(fin - (dimreg.L + 2) / (8 * sp.pi**2)) == 0


def test_eigenstate_identities_on_random_matrices():
    rng = np.random.default_rng(7)
    n = 12
    m = rng.normal(size=(n, n))
    H = m + m.T
    E, vecs = np.linalg.eigh(H)
    phi, E0 = vecs[:, 3], E[3]
    A = rng.normal(size=(n, n))
    B = rng.normal(size=(n, n))
    one = np.eye(n)
    HE = H - E0 * one

    def ev(X):
        return phi @ X @ phi

    def c(X, Y):
        return X @ Y - Y @ X

    lhs1 = ev(A @ HE @ B) + ev(B @ HE @ A)
    rhs1 = ev(c(A, c(H, B)))
    assert abs(lhs1 - rhs1) < 1e-9 * (1 + abs(lhs1))
    HE3 = HE @ HE @ HE
    lhs3 = ev(A @ HE3 @ B) + ev(B @ HE3 @ A)
    rhs3 = ev(c(c(A, H), c(H, c(H, B))))
    assert abs(lhs3 - rhs3) < 1e-9 * (1 + abs(lhs3))


def test_e_l2_coefficients():
    coeffs, _ = le.e_l2()
    d = kn.d
    assert sp.simplify(coeffs["b1"] + (d - 1) / d) == 0
    assert sp.simplify(coeffs["b2"] - (d - 1) / d) == 0
    assert coeffs["b3"] == 0
    got = le.to_L(coeffs)
    L = dimreg.L
    assert sp.simplify(got["b1"] - (-sp.Rational(20, 9) - sp.Rational(4, 3) * L)) == 0


def test_derivation_is_sensitive_to_the_transverse_projector(monkeypatch):
    # Replacing the transverse Breit current by a non-transverse one (no q^i q^j / q^2 term)
    # must change the result: the comparison with PYP20 is not vacuous.
    lkn = le.kn  # the kernels module that low_energy.py imported
    orig = lkn.apply_elementary
    original, _ = le.e_l2()

    def patched(e, p1, p2):
        if e[0] == "BT":
            _, ev, q = e
            return -lkn.dot(ev, p2) / lkn.dot(q, q), p1 + q, p2 - q
        return orig(e, p1, p2)

    monkeypatch.setattr(lkn, "apply_elementary", patched)
    changed, _ = le.e_l2()
    assert any(sp.simplify(changed[k] - original[k]) != 0 for k in ("b1", "b2", "b3"))


def test_committed_output_matches_a_fresh_run(tmp_path, monkeypatch):
    # Regenerates low_energy_output.txt (about 2 minutes) and compares it with the committed file.
    committed = (X1 / "low_energy_output.txt").read_text()
    monkeypatch.setattr(le, "HERE", tmp_path)
    le.main()
    fresh = (tmp_path / "low_energy_output.txt").read_text()
    assert fresh == committed
    assert "difference 0" in committed and committed.count("difference 0") == 9
