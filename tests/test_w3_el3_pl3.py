"""W3 run 6: tests of the E_L3 response of helium 2^3S (helium/w3/el3_pl3.py), its He+-like tail (el3_tail.py) and
rule E3a's logic (el3_rule.py). No value of E_L3 is formed or compared here: the helium rows are a small
debugging basis and the stored trial row."""
import json
import pathlib
import subprocess
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))

G3, F3, A3 = 0.0325696245, 2.12158980715, -49.7681585        # our values under rules G3, F3, A3 (2^3S)


@pytest.fixture(scope="module")
def small_row(tmp_path_factory):
    """A debugging row: state at Omega_S = 6, Omega_P = Omega_D = 3, six rungs (5 ... 160), order 6."""
    out = tmp_path_factory.mktemp("el3") / "small.json"
    subprocess.run([sys.executable, str(ROOT / "helium/w3/el3_pl3.py"), "build", "--omega-s", "6", "--omega-p", "3",
                    "--omega-d", "3", "--rungs", "5", "--extra", "0", "--order", "6", "--workers", "2", "--out", str(out)],
                   check=True, capture_output=True)
    return json.loads(out.read_text())


def test_moments_on_arrays():
    """el3_a3.moments (run 5's version failed on its first call: an einsum numpy rejects): its five sums against
    explicit loops, for random fields."""
    import el3_a3
    rng = np.random.default_rng(11)
    n = 5
    psi, grad, hess = rng.normal(size=n), rng.normal(size=(n, 6)), rng.normal(size=(n, 6, 6))
    hess = hess + np.transpose(hess, (0, 2, 1))
    x1, x2 = rng.normal(size=(n, 3)), rng.normal(size=(n, 3))
    got = el3_a3.moments(psi, grad, hess, x1, x2)
    t, S, w, u, d, v = el3_a3.pieces(psi, grad, hess, x1, x2, *el3_a3.potential_gradients(x1, x2))
    for i in range(n):
        tt = sum(t[i, a, b] * t[i, a, b] for a in range(3) for b in range(3))
        tS = sum(t[i, a, b] * S[i, a, b] for a in range(3) for b in range(3))
        SS = sum(S[i, a, b] * S[i, a, b] for a in range(3) for b in range(3))
        dot = lambda p, q: sum(p[i, a] * q[i, a] for a in range(3))          # noqa: E731
        assert got["m0"][i] == pytest.approx(3 * tt - 2 * dot(w, d), rel=1e-12)
        assert got["m1"][i] == pytest.approx(3 * tS - 2 * dot(w, v), rel=1e-12)
        assert got["m2"][i] == pytest.approx(3 * SS - 2 * dot(u, v), rel=1e-12)
        assert got["ud"][i] == pytest.approx(dot(u, d), rel=1e-12) and got["wv"][i] == pytest.approx(dot(w, v), rel=1e-12)


def test_tensor_contraction():
    """T(a, b):M = a.M.b for a symmetric traceless M, with de_states' tensor T(a, b) = (ab + ba)/2 - delta a.b/3:
    the identity behind the 3D source vector."""
    rng = np.random.default_rng(3)
    for _ in range(5):
        a, b, M = rng.normal(size=3), rng.normal(size=3), rng.normal(size=(3, 3))
        M = 0.5 * (M + M.T) - np.eye(3) * np.trace(M) / 3
        T = 0.5 * (np.outer(a, b) + np.outer(b, a)) - np.eye(3) * (a @ b) / 3
        assert np.sum(T * M) == pytest.approx(a @ M @ b, rel=1e-12, abs=1e-14)


def test_components_d_equal_serial():
    """The 3D matrices built on two cores are de_states.build_components_de's, entry by entry (exact rationals)."""
    import de_states as de
    import el3_pl3
    basis = el3_pl3.d_family(2, ["10"]) + el3_pl3.d_family(1, ["40"], xchannel=True)[-4:]
    par = el3_pl3.components_d(basis, workers=2)
    ser = de.build_components_de(basis, sigma=-1)
    n = len(basis)
    assert n > 30 and {k for k, _ in basis} == {"11", "12"}
    for A, B in zip(par, ser):
        assert all(A[i, j] == B[i, j] for i in range(n) for j in range(n))


def test_small_row_checks_and_closures(small_row):
    """Both channels on a small basis: the built-in checks, and the three closures against our G_3, F_3, A_3. The
    closures test the normalization of both channels, the factors 3 and -2 and every sign at once: G_3 is a
    difference of two terms near 1.4 that leaves 0.033."""
    r = small_row
    assert r["N_P"] == 136 and r["N_D"] == 156
    assert max(r["check1_d_quadrature_error"].values()) < 1e-6
    assert max(abs(v) for v in r["check3_P_spectrum_minus_solve_relative"]) < 1e-8
    assert max(abs(v) for v in r["check3_D_spectrum_minus_solve_relative"]) < 1e-8
    assert abs(r["trk"] - 2) < 0.02
    assert abs(r["closure_G3"] - G3) < 0.001
    assert abs(r["closure_F3"] / F3 - 1) < 0.05
    assert abs(r["closure_A3"] / A3 - 1) < 0.03
    tau2 = 3 * sum(v * v for v in r["tau"]) / (10 * r["s"])
    assert tau2 > 1.0                                    # each of the two terms of G_3 is far larger than G_3


def test_small_row_identity(small_row):
    """Check 5: S = (H - E) t state by state for the lowest 3D pseudostates, v = (H - E) d for the lowest 3P ones
    (exact only for a complete basis and an exact state), and the direct form with the k^2 and k terms subtracted
    against the commutator form at small k."""
    import el3_pl3
    r = small_row
    low = r["check5_lowest_states"]
    assert all(abs(x - 1) < 0.08 for x in low["D"]["sigma_over_omega_tau"])
    assert all(abs(x - 1) < 0.03 for x in low["P"]["alpha_v_over_omega_beta_d"])
    om, W = el3_pl3.weights(r)
    ks = np.array([0.1, 1.0, 3.0])
    kpt = el3_pl3.kpt(om, W, ks)
    direct = el3_pl3.direct_kpt(r, ks, r["closure_G3"], r["closure_F3"])     # this basis's own G_3, F_3
    assert np.all(np.abs(direct - kpt) < 0.08 * np.abs(kpt))                 # 3 to 4 per cent on this small basis
    assert np.all(kpt < 0) and el3_pl3.low_integral(om, W, 10.0) < 0
    # the same identity with sigma, alpha^v replaced by omega tau, omega beta^d is exact in any basis (algebra):
    # it tests direct_kpt against the weights' form
    s = r["s"]
    ta, omd = np.array(r["tau"]), np.array(r["omegas_D"])
    aw, be, omp = np.array(r["alpha_w"]), np.array(r["beta_d"]), np.array(r["omegas_P"])
    f_own = (3 * np.sum(ta**2 * omd) - 6 * np.sum(aw * be * omp)) / (10 * s)
    W2 = np.concatenate([6 * (omp * aw) * (omp * be), -3 * (omd * ta)**2]) / (10 * s)
    want = el3_pl3.kpt(np.concatenate([omp, omd]), W2, ks)
    assert np.allclose(el3_pl3.direct_kpt(r, ks, r["closure_G3"], f_own), want, rtol=1e-7, atol=1e-9)


def test_tail_module():
    """He+(1s): the constants at Z = 2, the tail integral at two quadrature orders, and the two routes to the
    leading tail coefficient (from the integral, which uses run 1's E_L3(He+), and from the response itself)."""
    import el3_tail
    c = el3_tail.hydrogen_constants()
    assert (c["G"], c["F"], c["A"]) == (0.0, 2.0, -48.0)
    assert c["B"] == pytest.approx(8 * 2**0.5 * 2**5, rel=1e-12) and c["C"] == -512.0
    for K in (300.0, 3000.0):
        assert el3_tail.t_hydrogen(K, 40) == pytest.approx(el3_tail.t_hydrogen(K, 32), abs=1e-8)
    K = 1e4
    from_integral = K**0.5 * el3_tail.t_hydrogen(K) / 2
    from_response = K**1.5 * el3_tail.w_hydrogen(K)
    assert from_integral < 0 and abs(from_integral / from_response - 1) < 0.05


def test_rule_e3a_logic():
    """Rule E3a on the stored trial row used for every pair: the estimate of that row, zero basis steps, and no
    value (check C5 cannot pass with zero basis steps: the deviation in A is far above the fit's instability);
    no value for a missing row or a failed built-in check."""
    import el3_rule
    T = json.loads((ROOT / "helium/w3/el3_pl3_rows/S8_P5_D5.json").read_text())
    c, cu = el3_rule.load_constants()
    names = sorted({n for pair in el3_rule.PAIRS.values() for n in pair})
    rows = {n: T for n in names}
    out = el3_rule.apply_rule(rows, c, cu)
    assert out["est_V"] == pytest.approx(-1094.4705, abs=2e-4)
    assert out["budget"]["(a) Omega_P and Omega_D"] == 0 and out["budget"]["(b) Omega_S"] == 0
    assert out["budget"]["(f) tail forms and grids"] == pytest.approx(0.4777, abs=2e-3)
    assert out["value"] is None and "G3" in out["why"] and "A" in out["why"]["G3"]
    assert el3_rule.apply_rule({n: T for n in names[:-1]}, c, cu)["why"]["missing rows"] == [names[-1]]
    bad = dict(T)
    bad["check3_D_spectrum_minus_solve_relative"] = [2e-7, 0.0, 0.0]
    assert "G1" in el3_rule.apply_rule({**rows, "S10_D7": bad}, c, cu)["why"]
