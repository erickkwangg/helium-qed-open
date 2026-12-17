"""R3c (blind checker), run 12: tests of the damped coalescence function of E_D (helium/checks/r3c/ed_sing.py, NOTES.md 5y):
g(r) chi_D with g = (1 + gamma r)^-k. Without damping the new code equals run 11's; with it, Green's identity (a_k from the
values of chi alone) equals the gradient form (which needs d(g f)/dr = g f_r + g' f), and dropping the g' f term is rejected;
the damping check of derive_ed_coal.py passes."""
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import de  # noqa: E402
import ed_sing  # noqa: E402
import ops  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402

pytestmark = pytest.mark.slow

DAMPS = [None, (0.5, 2), (1.0, 1)]


@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    state = ops.load_state(small_state(tmp_path_factory.mktemp("st")))
    basis = de.de_set(1, "5/2", "4/5")
    q = ops.rule(nR=8, nq=8, nr=14, q_levels=20)
    return state, basis, q


def test_damp_values():
    x = np.array([0.0, 0.5, 2.0])
    g, gp = ed_sing.damp(x, (0.5, 2))
    assert np.allclose(g, (1 + 0.5 * x) ** -2.0, rtol=1e-15)
    h = 1e-6
    num = ((1 + 0.5 * (x + h)) ** -2.0 - (1 + 0.5 * (x - h)) ** -2.0) / (2 * h)
    assert np.allclose(gp, num, rtol=1e-8)
    g0, gp0 = ed_sing.damp(x, None)
    assert np.all(g0 == 1) and np.all(gp0 == 0)


def test_undamped_equals_run_11(setup):
    state, basis, q = setup
    _, ay, az, beta_y, beta_z = ed_sing.b_and_a(state, basis, q)
    ayd, azd, betad = ed_sing.a_beta_damped(state, basis, q, DAMPS)
    assert np.allclose(ayd[0], ay, rtol=1e-12, atol=0) and np.allclose(azd[0], az, rtol=1e-12, atol=0)
    assert betad[0] == pytest.approx([beta_y, beta_z], rel=1e-12)
    al = ed_sing.alpha_matrix(state, q)
    ald = ed_sing.alpha_damped(state, q, DAMPS)
    assert np.allclose(ald[0], al, rtol=1e-12, atol=0)
    for i in (1, 2):           # damping shrinks chi far away: the elements change, and alpha stays positive definite
        assert not np.allclose(ayd[i], ay, rtol=1e-3)
        a = ald[i]
        assert a[0, 0] > 0 and a[1, 1] > 0 and a[0, 0] * a[1, 1] > a[0, 1] ** 2


def _gradient_a(state, basis, q, d, parts_fn):
    fns = [lambda x1, x2, x, v, kf=kf: ed_sing.basis_field(kf[0], kf[1], x1, x2, x, v) for kf in basis]

    def chi(which):
        def f(x1, x2, x, v):
            yp, zp = ed_sing.chi_parts(state, x1, x2, x)
            g, gp = ed_sing.damp(x, d)
            kind, parts = ("rr", yp) if which == 0 else ("M", zp)
            return ed_sing.field([(kind, parts_fn(parts, g, gp))], x1, x2, x, v)
        return f
    return ed_sing.k_by_gradient(state["E"], fns, [chi(0), chi(1)], q)


def test_greens_identity_damped(setup):
    state, basis, q = setup
    ayd, azd, _ = ed_sing.a_beta_damped(state, basis, q, DAMPS)
    for i, d in enumerate(DAMPS[1:], start=1):
        grad = _gradient_a(state, basis, q, d, ed_sing.damped_parts)
        scale = max(np.max(np.abs(ayd[i])), np.max(np.abs(azd[i])))
        assert np.max(np.abs(grad[:, 0] - ayd[i])) <= 1e-6 * scale
        assert np.max(np.abs(grad[:, 1] - azd[i])) <= 1e-6 * scale


def test_missing_derivative_of_g_is_rejected(setup):
    state, basis, q = setup
    d = (1.0, 1)
    ayd, azd, _ = ed_sing.a_beta_damped(state, basis, q, [d])
    wrong = lambda parts, g, gp: tuple(g * v for v in parts)       # noqa: E731  (no g' f term)
    grad = _gradient_a(state, basis, q, d, wrong)
    scale = max(np.max(np.abs(ayd[0])), np.max(np.abs(azd[0])))
    assert np.max(np.abs(grad[:, 0] - ayd[0])) > 1e-4 * scale


def test_sympy_damping_check():
    import derive_ed_coal as dc
    dc.check_damping()


def _fake(tmp_path, one, coef, noise=1e-12, dq=1e-12):
    import json
    import ed_trial3
    plain = [-0.0029, -0.0032, -0.0034, -0.0035, -0.0036]
    rows = {}
    for i, om in enumerate(ed_trial3.OMEGAS):
        row = {"N": 0, "plain": plain[i]}
        for d in ed_trial3.DAMPS:
            row[json.dumps(d)] = {n: {"value": one[i] - (1e-7 if n == "two" else 0), "noise": noise, "q40 - q30": dq,
                                      "coef": coef[i] if n == "one" else [coef[i], coef[i]]} for n in ("one", "two")}
        rows[f"O{om}"] = row
    p = tmp_path / "fake.json"
    p.write_text(json.dumps({"damps": ed_trial3.DAMPS, "rows": rows, "undamped store vs run-11 store, max relative": {}}))
    return ed_trial3.read(str(p))


def test_read_applies_the_criteria(tmp_path):
    good = _fake(tmp_path, [-0.00380, -0.00382, -0.00383, -0.003835, -0.0038375], [0.97, 0.98, 0.99, 0.995, 0.997])
    c = list(good.values())[1]["criteria"]
    assert all(c.values())
    flat = _fake(tmp_path, [-0.0037452, -0.0037677, -0.0037829, -0.0037987, -0.0038171], [0.64, 0.65, 0.67, 0.70, 0.78])
    c = list(flat.values())[0]["criteria"]
    assert c["2 below plain"] and not c["3 steps"] and not c["4 coef"] and c["5 noise"] and c["6 quad"]
    noisy = _fake(tmp_path, [-0.00380, -0.00382, -0.00383, -0.003835, -0.0038375], [0.97, 0.98, 0.99, 0.995, 0.997],
                  noise=2e-9, dq=2e-8)
    c = list(noisy.values())[0]["criteria"]
    assert not c["5 noise"] and not c["6 quad"]


def test_alpha_family_blocks(setup):
    state, _, q = setup
    fam = [(0.5, 1), (0.5, 2)]
    full = ed_sing.alpha_family(state, q, fam)
    blocks = ed_sing.alpha_damped(state, q, fam)
    for j in range(2):
        assert np.allclose(full[2 * j:2 * j + 2, 2 * j:2 * j + 2], blocks[j], rtol=1e-13, atol=0)
    assert np.allclose(full, full.T, rtol=0, atol=0)
    assert np.all(np.linalg.eigvalsh(full) > 0)           # H - E > 0 on the ³Dᵉ space


def test_general_bordered_solve_equals_run_11s():
    import flint
    import ed_trial2
    import ed_trial4
    basis = de.de_set(1, "5/2", "4/5")
    H, S = de.build_matrices(basis, 2)
    flint.ctx.prec = 320
    A = (flint.arb_mat(S) * flint.arb("-2.17") - flint.arb_mat(H)) * flint.arb.pi() ** 2
    rng = np.random.default_rng(7)
    n = len(basis)
    b = rng.normal(size=n)
    cols = rng.normal(size=(4, n))
    beta = rng.normal(size=4)
    m = rng.normal(size=(4, 4))
    alpha = 50 * np.eye(4) + m @ m.T
    idx = list(range(n - 1))
    got = ed_trial4.bordered_general(A, idx, [(b, cols, beta, alpha)], (1, 2))[0]
    two = ed_trial2.bordered_values(A, idx, [[b, cols[0], cols[1], beta[:2], alpha[:2, :2]]])[0]
    assert got["K1"]["value"] == pytest.approx(two["two"], rel=1e-13)
    assert got["K1"]["coefs"] == pytest.approx(two["two coefs"], rel=1e-12)
    assert got["plain"] == pytest.approx(two["plain"], rel=1e-14)
    assert got["K2"]["value"] < got["K1"]["value"]          # a larger space lowers the value (E - H < 0 here)
