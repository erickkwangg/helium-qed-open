"""Tests of W5 run 46: the trial of S_HR(2^3P) with SP3's p-wave piece in the weak form (pweak_trial.py; exploratory,
not a rule). The fast tests use a synthetic function, the smallest basis (Omega = 1) and the committed trial rows; the
slow one reruns a committed row."""

import json
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w5"))

import pweak_trial as pt  # noqa: E402

ROWS = ROOT / "helium" / "w5" / "pweak_trial_rows"


def _gauss(X, A, bvec):
    """psi^m(X) = exp(-X.A_m.X/2 + b_m.X) for X in R^6: value (n, m), gradient (n, m, 6), Hessian (n, m, 6, 6)."""
    t = -np.einsum("mpq,nq->nmp", A, X) + bvec[None, :, :]
    val = np.exp(-0.5 * np.einsum("np,mpq,nq->nm", X, A, X) + X @ bvec.T)
    grad = t * val[:, :, None]
    hess = (t[:, :, :, None] * t[:, :, None, :] - A[None]) * val[:, :, None, None]
    return val, grad, hess


def _up(X, A, bvec):
    _, grad, _ = _gauss(X, A, bvec)
    x1, x2 = X[:, :3], X[:, 3:]
    u1 = x1 / np.linalg.norm(x1, axis=1)[:, None]
    u2 = x2 / np.linalg.norm(x2, axis=1)[:, None]
    return pt.MU_P * (np.einsum("nmi,ni->nm", grad[:, :, :3], u1) + np.einsum("nmi,ni->nm", grad[:, :, 3:], u2))


def test_grad_up_against_central_differences():
    """grad_up's two blocks equal central differences of U_p = mu (r1hat . grad1 + r2hat . grad2) psi^m, on a
    synthetic psi with three components (Gaussians, exact gradient and Hessian)."""
    rng = np.random.default_rng(46)
    m = 3
    A = np.array([np.eye(6) * 0.7 + 0.1 * (lambda R: R + R.T)(rng.normal(size=(6, 6))) for _ in range(m)])
    bvec = 0.3 * rng.normal(size=(m, 6))
    X = rng.normal(size=(6, 6))
    _, grad, hess = _gauss(X, A, bvec)
    a1, a2 = np.linalg.norm(X[:, :3], axis=1), np.linalg.norm(X[:, 3:], axis=1)
    gu1, gu2 = pt.grad_up(X[:, :3] / a1[:, None], X[:, 3:] / a2[:, None], a1, a2, grad, hess)
    h = 1e-5
    fd = np.zeros((X.shape[0], m, 6))
    for p in range(6):
        e = np.zeros(6)
        e[p] = h
        fd[:, :, p] = (_up(X + e, A, bvec) - _up(X - e, A, bvec)) / (2 * h)
    got = np.concatenate([gu1, gu2], axis=2)
    assert np.max(np.abs(got - fd)) < 1e-8 * max(1.0, np.max(np.abs(fd)))
    # a wrong sign of the r-hat derivative term must fail (control)
    bad = got.copy()
    bad[:, :, :3] -= 2 * pt.MU_P * (grad[:, :, :3] - np.einsum("nmi,ni->nm", grad[:, :, :3], X[:, :3] / a1[:, None])[:, :, None]
                                    * (X[:, :3] / a1[:, None])[:, None, :]) / a1[:, None, None]
    assert np.max(np.abs(bad - fd)) > 1e-4


def test_leading_inverse_square_terms_near_a_nucleus_sympy():
    """NOTES 55d's reading, in SymPy, for a radial s-wave part f = A (1 - b r + c r^2) near a nucleus (cusp -b; exact
    for b = Z), with H = -lap/2 - Z/r: SP3's commutator [H, d_r] f has the 1/r^2 term A (b - Z); the weak form's
    (H - E) d_r f has none for any b; f - g_Q (the code's H_R psi and [H, Q] psi) has A Z (b - Z)/4 in every form. With
    mu = -Z/4, SP3's ket side f - g_Q - g_p therefore carries twice the weak form's term. Also: pwave_trial's commutator
    formula equals [H, d_r] on such f."""
    sp = pytest.importorskip("sympy")
    r, A, b, c, Z, E = sp.symbols("r A b c Z E", positive=True)
    f = A * (1 - b * r + c * r**2)

    def lap(g):
        return sp.diff(g, r, 2) + 2 * sp.diff(g, r) / r

    def H(g):
        return -sp.Rational(1, 2) * lap(g) - Z * g / r

    comm = H(sp.diff(f, r)) - sp.diff(H(f), r)
    weak = H(sp.diff(f, r)) - E * sp.diff(f, r)
    assert sp.simplify(sp.limit(r**2 * comm, r, 0) - A * (b - Z)) == 0
    assert sp.limit(r**2 * weak, r, 0) == 0
    formula = sp.diff(f, r) / r**2 + (sp.diff(f, r, 2) - lap(f)) / r - Z * f / r**2
    assert sp.simplify(formula - comm) == 0
    lam = Z**2 / 2
    hpsi = -sp.Rational(1, 2) * (E + Z / r) ** 2 * f - (Z / 4) * sp.diff(f, r) / r**2
    gpsi = -(lam / 2) * f / r**2 - lam * sp.diff(f, r) / r
    fg = sp.limit(r**2 * (hpsi - gpsi), r, 0)
    assert sp.simplify(fg - A * Z * (b - Z) / 4) == 0
    mu = -Z / 4
    assert sp.simplify((fg - mu * A * (b - Z)) - 2 * fg) == 0           # SP3's ket side: twice the weak form's


@pytest.fixture(scope="module")
def tiny():
    import pwave_trial as pw
    import sp1_shr_p as sp1
    st, S, H = sp1.solve_p(1, prec=256)
    N = len(st.basis)
    y = np.random.default_rng(pt.Y_SEED).standard_normal(N)
    ref = pw.vectors_pwave(st, st.energy.mid(), n=4)
    new = pt.vectors_weak(st, st.energy.mid(), n=4, y=y)
    return st, S, H, y, ref, new


def test_the_copy_of_vectors_pwave_is_bit_for_bit(tiny):
    """Check E's premise: vectors_weak's first five outputs are vectors_pwave's, exactly (Omega = 1, order 4)."""
    _, _, _, _, ref, new = tiny
    for i in range(4):
        assert np.array_equal(ref[i], new[i])
    for k, v in ref[4].items():
        assert new[4][k] == v


def test_weak_parts_agree_at_the_points(tiny):
    """x . <(H - E) Phi_n|U_p> = <R|U_p> and x . <(H - E) Phi_n|Q psi> = <R|Q psi> (the same operator on the basis and
    on the state), and <Phi_n|(H - E)(Q psi)> at the points = gv_n + <Phi_n|Q R> (the commutator plus Q R)."""
    st, _, _, _, ref, new = tiny
    b, bp, gv, gp, sums, weak = new
    x = np.array([float(v.mid()) for v in st.x])
    assert abs(x @ weak["gpw"] - sums["r_up"]) < 1e-12 * max(1.0, abs(sums["r_up"]), np.max(np.abs(weak["gpw"])))
    assert np.max(np.abs(weak["gq_pt"] - (gv + weak["qr"]))) < 1e-12 * np.max(np.abs(weak["gq_pt"]))
    # the residual is not zero for this basis state, so the weak and commutator g_p differ (the point of the trial)
    assert abs(x @ gp - x @ weak["gpw"]) > 1e-6


def test_check_d_projections_match_the_exact_matrices(tiny):
    """<(H - E) Phi_n|u_y> by the quadrature equals (H - E S) y from the exact matrices (order 4: loose bound)."""
    st, S, H, y, _, new = tiny
    Sf, Hf = pt.to_float(S), pt.to_float(H)
    exact = Hf @ y - float(st.energy.mid()) * (Sf @ y)
    dev = np.max(np.abs(new[5]["gy"] - exact)) / np.max(np.abs(exact))
    assert dev < 1e-2
    assert np.max(np.abs(new[5]["gy"] + exact)) / np.max(np.abs(exact)) > 1.0      # control: the sign matters


def _committed():
    files = sorted(ROWS.glob("omega*_n*_chunk*.json"))
    return [json.loads(f.read_text()) for f in files]


def test_committed_trial_rows_pass_their_checks():
    rows = _committed()
    assert {r["omega"] for r in rows} >= {3, 4, 5, 6}
    for r in rows:
        assert r["label"].startswith("TRIAL (exploratory, not a rule)")
        assert r["quadrature_n"] == 8 and r["chunk"] == 1500
        assert abs(r["norm_ratio"] - 1) < 1e-7
        assert r["checkC1_rel"] < 1e-3 and r["checkC2_rel"] < 1e-5 and r["checkD_gy_rel"] < 1e-5
        # check D's identity with the exact (H - E S) y: the assembly with the projector, up to the double-precision
        # rounding of (H - E S) y, which the resolvent amplifies (6e-9 of the scale at Omega = 6; a wrong projector or
        # normalization would be of order 1)
        assert abs(r["checkD_T_dev_exact"]) < 1e-6 * max(1.0, r["checkD_T_scale"])
        # by parts at the points: x . <(H - E) Phi|U_p> = <R|U_p>
        assert abs(r["psi_gp_weak"] - r["R_U_p"]) < 1e-12
        # the weak value is its smooth part plus its scalars
        assert abs(float(r["S_HR_weak"]) - (r["smooth_weak"] + r["scalar_weak"])) < 1e-9
        assert abs(r["noise_change_weak"]) < 1e-6
        if r["committed_trial_S_HR_pwave"] is not None:
            # check E: SP3's form from this file's pass equals run 4's committed trial row
            assert abs(float(r["S_HR_pwave"]) - float(r["committed_trial_S_HR_pwave"])) < 1e-8
            assert math.isclose(r["checkE_dev"], float(r["S_HR_pwave"]) - float(r["committed_trial_S_HR_pwave"]),
                                abs_tol=1e-12)


def test_committed_summary_matches_the_rows():
    summary = json.loads((ROWS / "summary.json").read_text())
    rows = {r["omega"]: r for r in _committed()}
    for line in summary["rows"]:
        r = rows[line["omega"]]
        for k in ("S_HR_weak", "S_HR_pwave", "S_HR_SP1_form"):
            assert line[k] == r[k]
        assert line["psi_gp"] == r["psi_gp"] and line["psi_gp_weak"] == r["psi_gp_weak"]


@pytest.mark.slow
def test_rerun_reproduces_a_committed_row(tmp_path):
    """pweak_trial at Omega = 3 (order 8) reproduces its committed row (values to 1e-9, checks to 10 %)."""
    out = pt.trial_row(3, n=8, chunk=1500)
    ref = json.loads((ROWS / "omega3_n8_chunk1500.json").read_text())
    for k in ("S_HR_weak", "S_HR_pwave", "S_HR_SP1_form", "S_HR_plain"):
        assert abs(float(out[k]) - float(ref[k])) < 1e-9
    for k in ("psi_gp", "psi_gp_weak", "R_U_p", "psi_g_weak", "residual_norm2"):
        assert math.isclose(out[k], ref[k], rel_tol=1e-6, abs_tol=1e-14)
    for k in ("checkC1_rel", "checkC2_rel", "checkD_gy_rel"):
        assert math.isclose(out[k], ref[k], rel_tol=0.1, abs_tol=1e-12)
