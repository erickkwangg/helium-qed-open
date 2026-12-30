"""Tests of W5 run 47: the trial of S_HR(2^3P) with a derivative-free p-wave piece U'' on both sides of the sum
(pfree_trial.py; exploratory, not a rule). The fast tests use synthetic functions, SymPy, the smallest basis
(Omega = 1) and the committed trial rows; the slow one reruns a committed row."""

import json
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w5"))

import pfree_trial as pf  # noqa: E402

ROWS = ROOT / "helium" / "w5" / "pfree_trial_rows"


def _gauss1(X, A, bvec):
    """F(X) = exp(-X.A.X/2 + b.X) on R^6: value (n,), gradient (n, 6), Hessian (n, 6, 6)."""
    t = -X @ A + bvec[None, :]
    val = np.exp(-0.5 * np.einsum("np,pq,nq->n", X, A, X) + X @ bvec)
    return val, t * val[:, None], (t[:, :, None] * t[:, None, :] - A[None]) * val[:, None, None]


def _upp(X, AF, bF, AG, bG):
    F = _gauss1(X, AF, bF)[0]
    G = _gauss1(X, AG, bG)[0]
    u1 = X[:, :3] / np.linalg.norm(X[:, :3], axis=1)[:, None]
    u2 = X[:, 3:] / np.linalg.norm(X[:, 3:], axis=1)[:, None]
    return pf.MU_P * (u1 * F[:, None] - u2 * G[:, None])


def test_upp_fields_against_central_differences():
    """upp_fields' gradient and both Laplacians equal central differences of U''^m = mu (r1hat_m F - r2hat_m G), for
    synthetic F and G on R^6 (Gaussians with exact derivatives); a wrong sign of the -2 rhat/r^2 term must fail."""
    rng = np.random.default_rng(47)

    def sym(R):
        return R + R.T

    AF = np.eye(6) * 0.6 + 0.08 * sym(rng.normal(size=(6, 6)))
    AG = np.eye(6) * 0.7 + 0.08 * sym(rng.normal(size=(6, 6)))
    bF, bG = 0.3 * rng.normal(size=6), 0.3 * rng.normal(size=6)
    X = rng.normal(size=(5, 6))
    F, gF, hF = _gauss1(X, AF, bF)
    G, gG, hG = _gauss1(X, AG, bG)
    a1, a2 = np.linalg.norm(X[:, :3], axis=1), np.linalg.norm(X[:, 3:], axis=1)
    val, grad, lap1, lap2 = pf.upp_fields(X[:, :3] / a1[:, None], X[:, 3:] / a2[:, None], a1, a2, F, gF, hF, G, gG, hG)
    assert np.max(np.abs(val - _upp(X, AF, bF, AG, bG))) < 1e-14
    h = 1e-4
    fd_g = np.zeros((X.shape[0], 3, 6))
    fd_l = np.zeros((X.shape[0], 3, 2))
    u0 = _upp(X, AF, bF, AG, bG)
    for p in range(6):
        e = np.zeros(6)
        e[p] = h
        up, um = _upp(X + e, AF, bF, AG, bG), _upp(X - e, AF, bF, AG, bG)
        fd_g[:, :, p] = (up - um) / (2 * h)
        fd_l[:, :, p // 3] += (up - 2 * u0 + um) / h**2
    scale = max(1.0, np.max(np.abs(fd_l)))
    assert np.max(np.abs(grad - fd_g)) < 1e-7 * max(1.0, np.max(np.abs(fd_g)))
    assert np.max(np.abs(lap1 - fd_l[:, :, 0])) < 1e-5 * scale
    assert np.max(np.abs(lap2 - fd_l[:, :, 1])) < 1e-5 * scale
    # control: without the -2 rhat_m F / r1^2 term, lap1 is off
    bad = lap1 + 2 * pf.MU_P * (X[:, :3] / a1[:, None]) * (F / a1**2)[:, None]
    assert np.max(np.abs(bad - fd_l[:, :, 0])) > 1e-3 * scale


def test_leading_inverse_square_terms_near_a_nucleus_sympy():
    """The p-wave cancellation that fixes mu and kappa, in SymPy. Take the 2p electron's own term near its nucleus,
    psi = z F(r) with F = A (1 - beta r + gamma r^2) (any beta: the basis state's cusp need not be exact), and
    U'' = mu (z/r) F. With H = -lap/2 - Z/r: H_R psi's p-wave term -(Z/4) (1/r^2) d_r psi minus mu (H - E) U'' has no
    1/r^2 term for mu = -Z/4 (pfree_trial.MU_P), and H_R' psi's -2 Z (1/r^2) d_r psi minus kappa mu (H - E) U'' has none
    for kappa = 8 (pfree_trial.KAPPA). Both in units of z/r, on the full 3D Laplacian (angular part included)."""
    sp = pytest.importorskip("sympy")
    x, y, z = sp.symbols("x y z", real=True)
    A, beta, gamma, Z, E, mu, kap = sp.symbols("A beta gamma Z E mu kappa")
    rr = sp.sqrt(x**2 + y**2 + z**2)
    F = A * (1 - beta * rr + gamma * rr**2)
    psi = z * F
    upp = mu * (z / rr) * F

    def lap(g):
        return sp.diff(g, x, 2) + sp.diff(g, y, 2) + sp.diff(g, z, 2)

    def dr(g):
        return (x * sp.diff(g, x) + y * sp.diff(g, y) + z * sp.diff(g, z)) / rr

    hu = -sp.Rational(1, 2) * lap(upp) + (-Z / rr - E) * upp
    s, t = sp.symbols("s t", positive=True)
    # evaluate on the z axis direction at radius t: z = t, x = y = 0 is singular for sympy's sqrt; use a generic
    # direction (x, y, z) = t (s, 0, sqrt(1 - s^2)) with 0 < s < 1 and take t -> 0 of t^2 (...)/(z/r)
    sub = {x: t * s, y: 0, z: t * sp.sqrt(1 - s**2)}
    zhat = sp.sqrt(1 - s**2)
    p_ket = -(Z / 4) * dr(psi) / rr**2 - hu
    p_bra = -2 * Z * dr(psi) / rr**2 - kap * hu
    lead_ket = sp.limit(sp.simplify((t**2 * p_ket.subs(sub)) / zhat), t, 0)
    lead_bra = sp.limit(sp.simplify((t**2 * p_bra.subs(sub)) / zhat), t, 0)
    assert sp.simplify(lead_ket - A * (-Z / 4 - mu)) == 0
    assert sp.simplify(lead_bra.subs(mu, -Z / 4) - A * (-2 * Z + kap * Z / 4)) == 0
    assert sp.solve(lead_ket, mu) == [-Z / 4]
    assert sp.solve(lead_bra.subs(mu, -Z / 4), kap) == [8]
    assert pf.MU_P == -2.0 / 4 and pf.KAPPA == 8.0


@pytest.fixture(scope="module")
def tiny():
    import pweak_trial as pk
    import sp1_shr_p as sp1
    st, S, H = sp1.solve_p(1, prec=256)
    N = len(st.basis)
    y = np.random.default_rng(pf.Y_SEED).standard_normal(N)
    ref = pk.vectors_weak(st, st.energy.mid(), n=4, y=y)
    new = pf.vectors_free(st, st.energy.mid(), n=4, y=y)
    return st, S, H, y, ref, new


def test_psi_from_phi_is_cartesian_derivatives_bit_for_bit():
    """phi_fields + psi_from_phi give hessian.cartesian_derivatives' psi, gradient and Hessian exactly (sym 'P')."""
    import ea_prime as ep
    import sp1_shr_p as sp1
    from hessian import Evaluator2, cartesian_derivatives
    st, _, _ = sp1.solve_p(1, prec=256)
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, *_ = ep.log_rule(4)
    sl = slice(0, 200)
    ref = cartesian_derivatives(ev, st.sym, r1[sl], r2[sl], r[sl])
    new = pf.psi_from_phi(*pf.phi_fields(ev, r1[sl], r2[sl], r[sl]))
    for a, b in zip(ref, new):
        assert np.array_equal(a, b)


def test_the_copy_of_vectors_weak_is_bit_for_bit(tiny):
    """Check E2's premise: vectors_free's first six outputs are pweak_trial.vectors_weak's, exactly (Omega = 1, order 4)."""
    _, _, _, _, ref, new = tiny
    for i in range(4):
        assert np.array_equal(ref[i], new[i])
    for k, v in ref[4].items():
        assert new[4][k] == v
    for k, v in ref[5].items():
        assert np.array_equal(new[5][k], v)


def test_free_parts_agree(tiny):
    """x . <(H - E) Phi_n|U''> = <R|U''> at the points (the same operator on the basis and on the state), and the
    projections of g_P by the Laplacians, at the points and by the kinetic form agree at order 4 to the quadrature's
    accuracy (loose bounds; the committed rows at order 8 check them tightly)."""
    st, _, _, _, _, new = tiny
    free, fs = new[6], new[7]
    x = np.array([float(v.mid()) for v in st.x])
    assert abs(x @ free["gP_lap"] - fs["UR"]) < 1e-12 * max(1.0, np.max(np.abs(free["gP_lap"])))
    sc = np.max(np.abs(free["gP_pt"]))
    assert np.max(np.abs(free["gP_lap"] - free["gP_pt"])) < 1e-2 * sc
    assert np.max(np.abs(free["gP_lap"] - free["gP_kin"])) < 1e-1 * sc
    # by parts on lap1 U'' against psi: <lap1 U''|psi> = -<grad1 U''.grad1 psi>
    assert abs(fs["L1Upsi"] + fs["gU1gp1"]) < 1e-2 * max(abs(fs["L1Upsi"]), abs(fs["gU1gp1"]))


def test_the_free_code_path_with_a_basis_combination_in_place_of_upp(tiny, monkeypatch):
    """vectors_free's own lines for U'' (its sums and projections), run with upp_fields patched to return
    u_y = sum_N y_N Phi_N (value, gradient, Laplacians from second_order.basis_fields at the same points), must give
    what other code paths give for u_y: <u_y|f> = b . y (b's formula, so this tests the by-parts form of <U''|f> that the
    bra side uses), <f'|u_y> = bp . y, <(H - E) Phi|u_y> = check D's vector, <g_Q|u_y> = (gv + <Phi|Q R>) . y,
    <(H - E) u_y|Q psi> = <(H - E) Phi|Q psi> . y, and <psi|u_y> = x . S . y (the exact matrix; quadrature at order 4)."""
    import second_order as so
    st, S, H, y, _, new = tiny
    b, bp, gv, gp, sums, weak, _, _ = new
    yz = np.random.default_rng(4747).standard_normal(len(st.basis))
    last = {}
    real_phi_fields = pf.phi_fields

    def keep_points(ev, r1, r2, r12):
        # the chunk's own r12: recomputing it from the frame's positions loses precision where r1 or r2 is ~1e-14
        last["pts"] = (r1, r2, r12)
        return real_phi_fields(ev, r1, r2, r12)

    def fake(u1, u2, a1, a2, *_):
        r1, r2, r12 = last["pts"]
        assert r1 is a1 and r2 is a2
        val, g1, g2, l1, l2 = so.basis_fields(st.basis, st.sym, r1, r2, r12)
        grad = np.concatenate([np.einsum("nNmj,N->nmj", g1, yz), np.einsum("nNmj,N->nmj", g2, yz)], axis=2)
        return (np.einsum("nNm,N->nm", val, yz), grad, np.einsum("nNm,N->nm", l1, yz), np.einsum("nNm,N->nm", l2, yz))

    monkeypatch.setattr(pf, "phi_fields", keep_points)
    monkeypatch.setattr(pf, "upp_fields", fake)
    out = pf.vectors_free(st, st.energy.mid(), n=4, y=y)
    free, fs = out[6], out[7]

    def close(a, b_, tol=1e-11):
        return abs(a - b_) <= tol * max(1.0, abs(a), abs(b_))

    assert close(fs["Uf"], b @ yz)
    assert close(fs["fpU"], bp @ yz)
    assert close(fs["gQU"], (gv + weak["qr"]) @ yz)
    assert close(fs["gPq"], weak["gq_lap"] @ yz)
    Sf, Hf = pf.pk.to_float(S), pf.pk.to_float(H)
    exact = Hf @ yz - float(st.energy.mid()) * (Sf @ yz)          # (H - E S) yz from the exact matrices
    assert np.max(np.abs(free["gP_lap"] - exact)) < 5e-2 * np.max(np.abs(exact))      # order 4 is coarse
    assert np.max(np.abs(free["gP_pt"] - exact)) < 1e-1 * np.max(np.abs(exact))
    x = np.array([float(v.mid()) for v in st.x])
    assert abs(fs["U"] - x @ Sf @ yz) < 1e-2 * max(1.0, abs(x @ Sf @ yz))
    # control: a factor 2 on one by-parts term of <U''|f> would be seen
    assert not close(fs["Uf"] + 0.125 * fs["Uf_l12"], b @ yz, tol=1e-6)


def test_scalars_reduce_to_the_known_forms():
    """scalars_free with a = k = 0 is the weak g_Q's form -c qf - qfp + c qg_w; each U'' term enters with its sign."""
    sc = {"qf": 1.3, "qfp": -0.7, "qg_w": 0.2, "Ufp": 0.11, "Uf": -0.05, "gQ_U": 0.013, "gP_Q": 0.017, "gP_U": 0.019}
    c = -8.0
    assert pf.scalars_free(0, 0, c, sc) == pytest.approx(-c * 1.3 + 0.7 + c * 0.2)
    k = pf.KAPPA
    full = pf.scalars_free(1, k, c, sc)
    by_hand = (0.7 - 0.11) + (-c * 1.3 - k * (-0.05)) + (c * 0.2 + c * 0.013 + k * 0.017 + k * 0.019)
    assert full == pytest.approx(by_hand, rel=1e-14)


def _committed():
    files = sorted(ROWS.glob("omega*_n*_chunk*.json")) + sorted((ROWS / "order_check").glob("omega*_n*_chunk*.json"))
    return [json.loads(f.read_text()) for f in files]


def test_committed_trial_rows_pass_their_checks():
    rows = _committed()
    main = [r for r in rows if r["quadrature_n"] == 8 and r["omega"] >= 3]
    assert {r["omega"] for r in main} >= {3, 4, 5, 6}
    for r in rows:
        assert r["label"].startswith("TRIAL (exploratory, not a rule)")
        assert r["chunk"] == 1500 and r["kappa"] == 8.0 and r["mu"] == -0.5
        # D2: the two-sided assembly with the exact (H - E S) y gives the plain sum (rounding, amplified by the
        # resolvent; a wrong projector, sign or kappa would be of order 1)
        assert abs(r["checkD2_dev"]) < 1e-6 * max(1.0, r["checkD2_scale"])
        # by parts at the points: x . <(H - E) Phi|U''> = <R|U''>
        assert abs(r["psi_gP"] - r["U_R"]) < 1e-12
        for name, f in r["forms"].items():
            assert abs(f["value"] - (f["smooth"] + f["scalar"])) < 1e-9
        key = {"both": "S_HR_free_both", "ket": "S_HR_free_ket", "bra": "S_HR_free_bra", "Q_only": "S_HR_Q_only_weak"}
        for name, k in key.items():
            assert abs(float(r[k]) - r["forms"][name]["value"]) < 1e-11
        if r["checkE2_dev"] is not None:
            # E2: run 46's three forms from this file's pass equal run 46's committed rows
            for v in r["checkE2_dev"].values():
                assert abs(v) < 1e-8
    for r in main:
        assert abs(r["norm_ratio"] - 1) < 1e-7
        assert r["checkC3_rel"] < 1e-3 and r["checkC3_kin_rel"] < 1e-2
        assert abs(r["checkC4_gPq_rel"]) < 1e-3 and abs(r["checkC4_gPU_rel"]) < 1e-3 and abs(r["checkC4_lap_rel"]) < 1e-3
        assert abs(r["noise_change_both"]) < 1e-6
        assert r["checkE2_dev"] is not None


def test_committed_summary_matches_the_rows():
    summary = json.loads((ROWS / "summary.json").read_text())
    rows = {(r["omega"], r["quadrature_n"]): r for r in _committed()}
    assert len(summary["rows"]) >= 4
    for line in summary["rows"]:
        r = rows[(line["omega"], line["quadrature_n"])]
        for k in pf.SUMMARY_FORMS:
            assert line[k] == r[k]
    o8 = sorted((r for r in summary["rows"] if r["quadrature_n"] == 8 and r["omega"] >= 3), key=lambda r: r["omega"])
    assert [(s["from"], s["to"]) for s in summary["steps_order8"]] == [(3, 4), (4, 5), (5, 6)]
    for st, r0, r1 in zip(summary["steps_order8"], o8, o8[1:]):
        for k in pf.SUMMARY_FORMS:
            assert math.isclose(st[k], float(r1[k]) - float(r0[k]), rel_tol=1e-12, abs_tol=1e-15)
    for dd in summary["differences"]:
        r = rows[(dd["omega"], dd["quadrature_n"])]
        assert math.isclose(dd["S_HR_free_both-S_HR_free_ket"], float(r["S_HR_free_both"]) - float(r["S_HR_free_ket"]),
                            rel_tol=1e-12, abs_tol=1e-15)


@pytest.mark.slow
def test_rerun_reproduces_a_committed_row():
    """pfree_trial at Omega = 3 (order 8) reproduces its committed row (values to 1e-9, checks to 10 %)."""
    out = pf.trial_row(3, n=8, chunk=1500)
    ref = json.loads((ROWS / "omega3_n8_chunk1500.json").read_text())
    for k in pf.SUMMARY_FORMS + ("S_HR_plain",):
        assert abs(float(out[k]) - float(ref[k])) < 1e-9
    for k in ("psi_gp", "psi_gP", "U_R", "U_norm2", "U_mean"):
        assert math.isclose(out[k], ref[k], rel_tol=1e-6, abs_tol=1e-14)
    for k in ("checkC3_rel", "checkC3_kin_rel"):
        assert math.isclose(out[k], ref[k], rel_tol=0.1, abs_tol=1e-12)


def test_frame_positions_lose_precision_only_where_the_weight_is_negligible():
    """NOTES 56e: quadrature.frame's positions give |v1 - v2| = r12 only to about 1e-3 relative where an electron is
    within ~1e-14 of a nucleus (so a test must not recompute r12 from them), and in the order-8 log rule the points where
    the two differ by more than 1e-10 relative carry about 5e-20 of the total weight."""
    import ea_prime as ep
    import quadrature as qd
    r1, r2, r, w, *_ = ep.log_rule(8)
    v1, v2, _ = qd.frame(r1, r2, r)
    dev = np.abs(np.linalg.norm(v1 - v2, axis=1) - r) / r
    bad = dev > 1e-10
    assert bad.sum() > 1000 and np.max(dev) > 1e-4                   # the loss is real
    assert w[bad].sum() / w.sum() < 1e-18                           # and its weight is negligible
    assert np.max(np.minimum(r1, r2)[dev > 1e-8]) < 1e-6           # it sits next to a nucleus
