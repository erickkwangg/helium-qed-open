"""Task W5, run 81: the tool helium/w5/fo_transformed_qd_p.py, PT1's transformed second-order sum for the 3F^o (Q_D)
spin row of 2^3P with stage D12's T3(u_D). A tool only (no rule, no row in use). Estimates; the tests check the
code, not the physics of any value."""

import math
import pathlib
import sys
from types import SimpleNamespace

import flint
import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import fo_transformed_qd_p as fo  # noqa: E402

KINDS = ("111", "112", "122", "222")


def random_points(n, seed):
    """n points (r1, r2, r12) inside the triangle inequalities, away from the coalescences, and their frame."""
    rng = np.random.default_rng(seed)
    r1 = rng.uniform(0.3, 2.5, n)
    r2 = rng.uniform(0.3, 2.5, n)
    lo, hi = np.abs(r1 - r2), r1 + r2
    r12 = lo + (hi - lo) * rng.uniform(0.15, 0.85, n)
    x1, x2, xr = fo.qd.frame(r1, r2, r12)
    return r1, r2, r12, x1, x2


def brute_fields(fbasis, x1, x2):
    """B_N^c (n, N, 27) from the definition at Cartesian positions: B = T_K phi + c_K T_Kbar phi~, with distances
    from the positions (no frame, no derivative formula)."""
    r1 = np.linalg.norm(x1, axis=1)
    r2 = np.linalg.norm(x2, axis=1)
    r12 = np.linalg.norm(x1 - x2, axis=1)
    phi, phit = fo.eps.primitives_at([f for _, f in fbasis], r1, r2, r12)
    out = np.zeros((x1.shape[0], len(fbasis), 27))
    for i, (k, _) in enumerate(fbasis):
        kb, sign = fo.eps.PARTNER[k]
        c = fo.SIGMA * sign
        out[:, i, :] = (fo.eps.tensor_at(k, x1, x2) * phi[:, i, None]
                        + c * fo.eps.tensor_at(kb, x1, x2) * phit[:, i, None])
    return out


def fd_derivatives(fbasis, x1, x2, h=1e-4):
    """Central differences of brute_fields in the six coordinates: gradient (n, N, 27, 6) and lap1 + lap2."""
    X = np.hstack([x1, x2])
    B0 = brute_fields(fbasis, x1, x2)
    grad = np.zeros(B0.shape + (6,))
    lap = np.zeros(B0.shape)
    for p in range(6):
        e = np.zeros(6)
        e[p] = h
        Xp, Xm = X + e, X - e
        Bp = brute_fields(fbasis, Xp[:, :3], Xp[:, 3:])
        Bm = brute_fields(fbasis, Xm[:, :3], Xm[:, 3:])
        grad[..., p] = (Bp - Bm) / (2 * h)
        lap += (Bp - 2 * B0 + Bm) / h**2
    return B0, grad, lap


def test_tensor_gradient_against_finite_differences():
    _, _, _, x1, x2 = random_points(40, 1)
    h = 1e-5
    for k in KINDS:
        g = fo.tensor_gradient(k, x1, x2)
        assert g.shape == (40, 27, 6)
        X = np.hstack([x1, x2])
        for p in range(6):
            e = np.zeros(6)
            e[p] = h
            Xp, Xm = X + e, X - e
            fd = (fo.eps.tensor_at(k, Xp[:, :3], Xp[:, 3:]) - fo.eps.tensor_at(k, Xm[:, :3], Xm[:, 3:])) / (2 * h)
            assert np.max(np.abs(g[:, :, p] - fd)) < 1e-8 * (1 + np.max(np.abs(fd))), (k, p)


def test_tensors_are_harmonic_symmetric_traceless():
    """The premise of the Laplacian route (lap_a (T phi) = T lap_a phi + 2 grad_a T . grad_a phi): every T_K is
    harmonic in each electron's coordinates (odd_states.tensor_checks, SymPy, exact)."""
    for k in KINDS:
        checks = fo.od.tensor_checks(k)
        assert all(all(v == 0 for v in vals) for vals in checks.values()), k


def test_contractions_and_combination_against_brute_force():
    """contractions' three sums and combination's u and grad u against the basis fields formed from the definition
    with finite differences, on random points and arbitrary u, du (the sums are linear in each)."""
    fbasis = fo.ps.f_basis(1)
    N = len(fbasis)
    r1, r2, r12, x1, x2 = random_points(30, 2)
    B, dB, lapB = fd_derivatives(fbasis, x1, x2)
    rng = np.random.default_rng(3)
    ww = rng.uniform(0.1, 1.0, 30)
    Vm = rng.normal(size=30)
    u = rng.normal(size=(30, 27))
    du = rng.normal(size=(30, 27, 6))
    prims = fo.primitive_fields(fbasis, r1, r2, r12)
    tens = fo.tensor_fields(fbasis, x1, x2)
    con = fo.contractions(prims, tens, N, ww, Vm, u, du)
    val = np.einsum("n,nNc,nc->N", ww, B, u)
    hb = np.einsum("n,nNc,nc->N", ww, -0.5 * lapB + Vm[:, None, None] * B, u)
    kin = 0.5 * np.einsum("n,nNcp,ncp->N", ww, dB, du) + np.einsum("n,nNc,nc->N", ww * Vm, B, u)
    assert np.max(np.abs(con["val"] - val)) <= 1e-12 * np.max(np.abs(val))
    assert np.max(np.abs(con["hb"] - hb)) <= 1e-5 * np.max(np.abs(hb))
    assert np.max(np.abs(con["kin"] - kin)) <= 1e-7 * np.max(np.abs(kin))
    y = rng.normal(size=N)
    uy, duy = fo.combination(prims, tens, y)
    assert np.max(np.abs(uy - np.einsum("nNc,N->nc", B, y))) <= 1e-12 * np.max(np.abs(uy))
    assert np.max(np.abs(duy - np.einsum("nNcp,N->ncp", dB, y))) <= 1e-7 * np.max(np.abs(duy))
    # the source projection is ps_sources.project's (check B, pointwise)
    phi, phit = fo.eps.primitives_at([f for _, f in fbasis], r1, r2, r12)
    proj = fo.ps.project(fbasis, x1, x2, phi, phit, u, ww, fo.SIGMA)
    assert np.max(np.abs(con["val"] - proj)) <= 1e-13 * np.max(np.abs(proj))


@pytest.fixture(scope="module")
def pencil():
    """A small rational symmetric pencil standing in for the exact 3F^o matrices (the assembly is algebra; the
    real matrices take about 25 s even at Omega_F 1, and their condition number limits check D's identity to
    about 5e-10, so the slow test below uses them): S = I + a small symmetric part, H = diag(-2 + i/10) + a small
    symmetric part, E = -2.5 below H's spectrum, so E S - H is negative definite (Gershgorin); a stand-in state."""
    n = 12
    rng = np.random.default_rng(6)
    S, H = flint.fmpq_mat(n, n), flint.fmpq_mat(n, n)
    for i in range(n):
        for j in range(i, n):
            s = flint.fmpq(1) if i == j else flint.fmpq(int(rng.integers(-5, 6)), 1000)
            h = flint.fmpq(int(rng.integers(-5, 6)), 1000) + (flint.fmpq(-20 + i, 10) if i == j else 0)
            S[i, j] = S[j, i] = s
            H[i, j] = H[j, i] = h
    st = SimpleNamespace(s=flint.arb("0.37"), energy=flint.arb("-2.5"))
    return n, S, H, st


def exact_acc(S, H, st, s_a, y, s_g, au, guu):
    """Quadrature sums as exact basis values would give them: s_gy = (H - E S) y, <a|u_y> = y . s_a,
    <g_y|u_y> = y^T (H - E S) y."""
    E = float(st.energy.mid())
    A = fo.pt.to_float(H) - E * fo.pt.to_float(S)
    return {"s_a": s_a, "s_a_ps": s_a.copy(), "s_g": s_g, "s_g_kin": s_g.copy(), "s_gy": A @ y,
            "s_gy_kin": A @ y, "y": y, "au": au, "guu": guu, "ay": float(y @ s_a), "gyy": float(y @ A @ y),
            "uu": 1.0}


def test_assembly_identity_with_exact_basis_u(pencil):
    """Check D's identity: with u = B y and exact basis values, the transformed sum is the plain sum; the plain
    sum is s^T (E S - H)^-1 s / (3 s_ref), PS3's normalization (QD_FACTOR['3Fo'] = 1); a wrong factor is caught."""
    N, S, H, st = pencil
    rng = np.random.default_rng(4)
    s_a, y, s_g = rng.normal(size=N), rng.normal(size=N), rng.normal(size=N)
    acc = exact_acc(S, H, st, s_a, y, s_g, au=0.3, guu=-0.2)
    form, row = fo.assemble(st, S, H, acc, prec=256)
    E = float(st.energy.mid())
    M = np.linalg.inv(E * fo.pt.to_float(S) - fo.pt.to_float(H))
    s_ref = float(st.s.mid())
    plain = float(s_a @ M @ s_a) / (3 * s_ref)
    assert form["T_plain"] == pytest.approx(plain, rel=1e-9)
    assert form["checkD_sg_dev"] < 1e-13 and form["checkD_T_rel"] < 1e-12   # (H - E S) y in two orders of rounding
    T = (float((s_a - s_g) @ M @ (s_a - s_g)) - 2 * 0.3 - 0.2) / (3 * s_ref)
    assert form["T"] == pytest.approx(T, rel=1e-9)
    assert row["row"] == pytest.approx(T / (3 * math.pi), rel=1e-12)
    assert row["row_plain"] == pytest.approx(plain / (3 * math.pi), rel=1e-12)
    assert form["checkB_dev"] == 0.0 and form["checkC_rel"] == 0.0
    # the 3P^o family's factor 3 (PT1's s_g = 3 (H - E S) y) in place of 3F^o's 1 would fail check D
    bad = dict(acc, s_gy=3 * acc["s_gy"])
    form_bad, _ = fo.assemble(st, S, H, bad, prec=256)
    assert form_bad["checkD_sg_dev"] > 1.0 and form_bad["checkD_T_rel"] > 1e-3


def test_zero_u_gives_the_plain_sum(pencil):
    N, S, H, st = pencil
    rng = np.random.default_rng(5)
    s_a, y = rng.normal(size=N), rng.normal(size=N)
    acc = exact_acc(S, H, st, s_a, y, np.zeros(N), au=0.0, guu=0.0)
    form, row = fo.assemble(st, S, H, acc, prec=256)
    assert form["T"] == pytest.approx(form["T_plain"], rel=1e-14) and form["correction"] == 0.0
    assert form["T_plain"] < 0                       # E S - H negative definite, as G on 3F^o


def test_reference_rows_are_found():
    """Check E's lookup: PS2's committed (6, 2, 8) row and PS3's (10, 4, 8) row; none at a size never computed."""
    ref, name = fo.reference_row(6, 2, 8)
    assert name == "ps2_rows/ps2_O6_D4_F2_n8.json" and ref == pytest.approx(-0.00037209228156307795, rel=0, abs=0)
    ref, name = fo.reference_row(10, 4, 8)
    assert name.startswith("ps2_rows/") or name.startswith("ps3_rows/")
    assert fo.reference_row(3, 2, 4) == (None, None)


@pytest.mark.slow
def test_tiny_row_checks_and_plain_equals_ps3_code():
    """A tiny row (state Omega 2, 3F^o Omega_F 1, order 3; about 40 s): checks A, B and the norm hold; check C and
    check D's s_g hold at the crude quadrature's level (measured in run 81: 4.1e-3 and 1.1e-2; a wrong factor in
    s_g, such as 3P^o's 3, gives more than 1); the plain row equals PS3's own code (ps3_fo_rows_p.fo_row) at the
    same sizes. Check D's "transformed = plain" is not bounded here: at order 3 it was 0.14 (run 81), at the
    scratch trials' (3, 2, 4) and (3, 2, 6) 1.2e-2 and 7.3e-4 (NOTES 90d), as PQ1's trials fell with the order."""
    out = fo.row(2, 1, n=3, prec=256)
    f = out["form"]
    assert out["checkA_split_X"] < 1e-12 and out["checkA_split_u"] < 1e-12
    assert f["checkB_dev"] <= 1e-12 * f["checkB_scale"]
    assert abs(out["norm_ratio"] - 1) < 1e-2
    assert f["checkC_rel"] < 2e-2 and f["checkD_sg_dev"] < 5e-2
    assert f["T_plain"] < 0 and f["T"] < 0
    import ps3_fo_rows_p as ps3
    ref = ps3.fo_row(2, 1, n=3, prec=256, log=lambda *a: None)
    assert out["row"]["row_plain"] == pytest.approx(ref["row"], rel=1e-12)


def test_timing_probe_keeps_no_sums_and_restores_the_rule():
    """fo_timing_probe.py (W5 run 81) times the quadrature loop on a few chunks and keeps only times and sizes."""
    import fo_timing_probe as probe
    original = probe.fo.ep.log_rule
    out = probe.probe(2, 1, n=2, chunks=2, chunk=500)
    assert probe.fo.ep.log_rule is original
    assert set(out) == {"omega", "N", "omega_f", "N_f", "quadrature_n", "points", "chunk", "chunks_timed",
                        "chunks_total", "seconds_state", "seconds_timed", "seconds_per_chunk",
                        "estimated_quadrature_seconds", "peak_rss_kB"}
    assert out["chunks_timed"] == 2 and out["chunks_total"] == math.ceil(out["points"] / 500)
    assert out["N_f"] == len(fo.ps.f_basis(1)) and out["seconds_per_chunk"] > 0
