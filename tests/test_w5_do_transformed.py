"""Task W5, run 87: the tool helium/w5/do_transformed_p.py, PT1's transformed second-order sum for the two D^o spin
rows of 2^3P (3D^o (Q_B), 1D^o (Q_C)) with the symmetric traceless part of PT1's u. A tool only (no rule, no row in
use). Estimates; the tests check the code, not the physics of any value."""

import math
import pathlib
import sys
from types import SimpleNamespace

import flint
import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import do_transformed_p as do  # noqa: E402

KINDS = ("n1", "n2")


def random_points(n, seed):
    """n points (r1, r2, r12) inside the triangle inequalities, away from the coalescences, and their frame."""
    rng = np.random.default_rng(seed)
    r1 = rng.uniform(0.3, 2.5, n)
    r2 = rng.uniform(0.3, 2.5, n)
    lo, hi = np.abs(r1 - r2), r1 + r2
    r12 = lo + (hi - lo) * rng.uniform(0.15, 0.85, n)
    x1, x2, xr = do.qd.frame(r1, r2, r12)
    return r1, r2, r12, x1, x2, xr


# a smooth stand-in for Psi^i (three components), with its gradient and Hessian in X = (r1, r2) exactly (SymPy)
_X = sp.symbols("x1:7", real=True)
_R1 = sp.sqrt(_X[0] ** 2 + _X[1] ** 2 + _X[2] ** 2)
_R2 = sp.sqrt(_X[3] ** 2 + _X[4] ** 2 + _X[5] ** 2)
_R12 = sp.sqrt(sum((_X[i] - _X[3 + i]) ** 2 for i in range(3)))
_PSI = [(_X[i] * (1 + _R12 / 3) - sp.Rational(1, 2) * _X[3 + i] * _R1) * sp.exp(-2 * _R1 - _R2 / 2) for i in range(3)]
_F_PSI = sp.lambdify(_X, _PSI, "numpy")
_F_GRAD = sp.lambdify(_X, [[sp.diff(p, x) for x in _X] for p in _PSI], "numpy")
_F_HESS = sp.lambdify(_X, [[[sp.diff(p, x, y) for y in _X] for x in _X] for p in _PSI], "numpy")


def stand_in(x1, x2):
    """psi (n, 3), grad (n, 3, 6), hess (n, 3, 6, 6) of the stand-in at Cartesian points."""
    args = list(x1.T) + list(x2.T)
    n = x1.shape[0]
    bc = lambda v: np.broadcast_to(np.asarray(v, float), (n,))  # noqa: E731
    psi = np.stack([bc(v) for v in _F_PSI(*args)], axis=1)
    grad = np.stack([np.stack([bc(v) for v in row], axis=1) for row in _F_GRAD(*args)], axis=1)
    hess = np.stack([np.stack([np.stack([bc(v) for v in r2], axis=1) for r2 in r1], axis=1)
                     for r1 in _F_HESS(*args)], axis=1)
    return psi, grad, hess


def fields_at(fam, which, x1, x2, with_grad=True):
    r1 = np.linalg.norm(x1, axis=1)
    r2 = np.linalg.norm(x2, axis=1)
    xr = x1 - x2
    r12 = np.linalg.norm(xr, axis=1)
    _, grad, hess = stand_in(x1, x2)
    sc = do.pt.scalars(r1, r2, r12, x1, x2, xr)
    pos = {"r1": x1, "r2": x2, "r": xr}
    return do.unit_fields(fam, which, pos, sc, grad, hess if with_grad else None), (r1, r2, r12, xr, grad)


def test_tensor_gradient_against_finite_differences():
    _, _, _, x1, x2, _ = random_points(40, 1)
    h = 1e-5
    for k in KINDS:
        g = do.tensor_gradient(k, x1, x2)
        assert g.shape == (40, 9, 6)
        X = np.hstack([x1, x2])
        for p in range(6):
            e = np.zeros(6)
            e[p] = h
            Xp, Xm = X + e, X - e
            fd = (do.eps.tensor_at(k, Xp[:, :3], Xp[:, 3:]) - do.eps.tensor_at(k, Xm[:, :3], Xm[:, 3:])) / (2 * h)
            assert np.max(np.abs(g[:, :, p] - fd)) < 1e-8 * (1 + np.max(np.abs(fd))), (k, p)


def test_tensors_are_harmonic_symmetric_traceless():
    """The premise of the Laplacian route: T_n1 and T_n2 are harmonic in each electron's coordinates, symmetric,
    traceless and exchange into each other (odd_states.tensor_checks, SymPy, exact)."""
    for k in KINDS:
        checks = do.od.tensor_checks(k)
        assert all(all(v == 0 for v in vals) for vals in checks.values()), k
    assert do.eps.PARTNER["n1"] == ("n2", -1)


def test_source_tensors_are_ps_sources_unit_tensors():
    """Check A pointwise: the full tensors of the unit sources by tensor_term equal ps_sources.unit_tensors'."""
    _, _, _, x1, x2, _ = random_points(50, 2)
    for fam, (sign2, _, _, _) in do.FAMILIES.items():
        F, (r1, r2, r12, xr, grad) = fields_at(fam, "src", x1, x2, with_grad=False)
        F_ps = do.ps.unit_tensors(grad, x1, x2, xr, r1, r2, r12, sign2)
        for c in do.UNITS:
            assert np.max(np.abs(F[c][0] - F_ps[c])) <= 1e-13 * np.max(np.abs(F_ps[c])), (fam, c)


def test_u_vector_part_is_pt1s_u():
    """The full u tensor is PT1's: its vector part (1/2) eps^{kji} U^{ji} and that part's gradient equal
    pt_transformed_p.fields(..., 'u', ...) (rule PT1's tested u), for both families and every unit."""
    _, _, _, x1, x2, _ = random_points(50, 3)
    for fam in do.FAMILIES:
        U, (r1, r2, r12, xr, grad) = fields_at(fam, "u", x1, x2)
        _, _, hess = stand_in(x1, x2)
        sc = do.pt.scalars(r1, r2, r12, x1, x2, xr)
        ref = do.pt.fields(fam, "u", {"r1": x1, "r2": x2, "r": xr}, sc, grad, hess)
        assert sorted(U) == sorted(ref) == ["E", "N"]
        if fam == "C":                                  # Q_C's electron-electron unit has u = 0 (PT1's choice)
            assert not np.any(U["E"][0]) and not np.any(U["E"][1])
        for c in U:
            a = 0.5 * np.einsum("kji,nji->nk", do.ps.EPS, U[c][0])
            da = 0.5 * np.einsum("kji,njim->nkm", do.ps.EPS, U[c][1])
            assert np.max(np.abs(a - ref[c][0])) <= 1e-14 * (1 + np.max(np.abs(ref[c][0]))), (fam, c)
            assert np.max(np.abs(da - ref[c][1])) <= 1e-13 * (1 + np.max(np.abs(ref[c][1]))), (fam, c)


def test_u_gradient_against_finite_differences():
    """tensor_term's gradient (and sym_traceless's) against central differences of the values."""
    _, _, _, x1, x2, _ = random_points(30, 4)
    h = 1e-6
    X = np.hstack([x1, x2])
    for fam in do.FAMILIES:
        U, _ = fields_at(fam, "u", x1, x2)
        for c in U:
            S, dS = do.sym_traceless(*U[c])
            assert S.shape == (30, 9) and dS.shape == (30, 9, 6)
            for p in range(6):
                e = np.zeros(6)
                e[p] = h
                Up, _ = fields_at(fam, "u", (X + e)[:, :3], (X + e)[:, 3:], with_grad=False)
                Um, _ = fields_at(fam, "u", (X - e)[:, :3], (X - e)[:, 3:], with_grad=False)
                fd_F = (Up[c][0] - Um[c][0]) / (2 * h)
                assert np.max(np.abs(U[c][1][..., p] - fd_F)) < 1e-6 * (1 + np.max(np.abs(fd_F))), (fam, c, p)
                fd_S = (do.sym_traceless(Up[c][0])[0] - do.sym_traceless(Um[c][0])[0]) / (2 * h)
                assert np.max(np.abs(dS[..., p] - fd_S)) < 1e-6 * (1 + np.max(np.abs(fd_S))), (fam, c, p)


def test_sym_traceless_is_ps_sources_split():
    rng = np.random.default_rng(5)
    F = rng.normal(size=(20, 3, 3))
    S, _ = do.sym_traceless(F)
    assert np.max(np.abs(S - do.ps.split(F)[2])) < 1e-15
    M = S.reshape(20, 3, 3)
    assert np.max(np.abs(M - M.transpose(0, 2, 1))) < 1e-15 and np.max(np.abs(np.einsum("njj->n", M))) < 1e-14


def brute_fields(dbasis, x1, x2, sigma):
    """B_N^c (n, N, 9) from the definition at Cartesian positions: B = T_K phi + c_K T_Kbar phi~."""
    r1 = np.linalg.norm(x1, axis=1)
    r2 = np.linalg.norm(x2, axis=1)
    r12 = np.linalg.norm(x1 - x2, axis=1)
    phi, phit = do.eps.primitives_at([f for _, f in dbasis], r1, r2, r12)
    out = np.zeros((x1.shape[0], len(dbasis), 9))
    for i, (k, _) in enumerate(dbasis):
        kb, sign = do.eps.PARTNER[k]
        out[:, i, :] = (do.eps.tensor_at(k, x1, x2) * phi[:, i, None]
                        + sigma * sign * do.eps.tensor_at(kb, x1, x2) * phit[:, i, None])
    return out


def fd_derivatives(dbasis, x1, x2, sigma, h=1e-4):
    X = np.hstack([x1, x2])
    B0 = brute_fields(dbasis, x1, x2, sigma)
    grad = np.zeros(B0.shape + (6,))
    lap = np.zeros(B0.shape)
    for p in range(6):
        e = np.zeros(6)
        e[p] = h
        Bp = brute_fields(dbasis, (X + e)[:, :3], (X + e)[:, 3:], sigma)
        Bm = brute_fields(dbasis, (X - e)[:, :3], (X - e)[:, 3:], sigma)
        grad[..., p] = (Bp - Bm) / (2 * h)
        lap += (Bp - 2 * B0 + Bm) / h**2
    return B0, grad, lap


@pytest.mark.parametrize("sigma", [-1, 1])
def test_contractions_and_combination_against_brute_force(sigma):
    """The 3F^o tool's contractions with nine components, and this file's combination, against the basis fields
    formed from the definition with finite differences, for both exchange signs (3D^o and 1D^o)."""
    dbasis = do.ps.d_basis(1)
    N = len(dbasis)
    r1, r2, r12, x1, x2, _ = random_points(30, 6)
    B, dB, lapB = fd_derivatives(dbasis, x1, x2, sigma)
    rng = np.random.default_rng(7)
    ww = rng.uniform(0.1, 1.0, 30)
    Vm = rng.normal(size=30)
    u = rng.normal(size=(30, 9))
    du = rng.normal(size=(30, 9, 6))
    prims = do.ft.primitive_fields(dbasis, r1, r2, r12)
    tens = do.tensor_fields(dbasis, x1, x2, sigma)
    con = do.ft.contractions(prims, tens, N, ww, Vm, u, du)
    val = np.einsum("n,nNc,nc->N", ww, B, u)
    hb = np.einsum("n,nNc,nc->N", ww, -0.5 * lapB + Vm[:, None, None] * B, u)
    kin = 0.5 * np.einsum("n,nNcp,ncp->N", ww, dB, du) + np.einsum("n,nNc,nc->N", ww * Vm, B, u)
    assert np.max(np.abs(con["val"] - val)) <= 1e-12 * np.max(np.abs(val))
    assert np.max(np.abs(con["hb"] - hb)) <= 1e-5 * np.max(np.abs(hb))
    assert np.max(np.abs(con["kin"] - kin)) <= 1e-7 * np.max(np.abs(kin))
    y = rng.normal(size=N)
    uy, duy = do.combination(prims, tens, y)
    assert np.max(np.abs(uy - np.einsum("nNc,N->nc", B, y))) <= 1e-12 * np.max(np.abs(uy))
    assert np.max(np.abs(duy - np.einsum("nNcp,N->ncp", dB, y))) <= 1e-7 * np.max(np.abs(duy))
    phi, phit = do.eps.primitives_at([f for _, f in dbasis], r1, r2, r12)
    proj = do.ps.project(dbasis, x1, x2, phi, phit, u, ww, sigma)
    assert np.max(np.abs(con["val"] - proj)) <= 1e-13 * np.max(np.abs(proj))


@pytest.fixture(scope="module")
def pencil():
    """A small rational symmetric pencil standing in for a D^o family's exact matrices (as run 81's test): E S - H
    negative definite (Gershgorin); a stand-in state."""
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


def exact_acc(S, H, st, N, seed, au, guu, zero_u=False):
    """Quadrature sums as exact basis values would give them, for both families (check D's u = B y exactly)."""
    rng = np.random.default_rng(seed)
    E = float(st.energy.mid())
    A = do.pt.to_float(H) - E * do.pt.to_float(S)
    y = rng.normal(size=N)
    acc = {"y": y}
    for fam in do.FAMILIES:
        for c in do.UNITS:
            s_a = rng.normal(size=N)
            s_g = np.zeros(N) if zero_u else rng.normal(size=N)
            acc[(fam, "s_a", c)], acc[(fam, "s_a_ps", c)] = s_a, s_a.copy()
            acc[(fam, "s_g", c)], acc[(fam, "s_g_kin", c)] = s_g, s_g.copy()
            acc[(fam, "ay", c)] = float(y @ s_a)
            for d in do.UNITS:
                acc[(fam, "au", c, d)] = 0.0 if zero_u else au[(c, d)]
                acc[(fam, "guu", c, d)] = 0.0 if zero_u else guu[(c, d)]
        acc[(fam, "s_gy")] = A @ y
        acc[(fam, "s_gy_kin")] = A @ y
        acc[(fam, "gyy")] = float(y @ A @ y)
        acc[(fam, "uu")] = 1.0
    return acc


AU = {("N", "N"): 0.3, ("N", "E"): -0.1, ("E", "N"): 0.25, ("E", "E"): 0.05}
GUU = {("N", "N"): -0.2, ("N", "E"): 0.07, ("E", "N"): 0.07, ("E", "E"): -0.4}


def test_assembly_identity_with_exact_basis_u(pencil):
    """The transformed form is PT1's identity term by term; the plain form is s_c^T (E S - H)^-1 s_d / (3 s_ref),
    ps_sources.unit_forms' D^o normalization; check D's identity holds exactly; a wrong factor is caught."""
    N, S, H, st = pencil
    acc = exact_acc(S, H, st, N, 8, AU, GUU)
    mats = {fam: (S, H) for fam in do.FAMILIES}
    forms = do.assemble(st, mats, acc, prec=256)
    E = float(st.energy.mid())
    M = np.linalg.inv(E * do.pt.to_float(S) - do.pt.to_float(H))
    s_ref = float(st.s.mid())
    for fam, (_, _, label, _) in do.FAMILIES.items():
        f = forms[label]
        for i, c in enumerate(do.UNITS):
            for j, d in enumerate(do.UNITS):
                sa_c, sa_d = acc[(fam, "s_a", c)], acc[(fam, "s_a", d)]
                sg_c, sg_d = acc[(fam, "s_g", c)], acc[(fam, "s_g", d)]
                plain = float(sa_c @ M @ sa_d) / (3 * s_ref)
                T = (float((sa_c - sg_c) @ M @ (sa_d - sg_d)) - AU[(c, d)] - AU[(d, c)]
                     + 0.5 * (GUU[(c, d)] + GUU[(d, c)])) / (3 * s_ref)
                assert f["T_plain"][i][j] == pytest.approx(plain, rel=1e-9)
                assert f["T"][i][j] == pytest.approx(T, rel=1e-9)
        assert f["checkD_sg_dev"] < 1e-13 and f["checkD_T_rel"] < 1e-12
        assert f["checkB_dev"] == 0.0 and f["checkC_rel"] == 0.0
    rows = do.rows_from(forms)
    q = do.ps.operator_coefficients()
    for fam, (_, _, label, pref) in do.FAMILIES.items():
        T = forms[label]["T"]
        form = lambda a, b: sum(q[a][c] * q[b][d] * T[c][d] for c in range(2) for d in range(2))  # noqa: E731
        expect = pref / math.pi * 0.5 * (form(f"Q'_{fam}", f"Q_{fam}") + form(f"Q_{fam}", f"Q'_{fam}"))
        assert rows[label]["row"] == pytest.approx(expect, rel=1e-12)
        assert abs(rows[label]["asymmetry"]) < 1e-15        # T is symmetric by construction
    # a P^o-style factor 3 in s_g (PT1's) in place of the D^o family's 1 would fail check D
    bad = dict(acc)
    bad[("B", "s_gy")] = 3 * acc[("B", "s_gy")]
    fb = do.assemble(st, mats, bad, prec=256)["3Do"]
    assert fb["checkD_sg_dev"] > 1.0 and fb["checkD_T_rel"] > 1e-3


def test_zero_u_gives_the_plain_sum(pencil):
    N, S, H, st = pencil
    acc = exact_acc(S, H, st, N, 9, AU, GUU, zero_u=True)
    forms = do.assemble(st, {fam: (S, H) for fam in do.FAMILIES}, acc, prec=256)
    for label in ("3Do", "1Do"):
        f = forms[label]
        for i in range(2):
            for j in range(2):
                assert f["T"][i][j] == pytest.approx(f["T_plain"][i][j], rel=1e-14)
                assert f["correction"][i][j] == 0.0
        assert f["T_plain"][0][0] < 0 and f["T_plain"][1][1] < 0   # E S - H negative definite, as G on D^o
    rows = do.rows_from(forms)
    assert rows["3Do"]["row"] == pytest.approx(rows["3Do"]["row_plain"], rel=1e-14)


def test_reference_rows_are_found():
    """Check E's lookup: PS1's committed (6, 4, 8) rows (both families), PS7's (10, 10, 8) 3D^o row, and PS1's
    (10, 8, 8) rows before PS7's (the two are equal, PS7's check 5); none at a size never computed."""
    refs = do.reference_rows(6, 4, 8)
    assert refs["3Do"] == (-0.000964830242801714, "ps1_rows/ps1_O6_D4_n8.json")
    assert refs["1Do"][1] == "ps1_rows/ps1_O6_D4_n8.json"
    refs = do.reference_rows(10, 10, 8)
    assert list(refs) == ["3Do"] and refs["3Do"][1] == "ps7_rows/ps7_O10_D10_n8.json"
    refs = do.reference_rows(10, 8, 8)
    assert refs["3Do"][1] == "ps1_rows/ps1_O10_D8_n8.json" and "1Do" in refs
    assert do.reference_rows(3, 2, 4) == {}


@pytest.mark.slow
def test_tiny_row_checks_and_plain_equals_ps_sources_code():
    """A tiny row (state Omega 2, D^o Omega_D 1, order 3): checks A, B and the norm hold; check C and check D's s_g
    hold at the crude quadrature's level; the plain rows equal ps_sources' own code (PS1's path: source_vectors,
    unit_forms, rows_from_forms) at the same sizes."""
    out = do.row(2, 1, n=3, prec=256)
    assert out["checkA_rel"] < 1e-14
    assert abs(out["norm_ratio"] - 1) < 1e-2
    for label in ("3Do", "1Do"):
        f = out["forms"][label]
        assert f["checkB_dev"] <= 1e-12 * f["checkB_scale"]
        assert f["checkC_rel"] < 5e-2 and f["checkD_sg_dev"] < 5e-2
        assert f["T_plain"][0][0] < 0 and f["T"][0][0] < 0
    st, S, H = do.sp1.solve_p(2, prec=256)
    dbasis = do.ps.d_basis(1)
    vec, _, _ = do.ps.source_vectors(st, dbasis, n=3, hermiticity=False, log=lambda *a: None)
    forms = do.ps.unit_forms(st, S, H, dbasis, vec, prec=256, log=lambda *a: None)
    ref = do.ps.rows_from_forms(forms)
    for label in ("3Do", "1Do"):
        assert out["rows"][label]["row_plain"] == pytest.approx(ref[label]["row"], rel=1e-12)


def test_timing_probe_keeps_no_sums_and_restores_the_rule():
    """do_timing_probe.py (W5 run 87) times the quadrature loop on a few chunks and keeps only times and sizes."""
    import do_timing_probe as probe
    original = probe.do.ep.log_rule
    out = probe.probe(2, 1, n=2, chunks=2, chunk=500)
    assert probe.do.ep.log_rule is original
    assert set(out) == {"omega", "N", "omega_d", "N_d", "quadrature_n", "points", "chunk", "chunks_timed",
                        "chunks_total", "seconds_state", "seconds_timed", "seconds_per_chunk",
                        "estimated_quadrature_seconds", "peak_rss_kB"}
    assert out["chunks_timed"] == 2 and out["chunks_total"] == math.ceil(out["points"] / 500)
    assert out["N_d"] == len(probe.do.ps.d_basis(1)) and out["seconds_per_chunk"] > 0
