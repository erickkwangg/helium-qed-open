"""Tests of W5 run 44: the transformed sum for the P^o spin rows of 2^3P (pt_transformed_p.py) and rule PT1
(pt1_spin_rows_p.py). The fast tests use synthetic inputs and small bases; the slow one runs a whole row at
a tiny basis and checks the built-in checks."""

import json
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w5"))

import pt_transformed_p as pt  # noqa: E402

EPS3 = np.zeros((3, 3, 3))
for _i, _j, _k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPS3[_i, _j, _k], EPS3[_i, _k, _j] = 1.0, -1.0


def _random_points(rng, n=7):
    x1 = rng.normal(size=(n, 3))
    x2 = rng.normal(size=(n, 3))
    return x1, x2


def test_vector_part_formula_equals_the_epsilon_contraction():
    """(c/2)[sum_i v^i D_k Psi^i - v^k sum_i D_i Psi^i] = (1/2) eps^{kji} [c v x D Psi^i]^j, for random v, DPsi."""
    rng = np.random.default_rng(1)
    n = 5
    v = rng.normal(size=(n, 3))
    grad = rng.normal(size=(n, 3, 6))
    c = rng.normal(size=n)
    for dname in ("g1", "g2", "g12"):
        D = pt.d_matrix(dname, 1)
        val, _ = pt.vector_term((v, pt.JAC["r1"]), D, c, np.zeros((n, 6)), grad, None)
        DP = np.einsum("kp,nip->nik", D, grad)                       # D_k Psi^i
        F = c[:, None, None] * np.cross(v[:, None, :], DP.transpose(0, 1, 2))   # (n, i, j) = [v x D Psi^i]^j
        a = 0.5 * np.einsum("kji,nij->nk", EPS3, F)
        assert np.max(np.abs(val - a)) < 1e-13


def _synthetic_field(x):
    """A smooth vector field Psi^i(X) on R^6 with its gradient and Hessian (exact): Psi^i = sum_p A_ip X_p
    + sum_pq B_ipq X_p X_q."""
    rng = np.random.default_rng(7)
    A = rng.normal(size=(3, 6))
    B = rng.normal(size=(3, 6, 6))
    B = 0.5 * (B + B.transpose(0, 2, 1))
    psi = x @ A.T + np.einsum("ipq,np,nq->ni", B, x, x)
    grad = A[None] + 2 * np.einsum("ipq,nq->nip", B, x)
    hess = np.broadcast_to(2 * B[None], (x.shape[0], 3, 6, 6)).copy()
    return psi, grad, hess


def _u_at(X, fam):
    """u of both units of a family at Cartesian points X (n, 6), from the synthetic field, and its gradient."""
    x1, x2 = X[:, :3], X[:, 3:]
    xr = x1 - x2
    a1, a2, a = (np.linalg.norm(x1, axis=1), np.linalg.norm(x2, axis=1), np.linalg.norm(xr, axis=1))
    _, grad, hess = _synthetic_field(X)
    sc = pt.scalars(a1, a2, a, x1, x2, xr)
    return pt.fields(fam, "u", {"r1": x1, "r2": x2, "r": xr}, sc, grad, hess)


@pytest.mark.parametrize("fam", ["B", "C"])
def test_gradient_of_u_by_finite_differences(fam):
    """The gradient of u (from Psi's Hessian and the scalars' gradients) against central differences."""
    rng = np.random.default_rng(3)
    X = rng.normal(size=(6, 6))
    f0 = _u_at(X, fam)
    h = 1e-6
    for unit, (val, dval) in f0.items():
        for m in range(6):
            e = np.zeros(6)
            e[m] = h
            up = _u_at(X + e, fam)[unit][0]
            dn = _u_at(X - e, fam)[unit][0]
            fd = (up - dn) / (2 * h)
            assert np.max(np.abs(fd - dval[:, :, m])) < 1e-6 * (1 + np.max(np.abs(dval)))


def test_scalar_gradients_by_finite_differences():
    rng = np.random.default_rng(4)
    X = rng.normal(size=(5, 6))

    def sc_at(X):
        x1, x2 = X[:, :3], X[:, 3:]
        xr = x1 - x2
        return pt.scalars(np.linalg.norm(x1, axis=1), np.linalg.norm(x2, axis=1), np.linalg.norm(xr, axis=1),
                          x1, x2, xr)

    s0 = sc_at(X)
    h = 1e-6
    for name, (c, gc) in s0.items():
        for m in range(6):
            e = np.zeros(6)
            e[m] = h
            fd = (sc_at(X + e)[name][0] - sc_at(X - e)[name][0]) / (2 * h)
            assert np.max(np.abs(fd - gc[:, m]) / (1 + np.abs(gc[:, m]))) < 1e-5, name


def test_cutoff_is_one_where_the_electrons_meet_and_vanishes_at_the_nuclei():
    """w = 4 r1^2 r2^2/(r1^2 + r2^2)^2: w = 1 at r1 = r2, w ~ 4 r1^2/r2^2 as r1 -> 0."""
    r2 = np.array([1.3])
    for r1, expect in ((1.3, 1.0), (1e-4, 4 * 1e-8 / 1.3**2)):
        a1 = np.array([r1])
        x1 = np.array([[0, 0, r1]])
        x2 = np.array([[0.0, 0.0, 0.0]]) + np.array([[1.3, 0, 0]])
        xr = x1 - x2
        a = np.linalg.norm(xr, axis=1)
        c, _ = pt.scalars(a1, r2, a, x1, x2, xr)["w/2r"]
        w = c * 2 * a
        assert w[0] == pytest.approx(expect, rel=1e-6)


def test_basis_fields_triplet_sign_equals_second_order_basis_fields():
    st, S, H = pt.sp1.solve_p(2)
    r1, r2, r, w, *_ = pt.ep.log_rule(4)
    sl = slice(1000, 1400)
    a1, a2, a = r1[sl], r2[sl], r[sl]
    mine = pt.basis_fields_p(st.basis, a1, a2, a, -1)
    ref = pt.so.basis_fields(st.basis, "P", a1, a2, a)
    for x, y in zip(mine, ref):
        assert np.max(np.abs(x - y)) <= 1e-12 * (1 + np.max(np.abs(y)))


@pytest.mark.parametrize("sigma", [-1, 1])
def test_contractions_equal_the_full_arrays(sigma):
    """contractions() (no (n, N, 3, 3) arrays) equals the einsums over basis_fields_p's arrays."""
    st, S, H = pt.sp1.solve_p(2)
    r1, r2, r, w, *_ = pt.ep.log_rule(4)
    sl = slice(2000, 2300)
    a1, a2, a = r1[sl], r2[sl], r[sl]
    rng = np.random.default_rng(5)
    n = a1.size
    u = rng.normal(size=(n, 3))
    du = rng.normal(size=(n, 3, 6))
    ww = rng.random(n)
    Vm = rng.normal(size=n)
    prims = pt.primitive_fields(st.basis, a1, a2, a)
    con = pt.contractions(prims, sigma, ww, Vm, u, du)
    val, g1, g2, l1, l2 = pt.basis_fields_p(st.basis, a1, a2, a, sigma, prims)
    s_val = np.einsum("n,nNk,nk->N", ww, val, u)
    hb = np.einsum("n,nNk,nk->N", ww, -0.5 * (l1 + l2) + Vm[:, None, None] * val, u)
    kin = (0.5 * np.einsum("n,nNkm,nkm->N", ww, g1, du[:, :, :3]) + 0.5 * np.einsum("n,nNkm,nkm->N", ww, g2, du[:, :, 3:])
           + np.einsum("n,nNk,nk->N", ww * Vm, val, u))
    for x, y in ((con["val"], s_val), (con["hb"], hb), (con["kin"], kin)):
        assert np.max(np.abs(x - y)) <= 1e-11 * (1 + np.max(np.abs(y)))
    y = rng.normal(size=len(st.basis))
    uy, duy = pt.combination(prims, sigma, y)
    assert np.max(np.abs(uy - np.einsum("nNk,N->nk", val, y))) < 1e-11 * (1 + np.max(np.abs(uy)))
    ref = np.concatenate([np.einsum("nNkm,N->nkm", g1, y), np.einsum("nNkm,N->nkm", g2, y)], axis=2)
    assert np.max(np.abs(duy - ref)) < 1e-11 * (1 + np.max(np.abs(ref)))


def test_u_has_the_family_exchange_symmetry():
    """u(r2, r1) = -u(r1, r2) for Q_B (triplet) and +u for Q_C (singlet), with an antisymmetric synthetic field
    Psi(X) = f(r1, r2) - f(r2, r1) built from the synthetic field."""
    rng = np.random.default_rng(8)
    X = rng.normal(size=(5, 6))
    Xs = np.concatenate([X[:, 3:], X[:, :3]], axis=1)

    def anti(X):
        Xs = np.concatenate([X[:, 3:], X[:, :3]], axis=1)
        p1, g1, h1 = _synthetic_field(X)
        p2, g2, h2 = _synthetic_field(Xs)
        perm = np.r_[3:6, 0:3]
        g2 = g2[:, :, perm]
        h2 = h2[:, :, perm][:, :, :, perm]
        return p1 - p2, g1 - g2, h1 - h2

    def u_at(X, fam):
        x1, x2 = X[:, :3], X[:, 3:]
        xr = x1 - x2
        a1, a2, a = np.linalg.norm(x1, axis=1), np.linalg.norm(x2, axis=1), np.linalg.norm(xr, axis=1)
        _, grad, hess = anti(X)
        return pt.fields(fam, "u", {"r1": x1, "r2": x2, "r": xr}, pt.scalars(a1, a2, a, x1, x2, xr), grad, hess)

    for fam, sign in (("B", -1), ("C", 1)):
        f, fs = u_at(X, fam), u_at(Xs, fam)
        for unit in f:
            assert np.max(np.abs(fs[unit][0] - sign * f[unit][0])) < 1e-12 * (1 + np.max(np.abs(f[unit][0])))


@pytest.mark.slow
def test_tiny_row_passes_its_checks():
    """A whole row at Omega = 2, order 6 (about 20 s): checks A to D at their tolerances for that order."""
    d = pt.row(2, n=6, check_b=True)
    assert abs(d["norm_ratio"] - 1) < 1e-4
    assert d["checkA_dev"] <= 1e-12 * d["checkA_scale"]
    for v in d["forms"].values():
        for lab in ("3Po", "1Po"):
            f = v[lab]
            assert f["checkB_dev"] <= 1e-10 * f["checkB_scale"]
            assert f["checkC_rel"] < 1e-2
            assert f["checkD_sg_dev"] < 1e-3
            assert f["checkD_T_rel"] < 1e-2
    assert d["rows"]["full"]["1Po"]["row"] == pytest.approx(d["rows"]["nuclear"]["1Po"]["row"], abs=1e-15)
    assert d["rows"]["full"]["3Po"]["row_plain"] == pytest.approx(d["rows"]["nuclear"]["3Po"]["row_plain"], abs=1e-15)


# ------------------------------------------------------------------ the committed outputs of rule PT1

W5 = ROOT / "helium" / "w5"


def test_committed_value_follows_from_the_committed_rows():
    """Rule PT1's value step, rerun on the committed rows, reproduces pt1_value.json and its output text."""
    import pt1_spin_rows_p as pt1

    data, text = pt1.apply_rule(pt1.load_rows())
    assert json.loads(json.dumps(data)) == json.loads((W5 / "pt1_value.json").read_text())
    assert text == (W5 / "pt1_value_output.txt").read_text()


def test_committed_rows_pass_the_rule_checks_and_reproduce_ps1():
    import pt1_spin_rows_p as pt1

    rows = pt1.load_rows()
    checks = pt1.global_checks(rows)
    assert all(p for p, _ in checks.values()), checks
    for d in rows.values():
        assert max(abs(x) for x in d["ps1_plain_dev"].values()) <= 1e-9
        for lab in ("3Po", "1Po"):
            # Q_C has no electron-electron u, so its two variants are the same sum
            assert d["rows"]["full"]["1Po"]["row"] == pytest.approx(d["rows"]["nuclear"]["1Po"]["row"], abs=1e-15)
            assert d["rows"]["full"][lab]["row_plain"] == d["rows"]["nuclear"][lab]["row_plain"]


def test_value_arithmetic_reimplemented():
    """The value and u of each row from the committed rows, recomputed here without the rule's code."""
    import math

    value = json.loads((W5 / "pt1_value.json").read_text())["rows"]
    rows = {}
    for f in (W5 / "pt1_rows").glob("pt1_O*_n*.json"):
        d = json.loads(f.read_text())
        rows[(d["omega"], d["quadrature_n"])] = d
    for lab, x in value.items():
        for name, y in x["variants"].items():
            v = {k: rows[k]["rows"][name][lab]["row"] for k in rows}
            d8, d10 = v[(8, 8)] - v[(6, 8)], v[(10, 8)] - v[(8, 8)]
            assert y["D8"] == pytest.approx(d8, abs=1e-15) and y["D10"] == pytest.approx(d10, abs=1e-15)
            rho = abs(d10 / d8)
            cands = [2 * abs(d10)]
            if rho < 1:
                cands.append(abs(d10) * rho / (1 - rho))
            if d8 * d10 > 0 and rho < math.log(10 / 8) / math.log(8 / 6):
                # power law through 6, 8, 10: solve (10^-p - 8^-p)/(8^-p - 6^-p) = rho by bisection
                lo, hi = 1e-9, 60.0
                for _ in range(200):
                    mid = 0.5 * (lo + hi)
                    if (10**-mid - 8**-mid) / (8**-mid - 6**-mid) > rho:
                        lo = mid
                    else:
                        hi = mid
                p = 0.5 * (lo + hi)
                cands.append(abs(d10 / (10**-p - 8**-p)) * 10**-p)
            basis = max(cands)
            quad = 2 * abs(v[(6, 10)] - v[(6, 8)])
            r10 = rows[(10, 8)]["rows"][name][lab]
            u = basis + quad + abs(r10["row_noise"] - r10["row"]) + 0.5 * abs(r10["asymmetry"])
            if y["candidate_u"] is not None:
                assert y["candidate_u"] == pytest.approx(u, rel=1e-9)
        if x["value"] is not None:
            assert x["value"] == x["variants"][x["variant"]]["candidate_value"]


def test_comparison_output_regenerates():
    """compare_pt1.py, rerun on the committed values, prints its committed output (no --sources)."""
    import subprocess

    out = subprocess.run([sys.executable, str(W5 / "compare_pt1.py")], capture_output=True, text=True, check=True)
    assert out.stdout == (W5 / "compare_pt1_output.txt").read_text()
