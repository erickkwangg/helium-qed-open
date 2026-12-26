"""W3c run 71: P_ver of helium 2³P begun: H_B and Q between the ³S and ³Pᵉ channels' functions, and P_ver's sources
(helium/checks/w3c/he_2p_ver.py; helium/checks/w3c/NOTES.md section 85). Blind checker code; the checks compare two
routes to the same exact quantity."""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
W3C = os.path.join(HERE, "..", "helium", "checks", "w3c")
sys.path.insert(0, W3C)


@pytest.fixture(scope="module")
def V():
    import mpmath as mp
    import he_2p_ver as mod
    mp.mp.dps = mod.ea.DPS
    return mod


def _sub(V, idx):
    return [V.C.chan_for(1, V.SETS, 0, steep=("10",))["S"][i] for i in idx]


def test_elements_against_exact_and_symmetric(V):
    """(c1) and (c2) on four ³S functions (shared and steep): T + V equals the exact channel H, the overlap the exact S,
    and each H_B part and Q is symmetric although the lap and Breit forms are not symmetric term by term."""
    import mpmath as mp
    basis = _sub(V, (0, 5, -4, -1))
    n = len(basis)
    H, S = V.C.channel_matrices("S", basis)
    el = [[None] * n for _ in range(n)]
    fulls = [V.full(p) for p in basis]
    for i in range(n):
        fi = V.first_half(basis[i])
        for j in range(n):
            el[i][j] = {k: 2 * v for k, v in V.element(fi, fulls[j]).items()}
    for i in range(n):
        for j in range(n):
            h = V._qmp(H[i, j])
            assert abs(el[i][j]["T"] + el[i][j]["V"] - h) < mp.mpf(10) ** -40 * max(1, abs(h))
            assert abs(el[i][j]["S"] - V._qmp(S[i, j])) < mp.mpf(10) ** -40
            for part in ("mult0", "lap", "pfp", "breit", "Qm"):
                a, b = el[i][j][part], el[j][i][part]
                assert abs(a - b) < mp.mpf(10) ** -38 * max(1, abs(a)), (part, i, j)


def test_diagonal_equals_run25_hb_scalar(V):
    """(c3): on one scalar function the bilinear form's diagonal equals he_pl1_ver.hb_scalar part by part."""
    import mpmath as mp
    basis = _sub(V, (1, 4, -1))
    f = {}
    for c, p in zip((V.Q(1), V.Q(-2, 3), V.Q(5, 7)), basis):
        f = V.hp.fadd(f, V.ea.basis_fn(p), c)
    f = V.hp.clean(f)
    E = V.Q(-2133, 1000)
    sc = V.hv.hb_scalar(f, E)
    el = V.element(V.SF(f), V.SF(f))
    MU, _ = V.hv.mults(E)
    mine = {"mult": -V.integ(f, f, MU) / 2, "lap": el["lap"] / 4, "pfp": -mp.mpf(V.Z) / 4 * el["pfp"],
            "breit": -el["breit"] / 2}
    for k, v in mine.items():
        assert abs(v - sc[k]) < mp.mpf(10) ** -40 * abs(sc[k]), k


def test_s_source_by_div_phi(V):
    """(c4): b_S from grad . Phi as one function equals run 36's exact velocity source (source_matrix times x)."""
    import flint
    import mpmath as mp
    basis = _sub(V, (0, 3, 8, -2))
    st = V.dp.State(1)
    D = V.div_phi(st.vec)
    bex = V.C.source_matrix("S", basis, st.basis, "vel") * flint.fmpq_mat([[x] for x in st.xq])
    for i, p in enumerate(basis):
        b = 2 * V.integ(V.hp.prim_fn(p), D)
        assert abs(b - V._qmp(bex[i, 0])) < mp.mpf(10) ** -40 * max(1, abs(V._qmp(bex[i, 0])))


def test_pe_identities_sympy(V):
    """The ³Pᵉ vector identities behind element_pe hold in SymPy for generic F(r1, r2, r), G(r1, r2, r) (residual 0), and
    the two controls (a wrong U, a wrong factor in lap_e (c F)) do not."""
    out = V.pe_identities()
    assert len(out["residuals"]) == 16
    for k, v in out["residuals"].items():
        assert v == "0", k
    assert out["control U_11 -> U_12"] and out["control lap 2 F_r/r -> F_r/r"]


def test_pe_elements_against_exact_and_symmetric(V):
    """(c1) and (c2) for ³Pᵉ on three functions (shared and steep): T + V and S against the exact channel matrices, and
    each part's symmetry (the c^2 forms of the module docstring)."""
    import mpmath as mp
    full = V.C.chan_for(2, V.SETS, 0, steep=("10",))["Pe"]
    basis = [full[i] for i in (4, -3, -1)]
    n = len(basis)
    H, S = V.C.channel_matrices("Pe", basis)
    kets = [V.pe_full(p) for p in basis]
    el = [[None] * n for _ in range(n)]
    for i in range(n):
        fi = V.pe_first_half(basis[i])
        for j in range(n):
            el[i][j] = {k: 2 * v for k, v in V.element_pe(fi, kets[j]).items()}
    for i in range(n):
        for j in range(n):
            h = V._qmp(H[i, j])
            assert abs(el[i][j]["T"] + el[i][j]["V"] - h) < mp.mpf(10) ** -40 * max(1, abs(h))
            assert abs(el[i][j]["S"] - V._qmp(S[i, j])) < mp.mpf(10) ** -40
            for part in ("mult0", "lap", "pfp", "breit", "Qm"):
                a, b = el[i][j][part], el[j][i][part]
                assert abs(a - b) < mp.mpf(10) ** -38 * max(1, abs(a)), (part, i, j)


@pytest.mark.slow
def test_pe_check(V):
    """(c1), (c2), (c4), (c5) for ³Pᵉ on chan_for(1) with the steep pair kappa = 10."""
    out = V.check_pe(1, 2, steep=("10",))
    assert float(out["(c1) H"]) < 1e-40 and float(out["(c1) S"]) < 1e-40
    for k, v in out["(c2) asymmetry"].items():
        assert float(v) < 1e-40, k
    assert float(out["(c4) b by c (B_1/r1 - A_2/r2)"]) < 1e-40
    assert float(out["(c5) (B - A) - sum rho chi, largest coefficient"]) < 1e-40
    for k, v in out["(c5) element - matrix"].items():
        assert float(v) < 1e-40, k
    assert float(out["(c5) source"]) < 1e-40


@pytest.mark.slow
def test_check_all(V):
    """(c1) to (c5) on chan_for(1)'s ³S basis with the steep pair kappa = 10, every pair from its own bra."""
    out = V.check(1, 2, steep=("10",))
    assert float(out["(c1) H"]) < 1e-40 and float(out["(c1) S"]) < 1e-40
    for k, v in out["(c2) asymmetry"].items():
        assert float(v) < 1e-40, k
    for k, v in out["(c3) against hb_scalar"].items():
        assert float(v) < 1e-40, k
    assert float(out["(c4) b by grad . Phi"]) < 1e-40
    assert float(out["(c5) R.Phi - sum rho chi, largest coefficient"]) < 1e-40
    for k, v in out["(c5) element - matrix"].items():
        assert float(v) < 1e-40, k
    assert float(out["(c5) source: Int R.Phi Q grad.Phi - rho^T q"]) < 1e-40


@pytest.mark.slow
def test_controls_fail(V):
    """The controls: a flipped term of the Breit form, or a wrong factor in lap2, makes (c2) fail in that part only."""
    out = V.sabotage(1, 2)
    assert float(out["breit broken"]["breit"]) > 0.1 and float(out["breit broken"]["lap"]) < 1e-40
    assert float(out["lap broken"]["lap"]) > 1e-3 and float(out["lap broken"]["breit"]) < 1e-40
    assert float(out["pe broken"]["breit"]) > 0.1 and float(out["pe broken"]["lap"]) < 1e-40
