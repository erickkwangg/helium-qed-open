"""W3 run 27: tests of helium/w3/el1_p_ver.py (P_ver(k) of helium 2^3P on the three even families: trial rows,
no value of E_L1). The fields of the tensor basis functions (value, both gradients, both Laplacians, from six
scalar sums per primitive kind) are tested against derivatives of the basis functions themselves, taken
numerically at 30 digits from their definition (fast); the assembly against a direct evaluation on made-up pseudostates (fast); the stored rows
against their own checks (fast); a small row is rebuilt (slow)."""
import json
import pathlib
import sys
import types

import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
for p in ("wavefunctions", "w2", "checks/h5", "w3"):
    sys.path.insert(0, str(ROOT / "helium" / p))
import el1_p_ver as mod  # noqa: E402
import pfam  # noqa: E402

W3 = ROOT / "helium" / "w3"
ROWS = sorted((W3 / "el1_p_ver_rows").glob("*.json"))

PRIMS = [(1, 2, 1, sp.Rational(3, 5), 2), (2, 0, 3, sp.Rational(5, 2), sp.Rational(7, 3))]
FAMILY_KINDS = [("S", ("d",)), ("Pe", ("A",)), ("D", ("11", "12"))]


def _reference_fields(kind, sigma, prim, x1, x2):
    """B_im = T_X,im phi + sigma T_Xbar,im phi~ (index 3 i + m) from its definition in mpmath, and its first and
    second derivatives by mpmath's own high-precision differences (30 digits): no closed form of a derivative
    is used. Returns value (9,), grad_1 (9, 3), grad_2 (9, 3), lap_1 (9,), lap_2 (9,) at one point."""
    import mpmath as mp
    a, b, c, al, be = prim
    al, be = mp.mpf(al.p) / al.q if hasattr(al, "p") else mp.mpf(al), mp.mpf(be.p) / be.q if hasattr(be, "p") else mp.mpf(be)
    T = sp.lambdify(pfam._X, list(pfam.tensor_sympy(kind)), "mpmath")
    Tb = sp.lambdify(pfam._X, list(pfam.tensor_sympy(pfam.SWAPPED[kind])), "mpmath")

    def B(comp, X):
        r1 = mp.sqrt(X[0]**2 + X[1]**2 + X[2]**2)
        r2 = mp.sqrt(X[3]**2 + X[4]**2 + X[5]**2)
        r = mp.sqrt((X[0] - X[3])**2 + (X[1] - X[4])**2 + (X[2] - X[5])**2)
        phi = r1**a * r2**b * r**c * mp.exp(-al * r1 - be * r2)
        phis = r1**b * r2**a * r**c * mp.exp(-be * r1 - al * r2)
        return T(*X)[comp] * phi + sigma * Tb(*X)[comp] * phis

    old = mp.mp.dps
    mp.mp.dps = 30
    try:
        X0 = [mp.mpf(float(v)) for v in list(x1) + list(x2)]
        val, g, lap = np.zeros(9), np.zeros((9, 6)), np.zeros((9, 6))
        for comp in range(9):
            val[comp] = float(B(comp, X0))
            for j in range(6):
                line = lambda t, j=j, comp=comp: B(comp, X0[:j] + [t] + X0[j + 1:])     # noqa: E731
                g[comp, j] = float(mp.diff(line, X0[j]))
                lap[comp, j] = float(mp.diff(line, X0[j], 2))
        return val, g[:, :3], g[:, 3:], lap[:, :3].sum(axis=1), lap[:, 3:].sum(axis=1)
    finally:
        mp.mp.dps = old


@pytest.mark.parametrize("family,kinds", FAMILY_KINDS)
def test_family_fields_against_the_definition(family, kinds):
    """The value, grad_1, grad_2, lap_1 and lap_2 of u = sum_N C_N B_N,im from `family_fields` (six scalar sums
    per kind and SymPy's derivatives of the tensors) against derivatives of the nine components themselves,
    taken numerically at 30 digits from the definition, at made-up points, for two primitives per kind and two
    columns of made-up coefficients."""
    rng = np.random.default_rng(27)
    n, K = 3, 2
    x1, x2 = rng.normal(size=(n, 3)), rng.normal(size=(n, 3)) * 1.3
    xr = x1 - x2
    b1, b2, b = (np.sqrt(np.einsum("ni,ni->n", v, v)) for v in (x1, x2, xr))
    sigma = pfam.FAMILIES[family]["sigma"]
    arrays = tuple(np.array([float(p[k]) for p in PRIMS]) for k in range(5))
    groups, want = [], [np.zeros((n, 9, K)), np.zeros((n, 9, 3, K)), np.zeros((n, 9, 3, K)), np.zeros((n, 9, K)), np.zeros((n, 9, K))]
    for kind in kinds:
        C = rng.normal(size=(len(PRIMS), K))
        groups.append((kind, arrays, C))
        for j, prim in enumerate(PRIMS):
            for pt in range(n):
                for acc, piece in zip(want, _reference_fields(kind, sigma, prim, x1[pt], x2[pt])):
                    acc[pt] += piece[..., None] * C[j]
    tens = {k: mod.tensor_derivative_fields(k, x1, x2) for kind in kinds for k in (kind, pfam.SWAPPED[kind])}
    fields = mod.family_fields(groups, sigma, x1, x2, xr, b1, b2, b, tens)
    for name, f, w in zip(("value", "grad_1", "grad_2", "lap_1", "lap_2"), fields, want):
        assert f.shape == w.shape
        assert np.max(np.abs(f - w)) < 1e-10 * max(1.0, np.max(np.abs(w))), (family, name)
    # the comparison tells the two electrons apart: grad_2 is not grad_1
    assert np.max(np.abs(fields[2] - want[1])) > 1e-3


def test_tensor_laplacians_vanish_and_shapes():
    """Every tensor is harmonic in each electron's coordinates (SymPy's own derivatives say so; the code does
    not assume it), and the lambdified arrays have the documented shapes."""
    rng = np.random.default_rng(1)
    x1, x2 = rng.normal(size=(4, 3)), rng.normal(size=(4, 3))
    for kind in pfam.KINDS:
        T, D1, D2, L1, L2 = mod.tensor_derivative_fields(kind, x1, x2)
        assert T.shape == (4, 9) and D1.shape == (4, 9, 3) and D2.shape == (4, 9, 3)
        assert np.max(np.abs(L1)) < 1e-14 and np.max(np.abs(L2)) < 1e-14
        ref, _, _ = pfam.tensor_fields(kind, x1, x2)
        assert np.max(np.abs(T.reshape(4, 3, 3) - ref)) < 1e-15


def test_assemble_family_against_the_definition():
    """`assemble_family` on made-up pseudostates against the definition typed out term by term:
    [<u|H_B - E4 - 2 k Q_B|u> - 2 <Q_B d psi|u> - (1/2)||k u + d psi||^2] / (3 s c_f) with u = sum amp_n |n>,
    made-up matrices of H_B, 1/r1 + 1/r2, 1/r over the pseudostates and <d psi|d psi> replaced by the closure."""
    rng = np.random.default_rng(5)
    n, energy, e4, cf3s = 6, -2.1, -1.9, 7.3
    omegas = np.array([-0.04, 0.3, 1.0, 4.0, 30.0, 500.0])
    beta, qyp = rng.normal(size=n), rng.normal(size=n)
    sym = lambda A: A + A.T                                                    # noqa: E731
    HB, V, W = sym(rng.normal(size=(n, n))), sym(rng.normal(size=(n, n))), sym(rng.normal(size=(n, n)))
    ks = np.array([0.01, 0.5, 7.0, 300.0])
    amp, yc, ex = mod.exact_forms(ks, omegas, beta, np.eye(n), V, W, np.zeros((n, n)))
    hb = np.einsum("kn,nm,km->k", amp, HB, amp)
    got, parts = mod.assemble_family(ks, omegas, beta, ex, hb, amp @ qyp, cf3s, energy, e4)
    for j, k in enumerate(ks):
        a = -beta / (omegas + k)
        QB = -energy / 2 * np.eye(n) - mod.Z / 4 * V + W / 2
        first = a @ (HB - e4 * np.eye(n) - 2 * k * QB) @ a
        second = -2 * (-energy / 2 * (a @ beta) + a @ qyp)                     # -2 <Q_B d psi|u>
        square = -0.5 * (k**2 * (a @ a) + 2 * k * (a @ beta) + beta @ beta)   # -(1/2)||k u + d psi||^2
        assert abs(got[j] - (first + second + square) / cf3s) < 1e-11 * max(1.0, abs(got[j]))
    assert abs(sum(parts.values())[0] - got[0]) < 1e-14


@pytest.mark.skipif(not ROWS, reason="no stored rows")
def test_stored_rows_pass_their_checks():
    """Every stored trial row: check 1 (b by quadrature), check 2 (the pointwise sums against the exact matrices
    for each family at every k), check 3 (the pole split), check 4 (<1|H4|1> of the 3S^e family's lowest state
    against R3's E4 of 2^3S), one state below 2^3P in 3S^e and none in the others, and the stored sums."""
    for f in ROWS:
        r = json.loads(f.read_text())
        chk = mod.row_checks(r)
        assert chk["check1"] < 1e-8, f.name
        assert chk["check2"] < 2e-7, (f.name, chk["check2"])
        assert chk["check3"] < 1e-9, f.name
        assert chk["check4"] < 5e-6, (f.name, chk["check4"])
        assert chk["negative_omegas"] == {"S": 1, "Pe": 0, "D": 0}, f.name
        ks, fam = np.array(r["k"]), r["families"]
        total = sum(np.array(p["P_ver"]) for p in fam.values())
        assert np.max(np.abs(total - np.array(r["P_ver"]))) < 1e-12 * np.max(np.abs(total))
        assert np.max(np.abs(ks * total - np.array(r["k_P_ver"]))) < 1e-12 * np.max(np.abs(ks * total))
        for p in fam.values():
            parts = sum(np.array(v) for v in p["parts"].values())
            assert np.max(np.abs(parts - np.array(p["P_ver"]))) < 1e-9 * np.max(np.abs(parts))
        pole = fam["S"]["pole"]
        assert abs(pole["omega_1"] + 0.04206) < 2e-5                             # 2^3S below 2^3P (our own energies)
        assert abs(pole["norm_11_pointwise"] - 1) < 1e-7
        assert abs(pole["double_pole_coefficient"] - (pole["H4_of_state_1"] - r["E4"])) < 1e-14
        assert "TRIAL" in r["label"]


@pytest.mark.slow
def test_small_row_rebuilt():
    """A small row built from scratch (state Omega = 4, families Omega = 2, three rungs, order 4): every built-in
    check at the level this coarse quadrature allows, and the pole where our own energies put it."""
    args = types.SimpleNamespace(omega_s=4, omega=2, rungs=["5", "20", "80"], steep_omega=None, amax=1, cplus=0,
                                 cross=False, spectator=[], order=4, kgrid=[0.01, 1.0, 100.0], e4=None, chunk=400,
                                 workers=1, out=None)
    r = mod.build(args)
    chk = mod.row_checks(r)
    assert chk["check1"] < 1e-5 and chk["check2"] < 1e-4 and chk["check3"] < 1e-9
    assert chk["check4"] < 1e-3
    assert chk["negative_omegas"] == {"S": 1, "Pe": 0, "D": 0}
    assert all(v < 0 for v in r["k_P_ver"])


def test_double_pole_kernels_on_made_up_poles():
    """The closed forms of the pole terms' k integrals. For omega > 0 they are ordinary integrals (mpmath). For
    omega < 0 (a pole inside the range) the first is a principal value and the other two are Hadamard finite
    parts, checked two ways: against the definition, lim [int over |k - k0| > eps of g(k)/(k - k0)^2 - 2 g(k0)/eps],
    and as minus the derivative of the principal value with respect to omega (a central difference)."""
    import mpmath as mp
    mp.mp.dps = 40
    for om, K in ((0.3, 5.0), (2.0, 300.0), (7.5, 0.4)):
        I1, I2, I3 = (float(v) for v in mod.double_pole_kernels(om, K))
        assert abs(I1 - mp.quad(lambda k: k / (om + k), [0, K])) < 1e-12 * K
        assert abs(I2 - mp.quad(lambda k: k / (om + k)**2, [0, K])) < 1e-12
        assert abs(I3 - mp.quad(lambda k: k**2 / (om + k)**2, [0, K])) < 1e-12 * K
    for om, K in ((-0.042065, 1.0), (-0.042065, 3000.0), (-0.7, 2.5)):
        k0, eps = mp.mpf(-om), mp.mpf(10)**-12
        I1, I2, I3 = (float(v) for v in mod.double_pole_kernels(om, K))
        pv = K + k0 * mp.log((K - k0) / k0)                       # int [k - k0]/(k - k0) dk + k0 ln((K - k0)/k0)
        assert abs(I1 - pv) < 1e-12 * K
        for g, got in ((lambda k: k, I2), (lambda k: k**2, I3)):
            outside = (mp.quad(lambda k: g(k) / (k - k0)**2, mp.linspace(0, k0 - eps, 4))
                       + mp.quad(lambda k: g(k) / (k - k0)**2, [k0 + eps, 2 * k0, K]))
            assert abs(got - (outside - 2 * g(k0) / eps)) < 1e-9 * max(1.0, abs(got)), (om, K)
        h = 1e-5 * abs(om)
        d1 = (mod.double_pole_kernels(om + h, K)[0] - mod.double_pole_kernels(om - h, K)[0]) / (2 * h)
        assert abs(I2 + float(d1)) < 1e-6 * max(1.0, abs(I2))


def test_zero_k_identity_on_a_small_state():
    """The averages on the state alone that a row must give at k = 0 (u = R psi), on the state at Omega = 4 with
    a coarse quadrature: <d psi|R psi> = -3 by parts (Thomas-Reiche-Kuhn), and <R psi|T|R psi> from the gradients
    equals the one from the Laplacians, which tests the typed fields of the nine components R_i psi_m."""
    r = mod.zero_k_identity(4, order=4)
    assert abs(r["bu"] + 3) < 2e-3
    assert abs(r["T_from_gradients"] / r["T_from_laplacians"] - 1) < 3e-3
    assert abs(r["norm_rel"]) < 1e-3
    assert abs(sum(r["hb_parts"].values()) - r["hb"]) < 1e-12


@pytest.mark.parametrize("name,limits", [("el1_p_ver_zero_k.json", {"uu": 1e-4, "hb": 1e-4, "bu": 1e-6, "qy": 1e-5}),
                                         ("el1_p_ver_zero_k_S8.json", {"uu": 1e-4, "hb": 1e-4, "bu": 1e-6, "qy": 1e-5}),
                                         ("el1_p_ver_zero_k_S10.json", {"uu": 5e-6, "hb": 5e-6, "bu": 1e-6, "qy": 2e-6})])
def test_stored_zero_k_comparisons(name, limits):
    """The stored comparison of a row with k = 0 in its grid against the averages on its state alone (order 8):
    the families give <R psi|R psi>, <R psi|H_B|R psi>, <d psi|R psi> and <Q_Y d psi|R psi> back within the
    limits (relative), and the stored differences are those of the stored row."""
    f = W3 / name
    if not f.exists():
        pytest.skip("not stored")
    d = json.loads(f.read_text())
    got = d["orders"]["8"]["families_state_difference"]
    for key, lim in limits.items():
        fam, state, diff = got[key]
        assert abs(diff / state) < lim, (name, key, diff / state)
    row = json.loads((W3 / "el1_p_ver_rows" / d["row"]).read_text())
    again = mod.zero_k_check(row, d["orders"]["8"]["identity"])
    for key in limits:
        assert abs(again[key][2] - got[key][2]) < 1e-12 * max(1.0, abs(got[key][0]))


# ------------------------------------------------------------------------------------------------
# Run 28: the k integral across the double pole
# ------------------------------------------------------------------------------------------------
def _made_up_row(n_nodes):
    """A row with the fields `low_integrals` reads, from made-up pseudostates: a family with one omega < 0 (the
    pole) and a family without. Returns (row, direct): direct(f, k) is the family's P_ver at any complex k,
    typed in mpmath from the docstring's formula, with no split at the pole and no kernel in it."""
    import mpmath as mp
    import el1_ver
    rng = np.random.default_rng(28)
    energy, e4, s = -2.13, -1.97, 0.7
    spec = {"S": np.array([-0.042065, 0.0645, 0.31, 4.2, 61.0, 930.0]), "Pe": np.array([0.071, 1.1, 29.0, 720.0])}
    ks, wg, last = el1_ver.gl_grid(n=n_nodes)
    row = {"s": s, "k": [float(k) for k in ks], "families": {},
           "gl": {"n": n_nodes, "edges": [float(e) for e in el1_ver.EDGES], "last": [int(m) for m in last],
                  "weights": [float(x) for x in wg]}}
    made = {}
    for fam, om in spec.items():
        n = om.size
        sym = lambda: (lambda a: (a + a.T) / 2)(rng.normal(size=(n, n)))          # noqa: E731
        HB, V, W, T = sym(), sym(), sym(), sym()
        beta, qyp = rng.normal(size=n) + 2.0, rng.normal(size=n)
        Y = np.eye(n)
        cf3s = mod.CONTRACTION[fam] * 3 * s
        amp, yc, ex = mod.exact_forms(ks, om, beta, Y, V, W, T)
        hb = np.einsum("ik,ij,jk->k", yc, HB, yc)
        pver, _ = mod.assemble_family(ks, om, beta, ex, hb, amp @ qyp, cf3s, energy, e4)
        part = {"omegas": [float(x) for x in om], "beta": [float(x) for x in beta], "P_ver": [float(x) for x in pver]}
        if fam == "S":
            reg = lambda k: -beta[1:] / (om[1:] + k)                              # noqa: E731
            cr = np.array([reg(k) for k in ks])                                    # (K, n - 1)
            hb_rr = np.einsum("ki,ij,kj->k", cr, HB[1:, 1:], cr)
            hb_r1 = cr @ HB[1:, 0]
            k0 = -om[0]
            cp = reg(k0)
            tp = float(np.sqrt(np.sum(cp**2)))
            hp = (float(cp @ HB[1:, 1:] @ cp), float(cp @ HB[1:, 1:] @ cp + 2 * tp * (cp @ HB[1:, 0]) + tp**2 * HB[0, 0]))
            part["pole"] = {"omega_1": float(om[0]), "beta_1": float(beta[0]),
                            "split": mod.pole_split(ks, om, beta, Y, V, W, qyp, hb_rr, hb_r1, float(HB[0, 0]), energy, e4,
                                                    pver * cf3s, hb_pole=hp)}
        row["families"][fam] = part
        made[fam] = (om, beta, qyp, HB, V, W, cf3s)

    def direct(fam, k):
        om, beta, qyp, HB, V, W, cf3s = made[fam]
        n = len(om)
        amp = [-mp.mpf(float(beta[i])) / (mp.mpf(float(om[i])) + k) for i in range(n)]
        form = lambda A: sum(amp[i] * mp.mpf(float(A[i, j])) * amp[j] for i in range(n) for j in range(n))   # noqa: E731
        uu = sum(a * a for a in amp)
        qb = -mp.mpf(energy) / 2 * uu - mp.mpf(mod.Z) / 4 * form(V) + form(W) / 2
        bu = sum(amp[i] * mp.mpf(float(beta[i])) for i in range(n))
        qyu = sum(amp[i] * mp.mpf(float(qyp[i])) for i in range(n))
        square = sum((mp.mpf(float(beta[i])) * mp.mpf(float(om[i])) / (mp.mpf(float(om[i])) + k))**2 for i in range(n)) / 2
        return (form(HB) - mp.mpf(e4) * uu - 2 * k * qb + mp.mpf(energy) * bu - 2 * qyu - square) / cf3s
    return row, direct


def test_pole_split_equals_the_direct_assembly():
    """Check 5 on made-up pseudostates: R + amp_1 L + amp_1^2 (Q0 + Q1 k) is the family's part as
    `assemble_family` gives it, at every node (also at nodes 6 % from the pole)."""
    row, _ = _made_up_row(5)
    assert max(abs(x) for x in row["families"]["S"]["pole"]["split"]["check5_split_rel"]) < 1e-12


@pytest.mark.parametrize("n_nodes,tol", [(5, 2e-7), (8, 2e-10)])
def test_low_integrals_against_the_finite_part_by_a_complex_path(n_nodes, tol):
    """F_ver(K) of a made-up row with one pseudostate below the reference state, against Hadamard's finite part
    taken another way: the real part of the integral of the direct, unsplit k P_ver along a path that passes the
    double pole in the upper half plane (for a real-analytic integrand that is the finite part: the double
    pole's antiderivative is single-valued and the simple pole gives the principal value). mpmath, 30 digits.
    No split, no kernel and no node rule is in the reference."""
    import mpmath as mp
    mp.mp.dps = 30
    row, direct = _made_up_row(n_nodes)
    li = mod.low_integrals(row)
    k0 = mp.mpf(0.042065)
    for j, K in enumerate(li["K"]):
        if K not in (0.03, 0.1, 1.0, 100.0, 3000.0):
            continue
        for fam in ("S", "Pe"):
            f = lambda z: z * direct(fam, z)                                       # noqa: E731
            if fam == "S" and K > k0:
                path = [0, mp.mpf("0.02"), mp.mpc(k0, 0.02), mp.mpf("0.07")] + [x for x in (0.1, 1, 10, 100, 1000) if 0.07 < x < K] + [K]
                if K < 0.07:
                    path = [0, mp.mpc(k0 / 2, 0.01), mp.mpc((k0 + K) / 2, 0.005), K]
            else:
                path = [0] + [x for x in (0.01, 0.1, 1, 10, 100, 1000) if x < K] + [K]
            ref = mp.re(mp.quad(f, path))
            assert abs(li["families"][fam][j] - ref) < tol * max(1, abs(ref)), (fam, K, li["families"][fam][j], ref)
    for name, v in li["guards"].items():
        assert max(abs(x) for x in v) < tol, (name, v)


GL_ROWS = [f for f in ROWS if f.name.endswith("_gl5.json")]


@pytest.mark.skipif(not GL_ROWS, reason="no stored rows on nodes")
def test_stored_rows_on_nodes():
    """Rows built with --gl 5 (run 28): check 5 (the whole 3S^e part split at the pole against the direct one),
    the four guards of the k quadrature at every edge, and the stored low integrals against a new reading."""
    for f in GL_ROWS:
        r = json.loads(f.read_text())
        split = r["families"]["S"]["pole"]["split"]
        assert max(abs(x) for x in split["check5_split_rel"]) < 1e-9, f.name
        li = mod.low_integrals(r)
        assert set(li["guards"]) == {"square", "uu", "cross_1", "cross_w"}
        for name, v in li["guards"].items():
            assert max(abs(x) for x in v) < 1e-7, (f.name, name)
        assert np.allclose(li["F_ver"], r["low_integrals"]["F_ver"], rtol=1e-13, atol=0)
        assert len(r["k"]) == 110 and r["gl"]["last"][-1] == 110 and r["gl"]["edges"][-1] == 3000.0
        k0 = -r["families"]["S"]["pole"]["omega_1"]
        assert min(abs(k / k0 - 1) for k in r["k"]) > 0.05                       # no node near the pole


@pytest.mark.slow
def test_small_row_rebuilt_on_nodes():
    """The --gl path from scratch on a tiny case (two nodes per panel, order 4): the pole node's columns, check 5,
    and the low integrals (their guards are coarse with two nodes; only their presence and size are asked)."""
    args = types.SimpleNamespace(omega_s=4, omega=2, rungs=["5", "20", "80"], steep_omega=None, amax=1, cplus=0,
                                 cross=False, spectator=[], order=4, kgrid=None, gl=2, e4=None, chunk=400,
                                 workers=1, out=None)
    r = mod.build(args)
    split = r["families"]["S"]["pole"]["split"]
    assert max(abs(x) for x in split["check5_split_rel"]) < 1e-9 and np.isfinite(split["L_pole"])
    assert mod.row_checks(r)["check3"] < 1e-9
    li = r["low_integrals"]
    assert len(li["F_ver"]) == 22 and all(np.isfinite(li["F_ver"]))
    assert max(abs(x) for v in li["guards"].values() for x in v) < 0.05
