"""W3 run 16: exact matrices for 3D^o and 3F^o states (helium/w3/odd_states.py), the two families of
intermediate states that E_L3 of 2^3P needs besides 3P^o. No value of E_L3 and no published number here."""
import pathlib
import sys

import flint
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import de_states as de  # noqa: E402
import odd_states as od  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402

pytestmark = pytest.mark.slow          # the kernels of the three families take about 35 s to derive

Z = flint.fmpq(2)


def zq(q):
    return Z * to_fmpq(q)


@pytest.mark.parametrize("kind", ["n1", "n2", "111", "112", "122", "222"])
def test_tensors_are_symmetric_traceless_harmonic_and_exchange_as_stated(kind):
    checks = od.tensor_checks(kind)
    assert set(checks) == {"symmetry", "trace", "laplacian", "exchange"}
    for name, values in checks.items():
        assert values and all(v == 0 for v in values), name
    assert any(t != 0 for t in od.tensor(kind))
    assert len(od.tensor(kind)) == 3 ** od.RANK[kind]


def test_general_kernel_routine_gives_de_states_kernels_again():
    """The routine that derives the kernels of the new families, applied to the tensors of de_states.py,
    must give that file's tested kernels term for term."""
    mine, ref = od.kernels("De"), de.kernels()
    assert set(mine) == set(ref)
    for key in ref:
        for part in (0, 1):
            A = {(p, q, s): sp.expand(c) for c, p, q, s in mine[key][part]}
            B = {(p, q, s): sp.expand(c) for c, p, q, s in ref[key][part]}
            assert set(A) == set(B), (key, part)
            assert all(sp.expand(A[k] - B[k]) == 0 for k in A), (key, part)


@pytest.mark.parametrize("family", ["Do", "Fo"])
def test_kinetic_kernels_against_the_cartesian_derivative(family):
    """Every pair of tensors, with every power and exponent different from zero (so the terms with c c' are
    tested too), at a generic point: the stored kernel against direct differentiation in six coordinates."""
    f = (2, 1, 3, sp.Rational(7, 5), sp.Rational(3, 4))
    g = (1, 3, 2, sp.Rational(5, 3), sp.Rational(9, 7))
    point = (sp.Rational(3, 10), sp.Rational(-7, 10), sp.Rational(11, 10),
             sp.Rational(-13, 10), sp.Rational(2, 5), sp.Rational(9, 10))
    for X in od.FAMILIES[family]:
        for Y in od.FAMILIES[family]:
            direct, (r1, r2, r12) = od.cartesian_kernel(X, Y, f, g, point)
            stored = od.kernel_value(family, X, Y, f, g, r1, r2, r12)
            assert abs(sp.N(direct - stored, 40)) < sp.Float("1e-30") * (1 + abs(sp.N(direct, 40))), (X, Y)
            assert abs(sp.N(direct, 20)) > 1e-3, (X, Y)


def test_kernels_are_symmetric_under_exchange_of_f_and_g():
    a, b, c, al, be, ap, bp, cp, alp, bep = od._SYM
    swap = {a: ap, ap: a, b: bp, bp: b, c: cp, cp: c, al: alp, alp: al, be: bep, bep: be}
    for family in ("Do", "Fo"):
        k = od.kernels(family)
        for (X, Y), (con, kin) in k.items():
            assert {(p, q, s): sp.expand(cf) for cf, p, q, s in con} == \
                   {(p, q, s): sp.expand(cf) for cf, p, q, s in k[(Y, X)][0]}
            A = {(p, q, s): sp.expand(cf.subs(swap, simultaneous=True)) for cf, p, q, s in kin}
            B = {(p, q, s): sp.expand(cf) for cf, p, q, s in k[(Y, X)][1]}
            assert set(A) == set(B) and all(sp.expand(A[key] - B[key]) == 0 for key in A), (X, Y)


def _index(basis, kind, a, b, c, alpha, beta):
    return basis.index((kind, Primitive(a, b, c, to_fmpq(alpha), to_fmpq(beta))))


CASES = {
    # name: (sets (kind, omega, alpha/Z, beta/Z), coefficients {(kind, a, b, c, alpha/Z, beta/Z): value}, E/Z^2)
    "Do 3d2p": ([("n1", 2, "1/3", "1/2"), ("n1", 2, "1/2", "1/3")],
                {("n1", 0, 0, 0, "1/3", "1/2"): 1}, "-13/72"),
    "Do 3d3p": ([("n1", 2, "1/3", "1/3"), ("n1", 1, "1/2", "1/3")],
                {("n1", 0, 0, 0, "1/3", "1/3"): 1, ("n1", 0, 1, 0, "1/3", "1/3"): -Z / 6}, "-1/9"),
    "Do 4d2p": ([("n1", 2, "1/4", "1/2"), ("n1", 1, "1/2", "1/4")],
                {("n1", 0, 0, 0, "1/4", "1/2"): 1, ("n1", 1, 0, 0, "1/4", "1/2"): -Z / 12}, "-5/32"),
    "Fo 4f1s": ([("111", 2, "1/4", "1"), ("112", 1, "1/4", "1"), ("111", 1, "1", "1/4"), ("112", 1, "1", "1/4")],
                {("111", 0, 0, 0, "1/4", "1"): 1}, "-17/32"),
    "Fo 4f2s": ([("111", 2, "1/4", "1/2"), ("112", 1, "1/4", "1/2"), ("112", 1, "1/2", "1/4")],
                {("111", 0, 0, 0, "1/4", "1/2"): 1, ("111", 0, 1, 0, "1/4", "1/2"): -Z / 2}, "-5/32"),
    "Fo 3d2p": ([("112", 2, "1/3", "1/2"), ("111", 1, "1/3", "1/2"), ("112", 1, "1/2", "1/3"),
                 ("111", 1, "1/2", "1/3")],
                {("112", 0, 0, 0, "1/3", "1/2"): 1}, "-13/72"),
    "Fo 3d3p": ([("112", 2, "1/3", "1/3"), ("111", 1, "1/3", "1/3")],
                {("112", 0, 0, 0, "1/3", "1/3"): 1, ("112", 0, 1, 0, "1/3", "1/3"): -Z / 6}, "-1/9"),
}


def _case(name):
    sets, coefficients, energy = CASES[name]
    basis = []
    for kind, omega, alpha, beta in sets:
        basis += od.odd_set(omega, zq(alpha), zq(beta), kind)
    c = {_index(basis, k[0], k[1], k[2], k[3], zq(k[4]), zq(k[5])): v for k, v in coefficients.items()}
    return basis, c, to_fmpq(energy) * Z * Z


@pytest.mark.parametrize("name", sorted(CASES))
def test_products_of_hydrogen_like_orbitals_are_exact_eigenfunctions(name):
    """Without the electron repulsion (T - Z V - E S) c = 0 in every row, in exact rational arithmetic: the
    orbital product is a single basis function or a sum of two, and the other rows hold every power of r1,
    r2 and r12 up to the set's Omega and both tensors of the family."""
    basis, c, energy = _case(name)
    res = od.residual(basis, c, Z, energy)
    assert len(res) == len(basis) >= 14
    assert all(r == 0 for r in res)
    # the test can fail: another energy, or another coefficient, leaves a residual
    assert any(r != 0 for r in od.residual(basis, c, Z, energy + flint.fmpq(1, 1000)))
    if len(c) == 2:
        first = min(c)
        assert any(r != 0 for r in od.residual(basis, {first: c[first]}, Z, energy))


def test_matrices_are_symmetric_positive_and_the_same_on_two_workers():
    basis = od.odd_set(2, "1/2", "2", "111") + od.odd_set(1, "2", "1/2", "112") + od.odd_set(1, "1", "1", "112")
    serial = od.build_components(basis)
    parallel = od.build_components(basis, workers=2)
    n = len(basis)
    for A, B in zip(serial, parallel):
        assert all(A[i, j] == B[i, j] for i in range(n) for j in range(n))
        assert all(A[i, j] == A[j, i] for i in range(n) for j in range(n))
    S, T, V, W = serial
    for M in (S, T, V, W):
        assert all(M[i, i] > 0 for i in range(n))
    with pytest.raises(ValueError):
        od.build_components(od.odd_set(1, "1", "2", "n1") + od.odd_set(1, "1", "2", "111"))


def _lowest(basis, charge=2):
    import mpmath as mp
    S, T, V, W = od.build_components(basis)
    n = len(basis)
    mp.mp.dps = 40
    to = lambda M: mp.matrix([[mp.mpf(int(M[i, j].p)) / int(M[i, j].q) for j in range(n)] for i in range(n)])  # noqa: E731
    H = to(T) - charge * to(V) + to(W)
    return mp.eigsy(*_orthogonalized(H, to(S)), eigvals_only=True)[0]


def _orthogonalized(H, S):
    import mpmath as mp
    L = mp.cholesky(S)
    Li = mp.inverse(L)
    return (Li * H * Li.T,)


def test_with_the_repulsion_the_lowest_states_are_where_a_screened_orbital_picture_puts_them():
    """Helium, estimates (a plausibility test of the repulsion's sign and size, not a comparison with a
    published number). 3F^o: 1s4f, a 4f electron outside He+(1s): -2 - 1/32 = -2.03125 with full screening
    (-2.125 without the repulsion). 3D^o: 2p3d, -1/2 - 1/18 = -0.5556 with full screening (-0.7222 without)."""
    fo = od.odd_set(2, "1/4", "2", "111") + od.odd_set(1, "1/4", "2", "112")
    e_f = _lowest(fo)
    assert abs(e_f + 2.03125) < 2e-4
    do = od.odd_set(2, "1/3", "1", "n1") + od.odd_set(2, "1", "1/3", "n1")
    e_d = _lowest(do)
    assert -0.60 < e_d < -0.54


# ---- addendum of run 16: the 3P^o family in the same routine --------------------------------------------------
@pytest.mark.parametrize("kind", ["1", "2", "q1", "q2"])
def test_p_odd_vectors_are_harmonic_and_exchange_as_stated(kind):
    checks = od.tensor_checks(kind)
    assert checks["laplacian"] and all(v == 0 for v in checks["laplacian"])
    assert checks["exchange"] and all(v == 0 for v in checks["exchange"])
    assert len(od.tensor(kind)) == 3 and any(t != 0 for t in od.tensor(kind))


def test_kind_1_gives_pstate_matrices_times_three():
    """pstate.py derives its kernels by another route (Gram matrices of r1, r2 and z, one component). The
    general routine with the vector r1^i, summed over three components, must give 3 times each matrix."""
    from pstate import build_components_p, pstate_set
    prims = pstate_set(2, "3/5", "2") + pstate_set(2, "2", "3/5") + pstate_set(1, "5/2", "5/2")
    mine = od.build_components([("1", f) for f in prims])
    ref = build_components_p(prims)
    n = len(prims)
    assert n == 24
    for A, B in zip(mine, ref):
        assert all(A[i, j] == 3 * B[i, j] for i in range(n) for j in range(n))


P_CASES = {
    "Po 2p1s": ([("1", 2, "1/2", "1"), ("q1", 1, "1/2", "1"), ("1", 1, "1", "1/2")],
                {("1", 0, 0, 0, "1/2", "1"): 1}, "-5/8"),
    "Po 3d2p": ([("q1", 2, "1/3", "1/2"), ("1", 2, "1/3", "1/2"), ("1", 1, "1/2", "1/3"), ("q1", 1, "1/2", "1/3")],
                {("q1", 0, 0, 0, "1/3", "1/2"): 1}, "-13/72"),
}


@pytest.mark.parametrize("name", sorted(P_CASES))
def test_p_odd_orbital_products_are_exact_eigenfunctions(name):
    sets, coefficients, energy = P_CASES[name]
    basis = []
    for kind, omega, alpha, beta in sets:
        basis += od.odd_set(omega, zq(alpha), zq(beta), kind)
    c = {_index(basis, k[0], k[1], k[2], k[3], zq(k[4]), zq(k[5])): v for k, v in coefficients.items()}
    e = to_fmpq(energy) * Z * Z
    res = od.residual(basis, c, Z, e)
    assert len(res) == len(basis) >= 18
    assert all(r == 0 for r in res)
    assert any(r != 0 for r in od.residual(basis, c, Z, e + flint.fmpq(1, 1000)))


def test_p_odd_kinetic_kernels_against_the_cartesian_derivative():
    f = (2, 1, 3, sp.Rational(7, 5), sp.Rational(3, 4))
    g = (1, 3, 2, sp.Rational(5, 3), sp.Rational(9, 7))
    point = (sp.Rational(3, 10), sp.Rational(-7, 10), sp.Rational(11, 10),
             sp.Rational(-13, 10), sp.Rational(2, 5), sp.Rational(9, 10))
    for X in od.FAMILIES["Po"]:
        for Y in od.FAMILIES["Po"]:
            direct, (r1, r2, r12) = od.cartesian_kernel(X, Y, f, g, point)
            stored = od.kernel_value("Po", X, Y, f, g, r1, r2, r12)
            assert abs(sp.N(direct - stored, 40)) < sp.Float("1e-30") * (1 + abs(sp.N(direct, 40))), (X, Y)
