"""Tests for task R3 (W2), run 6: the P^e matrices (helium/w2/pe_states.py) and the spin-dependent
second-order terms E_B and E_C of helium 2^3S (spin_second_order.py, spin_second_order_23S.py).
All physics numbers are estimates."""
import json
import pathlib
import sys
from decimal import Decimal

import flint
import mpmath
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

import pe_states as pe  # noqa: E402
import spin_second_order as sso  # noqa: E402
import spin_second_order_23S as tab  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive, lowest_eigenvalue  # noqa: E402

POINT = {pe._X1[0]: sp.Rational(3, 10), pe._X1[1]: sp.Rational(-2, 5), pe._X1[2]: sp.Rational(7, 10),
         pe._X2[0]: sp.Rational(11, 10), pe._X2[1]: sp.Rational(1, 2), pe._X2[2]: sp.Rational(-9, 10)}
PARAMS = {sso._A: 1, sso._B: 2, sso._C: 1, sso._AL: sp.Rational(3, 2), sso._BE: sp.Rational(1, 2)}


def _cartesian():
    """(r1, r2, r12 as functions of the Cartesian symbols, the three vectors)."""
    v1, v2, n = pe._vectors()
    return sp.sqrt(v1.dot(v1)), sp.sqrt(v2.dot(v2)), sp.sqrt((v1 - v2).dot(v1 - v2)), v1, v2, n


def _lengths():
    R1, R2, R12, *_ = _cartesian()
    return {pe._r1: R1.subs(POINT), pe._r2: R2.subs(POINT), pe._r12: R12.subs(POINT)}


def _evaluate(terms, extra=None):
    """A tuple of (coefficient, p, q, s, m) at PARAMS and POINT, to 40 digits."""
    r1, r2, r12 = pe._r1, pe._r2, pe._r12
    expr = sum(coeff * r1**p * r2**q * r12**s / (r1**2 + r2**2) ** m for coeff, p, q, s, m in terms)
    return sp.N(expr.subs(PARAMS).subs(extra or {}).subs(_lengths()), 40)


def test_pe_overlap_kernel_is_heron():
    """n.n = r1^2 r2^2 - (r1.r2)^2 is sixteen times the squared area of the triangle, divided by four."""
    r1, r2, r12 = pe._r1, pe._r2, pe._r12
    nn = sum(c * r1**p * r2**q * r12**s for c, p, q, s in pe.kernels()[0])
    assert sp.expand(nn - (r1 + r2 + r12) * (-r1 + r2 + r12) * (r1 - r2 + r12) * (r1 + r2 - r12) / 4) == 0
    assert all(min(p, q, s) >= -2 for _, p, q, s in pe.kernels()[1])


def test_pe_matrices_without_repulsion():
    """Known answers. Without 1/r12 the lowest 3P^e state is 2p2p, n exp(-Z(r1 + r2)/2), with energy
    -Z^2/4: exactly -1 for Z = 2 when that function is the basis. In a basis that does not hold it
    (with powers of r12) the lowest eigenvalue lies above and close; for 1P^e the lowest state is
    2p3p with -Z^2/8 - Z^2/18 = -13/18."""
    f = Primitive(0, 0, 0, to_fmpq(1), to_fmpq(1))
    S, T, V, W = pe.build_components_pe([f], 1)
    assert (T[0, 0] - 2 * V[0, 0]) / S[0, 0] == -1
    for sigma, exact, shift in ((1, -1.0, "-11/10"), (-1, -13 / 18, "-8/10")):
        basis = pe.pe_set(4, "3/2", "3/2", sigma) + pe.pe_set(3, "2", "1/2", sigma)
        S, T, V, W = pe.build_components_pe(basis, sigma)
        for i in range(len(basis)):
            for j in range(i):
                assert S[i, j] == S[j, i] and T[i, j] == T[j, i]
        energy, _ = lowest_eigenvalue(T - 2 * V, S, to_fmpq(shift), prec=256)
        assert exact < float(energy.mid()) < exact + 3e-3
        with_repulsion, _ = lowest_eigenvalue(T - 2 * V + W, S, to_fmpq("-7/10"), prec=256)
        assert float(with_repulsion.mid()) > float(energy.mid())


def test_pe_set_drops_dependent_functions():
    assert len(pe.pe_set(2, "5/2", "4/5", 1)) == len(pe.pe_set(2, "5/2", "4/5", -1)) == 10
    # equal exponents: a <= b for sigma = +1 (7 of the 10), a < b for sigma = -1 (3 of the 10)
    assert len(pe.pe_set(2, "4", "4", 1)) == 7 and len(pe.pe_set(2, "4", "4", -1)) == 3
    with pytest.raises(ValueError):
        pe.build_components_pe(pe.pe_set(1, "4", "4", 1), 0)


def test_spin_weights_of_p06():
    """P06's weights 2/3, 1/3, 1/3 for 2^3S_1, with explicit 4 x 4 spin matrices. For an S state
    <Q^i G Q^j> = delta^ij <Q^k G Q^k>/3, and for a traceless symmetric Q_D,
    <Q^ij G Q^kl> = (delta^ik delta^jl + delta^il delta^jk - (2/3) delta^ij delta^kl) <Q^mn G Q^mn>/10.
    Also H_D = Q_D^ij s^i s^j with Q_D^ij = (delta^ij/r^3 - 3 r^i r^j/r^5)/2."""
    pauli = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
    one = sp.eye(2)
    s1 = [sp.kronecker_product(m, one) for m in pauli]
    s2 = [sp.kronecker_product(one, m) for m in pauli]
    spin = [(a + b) / 2 for a, b in zip(s1, s2)]
    diff = [(a - b) / 2 for a, b in zip(s1, s2)]
    up = sp.Matrix([1, 0, 0, 0])                                     # |up up>, a triplet state

    def mean(m):
        return sp.simplify((up.H * m * up)[0, 0])

    assert mean(sum((m * m for m in spin), sp.zeros(4))) / 3 == sso.OPERATORS["B"]["weight"] == sp.Rational(2, 3)
    assert mean(sum((m * m for m in diff), sp.zeros(4))) / 3 == sso.OPERATORS["C"]["weight"] == sp.Rational(1, 3)
    delta = sp.eye(3)
    total = sp.zeros(4)
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    t = delta[i, k] * delta[j, l] + delta[i, l] * delta[j, k] - sp.Rational(2, 3) * delta[i, j] * delta[k, l]
                    if t:
                        total += t * spin[i] * spin[j] * spin[k] * spin[l]
    assert mean(total) / 10 == sp.Rational(1, 3)
    x, y, z = sp.symbols("x y z", real=True)
    r = sp.sqrt(x**2 + y**2 + z**2)
    vec = [x, y, z]
    h_d = sp.zeros(4)
    q_form = sp.zeros(4)
    for i in range(3):
        for j in range(3):
            tensor = delta[i, j] / r**3 - 3 * vec[i] * vec[j] / r**5
            h_d += tensor * s1[i] * s2[j] / 4
            q_form += tensor / 2 * spin[i] * spin[j]
    assert sp.simplify(h_d - q_form) == sp.zeros(4)


def test_sources_are_n_times_the_derived_scalars():
    """Q_B phi and Q_C phi, differentiated in Cartesian coordinates, equal i n F phi with F from
    scalar_terms, for one primitive at one point (40 digits)."""
    R1, R2, R12, v1, v2, n = _cartesian()
    phi = R1 ** PARAMS[sso._A] * R2 ** PARAMS[sso._B] * R12 ** PARAMS[sso._C] * sp.exp(-PARAMS[sso._AL] * R1 - PARAMS[sso._BE] * R2)
    p1 = sp.Matrix([-sp.I * sp.diff(phi, v) for v in pe._X1])
    p2 = sp.Matrix([-sp.I * sp.diff(phi, v) for v in pe._X2])
    rel = v1 - v2
    half_z = sp.Rational(1, 2)                                       # Z/4 for Z = 2
    q_b = half_z * (v1.cross(p1) / R1**3 + v2.cross(p2) / R2**3) - sp.Rational(3, 4) * rel.cross(p1 - p2) / R12**3
    q_c = half_z * (v1.cross(p1) / R1**3 - v2.cross(p2) / R2**3) + sp.Rational(1, 4) * rel.cross(p1 + p2) / R12**3
    for name, vector in (("B", q_b), ("C", q_c)):
        F = _evaluate(sso.scalar_terms(name)["F"])
        for j in range(3):
            direct = sp.N((vector[j] / phi).subs(POINT), 40)
            assert abs(direct - sp.I * sp.N(n[j].subs(POINT), 40) * F) < sp.Float("1e-30"), (name, j)


def test_reduced_hamiltonian_against_cartesian_laplacians():
    """H (n s) = n h: for the 2p2p function h is (-1 + 1/r12) s, and for u phi of operator B at one
    point the stored g0 equals the Cartesian -(lap1 + lap2)/2 + V applied to n^z u phi (30 digits)."""
    r1, r2, r12 = pe._r1, pe._r2, pe._r12
    s = sp.exp(-r1 - r2)
    assert sp.simplify(sso.reduced_hamiltonian(s) / s - (-1 + 1 / r12)) == 0
    R1, R2, R12, v1, v2, n = _cartesian()
    to_cartesian = {r1: R1, r2: R2, r12: R12}
    terms = sso.scalar_terms("B")
    u = sum(c * r1**p * r2**q * r12**k / (r1**2 + r2**2) ** m for c, p, q, k, m in terms["u"]).subs(PARAMS)
    phi = r1 ** PARAMS[sso._A] * r2 ** PARAMS[sso._B] * r12 ** PARAMS[sso._C] * sp.exp(-PARAMS[sso._AL] * r1 - PARAMS[sso._BE] * r2)
    func = (n[2] * (u * phi).subs(to_cartesian))
    lap = sum(sp.diff(func, v, 2) for v in (*pe._X1, *pe._X2))
    potential = (-2 / R1 - 2 / R2 + 1 / R12)
    direct = sp.N(((-lap / 2 + potential * func) / (n[2] * phi.subs(to_cartesian))).subs(POINT), 40)
    assert abs(direct - _evaluate(terms["g0"])) < sp.Float("1e-28")


def test_transformation_identity_in_exact_arithmetic():
    """<f|G|f> = <f - g|G|f - g> - 2 <f|U> + <g|U> with G = (E - H)^-1 and g = (H - E) U, for any U:
    checked with rational matrices (H symmetric, E below its spectrum is not needed for the algebra)."""
    n = 5
    H = flint.fmpq_mat(n, n, [flint.fmpq((i * j + 3 * (i + j)) % 7, 1 + (i + j) % 3) + (5 * i if i == j else 0)
                              for i in range(n) for j in range(n)])
    H = H + H.transpose()
    E = flint.fmpq(-7, 3)
    f = flint.fmpq_mat(n, 1, [flint.fmpq(2 * i - 3, i + 2) for i in range(n)])
    U = flint.fmpq_mat(n, 1, [flint.fmpq(i * i - 2, 2 * i + 1) for i in range(n)])
    M = flint.fmpq_mat(n, n, [E if i == j else 0 for i in range(n) for j in range(n)]) - H
    g = -(M * U)

    def form(a, b=None):
        b = a if b is None else b
        return (a.transpose() * M.solve(b))[0, 0]

    def dot(a, b):
        return (a.transpose() * b)[0, 0]

    assert form(f) == form(f - g) - 2 * dot(f, U) + dot(g, U)


def test_singular_terms_cancel():
    """The scalar factors F and g = g0 - E u of one primitive with a = 0: near nucleus 1, r1^3 F tends
    to a constant while r1^3 (F - g) falls in proportion to r1; the same for operator B where the
    electrons meet, with r^3. Each check uses the primitives that carry the leading term of psi
    there: no power of r1 at the nucleus, no power of r12 where the electrons meet. (A factor
    r12^c changes the factor of the Laplacian of a direction-dependent constant from -2 to
    c(c + 1) - 2; in the antisymmetric psi the terms with c >= 1 are of higher order in r.)"""
    r1, r2, r12 = pe._r1, pe._r2, pe._r12
    params = {sso._A: 0, sso._B: 1, sso._C: 1, sso._AL: sp.Rational(5, 2), sso._BE: sp.Rational(4, 5)}
    energy = sp.Rational(-87, 40)

    def scalars(name, x1, x2, x12, params=params):
        terms = sso.scalar_terms(name)
        point = {r1: x1, r2: x2, r12: x12}

        def value(key):
            return mpmath.mpf(sp.N(sum(c * r1**p * r2**q * r12**k / (r1**2 + r2**2) ** m
                                       for c, p, q, k, m in terms[key]).subs(params).subs(point), 60))
        return value("F"), value("g0") - mpmath.mpf(energy) * value("u")

    mpmath.mp.dps = 50
    cos = sp.Rational(3, 10)
    for name in ("B", "C"):
        ratios = []
        for eps in (sp.Rational(1, 10**3), sp.Rational(1, 10**5)):
            x2 = sp.Rational(3, 2)
            x12 = sp.sqrt(eps**2 + x2**2 - 2 * eps * x2 * cos)
            F, g = scalars(name, eps, x2, x12)
            assert abs(F) * float(eps) ** 3 > 1e-3
            ratios.append(abs((F - g) / F))
        assert ratios[0] < 0.05 and ratios[1] < ratios[0] / 30
    ratios = []
    for eps in (sp.Rational(1, 10**3), sp.Rational(1, 10**5)):       # the electrons meet: r12 = eps
        x1 = sp.Rational(3, 2)
        x2 = sp.sqrt(x1**2 + eps**2 + 2 * x1 * eps * cos)
        F, g = scalars("B", x1, x2, eps, params={**params, sso._C: 0})
        assert abs(F) * float(eps) ** 3 > 1e-3
        ratios.append(abs((F - g) / F))
    assert ratios[0] < 0.05 and ratios[1] < ratios[0] / 30


def test_stored_terms_have_the_expected_shape():
    """The stored terms (spin_second_order_terms.json; a slow test derives them again): F has the six
    terms of the two printed operators, u of operator C has no electron-electron part, and only
    operator B carries powers of 1/(r1^2 + r2^2)."""
    b, c = sso.scalar_terms("B"), sso.scalar_terms("C")
    assert len(b["F"]) == len(c["F"]) == 6
    assert {t[4] for t in b["u"]} == {0, 1} and {t[4] for t in c["u"]} == {0}
    assert {t[4] for t in c["g0"]} == {0} and max(t[4] for t in b["g0"]) >= 2
    r1, r2, r12 = pe._r1, pe._r2, pe._r12
    a, bb, cc, al, be = sso._A, sso._B, sso._C, sso._AL, sso._BE
    F_b = sum(co * r1**p * r2**q * r12**s for co, p, q, s, m in b["F"])
    expected = (cc / r12**2) / 2 * (1 / r1**3 - 1 / r2**3) + sp.Rational(3, 4) / r12**3 * ((a / r1 - al) / r1 - (bb / r2 - be) / r2)
    assert sp.simplify(F_b - expected) == 0


def test_stored_rows_table_and_rule():
    """The committed table is what the script writes from the committed rows; the rule's checks
    hold; and the stored values are the rule applied to the rows."""
    data = tab.load()
    assert (W2 / "spin_second_order_23S.txt").read_text() == tab.table(data)
    for name in tab.NAMES:
        rows = data["rows"][name]
        assert tab.checks(rows) == []
        value, u, parts = tab.apply_rule(rows, name)
        assert data["values"][f"E_{name}"] == f"{value:.12f}" and data["u"][f"E_{name}"] == f"{u:.2e}"
        assert parts["noise"] == tab.noise_term(name, parts["omega_S"], parts["omega_P"]) and parts["noise"] >= 0
        assert parts["omega_S"] == max(r["omega_S"] for r in rows) and u > 0
        for r in rows:                                               # the pieces add up
            total = float(r["smooth_second_order"]) - 2 * float(r["X_f"]) + float(r["X_g"])
            assert total == pytest.approx(float(r["transformed"]), abs=2e-11)


def test_rule_on_made_up_rows(monkeypatch):
    def row(s, p, n, value):
        return {"omega_S": s, "omega_P": p, "quadrature_n": n, "rule": "log", "transformed": value,
                "plain": "-0.5", "smooth_second_order": str(-p / 100)}
    rows = [row(8, 4, 8, "-1.0"), row(8, 6, 8, "-1.1"), row(10, 4, 8, "-1.05"), row(10, 6, 8, "-1.13"), row(10, 6, 6, "-1.131")]
    monkeypatch.setattr(tab, "noise_term", lambda name, s, p: Decimal("0.0005") if (s, p) == (10, 6) else None)
    value, u, parts = tab.apply_rule(rows, "B")
    assert float(value) == -1.13 and float(u) == pytest.approx(2 * 0.08 + 2 * 0.03 + 2 * 0.001 + 0.0005)
    assert tab.apply_rule(rows[:3], "B") is None
    monkeypatch.setattr(tab, "noise_term", lambda name, s, p: None)   # no diagnostic for the value's basis: no value
    assert tab.apply_rule(rows, "B") is None
    assert tab.checks(rows) != []                                    # the made-up plain sums lie above, but do not fall


def test_noise_diagnostics_as_stored():
    """What NOTES.md 12a and 12d say about the stored diagnostics (estimates). E'_A: the change of the
    second-order part under relative noise 1e-14 on the right-hand side grows by orders of
    magnitude with Omega. E_B and E_C: at the value's basis the noise terms are the ones in the
    table, and one step smaller in Omega_P they are a thousand times smaller."""
    def worst(row, eps):
        return max(abs(c) for c in row["changes"][eps])

    ea = {r["omega"]: r for r in json.loads((W2 / "ea_prime_noise.json").read_text())["rows"]}
    assert worst(ea[8], "1e-14") < 2e-9 < 1e-6 < worst(ea[10], "1e-14") < 3e-6 < 1e-3 < worst(ea[12], "1e-14") < 0.1
    assert worst(ea[8], "1e-12") < 3e-6 and worst(ea[10], "1e-12") > 1e-3 and worst(ea[12], "1e-12") > 90
    # the actual rounding effect of E'_A: two summation orders of the same right-hand side
    order = {r["omega"]: abs(r["change"]) for r in json.loads((W2 / "ea_prime_noise.json").read_text())["summation_order"]["rows"]}
    assert order[8] < 1e-10 and order[10] < 1e-8 and 1.2e-3 < order[12] < 1.3e-3
    rows = {(r["name"], r["omega_P"]): r for r in json.loads((W2 / "spin_second_order_noise.json").read_text())["rows"]}
    assert all(r["omega_S"] == 12 for r in rows.values())
    assert 3.0e-7 < worst(rows[("B", 10)], "1e-12") < 3.1e-7 and 9.2e-9 < worst(rows[("C", 10)], "1e-12") < 9.3e-9
    assert worst(rows[("B", 8)], "1e-12") < 2e-10 and worst(rows[("C", 8)], "1e-12") < 2e-12
    assert worst(rows[("B", 10)], "1e-14") < 1e-10 and worst(rows[("C", 10)], "1e-14") < 1e-12


def test_run7_summation_order_diagnostic_as_stored():
    """Run 7: the right-hand sides of E_B and E_C at the basis of their values, summed in another order
    (spin_second_order_summation.py). The change of the second-order part is far below the noise term
    already in u, and the stored values and u are those of run 6."""
    rows = {r["name"]: r for r in json.loads((W2 / "spin_second_order_summation.json").read_text())["rows"]}
    assert set(rows) == {"B", "C"}
    for r in rows.values():
        assert (r["omega_S"], r["omega_P"], r["quadrature_n"], r["chunks"]) == (12, 10, 6, [20000, 15000])
        assert r["change"] == r["second_order_other_order"] - r["second_order"]
    assert abs(rows["B"]["change"]) < 2e-12 and abs(rows["C"]["change"]) < 1e-13
    stored = json.loads((W2 / "spin_second_order_23S.json").read_text())
    assert stored["values"] == {"E_B": "-0.018722076127", "E_C": "-0.001107754974"}
    assert stored["u"] == {"E_B": "4.52e-7", "E_C": "3.48e-8"}
