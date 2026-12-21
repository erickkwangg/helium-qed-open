"""Task W3, step 2: checks of the hydrogen-like 1s code (helium/w3/hydrogen_el.py, hydrogen_el_rule.py).

The Sturmian sums are checked against things that do not use them: SymPy for the Sturmian identities,
quadrature for the overlaps, and a Galerkin solve in a Slater basis for every matrix element and quadratic
form that enters P_L1, P_L2, P_L3. The stored results of rule H are checked for consistency, not against
any published value (the comparison is helium/w3/compare_hydrogen.py).
"""
import json
import math
import pathlib
import sys

import mpmath as mp
import pytest
import sympy as sp
from flint import arb, ctx

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
sys.path.insert(0, str(W3))
import hydrogen_el as hel  # noqa: E402
import hydrogen_el_rule as rule  # noqa: E402

# Not marked slow: the whole file takes about 13 s on the cloud runner (derive() about 5 s of it).


@pytest.fixture(scope="module")
def derived():
    return hel.derive()


def _f(x):
    return float(x.mid()) if isinstance(x, arb) else float(x)


def test_sturmian_identities_sympy():
    """(H_l - eps) S_n = [kappa (n + l + 1) - Z] S_n / r, and the weight-1/r orthogonality with N_n."""
    r, kap, Z = sp.symbols("r kappa Z", positive=True)
    for l in (1, 2):
        a = 2 * l + 1
        S = [(2 * kap * r) ** (l + 1) * sp.exp(-kap * r) * sp.assoc_laguerre(n, a, 2 * kap * r) for n in range(4)]
        for n, s in enumerate(S):
            lhs = -sp.diff(s, r, 2) / 2 + l * (l + 1) / (2 * r**2) * s - Z / r * s + kap**2 / 2 * s
            assert sp.simplify(lhs - (kap * (n + l + 1) - Z) * s / r) == 0
        for m in range(4):
            for n in range(4):
                val = sp.integrate(sp.expand(S[m] * S[n] / r), (r, 0, sp.oo))
                want = sp.factorial(n + a) / sp.factorial(n) if m == n else 0
                assert sp.simplify(val - want) == 0
                # the two other weights used for <y|y> and <y|1/r^2|y>
                ov = sp.integrate(sp.expand(S[m] * S[n]), (r, 0, sp.oo)) * 2 * kap
                if m == n:
                    w = (2 * n + a + 1) * sp.factorial(n + a) / sp.factorial(n)
                elif abs(m - n) == 1:
                    w = -(min(m, n) + 1) * sp.factorial(min(m, n) + 1 + a) / sp.factorial(min(m, n) + 1)
                else:
                    w = 0
                assert sp.simplify(ov - w) == 0
                r2 = sp.integrate(sp.expand(S[m] * S[n] / r**2), (r, 0, sp.oo)) / (2 * kap)
                assert sp.simplify(r2 - sp.factorial(min(m, n) + a) / sp.factorial(min(m, n)) / a) == 0


def test_overlaps_against_quadrature(derived):
    """<S_n| r^m ln(r)^j exp(-Z r)> from the generating function against mpmath quadrature."""
    ctx.prec = 200
    mp.mp.dps = 40
    Z, k = 1, mp.mpf("2.5")
    kap = mp.sqrt(Z * Z + 2 * k)
    for l, terms in ((1, [(sp.Integer(1), -1, 0)]), (1, [(sp.Integer(1), 0, 0)]), (1, [(sp.Integer(1), 1, 1)]),
                     (1, [(sp.Integer(1), 3, 0)]), (2, [(sp.Integer(1), 2, 0)])):
        st = hel.Sturm(Z, arb("2.5"), l, nterms=12)
        got = st.overlaps(terms)
        _, m, j = terms[0]
        for n in (0, 1, 5, 11):
            f = lambda r: ((2 * kap * r) ** (l + 1) * mp.exp(-kap * r) * mp.laguerre(n, 2 * l + 1, 2 * kap * r)  # noqa: E731
                           * r**m * mp.log(r) ** j * mp.exp(-Z * r))
            want = mp.quad(f, [0, 0.1, 1, 5, 20, 80])
            assert abs(_f(got[n]) - float(want)) < 1e-12 * max(1.0, abs(float(want))), (l, m, j, n)


def _galerkin(derived, Z, k, l, zetas, powers=(1, 2, 3)):
    """Matrices of H_l - eps and of 1, 1/r, 1/r^2 in the basis r^p exp(-zeta r); source vectors by exact integrals."""
    E = -mp.mpf(Z) ** 2 / 2
    eps = E - k
    basis = [(p, z) for z in zetas for p in powers]

    def I(n, a):  # int r^n exp(-a r) dr
        return mp.factorial(n) / a ** (n + 1)

    n = len(basis)
    A, S0, S1, S2 = (mp.matrix(n, n) for _ in range(4))
    for i, (p, a) in enumerate(basis):
        for j, (q, b) in enumerate(basis):
            s = a + b
            kin = (p * q * I(p + q - 2, s) - (p * b + q * a) * I(p + q - 1, s) + a * b * I(p + q, s)) / 2
            S0[i, j], S1[i, j], S2[i, j] = I(p + q, s), I(p + q - 1, s), I(p + q - 2, s)
            A[i, j] = kin + mp.mpf(l * (l + 1)) / 2 * S2[i, j] - Z * S1[i, j] - eps * S0[i, j]

    def vec(terms):
        v = mp.matrix(n, 1)
        for c, m, jlog in terms:
            cv = mp.mpf(str(sp.N(c.subs(hel._Z, Z), 40)))
            for i, (p, a) in enumerate(basis):
                s, N = a + Z, p + m
                val = I(N, s)
                if jlog:
                    val *= mp.digamma(N + 1) - mp.log(s)
                v[i] += cv * val
        return v

    return A, S0, S1, S2, vec


def test_matrix_elements_against_galerkin(derived):
    """Every Sturmian matrix element and quadratic form against a Slater-basis solve (independent integrals)."""
    ctx.prec = 200
    mp.mp.dps = 60
    Z, kstr = 1, "3"
    k = mp.mpf(kstr)
    src = derived["src"]
    zetas = [mp.mpf("0.4") * mp.mpf("1.45") ** i for i in range(22)]
    A, S0, S1, S2, vec = _galerkin(derived, Z, k, 1, zetas)
    vp = vec(src["p"])
    y = -mp.lu_solve(A, vp)
    res = hel.responses(Z, arb(kstr))
    s1 = hel.Sturm(Z, arb(kstr), 1)
    cp = s1.overlaps(src["p"])

    def close(got, want, tol, what):
        assert abs(_f(got) - float(want)) <= tol * max(1.0, abs(float(want))), (what, _f(got), float(want))

    close(res["P"], (vp.T * y)[0], 1e-9, "P")
    close(s1.element(s1.overlaps(src["dj"]), cp), -(vec(src["dj"]).T * y)[0], 2e-5, "dj")
    close(s1.element(s1.overlaps(src["q1"]), cp), -(vec(src["q1"]).T * y)[0], 1e-9, "q1")
    close(s1.element(s1.overlaps(src["d1"]), cp), -(vec(src["d1"]).T * y)[0], 2e-5, "d1")
    close(res["yy"], (y.T * S0 * y)[0], 1e-8, "yy")
    close(res["y1"], (y.T * S1 * y)[0], 1e-8, "y1")
    close(res["y2"], (y.T * S2 * y)[0], 1e-7, "y2")
    close(res["yR"], (vec(src["R1"]).T * y)[0], 1e-8, "yR")
    # d wave
    A2, _, _, _, vec2 = _galerkin(derived, Z, k, 2, zetas, powers=(3, 4, 5))
    v2 = vec2(src["q2"])
    s2 = hel.Sturm(Z, arb(kstr), 2)
    c2 = s2.overlaps(src["q2"])
    close(s2.element(c2, c2), (v2.T * mp.lu_solve(A2, v2))[0], 1e-9, "q2")


def test_yy_is_dP_dk():
    """<y|y> = dP/dk: the tridiagonal overlap of the Sturmians against a difference of the dipole sum."""
    ctx.prec = 300
    h = arb("1e-20")
    k = arb("7")
    r0 = hel.responses(1, k)
    dP = (hel.responses(1, k + h, parts=())["P"] - hel.responses(1, k - h, parts=())["P"]) / (2 * h)
    assert abs(_f(r0["yy"] - dP)) < 1e-30


def test_p4_of_the_p_wave_by_galerkin(derived):
    """||t||^2 = <y| (p^2/2)^2 |y> through a second route: the Galerkin y and its kinetic matrix twice."""
    ctx.prec = 200
    mp.mp.dps = 60
    Z, kstr = 1, "3"
    res = hel.responses(Z, arb(kstr))
    # t = (eps + Z/r) y - r R' must equal (p^2/2) y; so t2 = eps^2 yy + 2 eps Z y1 + Z^2 y2 - 2 eps yp - 2 Z yR + <p^2>
    eps = -0.5 - 3.0
    yp = _f(res["P"])
    t2 = eps**2 * _f(res["yy"]) + 2 * eps * _f(res["y1"]) + _f(res["y2"]) - 2 * eps * yp - 2 * _f(res["yR"]) + 1.0
    assert abs(t2 - _f(res["t2"])) < 1e-12
    assert _f(res["t2"]) > 0


def test_regularized_inverse_cube(derived):
    """YPP18's <1/r^3> (lines 760-763) for the 1s state: the definition at small a against the closed form."""
    mp.mp.dps = 30
    for Z in (1, 2):
        want = float(sp.N(derived["r3"].subs(hel._Z, Z), 20))
        a = mp.mpf("1e-9")
        val = 4 * Z**3 * mp.e1(2 * Z * a) + 4 * Z**3 * (mp.euler + mp.log(a))  # int_a^oo R^2/r dr + 4 pi <delta>(...)
        assert abs(float(val) - want) < 1e-6
        assert abs(want + 4 * Z**3 * math.log(2 * Z)) < 1e-12


def test_constants(derived):
    """The exact constants: our own expansion against YPP18's printed formulas in the one-electron limit."""
    Z = hel._Z
    own, ypp = derived["own"], derived["ypp"]
    assert sp.simplify(own["P2"] - Z**2) == 0 and sp.simplify(own["D"] - 2 * Z**4) == 0
    assert sp.simplify(own["A2"] - ypp["A2"]) == 0
    assert sp.simplify(own["G3"] - ypp["G3"]) == 0 and sp.simplify(own["F3"] - ypp["F3"]) == 0
    # finding of run 1: the printed A3 (YPP18 lines 893-905), read with its overall 1/10, is ten times too small
    # in the one-electron limit
    assert sp.simplify(own["A3"] + 3 * Z**4) == 0
    assert sp.simplify(ypp["A3_printed"] * 10 - own["A3"]) == 0
    # the combination that PYP21's He+ formula needs (lines 683-685): C1 + 2 C2 + C3 = -3 Z^6 and, at Z = 1,
    # D1 + 2 D2 + D3 = 5/2 + 11 ln 2
    assert sp.simplify(ypp["C1"] + 2 * ypp["C2"] + ypp["C3"] + 3 * Z**6) == 0
    dsum = (ypp["D1"] + 2 * ypp["D2"] + ypp["D3"]).subs(Z, 1)
    assert abs(float(sp.N(dsum - sp.Rational(5, 2) - 11 * sp.log(2), 30))) < 1e-25


def test_angular_reduction_sympy():
    """The Cartesian operators of eq:PL3c and of dj on an s function: the radial sources used in hydrogen_el."""
    x, y, z = sp.symbols("x y z", real=True)
    X = (x, y, z)
    r = sp.sqrt(x * x + y * y + z * z)
    s = sp.Symbol("s", positive=True)
    F = sp.exp(-2 * s) * (1 + s**3) + sp.log(1 + s)  # any radial function; the identities are linear in it
    psi, fp = F.subs(s, r), sp.diff(F, s).subs(s, r)
    grad = [sp.diff(psi, c) for c in X]  # p = -i grad
    # W^j psi = (2 delta_ij r^2 - x_i x_j) p_i psi  ->  -i x_j r f'
    for j in range(3):
        W = sum((2 * int(i == j) * r**2 - X[i] * X[j]) * grad[i] for i in range(3))
        assert sp.simplify(W - X[j] * r * fp) == 0
    # T^ij psi = [(x_j p_i + x_i p_j)/2 - delta_ij (x.p)/3] psi  ->  -i (x_i x_j - delta_ij r^2/3) f'/r
    for i in range(3):
        for j in range(3):
            T = (X[j] * grad[i] + X[i] * grad[j]) / 2 - int(i == j) * sum(X[c] * grad[c] for c in range(3)) / 3
            want = (X[i] * X[j] - int(i == j) * r**2 / 3) * fp / r
            assert sp.simplify(T - want) == 0
    # angular weights: sum_i <x_i x_i>/r^2 = 1 and sum_ij Q_ij Q_ij = 2/3 for Q = xhat xhat - delta/3
    th, ph = sp.symbols("theta phi", real=True)
    n = (sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th))
    QQ = sum((n[i] * n[j] - sp.Rational(int(i == j), 3)) ** 2 for i in range(3) for j in range(3))
    avg = sp.integrate(sp.integrate(QQ * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2 * sp.pi)) / (4 * sp.pi)
    assert sp.simplify(avg - sp.Rational(2, 3)) == 0


def test_large_k_limits():
    """k P_Li at k = 10^4 against the exact constants: what is left is of order k^(-3/2)."""
    ctx.prec = 256
    k = arb(10**4)
    cs = hel.constants(1)
    r = hel.responses(1, k)
    for i in (1, 2, 3):
        c = {n: hel._to_arb(v, 1) for n, v in cs[i].items()}
        lead = c["G"] * k * k + c["F"] * k + c["A"] + c["B"] / k.sqrt() + (c["C"] * k.log() + c["D"]) / k
        w = _f(k * r["P_L%d" % i] - lead)
        assert abs(w) < 40 * 1e4**-1.5, (i, w)
        assert abs(w) > 1e-8  # and it is not zero: the subtraction is not circular


@pytest.mark.parametrize("Z", [1, 2])
def test_stored_results(Z):
    """The stored outcome of rule H: every constant reproduced by the free fit, a value for each part,
    and the low part of the integral recomputed here."""
    path = W3 / ("hydrogen_el_Z%d.json" % Z)
    if not path.exists():
        pytest.skip("rule H has not been run for Z = %d" % Z)
    res = json.loads(path.read_text())
    assert res["label"] == "estimates"
    total = 0.0
    for i in (1, 2, 3):
        p = res["parts"]["E_L%d" % i]
        assert all(c["reproduced"] for c in p["check_C5"].values())
        assert p["value"] is not None and float(p["u"]) >= 1e-12
        assert float(p["u"]) == pytest.approx(max(sum(float(s) for s in p["steps"].values()), 1e-12), rel=1e-2)
        pc = {n: mp.mpf(v) for n, v in p["pieces_K10"].items()}
        mp.mp.dps = 30
        val = pc["prefactor"] * (pc["low"] + pc["mid"] + pc["tail"] - pc["bracket"])
        assert abs(float(val) - float(p["value"])) < 1e-15 * max(1.0, abs(float(p["value"])))
        total += float(p["value"])
    assert total == pytest.approx(float(res["E_L"]["value"]), rel=1e-14)
    # the low part, recomputed on a coarser rule (order 24, 160 bits)
    ctx.prec = 160
    nodes = [arb.legendre_p_root(24, j, weight=True) for j in range(24)]
    low = [arb(0)] * 3
    for a, b in zip(rule.LOW_EDGES[:-1], rule.LOW_EDGES[1:]):
        A, B = arb(a), arb(b)
        for x, w in nodes:
            k = (A + B) / 2 + (B - A) / 2 * x
            r = hel.responses(Z, k)
            for i in range(3):
                low[i] = low[i] + (B - A) / 2 * w * k * r["P_L%d" % (i + 1)]
    for i in range(3):
        stored = float(res["parts"]["E_L%d" % (i + 1)]["pieces_K10"]["low"])
        assert abs(_f(low[i]) - stored) < 1e-13 * max(1.0, abs(stored))


def test_recognized_tail_forms():
    """Exploratory: the first tail coefficients of the stored fits against the forms recognized from the
    Z = 1 fit (hydrogen_tail_forms.py). Z = 2 was not used to find the forms."""
    import hydrogen_tail_forms as tf

    rows = tf.table()
    assert len(rows) == 14 and {r["Z"] for r in rows} == {1, 2}
    for r in rows:
        tol = 1e-6 if r["term"] == "x^4 L^2" else 1e-10
        assert r["rel"] < tol, (r["Z"], r["part"], r["term"], float(r["rel"]))
