"""Task R3 (W2), run 19: E_i of the alpha^6 m^2/M recoil correction of helium (PYP16 =
arXiv:1610.04060v1, eq. label `Ei`): the operators and the split, derived and checked in code.
**No helium number is computed here**; this module is the base of the computation.

What E_i is. PYP16 regularizes the spin-independent Breit operator H_A^M of the atom with a
moving nucleus (its eq. label `48`) as H_R^M = H_A^M - {H_M - E_M, Q_M} (label `59`), with
H_M = H + x P^2/2, x = m/M, P = p1 + p2, and Q_M = Q + x dQ,
    Q = -(1/4)(Z/r1 + Z/r2 - 2/r),   dQ = +(3/4)(Z/r1 + Z/r2).
E_i is the first-order change in x of the second-order sum F(x) = <H_R^M G'_M H_R^M>_M (the part
a = R of its eq. label `66`). The paper prints it as three terms (label `Ei`) with two differential
expressions: D_R (label `61`, P06's H'_A with the energy E of the atom at rest) and D_d (label `62`).

What this module establishes, each by a check that is code:

(1) `matrix_model`: the operator algebra, on random finite matrices that obey the only relations
    the derivation uses ([T, P^2] = 0; V, Q, dQ commute; the eigenvalue equations). With
        D_R chi   = [-(E - V)^2/2 + [T, V]/2 + B - [T, Q]] chi      (B: the rest of H_A),
        D_d phi   = [(E - V)(P^2/2 - dE) - [P^2/2, V]/2 - [P^2/2, Q] - [T, dQ] + dH_A] phi,
    it confirms d/dx (H_R^M phi_M) = D_R dphi + D_d phi with dphi = G' (P^2/2) phi, and
        dF/dx = <a|G'(P^2/2 - dE)G'|a> + 2 <a|G'(D_R - <H_R>)|dphi> + 2 <D_d phi|G'|a>,  a = D_R phi,
    which is the printed `Ei` with H_R **read as the expression D_R** where it acts on G' P^2/2 phi.
    Read as the operator H_A - {H - E, Q} there, the three terms do not add up to dF/dx (also
    checked). The total dF/dx does not depend on that reading; only the split does.
(2) `commutator_forms`: the commutators as differential operators (SymPy, Cartesian, generic
    function): [T, V]/2 - [T, Q] = -(Z/4)(r1.grad1/r1^3 + r2.grad2/r2^3), the nuclear term of `61`;
    -[P^2/2, V]/2 - [P^2/2, Q] - [T, dQ] = +(3Z/4)(r1.grad2/r1^3 + r2.grad1/r2^3), the middle terms
    of `62`, sign and factor as printed; and the delta functions at the nuclei cancel
    (`delta_coefficients`), which is what fixes dQ = (3/4)(Z/r1 + Z/r2).
(3) The split used for helium. With P^2/2 = T + p1.p2 (run 15):
        E_i = -E'_A + dN/dkappa + 2 <Y phi|G'|D_R phi>,
        Y phi = D_d phi - [E^2/2 - V^2/2 - (Z/2) sum_a r_a.grad_a/r_a^3 - 2 p1 V(r) p2 + (3/4) lap1 lap2] phi,
    where E'_A = <D_R phi|G'|D_R phi> is run 11's value, N(kappa) is the same sum for the state of
    H + kappa p1.p2 with the expression D_R kept (E of the atom at rest), and the bracket is
    sum_k (k - 1) D_k over the parts of D_R with k inverse lengths (`stretch_generator`): under
    H + t T every length is multiplied by 1 + t, so dN/dt = sum_kl (1 - k - l) <D_k phi|G'|D_l phi>.
    The bracket has no S-wave 1/r_a^2 term at a nucleus, and neither has D_d phi.
(4) `hydrogen_1s`: everything in closed form for a hydrogen-like 1s state, where the whole
    perturbation is a stretch. dN/dx is taken by brute force (the state and the resolvent of
    (1 + x) T - Z/r, differentiated), and it equals the stretching law of (3). Results:
        E'_A(1s) = <D_R G' D_R>,   E_i(1s) = dN/dx + 2 <D_d G' D_R>,   2 <Y G' D_R> = -Z^6/4,
    so E_i(1s) = -E'_A(1s) - Z^6/4. These are known answers for the helium code to come.

    python helium/w2/recoil_e6_i.py          # prints the checks and the hydrogen-like numbers

No published number of E_i is used here. The matrix model is double precision (an identity
check, tolerance in the docstring of `matrix_model`); the rest is exact (SymPy).
"""

import json
import pathlib

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT_TXT = HERE / "recoil_e6_i_checks.txt"


# ------------------------------------------------------------------------------------------------
# (1) the operator algebra on random matrices

def matrix_model(n=7, seed=20261216, level=1, step=2e-4):
    """Random symmetric matrices with [T, P2] = 0 and V, Q, dQ commuting; B and dHA arbitrary
    symmetric. Returns the largest relative differences:
      'a0'       D_R phi against (H_A - {H - E, Q}) phi,
      'da'       D_R dphi + D_d phi against the derivative of H_R^M phi_M (central differences, two
                 steps, Richardson; error about 1e-10 here),
      'dF'       the three terms of `Ei` (expression reading) against dF/dx by differences,
      'dF_operator_reading'  the same with the operator H_A - {H - E, Q} in the second term
                 (not small: that reading does not belong to the printed D_d)."""
    rng = np.random.default_rng(seed)

    def sym():
        a = rng.standard_normal((n, n))
        return (a + a.T) / 2

    A = sym()
    T = A @ A
    P2 = 0.3 * A + 0.2 * A @ A                                   # commutes with T
    O, _ = np.linalg.qr(rng.standard_normal((n, n)))
    V, Q, dQ = (O @ np.diag(rng.standard_normal(n)) @ O.T for _ in range(3))
    B, dHA = sym(), sym()
    eye = np.eye(n)

    def at(x, ref=None):
        HM = T + V + x * P2
        w, U = np.linalg.eigh(HM)
        phi, E = U[:, level], w[level]
        if ref is not None and phi @ ref < 0:
            phi = -phi
        G = sum(np.outer(U[:, k], U[:, k]) / (E - w[k]) for k in range(n) if k != level)
        R = HM - E * eye
        QM = Q + x * dQ
        HR = -0.5 * T @ T + B + x * dHA - (R @ QM + QM @ R)
        a = HR @ phi
        return {"E": E, "phi": phi, "G": G, "a": a, "F": a @ G @ a, "HR": HR}

    z = at(0.0)
    E, phi, G = z["E"], z["phi"], z["G"]

    def derivative(key):
        def central(h):
            return (at(h, phi)[key] - at(-h, phi)[key]) / (2 * h)
        return (4 * central(step) - central(2 * step)) / 3

    K = E * eye - V
    DR = -0.5 * K @ K + 0.5 * (T @ V - V @ T) + B - (T @ Q - Q @ T)
    a0 = DR @ phi
    dE = phi @ P2 @ phi
    rho = (P2 - dE * eye) @ phi
    dphi = G @ rho
    Dd = K @ rho - 0.5 * (P2 @ V - V @ P2) @ phi - (P2 @ Q - Q @ P2) @ phi - (T @ dQ - dQ @ T) @ phi + dHA @ phi
    mean = phi @ a0
    term1 = a0 @ G @ (P2 - dE * eye) @ G @ a0
    term2 = 2 * a0 @ G @ (DR - mean * eye) @ dphi
    term2_op = 2 * a0 @ G @ (z["HR"] - mean * eye) @ dphi
    term3 = 2 * Dd @ G @ a0
    dF = derivative("F")
    da = derivative("a")
    scale = np.abs(da).max()
    return {"a0": float(np.abs(a0 - z["a"]).max() / np.abs(a0).max()),
            "da": float(np.abs(DR @ dphi + Dd - da).max() / scale),
            "dF": float(abs(term1 + term2 + term3 - dF) / abs(dF)),
            "dF_operator_reading": float(abs(term1 + term2_op + term3 - dF) / abs(dF)),
            "dphi": float(np.abs(dphi - derivative("phi")).max() / np.abs(dphi).max())}


# ------------------------------------------------------------------------------------------------
# (2) the commutators as differential operators

_X1 = sp.symbols("x1 y1 z1", real=True)
_X2 = sp.symbols("x2 y2 z2", real=True)
_Z = sp.Symbol("Z", positive=True)


def _radii():
    r1 = sp.sqrt(sum(c**2 for c in _X1))
    r2 = sp.sqrt(sum(c**2 for c in _X2))
    r = sp.sqrt(sum((a - b) ** 2 for a, b in zip(_X1, _X2)))
    return r1, r2, r


def _kinetic(f):
    return -sum(sp.diff(f, c, 2) for c in _X1 + _X2) / 2


def _nuclear(f):
    """(P^2/2) f = -(grad1 + grad2)^2 f / 2."""
    return -sum(sp.diff(f, a, 2) + 2 * sp.diff(f, a, b) + sp.diff(f, b, 2) for a, b in zip(_X1, _X2)) / 2


def _commutator(op, g, f):
    return op(g * f) - g * op(f)


def _coefficients(expr):
    """The non-zero coefficients of an expression that is linear in a generic f and its derivatives:
    {derivative: simplified coefficient}; empty if the expression vanishes identically."""
    expr = sp.expand(expr)
    atoms = sorted(expr.atoms(sp.Derivative), key=str) + sorted(expr.atoms(sp.core.function.AppliedUndef), key=str)
    dummies = {atom: sp.Dummy() for atom in atoms}
    flat = expr.xreplace(dummies)
    out = {}
    for atom, d in dummies.items():
        c = sp.simplify(flat.coeff(d))
        if c != 0:
            out[atom] = c
    rest = sp.simplify(flat.xreplace({d: 0 for d in dummies.values()}))
    if rest != 0:
        out["rest"] = rest
    return out


def commutator_forms():
    """The two differences that must vanish away from the singular points, for a generic function
    f(r1 vector, r2 vector), as dicts of their non-zero coefficients (empty = the identity holds):
    (label `61`) [T, V]/2 - [T, Q] + (Z/4) sum_a r_a.grad_a/r_a^3 and
    (label `62`) -[P^2/2, V]/2 - [P^2/2, Q] - [T, dQ] - (3Z/4)(r1.grad2/r1^3 + r2.grad1/r2^3)."""
    f = sp.Function("f")(*_X1, *_X2)
    r1, r2, r = _radii()
    V = -_Z / r1 - _Z / r2 + 1 / r
    Q = -(_Z / r1 + _Z / r2 - 2 / r) / 4
    dQ = sp.Rational(3, 4) * (_Z / r1 + _Z / r2)
    own1 = sum(c * sp.diff(f, c) for c in _X1) / r1**3
    own2 = sum(c * sp.diff(f, c) for c in _X2) / r2**3
    cross1 = sum(a * sp.diff(f, b) for a, b in zip(_X1, _X2)) / r1**3
    cross2 = sum(b * sp.diff(f, a) for a, b in zip(_X1, _X2)) / r2**3
    d61 = _commutator(_kinetic, V, f) / 2 - _commutator(_kinetic, Q, f) + _Z * (own1 + own2) / 4
    d62 = (-_commutator(_nuclear, V, f) / 2 - _commutator(_nuclear, Q, f) - _commutator(_kinetic, dQ, f)
           - sp.Rational(3, 4) * _Z * (cross1 + cross2))
    return _coefficients(d61), _coefficients(d62)


def delta_coefficients():
    """Coefficients of pi delta^3(r_1) (the same at nucleus 2) in the three commutators of D_d and
    their sum. [-(1/2) lap1, c/r1] holds -(c/2) lap1(1/r1) = 2 pi c delta^3(r1); the factor comes from
    the flux of grad(1/r) through a sphere, computed here. The sum must vanish: there is no delta
    function in label `62`, and dQ = (3/4)(Z/r1 + Z/r2) is what makes it so."""
    rr = sp.Symbol("r", positive=True)
    flux = sp.diff(1 / rr, rr) * 4 * sp.pi * rr**2                 # the integral of lap(1/r) over a ball: -4 pi
    per_c = -sp.Rational(1, 2) * flux / sp.pi                      # [-(1/2) lap, c/r] -> per_c * c * pi delta
    parts = {"-[P^2/2, V]/2": -sp.Rational(1, 2) * per_c * (-_Z),
             "-[P^2/2, Q]": -per_c * (-_Z / 4),
             "-[T, dQ]": -per_c * (sp.Rational(3, 4) * _Z)}
    parts["sum"] = sp.simplify(sum(parts.values()))
    return parts


# ------------------------------------------------------------------------------------------------
# (3) the stretching law

def stretch_generator():
    """The parts of D_R by their number k of inverse lengths (E is a fixed number here), and the
    coefficient k - 1 with which each enters the bracket of Y. Symbols stand for the operators:
    lap1lap2 = lap1 lap2, oo = p1^i V^ij(r) p2^j, rad = sum_a r_a.grad_a/r_a^3."""
    E, V, rad, oo, l12 = sp.symbols("E V rad oo lap1lap2")
    parts = {0: -E**2 / 2, 1: E * V, 2: -V**2 / 2, 3: -_Z * rad / 4 - oo, 4: l12 / 4}
    D_R = sp.expand(sum(parts.values()))
    assert sp.expand(D_R - (-(E - V) ** 2 / 2 - _Z * rad / 4 + l12 / 4 - oo)) == 0
    bracket = sp.expand(sum((k - 1) * part for k, part in parts.items()))
    return parts, D_R, bracket


# ------------------------------------------------------------------------------------------------
# (4) a hydrogen-like 1s state in closed form

def hydrogen_1s():
    """Closed forms (SymPy) for the 1s state of (1 + x) p^2/2 - Z/r; see (4) of the module docstring.
    The state is exp(-zeta r) with zeta = Z/(1 + x); zeta is the variable, and d/dx at x = 0 is
    -Z d/dzeta at zeta = Z. Returns a dict of exact expressions in Z; `checks` holds differences
    that must be zero."""
    r, Z, zeta = sp.symbols("r Z zeta", positive=True)
    one_plus_x = Z / zeta
    phi = sp.exp(-zeta * r)
    E0 = -Z**2 / 2                                      # the energy of the atom at rest, kept in D_R
    V = -Z / r
    norm = sp.integrate(phi**2 * r**2, (r, 0, sp.oo), conds="none")

    def avg(g):
        total = sum(sp.integrate(term * phi**2 * r**2, (r, 0, sp.oo), conds="none") for term in sp.Add.make_args(sp.expand(g)))
        return sp.simplify(total / norm)

    def at_rest(e):
        return sp.simplify(e.subs(zeta, Z))

    def d_dx(e):
        return sp.simplify((-Z * sp.diff(e, zeta)).subs(zeta, Z))

    # D_R phi_x / phi_x = -(E0 - V)^2/2 - (Z/4) (r . grad phi_x)/(r^3 phi_x)
    dr = sp.expand(-(E0 - V) ** 2 / 2 - (Z / 4) * sp.simplify(sp.diff(phi, r) / phi) / r**2)
    c2, c1, c0 = dr.coeff(r, -2), dr.coeff(r, -1), dr.coeff(r, 0)
    assert sp.simplify(dr - (c2 / r**2 + c1 / r + c0)) == 0
    # (E_x - H_x)(g phi_x) = ((1 + x)/2)(g'' + 2 g'/r - 2 zeta g') phi_x for the eigenfunction phi_x
    g1 = (r - avg(r)) / one_plus_x
    g2 = 2 * (sp.log(r) + zeta * r) / one_plus_x
    g2 = g2 - avg(g2)

    def resolvent_source(g):
        return sp.simplify(one_plus_x / 2 * (sp.diff(g, r, 2) + 2 * sp.diff(g, r) / r - 2 * zeta * sp.diff(g, r)))

    kin_x = sp.simplify(-(sp.diff(phi, r, 2) + 2 * sp.diff(phi, r) / r) / (2 * phi))        # p^2/2 phi_x / phi_x
    checks = {"eigenfunction": sp.simplify(one_plus_x * kin_x + V + Z * zeta / 2),          # E_x = -Z zeta/2
              "source of g1": sp.simplify(resolvent_source(g1) - (1 / r - avg(1 / r))),
              "source of g2": sp.simplify(resolvent_source(g2) - (1 / r**2 - avg(1 / r**2))),
              "g1 orthogonal": avg(g1), "g2 orthogonal": avg(g2)}
    chi = c2 * g2 + c1 * g1                              # G'_x D_R phi_x / phi_x
    N = avg(dr * chi)                                    # N(x) = <D_R phi_x|G'_x|D_R phi_x>
    ea = at_rest(N)
    dN = d_dx(N)

    # at x = 0: D_d phi = (E - V)(p^2/2 - <p^2/2>) phi - Z p^i V^ij(r) p^j phi, Cartesian for the last term
    X = sp.symbols("x1 y1 z1", real=True)
    rc = sp.sqrt(sum(c**2 for c in X))
    phc = sp.exp(-Z * rc)
    grad = [sp.diff(phc, c) for c in X]
    vij = [[((1 if i == j else 0) + X[i] * X[j] / rc**2) / (2 * rc) for j in range(3)] for i in range(3)]
    pvp = sum(sp.diff(sum(vij[i][j] * grad[j] for j in range(3)), X[i]) for i in range(3)) / phc
    pvp = sp.simplify(sp.simplify(pvp).subs({X[1]: 0, X[2]: 0, X[0]: r}))    # radial: any direction; = -p V p phi/phi
    spot = {X[0]: sp.Rational(3, 7), X[1]: sp.Rational(-2, 5), X[2]: sp.Rational(1, 3), Z: sp.Rational(3, 2)}
    full = sum(sp.diff(sum(vij[i][j] * grad[j] for j in range(3)), X[i]) for i in range(3)) / phc
    checks["p V p is radial"] = sp.simplify(full.subs(spot) - pvp.subs({r: rc}).subs(spot))
    kin = at_rest(kin_x)
    checks["Schroedinger"] = sp.simplify(kin - (E0 - V))
    dE = at_rest(avg(kin_x))
    dd = sp.expand((E0 - V) * (kin - dE) + Z * pvp)
    chi0, dr0 = at_rest(chi), at_rest(dr)

    def avg0(g):
        return at_rest(avg(g))

    x3 = sp.simplify(2 * avg0(dd * chi0))
    e_i = sp.simplify(dN + x3)
    # the split of (3): one electron, so the bracket is E^2/2 - V^2/2 - (Z/2) r.grad/r^3 (phi'/phi = -Z at rest)
    bracket = sp.expand(E0**2 / 2 - V**2 / 2 - (Z / 2) * (-Z) / r**2)
    stretch = sp.simplify(-ea - 2 * avg0(bracket * chi0))
    xy = sp.simplify(2 * avg0((dd - bracket) * chi0))
    checks["stretching law"] = sp.simplify(dN - stretch)
    checks["split"] = sp.simplify(e_i - (-ea + xy))
    checks["<D_d> = 0"] = avg0(dd)
    return {"D_R": sp.factor(dr0), "D_d": sp.factor(dd), "Y": sp.factor(sp.expand(dd - bracket)),
            "E_A_prime": ea, "dN_dx": dN, "X3": x3, "X_Y": xy, "E_i": e_i, "checks": checks, "Z": Z,
            "dE": dE}


def two_body_formula_1s(order=6):
    """The coefficient of m/M in the (Z alpha)^order energy of a hydrogen-like 1s state from the
    two-body formula E = [f - 1] m_r - [f - 1]^2 m_r^2/(2 (m + M)) (the l = 0 case; CODATA 2010,
    arXiv:1203.5425v1, eq. label `eq:relred`, as transcribed in recoil_e6_vi.py, run 16; not
    checked blind), with f = sqrt(1 - (Z alpha)^2) for 1s. In units of m (Z alpha)^order m/M.
    At order 4 it is 0 (run 16); at order 6 it is 0 as well: beyond that formula hydrogen has only
    the pure-recoil term (4 ln 2 - 7/2) (Z alpha)^6 m^2/M, which PYP16 keeps in H_8 (part E_vii).
    So E_i + E_v + E_vi is expected to vanish on a 1s ion; with E_i(1s) = 0 (`hydrogen_1s`) that
    says E_v + E_vi = 0 there. That last statement is not tested in this run."""
    a, x = sp.symbols("a x", positive=True)                # a = Z alpha, x = m/M
    f1 = sp.sqrt(1 - a**2) - 1
    energy = f1 / (1 + x) - x / (2 * (1 + x) ** 3) * f1**2
    series = sp.series(energy, a, 0, order + 1).removeO()
    return sp.simplify(sp.diff(series.coeff(a, order), x).subs(x, 0))


# ------------------------------------------------------------------------------------------------
# (6) the operators of D_d at a point, for the helium code to come

def generic_recoil_operators():
    """{name: {(n1, n2, n12): coefficient}} as ea_pointwise.generic_operators, for the operators that
    D_d (label `62`) needs beyond those of D_R, on an unspecified s(r1, r2, r12):
      mix    = grad1 . grad2 s                      (p1.p2 s = -mix)
      cross1 = r1 . grad2 s / r1^3,  cross2 = r2 . grad1 s / r2^3
      vab    = grad_a^i [ V^ij(r_a) grad_b^j s ],   V^ij(x) = (delta^ij + x^i x^j/x^2)/(2x),
               for ab = 11, 12, 22, 21              (-Z p_a V(r_a) P s = Z (v_a1 + v_a2))."""
    import ea_pointwise  # noqa: F401  (sets the import paths of the modules below)
    import pe_states as pe
    import spin_second_order as sso
    from pstate import _r1, _r2, _r12

    s = sp.Function("s")(_r1, _r2, _r12)
    v1, v2, _ = pe._vectors()
    d = sso._d

    def vij(v, rr, i, j):
        return (sp.KroneckerDelta(i, j) + v[i] * v[j] / rr**2) / (2 * rr)

    def vab(a, b):
        v, rr = (v1, _r1) if a == 1 else (v2, _r2)
        return sum(d(vij(v, rr, i, j) * d(s, b, j), a, i) for i in range(3) for j in range(3))

    exprs = {"mix": sum(d(d(s, 2, k), 1, k) for k in range(3)),
             "cross1": sum(v1[k] * d(s, 2, k) for k in range(3)) / _r1**3,
             "cross2": sum(v2[k] * d(s, 1, k) for k in range(3)) / _r2**3,
             "v11": vab(1, 1), "v12": vab(1, 2), "v22": vab(2, 2), "v21": vab(2, 1)}
    out = {}
    for name, expr in exprs.items():
        expr = sp.expand(expr)
        atoms = sorted(expr.atoms(sp.Derivative), key=str) + [s]
        symbols = {}
        for atom in atoms:
            counts = {v: 0 for v in (_r1, _r2, _r12)}
            if isinstance(atom, sp.Derivative):
                for v, n in atom.variable_count:
                    counts[v] += n
            symbols[atom] = (sp.Dummy(), (counts[_r1], counts[_r2], counts[_r12]))
        reduced = sp.expand(pe._in_frame(expr.xreplace({atom: sym for atom, (sym, _) in symbols.items()})))
        out[name] = {}
        for atom, (sym, counts) in symbols.items():
            coeff = sp.cancel(sp.together(reduced.coeff(sym)))
            if coeff != 0:
                out[name][counts] = coeff
    return out


def recoil_operators_on_primitive():
    """{name: (operator phi)/phi} for a primitive phi = r1^a r2^b r12^c exp(-al r1 - be r2), as
    expressions in r1, r2, r12 and the symbols a, b, c, al, be of spin_second_order."""
    import ea_pointwise as eap

    return {name: eap.apply(op) for name, op in generic_recoil_operators().items()}


class RecoilPointwise:
    """psi, D_R psi, D_d psi, the bracket of the stretching law and Y psi of a 2^3S state at given
    points (double precision), with the true P^2/2 on psi and dE = <P^2/2> from the exact matrix."""

    def __init__(self, state, dE):
        import ea_pointwise as eap
        import spin_second_order as sso
        from pstate import _monomial_terms

        self.eap, self.sso = eap, sso
        self.energy, self.dE = float(state.energy.mid()), float(dE)
        self.pw = eap.PointwiseState(state)
        self.wr = {name: self.pw.psi.weights(sso._with_d(_monomial_terms(expr)))
                   for name, expr in recoil_operators_on_primitive().items()}

    def fields(self, a1, a2, a12):
        Zn = self.eap.Z
        f = self.pw.fields(a1, a2, a12)
        vals = self.pw.psi.values(a1, a2, a12)
        g = {name: self.sso.Primitives.combine(vals, *wt, a1, a2, a12) for name, wt in self.wr.items()}
        V = -Zn / a1 - Zn / a2 + 1 / a12
        nuclear = -0.5 * (f["lap1"] + f["lap2"]) - g["mix"]             # (P^2/2) psi
        Dd = ((self.energy - V) * (nuclear - self.dE * f["psi"]) + 0.75 * Zn * (g["cross1"] + g["cross2"])
              + Zn * (g["v11"] + g["v12"] + g["v22"] + g["v21"]))
        bracket = ((0.5 * self.energy**2 - 0.5 * V**2) * f["psi"] - 0.5 * Zn * f["rad"] + 2 * f["oo"]
                   + 0.75 * f["lap1lap2"])
        return {"psi": f["psi"], "D_R": f["HA"], "D_d": Dd, "bracket": bracket, "Y": Dd - bracket,
                "cross1": g["cross1"], "cross2": g["cross2"], "rad": f["rad"]}


def singular_points(omega, radii=(1e-2, 1e-3, 1e-4), r2=2.0, centre=1.3, cosines=(1.0, 0.0, -1.0), prec=512):
    """What D_d psi and Y psi do at a nucleus and where the electrons meet (a measurement at points,
    estimates). At nucleus 1 (r1 = eps, r2 fixed, cos = r1hat . r2hat): r1^2 times D_R psi, D_d psi,
    Y psi and (3Z/4) cross1 psi-term, each divided by psi; and r1 [Y psi - (3Z/4) cross1]/psi, which
    stays bounded only if Y psi has no other 1/r1^2 term (it does not stay bounded). The last column
    takes off, besides, the pair that the bracket of the stretching law brings: (Z/2) [sum_a
    r_a . grad_a psi / r_a^3 + Z psi / r1^2], whose S-wave parts cancel by the cusp and whose part
    linear in the direction of r1 does not. Where the electrons meet (r12 = eps, the
    midpoint at distance `centre` from the nucleus, cos between r1 - r2 and the midpoint's direction):
    r12^3 times D_R psi, D_d psi and Y psi, divided by psi."""
    import numpy as np

    import ea_pointwise as eap
    import recoil_e5 as re5
    from states import solve_state

    basis, comp, P2 = re5.matrices(omega)
    state = solve_state("2^3S", omega, prec=prec)
    rp = RecoilPointwise(state, float(re5.form(state, P2).mid()) / 2)
    Zn = eap.Z
    out = {"omega": omega, "nucleus": [], "coalescence": []}
    for c in cosines:
        for eps in radii:
            a1, a2 = np.array([eps]), np.array([r2])
            a12 = np.sqrt(a1**2 + a2**2 - 2 * a1 * a2 * c)
            f = rp.fields(a1, a2, a12)
            psi = f["psi"][0]
            lead = 0.75 * Zn * f["cross1"][0]
            out["nucleus"].append({"cos": c, "r1": eps, "r1^2 D_R/psi": eps**2 * f["D_R"][0] / psi,
                                   "r1^2 D_d/psi": eps**2 * f["D_d"][0] / psi, "r1^2 Y/psi": eps**2 * f["Y"][0] / psi,
                                   "r1^2 (3Z/4) cross1/psi": eps**2 * lead / psi,
                                   "r1 (D_d - lead)/psi": eps * (f["D_d"][0] - lead) / psi,
                                   "r1 (Y - lead)/psi": eps * (f["Y"][0] - lead) / psi,
                                   "r1 (Y - lead - pair)/psi": eps * (f["Y"][0] - lead - 0.5 * Zn * (
                                       f["rad"][0] + Zn * psi / eps**2)) / psi})
    for c in cosines:
        if c == 0.0:
            continue                                     # psi vanishes to higher order there
        for eps in radii:
            a12 = np.array([eps])
            a1 = np.sqrt(centre**2 + eps**2 / 4 + centre * eps * c) * np.ones(1)
            a2 = np.sqrt(centre**2 + eps**2 / 4 - centre * eps * c) * np.ones(1)
            f = rp.fields(a1, a2, a12)
            psi = f["psi"][0]
            out["coalescence"].append({"cos": c, "r12": eps, "r12^3 D_R/psi": eps**3 * f["D_R"][0] / psi,
                                       "r12^3 D_d/psi": eps**3 * f["D_d"][0] / psi, "r12^3 Y/psi": eps**3 * f["Y"][0] / psi})
    return out


def nuclear_leading_terms(order=2, N=8):
    """The terms of order 1/r1^2 and 1/r1 of D_R s, D_d s and Y s at nucleus 1 (exact, SymPy), for an
    unspecified function with the local form s = sum_{i+j<=order} c_ij(r2) r1^i (r12 - r2)^j, the
    c_ij being arbitrary functions of r2. On the line r1 = 0: s = c00, ds/dr1 = c10, ds/dr12 = c01 and
    c00' is the derivative of s along the line. c is the cosine between r1 and r2.
    Returns {"D_R" | "D_d" | "Y": {-2: coefficient, -1: coefficient}} in the symbols Z, E, dE, c, cij
    and cij_dn (the n-th derivative of c_ij). Terms of s of total order 3 or more cannot reach these
    two powers (the test runs order 3 and finds the same); the series of r12 in r1 is kept to r1^N."""
    import ea_pointwise as eap
    from pstate import _r1, _r2, _r12

    ops = dict(eap.generic_operators())
    ops.update(generic_recoil_operators())
    E, dE, c, t = sp.symbols("E dE c t")
    Z = _Z
    funcs = [sp.Function(f"c{i}{j}")(_r2) for i in range(order + 1) for j in range(order + 1 - i)]
    s = sum(f * _r1**int(f.func.__name__[1]) * (_r12 - _r2)**int(f.func.__name__[2]) for f in funcs)

    def act(op, w):
        total = 0
        for (n1, n2, n12), coeff in op.items():
            d = w
            for var, n in ((_r1, n1), (_r2, n2), (_r12, n12)):
                for _ in range(n):
                    d = sp.diff(d, var)
            total += coeff * d
        return total

    V = -Z / _r1 - Z / _r2 + 1 / _r12
    lap1s, lap2s = act(ops["lap1"], s), act(ops["lap2"], s)
    lap12, oo = act(ops["lap1"], lap2s), act(ops["oo"], s)
    rad = act(ops["rad1"], s) / _r1 + act(ops["rad2"], s) / _r2
    nuclear = -sp.Rational(1, 2) * (lap1s + lap2s) - act(ops["mix"], s)
    Dd = ((E - V) * (nuclear - dE * s) + sp.Rational(3, 4) * Z * (act(ops["cross1"], s) + act(ops["cross2"], s))
          + Z * sum(act(ops[k], s) for k in ("v11", "v12", "v22", "v21")))
    bracket = (E**2 / 2 - V**2 / 2) * s - Z / 2 * rad + 2 * oo + sp.Rational(3, 4) * lap12
    DR = -sp.Rational(1, 2) * (E - V)**2 * s - Z / 4 * rad + lap12 / 4 + oo

    def symbolize(expr):
        rep = {}
        for atom in expr.atoms(sp.Derivative):
            rep[atom] = sp.Symbol(f"{atom.expr.func.__name__}_d{sum(k for _, k in atom.variable_count)}")
        return expr.xreplace(rep).xreplace({f: sp.Symbol(f.func.__name__) for f in funcs})

    r12_series = sp.series(sp.sqrt(t**2 + _r2**2 - 2 * t * _r2 * c), t, 0, N + 1).removeO()
    powers = {}

    def r12_power(d):
        if d not in powers:
            poly = sp.Poly(sp.expand(sp.series(r12_series**d, t, 0, N + 1).removeO()), t)
            powers[d] = {k[0]: v for k, v in poly.terms() if k[0] <= N}
        return powers[d]

    def laurent(expr):
        out = {-2: 0, -1: 0}
        for term in sp.Add.make_args(sp.expand(symbolize(expr))):
            coeff, rest = term.as_independent(_r1, _r12)
            exps = rest.as_powers_dict()
            a, d = exps.get(_r1, 0), exps.get(_r12, 0)
            if sp.simplify(rest - _r1**a * _r12**d) != 0:
                raise ValueError(f"not a monomial in r1 and r12: {rest}")
            for k in out:
                if k - a >= 0:
                    if k - a > N:
                        raise ValueError("the series of r12 is too short")
                    out[k] += coeff * r12_power(d).get(k - a, 0)
        return {k: sp.factor(sp.simplify(v)) for k, v in out.items()}

    return {"D_R": laurent(DR), "D_d": laurent(Dd), "Y": laurent(Dd - bracket)}


def trial_plain_sums(omega, n=8, prec=512, chunk=20000):
    """A trial, not a value: the plain (unregularized) sums of the split for helium 2^3S in the
    state's own basis, with D_R psi, D_d psi and Y psi formed at the quadrature points.
    Returns E'_A = <D_R G' D_R>, X3 = 2 <D_d G' D_R>, X_Y = 2 <Y G' D_R> and -E'_A + X_Y (E_i without
    its mass-polarization part dN/dkappa). Plain sums of this kind converge slowly (run 5: E'_A
    plain is 6 % off at Omega = 10), so this only shows sign and size."""
    import math

    import flint
    import numpy as np

    import ea_pointwise as eap
    import ea_prime
    import recoil_e5 as re5
    import spin_second_order as sso
    from pstate import _monomial_terms
    from states import solve_state

    basis, comp, P2 = re5.matrices(omega)
    state = solve_state("2^3S", omega, prec=prec)
    energy = float(state.energy.mid())
    dE = float(re5.form(state, P2).mid()) / 2                       # <P^2/2>, exact matrix
    pw = eap.PointwiseState(state)
    wr = {name: pw.psi.weights(sso._with_d(_monomial_terms(expr))) for name, expr in recoil_operators_on_primitive().items()}
    prim = sso.Primitives.of_state(state.basis, np.ones(len(state.basis)), -1)
    r1, r2, r12, w = sso.quadrature_rule("log", n)
    Zn = eap.Z
    vec = {k: np.zeros(len(state.basis)) for k in ("R", "d", "Y")}
    for c0 in range(0, r1.size, chunk):
        sl = slice(c0, c0 + chunk)
        a1, a2, a12 = r1[sl], r2[sl], r12[sl]
        f = pw.fields(a1, a2, a12)
        vals = pw.psi.values(a1, a2, a12)
        g = {name: sso.Primitives.combine(vals, *wt, a1, a2, a12) for name, wt in wr.items()}
        V = -Zn / a1 - Zn / a2 + 1 / a12
        nuclear = -0.5 * (f["lap1"] + f["lap2"]) - g["mix"]             # (P^2/2) psi
        Dd = ((energy - V) * (nuclear - dE * f["psi"]) + 0.75 * Zn * (g["cross1"] + g["cross2"])
              + Zn * (g["v11"] + g["v12"] + g["v22"] + g["v21"]))
        bracket = (0.5 * energy**2 - 0.5 * V**2) * f["psi"] - 0.5 * Zn * f["rad"] + 2 * f["oo"] + 0.75 * f["lap1lap2"]
        pv = prim.values(a1, a2, a12)
        pv = pv[:, 0::2] - pv[:, 1::2]
        for key, fun in (("R", f["HA"]), ("d", Dd), ("Y", Dd - bracket)):
            vec[key] += pv.T @ (w[sl] * fun)
    vec = {k: v / (2 * math.pi**2) for k, v in vec.items()}
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in state.x])
        Sa = flint.arb_mat(comp.S)
        Ha = flint.arb_mat(comp.T - 2 * comp.V + comp.W)
        Sx = Sa * xa
        s = (xa.transpose() * Sx)[0, 0]
        cols = {k: flint.arb_mat([[flint.arb(float(v))] for v in b]) for k, b in vec.items()}
        mean = {k: (xa.transpose() * b)[0, 0] / s for k, b in cols.items()}
        c = (Sa * state.energy - Ha + Sx * Sx.transpose()).solve(cols["R"] - Sx * mean["R"])
        sums = {k: float(((b.transpose() * c)[0, 0] / s).mid()) for k, b in cols.items()}
    finally:
        flint.ctx.prec = old
    return {"omega": omega, "N": len(state.basis), "quadrature_n": n, "dE": dE,
            "mean_D_R": float(mean["R"].mid()), "mean_D_d": float(mean["d"].mid()), "mean_Y": float(mean["Y"].mid()),
            "E_A_prime_plain": sums["R"], "X3_plain": 2 * sums["d"], "X_Y_plain": 2 * sums["Y"],
            "minus_EA_plus_XY": -sums["R"] + 2 * sums["Y"]}


def report():
    lines = ["E_i of the alpha^6 m^2/M recoil correction: checks of the operators and of the split (task R3, run 19).",
             "No helium number; no published number of E_i is used.", ""]
    mm = matrix_model()
    lines.append("(1) matrix model, largest relative differences: " + ", ".join(f"{k} {v:.1e}" for k, v in mm.items()))
    d61, d62 = commutator_forms()
    lines.append(f"(2) label 61, nuclear term: non-zero coefficients of the difference {d61}; "
                 f"label 62, middle terms: non-zero coefficients of the difference {d62}")
    lines.append("    coefficients of pi delta^3(r_a): " + ", ".join(f"{k}: {v}" for k, v in delta_coefficients().items()))
    _, _, bracket = stretch_generator()
    lines.append(f"(3) the bracket of Y, sum_k (k - 1) D_k: {bracket}")
    h = hydrogen_1s()
    Z = h["Z"]
    lines.append("(4) hydrogen-like 1s, exact:")
    for key in ("D_R", "D_d", "Y"):
        lines.append(f"    {key} phi / phi = {h[key]}")
    for key in ("E_A_prime", "dN_dx", "X3", "X_Y", "E_i"):
        value = h[key]
        lines.append(f"    {key} = {value} = {sp.N(value.subs(Z, 1), 15)} Z^6; at Z = 2: {sp.N(value.subs(Z, 2), 15)}")
    lines.append("    checks (must be 0): " + ", ".join(f"{k}: {v}" for k, v in h["checks"].items()))
    lines.append(f"(5) two-body formula of hydrogen, 1s, coefficient of m/M: order 4: {two_body_formula_1s(4)}; "
                 f"order 6: {two_body_formula_1s(6)}")
    return "\n".join(lines)


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--trial", type=int, nargs="+", help="plain trial sums for helium 2^3S at these Omega (no value)")
    parser.add_argument("--order", type=int, default=8)
    parser.add_argument("--singular", type=int, help="D_d psi and Y psi at the singular points, at this Omega (stored)")
    args = parser.parse_args()
    if args.singular:
        out = singular_points(args.singular)
        out["label"] = ("recoil_e6_i.singular_points: D_R psi, D_d psi and Y psi of helium 2^3S at a nucleus (r2 = 2) and "
                        "where the electrons meet (midpoint at 1.3 from the nucleus); a measurement at points, estimates")
        (HERE / "recoil_e6_i_singular.json").write_text(json.dumps(out, indent=1) + "\n")
        for key in ("nucleus", "coalescence"):
            for row in out[key]:
                print(key, " ".join(f"{k}={v:.6g}" for k, v in row.items()))
        return
    if args.trial:
        rows = [trial_plain_sums(omega, n=args.order) for omega in args.trial]
        for row in rows:
            print(json.dumps(row))
        (HERE / "recoil_e6_i_trial.json").write_text(json.dumps({
            "label": "recoil_e6_i.trial_plain_sums: plain, unregularized sums; a trial that shows sign and size, not a value",
            "rows": rows}, indent=1) + "\n")
        return
    text = report()
    print(text)
    OUT_TXT.write_text(text + "\n")


if __name__ == "__main__":
    main()
