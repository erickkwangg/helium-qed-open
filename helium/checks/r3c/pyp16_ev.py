"""R3c (blind checker), run 22: PYP16's E_v and E_vi as printed, and the scaling degree of each operator Q_i (NOTES.md 8ai).

PYP16 = arXiv:1610.04060v1 (`herecoil.tex`), eq. labels `Ev` and `Evi` (section "Final formula"), and the operator column of
its tables `oprsQ` (Q_1 .. Q_30) and `oprsQ2` (Q_31 .. Q_50); only the first column of those tables was read (run 22).
Units m alpha^6 per unit m/M. E = nonrelativistic energy, E4 = E^(4) = <H^(4)>, dME = delta_M E = -E + <p1.p2> (eq. label
`91`), dME4 = delta_M E^(4); delta_M <Q> = 2 <(P^2/2)(E - H)'^-1 Q> (eq. label `10`).

    E_v  = sum_i EV[i] delta_M <Q_i>,       E_vi = EVI_CONST + sum_i EVI[i] <Q_i>.

Q_1 .. Q_30 are P06's operators (arXiv:physics/0610122v3, Table I), which run_eq.py / ops.py compute for E_Q; PYP16's E_v has
exactly P06's E_Q coefficients (tested in tests/test_r3c_pyp16_ev.py against run_eq.assemble). Q_6 = 4 pi p delta^3(r) p with
p = (p1 - p2)/2, as in P06 (my reading, as in run_eq.py).

Scaling: under H + x T (T the kinetic energy) psi is dilated by s = 1 + x (NOTES.md 8l), so an operator homogeneous of degree
-k in lengths (each p counts +1, delta^3 counts +3) has 2 <T (E - H)'^-1 Q> = -k <Q>. Hence delta_M <Q_i> = -k_i <Q_i> + dQ_i,
dQ_i = 2 <p1.p2 (E - H)'^-1 Q_i>. DEGREE holds k_i; `degree_check` confirms the multiplicative parts in SymPy.
"""
import sympy as sp

E, E4, dME, dME4, Z = sp.symbols("E E4 dME dME4 Z")
R = sp.Rational

# E_v, eq. label `Ev`: coefficient of delta_M <Q_i>
EV = {
    1: -E / 8 * Z, 3: R(1, 8) * Z * (1 - 2 * Z), 4: R(3, 16) * Z, 6: -R(1, 24),
    7: (E ** 2 + 2 * E4) / 4, 8: -R(9, 8) * E, 9: R(7, 8), 11: E / 2 * Z ** 2,
    12: E * Z ** 2, 13: -E * Z, 14: -Z ** 2, 15: Z ** 3, 16: -Z ** 2 / 2,
    17: -R(7, 4) * Z, 18: -R(9, 16) * Z, 19: Z / 2, 20: -Z ** 2 / 8, 21: Z ** 2 / 4,
    22: Z ** 2 / 4, 23: R(13, 8), 24: Z / 2, 25: -R(1, 96), 26: -Z / 4,
    27: -E / 8, 28: -Z / 2, 29: R(1, 4), 30: R(1, 8),
}

# E_vi, eq. label `Evi`: the constant and the coefficient of <Q_i>
EVI_CONST = -R(3, 2) * E ** 3 - 3 * E * E4 - 2 * E ** 2 * dME
EVI = {
    1: -(3 * E + dME + 4 * Z ** 2) / 8 * Z, 3: -Z * (8 * Z - 3) / 8,
    7: (3 * E ** 2 + 2 * E * dME + 6 * E4 + 2 * dME4) / 4, 8: -R(9, 8) * dME,
    11: (2 * E + dME) / 2 * Z ** 2, 12: (3 * E + dME) * Z ** 2, 13: -(3 * E + dME) * Z,
    14: -3 * Z ** 2, 15: R(5, 2) * Z ** 3, 16: -Z ** 2, 17: R(3, 2) * Z,
    21: Z ** 2, 22: R(3, 2) * Z ** 2, 24: R(3, 2) * Z, 27: -R(1, 8) * dME, 28: -R(3, 4) * Z,
    31: R(3, 8) * Z, 32: R(19, 24) * Z ** 2, 34: -R(3, 2) * E * Z, 35: E / 2,
    36: -R(3, 4) * Z ** 2, 37: -Z ** 2, 38: R(3, 2) * Z, 39: R(5, 16), 40: R(3, 16),
    41: -R(1, 4), 42: Z ** 2 / 2, 43: Z ** 2 / 2, 44: -Z / 2, 45: Z / 2, 46: Z ** 2 / 4,
    47: Z ** 3 / 2, 48: Z ** 2 / 4, 49: -Z ** 2 / 4, 50: Z ** 2 / 4,
}

# the operators, as printed in the first column of tables `oprsQ`, `oprsQ2` (for the record; P = p1 + p2, r = r1 - r2)
Q_TEXT = {
    1: "4 pi delta^3(r1)", 2: "4 pi delta^3(r)", 3: "4 pi delta^3(r1)/r2", 4: "4 pi delta^3(r1) p2^2",
    5: "4 pi delta^3(r)/r1", 6: "4 pi p delta^3(r) p", 7: "1/r", 8: "1/r^2", 9: "1/r^3", 10: "1/r^4",
    11: "1/r1^2", 12: "1/(r1 r2)", 13: "1/(r1 r)", 14: "1/(r1 r2 r)", 15: "1/(r1^2 r2)", 16: "1/(r1^2 r)",
    17: "1/(r1 r^2)", 18: "(r1.r)/(r1^3 r^3)", 19: "(r1.r)/(r1^3 r^2)",
    20: "r1^i r2^j (r^i r^j - 3 d^ij r^2)/(r1^3 r2^3 r)", 21: "p2^2/r1^2", 22: "p1 /r1^2 p1", 23: "p1 /r^2 p1",
    24: "p1^i (r^i r^j + d^ij r^2)/(r1 r^3) p2^j", 25: "P^i (3 r^i r^j - d^ij r^2)/r^5 P^j",
    26: "p2^k r1^i/r1^3 (d^jk r^i/r - d^ik r^j/r - d^ij r^k/r - r^i r^j r^k/r^3) p2^j", 27: "p1^2 p2^2",
    28: "p1^2 /r1 p2^2", 29: "p1 x p2 /r p1 x p2",
    30: "p1^k p2^l (-d^jl r^i r^k/r^3 - d^ik r^j r^l/r^3 + 3 r^i r^j r^k r^l/r^5) p1^i p2^j",
    31: "4 pi delta^3(r1) p1.p2", 32: "(r1.r2)/(r1^3 r2^3)", 33: "p1.p2", 34: "P /r1 P", 35: "P /r P",
    36: "P /r1^2 P", 37: "P /(r1 r2) P", 38: "P /(r1 r) P", 39: "P /r^2 P", 40: "p1^2 p2^2 P^2",
    41: "P^2 p1^i (r^i r^j + d^ij r^2)/r^3 p2^j", 42: "p1^i (r1^i r1^j + d^ij r1^2)/r1^4 P^j",
    43: "p1^i (r1^i r1^j + d^ij r1^2)/(r1^3 r2) P^j", 44: "p1^i p2^k (r1^i r1^j + d^ij r1^2)/r1^3 p2^k P^j",
    45: "p2^i (r^i r^j + d^ij r^2)(r1^j r1^k + d^jk r1^2)/(r1^3 r^3) P^k",
    46: "p1^i (r1^i r1^j + d^ij r1^2)(r2^j r2^k + d^jk r2^2)/(r1^3 r2^3) p2^k", 47: "(r1.r2)/(r1^3 r2^2)",
    48: "r1^i r^j (r1^i r1^j - 3 d^ij r1^2)/(r1^4 r^3)", 49: "r1^i r^j (r2^i r2^j - 3 d^ij r2^2)/(r1^3 r2 r^3)",
    50: "p2^k r1^i/r1^3 (d^jk r2^i/r2 - d^ik r2^j/r2 - d^ij r2^k/r2 - r2^i r2^j r2^k/r2^3) p2^j",
}

# run_eq.assemble's key for P06's Q_i (the operators of E_Q)
EQ_KEY = {1: "Q1", 3: "Q3", 4: "Q4", 6: "Q6p", 7: "1/r", 8: "1/r^2", 9: "1/r^3", 11: "1/r1^2", 12: "1/(r1 r2)",
          13: "1/(r1 r)", 14: "1/(r1 r2 r)", 15: "1/(r1^2 r2)", 16: "1/(r1^2 r)", 17: "1/(r1 r^2)",
          **{i: f"Q{i}" for i in range(18, 31)}}

# scaling degree: (number of momenta, number of delta^3, one component of the multiplicative factor)
x1, y1, z1, x2, y2, z2, lam = sp.symbols("x1 y1 z1 x2 y2 z2 lam", positive=True)
_r1 = sp.Matrix([x1, y1, z1])
_r2 = sp.Matrix([x2, y2, z2])
_r = _r1 - _r2
_n1, _n2, _n = (sp.sqrt(v.dot(v)) for v in (_r1, _r2, _r))
_one = sp.Integer(1)


def _t(a, b, c, d):          # (a^i b^j + d^ij c^2) for i = 0, j = 1 (off-diagonal) and the diagonal, summed: one component
    return a[0] * b[1] + a[0] * b[0] + c ** 2


FACTORS = {
    1: (0, 1, _one), 3: (0, 1, 1 / _n2), 4: (2, 1, _one), 6: (2, 1, _one), 7: (0, 0, 1 / _n), 8: (0, 0, 1 / _n ** 2),
    9: (0, 0, 1 / _n ** 3), 11: (0, 0, 1 / _n1 ** 2), 12: (0, 0, 1 / (_n1 * _n2)), 13: (0, 0, 1 / (_n1 * _n)),
    14: (0, 0, 1 / (_n1 * _n2 * _n)), 15: (0, 0, 1 / (_n1 ** 2 * _n2)), 16: (0, 0, 1 / (_n1 ** 2 * _n)),
    17: (0, 0, 1 / (_n1 * _n ** 2)), 18: (0, 0, _r1.dot(_r) / (_n1 ** 3 * _n ** 3)),
    19: (0, 0, _r1.dot(_r) / (_n1 ** 3 * _n ** 2)),
    20: (0, 0, _r1[0] * _r2[1] * (_r[0] * _r[1]) / (_n1 ** 3 * _n2 ** 3 * _n)
         + _r1[0] * _r2[0] * (_r[0] ** 2 - 3 * _n ** 2) / (_n1 ** 3 * _n2 ** 3 * _n)),
    21: (2, 0, 1 / _n1 ** 2), 22: (2, 0, 1 / _n1 ** 2), 23: (2, 0, 1 / _n ** 2),
    24: (2, 0, _t(_r, _r, _n, None) / (_n1 * _n ** 3)), 25: (2, 0, (3 * _r[0] * _r[1] + 3 * _r[0] ** 2 - _n ** 2) / _n ** 5),
    26: (2, 0, _r1[0] / _n1 ** 3 * (_r[0] / _n - _r[1] * _r[0] * _r[2] / _n ** 3)), 27: (4, 0, _one),
    28: (4, 0, 1 / _n1), 29: (4, 0, 1 / _n), 30: (4, 0, 3 * _r[0] * _r[1] * _r[0] * _r[1] / _n ** 5 - _r[0] * _r[1] / _n ** 3),
    31: (2, 1, _one), 32: (0, 0, _r1.dot(_r2) / (_n1 ** 3 * _n2 ** 3)), 33: (2, 0, _one), 34: (2, 0, 1 / _n1),
    35: (2, 0, 1 / _n), 36: (2, 0, 1 / _n1 ** 2), 37: (2, 0, 1 / (_n1 * _n2)), 38: (2, 0, 1 / (_n1 * _n)),
    39: (2, 0, 1 / _n ** 2), 40: (6, 0, _one), 41: (4, 0, _t(_r, _r, _n, None) / _n ** 3),
    42: (2, 0, _t(_r1, _r1, _n1, None) / _n1 ** 4), 43: (2, 0, _t(_r1, _r1, _n1, None) / (_n1 ** 3 * _n2)),
    44: (4, 0, _t(_r1, _r1, _n1, None) / _n1 ** 3),
    45: (2, 0, _t(_r, _r, _n, None) * _t(_r1, _r1, _n1, None) / (_n1 ** 3 * _n ** 3)),
    46: (2, 0, _t(_r1, _r1, _n1, None) * _t(_r2, _r2, _n2, None) / (_n1 ** 3 * _n2 ** 3)),
    47: (0, 0, _r1.dot(_r2) / (_n1 ** 3 * _n2 ** 2)),
    48: (0, 0, _r1[0] * _r[1] * (_r1[0] * _r1[1]) / (_n1 ** 4 * _n ** 3)
         + _r1[0] * _r[0] * (_r1[0] ** 2 - 3 * _n1 ** 2) / (_n1 ** 4 * _n ** 3)),
    49: (0, 0, _r1[0] * _r[1] * (_r2[0] * _r2[1]) / (_n1 ** 3 * _n2 * _n ** 3)
         + _r1[0] * _r[0] * (_r2[0] ** 2 - 3 * _n2 ** 2) / (_n1 ** 3 * _n2 * _n ** 3)),
    50: (2, 0, _r1[0] / _n1 ** 3 * (_r2[0] / _n2 - _r2[1] * _r2[0] * _r2[2] / _n2 ** 3)),
}

DEGREE = {1: 3, 3: 4, 4: 5, 6: 5, 7: 1, 8: 2, 9: 3, 11: 2, 12: 2, 13: 2, 14: 3, 15: 3, 16: 3, 17: 3, 18: 4, 19: 3,
          20: 3, 21: 4, 22: 4, 23: 4, 24: 4, 25: 5, 26: 4, 27: 4, 28: 5, 29: 5, 30: 5,
          31: 5, 32: 4, 33: 2, 34: 3, 35: 3, 36: 4, 37: 4, 38: 4, 39: 4, 40: 6, 41: 5, 42: 4, 43: 4, 44: 5, 45: 4,
          46: 4, 47: 3, 48: 3, 49: 3, 50: 4}


def multiplicative_degree(expr):
    """k with expr(lam r1, lam r2) = lam^-k expr(r1, r2), found in SymPy (None if expr is not homogeneous)."""
    sub = {v: lam * v for v in (x1, y1, z1, x2, y2, z2)}
    ratio = sp.simplify(sp.powsimp(sp.expand_power_base(expr.subs(sub, simultaneous=True) / expr, force=True), force=True))
    k = sp.Symbol("k")
    if ratio.free_symbols - {lam}:
        return None
    sol = sp.solve(sp.Eq(sp.log(ratio).expand(force=True), -k * sp.log(lam)), k)
    return int(sol[0]) if sol and sol[0].is_integer else None


def degree_check():
    """For each Q_i: the degree from (momenta, deltas, SymPy degree of the multiplicative factor) against DEGREE."""
    out = {}
    for i, (n_p, n_d, f) in FACTORS.items():
        km = multiplicative_degree(f)
        out[i] = (None if km is None else n_p + 3 * n_d + km, DEGREE[i])
    return out


def ev_coeffs(Zv=2, Ev=None, E4v=None):
    sub = {Z: Zv}
    if Ev is not None:
        sub[E] = Ev
    if E4v is not None:
        sub[E4] = E4v
    return {i: c.subs(sub) for i, c in EV.items()}
