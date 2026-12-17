"""R3c (blind checker), run 10: SymPy groundwork for E_D (NOTES.md 5r). No E_D value is formed.

P06 (arXiv:physics/0610122v3) gives, for 2³S₁, E_D = (1/3) <Q_D^ij (E - H)^-1 Q_D^ij>, and derive_weights.py checks that
H_D = Q_D^ij s^i s^j with Q_D^ij = (1/2)(delta^ij/r^3 - 3 r^i r^j/r^5). On an S state psi this gives an even-parity D tensor,
so the response lives on the three channels P[t_c] f_c(r1, r2, r), with P[.] the traceless part and

    t_1 = r1^i r1^j,   t_2 = r2^i r2^j,   t_3 = r1^i r2^j + r2^i r1^j.

Derived here (f a generic function of the three distances; derive_pe.py's chain-rule machinery; no hand algebra), with
lap = lap_1 + lap_2:
 (1) lap(t_1 f) = t_1 [lap f + 4 f_1/r1 + 4 f_r/r] - 2 t_3 f_r/r + 2 delta f,
     lap(t_2 f) = t_2 [lap f + 4 f_2/r2 + 4 f_r/r] - 2 t_3 f_r/r + 2 delta f,
     lap(t_3 f) = t_3 [lap f + 2 f_1/r1 + 2 f_2/r2 + 4 f_r/r] - 4 (t_1 + t_2) f_r/r,
     so, on the traceless parts (H commutes with the trace, and P removes the delta terms), H = -lap/2 + V gives
     H(P[t_1] f) = P[t_1] (H f - 2 f_1/r1 - 2 f_r/r) + P[t_3] f_r/r, the same for 2, and
     H(P[t_3] f) = P[t_3] (H f - f_1/r1 - f_2/r2 - 2 f_r/r) + 2 (P[t_1] + P[t_2]) f_r/r;
 (2) the source: delta^ij r^2 - 3 r^i r^j = -3 (P[t_1] + P[t_2] - P[t_3]), so Q_D psi = -(3/2) (P[t_1] + P[t_2] - P[t_3]) psi/r^5;
 (3) the contractions P[t_a] : P[t_b] (for overlaps and matrix elements), with p = r1 . r2 = (r1^2 + r2^2 - r^2)/2:
     11: (2/3) r1^4,  22: (2/3) r2^4,  12: p^2 - r1^2 r2^2/3,  13: (4/3) r1^2 p,  23: (4/3) r2^2 p,
     33: 2 r1^2 r2^2 + (2/3) p^2.
Run from the repository root:  python helium/checks/r3c/derive_de.py   (prints each identity and OK, or raises)
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import derive_pe as P  # noqa: E402

R1, R2, R = P.D
COMPONENTS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))


def tensors():
    r1, r2 = P.R1v, P.R2v
    return {1: r1 * r1.T, 2: r2 * r2.T, 3: r1 * r2.T + r2 * r1.T}


def traceless(m):
    return m - sp.eye(3) * m.trace() / 3


def lap(expr):
    return P.lap(expr, 1) + P.lap(expr, 2)


def channel_rhs(c, i, j, t):
    """The right-hand side of identity (1) for channel c, component (i, j)."""
    f, f1, f2, fr = P.d(0, 0, 0), P.d(1, 0, 0), P.d(0, 1, 0), P.d(0, 0, 1)
    lf = lap(f)
    dl = 1 if i == j else 0
    if c == 1:
        return t[1][i, j] * (lf + 4 * f1 / R1 + 4 * fr / R) - 2 * t[3][i, j] * fr / R + 2 * dl * f
    if c == 2:
        return t[2][i, j] * (lf + 4 * f2 / R2 + 4 * fr / R) - 2 * t[3][i, j] * fr / R + 2 * dl * f
    return t[3][i, j] * (lf + 2 * f1 / R1 + 2 * f2 / R2 + 4 * fr / R) - 4 * (t[1][i, j] + t[2][i, j]) * fr / R


def check_channels(components=COMPONENTS, channels=(1, 2, 3), rhs=channel_rhs):
    t = tensors()
    for c in channels:
        for i, j in components:
            P.check(f"lap(t_{c} f)[{i}{j}]", lap(t[c][i, j] * P.d(0, 0, 0)), rhs(c, i, j, t))


def check_source():
    t = tensors()
    rv = P.Rv
    lhs = sp.eye(3) * rv.dot(rv) - 3 * rv * rv.T
    rhs = -3 * (traceless(t[1]) + traceless(t[2]) - traceless(t[3]))
    if sp.simplify(lhs - rhs) != sp.zeros(3):
        raise AssertionError("source decomposition")
    print("source: OK")


def contraction_formulas():
    p = (R1 ** 2 + R2 ** 2 - R ** 2) / 2
    th = sp.Rational(1, 3)
    return {(1, 1): 2 * th * R1 ** 4, (2, 2): 2 * th * R2 ** 4, (1, 2): p ** 2 - th * R1 ** 2 * R2 ** 2,
            (1, 3): 4 * th * R1 ** 2 * p, (2, 3): 4 * th * R2 ** 2 * p, (3, 3): 2 * R1 ** 2 * R2 ** 2 + 2 * th * p ** 2}


def check_contractions(formulas=None):
    formulas = contraction_formulas() if formulas is None else formulas
    t = {k: traceless(v) for k, v in tensors().items()}
    for (a, b), want in formulas.items():
        got = sum(t[a][i, j] * t[b][i, j] for i in range(3) for j in range(3))
        z = sp.simplify((got - want).subs(P.FRAME))
        if z != 0:
            raise AssertionError(f"contraction {a}{b}: {z}")
        print(f"contraction {a}{b}: OK")


def main():
    check_source()
    check_contractions()
    check_channels()


if __name__ == "__main__":
    main()
