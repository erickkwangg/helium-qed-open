"""R3c (blind checker), run 24: SymPy identities for E_ii, E_iii and E_iv of PYP16 (arXiv:1610.04060v1, eq. labels `Eii`,
`Eiii`, `Eiv`; the recoil terms of H_B and H_C are in eq. labels `49` and `50`, derived from `07` in run 16, NOTES.md 7b).

E_ii = <H_B G (P^2/2 - d_M E) G H_B> + 2 <H_B G H_B G' P^2/2> + 2 <H_B G d_M H_B>, the same for H_C (E_iii), and E_iv the same
for H_D without the third term (no d_M H_D is printed). With P^2/2 = T + p1.p2 the first two terms are the derivative of the
infinite-mass E_X under H -> H + lambda P^2/2 (NOTES.md 8at, 8au). This script derives, for a generic function f of the three
distances (derive_pe.py's method: f's partials are symbols d_ijk, Cartesian derivatives by the chain rule, a fixed frame):

 (4) (r1/r1^3 + r2/r2^3) x (grad1 + grad2) f = (r1 x r2) [f_2/(r1^3 r2) - f_1/(r1 r2^3)]       (spatial d_M H_B, over Z/2)
 (5) (r1/r1^3 - r2/r2^3) x (grad1 + grad2) f = (r1 x r2) [f_2/(r1^3 r2) + f_1/(r1 r2^3)]       (spatial d_M H_C, over Z/2)
 (6) grad1 . grad2 [(r1 x r2) f] = (r1 x r2) [grad1 . grad2 f - 2 f_r/r]                       (p1.p2 on the P-even space)
 (6s) the S form grad1 . grad2 f = c12 f_12 - f_rr - 2 f_r/r - c1r f_1r + c2r f_2r, with the cosines of derive_pe (control);
 (7) degrees: G_B, G_C (run_ebc.g_values), the recoil sources G_RB, G_RC of (4), (5), and Q_D's components scale as
     s^-5, s^-5, s^-5, s^-5 and s^-3 under the dilation f(x) -> f(x/s), x -> s x (so H_B, H_C, d_M H_B, d_M H_C, H_D are of
     degree 3 in inverse length, and the T part of each derivative is -5 E_X: E_X(lambda) = (1 + lambda)^-5 E_X).
Controls (each must fail): (4) with f_1 and f_2 swapped, (6) with + 2 f_r/r, (7) with G_B's 1/r^3 replaced by 1/r^2.

Run:  python helium/checks/r3c/derive_eii.py      (prints each identity and OK, or raises)
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import derive_pe as dp  # noqa: E402

d = dp.d


def dot12(expr):
    """grad1 . grad2 expr, Cartesian, with f's partials by the chain rule."""
    v1, v2 = dp.X[0:3], dp.X[3:6]
    return sum(dp.diff(dp.diff(expr, v1[k]), v2[k]) for k in range(3))


def s_form_dot12():
    """The S form of grad1 . grad2 f in the three distances (to be checked, item 6s)."""
    r1, r2, r = dp.D
    c12 = (r1 ** 2 + r2 ** 2 - r ** 2) / (2 * r1 * r2)        # r1-hat . r2-hat
    c1r = (r1 ** 2 - r2 ** 2 + r ** 2) / (2 * r1 * r)         # r1-hat . r-hat
    c2r = (r1 ** 2 - r2 ** 2 - r ** 2) / (2 * r2 * r)         # r2-hat . r-hat
    # grad1 f = r1h f_1 + rh f_r, grad2 f = r2h f_2 - rh f_r; the derivatives of the unit vectors give the f_r/r term
    return c12 * d(1, 1, 0) - d(0, 0, 2) - 2 * d(0, 0, 1) / r - c1r * d(1, 0, 1) + c2r * d(0, 1, 1)


def identities(control=None):
    r1, r2, r = dp.D
    F = d(0, 0, 0)
    g1, g2 = dp.grad(F, 1), dp.grad(F, 2)
    P = g1 + g2
    A_plus = (dp.R1v / r1 ** 3 + dp.R2v / r2 ** 3).cross(P)
    A_minus = (dp.R1v / r1 ** 3 - dp.R2v / r2 ** 3).cross(P)
    f1, f2 = d(1, 0, 0), d(0, 1, 0)
    if control == "swap":
        f1, f2 = f2, f1
    gp = f2 / (r1 ** 3 * r2) - f1 / (r1 * r2 ** 3)
    gm = f2 / (r1 ** 3 * r2) + f1 / (r1 * r2 ** 3)
    out = []
    for j in range(3):
        out.append((f"(4) ((r1/r1^3 + r2/r2^3) x P f)_{j}", A_plus[j], dp.CROSS[j] * gp))
        out.append((f"(5) ((r1/r1^3 - r2/r2^3) x P f)_{j}", A_minus[j], dp.CROSS[j] * gm))
    sgn = +2 if control == "plus" else -2
    for j in range(2):     # z vanishes in the frame
        G = dp.CROSS[j] * F
        out.append((f"(6) grad1.grad2 (r1 x r2)_{j} f", dot12(G), dp.CROSS[j] * (dot12(F) + sgn * d(0, 0, 1) / r)))
    out.append(("(6s) grad1.grad2 f, S form", dot12(F), s_form_dot12()))
    return out


# (7): the scalar sources as functions of (r1, r2, r) and a test function f; dilation f_s(x) = f(x/s)
R1, R2, R12, S_ = sp.symbols("R1 R2 R12 s", positive=True)
Zs = sp.Symbol("Z", positive=True)


def sources(f, control=None):
    f1, f2, fr = sp.diff(f, R1), sp.diff(f, R2), sp.diff(f, R12)
    k = 2 if control == "deg" else 3
    G_B = (Zs / 4) * fr / R12 * (1 / R2 ** 3 - 1 / R1 ** 3) - sp.Rational(3, 4) * (f1 / R1 - f2 / R2) / R12 ** k
    G_C = -(Zs / 4) * fr / R12 * (1 / R1 ** 3 + 1 / R2 ** 3) + sp.Rational(1, 4) * (f1 / R1 + f2 / R2) / R12 ** 3
    G_RB = (Zs / 2) * (f2 / (R1 ** 3 * R2) - f1 / (R1 * R2 ** 3))
    G_RC = (Zs / 2) * (f2 / (R1 ** 3 * R2) + f1 / (R1 * R2 ** 3))
    Q_D = f / R12 ** 3         # Q_D^ij = (1/2)(delta^ij/r^3 - 3 r^i r^j/r^5) acting by multiplication: degree of 1/r^3
    return {"G_B": (G_B, -5), "G_C": (G_C, -5), "G_RB": (G_RB, -5), "G_RC": (G_RC, -5), "Q_D": (Q_D, -3)}


def degree_checks(control=None):
    """For each source: G[f_s](s x) / G[f](x) = s^k with the k listed; returns {name: (ok, k)}."""
    f = sp.exp(-2 * R1 - sp.Rational(1, 2) * R2 + R12 / 3) * (R1 - R2) * (1 + R12 + R1 * R2)
    fs = f.subs({R1: R1 / S_, R2: R2 / S_, R12: R12 / S_}, simultaneous=True)
    base, dil = sources(f, control), sources(fs, control)
    out = {}
    for name, (g, k) in base.items():
        gs = dil[name][0].subs({R1: S_ * R1, R2: S_ * R2, R12: S_ * R12}, simultaneous=True)
        ratio = sp.simplify(gs - S_ ** k * g)
        out[name] = (ratio == 0, k)
    return out


def main():
    for name, lhs, rhs in identities():
        dp.check(name, lhs, rhs)
    for name, (ok, k) in degree_checks().items():
        if not ok:
            raise AssertionError(f"(7) {name}: not of degree {k}")
        print(f"(7) {name} scales as s^{k}: OK")
    print("(7) so H_B, H_C, d_M H_B, d_M H_C, H_D are of degree 3 in inverse length: T part = -5 E_X")


if __name__ == "__main__":
    main()
