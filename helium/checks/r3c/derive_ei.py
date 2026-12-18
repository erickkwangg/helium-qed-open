"""R3c (blind checker), run 29: SymPy identities for E_i of PYP16 (arXiv:1610.04060v1, eq. labels `Ei` and `62` to `64`), step (1) of
NOTES.md 8bo: the action of d_M H_R on an S state f(r1, r2, r) in S form (the three distances and f's partials d_ijk), by
derive_pe's method (Cartesian derivatives by the chain rule; each identity checked in a fixed frame, coefficient by coefficient).

PYP16's eq. label `62`, acting on an S state f:
  d_M H_R f = (E - V)(P^2/2 - <P^2/2>) f + (3Z/4) r1.grad2 f / r1^3 + (3Z/4) r2.grad1 f / r2^3
              - Z p1^i V^ij(r1) P^j f - Z p2^i V^ij(r2) P^j f,
with V = -Z/r1 - Z/r2 + 1/r (`63`), V^ij(x) = (delta^ij + x^i x^j / x^2)/(2x) (`64`), P = p1 + p2 (PYP16's definition, source
line 600, before `47`) and p_a = -i grad_a, so that p_a^i V^ij(r_a) P^j f = -grad_a^i [V^ij(r_a) (grad1 + grad2)^j f] ((-i)(-i) = -1)
and P^2 f = -(grad1 + grad2)^2 f. Corrected in run 31: runs 29 and 30 took P = -(p1 + p2) (the nuclear momentum of `07`), which
flips the sign of the last two terms; found by the first-order check of ei_first1.py (NOTES.md 8bu).
Identities (c12 = r1h.r2h, c1r = r1h.rh, c2r = r2h.rh, rh = (r1 - r2)/r):
 (1) (grad1 + grad2)^2 f = f_11 + f_22 + 2 f_1/r1 + 2 f_2/r2 + 2 c12 f_12;
 (2) r1.grad2 f = r1 (c12 f_2 - c1r f_r) and r2.grad1 f = r2 (c12 f_1 + c2r f_r);
 (3) grad1^i [V^ij(r1)(grad1 + grad2)^j f] = [f_11 + f_1/r1 + c12 f_12 + c1r f_1r + (c12 c1r + c2r) f_2r / 2] / r1,
 (3') grad2^i [V^ij(r2)(grad1 + grad2)^j f] = [f_22 + f_2/r2 + c12 f_12 - c2r f_2r - (c12 c2r + c1r) f_1r / 2] / r2;
 `s_form` assembles d_M H_R f from these S forms (E and <P^2/2> as symbols); it is linear in the five pieces with multiplying
 coefficients, so (1) to (3') prove it equal to the Cartesian form (a direct symbolic check of the sum ran over ten minutes).
Controls (each must fail): (1) with c12's factor 2 replaced by 1; (2) with c1r's sign flipped; (3) with V^ij's x^i x^j term dropped.
Not used for any number yet.

Run:  python helium/checks/r3c/derive_ei.py      (prints each identity and OK, or raises)
"""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import derive_pe as dp  # noqa: E402

d = dp.d
Z, E, PM = sp.symbols("Z E Pmean")          # PM = <P^2/2>


def cosines():
    r1, r2, r = dp.D
    return ((r1 ** 2 + r2 ** 2 - r ** 2) / (2 * r1 * r2), (r1 ** 2 - r2 ** 2 + r ** 2) / (2 * r1 * r),
            (r1 ** 2 - r2 ** 2 - r ** 2) / (2 * r2 * r))


def vij(vec, x, drop=False):
    """V^ij(x) as a 3 x 3 matrix (eq. label `64`); drop: without the x^i x^j term (control)."""
    M = sp.eye(3) if drop else sp.eye(3) + vec * vec.T / x ** 2
    return M / (2 * x)


def cartesian(control=None):
    """The pieces in Cartesian form, f's partials by the chain rule."""
    F = d(0, 0, 0)
    r1, r2, r = dp.D
    Pf = dp.grad(F, 1) + dp.grad(F, 2)
    sq = sum(dp.diff(Pf[k], dp.X[k]) + dp.diff(Pf[k], dp.X[3 + k]) for k in range(3))
    W1 = vij(dp.R1v, r1, drop=(control == "dropV")) * Pf
    W2 = vij(dp.R2v, r2, drop=(control == "dropV")) * Pf
    div1 = sum(dp.diff(W1[k], dp.X[k]) for k in range(3))
    div2 = sum(dp.diff(W2[k], dp.X[3 + k]) for k in range(3))
    r1g2 = dp.R1v.dot(dp.grad(F, 2))
    r2g1 = dp.R2v.dot(dp.grad(F, 1))
    return {"sq": sq, "div1": div1, "div2": div2, "r1g2": r1g2, "r2g1": r2g1}


def s_forms(control=None):
    """The proposed S forms of the pieces."""
    r1, r2, r = dp.D
    c12, c1r, c2r = cosines()
    k12 = 1 if control == "factor" else 2
    s1 = -1 if control == "sign" else 1
    return {
        "sq": d(2, 0, 0) + d(0, 2, 0) + 2 * d(1, 0, 0) / r1 + 2 * d(0, 1, 0) / r2 + k12 * c12 * d(1, 1, 0),
        "div1": (d(2, 0, 0) + d(1, 0, 0) / r1 + c12 * d(1, 1, 0) + c1r * d(1, 0, 1) + (c12 * c1r + c2r) * d(0, 1, 1) / 2) / r1,
        "div2": (d(0, 2, 0) + d(0, 1, 0) / r2 + c12 * d(1, 1, 0) - c2r * d(0, 1, 1) - (c12 * c2r + c1r) * d(1, 0, 1) / 2) / r2,
        "r1g2": r1 * (c12 * d(0, 1, 0) - s1 * c1r * d(0, 0, 1)),
        "r2g1": r2 * (c12 * d(1, 0, 0) + c2r * d(0, 0, 1)),
    }


def dmhr(pieces, p_sign=1):
    """d_M H_R f (eq. label `62`) from the pieces, either form.
    Run 31: PYP16 defines P = p1 + p2 for eqs. `47` to `64` (source line 600, before `47`), so
    -Z p_a^i V^ij(r_a) P^j f = -Z (-i grad_a^i)[V^ij (-i)(grad1 + grad2)^j f] = +Z div_a. Runs 29 and 30 took P = -(p1 + p2), the
    nuclear momentum P_I of `07`, and so had -Z div_a (NOTES.md 8bu). p_sign = -1 gives that old, wrong form (a control)."""
    r1, r2, r = dp.D
    F = d(0, 0, 0)
    V = -Z / r1 - Z / r2 + 1 / r
    p2half = -pieces["sq"] / 2
    return ((E - V) * (p2half - PM * F) + sp.Rational(3, 4) * Z * pieces["r1g2"] / r1 ** 3
            + sp.Rational(3, 4) * Z * pieces["r2g1"] / r2 ** 3 + p_sign * Z * (pieces["div1"] + pieces["div2"]))


def s_form():
    """d_M H_R f in S form, from the pieces proved in (1) to (3')."""
    return dmhr(s_forms())


def identities(control=None):
    cart, sf = cartesian(control), s_forms(control)
    out = [("(1) (grad1 + grad2)^2 f", cart["sq"], sf["sq"]),
           ("(2) r1.grad2 f", cart["r1g2"], sf["r1g2"]),
           ("(2) r2.grad1 f", cart["r2g1"], sf["r2g1"]),
           ("(3) grad1.[V(r1)(grad1 + grad2) f]", cart["div1"], sf["div1"]),
           ("(3') grad2.[V(r2)(grad1 + grad2) f]", cart["div2"], sf["div2"])]
    return out


def main():
    for name, lhs, rhs in identities():
        dp.check(name, lhs, rhs)
        sys.stdout.flush()
    for control, which in (("factor", 0), ("sign", 1), ("dropV", 3)):
        name, lhs, rhs = identities(control)[which]
        try:
            dp.check(name, lhs, rhs)
        except AssertionError:
            print(f"control {control}: fails, as it must")
        else:
            raise AssertionError(f"control {control} passed")


if __name__ == "__main__":
    main()
