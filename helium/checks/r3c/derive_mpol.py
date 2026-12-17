"""R3c (blind checker), run 17: the mass-polarization operator p1.p2 = -grad1.grad2 on functions of r1, r2, r12 (SymPy).

For f(r1, r2, r12) and g(r1, r2, r12), with f_1 = df/dr1, f_12 = df/dr12 and so on:

    grad1 f . grad2 g = f_1 g_2 (r1^2 + r2^2 - r12^2) / (2 r1 r2) - f_1 g_12 (r1^2 - r2^2 + r12^2) / (2 r1 r12)
                        + f_12 g_2 (r1^2 - r2^2 - r12^2) / (2 r2 r12) - f_12 g_12,

and <f| p1.p2 |g> = Int grad1 f . grad2 g (one integration by parts). check() compares this formula with Cartesian
differentiation of Hylleraas primitives r1^a r2^b r12^c exp(-alpha r1 - beta r2) at exact rational points, for several
(a, b, c, alpha, beta), and shows that two wrong variants (the sign of the last term; the r12^2 sign of the first) fail.

Run from the repository root:  python helium/checks/r3c/derive_mpol.py
"""
import itertools
import random

import sympy as sp

X1 = sp.symbols("x1 y1 z1", real=True)
X2 = sp.symbols("x2 y2 z2", real=True)


def _radii():
    r1 = sp.sqrt(sum(v ** 2 for v in X1))
    r2 = sp.sqrt(sum(v ** 2 for v in X2))
    r12 = sp.sqrt(sum((u - v) ** 2 for u, v in zip(X1, X2)))
    return r1, r2, r12


def formula(fd, gd, r1, r2, r12, variant=None):
    """fd, gd: dicts with the partial derivatives '1', '2', '12' (values). variant: a wrong form, for the controls."""
    t4 = -fd["12"] * gd["12"] if variant != "sign4" else fd["12"] * gd["12"]
    c1 = (r1 ** 2 + r2 ** 2 - r12 ** 2) if variant != "sign1" else (r1 ** 2 + r2 ** 2 + r12 ** 2)
    return (fd["1"] * gd["2"] * c1 / (2 * r1 * r2)
            - fd["1"] * gd["12"] * (r1 ** 2 - r2 ** 2 + r12 ** 2) / (2 * r1 * r12)
            + fd["12"] * gd["2"] * (r1 ** 2 - r2 ** 2 - r12 ** 2) / (2 * r2 * r12)
            + t4)


def _prim(a, b, c, al, be):
    R1, R2, R12 = sp.symbols("R1 R2 R12", positive=True)
    expr = R1 ** a * R2 ** b * R12 ** c * sp.exp(-al * R1 - be * R2)
    return expr, (R1, R2, R12)


def check(n_points=3, seed=1):
    """Return (ok, controls_fail): the formula agrees at every point; each wrong variant disagrees somewhere."""
    rng = random.Random(seed)
    r1, r2, r12 = _radii()
    cases = [((1, 0, 1, sp.Rational(2), sp.Rational(1, 2)), (0, 2, 1, sp.Rational(3, 2), sp.Rational(1))),
             ((2, 1, 0, sp.Rational(5, 2), sp.Rational(4, 5)), (1, 1, 2, sp.Rational(1), sp.Rational(3))),
             ((0, 0, 3, sp.Rational(1), sp.Rational(2)), (3, 0, 1, sp.Rational(2), sp.Rational(1, 3)))]
    ok = True
    bad = {"sign4": False, "sign1": False}
    for (pf, pg) in cases:
        ef, (R1, R2, R12) = _prim(*pf)
        eg, _ = _prim(*pg)
        sub = {R1: r1, R2: r2, R12: r12}
        fc, gc = ef.subs(sub), eg.subs(sub)
        cart = sum(sp.diff(fc, u) * sp.diff(gc, v) for u, v in zip(X1, X2))
        fd = {"1": sp.diff(ef, R1).subs(sub), "2": sp.diff(ef, R2).subs(sub), "12": sp.diff(ef, R12).subs(sub)}
        gd = {"1": sp.diff(eg, R1).subs(sub), "2": sp.diff(eg, R2).subs(sub), "12": sp.diff(eg, R12).subs(sub)}
        forms = {None: formula(fd, gd, r1, r2, r12), "sign4": formula(fd, gd, r1, r2, r12, "sign4"),
                 "sign1": formula(fd, gd, r1, r2, r12, "sign1")}
        for _ in range(n_points):
            pt = {v: sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) for v in itertools.chain(X1, X2)}
            want = sp.N(cart.subs(pt), 40)
            got = sp.N(forms[None].subs(pt), 40)
            if abs(want - got) > sp.Float("1e-30") * (1 + abs(want)):
                ok = False
            for name in bad:
                w = sp.N(forms[name].subs(pt), 40)
                if abs(want - w) > sp.Float("1e-20") * (1 + abs(want)):
                    bad[name] = True
    return ok, bad


if __name__ == "__main__":
    ok, bad = check()
    print({"formula_agrees": ok, "wrong_variants_rejected": bad})
