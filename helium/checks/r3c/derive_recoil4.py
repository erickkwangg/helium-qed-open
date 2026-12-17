"""R3c (blind checker), run 18: two checks in SymPy for rule MR4-1 (NOTES.md 8d).

1. check_partials(): the integrands of R11 = grad1 f . O_1 . grad1 g and R12 = grad1 f . O_1 . grad2 g,
   O_1 = (I + n1 n1^T)/r1 (PPY17's d^ij/r1 + r1^i r1^j/r1^3), written with the partials of f, g in (r1, r2, r12) and the
   direction cosines K1 = n1.n2, K2 = n1.n, K3 = n.n2 (n = (r1_vec - r2_vec)/r12), as recoil4.recoil_partials uses them,
   against Cartesian differentiation of Hylleraas primitives at exact rational points. Two wrong variants (O_1 with a minus
   sign on n1 n1^T; K2 with the r2^2 sign flipped) must fail.
2. hydrogenic(n): for a hydrogen-like ns state, E^(4,1) = -4 <-p^4/8> - 3 <(Z pi/2) delta^3(r)> + <dH4> with
   <dH4> = -(Z/2) <p^i O^ij p^j> (P = -p for one electron), from radial integrals of the exact orbitals. For 1s it is 0, so the
   He+(1s) part of the m alpha^4 recoil row vanishes; for ns it is Z^4 (n - 1)/(2 n^4).

Run from the repository root:  python helium/checks/r3c/derive_recoil4.py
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
    """(R11, R12) integrands from partials; fd, gd: dicts '1', '2', '12'."""
    K1 = (r1 ** 2 + r2 ** 2 - r12 ** 2) / (2 * r1 * r2)
    K2 = (r1 ** 2 - r2 ** 2 + r12 ** 2) / (2 * r1 * r12) if variant != "K2" else \
        (r1 ** 2 + r2 ** 2 + r12 ** 2) / (2 * r1 * r12)
    K3 = (r1 ** 2 - r2 ** 2 - r12 ** 2) / (2 * r2 * r12)
    s = -1 if variant == "sign" else 1
    f1n1 = fd["1"] + fd["12"] * K2
    g1n1 = gd["1"] + gd["12"] * K2
    f1g1 = fd["1"] * gd["1"] + fd["12"] * gd["12"] + (fd["1"] * gd["12"] + fd["12"] * gd["1"]) * K2
    g2n1 = gd["2"] * K1 - gd["12"] * K2
    f1g2 = fd["1"] * gd["2"] * K1 - fd["1"] * gd["12"] * K2 + fd["12"] * gd["2"] * K3 - fd["12"] * gd["12"]
    return (f1g1 + s * f1n1 * g1n1) / r1, (f1g2 + s * f1n1 * g2n1) / r1


def _prim(a, b, c, al, be):
    R1, R2, R12 = sp.symbols("R1 R2 R12", positive=True)
    return R1 ** a * R2 ** b * R12 ** c * sp.exp(-al * R1 - be * R2), (R1, R2, R12)


def check_partials(n_points=3, seed=5):
    rng = random.Random(seed)
    r1, r2, r12 = _radii()
    cases = [((1, 0, 1, sp.Rational(2), sp.Rational(1, 2)), (0, 2, 1, sp.Rational(3, 2), sp.Rational(1))),
             ((2, 1, 0, sp.Rational(5, 2), sp.Rational(4, 5)), (1, 1, 2, sp.Rational(1), sp.Rational(3))),
             ((0, 0, 3, sp.Rational(1), sp.Rational(2)), (3, 0, 1, sp.Rational(2), sp.Rational(1, 3)))]
    ok = True
    bad = {"sign": False, "K2": False}
    for pf, pg in cases:
        ef, (R1, R2, R12) = _prim(*pf)
        eg, _ = _prim(*pg)
        sub = {R1: r1, R2: r2, R12: r12}
        fc, gc = ef.subs(sub), eg.subs(sub)
        gf1 = [sp.diff(fc, u) for u in X1]
        gg1 = [sp.diff(gc, u) for u in X1]
        gg2 = [sp.diff(gc, u) for u in X2]
        n1 = [u / r1 for u in X1]
        dot = lambda a, b: sum(p * q for p, q in zip(a, b))  # noqa: E731
        c11 = (dot(gf1, gg1) + dot(gf1, n1) * dot(gg1, n1)) / r1
        c12 = (dot(gf1, gg2) + dot(gf1, n1) * dot(gg2, n1)) / r1
        fd = {k: sp.diff(ef, v).subs(sub) for k, v in (("1", R1), ("2", R2), ("12", R12))}
        gd = {k: sp.diff(eg, v).subs(sub) for k, v in (("1", R1), ("2", R2), ("12", R12))}
        forms = {name: formula(fd, gd, r1, r2, r12, name) for name in (None, "sign", "K2")}
        for _ in range(n_points):
            pt = {v: sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) for v in itertools.chain(X1, X2)}
            want = [sp.N(c11.subs(pt), 40), sp.N(c12.subs(pt), 40)]
            got = [sp.N(e.subs(pt), 40) for e in forms[None]]
            if any(abs(w - g) > sp.Float("1e-30") * (1 + abs(w)) for w, g in zip(want, got)):
                ok = False
            for name in bad:
                alt = [sp.N(e.subs(pt), 40) for e in forms[name]]
                if any(abs(w - g) > sp.Float("1e-20") * (1 + abs(w)) for w, g in zip(want, alt)):
                    bad[name] = True
    return ok, bad


def hydrogenic(n):
    """E^(4,1) of a hydrogen-like ns state (units Z^4 m alpha^4 when Z = 1 is put in; Z kept symbolic)."""
    Z, r = sp.symbols("Z r", positive=True)
    R = sp.exp(-Z * r / n) * sp.assoc_laguerre(n - 1, 1, 2 * Z * r / n)
    R = R / sp.sqrt(sp.integrate(R ** 2 * r ** 2, (r, 0, sp.oo)))
    # psi = R/sqrt(4 pi); for s states p^4 = (lap)^2, lap psi = R'' + 2 R'/r
    lap = sp.diff(R, r, 2) + 2 * sp.diff(R, r) / r
    p4 = sp.simplify(sp.integrate(lap ** 2 * r ** 2, (r, 0, sp.oo)))
    delta = sp.simplify((R.subs(r, 0)) ** 2 / (4 * sp.pi))              # |psi(0)|^2
    # <p^i O^ij p^j> = Int grad psi . O . grad psi = Int R'^2 (1/r + 1/r) r^2 dr (grad psi radial, O r^ r^ = 2/r)
    pop = sp.simplify(sp.integrate(sp.diff(R, r) ** 2 * 2 / r * r ** 2, (r, 0, sp.oo)))
    N = -4 * (-p4 / 8) - 3 * (Z * sp.pi / 2) * delta
    dH4 = -(Z / 2) * pop
    return sp.simplify(N + dH4), {"p4": p4, "delta": delta, "pOp": pop}


if __name__ == "__main__":
    print({"partials": check_partials()})
    for k in (1, 2, 3):
        v, parts = hydrogenic(k)
        print(k, v, parts)
