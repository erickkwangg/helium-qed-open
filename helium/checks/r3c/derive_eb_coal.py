"""R3c (blind checker), run 6: SymPy check of the reading in NOTES.md 5e (why E_B converges slowly in degree).

Section 5 (derive_pe.py, identity (3)) gives Q_B psi = -i (r1 x r2) G_B with the term
-(3/4) (psi_1/r1 - psi_2/r2)/r^3 in G_B, and Q_C psi = -i (r1 x r2) G_C with +(1/4) (psi_1/r1 + psi_2/r2)/r^3
(psi_1, psi_2: partial derivatives in the Hylleraas coordinates r1, r2 at fixed r = r12). Checked here:

 (A) Every triplet psi(r1, r2, r), antisymmetric in r1 <-> r2 at fixed r, is (r1 - r2) Phi(r1 + r2, r1 r2, r)
     with Phi generic. With r1 = R + t/2, r2 = R - t/2:
       psi_1/r1 - psi_2/r2 = 2 Phi(2R, R^2, r)/R + O(t),     psi_1/r1 + psi_2/r2 = O(t).
     Near the coalescence |t| <= r, so the first stays finite as r -> 0 and the second vanishes like r.
     With |r1 x r2| <= R r near the coalescence, Q_B psi then grows like 1/r^2 and Q_C psi only like 1/r.
 (B) A constant times the unit vector r-hat (a P wave in the relative coordinate) answers a 1/r^2 source:
     -lap(z/r) = 2 (z/r)/r^2, and -lap(f(r) z/r) = -(f'' + 2 f'/r - 2 f/r^2) z/r for any f.
     The relative motion enters H as -lap_r (r = r1 - r2, reduced mass 1/2), so near the coalescence the response
     to Q_B psi tends to a constant times (R-hat x r-hat): it needs (r1 x r2)/r-like terms.

Run:  python helium/checks/r3c/derive_eb_coal.py      (prints each check and OK, or raises)
"""
import sympy as sp


def check_A():
    R, t, r = sp.symbols("R t r", positive=True)
    s1, s2 = sp.symbols("s1 s2", positive=True)
    Phi = sp.Function("Phi")
    psi = (s1 - s2) * Phi(s1 + s2, s1 * s2, r)
    p1 = sp.diff(psi, s1)
    p2 = sp.diff(psi, s2)
    sub = {s1: R + t / 2, s2: R - t / 2}
    minus = (p1 / s1 - p2 / s2).subs(sub)
    plus = (p1 / s1 + p2 / s2).subs(sub)
    lead_minus = sp.simplify(minus.subs(t, 0).doit())
    if sp.simplify(lead_minus - 2 * Phi(2 * R, R ** 2, r) / R) != 0:
        raise AssertionError(f"(A) psi_1/r1 - psi_2/r2 at t = 0: {lead_minus}")
    print("(A) psi_1/r1 - psi_2/r2 -> 2 Phi(2R, R^2, r)/R at r1 = r2: OK")
    lead_plus = sp.simplify(plus.subs(t, 0).doit())
    if lead_plus != 0:
        raise AssertionError(f"(A) psi_1/r1 + psi_2/r2 at t = 0: {lead_plus}")
    slope = sp.simplify(sp.diff(plus, t).subs(t, 0).doit())
    print("(A) psi_1/r1 + psi_2/r2 = 0 at r1 = r2: OK; its slope in t is not zero:", slope != 0)
    # psi is antisymmetric, so it vanishes at r1 = r2 for every r
    if sp.simplify(psi.subs({s1: R, s2: R})) != 0:
        raise AssertionError("(A) psi does not vanish at r1 = r2")
    return lead_minus, lead_plus


def check_B():
    x, y, z = sp.symbols("x y z", real=True)
    rr = sp.sqrt(x ** 2 + y ** 2 + z ** 2)

    def lap(e):
        return sp.diff(e, x, 2) + sp.diff(e, y, 2) + sp.diff(e, z, 2)

    zhat = z / rr
    if sp.simplify(-lap(zhat) - 2 * zhat / rr ** 2) != 0:
        raise AssertionError("(B) -lap(z/r) is not 2 (z/r)/r^2")
    print("(B) -lap(z/r) = 2 (z/r)/r^2: OK")
    f = sp.Function("f")
    lhs = -lap(f(rr) * zhat)
    u = sp.Symbol("u", positive=True)
    rhs = -(sp.diff(f(u), u, 2) + 2 * sp.diff(f(u), u) / u - 2 * f(u) / u ** 2) * zhat
    delta = sp.simplify((lhs - rhs.subs(u, rr)).doit())
    if delta != 0:
        raise AssertionError(f"(B) P-wave Laplacian: {delta}")
    print("(B) -lap(f(r) z/r) = -(f'' + 2f'/r - 2f/r^2) z/r: OK")
    return True


def main():
    check_A()
    check_B()


if __name__ == "__main__":
    main()
