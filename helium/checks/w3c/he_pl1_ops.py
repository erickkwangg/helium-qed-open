"""W3c run 22: groundwork for E_L1 of helium 2³S (YPP18, arXiv:1808.00806v3, e-print file bethe_rel_v4.tex): the
operator identities behind its regularized forms, the value of P_L1 at k = 0, and B1, C1 on psi. Blind to the lead;
no integral over k, no value of E_L1.

YPP18's definitions (source lines 205 to 249, `eqL12`, `H4`, `eq:PL1`, `eqL1`; atomic units, r = r1 - r2, Z = 2):
    P_L1(k) = 2 <H4 (E - H)'^-1 P G P> + <P G [H4 - <H4>] G P>,   G = (E - H - k)^-1,   P = p1 + p2,
    H4 = -(p1^4 + p2^4)/8 + (Z pi/2)[d3(r1) + d3(r2)] + pi d3(r) - (1/2) p1^i B^ij p2^j,  B^ij = d^ij/r + r^i r^j/r^3.
Its regularized forms (source lines 352 to 404, `eq:HA`, P_pwf and P_ver), with V = -Z/r1 - Z/r2 + 1/r:
    (A) H4 phi = H_A phi + {H - E, Q} phi  for H phi = E phi,   Q = -(1/4)(Z/r1 + Z/r2 - 2/r),
        H_A = -(1/2)(E - V)^2 + (1/4) lap1 lap2 - (Z/4)(r1/r1^3).grad1 - (Z/4)(r2/r2^3).grad2 - (1/2) p1 B p2;
    (B) H4 = H_B + {H - E, Q_B} - (1/2)(H - E)^2  (an operator identity),   Q_B = -E/2 + Q,
        H_B = -(1/2)(E - V)(E - 1/r) + (1/4) lap1 lap2 - (Z/4) p1 (1/r1 + 1/r2) p1 - (Z/4) p2 (1/r1 + 1/r2) p2
              - (1/2) p1 B p2.

What this file checks, in SymPy on a generic function f of the six Cartesian coordinates (no eigenstate assumed):
  * check_A: the classical part (away from r1 = 0, r2 = 0, r = 0) of H4 f - {H - E, Q} f - H_A f equals
    (1/4)(lap1 + lap2) g - (1/2)(E - V) g - 2 Q g with g = (H - E) f, so it vanishes on an eigenstate;
  * check_B: the classical part of H4 f + (1/2)(H - E)^2 f - {H - E, Q_B} f - H_B f is zero for every f;
  * the delta-function parts of both (delta_parts): delta functions come only from lap_a acting on 1/r1, 1/r2,
    1/r (lap1 1/r1 = -4 pi d3(r1), lap1 1/r = lap2 1/r = -4 pi d3(r)), through the term -(1/4)(lap V) f of p^4
    (lap (lap f) with lap f = -2 (E - V) f - 2 g) or of (1/2)(H - E)^2, and the term -(1/2)(lap Q) f of
    {H - E, Q}. Both identities leave + pi d3(r) f: zero on triplet states (psi and the 3P^o states vanish at
    r1 = r2), which are the states YPP18 treats; for singlet states the forms would need a different Q;
  * check_k0: the double commutator [R^a, [R^a, H4]] f = -(5/2)(lap1 + lap2) f + (4/r) f, R = r1 + r2 (the delta
    terms commute with R).
The Breit term -(1/2) p1 B p2 is the same on both sides of (A) and (B) and is left out of those two checks; it
enters check_k0 as (1/2) d1^i (B^ij d2^j f).

Each identity is checked as follows: the residual is expanded, collected by the derivatives of f, and every
coefficient is evaluated at three random points at 50 digits (the coefficients are algebraic in the coordinates,
so this is a check, not a proof; a wrong sign or factor anywhere gives coefficients of order 1).

P_L1 at k = 0 (derivation; the double commutator itself is check_k0). P_L1(k) is the first-order change of
F(lambda) = <psi_l| P G_l P |psi_l> under H -> H + lambda H4. Write P = p_l - lambda dj with p_l = i[H_l, R] and
dj = i[H4, R] (YPP18's delta j). Then G_l p_l psi_l = -i R psi_l (R psi is 3P^o, orthogonal to psi), so
<p_l G_l p_l> = Re <[H_l, R^a] R^a> = (1/2) <[R^a, [R^a, H_l]]>, whose first-order part is (1/2)<[R^a,[R^a,H4]]>,
and the cross terms give -2 Re <dj^a (-i R^a)> = -<[R^a, [R^a, H4]]>. So
    P_L1(0) = -(1/2) <[R^a, [R^a, H4]]> = -(5/4) <p1^2 + p2^2> - 2 <1/r>.
For one electron this is run 3's -5 Z^2/4 (NOTES.md section 9), confirmed there by the rows to 7e-11. On the
variational psi, <p1^2 + p2^2> = 2 (E - <V>) exactly (psi is an eigenvector of the basis H), and the k = 0 rows of
a 3P^o basis that holds R psi (R3c's po.py, both orders) give this value up to psi's residual. It is a guard for the
rows of any later rule, which must use both regularized forms (they equal eqL12's two terms only together:
P_pwf + P_ver = P_L1).

B1 and C1 (appendix A, source lines 702 to 718): B1 = sqrt2 Z^2 <pi [d3(r1) + d3(r2)]>, C1 = Z^3 <pi [d3(r1) +
d3(r2)]>; with d0 = <4 pi d3(r1)> (he_d2.py), <pi [d3(r1) + d3(r2)]> = d0/2.

Run:  python helium/checks/w3c/he_pl1_ops.py checks                (the SymPy checks; about a minute)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_ops.py psi 3 4 5 6 7   (P_L1(0), B1, C1 on psi; estimates)
"""
import os
import random
import sys
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))

x1, y1, z1, x2, y2, z2 = X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
Zs, Es = sp.symbols("Z E", real=True)
f = sp.Function("f")(*X)
R1 = sp.sqrt(x1 ** 2 + y1 ** 2 + z1 ** 2)
R2 = sp.sqrt(x2 ** 2 + y2 ** 2 + z2 ** 2)
R12 = sp.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)
E1, E2 = (x1, y1, z1), (x2, y2, z2)

# the singular functions as placeholders, for the delta bookkeeping
u1, u2, u12 = sp.symbols("u1 u2 u12")         # 1/r1, 1/r2, 1/r
V_sym = -Zs * u1 - Zs * u2 + u12
Q_sym = -sp.Rational(1, 4) * (Zs * u1 + Zs * u2 - 2 * u12)
REAL = {u1: 1 / R1, u2: 1 / R2, u12: 1 / R12}
V = V_sym.subs(REAL)
Q = Q_sym.subs(REAL)
QB = -Es / 2 + Q


def lap(h, e):
    return sum(sp.diff(h, c, 2) for c in e)


def lap12(h):
    return lap(h, E1) + lap(h, E2)


def HmE(h):
    """(H - E) h, H = -(lap1 + lap2)/2 + V."""
    return -lap12(h) / 2 + (V - Es) * h


def anti(W, h):
    """{H - E, W} h for a multiplicative W."""
    return HmE(W * h) + W * HmE(h)


def p4(h):
    """(p1^4 + p2^4) h = (lap1^2 + lap2^2) h."""
    return lap(lap(h, E1), E1) + lap(lap(h, E2), E2)


def r_dot_grad_over_r3(h, e, r):
    return sum(c * sp.diff(h, c) for c in e) / r ** 3


def pWp(W, h, e):
    """p_a W p_a h = -div_a (W grad_a h)."""
    return -sum(sp.diff(W * sp.diff(h, c), c) for c in e)


def H4_classical(h):
    """the classical part of H4 h without the Breit term (delta terms in delta_parts)."""
    return -p4(h) / 8


def HA(h, cz=sp.Rational(1, 4)):
    """YPP18's H_A without the Breit term (cz = 1/4 as printed; other values are controls)."""
    return (-(Es - V) ** 2 / 2 * h + lap(lap(h, E2), E1) / 4
            - Zs * cz * r_dot_grad_over_r3(h, E1, R1) - Zs * cz * r_dot_grad_over_r3(h, E2, R2))


def HB(h, ce=1):
    """YPP18's H_B without the Breit term (ce = 1 as printed; other values are controls)."""
    W = 1 / R1 + 1 / R2
    return (-(Es - V) * (Es - ce / R12) / 2 * h + lap(lap(h, E2), E1) / 4
            - Zs / 4 * pWp(W, h, E1) - Zs / 4 * pWp(W, h, E2))


def breit(h):
    """-(1/2) p1^i B^ij p2^j h = +(1/2) d1^i (B^ij d2^j h)."""
    rv = (x1 - x2, y1 - y2, z1 - z2)
    out = 0
    for i in range(3):
        for j in range(3):
            Bij = (1 if i == j else 0) / R12 + rv[i] * rv[j] / R12 ** 3
            out += sp.diff(Bij * sp.diff(h, E2[j]), E1[i])
    return out / 2


def residual_A(cz=sp.Rational(1, 4)):
    g = HmE(f)
    expected = lap12(g) / 4 - (Es - V) * g / 2 - 2 * Q * g
    return H4_classical(f) - anti(Q, f) - HA(f, cz) - expected


def residual_B(ce=1):
    return H4_classical(f) + HmE(HmE(f)) / 2 - anti(QB, f) - HB(f, ce)


def residual_k0(c5=sp.Rational(5, 2), c4=4):
    Ra = [E1[a] + E2[a] for a in range(3)]

    def O(h):
        return H4_classical(h) + breit(h)
    dc = 0
    for a in range(3):
        dc += Ra[a] ** 2 * O(f) - 2 * Ra[a] * O(Ra[a] * f) + O(Ra[a] ** 2 * f)
    return dc - (-c5 * lap12(f) + c4 / R12 * f)


def max_coefficient(expr, npts=3, seed=22, dps=50):
    """Collect expr by f and its derivatives; the largest |coefficient| over npts random points (and the number of
    distinct derivatives)."""
    expr = sp.expand(expr)
    ders = sorted(expr.atoms(sp.Derivative), key=sp.default_sort_key) + [f]
    syms = sp.symbols(f"d0:{len(ders)}")
    expr = expr.subs(dict(zip(ders, syms)), simultaneous=True)
    if expr == 0:
        return sp.Integer(0), len(ders)                  # zero already after expansion
    poly = sp.Poly(expr, *syms)
    rng = random.Random(seed)
    worst = 0
    for _ in range(npts):
        pt = {c: sp.Rational(rng.randint(-900, 900), 397) for c in X}
        pt[Zs] = sp.Rational(rng.randint(10, 40), 7)
        pt[Es] = sp.Rational(-rng.randint(10, 40), 9)
        for mon, coef in poly.terms():
            if coef == 0:
                continue                                 # the zero polynomial
            if sum(mon) != 1:
                raise ValueError("residual is not linear in f")
            val = abs(sp.N(coef.subs(pt), dps))
            worst = max(worst, val)
    return worst, len(ders)


def delta_parts():
    """Coefficients of pi d3(r1), pi d3(r2), pi d3(r) times f in the two identities (rules in the docstring)."""
    def lap_delta(W):
        """lap W for W linear in 1/r1, 1/r2, 1/r: its delta content, in units of pi d3(.)."""
        W = sp.expand(W)
        return sp.Matrix([-4 * W.coeff(u1), -4 * W.coeff(u2), -8 * W.coeff(u12)])
    explicit = sp.Matrix([Zs / 2, Zs / 2, 1])           # H4's own delta terms
    p4_part = -lap_delta(V_sym) / 4                     # from -(1/8) lap(lap f) with lap f = -2 (E - V) f - 2 g
    q_part = -lap_delta(Q_sym) / 2                      # {H - E, Q} f contains -(1/2)(lap Q) f
    half_sq = -lap_delta(V_sym) / 4                     # (1/2)(H - E)^2 f contains -(1/4)(lap V) f
    A = sp.simplify(explicit + p4_part - q_part)        # H4 f - {H - E, Q} f - H_A f (H_A has no delta)
    B = sp.simplify(explicit + half_sq - q_part)        # H4 f + (1/2)(H - E)^2 f - {H - E, Q_B} f - H_B f
    return A, B


CONTROLS = {"A": ("H_A with -(Z/2) for -(Z/4) on r_a.grad_a / r_a^3", lambda: residual_A(sp.Rational(1, 2))),
            "B": ("H_B with (E - 2/r) for (E - 1/r)", lambda: residual_B(2)),
            "k0": ("[R,[R,H4]] with -2 lap for -(5/2) lap", lambda: residual_k0(c5=2)),
            "k0b": ("[R,[R,H4]] with 3/r for 4/r", lambda: residual_k0(c4=3))}


def run_checks(controls=True):
    out = {}
    for name, fn in (("A", residual_A), ("B", residual_B), ("k0", residual_k0)):
        t0 = time.time()
        worst, nd = max_coefficient(fn())
        out[name] = (worst, nd, time.time() - t0)
    out["delta"] = delta_parts()
    if controls:
        for name, (what, fn) in CONTROLS.items():
            worst, nd = max_coefficient(fn())
            out["control_" + name] = (worst, nd, what)
    return out


# ---------------------------------------------------------------------------------------------------------------
# on psi

def on_psi(omega_psi):
    """E, <1/r1>, <1/r>, <p1^2 + p2^2> = 2 (E - <V>), P_L1(0), d0, B1, C1 on the variational psi (mpf)."""
    sys.path.insert(0, HERE)
    import mpmath as mp
    import he_d2 as D
    from pe import mono
    P = D.P
    mp.mp.dps = P.DPS
    t0 = time.time()
    basis, xs, E = P.solve_psi(omega_psi)
    psi, _, _, _ = P.psi_functions(basis, xs)
    psi2 = D.fprod(psi, psi)
    norm = D.integrate(psi2)
    r1m1 = D.integrate(P.fmulmono(psi2, mono(-1, 0, 0))) / norm
    rm1 = D.integrate(P.fmulmono(psi2, mono(0, 0, -1))) / norm
    d0, _, _ = D.delta_terms(basis, xs, norm)
    Zv = D.Z
    Vav = -2 * Zv * r1m1 + rm1
    p2 = 2 * (E - Vav)
    out = {"omega_psi": omega_psi, "N_psi": len(basis), "E": E, "r1m1": r1m1, "rm1": rm1,
           "p2": p2, "virial": -p2 / (2 * E), "PL1_0": -mp.mpf(5) / 4 * p2 - 2 * rm1,
           "PL1_0_p4": -mp.mpf(5) / 4 * p2, "PL1_0_breit": -2 * rm1,
           "d0": d0, "B1": mp.sqrt(2) * Zv ** 2 * d0 / 2, "C1": mp.mpf(Zv) ** 3 * d0 / 2,
           "seconds": round(time.time() - t0, 1)}
    return out


def main(argv):
    if argv and argv[0] == "checks":
        res = run_checks()
        for name in ("A", "B", "k0"):
            w, nd, s = res[name]
            if w == 0 and nd == 1:
                print(f"identity {name:2s}: the residual is exactly zero after expansion ({s:.0f} s)")
            else:
                print(f"identity {name:2s}: largest coefficient {sp.N(w, 3)} over {nd} derivatives of f, 3 points")
        A, B = res["delta"]
        print(f"delta parts (pi d3(r1), pi d3(r2), pi d3(r)) times f:  (A) {list(A)}   (B) {list(B)}")
        for name in CONTROLS:
            w, nd, what = res["control_" + name]
            print(f"control {name:3s} ({what}): largest coefficient {sp.N(w, 4)} over {nd} derivatives of f")
        return
    if argv and argv[0] == "psi":
        import mpmath as mp
        for om in [int(a) for a in argv[1:]]:
            o = on_psi(om)
            print(f"omega_psi {om}  N_psi {o['N_psi']}  ({o['seconds']} s)")
            for k in ("E", "r1m1", "rm1", "p2", "virial", "PL1_0_p4", "PL1_0_breit", "PL1_0", "d0", "B1", "C1"):
                print(f"  {k:12s} {mp.nstr(o[k], 15)}")
        return
    print(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
