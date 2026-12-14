"""H2 run 4: S_HR = <H_R' (E0 - H0)'^-1 H_R> from closed-form one-electron Dalgarno-Lewis functions (exploratory, D-003).

Why. Run 3 (s_hr_lo.py) computed the leading value S0 in the exact rational channel basis; it converges only like
1/n because h' psi0 and h_R psi0 behave like 1/r^2 at the nucleus, so R0 of them behaves like ln r, which the basis
r^i e^(-g r) cannot represent. Here the singular part is handled exactly.

Idea (Z-scaled units, lambda = 1/Z; NOTES.md section 4d). At leading order psi0 = A[u(1) v(2)] with hydrogenic u = 1s,
v = 2s or 2p, H0 = h(1) + h(2) is separable, and both operators act on psi0 as sums of ONE-BODY operators:
  h'  = -2 sum_a r_a^-2 d/dr_a                       (H_R' = -2 Z sum_a r_a.grad_a / r_a^3, YPP23 lines 323-336)
  h_R0 [u(1) v(2)] = [o_u(1) + o_v(2)] u(1) v(2),  o_x = -(1/2)(eps_x + 1/r)^2 - (1/4) r^-2 d/dr,
because (1/4) lap_1 lap_2 u v = (eps_u + 1/r1)(eps_v + 1/r2) u v and -(1/2)(a + b)^2 + a b = -(a^2 + b^2)/2 with
a = eps_u + 1/r1, b = eps_v + 1/r2, eps_u + eps_v = E0 (the leading-order H_R of s_hr_lo.py, run 3).
Then R0 [O psi0] = A[w_u(1) v(2) + u(1) w_v(2)] exactly, with the one-electron DL function
  w_x = (eps_x - h)'^-1 (O_x - <O_x>) x,   <x|w_x> = 0,
because (E0 - H0)[w_u(1) v(2)] = [(eps_u - h) w_u](1) v(2), the result is orthogonal to psi0, and 1s2s 3S and
1s2p 3P are the only states at E0 in their symmetry (not degenerate). The w_x are found in closed form by an ansatz
e^(-g r)[P(r) + ln r Q(r)] whose coefficients solve the radial equation exactly (SymPy, rational arithmetic); the
residual of the ODE is checked to be identically zero and <x|w_x> = 0 is imposed exactly.

Leading order: S0 = <h' psi0 | chi_R> / <psi0|psi0>, chi_R = R0 h_R0 psi0: one-electron radial integrals
int r^n (ln r)^k e^(-g r) dr in closed form (digamma at integers), so S0 is EXACT (SymPy).
Check: YPP23 Table 2's c0^(7,1) (analytic in YPP23, eq:27) needs S0 = 3.630381 (2^3S) and 2.973959 (2^3P centroid);
s_hr_lo.py's basis values extrapolate to 3.63016 and 2.97403.

First order (S1, the 1/Z coefficient): see s_hr_first_order.py (uses the functions defined here).
"""

import argparse
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

r = sp.Symbol("r", positive=True)
LN = sp.Symbol("LN")  # stands for ln r

# unnormalized radial orbitals as dicts {(n, k, g): c} meaning c r^n (ln r)^k e^(-g r); same as pair_function.py:
# 1s: e^-r; 2s: (1 - r/2) e^(-r/2); 2p: r e^(-r/2) (Y_1m on that electron).
ORB = {
    "1s": ({(0, 0, sp.Integer(1)): sp.Integer(1)}, 0, sp.Rational(-1, 2)),
    "2s": ({(0, 0, sp.Rational(1, 2)): sp.Integer(1), (1, 0, sp.Rational(1, 2)): sp.Rational(-1, 2)}, 0, sp.Rational(-1, 8)),
    "2p": ({(1, 0, sp.Rational(1, 2)): sp.Integer(1)}, 1, sp.Rational(-1, 8)),
}


# ------------------------------------------------------------------ term-dict algebra (one electron)
def add(*fs):
    out = {}
    for f in fs:
        for key, c in f.items():
            out[key] = out.get(key, 0) + c
    return {k_: sp.nsimplify(c) for k_, c in out.items() if sp.simplify(c) != 0}


def scale(f, a):
    return {k_: a * c for k_, c in f.items()}


def mul_pow(f, p):
    """r^p f."""
    return {(n + p, k, g): c for (n, k, g), c in f.items()}


def deriv(f):
    """d/dr of sum c r^n (ln r)^k e^(-g r)."""
    out = {}
    for (n, k, g), c in f.items():
        for key, cc in (((n - 1, k, g), c * n), ((n, k, g), -c * g), ((n - 1, k - 1, g), c * k)):
            if cc != 0 and key[1] >= 0:
                out[key] = out.get(key, 0) + cc
    return {k_: c for k_, c in out.items() if c != 0}


def h_radial(f, l):
    """h_l f = -(1/2)(f'' + (2/r) f') + l(l+1)/(2 r^2) f - f/r."""
    d1 = deriv(f)
    d2 = deriv(d1)
    return add(scale(d2, sp.Rational(-1, 2)), scale(mul_pow(d1, -1), -1),
               scale(mul_pow(f, -2), sp.Rational(l * (l + 1), 2)), scale(mul_pow(f, -1), -1))


def op_hprime(f):
    """h' per electron: -2 r^-2 d/dr."""
    return scale(mul_pow(deriv(f), -2), -2)


def op_o(f, eps):
    """o_x = -(1/2)(eps + 1/r)^2 - (1/4) r^-2 d/dr (eps = the orbital energy of the electron's orbital)."""
    sq = add(scale(f, eps * eps), scale(mul_pow(f, -1), 2 * eps), mul_pow(f, -2))
    return add(scale(sq, sp.Rational(-1, 2)), scale(mul_pow(deriv(f), -2), sp.Rational(-1, 4)))


def mult(f, g_):
    out = {}
    for (n1, k1, g1), c1 in f.items():
        for (n2, k2, g2), c2 in g_.items():
            key = (n1 + n2, k1 + k2, g1 + g2)
            out[key] = out.get(key, 0) + c1 * c2
    return {k_: c for k_, c in out.items() if c != 0}


def integral_term(n, k, g):
    """int_0^inf r^n (ln r)^k e^(-g r) dr, exact (n > -1 integer): Gamma(n+1)/g^(n+1) times
    1, [psi(n+1) - ln g], [(psi(n+1) - ln g)^2 + psi'(n+1)] for k = 0, 1, 2."""
    if n < 0:
        raise ValueError(f"divergent radial integral r^{n} (ln r)^{k}")
    base = sp.factorial(n) / g ** (n + 1)
    if k == 0:
        return base
    ps = sp.harmonic(n) - sp.EulerGamma - sp.log(g)
    if k == 1:
        return base * ps
    if k == 2:
        return base * (ps**2 + sp.pi**2 / 6 - sp.harmonic(n, 2))
    raise ValueError(k)


def radial_int(f):
    """int_0^inf f(r) dr for a term dict (the r^2 of the measure must already be included)."""
    return sp.expand(sum((c * integral_term(n, k, g) for (n, k, g), c in f.items()), sp.Integer(0)))


def braket(f, g_, extra=2):
    """int f g r^extra dr (default the r^2 measure)."""
    return radial_int(mul_pow(mult(f, g_), extra))


# ------------------------------------------------------------------ Dalgarno-Lewis functions in closed form
def solve_dl(orb, source_op, kmax=6):
    """w with (eps - h_l) w = (O - <O>) x, <x|w> = 0, exactly, by an ansatz e^(-g r)[P(r) + ln r Q(r)].

    source_op(f) applies O to a term dict. Returns (w, <O>_x) with w a term dict. The ODE residual is checked to
    vanish identically.
    """
    x, l, eps = ORB[orb]
    g = list(x.keys())[0][2]
    nx = braket(x, x)
    ox = source_op(x)
    mean = sp.nsimplify(braket(x, ox) / nx)
    src = add(ox, scale(x, -mean))
    a = sp.symbols(f"a0:{kmax + 1}")
    b = sp.symbols(f"b0:{kmax + 1}")
    w = {}
    for i in range(kmax + 1):
        w[(i, 0, g)] = a[i]
        w[(i, 1, g)] = b[i]
    lhs = add(scale(w, eps), scale(h_radial(w, l), -1))
    res = add(lhs, scale(src, -1))
    eqs = [c for c in res.values()]
    sol = sp.solve(eqs, list(a) + list(b), dict=True)
    if len(sol) != 1:
        raise RuntimeError(f"DL ansatz failed for {orb}: {len(sol)} solutions")
    sol = sol[0]
    w = {key: sp.nsimplify(sp.sympify(c).subs(sol)) for key, c in w.items()}
    free = set().union(*[sp.sympify(c).free_symbols for c in w.values()])
    # remaining freedom: multiples of the regular homogeneous solution x itself; other free symbols set to 0
    # the only homogeneous solution inside the ansatz is x itself (the irregular one grows like e^(+g r)), so at
    # most one coefficient stays free; it is fixed by <x|w> = 0 below
    assert len(free) <= 1, free
    t = sp.Symbol("t")
    if free:
        (s_,) = free
        w = {key: sp.sympify(c).subs(s_, t) for key, c in w.items()}
    w = {key: c for key, c in w.items() if c != 0}
    # impose orthogonality <x|w> = 0
    ov = braket(x, w)
    if ov.has(t):
        tval = sp.solve(sp.Eq(ov, 0), t)[0]
        w = {key: sp.nsimplify(sp.expand(sp.sympify(c).subs(t, tval))) for key, c in w.items()}
    w = {key: c for key, c in w.items() if c != 0}
    # checks: exact residual and orthogonality
    lhs = add(scale(w, eps), scale(h_radial(w, l), -1))
    res = add(lhs, scale(src, -1))
    assert all(sp.simplify(c) == 0 for c in res.values()), ("ODE residual", res)
    assert sp.simplify(braket(x, w)) == 0
    return w, mean


def dl_functions(state):
    """The four DL functions of the state: w'_x for h' and w^R_x for o_x, x = 1s and 2s (3S) or 2p (3P)."""
    v = "2s" if state == "3S" else "2p"
    out = {}
    for orb in ("1s", v):
        eps = ORB[orb][2]
        out[("hp", orb)] = solve_dl(orb, op_hprime)
        out[("hr", orb)] = solve_dl(orb, lambda f, e=eps: op_o(f, e))
    return out


def s0_exact(state, dl=None):
    """S0 = <h' psi0|chi_R>/<psi0|psi0>, exact, from the DL functions (formula in the module docstring).

    For psi0 = A[u v] (antisymmetrizer with <A[ab]|A[cd]> = <a|c><b|d> - <a|d><b|c>):
    S0 N0 = <h'u|w_u><v|v> + <u|u><h'v|w_v> - <h'u|v><v|w_u> - <h'v|u><u|w_v>,  N0 = <u|u><v|v>
    (terms with <u|w_u> = <v|w_v> = <u|v> = 0 dropped; the angular parts give 1, and the exchange terms vanish for
    3P because u and v have different l).
    """
    dl = dl or dl_functions(state)
    v = "2s" if state == "3S" else "2p"
    u_, vv = ORB["1s"][0], ORB[v][0]
    wu, wv = dl[("hr", "1s")][0], dl[("hr", v)][0]
    hu, hv = op_hprime(u_), op_hprime(vv)
    nu, nv = braket(u_, u_), braket(vv, vv)
    tot = braket(hu, wu) * nv + nu * braket(hv, wv)
    if state == "3S":
        tot -= braket(hu, vv) * braket(vv, wu) + braket(hv, u_) * braket(u_, wv)
    return sp.expand(sp.expand_log(tot / (nu * nv), force=True)), dl


TARGET_S0 = {"3S": 3.630381, "3P": 2.973959}  # implied by YPP23 Table 2 c0^(7,1) (s_hr_lo.py output, run 3)


def show(f):
    return " + ".join(f"({sp.nsimplify(c)}) r^{n}" + (f" ln^{k} r" if k else "") + f" e^(-{g} r)"
                      for (n, k, g), c in sorted(f.items(), key=lambda t: (t[0][2], t[0][1], t[0][0])))


def main():
    ap = argparse.ArgumentParser()
    ap.parse_args()
    print("H2 run 4: S_HR from closed-form one-electron Dalgarno-Lewis functions. Exploratory (D-003).")
    for state in ("3S", "3P"):
        s0, dl = s0_exact(state)
        print(f"== {state} ==")
        for key, (w, mean) in dl.items():
            print(f"  DL {key}: <O>_x = {mean}; w = {show(w)}")
        print(f"  S0 (exact) = {s0} = {sp.N(s0, 15)}")
        print(f"  target from YPP23 Table 2 c0^(7,1): {TARGET_S0[state]} (difference {float(s0) - TARGET_S0[state]:.2e})")


if __name__ == "__main__":
    main()
