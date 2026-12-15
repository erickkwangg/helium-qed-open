#!/usr/bin/env python3
"""RV3 item 3: the spin-dependent part of the helium 1snd (D-state) theory,
recomputed in a long-range ("frozen 1s core + hydrogenic nd electron") model.

Purpose.  Y20 (arXiv:2006.05115v2) and W19 (arXiv:1904.02015v2) are the only
source of the nonradiative m alpha^6 correction of the D states.  The interval
3^1D_2 - 3^3D_1 is off by 0.14 MHz against the data, and Morton-Wu-Drake 2006,
which lacks that correction, fits better.  This script checks the *spin
dependence* of that correction, and the lower orders around it, with code that
shares nothing with Y20: no two-electron wave function, no Breit-Pauli m alpha^6
operators.  It uses

  * the 1s core as a point "nucleus" of charge Z-1 = 1 carrying a spin-1/2
    magnetic moment (an electron's), with the bound-electron g factor
    g = 2 (1 - (Z alpha)^2/3)  (Breit 1928);
  * the outer electron as a Dirac electron in the Coulomb field of charge 1:
    exact Dirac-Coulomb radial functions (checked against the radial
    equations), the Dirac energies, and the relativistic magnetic-dipole
    ("hyperfine-like") radial integrals, diagonal and off-diagonal in j;
  * second-order sums over n' != n of the magnetic coupling to the core spin,
    in closed form (Dalgarno-Lewis, exact rational arithmetic).

The model has no adjustable parameter and takes nothing from Y20 or W19 except
the numbers it is compared with (and, for the mixing term only, the published
diagonal energies).

All numbers are ESTIMATES: the model is the leading term of the long-range
expansion.  Not included: exchange and every other effect of the outer
electron's presence inside the core (these scale like its density at the core),
magnetic terms of order alpha^4/R^4, and corrections of relative order
<r1^2>/R^2.  Their sizes are judged from the residuals at n = 3..6, printed in
section 4.  The exact ingredients are marked "exact" below.

Units: energies in m alpha^4 (= alpha^2 hartree) and m alpha^6; conversion
factors to MHz are computed from the constants Y20 prints.

Usage:  python reviews/RV3/rv3_spin_structure.py      (about one minute)
Output: rv3_spin_structure_output.txt, rv3_spin_structure.json
"""
import json
import math
import pathlib
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp
from sympy.physics.wigner import wigner_3j

HERE = pathlib.Path(__file__).resolve().parent
mp.mp.dps = 40

# ----------------------------------------------------------------------------
# constants (as printed in Y20, caption of tab:energy) and published numbers
# ----------------------------------------------------------------------------
RINF_C = mp.mpf("3289841960.2508")        # MHz
ALPHA = 1 / mp.mpf("137.035999084")
MA4 = 2 * RINF_C * ALPHA**2               # m alpha^4 in MHz  (alpha^2 hartree)
MA6 = 2 * RINF_C * ALPHA**4               # m alpha^6 in MHz
A_E = ALPHA / (2 * mp.pi) - mp.mpf("0.328478965579") * (ALPHA / mp.pi) ** 2
Z = 2

# W19 tab:energy (3D), Y20 tab:energy (4D-6D): level-energy contributions, MHz
# order of states: 1D2, 3D1, 3D2, 3D3
PUB = {
    3: {"E20": ["-365966841.606", "-366069330.717", "-366069330.717", "-366069330.717"],
        "E21": ["49946.656", "50208.515", "50208.515", "50208.515"],
        "E22": ["-13.886", "-13.652", "-13.652", "-13.652"],
        "E40": ["-851.144", "259.290", "-1039.409", "-1141.056"],
        "E41": ["0.154", "-0.465", "0.081", "0.143"],
        "E50": ["-13.962", "-15.707", "-17.705", "-16.413"],
        "E51": ["-0.004", "0.003", "0.004", "0.004"],
        "EMIX": "24.967"},
    4: {"E20": ["-205811500.938", "-205870726.799", "-205870726.799", "-205870726.799"],
        "E21": ["28098.869", "28250.067", "28250.067", "28250.067"],
        "E22": ["-7.810", "-7.677", "-7.677", "-7.677"],
        "E40": ["-527.343", "-55.787", "-602.728", "-647.005"],
        "E41": ["0.108", "-0.179", "0.053", "0.083"],
        "E50": ["-6.289", "-7.426", "-8.266", "-7.722"],
        "E51": ["-0.002", "0.002", "0.003", "0.002"],
        "EMIX": "7.684"},
    5: {"E20": ["-131697875.337", "-131732032.364", "-131732032.364", "-131732032.364"],
        "E21": ["17990.063", "18077.238", "18077.238", "18077.238"],
        "E22": ["-4.992", "-4.916", "-4.916", "-4.916"],
        "E40": ["-321.862", "-79.757", "-359.518", "-382.521"],
        "E41": ["0.068", "-0.085", "0.034", "0.050"],
        "E50": ["-3.314", "-3.989", "-4.418", "-4.140"],
        "E51": ["-0.001", "0.001", "0.001", "0.001"],
        "EMIX": "3.490"},
    6: {"E20": ["-91445943.507", "-91466919.734", "-91466919.734", "-91466919.734"],
        "E21": ["12497.472", "12551.001", "12551.001", "12551.001"],
        "E22": ["-3.463", "-3.416", "-3.416", "-3.416"],
        "E40": ["-206.310", "-66.005", "-227.805", "-241.222"],
        "E41": ["0.044", "-0.046", "0.023", "0.032"],
        "E50": ["-1.947", "-2.366", "-2.614", "-2.454"],
        "E51": ["-0.001", "0.001", "0.001", "0.001"],
        "EMIX": "1.902"},
}
# Y20 tab:ma6: nonradiative m alpha^6, units 1e-3 m alpha^6 (1D, 3D1, 3D2, 3D3), with printed u
NRAD = {3: (["18.3532", "14.2110", "19.1548", "22.5100"], ["0.0008", "0.0040", "0.0012", "0.0042"]),
        4: (["7.6737", "6.2152", "8.1596", "9.5068"], ["0.0012", "0.0050", "0.0017", "0.0033"]),
        5: (["3.9135", "3.2304", "4.1985", "4.8699"], ["0.0063", "0.0064", "0.0023", "0.0040"]),
        6: (["2.2606", "1.8855", "2.4381", "2.8206"], ["0.0043", "0.0080", "0.0050", "0.0043"])}
STATES = ["1D2", "3D1", "3D2", "3D3"]

out_lines = []


def out(s=""):
    out_lines.append(s)
    print(s)


# ----------------------------------------------------------------------------
# 1. spin-angular algebra in the product basis |l m> |m_s1> |m_s2>  (exact 3j)
# ----------------------------------------------------------------------------
def ang_mom(l):
    dim = 2 * l + 1
    ms = [l - i for i in range(dim)]
    Lz = np.diag(ms).astype(complex)
    Lp = np.zeros((dim, dim), complex)
    for i, m in enumerate(ms):
        if i > 0:
            Lp[i - 1, i] = np.sqrt(l * (l + 1) - m * (m + 1))
    Lm = Lp.conj().T
    return [(Lp + Lm) / 2, (Lp - Lm) / (2j), Lz]


def n_matrices(lp, l):
    """Cartesian components of the unit vector n between Y_{l' m'} and Y_{l m}."""
    ms_p = [lp - i for i in range(2 * lp + 1)]
    ms = [l - i for i in range(2 * l + 1)]
    Nq = {}
    for q in (-1, 0, 1):
        M = np.zeros((2 * lp + 1, 2 * l + 1), complex)
        for i, mp_ in enumerate(ms_p):
            for j, m in enumerate(ms):
                val = ((-1) ** mp_ * sp.sqrt((2 * lp + 1) * (2 * l + 1))
                       * wigner_3j(lp, 1, l, -mp_, q, m) * wigner_3j(lp, 1, l, 0, 0, 0))
                M[i, j] = complex(sp.N(val, 30))
        Nq[q] = M
    nx = (Nq[-1] - Nq[1]) / np.sqrt(2)
    ny = 1j * (Nq[-1] + Nq[1]) / np.sqrt(2)
    nz = Nq[0]
    return [nx, ny, nz]


def nn_matrices(lpp, l):
    """n_i n_j between Y_{l''} and Y_l, through both intermediate l' = l''+-1 that reach l."""
    res = [[np.zeros((2 * lpp + 1, 2 * l + 1), complex) for _ in range(3)] for _ in range(3)]
    for lmid in range(0, 8):
        if abs(lmid - l) != 1 or abs(lmid - lpp) != 1:
            continue
        A = n_matrices(lpp, lmid)
        B = n_matrices(lmid, l)
        for i in range(3):
            for j in range(3):
                res[i][j] = res[i][j] + A[i] @ B[j]
    return res


SIG = [np.array([[0, 1], [1, 0]], complex) / 2, np.array([[0, -1j], [1j, 0]], complex) / 2,
       np.array([[1, 0], [0, -1]], complex) / 2]
I2 = np.eye(2, dtype=complex)


def kron3(A, B, C):
    return np.kron(np.kron(A, B), C)


L_ORB = 2
Lmat = ang_mom(L_ORB)
I5 = np.eye(5, dtype=complex)
Lvec = [kron3(Lmat[i], I2, I2) for i in range(3)]
s1 = [kron3(I5, SIG[i], I2) for i in range(3)]
s2 = [kron3(I5, I2, SIG[i]) for i in range(3)]
Ls1 = sum(Lvec[i] @ s1[i] for i in range(3))
Ls2 = sum(Lvec[i] @ s2[i] for i in range(3))
s1s2 = sum(s1[i] @ s2[i] for i in range(3))


def tensor_T(lp):
    """T = s1.s2 - 3 (s1.n)(s2.n), as a map from the l=2 manifold to the l' manifold."""
    nn = nn_matrices(lp, L_ORB)
    dim_p = 2 * lp + 1
    T = np.zeros((dim_p * 4, 20), complex)
    if lp == L_ORB:
        T = T + s1s2
    for i in range(3):
        for j in range(3):
            T = T - 3 * kron3(nn[i][j], SIG[i], SIG[j])
    return T


T_dd = tensor_T(2)
T_sd = tensor_T(0)
T_gd = tensor_T(4)

# check against the equivalent-operator form inside l = 2
T_equiv = (2.0 / 7.0) * ((Ls1 @ Ls2 + Ls2 @ Ls1) / 2 - 2 * s1s2)
assert np.allclose(T_dd, T_equiv, atol=1e-12), "tensor operator check failed"

Svec = [s1[i] + s2[i] for i in range(3)]
Jvec = [Lvec[i] + Svec[i] for i in range(3)]
S2 = sum(S @ S for S in Svec)
J2 = sum(J @ J for J in Jvec)
I20 = np.eye(20, dtype=complex)
P_S = {0: I20 - S2 / 2, 1: S2 / 2}


def proj_J(Jval, Jset=(1, 2, 3)):
    P = I20.copy()
    for Jo in Jset:
        if Jo != Jval:
            P = P @ (J2 - Jo * (Jo + 1) * I20) / (Jval * (Jval + 1) - Jo * (Jo + 1))
    return P


PROJ = {"1D2": P_S[0], "3D1": P_S[1] @ proj_J(1), "3D2": P_S[1] @ proj_J(2), "3D3": P_S[1] @ proj_J(3)}
for name, P in PROJ.items():
    assert np.allclose(P @ P, P, atol=1e-10) and abs(np.trace(P).real - (2 * int(name[2]) + 1)) < 1e-9


def expect(op, state):
    P = PROJ[state]
    return (np.trace(P @ op).real) / np.trace(P).real


def centroid(vals):
    """Weighted mean of the three triplet values (3, 5, 7)."""
    return (3 * vals[1] + 5 * vals[2] + 7 * vals[3]) / 15


def fl(vals, nd=3):
    return "[" + ", ".join(f"{float(v):+.{nd}f}" for v in vals) + "]"


out("RV3 item 3: spin-dependent structure of the helium 1snd levels, long-range model")
out("=" * 78)
out("1. Spin-angular expectation values (exact algebra; floats)")
out(f"   {'state':5s} {'<L.s1>':>9s} {'<L.s2>':>9s} {'<T>':>9s}   T = s1.s2 - 3(s1.n)(s2.n)")
for st in STATES:
    out(f"   {st:5s} {expect(Ls1, st):9.5f} {expect(Ls2, st):9.5f} {expect(T_dd, st):9.5f}")
# singlet-triplet coupling of the antisymmetric spin-orbit operator L.(s2 - s1)
A_op = Ls2 - Ls1
mix2 = np.trace(PROJ["1D2"] @ A_op @ PROJ["3D2"] @ A_op).real / 5
out(f"   |<1D2| L.(s2-s1) |3D2>|^2 = {mix2:.6f}   (L(L+1) = 6)")

# ----------------------------------------------------------------------------
# 2. radial ingredients, hydrogenic nd with charge 1
# ----------------------------------------------------------------------------
def r3_nd(n, l=2):
    return Fraction(1, n**3) / (Fraction(l) * Fraction(2 * l + 1, 2) * (l + 1))


def r2_nd(n, l=2):
    return Fraction(1, n**3) / Fraction(2 * l + 1, 2)


# 2a. second-order radial sums, exact rational arithmetic (Dalgarno-Lewis in closed form)
def u_poly(n, l):
    """Exact coefficients {power: Fraction} of u_{nl}(r) exp(r/n), hydrogen Z = 1, unnormalised:
    r^{l+1} L_{n-l-1}^{(2l+1)}(2r/n)."""
    k = n - l - 1
    return {l + 1 + i: Fraction((-1) ** i * math.comb(k + 2 * l + 1, k - i), math.factorial(i)) * Fraction(2, n) ** i
            for i in range(k + 1)}


def integ(q, n):
    """int_0^inf r^q exp(-2r/n) dr, exact."""
    assert q >= 0
    return Fraction(math.factorial(q)) * Fraction(n, 2) ** (q + 1)


def harmonic(q):
    return sum((Fraction(1, i) for i in range(1, q + 1)), Fraction(0))


def bracket(f, g, n, shift=0):
    """int f(r) g(r) r^shift exp(-2r/n) dr for two coefficient dictionaries."""
    return sum((x * y * integ(i + j + shift, n) for i, x in f.items() for j, y in g.items()), Fraction(0))


def second_order(n, l, lp, power):
    """Exact  sum over m != (n, lp)  of  <n l| r^power |m lp>^2 / (E_n - E_m),  hydrogen Z = 1
    (all bound and continuum states m of angular momentum lp), as a Fraction.

    Solves (H_lp - E_n) psi = -(V - proj) u_nl with V = r^power, where proj removes the component of
    V u along the degenerate state w = u_{n lp} (if it exists), in the closed form
        psi = exp(-r/n) [ sum_k p_k r^k + b ln(r) w(r) ].
    Admissible powers: k >= 0 (k >= 1 for lp = 0), which excludes the irregular solution.
    Then E2 = <u|V|psi> - proj <w|psi>.  The integrals of the logarithmic term contain a transcendental
    constant times  b (<u|V|w> - proj <w|w>) = 0,  so the result is rational.
    """
    u = u_poly(n, l)
    N2 = bracket(u, u, n)
    have_w = n > lp
    w = u_poly(n, lp) if have_w else {}
    proj = bracket(u, w, n, power) / bracket(w, w, n) if have_w else Fraction(0)
    S = {}                                   # source: -(V u) + proj w
    for i, x in u.items():
        S[i + power] = S.get(i + power, Fraction(0)) - x
    for i, x in w.items():
        S[i] = S.get(i, Fraction(0)) + proj * x
    S = {k: v for k, v in S.items() if v != 0}
    k_lo = 1 if lp == 0 else 0
    k_hi = max(max(S) + 1, n)
    unknown = [("p", k) for k in range(k_lo, k_hi + 1)] + ([("b", 0)] if have_w else [])
    powers = list(range(min(k_lo - 2, min(S)), k_hi + 1))
    rows = {m: [Fraction(0)] * len(unknown) for m in powers}
    # (H_lp - E_n)[r^k e^{-r/n}]      = e^{-r/n} { (lp(lp+1) - k(k-1))/2 r^{k-2} + (k/n - 1) r^{k-1} }
    # (H_lp - E_n)[ln r  w e^{-r/n}]  = e^{-r/n} sum_k w_k { -(2k-1)/2 r^{k-2} + (1/n) r^{k-1} }
    for idx, (kind, k) in enumerate(unknown):
        if kind == "p":
            rows[k - 2][idx] += Fraction(lp * (lp + 1) - k * (k - 1), 2)
            rows[k - 1][idx] += Fraction(k, n) - 1
        else:
            for kk, wk in w.items():
                rows[kk - 2][idx] += -Fraction(2 * kk - 1, 2) * wk
                rows[kk - 1][idx] += Fraction(1, n) * wk
    M = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in rows[m]] for m in powers])
    rhs = sp.Matrix([sp.Rational(S.get(m, Fraction(0)).numerator, S.get(m, Fraction(0)).denominator) for m in powers])
    syms = sp.symbols(f"x0:{len(unknown)}")
    sol = sp.linsolve((M, rhs), *syms)
    assert sol != sp.EmptySet, f"no closed-form first-order function for n={n}, l={l}, lp={lp}, power={power}"
    sol = list(sol)[0]
    free = set().union(*[s.free_symbols for s in sol])
    assert len(free) <= (1 if have_w else 0), "more than the homogeneous solution is undetermined"
    vals = [sp.Rational(s.subs({x: 0 for x in free})) for s in sol]
    vals = [Fraction(int(v.p), int(v.q)) for v in vals]
    pc = {k: v for (kind, k), v in zip(unknown, vals) if kind == "p" and v != 0}
    b = vals[-1] if have_w else Fraction(0)
    e2 = bracket(u, pc, n, power) - proj * bracket(w, pc, n)
    if b:
        # int r^q ln r e^{-2r/n} dr = q! (n/2)^{q+1} [H_q + const]; the const multiplies zero (see docstring)
        e2 += b * sum((x * y * integ(i + j + power, n) * harmonic(i + j + power)
                       for i, x in u.items() for j, y in w.items()), Fraction(0))
        e2 -= b * proj * sum((x * y * integ(i + j, n) * harmonic(i + j)
                              for i, x in w.items() for j, y in w.items()), Fraction(0))
    return e2 / N2


def second_order_numeric(n, l, lp, power, nb=26, beta_scale=1.3):
    """Independent numerical check of second_order: pseudo-state sum in the basis r^k exp(-beta r),
    k = k0 .. k0+nb-1 (multiprecision generalised eigenproblem).  An estimate; converges with nb."""
    beta = mp.mpf(beta_scale) / n
    k0 = 1 if lp == 0 else 2
    ks = list(range(k0, k0 + nb))

    def I(q, b2):
        return mp.factorial(q) / b2 ** (q + 1)

    Sm = mp.matrix(nb, nb)
    Hm = mp.matrix(nb, nb)
    for a_, j in enumerate(ks):
        for c_, k in enumerate(ks):
            b2 = 2 * beta
            Sm[a_, c_] = I(j + k, b2)
            kin = (j * k * I(j + k - 2, b2) - beta * (j + k) * I(j + k - 1, b2) + beta**2 * I(j + k, b2)) / 2
            Hm[a_, c_] = kin + mp.mpf(lp * (lp + 1)) / 2 * I(j + k - 2, b2) - I(j + k - 1, b2)
    u = u_poly(n, l)
    N2 = bracket(u, u, n)
    norm = mp.sqrt(mp.mpf(N2.numerator) / N2.denominator)
    bu = beta + mp.mpf(1) / n
    vec = mp.matrix([sum(mp.mpf(x.numerator) / x.denominator * I(j + i + power, bu) for i, x in u.items()) / norm
                     for j in ks])
    ovl = mp.matrix([sum(mp.mpf(x.numerator) / x.denominator * I(j + i, bu) for i, x in u.items()) / norm
                     for j in ks])
    Lc = mp.cholesky(Sm)
    Li = mp.inverse(Lc)
    A = Li * Hm * Li.T
    A = (A + A.T) / 2
    evals, evecs = mp.eigsy(A)
    En = -mp.mpf(1) / (2 * n * n)
    coefs = Li.T * evecs
    total = mp.mpf(0)
    skip = None
    if n > lp:
        skip = min(range(nb), key=lambda m: abs(evals[m] - En))
    for m in range(nb):
        if m == skip:
            continue
        me = sum(coefs[a_, m] * vec[a_] for a_ in range(nb))
        total += me * me / (En - evals[m])
    return total


out("")
out("2. Radial ingredients (hydrogenic nd, charge 1)")
# checks of the closed-form machinery on cases with known answers:
#   V = 1/r  : E_n(lambda) = -(1 - lambda)^2/(2 n^2)        -> second order -1/(2 n^2)
#   V = 1/r^2: E = -1/(2 (n + delta)^2), (l+delta)(l+delta+1) = l(l+1) + 2 lambda
lam = sp.Symbol("lam")
for (n_, l_) in [(3, 2), (2, 1), (5, 2), (6, 4)]:
    chk1 = second_order(n_, l_, l_, -1)
    delta = sp.series(sp.sqrt(sp.Rational(2 * l_ + 1, 2) ** 2 + 2 * lam) - sp.Rational(2 * l_ + 1, 2), lam, 0, 3).removeO()
    e_exact = sp.series(-1 / (2 * (n_ + delta) ** 2), lam, 0, 3).removeO().coeff(lam, 2)
    chk2 = second_order(n_, l_, l_, -2)
    out(f"   check ({n_},{l_}): V = 1/r gives {chk1} (exact {Fraction(-1, 2 * n_ * n_)});  "
        f"V = 1/r^2 gives {chk2} (exact {e_exact})")
    assert chk1 == Fraction(-1, 2 * n_ * n_) and sp.Rational(chk2.numerator, chk2.denominator) == e_exact

RAD2 = {}
for n in (3, 4, 5, 6):
    Rdd = second_order(n, 2, 2, -3)
    Rds = second_order(n, 2, 0, -3)
    Rdg = second_order(n, 2, 4, -3)
    RAD2[n] = (Rdd, Rds, Rdg)
    out(f"   n={n}: <r^-3> = {r3_nd(n)},  second-order sums of r^-3 over n' != n (exact):")
    out(f"        d-d {Rdd} = {float(Rdd):.6e},  d-s {Rds} = {float(Rds):.6e},  d-g {Rdg} = {float(Rdg):.6e}")
    if n in (3, 4):
        num = [second_order_numeric(n, 2, lp_, -3) for lp_ in (2, 0, 4)]
        out("        pseudo-state check (26 functions, estimate): "
            + ", ".join(f"{mp.nstr(x, 7)}" for x in num))
        for x, ex in zip(num, (Rdd, Rds, Rdg)):
            assert abs(x - mp.mpf(ex.numerator) / ex.denominator) < 2e-3 * abs(float(ex)) + 1e-9, (n, x, float(ex))
    # the state (n, l') degenerate with (n, d) does not contribute: <n d| r^-3 |n l'> = 0 for l' = 0, 4
    for lp_ in (0, 4):
        if n > lp_:
            assert bracket(u_poly(n, 2), u_poly(n, lp_), n, -3) == 0


# 2b. Dirac-Coulomb functions and the relativistic magnetic-dipole radial integrals
def dirac_PQ(n, kappa, a):
    k = abs(kappa)
    nr = n - k
    g = mp.sqrt(kappa**2 - a**2)
    N = mp.sqrt(nr**2 + 2 * nr * g + kappa**2)
    E = (nr + g) / N
    lam_ = a / N

    def PQ(r):
        rho = 2 * lam_ * r
        F1 = mp.hyp1f1(-nr + 1, 2 * g + 1, rho) if nr > 0 else mp.mpf(0)
        F2 = mp.hyp1f1(-nr, 2 * g + 1, rho)
        pre = rho**g * mp.exp(-rho / 2)
        return (mp.sqrt(1 + E) * pre * (-nr * F1 + (N - kappa) * F2),
                mp.sqrt(1 - E) * pre * (-nr * F1 - (N - kappa) * F2))
    return PQ, E, lam_


def dirac_residual(n, kappa, a):
    PQ, E, _ = dirac_PQ(n, kappa, a)
    worst = mp.mpf(0)
    for x in (0.7, 2.3, 5.1, 9.7):
        r = mp.mpf(x) / a
        P, Q = PQ(r)
        dP = mp.diff(lambda t: PQ(t)[0], r)
        dQ = mp.diff(lambda t: PQ(t)[1], r)
        V = -a / r
        worst = max(worst, abs(dP - (-kappa * P / r + (E + 1 - V) * Q)) / abs(dP),
                    abs(dQ - (kappa * Q / r - (E - 1 - V) * P)) / abs(dQ))
    return worst


def dirac_series(n, kappa, a):
    """The same functions as dirac_PQ, as (gamma, lambda, P coefficients, Q coefficients):
    P, Q = rho^gamma exp(-rho/2) sum_i c_i rho^i,  rho = 2 lambda r."""
    k = abs(kappa)
    nr = n - k
    g = mp.sqrt(kappa**2 - a**2)
    N = mp.sqrt(nr**2 + 2 * nr * g + kappa**2)
    E = (nr + g) / N
    lam_ = a / N

    def series(m):          # 1F1(-m; 2g+1; rho) coefficients
        if m < 0:
            return [mp.mpf(0)] * (nr + 1)
        co = [mp.rf(-m, i) / (mp.rf(2 * g + 1, i) * mp.factorial(i)) for i in range(m + 1)]
        return co + [mp.mpf(0)] * (nr + 1 - len(co))
    F1 = series(nr - 1) if nr > 0 else [mp.mpf(0)] * (nr + 1)
    F2 = series(nr)
    Pc = [mp.sqrt(1 + E) * (-nr * F1[i] + (N - kappa) * F2[i]) for i in range(nr + 1)]
    Qc = [mp.sqrt(1 - E) * (-nr * F1[i] - (N - kappa) * F2[i]) for i in range(nr + 1)]
    return g, lam_, Pc, Qc


def radial_integral(s1, c1, s2, c2, power):
    """int_0^inf f1 f2 r^power dr for f_i = (2 lam_i r)^{g_i} exp(-lam_i r) sum_j c_ij (2 lam_i r)^j: gamma functions."""
    g1, l1 = s1
    g2, l2 = s2
    tot = mp.mpf(0)
    for i, x in enumerate(c1):
        for j, y in enumerate(c2):
            if x == 0 or y == 0:
                continue
            ex = g1 + g2 + i + j + power + 1
            tot += x * y * (2 * l1) ** (g1 + i) * (2 * l2) ** (g2 + j) * mp.gamma(ex) / (l1 + l2) ** ex
    return tot


def hfs_ratio(n, k1, k2, a):
    """Relativistic / nonrelativistic radial integral of the magnetic-dipole coupling,
    R = int (P1 Q2 + Q1 P2) r^-2 dr, between Dirac states (n,k1) and (n,k2) of the same l.
    Closed form (gamma functions); the nonrelativistic limit is (1 + (k1+k2)/2) <r^-3>."""
    g1, l1, P1, Q1 = dirac_series(n, k1, a)
    g2, l2, P2, Q2 = dirac_series(n, k2, a)
    A1, A2 = (g1, l1), (g2, l2)
    n1 = radial_integral(A1, P1, A1, P1, 0) + radial_integral(A1, Q1, A1, Q1, 0)
    n2 = radial_integral(A2, P2, A2, P2, 0) + radial_integral(A2, Q2, A2, Q2, 0)
    R = (radial_integral(A1, P1, A2, Q2, -2) + radial_integral(A1, Q1, A2, P2, -2)) / mp.sqrt(n1 * n2)
    # The overall sign of each Dirac state is a convention.  The nonrelativistic operator uses one radial
    # function for both j, so fix the relative sign by requiring a positive overlap of the large components.
    R *= mp.sign(radial_integral(A1, P1, A2, P2, 0))
    l = k1 if k1 > 0 else -k1 - 1
    if l == 0:              # s states have no nonrelativistic <r^-3>
        raise ValueError("use shabaev_factor for s states")
    r3 = a**3 / (n**3 * l * (l + mp.mpf(1) / 2) * (l + 1))
    R_nr = (1 + mp.mpf(k1 + k2) / 2) * r3
    return R / R_nr


def shabaev_factor(n, kappa, a):
    """Closed form of the diagonal relativistic factor (Shabaev, J. Phys. B 27, 5825 (1994))."""
    k = abs(kappa)
    l = kappa if kappa > 0 else -kappa - 1
    nr = n - k
    g = mp.sqrt(kappa**2 - a**2)
    N = mp.sqrt(nr**2 + 2 * nr * g + kappa**2)
    return n**3 * (2 * l + 1) * kappa * (2 * kappa * (g + nr) - N) / (N**4 * g * (4 * g * g - 1))


def a2_coefficient(f):
    """Coefficient c of f(a) = 1 + c a^2 + O(a^4), by Richardson from a = 0.02, 0.01, 0.005."""
    v = [(f(mp.mpf(a)) - 1) / mp.mpf(a) ** 2 for a in ("0.02", "0.01", "0.005")]
    r1 = (4 * v[1] - v[0]) / 3
    r2 = (4 * v[2] - v[1]) / 3
    return (16 * r2 - r1) / 15


out("")
worst = max(dirac_residual(n, k, mp.mpf(1) / 137) for n in (1, 2, 3, 4, 5, 6) for k in (-1, 1, -2, 2, -3)
            if abs(k) <= n and not (k > 0 and k == n))
out(f"   Dirac-Coulomb radial functions: largest relative residual of the radial equations {mp.nstr(worst, 3)}")
assert worst < mp.mpf("1e-25")
for (n_, k_) in [(3, 2), (3, -3), (5, 2), (6, -3)]:
    a_ = mp.mpf(1) / 137
    PQ_, _, lam_chk = dirac_PQ(n_, k_, a_)
    g_, l_s, Pc_, Qc_ = dirac_series(n_, k_, a_)
    r_ = mp.mpf(300)
    rho_ = 2 * l_s * r_
    Ps = rho_**g_ * mp.exp(-rho_ / 2) * sum(c * rho_**i for i, c in enumerate(Pc_))
    Qs = rho_**g_ * mp.exp(-rho_ / 2) * sum(c * rho_**i for i, c in enumerate(Qc_))
    assert abs(Ps - PQ_(r_)[0]) < mp.mpf("1e-30") * abs(Ps) and abs(Qs - PQ_(r_)[1]) < mp.mpf("1e-30") * abs(Qs)
# known diagonal factors: 1s 3/2, 2s 17/8, 2p1/2 47/24, 2p3/2 7/24 (Breit 1930)
for (n, k, known) in [(1, -1, mp.mpf(3) / 2), (2, -1, mp.mpf(17) / 8), (2, 1, mp.mpf(47) / 24), (2, -2, mp.mpf(7) / 24)]:
    c_closed = a2_coefficient(lambda a: shabaev_factor(n, k, a))
    msg = f"   check, hfs factor (n={n}, kappa={k}): closed form 1 + {mp.nstr(c_closed, 8)} a^2, known {mp.nstr(known, 8)}"
    if k != -1:   # s states have no nonrelativistic <r^-3>; only the closed form is checked there
        c_num = a2_coefficient(lambda a: hfs_ratio(n, k, k, a))
        msg += f", own integrals {mp.nstr(c_num, 8)}"
        assert abs(c_num - known) < mp.mpf("1e-6")
    assert abs(c_closed - known) < mp.mpf("1e-8")
    out(msg)

HFS = {}
for n in (3, 4, 5, 6):
    c33 = a2_coefficient(lambda a: hfs_ratio(n, 2, 2, a))
    c55 = a2_coefficient(lambda a: hfs_ratio(n, -3, -3, a))
    c35 = a2_coefficient(lambda a: hfs_ratio(n, 2, -3, a))
    c33c = a2_coefficient(lambda a: shabaev_factor(n, 2, a))
    c55c = a2_coefficient(lambda a: shabaev_factor(n, -3, a))
    assert abs(c33 - c33c) < mp.mpf("1e-6") and abs(c55 - c55c) < mp.mpf("1e-6")
    HFS[n] = (c33, c55, c35)
    out(f"   n={n}: relative alpha^2 corrections of the magnetic radial integrals (charge 1): "
        f"d3/2 {mp.nstr(c33, 7)} (closed form {mp.nstr(c33c, 7)}), d5/2 {mp.nstr(c55, 7)} "
        f"(closed form {mp.nstr(c55c, 7)}), d3/2-d5/2 {mp.nstr(c35, 7)}")


def dirac_alpha6(n, kappa):
    """Coefficient of (Z alpha)^6 m in the Dirac energy (exact expansion, numerically)."""
    def E(a):
        k = abs(kappa)
        nr = n - k
        g = mp.sqrt(kappa**2 - a**2)
        return (nr + g) / mp.sqrt(nr**2 + 2 * nr * g + kappa**2)
    return mp.taylor(lambda x: E(mp.sqrt(x)), 0, 3)[3]


# ----------------------------------------------------------------------------
# 3. the model, order by order
# ----------------------------------------------------------------------------
P52 = (Ls2 + 1.5 * I20) / 2.5
P32 = (I20 - Ls2) / 2.5
assert np.allclose(P52 @ P52, P52, atol=1e-10) and np.allclose(P52 + P32, I20, atol=1e-10)
H_HFS = -Ls1 + T_dd                     # times alpha^2 <r^-3>: coupling of the core spin moment
RES = {}

for n in (3, 4, 5, 6):
    r3 = float(r3_nd(n))
    pub = PUB[n]
    e40 = [float(x) for x in pub["E40"]]
    e50 = [float(x) for x in pub["E50"]]
    # --- m alpha^4: (Z-1)/2 L.s2 - L.s1 + T, all times <r^-3>
    H4 = ((Z - 1) / 2 * Ls2 - Ls1 + T_dd) * r3
    m4 = [expect(H4, st) * float(MA4) for st in STATES]
    c4 = centroid(e40)
    # --- m alpha^5 (anomalous moment): (Z-1) a L.s2 - a L.s1 + 2a T
    H5 = ((Z - 1) * Ls2 - Ls1 + 2 * T_dd) * r3 * float(A_E)
    m5 = [expect(H5, st) * float(MA4) for st in STATES]
    c5 = centroid(e50)
    # --- mixing: E_off with the anomalous moment, exact 2x2 diagonalisation with published diagonals
    e_off = ((Z * (1 + 2 * float(A_E)) + 1) / 4) * np.sqrt(mix2) * r3 * float(MA4)
    e_off0 = ((Z + 1) / 4) * np.sqrt(mix2) * r3 * float(MA4)
    dia = [sum(float(pub[k][i]) for k in ("E20", "E21", "E22", "E40", "E41", "E50", "E51")) for i in range(4)]
    dE = dia[0] - dia[2]
    emix = 0.5 * np.sqrt(dE * dE + 4 * e_off**2) - 0.5 * dE
    emix_noamm = 0.5 * np.sqrt(dE * dE + 4 * e_off0**2) - 0.5 * dE
    dE_nr = float(pub["E20"][0]) - float(pub["E20"][2])
    emix_2nd = e_off0**2 / dE_nr
    e_off_implied = np.sqrt((float(pub["EMIX"]) + dE / 2) ** 2 - dE * dE / 4)

    # --- m alpha^6, spin-dependent pieces (units m alpha^6)
    c33, c55, c35 = [float(x) for x in HFS[n]]
    Rdd, Rds, Rdg = [float(x) for x in RAD2[n]]
    C1 = -(Z * Z / 3) * H_HFS * r3                                 # bound-electron g factor of the 1s core
    c6 = float(dirac_alpha6(n, -3) - dirac_alpha6(n, 2)) / 2.5     # Dirac fine structure of the outer electron
    C2 = c6 * Ls2
    C3 = (c33 * P32 @ H_HFS @ P32 + c55 * P52 @ H_HFS @ P52
          + c35 * (P32 @ H_HFS @ P52 + P52 @ H_HFS @ P32)) * r3      # Dirac corrections to the core-spin coupling
    C4 = Rdd * H_HFS @ H_HFS + Rds * T_sd.conj().T @ T_sd + Rdg * T_gd.conj().T @ T_gd   # second order, n' != n
    pieces = {"C1 core g factor": C1, "C2 Dirac fine structure": C2,
              "C3 Dirac magnetic integrals": C3, "C4 second order": C4}
    tot = sum(pieces.values())
    # mixing with the m alpha^6 off-diagonal element (an m alpha^8 effect, enhanced)
    off6 = np.sqrt(abs(np.trace(PROJ["1D2"] @ tot @ PROJ["3D2"] @ tot).real / 5)) * float(MA6)
    sign6 = np.sign(np.trace(PROJ["1D2"] @ tot @ PROJ["3D2"] @ (H4)).real)
    d_emix6 = 2 * e_off * sign6 * off6 / dE

    nr_pub = [float(x) for x in NRAD[n][0]]
    nr_cen = centroid(nr_pub)
    retard = Z * Z / 3 * float(r2_nd(n)) * 1e3
    out("")
    out(f"3.{n - 2}  n = {n}")
    out(f"   m alpha^4, J dependence relative to the triplet centroid (MHz):")
    out(f"      published {fl([e40[i] - c4 for i in (1, 2, 3)])}   model {fl([m4[i] for i in (1, 2, 3)])}")
    out(f"   m alpha^5, J dependence relative to the triplet centroid (MHz):")
    out(f"      published {fl([e50[i] - c5 for i in (1, 2, 3)], 4)}   model {fl([m5[i] for i in (1, 2, 3)], 4)}")
    out(f"   mixing: Delta E(dia) = {dE:.3f} MHz;  E_off model {e_off:.2f} MHz (without a_e {e_off0:.2f}); "
        f"implied by the published E_MIX: {e_off_implied:.2f} MHz")
    out(f"      E_MIX: published {pub['EMIX']}, model {emix:.3f} (without a_e {emix_noamm:.3f}; "
        f"second order with the nonrelativistic splitting, no a_e: {emix_2nd:.3f})")
    out(f"      share of a_e in E_MIX: {emix - emix_noamm:+.4f} MHz;  m alpha^6 off-diagonal element "
        f"(model, not in Y20): {d_emix6 * 1e3:+.2f} kHz on 1D2, opposite on 3D2")
    out(f"   nonradiative m alpha^6 (1e-3 m alpha^6; 1 unit = {float(MA6) * 1e-3 * 1e3:.3f} kHz):")
    out(f"      triplet centroid: published {nr_cen:.4f};  alpha^6 term of the Au-Feinberg-Sucher potential, "
        f"(Z^2/3) <r^-2> = {retard:.4f}  (RV2 REPORT section 2.4; outside item 3)")
    hdr = f"      {'piece':30s}" + "".join(f"{s:>10s}" for s in STATES) + "   (1D2 and 3D_J minus the model's triplet centroid)"
    out(hdr)
    rows = {}
    for name, M in list(pieces.items()) + [("model total", tot)]:
        v = [expect(M, st) * 1e3 for st in STATES]
        cen = centroid(v)
        rows[name] = [x - cen for x in v]
        out(f"      {name:30s}" + "".join(f"{x - cen:10.4f}" for x in v))
    pubrel = [x - nr_cen for x in nr_pub]
    out(f"      {'published (Y20 tab:ma6)':30s}" + "".join(f"{x:10.4f}" for x in pubrel))
    diff = [rows["model total"][i] - pubrel[i] for i in range(4)]
    out(f"      {'model - published':30s}" + "".join(f"{x:10.4f}" for x in diff)
        + f"   = {fl([x * float(MA6) for x in diff], 1)} kHz")
    iv_pub = nr_pub[0] - nr_pub[1]
    iv_mod = rows["model total"][0] - rows["model total"][1]
    out(f"      interval 1D2 - 3D1: published {iv_pub:.4f} = {iv_pub * float(MA6):.1f} kHz;  "
        f"model {iv_mod:.4f} = {iv_mod * float(MA6):.1f} kHz")
    RES[n] = {
        "ma4_published_rel": [e40[i] - c4 for i in (1, 2, 3)], "ma4_model": [m4[i] for i in (1, 2, 3)],
        "ma5_published_rel": [e50[i] - c5 for i in (1, 2, 3)], "ma5_model": [m5[i] for i in (1, 2, 3)],
        "E_off_model_MHz": e_off, "E_off_implied_MHz": e_off_implied, "dE_dia_MHz": dE,
        "EMIX_published": float(pub["EMIX"]), "EMIX_model": emix, "EMIX_model_no_amm": emix_noamm,
        "EMIX_second_order_nr_no_amm": emix_2nd, "dEMIX_ma6_offdiag_kHz": d_emix6 * 1e3,
        "nrad_units_kHz": float(MA6), "nrad_published_rel": pubrel, "nrad_model_rel": rows["model total"],
        "nrad_pieces_rel": {k: v for k, v in rows.items()},
        "nrad_triplet_centroid_published": nr_cen, "retardation_term": retard,
        "interval_published_units": iv_pub, "interval_model_units": iv_mod,
        "hfs_coefficients": [c33, c55, c35], "second_order_radial": [str(x) for x in RAD2[n]],
        "model_minus_published_kHz": [x * float(MA6) for x in diff],
        "ma4_singlet_minus_centroid_MHz": e40[0] - c4,
    }

out("")
out("4. What the model does not contain: the residuals (model - published), n = 3..6")
out("   (a) triplet J dependence, kHz (3D1, 3D2, 3D3 relative to the triplet centroid):")
for n in (3, 4, 5, 6):
    d = RES[n]["model_minus_published_kHz"]
    out(f"       n={n}: {fl(d[1:], 2)}   largest {max(abs(x) for x in d[1:]):.2f} kHz;  "
        f"as a fraction of the published J dependence of 3D1: {d[1] / (RES[n]['nrad_published_rel'][1] * float(MA6)):+.3f}")
out("   (b) singlet minus triplet centroid, kHz, and two scaling tests of that residual:")
out("       the density of a hydrogenic nd electron at the core scales as (n^2-1)(n^2-4)/n^7;")
out("       the m alpha^4 singlet-minus-centroid difference (published) is purely of that short-range kind in the model.")
SHORT = {}
for n in (3, 4, 5, 6):
    d = RES[n]["model_minus_published_kHz"][0]
    dens = (n * n - 1) * (n * n - 4) / n**7
    r4 = RES[n]["ma4_singlet_minus_centroid_MHz"]
    SHORT[n] = (d, d / dens, -d / r4)
    out(f"       n={n}: residual {d:+.2f} kHz;  residual / density factor = {d / dens:8.1f} kHz;  "
        f"(published - model) / (m alpha^4 difference {r4:+.3f} MHz) = {-d / r4 * 1e-3:.3e}")
spread = max(v[1] for v in SHORT.values()) / min(v[1] for v in SHORT.values()) - 1
out(f"       the residual follows the density factor to {spread * 100:.1f}% over n = 3..6: it is a short-range")
out("       (exchange-type) term, which a long-range model cannot contain.  It is NOT checked here.")
out("   (c) size of the magnetic terms of order alpha^4 <r^-4> that the model omits (each with a spin factor of order 1):")
for n in (3, 4, 5, 6):
    r4v = Fraction(3 * n * n - 6, 2 * n**5) / (Fraction(3, 2) * 2 * Fraction(5, 2) * 3 * Fraction(7, 2))
    out(f"       n={n}: <r^-4> = {r4v} = {float(r4v) * 1e3:.4f} units = {float(r4v) * float(MA6) * 1e3:.2f} kHz")

out("")
out("5. Summary for the 3^1D_2 - 3^3D_1 interval (kHz; level energy of 1D2 minus that of 3D1)")
r = RES[3]
U = float(MA6)
pub_j = -r["nrad_published_rel"][1] * U
mod_j = -r["nrad_model_rel"][1] * U
pub_s = r["nrad_published_rel"][0] * U
mod_s = r["nrad_model_rel"][0] * U
out(f"   nonradiative m alpha^6, published: {r['interval_published_units'] * U:+.1f} "
    f"= {pub_j:+.1f} (3D1 below the triplet centroid) {pub_s:+.1f} (singlet minus centroid)")
out(f"   model:                             {r['interval_model_units'] * U:+.1f} = {mod_j:+.1f} {mod_s:+.1f}")
out(f"   difference: J-dependent part {mod_j - pub_j:+.1f} kHz;  singlet part {mod_s - pub_s:+.1f} kHz "
    f"(the short-range term of 4(b))")
out(f"   The theoretical interval exceeds the measured one by 142(39) kHz (RV2; this review, item 1).")
out(f"   Removing that through this term would need it to be {r['interval_published_units'] * U - 142:+.1f} kHz "
    f"instead of {r['interval_published_units'] * U:+.1f} kHz.")
out(f"   Dropping the whole unchecked short-range singlet part would move the interval by {-(pub_s - mod_s):+.1f} kHz,")
out("   the wrong way.  The m alpha^6 off-diagonal element (not in Y20) moves it by "
    f"{r['dEMIX_ma6_offdiag_kHz']:+.1f} kHz.")
c3_rel = RES[3]["nrad_pieces_rel"]["C3 Dirac magnetic integrals"]
no_c3 = [(r["nrad_model_rel"][i] - c3_rel[i] - r["nrad_published_rel"][i]) * U for i in range(4)]
out(f"   Without piece C3 the model would miss the J dependence by {fl(no_c3[1:], 1)} kHz: the agreement is not trivial.")
za2 = float((Z * ALPHA) ** 2)
ratios = [SHORT[n][2] * 1e-3 / za2 for n in (3, 4, 5, 6)]
out(f"   The short-range singlet term is {fl(ratios, 2)} (Z alpha)^2 times the m alpha^4 singlet-minus-centroid "
    f"difference (n = 3..6).")
u_iv_parts = [0.5 * abs(mod_s - pub_s), 5.0, abs(19.0 - 23.0), abs(mod_j - pub_j)]
u_iv_est = float(np.sqrt(sum(x * x for x in u_iv_parts)))
out(f"   This review's estimate of the interval's theory uncertainty (a judgment): half the unchecked singlet term "
    f"{u_iv_parts[0]:.1f}, E_MIX 5.0 (W19), difference of the m alpha^7 estimates {u_iv_parts[2]:.1f} (W19: 19 and 23), "
    f"model residual {u_iv_parts[3]:.1f}; in quadrature {u_iv_est:.1f} kHz.  Y20 quotes 23 kHz.")
RES["summary_3D"] = {
    "J_residual_without_C3_kHz": no_c3[1:], "short_range_over_ma4_in_Zalpha2": ratios,
    "interval_theory_uncertainty_estimate_kHz": u_iv_est,
    "interval_nrad_published_kHz": r["interval_published_units"] * U, "interval_nrad_model_kHz": r["interval_model_units"] * U,
    "J_part_published_kHz": pub_j, "J_part_model_kHz": mod_j, "singlet_part_published_kHz": pub_s,
    "singlet_part_model_kHz": mod_s, "short_range_scaling_spread": spread,
    "residuals_kHz_by_n": {str(n): RES[n]["model_minus_published_kHz"] for n in (3, 4, 5, 6)},
}

# ----------------------------------------------------------------------------
# 6. the lead RV2 left open: Morton, Wu and Drake 2006 against W19, level by level
# ----------------------------------------------------------------------------
out("")
out("6. Morton-Wu-Drake 2006 against W19, level energies in MHz (both as printed in W19 tab:energy;")
out("   W19 and Morton use older Rydberg constants than Y20, whose levels are 11-12 kHz higher for that reason)")
W19_TOTAL = ["-365917748.673", "-366018892.702", "-366020217.728", "-366020292.992"]
MORTON06 = ["-365917749.02", "-366018892.97", "-366020218.09", "-366020293.41"]
nrad_mhz = [float(x) * 1e-3 * float(MA6) for x in NRAD[3][0]]
MORT = {}
for i, st in enumerate(STATES):
    d = float(mp.mpf(W19_TOTAL[i]) - mp.mpf(MORTON06[i]))
    MORT[st] = [d, nrad_mhz[i], d - nrad_mhz[i]]
    out(f"   {st}: W19 - Morton = {d:+.3f};  W19's nonradiative m alpha^6 = {nrad_mhz[i]:+.4f};  "
        f"everything else differs by {1e3 * (d - nrad_mhz[i]):+.1f} kHz")
iv_w19 = float(mp.mpf(W19_TOTAL[0]) - mp.mpf(W19_TOTAL[1]))
iv_mor = float(mp.mpf(MORTON06[0]) - mp.mpf(MORTON06[1]))
out(f"   interval 3 1D2 - 3 3D1: W19 {iv_w19:.3f}, Morton {iv_mor:.2f}; difference {iv_w19 - iv_mor:+.3f}, of which "
    f"the nonradiative m alpha^6 term is {nrad_mhz[0] - nrad_mhz[1]:+.4f}")
out("   Morton's values are printed to 0.01 MHz, so 'everything else' agrees within the rounding (5 kHz).")
out("   The two calculations therefore differ by this one term, and its J-dependent part is the one reproduced in section 3.")
RES["morton_check"] = {"W19_minus_Morton_nrad_residual_MHz": MORT, "interval_W19": iv_w19, "interval_Morton": iv_mor}

# ----------------------------------------------------------------------------
# 7. where a 0.14 MHz error could sit: the theoretical interval, order by order
# ----------------------------------------------------------------------------
out("")
out("7. The theoretical interval 3 1D2 - 3 3D1 (level energy of 1D2 minus 3D1), term by term (W19 tab:energy; MHz)")
W19_ROWS = [("E(2,0) nonrelativistic", "-365966841.606", "-366069330.717"), ("E(2,1) mass", "49946.656", "50208.515"),
            ("E(2,2+)", "-13.886", "-13.652"), ("E(4,0) m alpha^4", "-851.144", "259.290"),
            ("E(4,1)", "0.154", "-0.465"), ("E(5,0) m alpha^5", "-13.962", "-15.707"), ("E(5,1)", "-0.004", "0.003"),
            ("E_MIX", "24.967", "0"), ("E(6,0) m alpha^6, all", "0.142", "0.016"),
            ("E(7,0) m alpha^7 estimate", "0.019", "0.023"), ("E_FNS", "-0.008", "-0.009")]
tot_iv = mp.mpf(0)
IVROWS = {}
for name, a_, b_ in W19_ROWS:
    d = mp.mpf(a_) - mp.mpf(b_)
    tot_iv += d
    IVROWS[name] = float(d)
    extra = ""
    if name.startswith("E(6,0)"):
        extra = (f"   = nonradiative {nrad_mhz[0] - nrad_mhz[1]:+.4f} (Y20 tab:ma6) "
                 f"+ radiative {float(d) - (nrad_mhz[0] - nrad_mhz[1]):+.4f} (the rest)")
    out(f"   {name:28s} {float(d):+14.3f}   0.142 MHz is {abs(0.142 / float(d)):9.2e} of it{extra}")
out(f"   {'sum':28s} {float(tot_iv):+14.3f}   (W19 and Y20 print 101 144.029)")
out("   Section 6 shows a second calculation agreeing on every row except the nonradiative m alpha^6 part of E(6,0).")
RES["interval_rows_W19"] = IVROWS

if __name__ == "__main__":
    (HERE / "rv3_spin_structure_output.txt").write_text("\n".join(out_lines) + "\n")
    (HERE / "rv3_spin_structure.json").write_text(json.dumps(
        {"constants": {"MA4_MHz": float(MA4), "MA6_MHz": float(MA6), "a_e": float(A_E)}, "results": RES}, indent=1))
