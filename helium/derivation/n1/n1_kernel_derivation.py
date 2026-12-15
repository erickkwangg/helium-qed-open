#!/usr/bin/env python3
"""N1, part 1 (exact, SymPy): the complete two-photon exchange between a polarizable core and a
static outer electron, derived from time-ordered perturbation theory in Coulomb gauge, and shown
to equal the Au-Feinberg-Sucher potential (as printed in arXiv:1007.1440v1, eq. `ION-ALL`).

Exploratory (DEVIATIONS.md D-007).  Lead task N1.  Every step below is checked in code.

Model and units
---------------
Gaussian atomic units: hbar = m = e = 1, c = 1/alpha, electron charge -1.  Hamiltonian
    H = sum_a (p_a + A(r_a)/c)^2/2 + V_Coulomb + H_rad,
so each electron has the vertices (1/c) p.A(r) and (1/(2c^2)) A(r)^2.  Mode expansion
    A(x) = sum_{k,lam} N_k eps (a e^{ik.x} + a^dag e^{-ik.x}),   N_k^2 = 2 pi c/(V k),   photon energy K = c k.
Core: one electron in the dipole approximation, at the origin; for the derivation it has one
excited level n (three components) at energy w with <n_m|r_i|0> = d delta_mi, so the oscillator
strength is f = 2 w d^2 and alpha_A(i xi) = f/(w^2 + xi^2).  Any real core is a positive sum of
such oscillators, so every identity proved for one oscillator holds for the 1s core.  Matrix
elements of p follow from p = i[H, r]: <n|p|0> = i w d, <0|p|n> = -i w d.
Outer electron: at R, static (its excitation energies neglected against w and K) and treated to
first order in 1/m: a real, localized wave packet, for which (integration by parts)
    <(eps.p) g(R)> = -(i/2) eps.grad g,      <g(R) (eps.p)> = +(i/2) eps.grad g.
The dipole part of the core-outer Coulomb interaction is V_C = r1 . f(R), f = R/R^3.

Diagram classes (all orders of the retardation phase, order 1/m of the outer electron):
  T  : core p.A twice, outer seagull A^2/2c^2           (RV1's mechanism; third order, 3 orderings)
  SS : core seagull and outer seagull                   (second order, 2 orderings)
  CT : core p.A, outer p.A, Coulomb dipole V_C          (Coulomb-transverse exchange; third order, 6 orderings)
Not included, with reasons (NOTES.md section 2): Coulomb-Coulomb (that is the nonrelativistic
polarization potential, inside the Schroedinger energy); two outer p.A vertices (suppressed by
K/(m c^2), a recoil correction); spin (magnetic) couplings; the core's quadrupole and higher
multipoles.

Run:  python3 helium/derivation/n1/n1_kernel_derivation.py     (about a minute)
"""
import itertools
import json
import os

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line)


w, K, Kp, xi, c, d, f = sp.symbols("w K Kp xi c d f", positive=True)
I = sp.I

# ----------------------------------------------------------------------------------------------
# A. Time-ordered perturbation theory: a small engine that walks each ordering of the vertices
# ----------------------------------------------------------------------------------------------
# A vertex is a dict: which core operator it carries ('r' = dipole r, 'p' = momentum, 'sg' = core
# seagull, None), which photons it toggles (creates if absent, annihilates if present), and which
# outer operator it carries ('f' = the Coulomb function f(R), 'p' = outer momentum, 'sg' = outer
# seagull, None).  Photon energies: k -> K, k' -> Kp.
PHOTON_E = {"k": K, "kp": Kp}


def walk(order):
    """Return (core factor, outer factor, product of intermediate energies) for one ordering.

    order: list of vertices, first element acts first on |0>.  The energy denominators are the
    unperturbed energies of the states after each vertex except the last (ground state E0 = 0).
    Core factor in units of d^2 (r-vertex: d; p-vertex: +i w d when exciting, -i w d when
    de-exciting; seagull: 1, core stays in |0>).  Outer factor: for the pair (f, p) it is
    -(i/2) X if f acts before p (operator product p f), +(i/2) X if after; X = eps.grad f.
    """
    core_excited = False
    photons = set()
    core = sp.Integer(1)
    energies = []
    outer_seq = []
    for j, v in enumerate(order):
        if v["core"] in ("r", "p"):
            exciting = not core_excited
            if v["core"] == "r":
                core *= d
            else:
                core *= (I * w * d) if exciting else (-I * w * d)
            core_excited = not core_excited
        for ph in v["photons"]:
            if ph in photons:
                photons.remove(ph)
            else:
                photons.add(ph)
        if v["outer"] is not None:
            outer_seq.append(v["outer"])
        if j < len(order) - 1:
            energies.append((w if core_excited else 0) + sum(PHOTON_E[p] for p in photons))
    assert not core_excited and not photons, "ordering does not return to the ground state"
    outer = sp.Integer(1)
    if "f" in outer_seq and "p" in outer_seq:
        outer = -I / 2 if outer_seq.index("f") < outer_seq.index("p") else I / 2
    den = sp.Integer(1)
    for e in energies:
        den *= e
    return core, outer, den


def rs_sign(n_vertices):
    """Rayleigh-Schroedinger: each resolvent gives -1/E, so the sign is (-1)^(n-1)."""
    return (-1) ** (n_vertices - 1)


say("N1 part 1: the two-photon exchange of a core and a static outer electron, derived (sympy", sp.__version__, ")")
say("=" * 100)
say("A. Time orderings (exact)")

# --- class T: core p.A (photon k), core p.A (photon k'), outer seagull (photons k and k').
# Sum over ordered pairs (k, k'), with k the photon at the first core vertex: so only orderings
# with the k-vertex before the k'-vertex (the other half is the same set of processes).
V1k = {"core": "p", "photons": ["k"], "outer": None}
V1kp = {"core": "p", "photons": ["kp"], "outer": None}
VSR = {"core": None, "photons": ["k", "kp"], "outer": "sg"}
S_T = 0
nT = 0
for perm in itertools.permutations([V1k, V1kp, VSR]):
    if perm.index(V1k) > perm.index(V1kp):
        continue
    core, outer, den = walk(list(perm))
    S_T += rs_sign(3) * core * outer / den
    nT += 1
S_T = sp.simplify(S_T / d**2)          # in units of d^2; matrix-element magnitudes are separate
target_T = w**2 * 2 * (w + K + Kp) / ((w + K) * (w + Kp) * (K + Kp))
assert nT == 3 and sp.simplify(S_T - target_T) == 0
say(f"  T : {nT} orderings; sum of (core factor)/(energies) = d^2 * {sp.factor(S_T)}")
say("       = w^2 d^2 * 2(w + K + K')/((w + K)(w + K')(K + K'))   [N3's three-ordering sum, recovered]")

# --- class SS: core seagull, outer seagull; both photons in flight.  Unordered pair = 1/2 ordered.
VS0 = {"core": "sg", "photons": ["k", "kp"], "outer": None}
S_SS = 0
for perm in itertools.permutations([VS0, VSR]):
    core, outer, den = walk(list(perm))
    S_SS += rs_sign(2) * core * outer / den
S_SS = sp.simplify(S_SS / 2)           # 1/2: sum over ordered pairs counts each pair twice
assert sp.simplify(S_SS + 1 / (K + Kp)) == 0
say(f"  SS: 2 orderings; sum = {S_SS}   (per ordered pair, after the factor 1/2 for the pair)")

# --- class CT: Coulomb dipole (core r, outer f), core p.A (photon k), outer p.A (photon k).
VC = {"core": "r", "photons": [], "outer": "f"}
V1 = {"core": "p", "photons": ["k"], "outer": None}
V2 = {"core": None, "photons": ["k"], "outer": "p"}
S_CT = 0
nCT = 0
rows = []
for perm in itertools.permutations([VC, V1, V2]):
    core, outer, den = walk(list(perm))
    term = sp.simplify(rs_sign(3) * core * outer / den / d**2)
    rows.append(("".join({id(VC): "C", id(V1): "1", id(V2): "2"}[id(v)] for v in perm), term))
    S_CT += term
    nCT += 1
S_CT = sp.simplify(S_CT)
assert nCT == 6 and sp.simplify(S_CT + 2 / (w + K)) == 0
for name, term in rows:
    say(f"       ordering {name} (first vertex left): {term}")
say(f"  CT: {nCT} orderings; sum = d^2 X * ({S_CT}),  X = eps.grad f   [real: the i's cancel]")

# ----------------------------------------------------------------------------------------------
# B. Gauge structure: the core seagull removes the Thomas-Reiche-Kuhn constant of class T
# ----------------------------------------------------------------------------------------------
say()
say("B. Class T + class SS (exact)")
# Matrix-element magnitudes common to T and SS, per ordered pair: (1/c^4) N^2 N'^2 T_ab T_ab;
# T carries (core) w^2 d^2 * S_T/w^2 ... written per oscillator with d^2 = f/(2w):
per_osc_T = sp.simplify((S_T).subs(d, sp.sqrt(f / (2 * w))))      # S_T already in units of d^2: S_T * d^2
per_osc_T = sp.simplify(S_T * f / (2 * w))
# SS has no core factor; with Sum_n f_n = 1 (TRK) it can be written as Sum_n f_n * S_SS.
TplusSS = sp.factor(sp.simplify(per_osc_T + f * S_SS))
assert sp.simplify(TplusSS + f * K * Kp / ((w + K) * (w + Kp) * (K + Kp))) == 0
say(f"  per oscillator: T -> f * {sp.factor(per_osc_T / f)},  SS -> f * ({S_SS})  (TRK: Sum f = 1)")
say(f"  T + SS = {TplusSS}")
say("  = -f K K'/((w+K)(w+K')(K+K')): the length-gauge (E.d) form; the velocity form's TRK constant is cancelled")
say("    by the core seagull.  RV1's model keeps T only, which is why its far zone has a spurious 1/R^3 term.")

# ----------------------------------------------------------------------------------------------
# C. Wick rotation: the three energy combinations as integrals over imaginary frequency
# ----------------------------------------------------------------------------------------------
say()
say("C. Imaginary-frequency identities (exact integrals)")
yy = sp.symbols("yy", positive=True)


def int_even_rational(expr):
    """Int_0^oo dxi expr(xi^2) for a rational function with simple factors (a^2 + xi^2):
    partial fractions in y = xi^2, then Int_0^oo dxi/(a^2 + xi^2) = pi/(2a).  (SymPy's own
    integrate returns a wrong closed form for the three-factor case; checked numerically below.)"""
    e = sp.apart(sp.together(expr.subs(xi, sp.sqrt(yy))), yy)
    tot = 0
    for term in sp.Add.make_args(e):
        num, den = sp.fraction(sp.factor(term))
        pol = sp.Poly(den, yy)
        assert pol.degree() == 1 and sp.Poly(num, yy).degree() == 0, term
        a2 = pol.all_coeffs()[1] / pol.all_coeffs()[0]
        tot += num / pol.all_coeffs()[0] * sp.pi / (2 * sp.sqrt(a2))
    return sp.simplify(tot)


lhs1 = int_even_rational(K * Kp * xi**2 / ((w**2 + xi**2) * (K**2 + xi**2) * (Kp**2 + xi**2)))
ok1 = sp.simplify(lhs1 * (-2 / sp.pi) - (-K * Kp / ((w + K) * (w + Kp) * (K + Kp)))) == 0
lhs2 = int_even_rational(1 / ((w**2 + xi**2) * (K**2 + xi**2)))
ok2 = sp.simplify(lhs2 * (2 * w / sp.pi) - 1 / (K * (w + K))) == 0
mp.mp.dps = 30
_n1 = mp.quad(lambda t: 6 * t**2 / ((1 + t**2) * (4 + t**2) * (9 + t**2)), [0, mp.inf])
ok3 = abs(_n1 - mp.mpf(sp.N(lhs1.subs({K: 2, Kp: 3, w: 1}), 30))) < mp.mpf(10)**-25
assert ok1 and ok2 and ok3
say("  -K K'/((w+K)(w+K')(K+K')) = -(2/pi) Int_0^oo dxi K K' xi^2/((w^2+xi^2)(K^2+xi^2)(K'^2+xi^2))   [checked]")
say("  1/(K (w+K))               =  (2w/pi) Int_0^oo dxi 1/((w^2+xi^2)(K^2+xi^2))                     [checked]")

# ----------------------------------------------------------------------------------------------
# D. Photon sums -> propagators; the full electric dyadic at imaginary frequency
# ----------------------------------------------------------------------------------------------
say()
say("D. Propagators (exact)")
R, q, u, kk = sp.symbols("R q u kk", positive=True)
# D_ab(q, R) = Int d^3k/(2pi)^3 (delta_ab - khat_a khat_b) e^{ik.R}/(k^2 + q^2): Coulomb-gauge transverse
# propagator at imaginary frequency.  Radial Fourier transforms checked here:
ft1 = sp.integrate(kk * sp.sin(kk * R) / (kk**2 + q**2), (kk, 0, sp.oo)) / (2 * sp.pi**2 * R)
assert sp.simplify(ft1 - sp.exp(-q * R) / (4 * sp.pi * R)) == 0
assert sp.simplify(sp.apart(1 / (kk**2 * (kk**2 + q**2)), kk) - (1 / kk**2 - 1 / (kk**2 + q**2)) / q**2) == 0
say("  FT[1/(k^2+q^2)] = e^{-qR}/(4 pi R);  k_a k_b/(k^2 (k^2+q^2)) = (k_a k_b/q^2)(1/k^2 - 1/(k^2+q^2))   [checked]")
say("  => D = delta e^{-qR}/(4 pi R) + grad grad [(1 - e^{-qR})/(4 pi q^2 R)]")


def radial_dyadic(phi):
    """grad grad phi(R) = A delta + B Rhat Rhat with A = phi'/R, B = phi'' - phi'/R."""
    p1 = sp.diff(phi, R)
    p2 = sp.diff(phi, R, 2)
    return sp.simplify(p1 / R), sp.simplify(p2 - p1 / R)


Fa, Fb = radial_dyadic((1 - sp.exp(-q * R)) / (4 * sp.pi * q**2 * R))
D_iso = sp.simplify(sp.exp(-q * R) / (4 * sp.pi * R) + Fa)
D_rr = sp.simplify(Fb)
# Full electric dyadic of a dipole at imaginary frequency (field E = G.p): G = (grad grad - q^2) e^{-qR}/R
Ga, Gb = radial_dyadic(sp.exp(-q * R) / R)
G_iso = sp.simplify(Ga - q**2 * sp.exp(-q * R) / R)
G_rr = sp.simplify(Gb)
La, Lb = radial_dyadic(1 / R)              # Coulomb (longitudinal, instantaneous) part G_L = grad grad (1/R)
assert sp.simplify(La + 1 / R**3) == 0 and sp.simplify(Lb - 3 / R**3) == 0
# transverse part from the photon sums: G_T = -4 pi q^2 D;  claim: G_T + G_L = G
assert sp.simplify(-4 * sp.pi * q**2 * D_iso + La - G_iso) == 0
assert sp.simplify(-4 * sp.pi * q**2 * D_rr + Lb - G_rr) == 0
say("  G = (grad grad - q^2) e^{-qR}/R (full field of a dipole, q = xi/c);  G_L = grad grad (1/R) = (3 Rhat Rhat - 1)/R^3")
say("  -4 pi q^2 D + G_L = G   [checked]: the transverse photon sum is exactly G_T = G - G_L")


def tr_prod(a1, b1, a2, b2):
    """Tr[(a1 + b1 RR)(a2 + b2 RR)] = 3 a1 a2 + a1 b2 + b1 a2 + b1 b2."""
    return 3 * a1 * a2 + a1 * b2 + b1 * a2 + b1 * b2


GT_iso, GT_rr = -4 * sp.pi * q**2 * D_iso, -4 * sp.pi * q**2 * D_rr
gTT = sp.simplify((R**6 * tr_prod(GT_iso, GT_rr, GT_iso, GT_rr)).subs(q, u / R))
gCT = sp.simplify((R**6 * 2 * tr_prod(GT_iso, GT_rr, La, Lb)).subs(q, u / R))
gLL = sp.simplify(R**6 * tr_prod(La, Lb, La, Lb))
gGG = sp.simplify((R**6 * tr_prod(G_iso, G_rr, G_iso, G_rr)).subs(q, u / R))
P4 = u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3
assert sp.simplify(gGG - 2 * sp.exp(-2 * u) * P4) == 0 and gLL == 6
total = sp.simplify(gTT + gCT)
assert sp.simplify(total - (2 * sp.exp(-2 * u) * P4 - 6)) == 0
say(f"  R^6 Tr G_T^2      = {sp.simplify(sp.expand(gTT))}")
say(f"  R^6 2 Tr G_T G_L  = {sp.simplify(sp.expand(gCT))}")
say(f"  sum               = 2 e^(-2u) (u^4 + 2u^3 + 5u^2 + 6u + 3) - 6 = R^6 (Tr G^2 - Tr G_L^2)   [checked; u = xi R/c]")
say("  The e^(-u) terms (one photon in flight) cancel between T+SS and CT; only two-photon e^(-2u) terms remain.")

# ----------------------------------------------------------------------------------------------
# E. Assembly: prefactors from the mode sums, and the Casimir-Polder form
# ----------------------------------------------------------------------------------------------
say()
say("E. Assembly (exact prefactors)")
# Mode sums: Sum_k N_k^2 T_ab(khat) e^{ik.R} h(K) = 2 pi c Int d^3k/(2pi)^3 T_ab e^{ik.R} h(c k)/k.
#  (i)  h = K/(K^2 + xi^2):   = 2 pi c * c Int .../(c^2 k^2 + xi^2) = 2 pi D(xi/c)
#  (ii) h = 1/(K^2 + xi^2) * (1/K)*K ... used for CT through C's second identity, giving (1/c^2) D(xi/c)
# Class T + SS, per oscillator, from B and C:
#   E = (1/c^4) Sum_{k,k'} N^2 N'^2 T T * [-(2/pi) Int dxi f K K' xi^2/((w^2+xi^2)(K^2+xi^2)(K'^2+xi^2))]
#     = -(2/pi)(1/c^4) Int dxi xi^2 alpha(i xi) Tr[(2 pi D)^2]
A_TSS = sp.simplify(-(2 / sp.pi) / c**4 * (2 * sp.pi)**2)
# CT, per oscillator: E = (1/c^2) Sum_k N^2 d^2 T_il dfi/dRl e^{ikR} * (-2/(w + K))
#   N^2/(w+K) = (2 pi c/(V k))/(w+K) = (2 pi c^2/V)/(K (w+K)) = (2 pi c^2/V)(2w/pi) Int dxi 1/((w^2+xi^2)(K^2+xi^2))
#   Sum_k (1/V) T e^{ikR}/(c^2 k^2 + xi^2) = (1/c^2) D(xi/c);  d^2 = f/(2w);  grad f = -G_L
A_CT = sp.simplify((1 / c**2) * (f / (2 * w)) * (-2) * (2 * sp.pi * c**2) * (2 * w / sp.pi) / c**2 * (-1) / f)
say(f"  E_T+SS = ({A_TSS}) Int_0^oo dxi xi^2 alpha_A(i xi) Tr[D(xi/c, R)^2]")
say(f"  E_CT   = ({A_CT}) Int_0^oo dxi alpha_A(i xi) Tr[D(xi/c, R) G_L]")
# Compare with the Casimir-Polder form  E = -(1/(2 pi)) Int dxi alpha_A(i xi) alpha_B(i xi) Tr[G G - G_L G_L],
# alpha_B(i xi) = 1/xi^2 (free charge: the Thomson response), G_T = -4 pi (xi/c)^2 D
cp_TSS = sp.simplify(-(1 / (2 * sp.pi)) * (1 / xi**2) * (4 * sp.pi * xi**2 / c**2)**2)
cp_CT = sp.simplify(-(1 / (2 * sp.pi)) * (1 / xi**2) * 2 * (-4 * sp.pi * xi**2 / c**2))
assert sp.simplify(cp_TSS - A_TSS * xi**2) == 0 and sp.simplify(cp_CT - A_CT) == 0
say("  Both equal the Casimir-Polder form with the free-charge (Thomson) response alpha_B(i xi) = 1/xi^2:   [checked]")
say("    E(R) = -(1/(2 pi)) Int_0^oo dxi alpha_A(i xi) xi^-2 [Tr G^2 - Tr G_L^2]")
say("         = -(1/(pi R^6)) Int_0^oo dxi alpha_A(i xi) xi^-2 [e^(-2u) (u^4 + 2u^3 + 5u^2 + 6u + 3) - 3],  u = xi R/c")

# ----------------------------------------------------------------------------------------------
# F. Equality with the Au-Feinberg-Sucher potential, as a function (Mellin transform in R)
# ----------------------------------------------------------------------------------------------
say()
say("F. Equality with the printed potential (arXiv:1007.1440v1 eq. ION-ALL; RV2's transcription), one oscillator")
z = sp.symbols("z")
xx = sp.symbols("x", positive=True)
# AFS: V(r) = (1/pi) alpha Int_0^oo dk k^4 F(k) I(k r), F = f/(w (w + k/alpha)), alpha = 1/c, a.u.
#   Mellin in r: Int r^(z-1) I(k r) dr = k^-z M_I(z);  Int_0^oo dk k^(4-z)/(w + c k) = c^(z-5) w^(4-z) pi/sin(pi (5 - z))
# Mine: E(R) = -(1/pi) Int dxi alpha(i xi) xi^-2 R^-6 g(xi R/c), g(u) = e^(-2u) P4(u) - 3
#   Mellin in R: Int R^(z-7) g(xi R/c) dR = (c/xi)^(z-6) M_g(z-6);  Int dxi f xi^(4-z)/(w^2+xi^2) = f w^(3-z) (pi/2)/sin(pi(5-z)/2)
Ms = lambda a: sp.gamma(a) * sp.sin(sp.pi * a / 2) / 2**a        # Int x^(a-1) sin 2x dx (continued)
Mc = lambda a: sp.gamma(a) * sp.cos(sp.pi * a / 2) / 2**a        # Int x^(a-1) cos 2x dx (continued)
M_I = Ms(z - 2) - 5 * Ms(z - 4) + 3 * Ms(z - 6) + 2 * Mc(z - 3) - 6 * Mc(z - 5)
# M_g(v) = Int u^(v-1) [e^(-2u) P4(u) - 3] du, -2 < Re v < 0: Gamma terms (the constant continues to 0)
v = sp.symbols("v")
M_g = sum(cf * sp.gamma(v + n) / 2**(v + n) for n, cf in enumerate([3, 6, 5, 2, 1]))
V_AFS = (1 / (sp.pi * c)) * (f / w) * c**(z - 5) * w**(4 - z) * sp.pi / sp.sin(sp.pi * (5 - z)) * M_I
V_mine = -(1 / sp.pi) * f * w**(3 - z) * (sp.pi / 2) / sp.sin(sp.pi * (5 - z) / 2) * c**(z - 6) * M_g.subs(v, z - 6)
ratio = sp.simplify(sp.gammasimp(sp.simplify(V_mine / V_AFS)))
say(f"  Mellin transforms in R, strip 4 < Re z < 5:  ratio (mine / printed) after gammasimp = {ratio}")
mp.mp.dps = 40
num_ok = True
for zv in [mp.mpf("4.3"), mp.mpf("4.71"), mp.mpc("4.5", "2.2"), mp.mpc("4.2", "-7.5"), mp.mpc("4.9", "0.3")]:
    zz = sp.Float(str(zv.real), 40) + sp.I * sp.Float(str(zv.imag), 40)
    rr = complex(sp.N((V_mine / V_AFS).subs({z: zz, f: 1, w: sp.Rational(3, 7), c: sp.Rational(137, 1)}), 35))
    say(f"    z = {mp.nstr(zv, 6)}: ratio = {rr.real:.15f} {rr.imag:+.2e} i")
    num_ok = num_ok and abs(rr - 1) < 1e-25
assert num_ok and ratio == 1
say("  => for every oscillator, hence for any core spectrum: E_T + E_SS + E_CT = V_IonEl(R) of Au, Feinberg and Sucher   [checked]")
say("     (two Mellin transforms that agree on a strip define the same function: the identity holds for all R.)")
# also check numerically at one radius, directly (no Mellin): one oscillator w = 1/2, c = 137, R = 3/(1/2)/... (u-scale ~ 1)
mp.mp.dps = 30
cv, wv, Rv = mp.mpf(137), mp.mpf("0.5"), mp.mpf(300)


def E_mine(Rr):
    gfun = lambda uu: mp.exp(-2 * uu) * (uu**4 + 2 * uu**3 + 5 * uu**2 + 6 * uu + 3) - 3
    def integrand(x_):
        uu = x_ * Rr / cv
        if uu < mp.mpf("1e-3"):
            gv = -uu**2 + uu**4 - mp.mpf(16) / 15 * uu**5 + mp.mpf(2) / 3 * uu**6   # series of g(u), 6 terms
        else:
            gv = gfun(uu)
        return (1 / (wv**2 + x_**2)) / x_**2 * gv
    return -(1 / (mp.pi * Rr**6)) * mp.quad(integrand, [0, cv / Rr, 10 * cv / Rr, mp.inf])


def E_afs(Rr):
    # (1/pi) alpha Int dk k^4 f/(w (w + k c)) I(k R): rotate to imaginary k (k = i kappa) for the e^{2ikR}
    # part, which is what the printed lim_{mu->0} e^{-mu k} prescription selects; done numerically with quadosc.
    Ifun = lambda X: mp.sin(2 * X) * (X**-2 - 5 * X**-4 + 3 * X**-6) + mp.cos(2 * X) * (2 * X**-3 - 6 * X**-5)
    Iser = lambda X: mp.mpf(22) / 15 / X - mp.mpf(44) / 105 * X     # two terms of the small-x series of I(x)
    def integ(k_):
        X = k_ * Rr
        Iv = Iser(X) if X < mp.mpf("0.02") else Ifun(X)
        return k_**4 / (wv * (wv + k_ * cv)) * Iv
    return (1 / (mp.pi * cv)) * mp.quadosc(integ, [0, mp.inf], omega=2 * Rr)


em, ea = E_mine(Rv), E_afs(Rv)
say(f"  direct check at one point (w = 1/2, c = 137, R = 300): mine {mp.nstr(em, 15)}, printed formula {mp.nstr(ea, 15)},"
    f" rel. diff {mp.nstr(abs(em / ea - 1), 3)}")
assert abs(em / ea - 1) < 1e-8

# ----------------------------------------------------------------------------------------------
# G. Which diagram class carries which limit
# ----------------------------------------------------------------------------------------------
say()
say("G. Small-u and large-u behaviour of each class's kernel (exact series); u = xi R/c")
# Velocity-form T alone (RV1's model) = (T + SS) - SS; SS's kernel: E_SS = -(8 pi/c^4) Int dxi Tr D^2 * (xi^2 * (1/xi^2))
#   i.e. SS has 'response' 1/xi^2 in place of alpha_A: R^6 Tr G_T^2 / u^4 * ... ; we give the series of the bracket per class.
ser_TT = sp.series(gTT, u, 0, 7).removeO()
ser_CT = sp.series(gCT, u, 0, 7).removeO()
say(f"  R^6 Tr G_T^2 (T + SS)  = {sp.expand(ser_TT)} + O(u^7)")
say(f"  R^6 2Tr G_T G_L (CT)   = {sp.expand(ser_CT)} + O(u^7)")
say(f"  sum                    = {sp.expand(ser_TT + ser_CT)} + O(u^7)")
lim_TT = sp.limit(gTT, u, sp.oo)
lim_CT = sp.limit(gCT, u, sp.oo)
say(f"  u -> oo: T+SS -> {lim_TT}, CT -> {lim_CT}, sum -> {lim_TT + lim_CT}  (exponentials drop)")
say("  Reading (energy E = -(1/(pi R^6)) Int dxi alpha_A xi^-2 [bracket/2]):")
say("   - u^2 term (gives alpha^2/(Z^2 R^4), the Breit-Coulomb term): CT only.")
say("   - u^4 term (alpha^6, Z^2 alpha^4/(3 R^2) with S(1)): T+SS gives 3/2 of it ... see the coefficients above;")
say("     CT's u^4 coefficient is the rest.  The u^5 term carries the alpha^7 logarithm (88/45 in total).")
c4_TT = sp.Rational(sp.expand(ser_TT).coeff(u, 4))
c4_CT = sp.Rational(sp.expand(ser_CT).coeff(u, 4))
c5_TT = sp.nsimplify(sp.expand(ser_TT).coeff(u, 5))
c5_CT = sp.nsimplify(sp.expand(ser_CT).coeff(u, 5))
say(f"   u^4: T+SS {c4_TT}, CT {c4_CT}, total {c4_TT + c4_CT}  -> share of the alpha^6 term: T+SS {c4_TT/(c4_TT+c4_CT)}, CT {c4_CT/(c4_TT+c4_CT)}")
say(f"   u^5: T+SS {c5_TT}, CT {c5_CT}, total {c5_TT + c5_CT}  -> share of the alpha^7 logarithm: T+SS {c5_TT/(c5_TT+c5_CT)}, CT {c5_CT/(c5_TT+c5_CT)}")

# ----------------------------------------------------------------------------------------------
# H. The limits, from this derivation's own formula (exact Mellin analysis), class by class
# ----------------------------------------------------------------------------------------------
say()
say("H. Limits from the derived formula (exact).  Z = 1 core; s = alpha R; U(s) = pi R E/alpha^5, so that")
say("   U(s) = -s^-5 Int_0^oo dxi rho(xi) xi^-2 b(xi s),  b = half the class's R^6-trace, rho = the class's response:")
say("   T+SS: rho = alpha_A, b = R^6 Tr G_T^2/2;  CT: rho = alpha_A, b = R^6 Tr G_T G_L;  SS alone: rho = 1/xi^2 (TRK);")
say("   T alone (RV1's mechanism): rho = alpha_A - 1/xi^2 (velocity form).  Sum rules of H(1s), hartree:")
say("   S(-1) = 2, S(0) = 1, S(1) = 2/3, S(2) = 4/3, alpha(0) = S(-2) = 9/2, ln k0 = Sum f w^2 ln w/S(2) + ln 2 (k0 in Ry).")
uu = sp.symbols("uu", positive=True)
vv = sp.symbols("vv")
b_TT = sp.expand(gTT / 2)
b_CT = sp.expand(gCT / 2)
b_TOT = sp.expand(sp.exp(-2 * u) * P4 - 3)
assert sp.simplify(b_TT + b_CT - b_TOT) == 0


def mellin_b(bexpr):
    """Int_0^oo u^(v-1) b(u) du, continued: e^(-a u) u^n -> Gamma(v+n)/a^(v+n); pure powers -> 0."""
    tot = 0
    for term in sp.Add.make_args(sp.expand(sp.powsimp(sp.expand(bexpr)))):
        coeff, rest = term.as_independent(u)
        n, a = sp.Integer(0), sp.Integer(0)
        for fac in sp.Mul.make_args(rest):
            if fac.func == sp.exp:
                a += -sp.Poly(fac.args[0], u).coeff_monomial(u)
            elif fac == u:
                n += 1
            elif fac.is_Pow and fac.base == u:
                n += fac.exp
            elif fac == 1:
                pass
            else:
                raise ValueError(fac)
        if a == 0:
            continue
        tot += coeff * sp.gamma(vv + n) / a**(vv + n)
    return tot


Mb = {"T+SS": mellin_b(b_TT), "CT": mellin_b(b_CT), "total": mellin_b(b_TOT)}
# numerical check of the continuation at one point inside each class's strip (-2 < v < 0 for total)
_bt = sp.lambdify(u, b_TOT, "mpmath")
_bs = sp.lambdify(u, sp.series(b_TOT, u, 0, 12).removeO(), "mpmath")
mp.mp.dps = 30
_num = mp.quad(lambda t: t**(-mp.mpf("1.5")) * (_bt(t) if t > mp.mpf("0.05") else _bs(t)), [0, 0.05, 1, 10, mp.inf])
assert abs(_num - mp.mpf(sp.N(Mb["total"].subs(vv, sp.Rational(-1, 2)), 30))) < mp.mpf(10)**-14
say("   Mellin transforms M_b(v) of the brackets: Gamma functions (continuation checked numerically at v = -1/2).")


def fp_and_res(expr, v0):
    ser = sp.series(expr.subs(vv, v0 + sp.Symbol("e")), sp.Symbol("e"), 0, 1).removeO()
    e_ = sp.Symbol("e")
    return sp.simplify(ser.coeff(e_, -1)), sp.simplify(sp.expand(ser.coeff(e_, 0)))


S2 = sp.Rational(4, 3)
gam = sp.EulerGamma
lim = {}
# alpha^7: U ~ (P ln s + P ln(k0/2) + P c), P = -(residue of M_b at v = -5) * S(2), c = FP/(-residue)
for name in ("T+SS", "CT", "total"):
    res5, fp5 = fp_and_res(Mb[name], -5)
    P = sp.simplify(-res5 * S2)
    cc = sp.simplify(sp.expand(fp5 / (-res5)))
    lim[name] = (P, cc)
    say(f"   alpha^7, {name:5s}: U -> ({P}) [ln s + ln(k0/2) + c],  c = {cc} = {sp.N(cc, 15)}")
assert lim["total"][0] == sp.Rational(88, 45)
assert sp.simplify(lim["total"][1] - (sp.log(2) + gam - sp.Rational(193, 165))) == 0
assert lim["T+SS"][0] == sp.Rational(80, 45)
assert sp.simplify(lim["T+SS"][1] - (sp.Rational(11, 10) * sp.log(2) + gam - sp.Rational(17, 15))) == 0
say("   => total: (88/45)[ln(alpha R) + ln(k0/2) + ln 2 + gamma - 193/165]  (Z = 1).  For charge Z: (88 Z^4/(45 pi R)) alpha^7 m x")
say("      [ln(2 alpha R) + gamma - 193/165 + ln(Z^2 k0/2)]: the published three-body term of E_exch (PYP20, X1: 88/45 and")
say("      -193/165) with the low-energy partner ln(Z^2 k0/2).   [checked, exact]")
say("   => T (RV1's mechanism; SS has no 1/R term): 80/88 of the logarithm with RV1's constant (11/10) ln 2 + gamma - 17/15   [checked]")
P_CT, c_CT = lim["CT"]
say(f"   => CT, the Coulomb-transverse exchange: 8/88 of the logarithm, constant {c_CT} = {sp.N(c_CT, 12)}")
# alpha^4, alpha^6 (poles of M_b at v = -2, -4 with A(z) regular there), alpha^5 (pole of A at z = 3)
for name in ("T+SS", "CT", "total"):
    r2, _ = fp_and_res(Mb[name], -2)
    r4, _ = fp_and_res(Mb[name], -4)
    r3, m3 = fp_and_res(Mb[name], -3)
    assert r3 == 0                              # the Gamma poles cancel: M_b is regular at v = -3
    # U ⊃ -r2 * (pi/2) S(-1) / s^3 ... signs: -s^-5 Int rho xi^-2 [r2 u^2] -> -r2 s^-3 Int rho = -r2 (pi/2) S(-1)/s^3
    a4 = sp.simplify(-r2 * sp.pi / 2 * 2)
    a6 = sp.simplify(-r4 * (-sp.pi / 2) * sp.Rational(2, 3))
    a5 = sp.simplify(-m3)                      # 1/xi^2 tail of alpha_A (S(0) = 1): -s^-2 M_b(-3)
    lim[name + "_pow"] = (a4, a5, a6)
    say(f"   powers, {name:5s}: U ⊃ ({a4})/s^3 + ({a5})/s^2 + ({a6})/s")
# SS alone: rho = 1/xi^2 exactly -> U_SS = -M_bTT(-3)/s^2 for all s (a pure 1/R^3 potential)
a5_SS = sp.simplify(-fp_and_res(Mb["T+SS"], -3)[1])
say(f"   SS alone: U_SS(s) = ({a5_SS})/s^2 exactly, i.e. E_SS = ({a5_SS}/pi) alpha^3/R^3 at every R")
tot_pow = lim["total_pow"]
assert tot_pow[0] == sp.pi and sp.simplify(tot_pow[1] + sp.Rational(7, 6)) == 0 and sp.simplify(tot_pow[2] - sp.pi / 3) == 0
say("   => total: pi/s^3 - (7/6)/s^2 + (pi/3)/s: alpha^2/(Z^2 R^4), -(7/(6 pi)) alpha^3/R^3, Z^2 alpha^4/(3 R^2)   [checked;")
say("      the alpha^6 term is the first of the three limits N1 asks for]")
say(f"      class split: alpha^4: CT {lim['CT_pow'][0]}/pi of pi; alpha^5: SS {a5_SS}, CT {lim['CT_pow'][1]}, T 0 (its response has no 1/xi^2 tail);")
say(f"      alpha^6: T {lim['T+SS_pow'][2]}, CT {lim['CT_pow'][2]} (of pi/3)")
# far zone: U ~ -alpha(0) M_b(-1)/s^4 (+ SS's exact 1/s^2 for the T/SS split)
alpha0 = sp.Rational(9, 2)
for name in ("T+SS", "CT", "total"):
    r1, mb1 = fp_and_res(Mb[name], -1)
    assert r1 == 0
    lim[name + "_far"] = mb1
    say(f"   far zone, {name:5s}: U -> ({sp.simplify(-mb1)}) alpha(0)/s^4  [E -> ({sp.simplify(-mb1)}/pi) alpha alpha_d/R^5]")
assert sp.simplify(lim["total_far"] + sp.Rational(11, 4)) == 0
say("   => total far zone: +(11/(4 pi)) alpha alpha_d/R^5, Kelsey and Spruch (third limit)   [checked]; no 1/R^3 term.")
say(f"      T alone (RV1) = (T+SS) - SS: far zone ({sp.simplify(-lim['T+SS_far'])}/pi) alpha alpha_d/R^5 and ({sp.simplify(-a5_SS)}/pi) alpha^3/R^3"
    f"  [RV1/N3: -5/(4 pi) and +1/(2 pi)]")
assert sp.simplify(-lim["T+SS_far"] + sp.Rational(5, 4)) == 0 and sp.simplify(-a5_SS - sp.Rational(1, 2)) == 0
say(f"      CT: ({sp.simplify(-lim['CT_far'])}/pi) alpha alpha_d/R^5; SS: ({a5_SS}/pi) alpha^3/R^3, which cancels T's spurious 1/R^3.")

res = {
    "limits_exact": {k: [str(x) for x in v] if isinstance(v, tuple) else str(v) for k, v in lim.items()},
    "S_T": str(sp.factor(S_T)), "S_SS": str(S_SS), "S_CT": str(S_CT), "T_plus_SS_per_oscillator": str(TplusSS),
    "kernel_TT_R6": str(sp.simplify(sp.expand(gTT))), "kernel_CT_R6": str(sp.simplify(sp.expand(gCT))),
    "kernel_total_R6": "2*exp(-2*u)*(u**4 + 2*u**3 + 5*u**2 + 6*u + 3) - 6",
    "energy_formula": "E(R) = -(1/(2 pi)) Int_0^oo dxi alpha_A(i xi) xi^-2 [Tr G^2 - Tr G_L^2], a.u., u = xi R/c",
    "mellin_ratio_mine_over_AFS": str(ratio),
    "direct_check_R300": {"mine": mp.nstr(em, 20), "printed": mp.nstr(ea, 20)},
    "series_u4": {"T+SS": str(c4_TT), "CT": str(c4_CT)}, "series_u5": {"T+SS": str(c5_TT), "CT": str(c5_CT)},
}
json.dump(res, open(os.path.join(HERE, "n1_kernel_derivation.json"), "w"), indent=1)
open(os.path.join(HERE, "n1_kernel_derivation_output.txt"), "w").write("\n".join(OUT) + "\n")
