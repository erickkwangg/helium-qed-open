"""W5 stage D6, part 4: E_5 + E_6 and the kappa part of E_12 of E_SE's high-energy part.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D6; section 22 records this
part). Derived here without using the printed E_5, E_6, H_5 + H_6, eq. nabla1V or H_12 + H_13.

What these rows are (PYP21r = arXiv:2012.00503v2, Table tab:Ei1 for the split, which is not derived
here). The vertices are terms of the NRQED Hamiltonian delta H_1 (eq. trafo3, lines 287-304), taken as
input (m = 1; e the electron charge, e^2 = 4 pi alpha; V = e A^0, so e E = -grad V for the Coulomb field):
    magnetic      -(e/4)(1 + kappa) sigma^{ij} B^{ij},  B^{ij} = d^i A^j - d^j A^i
    spin-orbit    -(e/8)(1 + 2 kappa) sigma^{ij} {E^i, pi^j},  pi = p - e A
    E^2 term      (kappa^2 + kappa + 1) e^2 E^2 / 8
  * The spin-orbit term with pi = p - e A has the seagull part (e^2/4)(1 + 2 kappa) sigma^{ij} E^i A^j
    (E and A commute). With e E = -G, G = grad_a V at the electron a that carries it, its coefficient of
    e A^j is -(1/4)(1 + 2 kappa) sigma_a^{ij} G^i.
  * E_5 + E_6: one transverse photon (Coulomb gauge) between that seagull on electron a and the magnetic
    vertex on electron b, at retardation order zero, with kappa on either vertex once: the kappa-linear
    part of (1 + 2 kappa)(1 + kappa), 3 kappa. Both time orderings and both assignments (a, b) = (1, 2),
    (2, 1). G = grad_a V contains the nucleus' field and the other electron's.
  * E_12: the kappa-linear part of the E^2 term, (kappa/8) sum_a (grad_a V)^2.

How (exact, SymPy):
  1. Time-ordered perturbation theory with one photon of momentum k, mode factor 1/sqrt(2|k|),
     polarization sum delta_perp^{ij}(k), resolvent 1/(E0 - H0 - |k|) -> -1/|k| (order zero; both
     vertices depend on positions and spins only). Ordering 1: b emits (e^{-ik.r_b}), a absorbs; ordering
     2: a emits, b absorbs, then k -> -k so both multiply e^{ik.(r_a - r_b)}. The tensors are explicit in
     d = 3, 4, 5, 6 with symbolic k and G; spin average sigma_a^{ab} sigma_b^{cd} -> sigma1.sigma2
     (delta^ac delta^bd - delta^ad delta^bc)/(d(d - 1)) (d6_e1_e16.contract; sigma1.sigma2 =
     sigma1^{ij} sigma2^{ij}, = 2 on a triplet at d = 3).
  2. int d^dk/(2 pi)^d (k^i/k^2) e^{ik.r} = -i d^i C_d(r), C_d(r) = Gamma(d/2 - 1)/(4 pi^{d/2} r^{d-2})
     (the d-dimensional Coulomb Green's function, checked here by Gauss' law). In PYP21r's notation
     [alpha/r]_eps = e^2 C_d(r), [alpha r/r^3]_eps = -grad [alpha/r]_eps, [Z alpha r_1/r_1^3]_eps =
     grad_1 [Z alpha/r_1]_eps... with V = -[Z alpha/r_1]_eps - [Z alpha/r_2]_eps + [alpha/r]_eps:
     grad_1 V = N_1 - F, N_1 = [Z alpha r_1/r_1^3]_eps, F = [alpha r/r^3]_eps (r = r_1 - r_2).
  3. The electron-electron square F^2 in momentum space, by the convolution
     -e^4 int k.(q - k)/(k^2 (q - k)^2) = -e^4 (q^2/2) I_d(1,1) (scaleless parts vanish), with I_d(1,1)
     from Feynman parameters, and checked against the direct d-dimensional Fourier transform of
     r^{-2(d-1)}. PYP21r's convention (line 341: a factor (4 pi)^eps Gamma(1 + eps) is pulled out of
     each loop integral) is applied to this one integral; the result is written as
     -pi^2 alpha^2 g(eps) q^{1 - 2 eps} with g exact, and expanded.
  4. kappa from stage D1 (d1_form_factors.json, exact in eps, alpha/pi units); d = 3 - 2 eps.

Checks without the paper (all must pass): the Fermi contact term from two tree magnetic vertices with the
same exchange code (-(e^2/(4d)) sigma1.sigma2, textbook at d = 3); the two orderings equal; the
coefficient is c_a c_b/(8 d) times a fixed tensor form in every d (no other structure); the
isotropic-average trace formula (d6_e14); Gauss' law for C_d; I_d(1,1) by two routes, exactly in d.

Output: helium/w5/d6_e5_e6_output.txt and d6_e5_e6.json (exact strings).
Run:  python helium/w5/d6_e5_e6.py   (a few seconds)

This script compares nothing with the printed rows; compare_d6e.py does that, after this output is
pushed.
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d6_e1_e16 as d62  # noqa: E402
import d6_e9_e11 as d6  # noqa: E402
import d6_e14  # noqa: E402

I = sp.I
R = sp.Rational
EPS = d6.EPS
KAP = d6.KAP
DSYM = sp.Symbol("d", positive=True)
CA, CB = sp.symbols("c_a c_b")
QM = sp.Symbol("q", positive=True)      # |q| in momentum space


# ------------------------------------------------------------------------------------------------
# 1. Vertices (coefficient of e and of the polarization component eps^j). S[(j, a, b)] = coefficient of
#    sigma^{ab} for polarization j, as in d6_e1_e16.vertex.


def mag(c, kvec, d):
    """-(e/4) c sigma^{ab} B^{ab} = -(e/2) c sigma^{ab} d^a A^b; mode e^{i kvec.r}: d^a -> i kvec^a."""
    S = {}
    for j in range(d):
        for a in range(d):
            if a != j:
                S[(j, a, j)] = S.get((j, a, j), 0) - c * I * kvec[a] / 2
    return S


def seagull(c, G, d):
    """(e^2/4) c sigma^{ij} E^i A^j with e E = -G: coefficient of e eps^j is -(c/4) sigma^{ij} G^i."""
    S = {}
    for j in range(d):
        for i in range(d):
            if i != j:
                S[(j, i, j)] = S.get((j, i, j), 0) - c * G[i] / 4
    return S


def exchange0(va, vb, k, d):
    """Order-zero exchange of one transverse photon between vertex va (electron a) and vb (electron b);
    va, vb are functions of the mode's wavevector at that electron. Returns (ordering 1, ordering 2 after
    k -> -k), each the sigma1.sigma2 coefficient of U/e^2 multiplying e^{i k.(r_a - r_b)}, and the
    spin-independent parts (must be zero here)."""
    k2 = d62.dot(k, k)
    mk = [-x for x in k]
    zeros = [0] * d
    # ordering 1: b emits (mode e^{-ik.r_b}), a absorbs (e^{ik.r_a}); factor (1/(2|k|)) (-1/|k|)
    si1, ss1 = d62.contract((zeros, va(k)), (zeros, vb(mk)), k, d)
    o1 = -ss1 / k2 / (2 * k2)                 # contract() put a factor k^2 into the projector
    # ordering 2: a emits (e^{-ik.r_a}), b absorbs (e^{ik.r_b}); multiplies e^{-ik.(r_a - r_b)}
    si2, ss2 = d62.contract((zeros, va(mk)), (zeros, vb(k)), k, d)
    o2 = -ss2 / k2 / (2 * k2)
    o2 = o2.subs({x: -x for x in k}, simultaneous=True)
    return sp.cancel(o1), sp.cancel(o2), (sp.expand(si1), sp.expand(si2))


# ------------------------------------------------------------------------------------------------
# 2. d-dimensional integrals


def coulomb_green(d):
    return sp.gamma(d / 2 - 1) / (4 * sp.pi ** (d / 2))       # C_d(r) = this / r^(d-2)


def gauss_check():
    """-grad^2 C_d = delta^d: the flux -Omega_d r^{d-1} dC_d/dr through a sphere is 1 for every d."""
    d = DSYM
    omega = 2 * sp.pi ** (d / 2) / sp.gamma(d / 2)
    flux = omega * (d - 2) * coulomb_green(d)
    return sp.simplify(sp.gammasimp(flux) - 1) == 0


def bubble(d):
    """I_d(1,1) = int d^dk/(2 pi)^d 1/(k^2 (q - k)^2) = this x (q^2)^(d/2 - 2), by Feynman parameters."""
    return sp.gamma(2 - d / 2) / (4 * sp.pi) ** (d / 2) * sp.beta(d / 2 - 1, d / 2 - 1)


def f2_convolution(d):
    """F.F in momentum space over e^4: -(q^2/2) I_d(1,1) -> coefficient of q^(d - 2)."""
    return -bubble(d) / 2


def f2_direct(d):
    """F.F = e^4 |grad C_d|^2 = e^4 [Gamma(d/2)/(2 pi^{d/2})]^2 r^{-2(d-1)}, Fourier transformed with
    int d^dr e^{-iq.r} r^{-a} = pi^{d/2} 2^{d-a} Gamma((d-a)/2)/Gamma(a/2) q^{a-d}: coefficient of q^(d-2)."""
    a = 2 * (d - 1)
    amp = (sp.gamma(d / 2) / (2 * sp.pi ** (d / 2))) ** 2
    return amp * sp.pi ** (d / 2) * 2 ** (d - a) * sp.gamma((d - a) / 2) / sp.gamma(a / 2)


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    out("W5 stage D6, part 4: E_5 + E_6 and the kappa part of E_12 (derived; the printed rows not used)")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    out("")
    checks = {}

    # --- the exchange, explicit in d -------------------------------------------------------------
    out("1. One transverse photon, order zero, seagull (c_a) on electron a, magnetic vertex (c_b) on b:")
    out("   sigma1.sigma2 coefficient of U/e^2 multiplying e^{ik.(r_a - r_b)}, divided by i (G.k)/k^2")
    coeff_by_d = {}
    for d in (3, 4, 5, 6):
        k = d6.vec("k", d)
        G = d6.vec("G", d)
        o1, o2, si = exchange0(lambda kv: seagull(CA, G, d), lambda kv: mag(CB, kv, d), k, d)
        checks[f"no_spin_independent_part_d{d}"] = si == (0, 0)
        checks[f"orderings_equal_d{d}"] = sp.simplify(o1 - o2) == 0
        tot = sp.cancel(o1 + o2)
        form = I * d62.dot(G, k) / d62.dot(k, k)
        X = sp.cancel(tot / form)
        checks[f"single_tensor_form_d{d}"] = X.free_symbols <= {CA, CB}
        coeff_by_d[d] = X
        out(f"   d = {d}: {X}")
        # Fermi contact with the same code: two tree magnetic vertices
        f1, f2, fsi = exchange0(lambda kv: mag(1, kv, d), lambda kv: mag(1, kv, d), k, d)
        checks[f"fermi_contact_d{d}"] = sp.simplify(f1 + f2 + R(1, 4 * d)) == 0 and fsi == (0, 0)
    Xd = sp.factor(coeff_by_d[3] * 3 / DSYM)
    checks["coefficient_is_c_a_c_b_over_8d_form"] = all(
        sp.simplify(coeff_by_d[d] - Xd.subs(DSYM, d)) == 0 for d in coeff_by_d)
    out(f"   all d: {Xd}   (the Fermi-contact check gives -sigma1.sigma2/(4d) in d = 3..6)")
    for d in (3, 4, 5):
        checks[f"isotropic_average_trace_formula_d{d}"] = d6_e14.isotropic_average_check(d)

    # --- to position space ------------------------------------------------------------------------
    # U/e^2 = i Xd (G.k)/k^2 e^{ik.r_ab}  ->  Xd G.grad C_d(r_ab);  e^2 grad C_d(r_ab) = -F_ab
    # => U = -Xd sigma1.sigma2 G_a.F_ab, G_a = N_a - F_ab
    out("")
    out("2. Position space: U(a, b) = -[" + str(Xd) + "] sigma1.sigma2 G_a.F_ab, G_a = grad_a V = N_a - F_ab;")
    out("   summed over (a, b) = (1, 2), (2, 1):  X_cross {N_1.F + (1<->2)} + X_ee F.F  (F = [alpha r/r^3]_eps,")
    out("   N_1 = [Z alpha r_1/r_1^3]_eps; N_2.F_21 is the (1<->2) image of N_1.F)")
    checks["gauss_law_C_d"] = gauss_check()
    c56 = sp.expand(Xd.subs({CA: 1 + 2 * KAP, CB: 1 + KAP}))
    c56_kappa = sp.expand(c56.coeff(KAP, 1) * KAP)
    c56_tree = sp.expand(c56.coeff(KAP, 0))
    x_cross = -c56_kappa
    x_ee = 2 * c56_kappa
    out(f"   (1 + 2 kappa)(1 + kappa) -> kappa-linear part {sp.factor(c56_kappa)}, tree part {sp.factor(c56_tree)}")
    out(f"   E_5 + E_6: X_cross = {sp.factor(x_cross)},  X_ee = {sp.factor(x_ee)}")

    # --- the electron-electron square in momentum space ---------------------------------------------
    d = DSYM
    conv, direct = f2_convolution(d), f2_direct(d)
    checks["F2_convolution_equals_direct_FT"] = sp.simplify(sp.gammasimp(conv / direct) - 1) == 0
    checks["F2_two_routes_numeric"] = all(
        abs(complex(sp.N(conv.subs(d, dv) - direct.subs(d, dv), 30))) < 1e-25 for dv in (R(5, 2), R(29, 10), R(7, 2)))
    loop = (4 * sp.pi) ** EPS * sp.gamma(1 + EPS)
    # F.F -> e^4 conv q^(d-2) / loop = -pi^2 alpha^2 g(eps) q^(1 - 2 eps); e^4 = 16 pi^2 alpha^2
    g = sp.simplify(-16 * conv.subs(d, 3 - 2 * EPS) / loop)
    gser = sp.series(g, EPS, 0, 2).removeO()
    g0 = sp.simplify(gser.coeff(EPS, 0))
    g1 = sp.simplify(sp.expand_log(gser.coeff(EPS, 1), force=True))
    checks["g_series_numeric"] = abs(float(sp.N(g.subs(EPS, R(1, 10 ** 6)) - (g0 + g1 * R(1, 10 ** 6)), 30))) < 1e-10
    checks["g(0) = 1"] = g0 == 1
    out("")
    out("3. F.F in momentum space (one loop factor (4 pi)^eps Gamma(1 + eps) pulled out):")
    out(f"   F.F -> -pi^2 alpha^2 g(eps) q^(1 - 2 eps),  g(eps) = {g}")
    out(f"   g = {g0} + ({g1}) eps + O(eps^2);  so F.F -> -pi^2 alpha^2 [1 + eps ({g1} - 2 ln q)] q + O(eps^2)")
    out("   (grad_1 V)^2 = N_1.N_1 - 2 N_1.F + F.F   (N_1.N_1 = [(Z alpha)^2/r_1^4]_eps)")

    # --- with kappa from D1, d = 3 - 2 eps ----------------------------------------------------------
    ff = d6.form_factors()
    kt = ff[KAP]                 # kappa in units of alpha/pi, exact in eps
    sub = {KAP: kt, DSYM: 3 - 2 * EPS}
    # E_5 + E_6 in (alpha/pi) units for the cross term; pi alpha^3 units for the q term
    cross56 = sp.factor(sp.cancel(x_cross.subs(sub) / 1))                   # x (alpha/pi) sigma1.sigma2
    q56 = sp.factor(sp.cancel(x_ee.subs(sub) * (-1)))                         # x pi alpha^3 sigma1.sigma2 g q^(1-2eps)
    # E_12 (kappa part): (kappa/8) sum_a (N_a.N_a - 2 N_a.F_ab + F.F)
    n2_12 = sp.factor(kt / 8)                     # x (alpha/pi) {N_1.N_1 + (1<->2)}
    cross12 = sp.factor(-2 * kt / 8)              # x (alpha/pi) {N_1.F + (1<->2)}
    q12 = sp.factor(-2 * kt / 8)                  # x pi alpha^3 g q^(1-2eps)
    out("")
    out("4. Results, kappa = (alpha/pi) kappa~ from D1 (exact in eps), d = 3 - 2 eps:")
    out(f"   kappa~ = {kt}")
    res = {
        "H5+H6": {
            "sigma1.sigma2 (alpha/pi) {[Z alpha r1/r1^3]_eps.[alpha r/r^3]_eps + (1<->2)}": cross56,
            "sigma1.sigma2 pi alpha^3 g(eps) q^(1-2eps)": q56,
        },
        "H12 (kappa part)": {
            "(alpha/pi) {[(Z alpha)^2/r1^4]_eps + (1<->2)}": n2_12,
            "(alpha/pi) {[Z alpha r1/r1^3]_eps.[alpha r/r^3]_eps + (1<->2)}": cross12,
            "pi alpha^3 g(eps) q^(1-2eps)": q12,
        },
    }
    final = {}
    for row, items in res.items():
        final[row] = {}
        for key, val in items.items():
            e0 = sp.limit(val, EPS, 0)
            ser = d6.laurent(val, 1)
            final[row][key] = {"exact": str(val), "eps0": str(e0), "laurent_to_eps1": str(ser)}
            out(f"   {row:17s} {key:75s} eps->0: {e0};  to O(eps): {ser}")
    # the q terms with g and q^(-2 eps) expanded (no pole multiplies them in these rows)
    out("   (the q terms: multiply by g(eps) q^(-2 eps) = 1 + eps (" + str(g1) + " - 2 ln q) + O(eps^2))")
    all_ok = all(checks.values())
    out("")
    out(f"checks: {checks}")
    out(f"all checks pass: {all_ok}")
    js = {
        "stage": "D6 part 4",
        "units": "m = 1, e^2 = 4 pi alpha, kappa = (alpha/pi) kappa~ (d1_form_factors.json), d = 3 - 2 eps; "
                 "sigma1.sigma2 = sigma1^ij sigma2^ij; F = [alpha r/r^3]_eps, N_a = [Z alpha r_a/r_a^3]_eps "
                 "(PYP21r's [X]_eps notation, eq. 04); the q terms in momentum space carry g(eps) q^(1 - 2 eps)",
        "exchange_coefficient_over_e2": {
            "form": "U/e^2 = X(d) i sigma1.sigma2 (G.k)/k^2 e^{ik.(r_a - r_b)}, seagull (c_a) on a, magnetic "
                    "(c_b) on b, G = grad_a V, both time orderings",
            "X(d)": str(Xd),
            "per_d": {str(dd): str(v) for dd, v in coeff_by_d.items()},
        },
        "position_space": {"E5+E6 cross (x sigma1.sigma2 {N_1.F + (1<->2)})": str(sp.factor(x_cross)),
                           "E5+E6 ee (x sigma1.sigma2 F.F)": str(sp.factor(x_ee)),
                           "E12 per electron": "(kappa/8) (N_a.N_a - 2 N_a.F_ab + F.F)"},
        "F.F_momentum_space": {"g(eps)": str(g), "g0": str(g0), "g1": str(g1),
                               "statement": "F.F -> -pi^2 alpha^2 g(eps) q^(1 - 2 eps), one loop factor "
                                            "(4 pi)^eps Gamma(1 + eps) pulled out"},
        "nabla1V_squared": "(grad_1 V)^2 = N_1.N_1 - 2 N_1.F + F.F",
        "kappa_tilde": str(kt),
        "H": final,
        "checks": {k_: bool(v) for k_, v in checks.items()},
        "all_checks_pass": bool(all_ok),
        "inputs": ["PYP21r trafo3 (the magnetic, spin-orbit and E^2 terms of delta H_1, lines 287-298)",
                   "PYP21r Table tab:Ei1 (which vertex pairs form E_5, E_6, E_12)",
                   "PYP21r line 341 (the loop-factor convention)", "d1_form_factors.json (kappa)",
                   "d6_e1_e16.py (contract), d6_e9_e11.py (vectors, form factors, laurent), "
                   "d6_e14.py (isotropic-average trace check)"],
    }
    (HERE / "d6_e5_e6.json").write_text(json.dumps(js, indent=1) + "\n")
    out(f"runtime {time.time() - t0:.1f} s")
    (HERE / "d6_e5_e6_output.txt").write_text("\n".join(lines) + "\n")
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
