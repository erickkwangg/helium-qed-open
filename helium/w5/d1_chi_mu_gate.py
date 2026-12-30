#!/usr/bin/env python3
"""W5 stage D1 part 2, step 3c (NOTES 48g item 2, 45b's gate): step 3b's term -(3 pi/16) q1.q2/mu set beside R2's
NRQED soft region with the same massive photon.

    python helium/w5/d1_chi_mu_gate.py      # writes d1_chi_mu_gate.json and d1_chi_mu_gate_output.txt

Pushed before its output. No printed value is read. Inputs, all our own committed files: step 3b's 1/mu coefficient
and mu^0 part (d1_chi_mu_hard.json), 37c's soft region per unit <v.Xv> (d10_r2_l12_soft.json) and 37b's soft region
of word A (d10_r2_l3_soft.json). Units: alpha/pi, m = 1, d = 3; the photon propagator -i g/(k^2 - mu^2) (Feynman
gauge, R2's photon); omega = sqrt(k^2 + mu^2); ln_mu = ln(mu/m), ln_K = ln(K/m), K the momentum cutoff of R2's soft
region.

Why (45b, 48c, 48d): step 3b's symmetrized lam^2 kernel at photon mass has, beside its mu^0 part, one term
-(3 pi/16) q1.q2/mu, entirely from the soft region (k ~ mu). 45b's gate: a negative-power term with the structure
q1.q2 means the design is revisited before chi_R2 is read. The question is whether R2's own low-energy theory
produces the same term at an order that R2 drops on both sides.

The NRQED side. The second-order energy shift of an eigenstate psi of H = p^2/2 + V (X = H - E, X psi = 0) from one
massive Feynman-gauge photon, in old-fashioned perturbation theory:
    E_T  = -(4 pi alpha) Int d^3k/((2 pi)^3 2 omega) Sum_lambda <(e_lambda.p) (Y + omega)^-1 (e_lambda.p)>,
    E_LS = -(4 pi alpha) Int d^3k/((2 pi)^3 2 omega) (mu^2/k^2) <(Y + omega)^-1>,
with Y = X + k.p + k^2/2, the photon's e^{i k.r} moved through H. E_T is the two transverse modes. E_LS is the
longitudinal mode minus the scalar one (the sign of g_00) after current conservation, k.j = [H, rho]:
L - S = (1/k^2)<rho^+ X (X + omega)^-1 X rho> - <rho^+ (X + omega)^-1 rho>
      = (1/k^2)<rho^+ (X - omega) rho> + (mu^2/k^2)<rho^+ (X + omega)^-1 rho>,
whose first part is state-independent and dropped (37b's kernel; 37c). Together, -(4 pi alpha)/(2 (2 pi)^3) times
4 pi k^2 dk is -(alpha/pi) k^2 dk, so in units alpha/pi:
    E_T  = - Int_0^K k^2 dk/omega (2/3) <p (Y + omega)^-1 p>   (dipole letters; Sum_lambda e^i e^j -> (2/3) delta),
    E_LS = - Int_0^K k^2 dk/omega (mu^2/k^2) <(Y + omega)^-1>  (angular average k^i k^j -> (k^2/3) delta).

Words. (Y + omega)^-1 = Sum_n (-1)^n Y^n/omega^(n+1), with noncommuting letters X, P = k.p and K2 = k^2/2 (a
number). In E_LS the outer states are psi, so a word whose first or last letter other than K2 is X vanishes. A word
with a powers of k and n letters scales as mu^(a+1-n) (37b). R2's soft regions keep a = n - 1 (mu^0).
The script enumerates every word through n = 6 and classifies it by (number of p's, number of X's, power of mu).

Which words reach step 3b's term. Step 3b's kernel is the two-Coulomb amplitude at order V^2 with V stripped, at
lam^2 (lam: all external momenta). In a word, each p is O(lam). Of its X's, two supply the two potentials and every
further X is H_0 - E, O(lam^2). A word with one X needs the second potential outside the word (the iterated,
nonlocal terms, which step 3b's subtraction of the form factors removes); with none it is a mass or normalization
term. So the local lam^2 terms at order V^2 come only from words with two p's and two X's: the operator p X^2 p, the
recoil word A of 37b. The script lists every class it finds at mu^-1 with this lam count.

The identity. On an eigenstate, (H - E) p_i psi = [H, p_i] psi = i (d_i V) psi, so <psi| p X^2 p |psi> = <(grad V)^2>.
For scattering states of energy E the same holds exactly, and its order-V^2 part is the Born term of (grad V)^2:
<p1| d_i V d_i V |p3> = (i q1).(i q2) V(q1) V(q2) = (q1.q2) V(q1) V(q2), with the 4-vector product (q^0 = 0, metric
+ - - -). A word that gives c <p X^2 p> is therefore the term c q1.q2 of the stripped amplitude, in the normalization
in which step 3b's mu^0 part is chi (T^(1) = q1.q2 chi <-> delta H = chi (grad V)^2; 45b, JCP05 eq. eta1, our step 2b).

Checks (all must pass; the JSON records each):
  1. normalization, at the order R2 keeps: the X^1 words give 37c's committed soft region per unit <v.Xv>,
     (2/3)(ln(2K/mu) - 1) + 1/9 (transverse and LS separately as 37c states them), exactly;
  2. the X^2 words at mu^0 give 37b's committed soft region of word A, ln(2K/mu) - 7/6 (transverse ln(2K/mu) - 4/3,
     LS 1/6), and its gap -1/3 beyond 3S, exactly;
  3. the radial integrals against mpmath quadrature (relative 1e-20) at mu = 1, K = 10^6 for the logarithmic ones;
  4. the identity: [H, p_i] f = i (d_i V) f for generic V and f (SymPy); and <p X^2 p> = <(grad V)^2> = 3/2 on the 3D
     oscillator's ground state (exact Gaussian integrals);
  5. the map to the amplitude: with q1, q2 purely spatial, (i q1).(i q2) summed over components equals the 4-vector
     product q1.q2 (SymPy);
  6. the word census: at mu^-1 and lam^2 the only nonvanishing words are p X X p (transverse) and P X X P (LS), and
     the (grad V)^2 class has no word below mu^-1;
  7. the comparison: the X^2 words at mu^-1, transverse plus LS, equal step 3b's committed q1.q2 coefficient of its
     1/mu term (d1_chi_mu_hard.json, component (-1, 1, 1) at eps^0), exactly;
  8. that coefficient is independent of K (the cutoff gives only a power 1/K with no mu);
  9. negative controls, each of which must change a target: the transverse modes alone (check 7); the scalar mode
     with the wrong sign, kernel (mu^2 + 2 k^2)/k^2 (checks 1 and 7); the polarization sum 1 in place of 2/3 (check 1).

The reading, if checks 1 to 8 pass: step 3b's 1/mu term is R2's own soft region at the order X^2 with a = n - 2,
one power of binding/mu beyond the order R2 keeps. R2 forms (high-energy rows at photon mass) minus (soft region
below K). If both kept this order it would cancel exactly; R2 drops it from the soft regions, so the high-energy row
is read without it, and chi_R2 is step 3b's mu^0 part. The script then records chi_R2 from d1_chi_mu_hard.json
(no new computation). Its comparison with 41b's chi_R2 and 37b's gap is a separate script, written after this
output (45b, 48g).

What it does not test: the mu^0 soft region of the amplitude word by word (R2's other words, H_L's and the
relativistic corrections, enter the (grad V)^2 block at mu^0; 41b); the magnetic coupling and the charge density's
own corrections, which scale as mu^+1 or higher at this lam order (argued, not computed).
"""

import itertools
import json
import pathlib
import sys
import time

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent

mu, Kc = sp.symbols("mu K", positive=True)
t = sp.symbols("t", positive=True)
ln_mu, ln_K = sp.symbols("ln_mu ln_K")


def radial(m, s2, kind):
    """Int_0^K k^m / omega^s2 dk for mu -> 0 at fixed K, as (leading mu-power term, K-only remainder note).

    Returns an expression in mu, ln_mu, ln_K: for m + 1 < s2 the leading term mu^(m+1-s2) B/2 (convergent at
    large k; the cutoff adds powers of 1/K only); for m + 1 = s2, ln(2K/mu) + c with c exact.
    """
    if m + 1 < s2:
        a, b = sp.Rational(m + 1, 2), sp.Rational(s2 - m - 1, 2)
        val = sp.gamma(a) * sp.gamma(b) / (2 * sp.gamma(a + b))
        return sp.nsimplify(sp.simplify(val)) * mu ** (m + 1 - s2)
    if m + 1 == s2:
        L = sp.symbols("L", positive=True)
        prim = sp.integrate(t**m / (t**2 + 1) ** sp.Rational(s2, 2), (t, 0, L))
        c = sp.limit(prim - sp.log(2 * L), L, sp.oo)
        return ln_K - ln_mu + sp.log(2) + sp.nsimplify(sp.simplify(c))
    raise ValueError("power-divergent word not used")


def quad_check(m, s2):
    """mpmath quadrature at mu = 1 against radial()."""
    mp.mp.dps = 40
    f = lambda k: k**m / (k**2 + 1) ** (mp.mpf(s2) / 2)  # noqa: E731
    if m + 1 < s2:
        num = mp.quad(f, [0, 1, 10, mp.inf])
        ref = mp.mpf(sp.N(radial(m, s2, None).subs(mu, 1), 45))
    else:
        Kn = mp.mpf(10) ** 6
        num = mp.quad(f, [0, 1, 10, 100, 1000, 10**4, 10**5, Kn])
        # the closed form drops O(mu^2/K^2) = 1e-12 relative; compare at that level
        ref = mp.mpf(sp.N(radial(m, s2, None).subs({ln_K: sp.log(sp.Integer(10) ** 6), ln_mu: 0}), 45))
        return abs(num - ref) / abs(ref) < mp.mpf(10) ** -11, float(abs(num - ref) / abs(ref))
    return abs(num - ref) / abs(ref) < mp.mpf(10) ** -20, float(abs(num - ref) / abs(ref))


def words(nmax):
    for n in range(1, nmax + 1):
        for w in itertools.product("XPK", repeat=n):
            yield "".join(w)


def classify(w, kernel):
    """(valid, n_p, n_X, a, n) for word w inside the kernel; LS words vanish unless their non-K edges are P."""
    nP, nX, nK = w.count("P"), w.count("X"), w.count("K")
    a, n = nP + 2 * nK, len(w)
    if kernel == "T":
        return True, 2 + nP, nX, a, n
    core = w.replace("K", "")
    if not core or core[0] != "P" or core[-1] != "P":
        return False, nP, nX, a, n
    return True, nP, nX, a, n


def class_coefficient(kernel, nX, scaling, pol=sp.Rational(2, 3), ls_factor="mu2"):
    """Coefficient of <p X^nX p> (units alpha/pi) from the words of one kernel with two p's, nX X's and mu-power
    `scaling`, summed over n <= 6. Only K2 letters may join the X's (two p's: none inside for T, the two edges for LS).
    ls_factor: 'mu2' is R2's kernel mu^2/k^2; 'wrong' is (mu^2 + 2 k^2)/k^2 (scalar mode with the wrong sign)."""
    total = 0
    used = []
    for w in words(6):
        ok, n_p, n_X, a, n = classify(w, kernel)
        if not ok or n_p != 2 or n_X != nX or a + 1 - n != scaling:
            continue
        nK = w.count("K")
        coeff = (-1) ** n * sp.Rational(1, 2) ** nK
        if kernel == "T":
            # measure k^2/omega, word k^a/omega^(n+1), polarization sum -> pol
            r = radial(2 + a, n + 2, None)
            total += -pol * coeff * r
        else:
            # measure k^2/omega times mu^2/k^2; the two P's give k^2/3 (in a); word k^a/omega^(n+1)
            r = mu**2 * radial(a, n + 2, None)
            if ls_factor == "wrong":
                r += 2 * radial(a + 2, n + 2, None)
            total += -sp.Rational(1, 3) * coeff * r
        used.append(w)
    return sp.expand(sp.simplify(total)), used


def census(scaling):
    """Every nonvanishing word class (kernel, n_p, n_X) at a given mu-power through n = 6, with its lam count at
    order V^2 (n_p + 2 (n_X - 2) for n_X >= 2; None for n_X < 2: iterated or normalization terms)."""
    out = {}
    for kernel in ("T", "LS"):
        for w in words(6):
            ok, n_p, n_X, a, n = classify(w, kernel)
            if not ok or a + 1 - n != scaling:
                continue
            if kernel == "T" and w.count("P") % 2 == 1:
                continue  # odd in k: Sum_lambda e^i e^j is even, so the angular average vanishes
            if kernel == "LS" and w.count("P") % 2 == 1:
                continue
            lam = n_p + 2 * (n_X - 2) if n_X >= 2 else None
            key = f"{kernel}: p^{n_p} X^{n_X}"
            out.setdefault(key, {"lam_order_at_V2": lam, "example": w, "count": 0})
            out[key]["count"] += 1
    return out


def identity_checks():
    x, y, z = sp.symbols("x y z", real=True)
    V = sp.Function("V")(x, y, z)
    f = sp.Function("f")(x, y, z)
    X3 = (x, y, z)

    def H(g, Vv):
        return -sum(sp.diff(g, c, 2) for c in X3) / 2 + Vv * g

    def p(g, c):
        return -sp.I * sp.diff(g, c)

    comm = all(sp.simplify(H(p(f, c), V) - p(H(f, V), c) - sp.I * sp.diff(V, c) * f) == 0 for c in X3)
    # the 3D oscillator: V = r^2/2, psi = exp(-r^2/2), E = 3/2
    Vo = (x**2 + y**2 + z**2) / 2
    psi = sp.exp(-(x**2 + y**2 + z**2) / 2)
    E0 = sp.Rational(3, 2)
    eig = sp.simplify(H(psi, Vo) - E0 * psi) == 0
    norm = sp.integrate(psi**2, (x, -sp.oo, sp.oo), (y, -sp.oo, sp.oo), (z, -sp.oo, sp.oo))
    lhs = 0
    for c in X3:
        g = p(psi, c)
        Xg = sp.simplify(H(g, Vo) - E0 * g)
        lhs += sp.integrate(sp.simplify(sp.conjugate(Xg) * Xg), (x, -sp.oo, sp.oo), (y, -sp.oo, sp.oo),
                            (z, -sp.oo, sp.oo))
    lhs = sp.simplify(lhs / norm)
    gradV2 = sum(sp.diff(Vo, c) ** 2 for c in X3)
    rhs = sp.simplify(sp.integrate(gradV2 * psi**2, (x, -sp.oo, sp.oo), (y, -sp.oo, sp.oo), (z, -sp.oo, sp.oo)) / norm)
    return {"commutator_[H,p_i]=i_d_iV": bool(comm), "oscillator_is_eigenstate": bool(eig),
            "oscillator_<pX^2p>": str(lhs), "oscillator_<(gradV)^2>": str(rhs),
            "ok": bool(comm and eig and sp.simplify(lhs - rhs) == 0 and rhs == E0)}


def born_map_check():
    a1, a2, a3, b1, b2, b3 = sp.symbols("a1 a2 a3 b1 b2 b3", real=True)
    q1 = sp.Matrix([0, a1, a2, a3])
    q2 = sp.Matrix([0, b1, b2, b3])
    g = sp.diag(1, -1, -1, -1)
    four = (q1.T * g * q2)[0]
    born = sum((sp.I * q1[i]) * (sp.I * q2[i]) for i in (1, 2, 3))
    return bool(sp.expand(four - born) == 0)


def main():
    t0 = time.time()
    l12 = json.loads((HERE / "d10_r2_l12_soft.json").read_text())
    l3 = json.loads((HERE / "d10_r2_l3_soft.json").read_text())
    hb = json.loads((HERE / "d1_chi_mu_hard.json").read_text())
    loc = {"ln_K": ln_K, "ln_mu": ln_mu, "log": sp.log, "pi": sp.pi}
    target_vXv = sp.sympify(l12["per_unit_vXv"]["soft"], locals=loc)
    target_A = sp.sympify(l3["per_word"]["A"]["soft"], locals=loc)
    gap_A_37b = sp.Rational(l3["A_word_gap"])
    neg = hb["negative_power_parts_symmetrized_lam2"]
    c3b = sp.sympify(neg["(-1, 1, 1)"]["q1q2_coefficient"], locals=loc)
    chi_R2_3b = sp.sympify(hb["chi_R2_mu0_through_eps0"], locals=loc)

    checks = {}
    res = {}
    # 1. X^1 words at mu^0
    T1, wT1 = class_coefficient("T", 1, 0)
    LS1, wLS1 = class_coefficient("LS", 1, 0)
    res["X1_mu0"] = {"transverse": str(T1), "LS": str(LS1), "sum": str(sp.expand(T1 + LS1)),
                     "words_T": wT1, "words_LS": wLS1, "target_37c": str(target_vXv)}
    checks["1_X1_words_give_37c_soft_per_unit_vXv"] = (
        sp.expand(T1 + LS1 - target_vXv) == 0
        and sp.expand(T1 - sp.Rational(2, 3) * (ln_K - ln_mu + sp.log(2) - 1)) == 0
        and sp.expand(LS1 - sp.Rational(1, 9)) == 0)
    # 2. X^2 words at mu^0: word A
    TA, wTA = class_coefficient("T", 2, 0)
    LSA, wLSA = class_coefficient("LS", 2, 0)
    S_unit = sp.Rational(1, 3) * (ln_K - ln_mu + sp.log(2) - 1) + sp.Rational(1, 18)
    gapA = sp.expand(TA + LSA - 3 * S_unit)
    res["X2_mu0_word_A"] = {"transverse": str(TA), "LS": str(LSA), "sum": str(sp.expand(TA + LSA)),
                            "gap_beyond_3S": str(gapA), "words_T": wTA, "words_LS": wLSA,
                            "target_37b": str(target_A), "gap_37b": str(gap_A_37b)}
    checks["2_X2_mu0_words_give_37b_word_A_and_its_gap"] = (
        sp.expand(TA + LSA - target_A) == 0 and sp.expand(gapA - gap_A_37b) == 0
        and sp.expand(TA - (ln_K - ln_mu + sp.log(2) - sp.Rational(4, 3))) == 0
        and sp.expand(LSA - sp.Rational(1, 6)) == 0)
    # 3. radial integrals by quadrature
    qc = {f"k^{m}/omega^{s2}": quad_check(m, s2) for (m, s2) in ((2, 3), (2, 5), (4, 5), (4, 7), (2, 4), (2, 6))}
    res["radial_quadrature_relative_differences"] = {k: v[1] for k, v in qc.items()}
    checks["3_radial_integrals_against_quadrature"] = all(v[0] for v in qc.values())
    # 4. identity
    idc = identity_checks()
    res["identity"] = idc
    checks["4_identity_pX2p_equals_gradV2_on_eigenstates"] = idc["ok"]
    # 5. Born map
    checks["5_born_term_of_gradV2_is_4vector_q1.q2"] = born_map_check()
    # 6. census
    cen = census(-1)
    res["census_mu^-1"] = cen
    lam2 = {k: v for k, v in cen.items() if v["lam_order_at_V2"] == 2}
    below = [k for k, v in census(-2).items() if k.endswith("p^2 X^2")]
    checks["6_census_only_pXXp_at_mu^-1_and_lam2"] = (set(lam2) == {"T: p^2 X^2", "LS: p^2 X^2"}
                                                      and lam2["T: p^2 X^2"]["count"] == 1
                                                      and lam2["LS: p^2 X^2"]["count"] == 1 and not below)
    res["census_mu^-2_classes"] = sorted(census(-2))
    # 7. the comparison with step 3b
    TN, wTN = class_coefficient("T", 2, -1)
    LSN, wLSN = class_coefficient("LS", 2, -1)
    cNR = sp.expand((TN + LSN) * mu)
    res["X2_mu^-1"] = {"transverse_times_mu": str(sp.expand(TN * mu)), "LS_times_mu": str(sp.expand(LSN * mu)),
                       "sum_times_mu": str(cNR), "words_T": wTN, "words_LS": wLSN,
                       "step_3b_q1q2_coefficient_times_mu": str(c3b)}
    checks["7_NRQED_X2_mu^-1_equals_step_3b_1/mu_term"] = sp.simplify(cNR - c3b) == 0
    # 8. K independence of the 1/mu coefficient: the full integrals with the cutoff, series in mu at fixed K
    # d/dK of each cutoff integral is its integrand at k = K; its series in mu at fixed K has no negative power, so
    # the mu^-1 coefficient does not depend on K; the K -> oo limit gives it
    ok8 = True
    rec8 = {}
    for name, integrand, target in (("k^2/omega^4", Kc**2 / (Kc**2 + mu**2) ** 2, sp.pi / 4),
                                    ("mu^2 k^2/omega^6", mu**2 * Kc**2 / (Kc**2 + mu**2) ** 3, sp.pi / 16)):
        ser = sp.expand(sp.series(integrand, mu, 0, 4).removeO())
        negpow = [term for term in sp.Add.make_args(ser) if sp.degree(term, mu) < 0] if ser != 0 else []
        kk = sp.symbols("kk", positive=True)
        lim = sp.integrate(integrand.subs(Kc, kk), (kk, 0, sp.oo))
        rec8[name] = {"dK_series_in_mu": str(ser), "integral_to_infinity": str(sp.simplify(lim))}
        ok8 = ok8 and not negpow and sp.simplify(lim * mu - target) == 0
    res["cutoff_integrals"] = rec8
    checks["8_1/mu_coefficient_independent_of_K"] = ok8
    # 9. controls
    ctl = {}
    ctl["transverse_alone_times_mu"] = str(sp.expand(TN * mu))
    ctl["transverse_alone_matches_3b"] = bool(sp.simplify(TN * mu - c3b) == 0)
    LS1w, _ = class_coefficient("LS", 1, 0, ls_factor="wrong")
    LSNw, _ = class_coefficient("LS", 2, -1, ls_factor="wrong")
    ctl["wrong_scalar_sign_X1_LS"] = str(LS1w)
    ctl["wrong_scalar_sign_X1_matches_37c"] = bool(sp.expand(T1 + LS1w - target_vXv) == 0)
    ctl["wrong_scalar_sign_mu^-1_matches_3b"] = bool(sp.simplify(sp.expand((TN + LSNw) * mu) - c3b) == 0)
    T1p, _ = class_coefficient("T", 1, 0, pol=1)
    ctl["polarization_sum_1_X1_matches_37c"] = bool(sp.expand(T1p + LS1 - target_vXv) == 0)
    res["negative_controls"] = ctl
    checks["9_negative_controls_fail"] = not (ctl["transverse_alone_matches_3b"]
                                              or ctl["wrong_scalar_sign_X1_matches_37c"]
                                              or ctl["wrong_scalar_sign_mu^-1_matches_3b"]
                                              or ctl["polarization_sum_1_X1_matches_37c"])

    gate_open = all(checks[k_] for k_ in checks if not k_.startswith("9")) and checks["9_negative_controls_fail"]
    out = {
        "stage": "W5 D1 part 2, step 3c (NOTES 45b's gate, 48g item 2): step 3b's 1/mu term against R2's NRQED "
                 "soft region with the same massive photon",
        "units": "alpha/pi; m = 1; d = 3; Feynman-gauge photon of mass mu; ln_mu = ln(mu/m), ln_K = ln(K/m)",
        "inputs": ["helium/w5/d1_chi_mu_hard.json (step 3b: the 1/mu coefficient, the mu^0 part)",
                   "helium/w5/d10_r2_l12_soft.json (37c: soft region per unit <v.Xv>)",
                   "helium/w5/d10_r2_l3_soft.json (37b: soft region of word A and its gap)"],
        "checks": {k_: bool(v) for k_, v in checks.items()},
        "all_checks_pass": bool(all(checks.values())),
        "results": res,
        "gate_open": bool(gate_open),
        "chi_R2_read": str(chi_R2_3b) if gate_open else None,
        "chi_R2_reading": ("step 3b's mu^0 part, read because its 1/mu term equals R2's soft region at the dropped "
                           "order X^2, a = n - 2" if gate_open else "not read: the gate stays closed"),
        "seconds": round(time.time() - t0, 1),
    }
    lines = [
        "W5 D1 part 2, step 3c: the gate of 45b (step 3b's 1/mu term against R2's NRQED soft region)",
        f"  X^1 words, mu^0 (per unit <pXp>): transverse {T1}, LS {LS1}; 37c's committed soft region {target_vXv}",
        f"  X^2 words, mu^0 (word A, per unit <pX^2p>): transverse {TA}, LS {LSA}; gap beyond 3S {gapA}; "
        f"37b's {target_A}, gap {gap_A_37b}",
        f"  X^2 words, mu^-1 (per unit <pX^2p> = <(grad V)^2>): transverse {sp.expand(TN * mu)}/mu, "
        f"LS {sp.expand(LSN * mu)}/mu, sum {cNR}/mu",
        f"  step 3b's committed 1/mu term: {c3b} q1.q2/mu",
        f"  radial integrals against quadrature: {json.dumps(res['radial_quadrature_relative_differences'])}",
        f"  identity: {json.dumps(idc)}",
        f"  census at mu^-1: {json.dumps(cen)}",
        f"  cutoff integrals: {json.dumps(res['cutoff_integrals'])}",
        f"  controls: {json.dumps(ctl)}",
        "  checks: " + ", ".join(f"{k_} {'pass' if v else 'FAIL'}" for k_, v in checks.items()),
        f"  gate open: {gate_open}; chi_R2 read: {out['chi_R2_read']}",
        f"  {out['seconds']} s",
    ]
    (HERE / "d1_chi_mu_gate.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    (HERE / "d1_chi_mu_gate_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
