#!/usr/bin/env python3
"""W5 stage D10 part 5, step 3a: the soft region of E_L3 below K at photon mass, for the q^2 and P1.P2 blocks
(NOTES 36j, 37). Internal: no printed value is read.

    python helium/w5/d10_r2_l3_soft.py      # writes d10_r2_l3_soft.json and _output.txt (about a minute)

E_L3 (D4 part 2, d4_l3.py) is the part of E_SE's low-energy part that keeps the k^2 terms of the photon exponentials
e^{ik.r_a}, with the electron's recoil k^2/2 in the resolvent. In d dimensions its tail above Lambda is
(alpha/pi) I_eps sum_W c_W(d) <W> over four operator words: A = p^a X^2 p^a, S1 = p^a p^b X p^a p^b, S2 = p^2 X p^2
and W1 + W2 = p^2 p^a X p^a + p^a X p^a p^2 (X = H0 - E0), with c_A = 3, c_S1 = 2d/((d-1)(d+2)),
c_S2 = -2/((d-1)(d+2)) and c_W = 2/(d+2) (d4_l3.json). In R2 (d = 3) the same amplitude with photon momenta below K is
derived here from the NR theory with the massive Feynman-gauge photon (omega = sqrt(k^2 + mu^2)), with the binding
<< mu, as in step 1 (d10_r2_hydrogen.py). How:
  1. Transverse photons: delta_perp^{ij} <p^i (-(omega + Y)^-1) p^j>, Y = X - Pk + k^2/2 (Pk = p.k). The k^2 words
     sit in +Y^3/omega^4 (D4's expansion, rechecked here). With e^2 d^3k/((2 pi)^3 2 omega) the k integral is
     int_0^K k^4/omega^5 dk = ln(2K/mu) - 4/3 (step 1's dipole term had int k^2/omega^3 = ln(2K/mu) - 1). The angular
     contraction of the words is D4's, at d = 3.
  2. Longitudinal + scalar photons: step 1's kernel e^2 <rho^+ F(X) rho>/(2 omega), F = -(X - omega)/k^2
     - (mu^2/k^2)/(X + omega), rho = e^{ik.r_a}. It is exact in k: it rests on current conservation for
     H0 = p^2/2 + V, which holds to all orders in k (step 1 checked it). The first part is state-independent. The
     second is -(mu^2/k^2) <(omega + Y')^-1>, Y' = rho^+ X rho = X + Pk + k^2/2, a power series in Y'. Its words are
     enumerated with noncommuting X and Pk and the commuting c = k^2/2; a word with X first or last (once the c's are
     pulled out) vanishes on the eigenstate. A word of Y'^n with k^a gives int k^2 dk (mu^2/k^2) k^a/omega^(n+2), which
     is free of mu only for a = n - 1 (checked by integration for every n <= 5, a <= 4). For n = 3, a = 2 that is
     step 1's <Pk X Pk>, the nabla^2 V term (rechecked: 1/18). For n = 5, a = 4 it is E_L3's words, with
     int_0^K mu^2 k^4/omega^7 dk = 1/5 + O(mu^2/K^2). The averages of khat^2 and khat^4 are checked on the sphere,
     and the words are contracted by D4's canonicalizer.
  3. The blocks: each word's electron-electron kernel in PYP21r's basis is D4's (ee_kernels, to_basis). A has none
     in the q^2 and P1.P2 blocks (D4: A -> NN - 2 NF + 2 F.F). The soft region of a block is
     sum_W b_W [c_W(3)/3 (ln(2K/mu) - 4/3) + l_W/5], with D4's tail coefficient c0 = sum_W b_W c_W(3) and step 1's
     S = (1/3)[ln(2K/mu) - 5/6]. The constant beyond c0 S is set beside run 27's targets (d10_r2_step3_targets.json):
     4/5 for P1.P2 and 4/75 for q^2.
Not covered: the soft regions of H_L1 and H_L2 at photon mass (step 3b; if this step holds, the targets say they must
be c0 S with no constant); terms of second order in H^(4); powers of mu and K (named, not kept).
"""

import itertools
import json
import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d4_low_energy as d4  # noqa: E402
import d4_l3 as l3  # noqa: E402
import d10_r2_hydrogen as h1  # noqa: E402  (step 1: the longitudinal + scalar kernel)

D, EPS = d4.D, d4.EPS
k = sp.Symbol("k", positive=True)
K = sp.Symbol("K", positive=True)
mu = sp.Symbol("mu", positive=True)
lnmu, lnK = sp.symbols("ln_mu ln_K")
WORD_NAMES = ["A", "S1", "S2", "W"]


# ------------------------------------------------------------------ k integrals, mu -> 0 at fixed K
def asym(expr):
    expr = sp.expand_log(sp.simplify(expr.replace(sp.asinh, lambda a: sp.log(a + sp.sqrt(a**2 + 1)))), force=True)
    s = sp.series(expr, mu, 0, 1).removeO()
    s = sp.expand(sp.expand_log(s, force=True))
    return sp.expand(s.subs({sp.log(mu): lnmu, sp.log(K): lnK}))


def k_integrals():
    om = sp.sqrt(k**2 + mu**2)
    out = {}
    out["transverse_k4_om5"] = asym(sp.integrate(k**4 / om**5, (k, 0, K)))
    out["dipole_k2_om3"] = asym(sp.integrate(k**2 / om**3, (k, 0, K)))
    out["LS_mu2_k4_om7"] = asym(sp.integrate(mu**2 * k**4 / om**7, (k, 0, K)))
    out["LS_mu2_k2_om5"] = asym(sp.integrate(mu**2 * k**2 / om**5, (k, 0, K)))
    # numerical check at mu = 1e-8, K = 1
    m = mp.mpf("1e-8")
    pts = [0] + [m * 10**j for j in range(0, 9)]
    num = {
        "transverse_k4_om5": mp.quad(lambda t: t**4 / (t**2 + m**2) ** mp.mpf(2.5), pts),
        "dipole_k2_om3": mp.quad(lambda t: t**2 / (t**2 + m**2) ** mp.mpf(1.5), pts),
        "LS_mu2_k4_om7": mp.quad(lambda t: m**2 * t**4 / (t**2 + m**2) ** mp.mpf(3.5), pts),
        "LS_mu2_k2_om5": mp.quad(lambda t: m**2 * t**2 / (t**2 + m**2) ** mp.mpf(2.5), pts),
    }
    dev = 0
    for key, val in num.items():
        ref = out[key].subs({lnmu: mp.log(m), lnK: 0})
        dev = max(dev, abs(float(val - sp.N(ref, 30))))
    return out, dev


def power_classes():
    """int_0^K mu^2 k^a/omega^(n+2) dk (longitudinal + scalar) for n <= 5, a <= 4: its mu^0 term as mu -> 0 at fixed K.
    With k = mu s it is mu^(a+1-n) int_0^(K/mu) s^a (1 + s^2)^(-(n+2)/2) ds. For a < n + 1 the s integral converges,
    to C, and the rest is mu^(a+1-n) (K/mu)^(a-n-1)/(a-n-1) = O(mu^2); so the mu^0 term is C if a = n - 1 and 0
    otherwise. For a >= n + 1 the whole is mu^2 times a power or logarithm of K/mu, so it vanishes. Returns
    {(n, a): (mu^0 term, exponent a + 1 - n)} and a numerical check of the a < n + 1 cases at mu = 1e-6, K = 1."""
    s = sp.Symbol("s", positive=True)
    res, dev = {}, 0
    m = mp.mpf("1e-6")
    for n in range(1, 6):
        for a in range(0, 5):
            if a < n + 1:
                C = sp.integrate(s**a / (1 + s**2) ** sp.Rational(n + 2, 2), (s, 0, sp.oo))
                assert C.is_finite and C > 0
                res[(n, a)] = (C if a == n - 1 else sp.Integer(0), a + 1 - n)
                num = mp.quad(lambda t: m**2 * t**a / (t**2 + m**2) ** (mp.mpf(n + 2) / 2),
                              [0] + [m * 10**j for j in range(0, 7)])
                # leading term plus the first boundary term at K = 1, -mu^2/(n + 1 - a)
                ref = m ** (a + 1 - n) * mp.mpf(str(sp.N(C, 40))) - m**2 / (n + 1 - a)
                dev = max(dev, abs(float(num / ref - 1)))
            else:
                res[(n, a)] = (sp.Integer(0), a + 1 - n)
    return res, dev


# ------------------------------------------------------------------ words of the longitudinal + scalar kernel
def ls_words(n):
    """(X + P + c)^n as the sum over all letter sequences; returns {(reduced word, number of c): count} for the
    sequences whose word without the c's is nonempty and has no X first or last."""
    out = {}
    for seq in itertools.product("XPc", repeat=n):
        word = tuple(s for s in seq if s != "c")
        nc = n - len(word)
        if not word or word[0] == "X" or word[-1] == "X":
            continue
        out[(word, nc)] = out.get((word, nc), 0) + 1
    return out


def check_word_enumeration(n=5):
    """The letter sequences rebuild SymPy's noncommutative expansion of (X + P + c)^n."""
    X, P = sp.symbols("X P", commutative=False)
    c = sp.Symbol("c")
    m = {"X": X, "P": P, "c": c}
    rebuilt = 0
    for seq in itertools.product("XPc", repeat=n):
        term = sp.Integer(1)
        for s in seq:
            term = term * m[s]
        rebuilt += term
    return sp.expand(rebuilt - (X + P + c) ** n) == 0


def matchings(labels):
    if not labels:
        yield []
        return
    a = labels[0]
    for i in range(1, len(labels)):
        rest = labels[1:i] + labels[i + 1:]
        for m in matchings(rest):
            yield [(a, labels[i])] + m


def sphere_moment_formula(n_k):
    """<khat^i1 ... khat^in> in d = 3 = (sum over perfect matchings of deltas)/(3 x 5 x ... x (n_k + 1)); 0 if odd."""
    if n_k % 2:
        return 0
    den = 1
    for j in range(1, n_k, 2):
        den *= j + 2
    return sp.Rational(1, den)


def check_sphere_moments():
    """The matching formula against explicit integration on the sphere (D4's sphere_average), every component of
    the 2- and 4-index moments, and one odd moment."""
    ok = True
    dl = lambda i, j: 1 if i == j else 0  # noqa: E731
    for n_k in (2, 4):
        for idx in itertools.product(range(3), repeat=n_k):
            expo = [0, 0, 0]
            for i in idx:
                expo[i] += 1
            explicit = 0 if any(e % 2 for e in expo) else l3.sphere_average(3, expo)
            labels = list(range(n_k))
            formula = sum(sp.Mul(*[dl(idx[a], idx[b]) for a, b in m]) for m in matchings(labels))
            formula *= sphere_moment_formula(n_k)
            ok = ok and sp.simplify(explicit - formula) == 0
    ok = ok and l3.sphere_average(3, [3, 1, 0]) == 0
    return ok


def contract_word(word):
    """Angular average of a word of P = k.p and X letters, divided by k^(number of P): {name: coefficient}.
    Names: one X -> D4's canon (S1, S2, W1, W2); P X X P -> A; P X P -> pXp."""
    nP = word.count("P")
    if nP % 2:
        return {}
    labels, segs, cur = [], [], []
    for s in word:
        if s == "P":
            lab = f"i{len(labels)}"
            labels.append(lab)
            cur.append(lab)
        else:
            segs.append(cur)
            cur = []
    segs.append(cur)
    nX = word.count("X")
    out = {}
    w = sphere_moment_formula(nP)
    two_p = nP == 2 and word[0] == "P" and word[-1] == "P" and set(word[1:-1]) == {"X"}
    for m in matchings(labels):
        if nX == 0:
            name = f"kinetic p^{nP} (no X)"
        elif nX == 1 and nP == 4:
            name = l3.canon(segs, m)
        elif two_p:
            name = {1: "pXp", 2: "A"}.get(nX, f"pX^{nX}p")
        else:
            raise ValueError(f"unexpected word {word}")
        out[name] = out.get(name, 0) + w
    return out


def ls_operator(n):
    """The angular-averaged words of <Y'^n> with their power of k: {(name, a): coefficient}; c = k^2/2."""
    out = {}
    for (word, nc), cnt in ls_words(n).items():
        a = word.count("P") + 2 * nc
        for name, cf in contract_word(word).items():
            out[(name, a)] = out.get((name, a), 0) + cnt * cf * sp.Rational(1, 2) ** nc
    return {key: v for key, v in out.items() if v != 0}


# ------------------------------------------------------------------ main
def main(outdir=HERE):
    lines = []

    def out(s=""):
        lines.append(s)

    chk = {}
    tgt = json.loads((HERE / "d10_r2_step3_targets.json").read_text())
    st1 = json.loads((HERE / "d10_r2_hydrogen.json").read_text())
    d4j = json.loads((HERE / "d4_l3.json").read_text())
    assert tgt["all_checks_pass"] and st1["all_checks_pass"] and d4j["all_checks_pass"]
    S = sp.sympify(st1["soft_S"], locals={"ln_mu": lnmu, "ln_K": lnK})
    chk["0_S_is_(1/3)[ln(2K/mu)-5/6]"] = sp.simplify(S - (lnK - lnmu + sp.log(2) - sp.Rational(5, 6)) / 3) == 0

    out("W5 stage D10 part 5, step 3a: the soft region of E_L3 below K at photon mass (d10_r2_l3_soft.py)")
    out("Units: alpha/pi times each word (D4's c units: the d = 3 tail of a word is c_W(3) T, T = (1/3) ln(K/Lambda)).")
    out("Internal. No printed value is read.")
    out("")

    # 1. k integrals
    kin, kdev = k_integrals()
    out("1. k integrals (mu -> 0 at fixed K):")
    for key, val in kin.items():
        out(f"   {key}: {val}")
    out(f"   numerical check at mu = 1e-8, K = 1: largest deviation {kdev:.1e}")
    chk["1a_transverse_integral_ln(2K/mu)-4/3"] = sp.simplify(
        kin["transverse_k4_om5"] - (lnK - lnmu + sp.log(2) - sp.Rational(4, 3))) == 0
    chk["1b_dipole_integral_ln(2K/mu)-1_(step_1)"] = sp.simplify(
        kin["dipole_k2_om3"] - (lnK - lnmu + sp.log(2) - 1)) == 0
    chk["1c_LS_integral_1/5"] = kin["LS_mu2_k4_om7"] == sp.Rational(1, 5)
    chk["1d_LS_integral_1/3_(step_1)"] = kin["LS_mu2_k2_om5"] == sp.Rational(1, 3)
    chk["1e_integrals_by_quadrature"] = kdev < 1e-12

    # 2. transverse words
    ok, k2, _ = l3.k2_terms()
    chk["2a_D4_k^2_terms_of_Y^3"] = ok
    ta, tb = l3.tensor_symbolic_d()
    cB = {kk: sp.simplify(v.subs(D, 3)) for kk, v in l3.contract([[["i", "m"], ["n", "j"]]]).items()}
    cC = {kk: sp.simplify(v.subs(D, 3)) for kk, v in l3.contract([[["i", "m", "n"], ["j"]], [["i"], ["m", "n", "j"]]]).items()}
    Tavg, Lavg, okpol = h1.polarization_averages()
    chk["2b_polarization_averages_2/3_1/3"] = okpol
    ct = {"A": sp.Rational(3, 2) * Tavg, "S1": cB["S1"], "S2": cB["S2"], "W": cC["W1"]}
    chk["2c_C_words_W1_W2_equal"] = cC["W1"] == cC["W2"]
    # D4's c_W(d) = J(d) x (angular coefficient), J = 2d/(d-1); at d = 3, c = 3 x ct
    cd = {"A": sp.Integer(3), "S1": 2 * D / ((D - 1) * (D + 2)), "S2": -2 / ((D - 1) * (D + 2)), "W": 2 / (D + 2)}
    stored = d4j["coefficients_of_alpha/pi_I_eps"]
    cd_stored = {"A": sp.sympify(stored["A <p^a X^2 p^a>"]),
                 "S1": sp.sympify(stored["B S1"], locals={"d": D}), "S2": sp.sympify(stored["B S2"], locals={"d": D}),
                 "W": sp.sympify(stored["C W1 + W2"], locals={"d": D})}
    chk["2d_c_W(d)_as_stored_by_D4"] = all(sp.simplify(cd[w] - cd_stored[w]) == 0 for w in WORD_NAMES)
    chk["2e_c_W(3)_is_3_x_the_d=3_contraction"] = all(sp.simplify(cd[w].subs(D, 3) - 3 * ct[w]) == 0 for w in WORD_NAMES)
    out("2. transverse: k^2 words of +Y^3/omega^4 (D4's), contracted at d = 3; coefficient of each word per unit k^2:")
    out(f"   {', '.join(f'{w}: {ct[w]}' for w in WORD_NAMES)}  (D4's c_W(3) = 3 x these)")

    # 3. longitudinal + scalar words
    chk["3a_word_enumeration_equals_noncommutative_expansion_n=5"] = check_word_enumeration(5)
    chk["3b_sphere_moments_khat^2_khat^4_explicit"] = check_sphere_moments()
    F, resid, poly_part, Xs, ks, oms = h1.longitudinal_scalar_identity(-1)
    resid_k = sp.simplify(resid.subs(ks, k))
    chk["3c_kernel_residue_-mu^2/k^2_(step_1)"] = sp.simplify(resid_k + mu**2 / k**2) == 0
    om = sp.sqrt(k**2 + mu**2)
    e2_measure_over_alpha_pi = sp.simplify(4 * sp.pi * 4 * sp.pi * k**2 / ((2 * sp.pi) ** 3 * 2 * om) * sp.pi)
    # e^2 d^3k/((2pi)^3 2 omega)/(alpha/pi) after the angles = k^2/omega
    chk["3d_measure_k^2/omega"] = sp.simplify(e2_measure_over_alpha_pi - k**2 / om) == 0
    ls_ops = {n: ls_operator(n) for n in range(1, 6)}
    pc, pc_dev = power_classes()
    out("3. longitudinal + scalar: words of <Y'^n> (Y' = X + Pk + k^2/2), angular-averaged, per power k^a")
    out("   (a word of Y'^n with k^a scales as mu^(a+1-n); only a = n - 1 is mu-free):")
    mu_free = {}
    for n in range(1, 6):
        for (name, a), cf in sorted(ls_ops[n].items(), key=lambda t: (t[0][1], t[0][0])):
            cls = "mu-free" if a == n - 1 else f"mu^{a + 1 - n}"
            out(f"   n = {n}, k^{a}: {cf} {name}  [{cls}]")
            if a == n - 1:
                mu_free[(n, name)] = cf
    chk["3e_scaling_classes_by_quadrature_(n<=5,a<=4)"] = pc_dev < 1e-8
    chk["3e2_mu_free_constants_1/3_(n=3)_1/5_(n=5)_as_section_1"] = (
        pc[(3, 2)][0] == kin["LS_mu2_k2_om5"] and pc[(5, 4)][0] == kin["LS_mu2_k4_om7"])
    out(f"   scaling classes checked by quadrature at mu = 1e-6 (largest relative deviation {pc_dev:.1e})")
    # n = 3: step 1's nabla^2 V term; <pXp> = (1/2) nabla^2 V
    n3 = mu_free.get((3, "pXp"), 0)
    # sign: -(mu^2/k^2) <(omega + Y')^-1>, the n-th term (-1)^n Y'^n/omega^(n+1); times e^2 measure: (alpha/pi) k^2/omega
    ls_nabla2V = sp.simplify(sp.integrate(sp.expand(k**2 / om * resid_k * (-1) ** 3 * n3 * k**2 / om**4
                                                    * sp.Rational(1, 2)), (k, 0, sp.oo)))
    chk["3f_n=3_reproduces_step_1s_1/18"] = sp.simplify(ls_nabla2V - sp.sympify(st1["soft_longitudinal_plus_scalar"])) == 0
    out(f"   n = 3 check: nabla^2 V coefficient {ls_nabla2V} (step 1: {st1['soft_longitudinal_plus_scalar']})")
    # n = 5: E_L3's words
    lw = {"A": mu_free.get((5, "A"), 0), "S1": mu_free.get((5, "S1"), 0), "S2": mu_free.get((5, "S2"), 0),
          "W": mu_free.get((5, "W1"), 0)}
    chk["3g_n=5_W1_W2_equal"] = mu_free.get((5, "W1"), 0) == mu_free.get((5, "W2"), 0)
    ls_int = sp.simplify(sp.integrate(sp.expand(k**2 / om * resid_k * (-1) ** 5 * k**4 / om**6), (k, 0, sp.oo)))
    chk["3h_n=5_integral_+1/5"] = ls_int == sp.Rational(1, 5)
    ls_const = {w: sp.simplify(lw[w] * ls_int) for w in WORD_NAMES}
    out(f"   n = 5 words per unit k^4: {', '.join(f'{w}: {lw[w]}' for w in WORD_NAMES)}; times int = {ls_int}")

    # 4. per word: R2's soft constant beyond c_W(3) S, against the d-dimensional O(eps) term
    out("4. per word: soft = c_W(3)/3 (ln(2K/mu) - 4/3) + l_W/5; constant beyond c_W(3) S; D4's O(eps) term c1/6:")
    per_word = {}
    for w in WORD_NAMES:
        soft = sp.expand(ct[w] * kin["transverse_k4_om5"] + ls_const[w])
        beyond = sp.simplify(soft - cd[w].subs(D, 3) * S)
        c1_6 = sp.simplify(sp.diff(cd[w].subs(D, 3 - 2 * EPS), EPS).subs(EPS, 0) / 6)
        per_word[w] = {"soft": soft, "beyond_c_S": beyond, "d_dim_O(eps)_term": c1_6}
        out(f"   {w}: soft = {soft}; beyond c S: {beyond}; d-dim c1/6 = {c1_6}; beyond + c1/6 = {sp.simplify(beyond + c1_6)}")
    chk["4a_S1_S2_W_beyond_cS_equals_minus_c1/6"] = all(
        sp.simplify(per_word[w]["beyond_c_S"] + per_word[w]["d_dim_O(eps)_term"]) == 0 for w in ("S1", "S2", "W"))
    chk["4b_no_logs_beyond_cS"] = all(not per_word[w]["beyond_c_S"].has(lnmu, lnK) for w in WORD_NAMES)
    a_gap = sp.simplify(per_word["A"]["beyond_c_S"] + per_word["A"]["d_dim_O(eps)_term"])
    out(f"   A (recoil word; no q^2 or P1.P2 kernel): beyond c S + c1/6 = {a_gap} (not zero; see NOTES 37)")

    # 5. the blocks
    ek = l3.ee_kernels()
    toK = lambda kern: sp.expand(4 * kern / d4.qq)  # noqa: E731
    b = {"S1": l3.to_basis(toK(ek["S1"])), "S2": l3.to_basis(toK(ek["S2"])), "W": l3.to_basis(toK(ek["W"]))}
    chk["5a_A_has_no_q2_or_P1P2_kernel_(D4)"] = all(
        d4j["E_L3_A"]["ee"][blk]["finite"] == "0" and d4j["E_L3_A"]["ee"][blk]["lnLambda_eps"] == "0"
        for blk in ("P1.P2", "q^2"))
    out("5. blocks (alpha^2 times the kernel):")
    blocks = {}
    for blk, tkey in (("P1.P2", "P1P2"), ("q^2", "q2")):
        c0 = sp.simplify(sum(b[w][blk] * cd[w].subs(D, 3) for w in ("S1", "S2", "W")))
        c1_6 = sp.simplify(sum(b[w][blk] * per_word[w]["d_dim_O(eps)_term"] for w in ("S1", "S2", "W")))
        soft = sp.expand(sum(b[w][blk] * per_word[w]["soft"] for w in ("S1", "S2", "W")))
        delta = sp.simplify(soft - c0 * S)
        tparts = tgt["E_L_parts"][blk]["E_L3"]
        target = sp.sympify(tgt[tkey]["delta"])
        # controls: transverse only; step 1's dipole k integral in place of int k^4/omega^5
        d_trans = sp.simplify(sum(b[w][blk] * ct[w] * kin["transverse_k4_om5"] for w in ("S1", "S2", "W")) - c0 * S)
        d_dip = sp.simplify(sum(b[w][blk] * (ct[w] * kin["dipole_k2_om3"] + ls_const[w]) for w in ("S1", "S2", "W"))
                            - c0 * S)
        blocks[blk] = {"b_W": {w: str(b[w][blk]) for w in ("S1", "S2", "W")}, "c0_E_L3": str(c0),
                       "d_dim_O(eps)_term": str(c1_6), "soft_E_L3": str(soft), "delta_E_L3": str(delta),
                       "target_delta": str(target), "control_transverse_only": str(d_trans),
                       "control_dipole_integral": str(d_dip)}
        chk[f"5b_{blk}_c0_equals_D4s"] = sp.simplify(c0 - sp.sympify(tparts["c0"])) == 0
        chk[f"5c_{blk}_O(eps)_term_equals_D4s"] = sp.simplify(c1_6 - sp.sympify(tparts["O(eps)_term_c1/6"])) == 0
        chk[f"5d_{blk}_delta_free_of_logs"] = not delta.has(lnmu, lnK)
        chk[f"5e_{blk}_delta_equals_target"] = sp.simplify(delta - target) == 0
        chk[f"5f_{blk}_control_transverse_only_misses"] = sp.simplify(d_trans - target) != 0
        chk[f"5g_{blk}_control_dipole_integral_misses"] = sp.simplify(d_dip - target) != 0
        out(f"   {blk}: b_W = {blocks[blk]['b_W']}; c0(E_L3) = {c0}; d-dim c1/6 = {c1_6}")
        out(f"      soft region of E_L3 = {soft} = c0 S + ({delta}); run 27's target delta = {target}")
        out(f"      controls: transverse only {d_trans}; step 1's dipole integral {d_dip}")
    out("")
    rest = {}
    for blk, tkey in (("P1.P2", "P1P2"), ("q^2", "q2")):
        c_rest = sp.simplify(sp.sympify(tgt[tkey]["c0"]) - sp.sympify(blocks[blk]["c0_E_L3"]))
        rest[blk] = str(c_rest)
        out(f"   so the soft regions of H_L1 + H_L2 in the {blk} block must be {c_rest} S, with no constant (step 3b)")
    chk["5h_H_L1_H_L2_carry_no_O(eps)_term_(run_27)"] = all(
        tgt["E_L_parts"][blk][p]["O(eps)_term_c1/6"] == "0" for blk in ("P1.P2", "q^2") for p in ("H_L1", "H_L2"))
    out("")
    out("Checks: " + ", ".join(f"{kk}: {'pass' if v else 'FAIL'}" for kk, v in chk.items()))
    allok = all(chk.values())
    out(f"All checks pass: {allok}")

    res = {"stage": "D10 part 5, step 3a (soft region of E_L3 at photon mass)", "checks": chk,
           "all_checks_pass": bool(allok),
           "units": "alpha/pi times each word; blocks in alpha^2 times the kernel; ln_mu = ln(mu/m), ln_K = ln(K/m)",
           "k_integrals": {kk: str(v) for kk, v in kin.items()},
           "transverse_word_coefficients_d3": {w: str(ct[w]) for w in WORD_NAMES},
           "longitudinal_scalar_n5_word_coefficients": {w: str(lw[w]) for w in WORD_NAMES},
           "longitudinal_scalar_n5_integral": str(ls_int),
           "per_word": {w: {kk: str(v) for kk, v in per_word[w].items()} for w in WORD_NAMES},
           "A_word_gap": str(a_gap), "blocks": blocks, "H_L1_plus_H_L2_soft_required": rest,
           "not_done": ["the soft regions of H_L1 and H_L2 at photon mass for the q^2 and P1.P2 blocks (step 3b)",
                        "word A's gap, in the NN, NF and q blocks, whose poles pair with chi (pole map)"],
           "inputs": ["d4_l3.py and .json (words, c_W(d), kernels)", "d10_r2_hydrogen.py and .json (S, kernel)",
                      "d10_r2_step3_targets.json (targets)"]}
    (pathlib.Path(outdir) / "d10_r2_l3_soft.json").write_text(json.dumps(res, indent=1) + "\n")
    text = "\n".join(lines)
    (pathlib.Path(outdir) / "d10_r2_l3_soft_output.txt").write_text(text + "\n")
    print(text)
    return 0 if allok else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
