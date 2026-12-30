#!/usr/bin/env python3
"""W5 stage D1 part 2, step 3d, part 2a (NOTES 50g item 2): R2's four-p words S1, S2 and W1 + W2 in d = 3 - 2 eps
dimensions with the massive photon, and their local lam^2 part in the one-electron two-Coulomb amplitude.

    python helium/w5/d1_chi_mu_words4.py      # writes d1_chi_mu_words4.json and d1_chi_mu_words4_output.txt

Pushed before its output. No printed value is read. Inputs, all our own: step 3c's word rules (d1_chi_mu_gate.py:
words, classify, radial at d = 3 with the cutoff K), step 3d part 1's d-dimensional pieces (d1_chi_mu_regions.py:
the measure n(eps), the radial Gamma formulas, their quadrature routine) and its committed results
(d1_chi_mu_regions.json: R, word A, the dipole unit), 37b's committed per-word soft regions at d = 3
(d10_r2_l3_soft.json, per_word), D4's word coefficients c_W(d) (d4_l3.json) and R2's committed block contents
(d10_r2_chi_blocks.json: word_content, c0). Units: alpha/pi, m = 1, the Feynman-gauge photon of mass mu,
(4 pi)^eps Gamma(1 + eps) pulled out, Mm = mu^(-2 eps), as in step 3d part 1. One unit of S in d dimensions is
half the dipole unit, Mm/(6 eps) (run 41: the dipole unit is Mm/(3 eps) exactly).

Why (50c, 50g). Run 41 found the amplitude's soft region at mu^0 to be word A plus a remainder R = -Mm/(6 eps),
exactly -1/2 dipole unit. R2's bookkeeping (50c's reading) says R has two parts: the X^1 words with four p's
(E_L3's S1, S2, W1 + W2, +1 unit of S in the Z^2/r1^4 block) and H_L's relativistic parts (-2 units). This part
derives the first of them from the words, in the amplitude's own regulator; H_L's parts are the next part.

The words. Step 3c's kernels E_T (two transverse modes, dipole letters p at both ends) and E_LS (longitudinal minus
scalar, (mu^2/k^2) <(Y + omega)^-1>), Y = X + P + K2, P = k.p, K2 = k^2/2, with its coefficients (-1)^n (1/2)^nK and
its word census (gate.words, gate.classify). The four-p X^1 classes at mu^0 are, through six letters: T: XPP, PXP,
PPX; LS: PXPPP, PPXPP, PPPXP (no K2 letter can join at mu^0). Their P letters carry the photon's direction, so the
angular average is a tensor one, done here from the isotropic averages in d dimensions:
    <khat_a1 ... khat_a2n> = (sum over pairings of products of deltas)/(d (d + 2) ... (d + 2n - 2)),
and for T the polarization sum delta_ij - khat_i khat_j is averaged together with the P's. Each pairing of the p
indices is canonicalized (p's commute with each other, not with X; left and right of X): (2 | 2) with no crossing
pair -> S2 = p^2 X p^2; (2 | 2) with two crossing pairs -> S1 = p^a p^b X p^a p^b; (3 | 1) -> W1 = p^2 p^a X p^a;
(1 | 3) -> W2 = p^a X p^a p^2. The same code on the two-p X^1 class gives the dipole word p^a X p^a.
Radial integrals: in d dimensions, reg.radial_gamma (k^(d-1+a)/omega^(n+2) for T; mu^2 k^(d-3+a)/omega^(n+2) for
LS) with the measure n(eps); at d = 3 with the cutoff, gate.radial, as in steps 3a and 3c.

The two-Coulomb amplitude. As in step 3c: an operator that gives c <(grad V)^2> on an eigenstate is the term
c q1.q2 (4-vector) of the stripped lam^2 kernel; (grad V)^2's Born term is (i q1).(i q2) = -q1vec.q2vec. For the
four-p words, on exact scattering states psi_1, psi_3 of energy E (X psi = 0, <psi| X = 0), D4's identities hold:
<A X A> = (1/2)<[A, [V, A]]> (S1: A = p^a p^b; S2: A = p^2) and <W1 + W2> = <[p^2 p^a, [V, p^a]]>. These are
single-V operators, <p'|[A, [V, B]]|p> = -(A(p') - A(p)).(B(p') - B(p)) V(p' - p). Their order-V^2 part comes from
the Born terms of the states: kernel N(p1, p2, p3) G0(p2), N = O(p1, p2) + O(p2, p3), G0 = 1/(E - p2^2/2),
p1^2 = p3^2 = 2E. In invariants (E, u = p2^2, z = p1.p3, Q1 = q1vec^2, Q2 = q2vec^2; p1.p2 = (2E + u - Q1)/2,
p2.p3 = (2E + u - Q2)/2):
  - nonlocal part: N0 = N at u = 2E, times G0: the on-shell single-V vertex at each Coulomb vertex, a function of
    q^2 and E, times the tree (the terms that the subtraction of the form factors in T^(1) mirrors);
  - local part: L = (N - N0)/(E - u/2), a polynomial (exact division is a check);
  - L symmetrized under p2 -> p1 + p3 - p2 (step 2b, 46c): Q1 <-> Q2, u -> 2 z + Q1 + Q2 - u;
  - then written in the basis s12 = q1.q2 (4-vector; = -q1vec.q2vec = z + (Q1 + Q2)/2 - 2E), Q4 = q1^2 + q2^2
    (4-vector; = -(Q1 + Q2)) and E. On the energy shell these three span the symmetric local terms of degree 2.
  This split is a convention (here: the vertex as a function of q^2 and E, as T^(1)'s subtraction is a function of
  q^2). Only the sum of all pieces, H_L's and the mirror of the subtraction included, is free of it, and that sum
  must be pure s12, as step 3b's amplitude is. A second route, the direct Born series of <A X B> with X = H0 - E + V
  (terms A1 B2 + A2 B3 - A2 B2, times G0), must give the same local part: it differs only by external-leg terms with
  a numerator free of p2 (-(1/2)(A1 B1 + A3 B3) per word), which are nonlocal in any convention.

Checks (all must pass; the JSON records each):
  1. angular averages: the isotropic formula against explicit integration over the 2-sphere (d = 3), every index
     tuple of four indices, and the T projector's average of two P's at d = 3 likewise;
  2. normalization at d = 3 with the cutoff: the four-p classes give 37b's committed soft regions per word, S1, S2
     and W1 + W2 (d10_r2_l3_soft.json per_word), exactly; W1 and W2 get the same coefficient;
  3. the same tensor code on the two-p X^1 class (T: X; LS: PXP) gives run 41's committed d-dimensional dipole unit
     (transverse and LS separately), exactly in eps;
  4. the d-dimensional classes: the transverse class of each word divided by D4's c_W(d) is the same function of
     eps for S1, S2 and W (D4 solved its tensor in symbolic d); each class's pole is c_W(3)/(6 eps); the LS classes
     have no pole; the radial formulas used agree with quadrature at eps = 0.2 (reg.quad_radial, relative 1e-40);
  5. the two-Coulomb kernels: exact division; the identity route and the direct Born route have the same local part,
     and their difference is -(1/2)(A1 B1 + A3 B3) exactly; the local parts' s12 coefficients equal R2's committed
     Z^2/r1^4 contents of S1, S2, W (d10_r2_chi_blocks.json word_content NN: 1, 2, 2); word A's Born term is s12;
  6. negative controls, each must fail: the T projector averaged without the P's direction ((d - 1)/d times
     delta_ab/d) and the LS average taken pairwise (1/d^2) fail check 2; the direct route without its X -> H0 - E
     term (-A2 B2) fails check 5; the convention with p1.p2, p2.p3 kept as coordinates (u -> 2E there) gives S1 a
     different s12 content from D4's (so check 5 tests the convention, not only the algebra).

What is read off (exact in eps):
  - each word's class in d dimensions, and whether it is exactly c_W(3) units of S, Mm c_W(3)/(6 eps);
  - F4 = sum_W class_W x (s12, Q4, E content of W): the four-p words' part of the soft region at mu^0;
  - the part left for H_L's relativistic terms and the mirror of T^(1)'s subtraction: s12: R - F4_s12, Q4:
    -F4_Q4, E: -F4_E (step 3b's soft region is pure s12). Its s12 part is set beside c0(H_L1 + H_L2) = -2 units of S
    in Z^2/r1^4 (d10_r2_chi_blocks.json c0), 50c's reading; recorded, not a check.

Not covered: H_L's relativistic parts and the mirror of the subtraction (the next part); words with six p's (lam^4);
the magnetic coupling and the charge density's corrections (argued, 49d). The LS kernel is taken in d dimensions
unchanged, as in part 1 (50d).
"""

import itertools
import json
import pathlib
import sys
import time

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d1_chi_mu_gate as gate  # noqa: E402  (step 3c: words, classify, radial at d = 3 with the cutoff)
import d1_chi_mu_regions as reg  # noqa: E402  (step 3d part 1: N_EPS, radial_gamma, quad_radial)

eps = reg.eps
D_EPS = 3 - 2 * eps
mu = gate.mu
ln_mu, ln_K = gate.ln_mu, gate.ln_K
dsym = sp.symbols("d", positive=True)
WORD_ORDER = ("S1", "S2", "W1", "W2")


# ---------------------------------------------------------------------------------------------------------------
# angular averages and canonical words
# ---------------------------------------------------------------------------------------------------------------

def pairings(items):
    """All perfect matchings of a list (as lists of pairs)."""
    if not items:
        yield []
        return
    a = items[0]
    for k in range(1, len(items)):
        b = items[k]
        rest = items[1:k] + items[k + 1:]
        for p in pairings(rest):
            yield [(a, b)] + p


def iso_average(labels, dim):
    """<khat_l1 ... khat_l2n> as [(coefficient, [pairs of labels])]."""
    n = len(labels)
    if n % 2:
        return []
    den = sp.Integer(1)
    for j in range(n // 2):
        den *= dim + 2 * j
    return [(1 / den, [(labels[a], labels[b]) for a, b in pm]) for pm in pairings(list(range(n)))]


def canonical(left, right, pairs):
    """Canonical one-X word from the index labels left and right of X and a full pairing."""
    side = {lab: "L" for lab in left}
    side.update({lab: "R" for lab in right})
    cross = sum(1 for a, b in pairs if side[a] != side[b])
    key = (len(left), len(right), cross)
    table = {(2, 2, 0): "S2", (2, 2, 2): "S1", (3, 1, 1): "W1", (1, 3, 1): "W2", (1, 1, 1): "D"}
    if key not in table:
        raise ValueError(f"unexpected word shape {key}")
    return table[key]


def angular_terms(kernel, nPl, nPr, dim, control=None):
    """Angular average of one word, as {canonical word: coefficient}. T: dipole indices i (left end), j (right end),
    projector delta_ij - khat_i khat_j; LS: the P letters only. control: 'T_no_direction' averages the projector
    alone ((dim - 1)/dim delta_ij) times the P's average; 'LS_pairwise' takes the four P's as two independent pairs."""
    Pl = [f"l{k}" for k in range(nPl)]
    Pr = [f"r{k}" for k in range(nPr)]
    out = {}

    def add(coef, left, right, pairs):
        w = canonical(left, right, pairs)
        out[w] = out.get(w, 0) + coef

    if kernel == "T":
        left, right = ["i"] + Pl, Pr + ["j"]
        if control == "T_no_direction":
            for c, pr in iso_average(Pl + Pr, dim):
                add((dim - 1) / dim * c, left, right, [("i", "j")] + pr)
        else:
            for c, pr in iso_average(Pl + Pr, dim):
                add(c, left, right, [("i", "j")] + pr)
            for c, pr in iso_average(["i", "j"] + Pl + Pr, dim):
                add(-c, left, right, pr)
    else:
        left, right = Pl, Pr
        labs = Pl + Pr
        if control == "LS_pairwise" and len(labs) == 4:
            # each pairing weighted as two independent pairs, 1/dim^2, in place of 1/(dim (dim + 2))
            for pm in pairings(labs):
                add(1 / dim**2, left, right, pm)
        else:
            for c, pr in iso_average(labs, dim):
                add(c, left, right, pr)
    return {k: sp.simplify(v) for k, v in out.items()}


def sphere_check():
    """Check 1: the isotropic averages at d = 3 against explicit integration over the sphere."""
    th, ph = sp.symbols("theta phi", real=True)
    n = [sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)]

    def avg(expr):
        return sp.simplify(sp.integrate(sp.integrate(expr * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi))
                           / (4 * sp.pi))

    ok = True
    worst = []
    cache = {}

    def mono(idx):
        key = tuple(sorted(idx))
        if key not in cache:
            e = sp.Integer(1)
            for k in idx:
                e *= n[k]
            cache[key] = avg(e)
        return cache[key]

    for idx in itertools.product(range(3), repeat=4):
        # iso_average on numeric labels: a pairing contributes when each pair has equal labels
        formula = sum(c * (1 if all(a == b for a, b in pr) else 0) for c, pr in iso_average(list(idx), 3))
        if sp.simplify(mono(idx) - formula) != 0:
            ok = False
            worst.append(str(idx))
    # the T projector with two P's: <(delta_ij - n_i n_j) n_a n_b> for all (i, j, a, b), from the sphere integrals
    for idx in itertools.product(range(3), repeat=4):
        i, j, a, b = idx
        direct = (1 if i == j else 0) * mono((a, b)) - mono((i, j, a, b))
        formula = (sp.Integer(1 if i == j else 0) * (sp.Rational(1, 3) if a == b else 0)
                   - sum(c * (1 if all(x == y for x, y in pr) else 0) for c, pr in iso_average([i, j, a, b], 3)))
        if sp.simplify(direct - formula) != 0:
            ok = False
            worst.append("T" + str(idx))
    return ok, worst


# ---------------------------------------------------------------------------------------------------------------
# the classes
# ---------------------------------------------------------------------------------------------------------------

def word_split(w):
    """(number of P left of the single X, number right of it, number of K2) for a one-X word."""
    pos = w.index("X")
    return w[:pos].count("P"), w[pos + 1:].count("P"), w.count("K")


def classes(n_p, mode, control=None):
    """{canonical word: coefficient} of the X^1 class with n_p p's at mu^0, summed over both kernels and all words
    through six letters. mode 'd': d dimensions, per Mm (Gamma form); mode 'd3': d = 3 with the cutoff K.
    Returns (total, transverse part, LS part, words used)."""
    tot = {"T": {}, "LS": {}}
    used = {"T": [], "LS": []}
    for kernel in ("T", "LS"):
        for w in gate.words(6):
            ok, np_, nX, a, n = gate.classify(w, kernel)
            if not ok or np_ != n_p or nX != 1 or a + 1 - n != 0:
                continue
            nPl, nPr, nK = word_split(w)
            coeff = (-1) ** n * sp.Rational(1, 2) ** nK
            if mode == "d":
                dim = D_EPS
                if kernel == "T":
                    rad = reg.N_EPS * reg.radial_gamma(a, n + 2)
                else:
                    rad = reg.N_EPS * reg.radial_gamma(a - 2, n + 2)
            else:
                dim = sp.Integer(3)
                if kernel == "T":
                    rad = gate.radial(2 + a, n + 2, None)
                else:
                    rad = mu**2 * gate.radial(a, n + 2, None)
            ang = angular_terms(kernel, nPl, nPr, dim, control=control)
            for cw, c in ang.items():
                tot[kernel][cw] = tot[kernel].get(cw, 0) - coeff * rad * c
            used[kernel].append(w)
    keys = set(tot["T"]) | set(tot["LS"])
    total = {k: tot["T"].get(k, 0) + tot["LS"].get(k, 0) for k in keys}
    return total, tot["T"], tot["LS"], used


def rational(expr):
    return sp.cancel(sp.gammasimp(sp.expand_func(expr)))


# ---------------------------------------------------------------------------------------------------------------
# the two-Coulomb kernels
# ---------------------------------------------------------------------------------------------------------------

E, u, z, Q1, Q2, x, y = sp.symbols("E u z Q1 Q2 x y")
s12, Q4 = sp.symbols("s12 Q4")


def dot(P, Q):
    table = {(1, 1): 2 * E, (3, 3): 2 * E, (2, 2): u, (1, 2): x, (2, 1): x, (2, 3): y, (3, 2): y, (1, 3): z, (3, 1): z}
    return table[(P, Q)]


def AB(word, P, Q):
    """sum over indices of A(p_P) B(p_Q) for the word <A X B>."""
    if word == "S1":
        return dot(P, Q) ** 2
    if word == "S2":
        return dot(P, P) * dot(Q, Q)
    if word == "W1":   # p^2 p^a X p^a: A = p^2 p^a, B = p^a
        return dot(P, P) * dot(P, Q)
    if word == "W2":   # p^a X p^a p^2: A = p^a, B = p^a p^2
        return dot(P, Q) * dot(Q, Q)
    raise ValueError(word)


def O_vertex(word, Pp, P):
    """<p'|[A, [V, B]]|p>/V = -(A(p') - A(p)).(B(p') - B(p))."""
    return -(AB(word, Pp, Pp) - AB(word, Pp, P) - AB(word, P, Pp) + AB(word, P, P))


def numerator_identity(name):
    """S1, S2: (1/2)<[A, [V, A]]>; W = W1 + W2: <[p^2 p^a, [V, p^a]]> (= O built from W1's A and B)."""
    if name in ("S1", "S2"):
        return sp.expand(sp.Rational(1, 2) * (O_vertex(name, 1, 2) + O_vertex(name, 2, 3)))
    if name == "W":
        return sp.expand(O_vertex("W1", 1, 2) + O_vertex("W1", 2, 3))
    raise ValueError(name)


def numerator_direct(name, drop_X0=False):
    """Direct Born series of <A X B>: A1 B2 + A2 B3 - A2 B2 (the last from X -> H0 - E between two Born terms)."""
    parts = ("W1", "W2") if name == "W" else (name,)
    tot = 0
    for w in parts:
        tot += AB(w, 1, 2) + AB(w, 2, 3) - (0 if drop_X0 else AB(w, 2, 2))
    return sp.expand(tot)


def external_leg(name):
    parts = ("W1", "W2") if name == "W" else (name,)
    return sp.expand(sum(-sp.Rational(1, 2) * (AB(w, 1, 1) + AB(w, 3, 3)) for w in parts))


def split_q2(N):
    """The q^2 convention: x, y -> functions of Q1, Q2; N0 = N at u = 2E; L = (N - N0)/(E - u/2)."""
    Nq = sp.expand(N.subs({x: (2 * E + u - Q1) / 2, y: (2 * E + u - Q2) / 2}, simultaneous=True))
    N0 = sp.expand(Nq.subs(u, 2 * E))
    q, r = sp.div(sp.Poly(Nq - N0, u), sp.Poly(E - u / 2, u))
    return N0, sp.expand(q.as_expr()), sp.expand(r.as_expr())


def split_x(N):
    """Control: the convention with p1.p2, p2.p3 kept as coordinates; L then rewritten in Q1, Q2."""
    N0 = sp.expand(N.subs(u, 2 * E))
    q, r = sp.div(sp.Poly(sp.expand(N - N0), u), sp.Poly(E - u / 2, u))
    L = sp.expand(q.as_expr().subs({x: (2 * E + u - Q1) / 2, y: (2 * E + u - Q2) / 2}, simultaneous=True))
    return N0, L, sp.expand(r.as_expr())


def symmetrize_and_basis(L):
    """(L + L')/2 under p2 -> p1 + p3 - p2, then the coefficients of s12, Q4, E (and whatever is left)."""
    Lp = L.subs({Q1: Q2, Q2: Q1, u: 2 * z + Q1 + Q2 - u}, simultaneous=True)
    Ls = sp.expand((L + Lp) / 2)
    Qs = sp.symbols("Qs")
    Ls2 = sp.expand(Ls.subs(Q2, Qs - Q1))
    # z = s12 + Q4/2 + 2E, Qs = Q1 + Q2 = -Q4
    Lb = sp.expand(Ls2.subs({z: s12 + Q4 / 2 + 2 * E, Qs: -Q4}, simultaneous=True))
    coeffs = {"s12": Lb.coeff(s12), "Q4": Lb.coeff(Q4), "E": Lb.coeff(E)}
    rest = sp.expand(Lb - coeffs["s12"] * s12 - coeffs["Q4"] * Q4 - coeffs["E"] * E)
    return Ls, coeffs, rest


def s12_def_check():
    """s12 = -q1vec.q2vec = z + (Q1 + Q2)/2 - 2E in these invariants (q1vec.q2vec = p1.p2 - p1.p3 - p2^2 + p2.p3)."""
    q1q2 = x - z - u + y
    expr = sp.expand(q1q2.subs({x: (2 * E + u - Q1) / 2, y: (2 * E + u - Q2) / 2}, simultaneous=True))
    return sp.expand(-expr - (z + (Q1 + Q2) / 2 - 2 * E)) == 0


# ---------------------------------------------------------------------------------------------------------------

def laurent(expr, order=1):
    return sp.expand(sp.series(expr, eps, 0, order).removeO())


def main(outdir=HERE):
    t0 = time.time()
    l3 = json.loads((HERE / "d10_r2_l3_soft.json").read_text())
    blocks = json.loads((HERE / "d10_r2_chi_blocks.json").read_text())
    regions = json.loads((HERE / "d1_chi_mu_regions.json").read_text())
    d4 = json.loads((HERE / "d4_l3.json").read_text())
    loc = {"ln_K": ln_K, "ln_mu": ln_mu, "log": sp.log, "pi": sp.pi, "epsilon": eps}
    per_word_37b = {w: sp.sympify(l3["per_word"][w]["soft"], locals=loc) for w in ("S1", "S2", "W")}
    content_NN = {w: sp.Rational(blocks["word_content"][w]["NN"]) for w in ("A", "S1", "S2", "W")}
    c0_HL_NN = sp.Rational(blocks["c0"]["NN"]["H_L1+H_L2"])
    r41 = regions["results"]["mu0"]
    R41 = sp.sympify(r41["R_soft_minus_word_A_per_Mm"], locals=loc)
    dip41 = {k: sp.sympify(v, locals=loc) for k, v in r41["dipole_unit_d_dim_per_Mm"].items()}
    soft41 = sp.sympify(r41["soft_component_chi_per_Mm"], locals=loc)
    wordA41 = sp.sympify(r41["word_A_d_dim_per_Mm"]["sum"], locals=loc)
    cw = d4["coefficients_of_alpha/pi_I_eps"]
    cW = {"S1": sp.sympify(cw["B S1"], locals={"d": dsym}), "S2": sp.sympify(cw["B S2"], locals={"d": dsym}),
          "W": sp.sympify(cw["C W1 + W2"], locals={"d": dsym})}

    checks, res = {}, {}

    # 1. angular averages on the sphere
    ok1, bad1 = sphere_check()
    checks["1_isotropic_averages_against_sphere_integration_d3"] = ok1
    res["sphere_check_failures"] = bad1

    # 2. d = 3 with the cutoff against 37b
    tot3, T3, LS3, used3 = classes(4, "d3")
    per3 = {"S1": sp.expand(tot3.get("S1", 0)), "S2": sp.expand(tot3.get("S2", 0)),
            "W1": sp.expand(tot3.get("W1", 0)), "W2": sp.expand(tot3.get("W2", 0))}
    res["d3_cutoff_per_word"] = {k: str(v) for k, v in per3.items()}
    res["d3_cutoff_37b_per_word"] = {k: str(v) for k, v in per_word_37b.items()}
    res["words_used"] = used3
    ok2 = (sp.expand(per3["S1"] - per_word_37b["S1"]) == 0 and sp.expand(per3["S2"] - per_word_37b["S2"]) == 0
           and sp.expand(per3["W1"] - per3["W2"]) == 0 and sp.expand(per3["W1"] - per_word_37b["W"]) == 0)
    checks["2_d3_cutoff_classes_equal_37b_per_word_soft_regions"] = ok2

    # 3. the two-p X^1 class (dipole) in d dimensions against run 41
    totD, TD, LSD, usedD = classes(2, "d")
    dipT, dipLS = rational(TD.get("D", 0)), rational(LSD.get("D", 0))
    res["dipole_unit_this_code"] = {"transverse": str(dipT), "LS": str(dipLS), "words": usedD}
    checks["3_tensor_code_on_two_p_class_gives_run41_dipole_unit"] = (
        sp.cancel(dipT - dip41["transverse"]) == 0 and sp.cancel(dipLS - dip41["LS"]) == 0)

    # 4. d-dimensional classes
    totd, Td, LSd, usedd = classes(4, "d")
    cls = {}
    for wname in ("S1", "S2", "W1", "W2"):
        gT, gL = Td.get(wname, 0), LSd.get(wname, 0)
        rT, rL = rational(gT), rational(gL)
        cls[wname] = {"T": rT, "LS": rL, "sum": sp.cancel(rT + rL), "gamma_T": gT, "gamma_LS": gL}
    # W = W1 + W2 per unit <W1 + W2>: the common coefficient
    w_equal = sp.cancel(cls["W1"]["sum"] - cls["W2"]["sum"]) == 0 and sp.cancel(cls["W1"]["T"] - cls["W2"]["T"]) == 0
    per_d = {"S1": cls["S1"], "S2": cls["S2"], "W": cls["W1"]}
    num_ok = True
    for wname in ("S1", "S2", "W1", "W2"):
        num_ok = num_ok and reg.num_equal(cls[wname]["gamma_T"], cls[wname]["T"]) \
            and reg.num_equal(cls[wname]["gamma_LS"], cls[wname]["LS"])
    ratios = {w: sp.cancel(per_d[w]["T"] / cW[w].subs(dsym, D_EPS)) for w in ("S1", "S2", "W")}
    ratio_same = sp.cancel(ratios["S1"] - ratios["S2"]) == 0 and sp.cancel(ratios["S1"] - ratios["W"]) == 0
    poles = {w: sp.cancel(sp.limit(eps * per_d[w]["sum"], eps, 0)) for w in ("S1", "S2", "W")}
    pole_ok = all(sp.cancel(poles[w] - cW[w].subs(dsym, 3) / 6) == 0 for w in poles)
    ls_no_pole = all(sp.limit(eps * per_d[w]["LS"], eps, 0) == 0 for w in per_d)
    quad = {f"k^(d-1+{m})/omega^{s}": reg.quad_radial(m, s, sp.Rational(1, 5)) for (m, s) in sorted(reg._RADIAL_USED)}
    quad_ok = all(v < 1e-40 for v in quad.values())
    checks["4_d_dim_classes_ratio_to_D4_cW_poles_LS_finite_quadrature"] = bool(
        w_equal and num_ok and ratio_same and pole_ok and ls_no_pole and quad_ok)
    unitS = 1 / (6 * eps)   # one unit of S per Mm
    exact_units = {w: sp.cancel(per_d[w]["sum"] - cW[w].subs(dsym, 3) * unitS) == 0 for w in per_d}
    res["d_dim_classes_per_Mm"] = {
        w: {"transverse": str(per_d[w]["T"]), "LS": str(per_d[w]["LS"]), "sum": str(per_d[w]["sum"]),
            "laurent_through_eps0": str(laurent(per_d[w]["sum"])),
            "transverse_over_D4_cW(d)": str(ratios[w]), "pole_residue": str(poles[w]),
            "equals_cW(3)_units_of_S_exactly": bool(exact_units[w])} for w in per_d}
    res["W1_equals_W2"] = bool(w_equal)
    res["radial_quadrature_relative_differences_eps_0.2"] = quad

    # 5. the two-Coulomb kernels
    kern = {}
    ok5 = s12_def_check()
    for name in ("S1", "S2", "W"):
        Nid = numerator_identity(name)
        Ndir = numerator_direct(name)
        N0i, Li, ri = split_q2(Nid)
        N0d, Ld, rd = split_q2(Ndir)
        diff = sp.expand(Ndir - Nid)
        Lsi, ci, resti = symmetrize_and_basis(Li)
        Lsd, cd, restd = symmetrize_and_basis(Ld)
        kern[name] = {"N_identity": str(Nid), "N_direct": str(Ndir), "direct_minus_identity": str(diff),
                      "external_leg_-(1/2)(A1B1+A3B3)": str(external_leg(name)),
                      "nonlocal_N0_q2_convention": str(sp.factor(N0i)), "local_q2_convention": str(Li),
                      "local_symmetrized": str(Lsi), "basis_s12_Q4_E": {k: str(v) for k, v in ci.items()},
                      "basis_rest": str(resti)}
        ok5 = ok5 and ri == 0 and rd == 0 and sp.expand(Li - Ld) == 0 and resti == 0 and restd == 0 \
            and sp.expand(diff + external_leg(name)) == 0 and all(sp.expand(ci[k] - cd[k]) == 0 for k in ci) \
            and sp.expand(ci["s12"] - content_NN[name]) == 0
        kern[name]["_coeffs"] = ci
    # word A: (grad V)^2's Born term is s12
    bornA = sp.expand(-(x - z - u + y))
    LA = sp.expand(bornA.subs({x: (2 * E + u - Q1) / 2, y: (2 * E + u - Q2) / 2}, simultaneous=True))
    _, cA, restA = symmetrize_and_basis(LA)
    ok5 = ok5 and sp.expand(cA["s12"] - content_NN["A"]) == 0 and cA["Q4"] == 0 and cA["E"] == 0 and restA == 0
    kern["A_born_(gradV)^2"] = {"basis_s12_Q4_E": {k: str(v) for k, v in cA.items()}}
    checks["5_two_Coulomb_kernels_two_routes_and_D4_contents"] = bool(ok5)

    # 6. negative controls
    ctl = {}
    for cname in ("T_no_direction", "LS_pairwise"):
        tc, _, _, _ = classes(4, "d3", control=cname)
        m = (sp.expand(tc.get("S1", 0) - per_word_37b["S1"]) == 0 and sp.expand(tc.get("S2", 0) - per_word_37b["S2"]) == 0
             and sp.expand(tc.get("W1", 0) - per_word_37b["W"]) == 0)
        ctl[cname] = {"S1": str(sp.expand(tc.get("S1", 0))), "S2": str(sp.expand(tc.get("S2", 0))),
                      "W1": str(sp.expand(tc.get("W1", 0))), "matches_37b": bool(m)}
    ndrop = numerator_direct("S1", drop_X0=True)
    _, Ldrop, _ = split_q2(ndrop)
    _, cdrop, _ = symmetrize_and_basis(Ldrop)
    ctl["direct_route_without_X0_term_S1"] = {k: str(v) for k, v in cdrop.items()}
    ctl["direct_route_without_X0_term_matches"] = bool(all(sp.expand(cdrop[k] - kern["S1"]["_coeffs"][k]) == 0
                                                          for k in cdrop))
    _, Lx, _ = split_x(numerator_identity("S1"))
    _, cx, restx = symmetrize_and_basis(Lx)
    ctl["x_convention_S1"] = {k: str(v) for k, v in cx.items()}
    ctl["x_convention_S1_rest"] = str(restx)
    ctl["x_convention_S1_s12_equals_D4_content"] = bool(sp.expand(cx["s12"] - content_NN["S1"]) == 0)
    res["negative_controls"] = ctl
    checks["6_negative_controls_fail"] = not (ctl["T_no_direction"]["matches_37b"] or ctl["LS_pairwise"]["matches_37b"]
                                              or ctl["direct_route_without_X0_term_matches"]
                                              or ctl["x_convention_S1_s12_equals_D4_content"])

    # read off: F4 and the part left for H_L and the subtraction's mirror
    F4 = {k: sp.cancel(sum(per_d[w]["sum"] * kern[w]["_coeffs"][k] for w in ("S1", "S2", "W"))) for k in ("s12", "Q4", "E")}
    left = {"s12": sp.cancel(R41 - F4["s12"]), "Q4": sp.cancel(-F4["Q4"]), "E": sp.cancel(-F4["E"])}
    dip = sp.cancel(dip41["sum"])
    res["F4_four_p_words_per_Mm"] = {k: str(v) for k, v in F4.items()}
    res["F4_s12_in_units_of_S"] = str(sp.cancel(F4["s12"] / unitS))
    res["R_run41_per_Mm"] = str(R41)
    res["left_for_H_L_and_subtraction_mirror_per_Mm"] = {k: str(v) for k, v in left.items()}
    res["left_s12_in_units_of_S"] = str(sp.cancel(left["s12"] / unitS))
    res["left_s12_over_dipole_unit"] = str(sp.cancel(left["s12"] / dip))
    res["c0_H_L1+H_L2_in_Z2/r1^4_units_of_S"] = str(c0_HL_NN)
    res["reading_left_s12_equals_c0_HL_units_of_S_exactly"] = bool(sp.cancel(left["s12"] - c0_HL_NN * unitS) == 0)
    res["soft_decomposition_check"] = {
        "soft_run41": str(soft41), "word_A_run41": str(wordA41),
        "A_plus_F4_plus_left": str(sp.cancel(wordA41 + F4["s12"] + left["s12"])),
        "equal": bool(sp.cancel(wordA41 + F4["s12"] + left["s12"] - soft41) == 0)}
    res["kernels"] = {k: {kk: vv for kk, vv in v.items() if kk != "_coeffs"} for k, v in kern.items()}

    out = {
        "stage": "W5 D1 part 2, step 3d part 2a (NOTES 50g item 2): the four-p words S1, S2, W1 + W2 in d = 3 - 2 eps "
                 "with the massive photon, and their local lam^2 part in the two-Coulomb amplitude",
        "units": "alpha/pi; m = 1; Feynman-gauge photon of mass mu; (4 pi)^eps Gamma(1 + eps) pulled out; Mm = "
                 "mu^(-2 eps); per Mm; one unit of S = Mm/(6 eps); s12 = q1.q2, Q4 = q1^2 + q2^2 (4-vectors), E",
        "checks": checks, "all_checks_pass": all(checks.values()), "results": res,
        "inputs": ["helium/w5/d1_chi_mu_gate.py (words, classify, radial)",
                   "helium/w5/d1_chi_mu_regions.py (N_EPS, radial_gamma, quad_radial, num_equal) and .json (mu0)",
                   "helium/w5/d10_r2_l3_soft.json (per_word)", "helium/w5/d4_l3.json (coefficients c_W(d))",
                   "helium/w5/d10_r2_chi_blocks.json (word_content, c0)"],
        "seconds": round(time.time() - t0, 1)}
    (outdir / "d1_chi_mu_words4.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")

    lines = ["W5 D1 part 2, step 3d part 2a: the four-p words in d dimensions and their two-Coulomb local part",
             f"(units: {out['units']})", ""]
    lines.append("Classes in d = 3 - 2 eps (per Mm; transverse + LS):")
    for w in ("S1", "S2", "W"):
        r = res["d_dim_classes_per_Mm"][w]
        lines.append(f"  {w}: T {r['transverse']}; LS {r['LS']}; sum {r['sum']}; exactly c_W(3) units of S: "
                     f"{r['equals_cW(3)_units_of_S_exactly']}")
    lines.append("d = 3 with the cutoff (37b's per-word soft regions):")
    for w in ("S1", "S2", "W1", "W2"):
        lines.append(f"  {w}: {res['d3_cutoff_per_word'][w]}")
    lines.append("Two-Coulomb local part, symmetrized, basis (s12, Q4, E):")
    for k in ("S1", "S2", "W", "A_born_(gradV)^2"):
        lines.append(f"  {k}: {res['kernels'][k]['basis_s12_Q4_E']}")
    lines.append(f"F4 (four-p words, per Mm): {res['F4_four_p_words_per_Mm']}; s12 in units of S: "
                 f"{res['F4_s12_in_units_of_S']}")
    lines.append(f"R (run 41): {res['R_run41_per_Mm']}")
    lines.append(f"Left for H_L and the subtraction's mirror (per Mm): {res['left_for_H_L_and_subtraction_mirror_per_Mm']}"
                 f"; s12 in units of S: {res['left_s12_in_units_of_S']}; over the dipole unit: "
                 f"{res['left_s12_over_dipole_unit']}")
    lines.append(f"  c0(H_L1 + H_L2) in Z^2/r1^4: {c0_HL_NN} units of S; equal exactly: "
                 f"{res['reading_left_s12_equals_c0_HL_units_of_S_exactly']}")
    lines.append(f"Soft region = word A + F4 + left: {res['soft_decomposition_check']['equal']}")
    lines.append("Negative controls: " + json.dumps({k: (v.get("matches_37b") if isinstance(v, dict) and
                                                          "matches_37b" in v else v)
                                                      for k, v in ctl.items() if not k.endswith("_S1")}))
    lines.append("")
    for k, v in checks.items():
        lines.append(f"check {k}: {'pass' if v else 'FAIL'}")
    lines.append(f"all checks pass: {out['all_checks_pass']}  ({out['seconds']} s)")
    (outdir / "d1_chi_mu_words4_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return out


if __name__ == "__main__":
    main()
