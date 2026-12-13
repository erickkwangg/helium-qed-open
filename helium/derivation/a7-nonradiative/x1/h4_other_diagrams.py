"""Task H4, item (ii): a code check that no diagram class of PYP20's Table I other than E_1 (its
orbital part) and E_4 gives a b1 or b2 term (exploratory, DEVIATIONS.md D-003).

PYP20 = Patkos, Yerokhin & Pachucki, arXiv:2004.12728v2 (heliuma7v13.tex, e-print SHA-256
e5d6fb59...2cbe4c53); line numbers are lines of that file. PYP20 is used for the list of diagram
classes (Table I, lines 540-611), the vertices (eq:ST, eq:DT, lines 466-487) and the retardation
orders, never for a coefficient.

What b1 and b2 are (NOTES.md section 2). In momentum space the nucleus enters PYP20's final
operator only through b1 [p2^i,[V_N,p2^j]] delta^ij / q^2, b2 the same with q^i q^j / q^2, and b3
[p2^j, V_N] q^j / q^2 (+ (1<->2)). In the kernel language of kernels.py (nucleus at electron 2,
transfer s, V_N(s) left out), b1 and b2 are the terms of the Z-linear kernel that are quadratic
in s and independent of the mean momenta P1, P2; b3 is linear in s. A term linear in P1, P2 has
zero expectation value for a real wave function. Terms quadratic in P are other operators, but
reordering them (e.g. p2^i V_N F p2^j against other orderings) produces s^2 terms; so the criterion
is complete only together with the check that no nonzero Z-linear kernel has two or more P's
(output section 2: the highest P-degree is 1). With that, a class can feed b1 or b2 only if its
Z-linear kernel has a P-independent part quadratic in s.

The check. For each class, the operator at its retardation order is built from the class's
vertices with symbolic photon momentum k (vector k1), FREE polarization vectors e1, e2 (no
polarization sum) and free c-number vectors u, w for the spin tensors and for p^2 = sum over a
basis of (p.u)^2 (each result is a polynomial in u, w that vanishes identically, so it vanishes
for every contraction). H = T + V_N(r2) + V_ee, with the e-e potential as a word with its own
transfer t (kernel 4 pi alpha / t^2 left out); in (H-E)^3 each of the three H's has its own
transfer (t, t2, t3), so words with two e-e potentials are checked for independent transfers. The words with exactly one V_N are kept and
grouped by their momentum transfers; each group's kernel is computed exactly (SymPy) before any
loop integral. Spin operators commute with every spatial operator, so a spin vertex is its
spatial part times a c-number tensor (sigma^{ki} k^k e^{ik.r} -> e^{ik.r}).

  (H-E)^0 -> A B (a product of the vertices; no H)
  (H-E)^1 -> [A,[H,B]]   (one photon, A on electron 1, B on electron 2; PYP20 lines 690-694, 1186-1200)
  (H-E)^2 -> [A,H][H,B] and [B,H][H,A]   (double seagull, lines 793-819; equal weights)
  (H-E)^3 -> [[A,H],[H,[H,B]]]   (lines 629-656)
  E_2     -> [A,[h,B]] with h a nuclear one-body term of H^(4) (lines 683-714, eq. 33; PYP20 moves
             the wave-function parts to the second-order term, lines 708-709; E^(4) is a number)

Both assignments of a class's two vertex types to the electrons are checked (nucleus always at
electron 2), so the (1<->2) partner is covered. The nested commutators are symmetric under A <-> B
only in expectation value, so both orientations are built: nucleus at the inner (B) vertex's
electron and at the outer (A) vertex's electron. E_4's time-ordered terms carry different
photon-energy weights, so each term X[H,Y] (every split of every ordering of the three vertices) is
checked on its own; so are E_4's spin parts with the nucleus at the vertex electron.

Controls (the check can fail): E_1's orbital part (the diagram that does feed b1, b2 in X1) gives
a nonzero P-independent s^2 kernel with the same code; and putting both vertices of an (H-E)^1
term on the nucleus's electron (not an exchange diagram) also does.

A lead for item (iv), not used above (output section 5): for an operator O without V_N, the
Z-linear part of [H, O] is [V_N(r2), O], whose kernel V_N(s)[O_W(P2 - s/2) - O_W(P2 + s/2)] is odd in
s, and [T, O] has kernel (P1.Delta1 + P2.Delta2) O_W, with no P-free part; checked on six O's. So a
rewrite <[H, O]> = 0 with such an O cannot move weight into b1 or b2. For an O that already
contains V_N, [V_ee, O] can have a P-free s^2 part (one example), so such rewrites are not covered.

Run:  python3 h4_other_diagrams.py   (writes h4_other_diagrams_output.txt; about 3 seconds)
"""

import importlib.util
import pathlib
from itertools import permutations

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent


def _private_kernels():
    """A private instance of kernels.py with more basis vectors: t, t2, t3 (e-e transfers), u, w (free
    c-number vectors). A private instance, so X1's symbol registry is not touched (NOTES.md 5f)."""
    spec = importlib.util.spec_from_file_location("kernels_h4_other", HERE / "kernels.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.BASIS = mod.BASIS + ("t", "t2", "t3", "u", "w")
    return mod


kn = _private_kernels()
op, add, mul, comm, scale, vec = kn.op, kn.add, kn.mul, kn.comm, kn.scale, kn.vec

k, t, s, Q = vec("k1"), vec("t"), vec("s"), vec("Q")
u, w, e1, e2 = vec("u"), vec("w"), vec("e1"), vec("e2")
I = sp.I


def P(a, v):
    return ("P", a, v)


def X(a, v):
    return ("X", a, v)


VN = ("VN2",)
VEE = ("VeeNoFactor", t)
TT = ("T",)
H = op((TT,), (VN,), (VEE,))
# for (H-E)^3: each H gets its own e-e transfer, so words with two e-e potentials are checked for
# independent transfers (not only on the slice where they are equal)
H_A, H_B, H_C = (op((TT,), (VN,), (("VeeNoFactor", vec(tn)),)) for tn in ("t", "t2", "t3"))


def word(*elems):
    return op(tuple(elems))


def epar_N2(v):
    """E_par . v of the nuclear field at electron 2: -grad V_N = -i [p2, V_N] (contracted with v)."""
    return scale(comm(word(P(2, v)), word(VN)), -I)


def epar_ee1(v):
    """E_par . v of the e-e field at electron 1: -i [p1 . v, V_ee]."""
    return scale(comm(word(P(1, v)), word(VEE)), -I)


def psq(a, v):
    """(p_a . v)^2; p_a^2 is its sum over an orthonormal basis of v."""
    return word(P(a, v), P(a, v))


def anti(a_, b_):
    return add(mul(a_, b_), mul(b_, a_))


# ------------------------------------------------------------------ vertices (eq:ST, eq:DT)
# Electron 1 absorbs/emits the photon with e^{+ik.r1}, electron 2 with e^{-ik.r2}.

def v_pA(a):
    """-(e/m) p.A: p_a . e_a e^{+-ik.r_a}."""
    return word(P(a, e1 if a == 1 else e2), X(a, k if a == 1 else -k))


def v_sB(a):
    """-(e/4m) sigma.B: spatial part e^{+-ik.r_a} (sigma^{ki} k^k e^i is a c-number tensor)."""
    return word(X(a, k if a == 1 else -k))


def v_rel(a):
    """(e/4m^3){p^2, p.A + sigma.B/4}: {(p.u)^2, p.e e^{..}} and {(p.u)^2, e^{..}}."""
    return add(anti(psq(a, u), v_pA(a)), anti(psq(a, u), v_sB(a)))


def v_E9(a):
    """(ie/16m^3)[sigma^{ij}{A^i, p^j}, p^2]: [{p.w, e^{..}}, (p.u)^2] (sigma^{ij} e^i -> w^j)."""
    return comm(anti(word(P(a, w)), v_sB(a)), psq(a, u))


def v_sEA_N2():
    """(e^2/2m^2) sigma^{ij} E_par^i A^j at electron 2, nuclear field: (E_par,N . u) e^{-ik.r2}."""
    return mul(epar_N2(u), word(X(2, -k)))


def v_EE_N2():
    """(e^2/4m^3) E_par . E_perp at electron 2, nuclear field: (E_par,N . e2) e^{-ik.r2} (factor ik
    left out)."""
    return mul(epar_N2(e2), word(X(2, -k)))


# ------------------------------------------------------------------ kernel analysis

def transfers(wd):
    """Momentum transferred to electrons 1 and 2 by a word (independent of the incoming state)."""
    _, p1, p2 = kn.word_kernel(wd, vec("P1"), vec("P2"))
    d1, d2 = p1 - vec("P1"), p2 - vec("P2")
    key = tuple(sorted((b, sp.nsimplify(c)) for b, c in d1.c.items() if sp.simplify(c) != 0)), \
        tuple(sorted((b, sp.nsimplify(c)) for b, c in d2.c.items() if sp.simplify(c) != 0))
    return key, d1, d2


def z_linear_groups(o):
    """Kernels of the words with exactly one V_N, grouped by momentum transfers.
    Returns a list of (n_ee, kernel) with n_ee the number of e-e potentials in the group."""
    groups = {}
    for c, wd in o:
        if kn.count(wd, "VN2") != 1:
            continue
        key, d1, d2 = transfers(wd)
        groups.setdefault(key, (d1, d2, kn.count(wd, "VeeNoFactor"), []))[3].append((c, wd))
    out = []
    for key, (d1, d2, nee, ws) in sorted(groups.items(), key=lambda kv: str(kv[0])):
        out.append((nee, sp.expand(kn.kernel(ws, d1, d2))))
    return out


def p_free_s_parts(expr):
    """The P-independent part of a kernel, split by its degree in s: {degree: coefficient}."""
    psyms = {sym: 0 for (a, b), sym in kn._DOT.items() if "P1" in (a, b) or "P2" in (a, b)}
    e0 = sp.expand(sp.sympify(expr).subs(psyms))
    lam = sp.Symbol("lam")
    ssub = {sym: sym * lam ** ((a == "s") + (b == "s")) for (a, b), sym in kn._DOT.items()
            if "s" in (a, b)}
    e0 = sp.expand(e0.subs(ssub, simultaneous=True))
    if e0 == 0:
        return {}
    poly = sp.Poly(e0, lam)
    return {m[0]: sp.factor(c) for m, c in poly.terms()}


def p_degree(expr):
    """Highest degree in P1, P2 of a kernel (P1.P2, P2.P2 count 2)."""
    degs = kn.p_degrees()
    expr = sp.expand(expr)
    if expr == 0:
        return None
    if not degs:
        return 0
    syms = list(degs)
    poly = sp.Poly(expr, *syms)
    return max(sum(degs[x] * m for x, m in zip(syms, mon)) for mon, c in poly.terms())


def summarize(o):
    """(number of Z-linear words, all Z-linear group kernels zero?, P-free s-degrees present,
    P-free s^2 part zero?)"""
    nwords = sum(1 for _, wd in o if kn.count(wd, "VN2") == 1)
    groups = z_linear_groups(o)
    allzero = all(g == 0 for _, g in groups)
    degs = set()
    s2zero = True
    for _, g in groups:
        parts = p_free_s_parts(g)
        degs |= set(parts)
        if parts.get(2, 0) != 0:
            s2zero = False
    return nwords, allzero, sorted(degs), s2zero, groups


# ------------------------------------------------------------------ the classes

def ret1(A, B, h=H):
    return comm(A, comm(h, B))


def ret2(A, B):
    return add(mul(comm(A, H), comm(H, B)), mul(comm(B, H), comm(H, A)))


def ret3(A, B):
    return comm(comm(A, H_A), comm(H_B, comm(H_C, B)))


def classes():
    """(name, description, operator) for every class through which V_N can enter."""
    out = []
    # E_1, spin part (PYP20 E_1^ss, lines 640-656) and the sigma-p cross terms
    out.append(("E1ss", "E_1 spin-spin: [[e^{ikr1},H],[H,[H,e^{-ikr2}]]]", ret3(v_sB(1), v_sB(2))))
    out.append(("E1ns", "E_1 cross, p on 1, sigma on 2 (linear in sigma_2: fine structure)",
                ret3(v_pA(1), v_sB(2))))
    out.append(("E1sn", "E_1 cross, sigma on 1, p on 2 (linear in sigma_1: fine structure)",
                ret3(v_sB(1), v_pA(2))))
    # [[A,H],[H,[H,B]]] is symmetric under A <-> B only in expectation value, so the orientation
    # with the nucleus on the outer (A) vertex's electron is built too: A on electron 2, B on 1
    out.append(("E1ss", "E_1 spin-spin, nucleus at the outer vertex: [[e^{-ikr2},H],[H,[H,e^{ikr1}]]]",
                ret3(v_sB(2), v_sB(1))))
    out.append(("E1ns", "E_1 cross, nucleus at the outer vertex: sigma on 2 (outer), p on 1",
                ret3(v_sB(2), v_pA(1))))
    out.append(("E1sn", "E_1 cross, nucleus at the outer vertex: p on 2 (outer), sigma on 1",
                ret3(v_pA(2), v_sB(1))))
    # E_2: nuclear one-body terms of H^(4) at electron 2 (Darwin, spin-orbit type, and V_N itself)
    h_list = {
        "Darwin [p2.u,[V_N,p2.u]]": comm(word(P(2, u)), comm(word(VN), word(P(2, u)))),
        "spin-orbit type [p2.u,V_N] p2.w": mul(comm(word(P(2, u)), word(VN)), word(P(2, w))),
        "spin-orbit type p2.w [p2.u,V_N]": mul(word(P(2, w)), comm(word(P(2, u)), word(VN))),
        "V_N(r2) (an extra case, not an H^(4) term)": word(VN),
    }
    for hn, h in h_list.items():
        for A, ta in ((v_pA(1), "p.A"), (v_sB(1), "sigma.B")):
            for B, tb in ((v_pA(2), "p.A"), (v_sB(2), "sigma.B")):
                out.append(("E2", f"E_2: {ta} on 1, {tb} on 2, h = {hn}", ret1(A, B, h)))
                out.append(("E2", f"E_2: same, nucleus at the outer vertex, h = {hn}", ret1(B, A, h)))
    # E_3: double seagull, (H-E)^2, pair momentum Q
    out.append(("E3", "E_3: [A,H][H,B] + [B,H][H,A], A = e^{iQ.r1}, B = e^{-iQ.r2}",
                ret2(word(X(1, Q)), word(X(2, -Q)))))
    # E_4 with the nucleus on the seagull electron (seagull at electron 2, p.A or sigma.B vertices
    # at electron 1). The time-ordered terms carry different photon-energy weights, so every term
    # X(H-E)Y -> X [H, Y] (every split of every ordering of the three vertices, a superset of the six
    # first-order terms) is checked on its own.
    S2 = word(X(2, -Q))
    for va, vb, vtag in ((word(P(1, e1), X(1, k)), word(P(1, e2), X(1, Q - k)), "p.A, p.A"),
                         (word(X(1, k)), word(P(1, e2), X(1, Q - k)), "sigma.B, p.A"),
                         (word(X(1, k)), word(X(1, Q - k)), "sigma.B, sigma.B")):
        for perm in permutations((("S", S2), ("a", va), ("b", vb))):
            (n1, c1), (n2, c2), (n3, c3) = perm
            out.append(("E4N1", f"E_4, nucleus on the seagull electron ({vtag} at 1): "
                        f"{n1}[H,{n2}{n3}]", mul(c1, comm(H, mul(c2, c3)))))
            out.append(("E4N1", f"E_4, nucleus on the seagull electron ({vtag} at 1): "
                        f"{n1}{n2}[H,{n3}]", mul(mul(c1, c2), comm(H, c3))))
    # E_4's spin parts with the nucleus at the vertex electron (seagull at electron 1, vertices and
    # nucleus at electron 2): sigma.B replaces one or both p.A vertices (X1 did the p.A, p.A part)
    S1 = word(X(1, Q))
    for va, vb, vtag, nm in ((word(X(2, -k)), word(P(2, e2), X(2, k - Q)), "sigma.B, p.A", "E4s1"),
                             (word(X(2, -k)), word(X(2, k - Q)), "sigma.B, sigma.B", "E4s2")):
        for perm in permutations((("S", S1), ("a", va), ("b", vb))):
            (n1, c1), (n2, c2), (n3, c3) = perm
            out.append((nm, f"E_4 spin part ({vtag} at 2, nucleus at 2): {n1}[H,{n2}{n3}]",
                        mul(c1, comm(H, mul(c2, c3)))))
            out.append((nm, f"E_4 spin part ({vtag} at 2, nucleus at 2): {n1}{n2}[H,{n3}]",
                        mul(mul(c1, c2), comm(H, c3))))
    # E_7, E_9: (H-E)^1 with a relativistic vertex; both assignments
    for A, B, tag in ((v_pA(1), v_rel(2), "p.A on 1, {p^2,p.A} on 2"),
                      (v_sB(1), v_rel(2), "sigma.B on 1, {p^2,..} on 2"),
                      (v_rel(1), v_pA(2), "{p^2,p.A} on 1, p.A on 2"),
                      (v_rel(1), v_sB(2), "{p^2,..} on 1, sigma.B on 2")):
        out.append(("E7", f"E_7: {tag}", ret1(A, B)))
        out.append(("E7", f"E_7: {tag}, nucleus at the outer vertex", ret1(B, A)))
    for A, B, tag in ((v_sB(1), v_E9(2), "sigma.B on 1, E9 vertex on 2"),
                      (v_pA(1), v_E9(2), "p.A on 1, E9 vertex on 2"),
                      (v_E9(1), v_sB(2), "E9 vertex on 1, sigma.B on 2"),
                      (v_E9(1), v_pA(2), "E9 vertex on 1, p.A on 2")):
        out.append(("E9", f"E_9: {tag}", ret1(A, B)))
        out.append(("E9", f"E_9: {tag}, nucleus at the outer vertex", ret1(B, A)))
    # E_8: (H-E)^1 with sigma E_par A; nuclear field at electron 2 (the other assignment puts the
    # nuclear field at electron 1, i.e. the mirror of this one)
    for A, tag in ((v_pA(1), "p.A on 1"), (v_sB(1), "sigma.B on 1")):
        out.append(("E8", f"E_8: {tag}, sigma E_par,N A on 2", ret1(A, v_sEA_N2())))
        out.append(("E8", f"E_8: {tag}, sigma E_par,N A on 2 (outer)", ret1(v_sEA_N2(), A)))
    # e-e field in the vertex, V_N(r2) from H (Z-linear too): vertex on electron 2 or on electron 1
    sEA_ee2 = mul(scale(comm(word(P(2, u)), word(VEE)), -I), word(X(2, -k)))
    sEA_ee1 = mul(epar_ee1(u), word(X(1, k)))
    for A, tag in ((v_pA(1), "p.A on 1"), (v_sB(1), "sigma.B on 1")):
        out.append(("E8", f"E_8: {tag}, sigma E_par,ee A on 2, V_N from H", ret1(A, sEA_ee2)))
        out.append(("E8", f"E_8: {tag}, sigma E_par,ee A on 2 (outer), V_N from H", ret1(sEA_ee2, A)))
    for B, tag in ((v_pA(2), "p.A on 2"), (v_sB(2), "sigma.B on 2")):
        out.append(("E8", f"E_8: sigma E_par,ee A on 1, {tag}, V_N from H", ret1(sEA_ee1, B)))
        out.append(("E8", f"E_8: sigma E_par,ee A on 1, {tag} (outer), V_N from H", ret1(B, sEA_ee1)))
    # E_10-like product (an extra case, not PYP20's E_10): PYP20 joins the two sigma E_par A
    # vertices by the Coulomb photon (lines 1279-1321), so its E_10 has no V_N. The product of the
    # e-e field at 1 and the nuclear field at 2 is of higher order (reviewer's power count: m alpha^9).
    out.append(("E10", "E_10-like product (not PYP20's E_10, higher order): "
                "(E_par,ee . w) e^{ikr1} x (E_par,N . u) e^{-ikr2}",
                mul(mul(epar_ee1(w), word(X(1, k))), v_sEA_N2())))
    # E_11: (H-E)^0, p.A (+ sigma.B) on 1, E_par . E_perp on 2 (nuclear field)
    for A, tag in ((v_pA(1), "p.A on 1"), (v_sB(1), "sigma.B on 1")):
        out.append(("E11", f"E_11: {tag}, E_par,N . E_perp on 2", mul(A, v_EE_N2())))
    return out


def controls():
    """Positive controls: the same code must find a P-free s^2 kernel here."""
    return [
        ("E1nn", "E_1 orbital part [[p1.e1 e^{ikr1},H],[H,[H,p2.e2 e^{-ikr2}]]] (feeds b1, b2 in X1)",
         ret3(v_pA(1), v_pA(2))),
        ("E1nn-outer", "E_1 orbital part, nucleus at the outer vertex's electron (also nonzero; X1 "
         "averages the two orientations)", ret3(v_pA(2), v_pA(1))),
        ("same-electron", "(H-E)^1 with both vertices on electron 2 (not an exchange diagram)",
         ret1(word(P(2, e1), X(2, k)), v_pA(2))),
    ]


# Table I (lines 540-611): vertices and retardation order; how V_N can enter at this order
TABLE_I = [
    ("E1", "p.A+sB, p.A+sB", 3, "H in (H-E)^3", "orbital part: X1 step 2; spin parts: here"),
    ("E2", "p.A+sB, p.A+sB, H^(4)", 1, "H^(4) one-body terms", "here"),
    ("E3", "A^2, A^2", 2, "H in (H-E)^2", "here"),
    ("E4", "A^2, p.A+sB, p.A+sB", 1, "H in (H-E)", "nucleus at the p.A electron: X1 step 3, "
                                                     "spin parts here; at the seagull electron: here"),
    ("E5", "p.A+sB x2 (reducible)", 0, "none in its first-order part (*)", "-"),
    ("E6", "p.A+sB x2 (irreducible)", 0, "none", "-"),
    ("E7", "p.A+sB, {p^2, p.A+sB/4}", 1, "H in (H-E)", "here"),
    ("E8", "p.A+sB, sigma E_par A", 1, "H in (H-E), E_par vertex", "here"),
    ("E9", "p.A+sB, [sigma{A,p},p^2]", 1, "H in (H-E)", "here"),
    ("E10", "sigma E_par A, sigma E_par A", 0, "none (Coulomb photon joins the vertices)",
     "a higher-order E_par product: here"),
    ("E11", "p.A+sB, E_par.E_perp", 0, "E_par vertex", "here"),
    ("E12", "A^2, {p^2,A^2} and (A.p)^2", 0, "none", "-"),
    ("E13", "A^2, E_perp^2", 0, "none", "-"),
    ("E14", "A^2, B^ij B^ij", 0, "none", "-"),
    ("E15", "sigma E_perp A, sigma E_perp A", 0, "none", "-"),
    ("E16", "sigma E_perp A, p.A+sB, p.A+sB", 0, "none", "-"),
    ("E17", "A^2, A^i grad^j B^ij", 0, "none", "-"),
]


# ------------------------------------------------------------------ a lead for item (iv)

def kernel_groups(o, select=lambda wd: True):
    """Kernels of the selected words of o, grouped by momentum transfers: list of kernels."""
    groups = {}
    for c, wd in o:
        if not select(wd):
            continue
        key, d1, d2 = transfers(wd)
        groups.setdefault(key, (d1, d2, []))[2].append((c, wd))
    return [sp.expand(kn.kernel(ws, d1, d2)) for key, (d1, d2, ws) in
            sorted(groups.items(), key=lambda kv: str(kv[0]))]


def flip_s(expr):
    """expr with s -> -s (s.s unchanged)."""
    sub = {sym: -sym for (a, b), sym in kn._DOT.items() if (a == "s") != (b == "s")}
    return sp.expand(sp.sympify(expr).subs(sub, simultaneous=True))


def p_free(expr):
    psyms = {sym: 0 for (a, b), sym in kn._DOT.items() if "P1" in (a, b) or "P2" in (a, b)}
    return sp.expand(sp.sympify(expr).subs(psyms))


def rewrite_cases():
    """Operators O without V_N (momenta of both electrons up to degree 3 on electron 2,
    exponentials, an e-e potential), and one O that contains V_N."""
    free = [
        word(P(2, u), X(2, -k)),
        word(P(2, u), P(2, w), X(2, -k), X(1, k)),
        word(P(2, u), P(2, w), P(2, e2), X(2, -k)),
        word(P(1, e1), X(1, k), P(2, u), P(2, w), X(2, -k)),
        word(P(2, u), VEE, P(2, w), X(2, -k), P(1, e1)),
        word(P(1, e1), P(2, u), VEE, P(2, w), P(2, e2)),
    ]
    with_vn = word(P(2, u), VN, P(2, w), X(2, -k), P(1, e1), X(1, k))
    return free, with_vn


def rewrite_checks():
    """(a) for O without V_N, the Z-linear part of [H, O] is [V_N(r2), O]; its kernel is odd in s;
    (b) [T, O] has no P-free part; (c) for an O that contains V_N, [V_ee, O] can have a P-free s^2
    part (so (a) does not cover such rewrites)."""
    free, with_vn = rewrite_cases()
    odd = []
    tfree = []
    for O in free:
        zl = [g for g in kernel_groups(comm(H, O), lambda wd: kn.count(wd, "VN2") == 1)]
        odd.append(bool(zl) and all(sp.expand(g + flip_s(g)) == 0 for g in zl))
        tk = kernel_groups(comm(word(TT), O))
        tfree.append(all(p_free(g) == 0 for g in tk))
    cz = kernel_groups(comm(word(VEE), with_vn))
    s2 = [p_free_s_parts(g).get(2, 0) for g in cz]
    return odd, tfree, s2


def main(path=None):
    lines = []

    def out(x=""):
        lines.append(x)
        print(x)

    out("H4 item (ii): which PYP20 Table I classes can feed b1 or b2 (exploratory, D-003)")
    out("PYP20 = arXiv:2004.12728v2, used for the list of classes and vertices only.")
    out("Criterion: a P-independent part, quadratic in the nuclear transfer s, of the Z-linear")
    out("kernel (b1, b2); b3 is linear in s. Free polarization vectors, free spin/contraction")
    out("vectors u, w, photon momentum k1, e-e transfer t; exact, before any loop integral.")
    out()
    out("1. Table I bookkeeping: where can V_N enter at order alpha^7 m?")
    for name, verts, n, src, where in TABLE_I:
        out(f"   {name:4s} n={n}  vertices: {verts:34s} V_N via: {src:42s} [{where}]")
    out("   Classes with n = 0 and no E_par vertex contain no V_N: no H and no potential in any")
    out("   vertex (E6, E12-E17). They cannot feed b1, b2, b3.")
    out("   (*) E5: PYP20 moves its terms with the reduced resolvent 1/(E-H)' and [j,[H-E,j]] to the")
    out("   second-order term <H4 G H5> (lines 1063-1065); its first-order part is a product of four")
    out("   vertices (eq. ee5, lines 1076-1080), with no V_N. (The nuclear part of [j1,[H,j2]] is zero")
    out("   anyway, the n = 1 rule checked below.)")
    out()
    out("2. Classes through which V_N can enter (kernel check)")
    out("   class  Z-linear words  all Z-linear kernels zero  P-free s-degrees  P-free s^2 zero")
    results = {}
    for name, desc, o in classes():
        nwords, allzero, degs, s2zero, groups = summarize(o)
        results.setdefault(name, []).append((desc, nwords, allzero, degs, s2zero, groups))
        out(f"   {name:6s} {nwords:5d}           {str(allzero):5s}                      "
            f"{str(degs):16s}  {s2zero}    ({desc})")
    maxdeg = {}
    for name, rs in results.items():
        for desc, nwords, allzero, degs, s2zero, groups in rs:
            for nee, g in groups:
                pd = p_degree(g)
                if pd is not None:
                    maxdeg[name] = max(maxdeg.get(name, 0), pd)
    out(f"   highest P-degree of the nonzero Z-linear kernels: {maxdeg}")
    out("   (no term with two or more P's, so no rewriting of such a term can feed b1 or b2)")
    out()
    out("3. Controls (must show a P-free s^2 part)")
    ctrl = {}
    for name, desc, o in controls():
        nwords, allzero, degs, s2zero, groups = summarize(o)
        ctrl[name] = (nwords, allzero, degs, s2zero, groups)
        out(f"   {name:13s} words {nwords:4d}  zero: {allzero}  s-degrees {degs}  s^2 zero: {s2zero}")
        out(f"      ({desc})")
        for nee, g in groups:
            parts = p_free_s_parts(g)
            if 2 in parts:
                out(f"      group with {nee} e-e potential(s): P-free s^2 part = {parts[2]}")
    out()
    out("4. E_10 and E_11: the nonzero Z-linear kernels")
    for name in ("E10", "E11"):
        for desc, nwords, allzero, degs, s2zero, groups in results[name]:
            out(f"   {desc}")
            for nee, g in groups:
                out(f"      e-e potentials {nee}: full Z-linear kernel = {sp.factor(g)}")
                parts = p_free_s_parts(g)
                for deg, c in sorted(parts.items()):
                    out(f"      e-e potentials {nee}: P-free part of degree {deg} in s: {c}")
    # E_11 with transverse polarization (k.e = 0): its P-free part vanishes
    trans = {kn.dot_symbol("k1", "e1"): 0, kn.dot_symbol("k1", "e2"): 0}
    e11_trans = []
    for desc, nwords, allzero, degs, s2zero, groups in results["E11"]:
        tot = sum(sp.expand(sum(p_free_s_parts(g).values()).subs(trans)) for _, g in groups)
        e11_trans.append(sp.simplify(tot))
    out(f"   E_11 P-free part with transverse polarizations (k1.e1 = k1.e2 = 0): {e11_trans}")
    out()

    names_zero = ["E1ss", "E1ns", "E1sn", "E2", "E3", "E4N1", "E4s2", "E7", "E8", "E9"]
    ok_zero = all(r[2] for nm in names_zero for r in results[nm])
    ok_s2 = all(r[4] for rs in results.values() for r in rs)
    ok_ctrl = all(not c[3] for c in ctrl.values())
    out("5. A lead for item (iv) (rewrites <[H, O]> = 0; a check, not used above)")
    odd, tfree, s2 = rewrite_checks()
    out(f"   O without V_N ({len(odd)} cases): Z-linear part of [H, O] odd in s: {odd}")
    out(f"   [T, O] has no P-free part: {tfree}")
    out(f"   O containing V_N: P-free s^2 part of [V_ee, O]: {s2}")
    out("   So rewrites with an O free of V_N cannot move weight into b1 or b2; rewrites with an O")
    out("   that contains V_N can, and must be checked case by case.")
    out()
    out("6. Result")
    out(f"   Z-linear kernels identically zero in {', '.join(names_zero)}: {ok_zero}")
    out(f"   no P-free s^2 term in any term checked (incl. E4s1, E10, E11): {ok_s2}")
    out(f"   controls find a P-free s^2 term: {ok_ctrl}")
    out("   So, of Table I, only E_1 (orbital part) and E_4 (orbital part, nucleus at the p.A electron) can")
    out("   feed b1 and b2, as X1 assumed (NOTES.md 5d, limit 1).")
    pathlib.Path(path or HERE / "h4_other_diagrams_output.txt").write_text("\n".join(lines) + "\n")
    return results, ctrl, e11_trans, (odd, tfree, s2), maxdeg


if __name__ == "__main__":
    main()
