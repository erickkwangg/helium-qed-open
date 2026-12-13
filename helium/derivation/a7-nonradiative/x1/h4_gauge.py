"""Task H4, item (iv), step 1: the gauge identities behind a Feynman-gauge variant of X1's
middle-energy part, checked in X1's kernel engine (exploratory, DEVIATIONS.md D-003).

PYP20 = Patkos, Yerokhin & Pachucki, arXiv:2004.12728v2 (heliuma7v13.tex). PYP20 works in Coulomb
gauge (lines 189-193); nothing in this script uses a PYP20 coefficient.

Feynman gauge in time-ordered (Hamiltonian) perturbation theory. Every photon has four components:
three spatial ones, with polarization sum delta^ij (Coulomb gauge: delta_perp^ij = delta^ij -
n^i n^j, n = k/|k|), and a scalar one, coupled to the charge density rho_a(k) = e^{ik.r_a} with the
opposite metric sign (-g_mu nu). The spatial photon couples to the symmetrized current
j_a(k) = (1/2){p_a, e^{ik.r_a}} (the -(e/m) p.A vertex of (p - eA)^2/2m). In Coulomb gauge the
scalar part is the instantaneous Coulomb potential V_ee, which sits in H. So, for one photon
exchanged between the electrons, Feynman minus Coulomb = (longitudinal photon, n^i n^j part of
delta^ij, retarded) + (scalar photon, retarded, metric -1) - (instantaneous Coulomb).

Energy of one photon exchanged between electron 1 (vertex A, e^{+ik.r1}) and electron 2 (vertex B,
e^{-ik.r2}), middle-energy region, resolvent G = 1/(E - H - k) = sum_n (-1)^(n+1) x^n / k^(n+1),
x = H - E:   e^2 int d^dk/((2 pi)^d 2k) sum_n (-1)^(n+1)/k^(n+1) CF_n(A, B) (x polarization or
metric factor), where CF_n(A, B) is the commutator form of <A x^n B> + <B x^n A> for an eigenstate
(NOTES.md section 4, point 2):
  n = 2j:    A_j B_j + B_j A_j,          A_j = [..[A,H],..,H] (j times), B_j = [H,..,[H,B]..] (j)
  n = 2j+1:  [A_j, [H, B_j]]
(n = 1 and n = 3 are X1's [A,[H,B]] and [[A,H],[H,[H,B]]]; n = 2 is h4_other_diagrams.ret2.)

What is checked (all exact, SymPy, before any loop integral, in any dimension d):
 1. Current conservation in the engine: k.j_1(k) = [T, rho_1(k)] and k.j_2(-k) = -[T, rho_2(-k)],
    and [V_N(r2), rho_a] = [V_ee, rho_a] = 0, so [T, rho] = [H, rho] for H = T + V_N(r2) + V_ee.
    X1's vertex word p.e e^{+-ik.r} equals the symmetrized current for a transverse e (they differ
    by +(k.e1)/2 at electron 1 and -(k.e2)/2 at electron 2), so X1's Coulomb-gauge integrands are
    unchanged.
 2. The seagull Ward identity: with X1's seagull normalization (e^2/2m) x 2 = e^2/m (NOTES.md 5c),
    the seagull with photon 1 longitudinal (e1 -> k1) equals the commutator of rho(k1) with the
    p.A vertex of photon 2: (k1.e2) e^{i(k1+k2).r} = [rho(k1), -j(k2).e2]. With half the seagull it
    fails. This is the identity that lets the longitudinal parts of the two-photon (seagull)
    diagrams telescope; it fixes the seagull's factor 2 relative to the p.A vertex.
 3. Single-photon exchange: CF_n(k.j_1, k.j_2) = CF_(n+2)(rho_1, rho_2) as kernels, word groups by
    momentum transfer, for n = 0..3 (scalar orders m = 2..5), both orientations (nucleus at the
    inner or the outer vertex's electron), every H with its own e-e transfer. With the weights,
    the longitudinal photon at order n and the scalar photon at order n+2 cancel exactly:
    (-1)^(n+1)/k^(n+3) - (-1)^(n+3)/k^(n+3) = 0. The scalar photon's order 0 is the Coulomb
    potential (2 rho_1 rho_2 / k -> e^2 int d^dk/((2pi)^d k^2) e^{ik.r} = alpha/r in d = 3) and its
    order 1 vanishes ([rho_1,[H,rho_2]] = 0, operators on different electrons). So the one-photon
    middle-energy exchange in Feynman gauge equals Coulomb gauge's (V_ee in H plus the transverse
    photon) to every order of the retardation expansion: X1's H_1 carries over unchanged.
 4. Power counting and the three-body content. Charge vertices are O(1), p.A vertices O(alpha), so
    the scalar photon reaches alpha^7 m at order m = 5 (the transverse one at n = 3). The run-3
    lead for (iv) said that the scalar exchange has no Z-linear term at n <= 3; that is true (m = 2,
    3: zero), but at m = 4 and m = 5 the Z-linear kernels are nonzero, and at m = 5 they have a
    P-free s^2 part (the b1/b2 signature, s = nuclear transfer at electron 2). It equals the
    longitudinal photon's at n = 3, group by group, and cancels with it (item 3).

What this does not cover (next steps of (iv), NOTES.md section 5i): the two-photon diagrams. In
Feynman gauge a scalar or longitudinal photon can be in flight together with another photon (in
Coulomb gauge, V_ee in H during a transverse photon's flight, and the seagull class E_4 with
longitudinal legs). Item 2 is the identity those cancellations need; the time-ordered sums
themselves are not built here.

Run:  python3 h4_gauge.py   (writes h4_gauge_output.txt; about 4 minutes)
"""

import importlib.util
import pathlib

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent


def _private_kernels():
    """A private instance of kernels.py with more basis vectors: k2 (second photon), t..t5 (e-e
    transfers, one per H). Private, so X1's symbol registry is not touched (NOTES.md 5f)."""
    spec = importlib.util.spec_from_file_location("kernels_h4_gauge", HERE / "kernels.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.BASIS = mod.BASIS + ("k2", "t", "t2", "t3", "t4", "t5")
    return mod


kn = _private_kernels()
op, add, mul, comm, scale, vec = kn.op, kn.add, kn.mul, kn.comm, kn.scale, kn.vec

k, k2, s = vec("k1"), vec("k2"), vec("s")
e1, e2 = vec("e1"), vec("e2")
TT, VN = ("T",), ("VN2",)
HALF = sp.Rational(1, 2)
TNAMES = ("t", "t2", "t3", "t4", "t5")


def P(a, v):
    return ("P", a, v)


def X(a, v):
    return ("X", a, v)


def word(*elems):
    return op(tuple(elems))


def ham(tname):
    """H = T + V_N(r2) + V_ee, the e-e potential with its own transfer (kernel 4 pi alpha/t^2 left
    out, as in h4_other_diagrams.py)."""
    return op((TT,), (VN,), (("VeeNoFactor", vec(tname)),))


def prune(o):
    """Drop words with two or more nuclear potentials (Z^2 terms; V_N counts add under products)."""
    return [(c, w) for c, w in o if kn.count(w, "VN2") <= 1]


def cm(a, b):
    return prune(comm(a, b))


def ml(a, b):
    return prune(mul(a, b))


# ------------------------------------------------------------------ vertices
# Electron 1 absorbs the photon (e^{+ik.r1}), electron 2 emits it (e^{-ik.r2}).

def rho(a, kk):
    """Charge vertex e^{i kk.r_a} (scalar photon)."""
    return word(X(a, kk))


def current(a, v, kk):
    """j_a(kk).v = (1/2){p_a.v, e^{i kk.r_a}} (spatial photon, -(e/m) p.A with e = m = 1)."""
    return scale(add(word(P(a, v), X(a, kk)), word(X(a, kk), P(a, v))), HALF)


RHO1, RHO2 = rho(1, k), rho(2, -k)
L1 = current(1, k, k)    # k . j_1(k)
L2 = current(2, k, -k)   # k . j_2(-k)


# ------------------------------------------------------------------ kernels

def transfers(wd):
    _, p1, p2 = kn.word_kernel(wd, vec("P1"), vec("P2"))
    d1, d2 = p1 - vec("P1"), p2 - vec("P2")
    key = (tuple(sorted((b, str(c)) for b, c in d1.c.items() if c != 0)),
           tuple(sorted((b, str(c)) for b, c in d2.c.items() if c != 0)))
    return key, d1, d2


def groups(o, select=lambda wd: True):
    """{(transfer key, number of V_N): kernel} for the selected words of o, grouped by momentum
    transfers and by the number of nuclear potentials."""
    gs = {}
    for c, wd in o:
        if not select(wd):
            continue
        key, d1, d2 = transfers(wd)
        key = (key, kn.count(wd, "VN2"))
        gs.setdefault(key, (d1, d2, []))[2].append((c, wd))
    return {key: sp.expand(kn.kernel(ws, d1, d2)) for key, (d1, d2, ws) in gs.items()}


def kernel_difference_zero(o1, o2):
    """True if o1 - o2 has zero kernel in every transfer group."""
    g = groups(add(o1, scale(o2, -1)))
    return all(v == 0 for v in g.values()), len(g)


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
    return {m[0]: sp.factor(c) for m, c in sp.Poly(e0, lam).terms()}


# ------------------------------------------------------------------ commutator forms

_CACHE = {}


def cf_cached(key, A, B, n, hs):
    """cf(A, B, n, hs), computed once per key (the order-5 forms take a few minutes)."""
    if key not in _CACHE:
        _CACHE[key] = cf(A, B, n, hs)
    return _CACHE[key]


def cf(A, B, n, hs):
    """Commutator form of <A x^n B> + <B x^n A>, x = H - E, for an eigenstate. hs lists n
    Hamiltonians in the order: A side inner to outer (n//2), B side inner to outer (n//2), then
    the middle one (odd n)."""
    j = n // 2
    Aj, Bj = A, B
    for h in hs[:j]:
        Aj = cm(Aj, h)
    for h in hs[j:2 * j]:
        Bj = cm(h, Bj)
    if n % 2 == 0:
        return add(ml(Aj, Bj), ml(Bj, Aj))
    return cm(Aj, cm(hs[2 * j], Bj))


def hs_long(n):
    """Hamiltonians for the longitudinal form at order n (transfers t, t2, t3 ...)."""
    return [ham(TNAMES[i]) for i in range(n)]


def hs_scalar(n):
    """Hamiltonians for the scalar form at order n + 2, matched position by position to
    hs_long(n): an extra innermost H on each side (transfers t4, t5; [V, rho] = 0, so only their T
    survives), the others as in the longitudinal form."""
    j = n // 2
    hl = hs_long(n)
    return [ham("t4")] + hl[:j] + [ham("t5")] + hl[j:2 * j] + hl[2 * j:]


def weight_long(n, K):
    """(-1)^(n+1)/K^(n+1) times 1/K^2 from the unit vector n = k/K at both vertices."""
    return (-1) ** (n + 1) / K ** (n + 3)


def weight_scalar(m, K):
    """(-1)^(m+1)/K^(m+1) times the metric sign -1."""
    return -(-1) ** (m + 1) / K ** (m + 1)


# ------------------------------------------------------------------ the checks

def check_current_conservation():
    """Item 1. Returns a dict of booleans."""
    T = word(TT)
    out = {}
    out["k.j_1(k) = [T, rho_1]"] = kernel_difference_zero(L1, comm(T, RHO1))[0]
    out["k.j_2(-k) = -[T, rho_2]"] = kernel_difference_zero(L2, scale(comm(T, RHO2), -1))[0]
    H = ham("t")
    for a, r in ((1, RHO1), (2, RHO2)):
        out[f"[H, rho_{a}] = [T, rho_{a}]"] = kernel_difference_zero(comm(H, r), comm(T, r))[0]
    # X1's vertex word p.e e^{ik.r} against the symmetrized current: difference -(k.e)/2
    d1 = groups(add(word(P(1, e1), X(1, k)), scale(current(1, e1, k), -1)))
    d2 = groups(add(word(P(2, e2), X(2, -k)), scale(current(2, e2, -k), -1)))
    out["X1 word - j_1.e1 = +(k.e1)/2"] = (list(d1.values()) ==
                                          [sp.expand(kn.dot(k, e1) / 2)])
    out["X1 word - j_2.e2 = -(k.e2)/2"] = (list(d2.values()) ==
                                          [sp.expand(-kn.dot(k, e2) / 2)])
    return out


def check_seagull_ward(c_s):
    """Item 2: c_s (k1.e2) e^{i(k1+k2).r1} - [rho(k1), -j_1(k2).e2]; returns the kernel."""
    lhs = scale(word(X(1, k + k2)), c_s * kn.dot(k, e2))
    rhs = comm(rho(1, k), scale(current(1, e2, k2), -1))
    g = groups(add(lhs, scale(rhs, -1)))
    return sp.expand(sum(g.values()))


def check_single_photon(nmax=3):
    """Item 3. For n = 0..nmax and both orientations: CF_n(L1, L2) = CF_(n+2)(rho_1, rho_2) as
    kernels (every transfer group). Returns rows (n, orientation, identity holds, groups)."""
    rows = []
    for n in range(nmax + 1):
        for orient, (A, B, rA, rB) in (("nucleus at inner (B) electron", (L1, L2, RHO1, RHO2)),
                                       ("nucleus at outer (A) electron", (L2, L1, RHO2, RHO1))):
            lng = cf_cached(("long", n, orient), A, B, n, hs_long(n))
            sca = cf_cached(("scalar", n + 2, orient), rA, rB, n + 2, hs_scalar(n))
            ok, ng = kernel_difference_zero(lng, sca)
            rows.append((n, orient, ok, ng))
    return rows


def weights_cancel(nmax=3):
    K = sp.Symbol("K", positive=True)
    return [sp.simplify(weight_long(n, K) + weight_scalar(n + 2, K)) == 0 for n in range(nmax + 1)]


def three_body_content(mmax=5):
    """Item 4. Z-linear kernels of the scalar exchange at orders m = 0..mmax (nucleus at either
    vertex's electron) and of the longitudinal exchange at n = m - 2; for each: number of
    Z-linear words, whether every Z-linear group kernel vanishes, the P-free s-degrees present,
    and the P-free s^2 parts."""
    rows = []
    orients = (("inner", "nucleus at inner (B) electron"), ("outer", "nucleus at outer (A) electron"))
    for m in range(mmax + 1):
        hs = hs_scalar(m - 2) if m >= 2 else [ham(TNAMES[i]) for i in range(m)]
        for (orient, okey), (rA, rB) in zip(orients, ((RHO1, RHO2), (RHO2, RHO1))):
            o = cf_cached(("scalar", m, okey), rA, rB, m, hs)
            zl = groups(o, lambda wd: kn.count(wd, "VN2") == 1)
            nwords = sum(1 for _, wd in o if kn.count(wd, "VN2") == 1)
            allzero = all(v == 0 for v in zl.values())
            degs, s2 = set(), []
            for v in zl.values():
                parts = p_free_s_parts(v)
                degs |= set(parts)
                if parts.get(2, 0) != 0:
                    s2.append(parts[2])
            rows.append(("scalar", m, orient, nwords, allzero, sorted(degs), s2))
    for n in range(max(0, mmax - 1)):
        hs = hs_long(n)
        for (orient, okey), (A, B) in zip(orients, ((L1, L2), (L2, L1))):
            o = cf_cached(("long", n, okey), A, B, n, hs)
            zl = groups(o, lambda wd: kn.count(wd, "VN2") == 1)
            nwords = sum(1 for _, wd in o if kn.count(wd, "VN2") == 1)
            allzero = all(v == 0 for v in zl.values())
            degs, s2 = set(), []
            for v in zl.values():
                parts = p_free_s_parts(v)
                degs |= set(parts)
                if parts.get(2, 0) != 0:
                    s2.append(parts[2])
            rows.append(("longitudinal", n, orient, nwords, allzero, sorted(degs), s2))
    return rows


def main(path=None):
    lines = []

    def out(x=""):
        print(x)
        lines.append(str(x))

    out("Task H4, item (iv), step 1: gauge identities for a Feynman-gauge variant (h4_gauge.py)")
    out("Exploratory (DEVIATIONS.md D-003). Exact (SymPy), before any loop integral, any d.")
    out()
    out("1. Current conservation in the engine (H = T + V_N(r2) + V_ee)")
    for name, ok in check_current_conservation().items():
        out(f"   {name}: {ok}")
    out()
    out("2. Seagull Ward identity: c_S (k1.e2) e^{i(k1+k2).r} - [rho(k1), -j(k2).e2], kernel")
    for c_s, tag in ((sp.Integer(1), "c_S = 1 = (e^2/2m) x 2 / (e^2/m), X1's normalization"),
                     (HALF, "c_S = 1/2 (seagull without the factor 2)")):
        out(f"   {tag}: {check_seagull_ward(c_s)}")
    out()
    out("3. Single photon: CF_n(k.j_1, k.j_2) = CF_(n+2)(rho_1, rho_2), every transfer group")
    for n, orient, ok, ng in check_single_photon():
        out(f"   n = {n} (scalar order {n + 2}), {orient}: {ok} ({ng} groups)")
    out(f"   weights (-1)^(n+1)/K^(n+3) + metric x (-1)^(n+3)/K^(n+3) cancel, n = 0..3: "
        f"{weights_cancel()}")
    out("   scalar order 0: 2 rho_1 rho_2 / K -> e^2 int d^dk/((2pi)^d K^2) e^{ik.r}: the Coulomb "
        "potential (in H in both gauges)")
    out("   scalar order 1: [rho_1,[H,rho_2]] = 0 (operators on different electrons): "
        f"{kernel_difference_zero(cf(RHO1, RHO2, 1, [ham('t')]), [])[0]}")
    out()
    out("4. Three-body (Z-linear) content, nucleus at electron 2 (s = its transfer)")
    out("   rows: photon, order, nucleus at the inner/outer vertex's electron, Z-linear words,")
    out("         all Z-linear group kernels zero?, P-free s-degrees, P-free s^2 parts")
    for kind, m, orient, nw, allzero, degs, s2 in three_body_content():
        out(f"   {kind:12s} order {m}, {orient}: {nw} words, all zero: {allzero}, "
            f"P-free s-degrees {degs}")
        for v in s2:
            out(f"      P-free s^2 part: {v}")
    out()
    out("Conclusion: the longitudinal photon at order n and the scalar photon at order n + 2 cancel")
    out("exactly, so one-photon exchange in Feynman gauge equals Coulomb gauge's to every order;")
    out("the scalar photon's alpha^7 m term (order 5) has a P-free s^2 (b1/b2-type) part, which")
    out("cancels against the longitudinal photon's (order 3). Two-photon diagrams are not covered.")
    pathlib.Path(path or HERE / "h4_gauge_output.txt").write_text("\n".join(lines) + "\n")
    return lines


if __name__ == "__main__":
    main()
