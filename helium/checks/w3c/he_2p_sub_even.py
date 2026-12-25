"""W3c (blind checker), run 57: the subtracted form's W-term sources of P_L3 for 2³P in the even channels ³S, ³Pᵉ, ³Dᵉ,

    eta_n  = <F_n|(E - H)|Y_f> = E bw_n  - <H F_n|Y_f>,   Y_f = w Phi_f     (he_2p_w.w_sources),
    zeta_n = <F_n|(E - H)|v_f> = E bv_n  - <H F_n|v_f>,   v_f = grad Phi_f  (he_2p_channels' velocity sources),

with code checks (NOTES.md section 70). Model bases and the non-interacting 1s2p state only, unless `read` is asked for:
no integral over k, no QED number, no rule.

Why (sections 66 and 67): rule HE2P-E3 needs P_L3 = G3 k + F3 + R(k)/10. Its W part, from the split
k^2 <Y|G|v> = -k <Y|v> - <Y|A|v> + <A Y|G|A v> (A = E - H, G = (A - k)^-1) of section 63's W term
-(k^2/5) sum_L W_L <Y_L|G_L|v_L>/N, is

    R_W(k)/10 = -(1/5) sum_L W_L <A Y_L|G_L|A v_L>/N = (1/5) sum_L W_L eta_L^T (H_L - (E - k) S_L)^-1 zeta_L / N,

W_L = 1/3, 1/2, 1/4 (he_2p_channels.WEIGHTS). Its basis values at k = 0 and of A3_N's W part, (1/5) W_L eta^T S^-1 zeta/N,
are what `read` prints (estimates).

Route (as he_2p_sub's sigma, section 67 item 1): H acts on the regular basis function F_n, and the ket is a whole
antisymmetric function like F_n, so <H F_n|ket> = 2 <first half of H F_n|ket>:
  ³S:  F = phi(1, 2) - phi(2, 1); H phi = K0 phi (R3c's po.k0_action, lam as given); pairing Int bra ket.
  ³Pᵉ: F = (r1 x r2)[phi(1, 2) + phi(2, 1)]; H[(r1 x r2) f] = (r1 x r2) K f (R3c's pe.K_action, written for lam = 1;
       lam enters as (lam - 1) f/r); pairing Int |r1 x r2|^2 bra ket (pe.W).
  ³Dᵉ: kinds 1 and 3 of R3c's de.py; H(P[t_b] g) = sum_c P[t_c] K_bc g (de.couplings, lam = 1; lam enters the diagonal
       couplings as (lam - 1) g/r); pairing sum_{c, c'} Int C_(c, c') bra_c ket_c' (de.CONTRACTIONS).
Integrals: he_2p_sub.Integrator (IntegralTable exactly for i, j, k >= -1; r2^-2, r1^-2 by exchange, and r^-2 in closed
form at 200 digits; any other pattern raises), with every singular part doubled inside mp.workdps (run 55's fix).

Code checks (`checks`; tests/test_w3c_2p_sub_even.py), in each of the three channels:
  (E1) with the identity in place of H the same pairing gives he_2p_w.w_source_matrix's b_w and
       he_2p_channels.source_matrix's velocity and length vectors, exactly (no singular integral occurs there);
  (E2) a basis function F_l in place of the source gives the exact H[n, l] of he_2p_channels.channel_matrices (H on the
       ket there, block products in ³Pᵉ and ³Dᵉ), for lam = 1 and lam = 0 (minus he_2p_channels.repulsion_matrix);
  (E3) on the non-interacting 1s2p state Phi0 (lam 0, E0 = -Z^2/2 - Z^2/8), grad = -[H0, R] makes v = -(H0 - E0) L with
       L = R (x) Phi0, which the basis holds: L = sum_m c_m F_m, c = S^-1 l. So c^T zeta = <(E0 - H0) L|v> = <v|v> and
       c^T eta = <v|Y>, the right sides from the pairing of v's first half with v and with Y (no H at all);
  (E4) zeta row by row on 1s2p (as section 68's (C2) for sigma): route A is zeta_n above (the source tables, H on the
       bra, the closed forms); route B is <(H0 - E0) F_n|(H0 - E0) L>, the couplings on both sides and no source table.
       It tests every row, the steep ones included, singular rows too.
  (E5) the singular integrals as dispatched against he_pl2.quad_I's 80-digit quadrature on monomials that occur in eta on
       an interacting model state (where q = phi_r/r makes r^-2), and the patterns met (an inventory).
  (E6) [H, R] = -grad on an interacting model P state (lam 1, c <= 1, so q != 0): with L = R (x) Phi = sum_n c_n F_n in
       the channel basis, sum_n c_n <H F_n|K> = <R (x) H Phi|K> - <v|K> for K = Y and K = v. The right side pairs
       P-state functions with each other, so its singular integrals are other ones; this tests eta's r^-2 parts (and
       zeta's) in combination, on the rows of L's functions.
What these do not see: on 1s2p, Y carries no inverse power (q = 0 there), so eta's singular parts (r^-2, from q) occur
only on interacting states, where (E3) and (E4) do not apply; (E5) tests their values and (E6) their combination on the
rows of L's functions only. On 1s2p, route B's ket (H0 - E0) L equals -v monomial by monomial, so (E4) meets the same
singular integrals as route A: it tests the velocity tables against the H action row by row, not the integrals.

Run:  python helium/checks/w3c/he_2p_sub_even.py                       ((E1) to (E3))
      python helium/checks/w3c/he_2p_sub_even.py e4|e5|e6 [CHANNEL,...]  ((E4), (E5), (E6))
      python helium/checks/w3c/he_2p_sub_even.py read OMEGA [KAPPA ...]  (readings on the shared 2³P state; estimates)
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_channels as hc  # noqa: E402
import he_2p_sub as sub  # noqa: E402
import he_2p_w as hw  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pe import lin, mono, mul  # noqa: E402
from solver import Primitive  # noqa: E402
import de  # noqa: E402
import pe  # noqa: E402
import po  # noqa: E402

Q = flint.fmpq
CHANNELS = ("S", "Pe", "De")
ONE = {(0, 0, 0): Q(1)}
RINV = mono(0, 0, -1)
# exchange image of a first-half term (kind c, monomials, phi): (IMAGE[L][c], SIGN[L] * swapped monomials, phi swapped)
IMAGE = {"S": {0: 0}, "Pe": {0: 0}, "De": {1: 2, 2: 1, 3: 3}}
SIGN = {"S": -1, "Pe": +1, "De": -1}


def _items(L, basis):
    """Basis items as (kind, Primitive): kind 0 in ³S and ³Pᵉ, de.py's kind in ³Dᵉ."""
    return [(0, p) for p in basis] if L in ("S", "Pe") else list(basis)


def _swap(mons):
    return {(j, i, k): v for (i, j, k), v in mons.items()}


def weight(L, c, c2):
    if L == "S":
        return ONE
    if L == "Pe":
        return pe.W
    return de.CONTRACTIONS[(c, c2)]


# ------------------------------------------------------------------------------------------------------------------
# bras and kets

def bra(L, kn, phi, Z=2, lam=1, act=True):
    """First half of H F_n (act) or of F_n as [(kind, monomials, Primitive)] (monomials include phi's powers)."""
    Z, lam = to_fmpq(Z), to_fmpq(lam)
    m = mono(phi.a, phi.b, phi.c)
    if not act:
        return [(kn, m, phi)]
    if L == "S":
        return [(0, po.k0_action(phi, Z, lam)[0], phi)]
    corr = mul(m, RINV)
    if L == "Pe":
        return [(0, lin((1, pe.K_action(phi, Z)), (lam - 1, corr)), phi)]
    out = []
    for (b, c), mon in de.couplings(phi, Z).items():
        if b == kn:
            out.append((c, lin((1, mon), (lam - 1, corr)) if c == b else mon, phi))
    return out


def ket_of_basis(L, kl, phi):
    """The whole basis function F_l as a ket {kind: [(monomials, Primitive)]}."""
    g = phi.swapped()
    out = {kl: [(mono(phi.a, phi.b, phi.c), phi)]}
    out.setdefault(IMAGE[L][kl], []).append((lin((SIGN[L], mono(g.a, g.b, g.c))), g))
    return out


def as_ket(L, src):
    """he_2p_channels / he_2p_w source formats -> {kind: [(monomials, Primitive)]}."""
    return {0: list(src)} if L in ("S", "Pe") else {c: list(v) for c, v in src.items()}


def source(L, f, kind):
    """The channel's source of Phi_f as a ket: kind 'w' (Y = w Phi), 'vel' (v = grad Phi) or 'len' (R (x) Phi)."""
    if kind == "w":
        return as_ket(L, hw.w_sources(f)[L])
    fn = {"S": hc.s_source, "Pe": hc.pe_source, "De": hc.de_source}[L]
    return as_ket(L, fn(f, kind))


def first_half(L, ket):
    """The first half of a source ket as a bra (its terms on the primitive's own exponentials come first in each kind;
    see he_2p_channels.s_source, pe_source, de_source and he_2p_w.w_sources)."""
    if L in ("S", "Pe"):
        mons, p = ket[0][0]
        return [(0, mons, p)]
    out = [(1, ket[1][0][0], ket[1][0][1])]
    out.append((3, ket[3][0][0], ket[3][0][1]))
    return out


def pair_terms(L, bra_terms, ket):
    """{(A, B): {(i, j, k): coefficient}} of <bra|ket> / 2 before integration (bra a first half, ket whole)."""
    out = {}
    for c, bmon, bp in bra_terms:
        for c2, items in ket.items():
            w = mul(weight(L, c, c2), bmon)
            for kmon, kp in items:
                acc = out.setdefault((bp.alpha + kp.alpha, bp.beta + kp.beta), {})
                for idx, v in mul(w, kmon).items():
                    acc[idx] = acc.get(idx, 0) + v
    return out


def parts(L, basis, kets, Z=2, lam=1, act=True, integ=None):
    """[n][j] = (exact, singular, count) of <H F_n|ket_j> (act) or <F_n|ket_j>, / pi^2, summed over components."""
    integ = sub.Integrator() if integ is None else integ
    out = []
    for kn, phi in _items(L, basis):
        b = bra(L, kn, phi, Z, lam, act)
        row = []
        for ket in kets:
            ex, sg, ns = integ.integrate(pair_terms(L, b, ket))
            with mp.workdps(integ.dps):
                row.append((2 * ex, 2 * sg, ns))
        out.append(row)
    return out


def pair_value(L, bra_terms, ket, integ=None):
    """<bra|ket> / pi^2 for a first-half bra and a whole ket, as (exact, singular, count)."""
    integ = sub.Integrator() if integ is None else integ
    ex, sg, ns = integ.integrate(pair_terms(L, bra_terms, ket))
    with mp.workdps(integ.dps):
        return 2 * ex, 2 * sg, ns


def eta_zeta(L, basis, p_basis, E, Z=2, lam=1, integ=None, prec=384):
    """(eta, zeta, counts): arb_mat (n_basis x n_p) of E b - <H F|source>, for the W and velocity sources."""
    integ = sub.Integrator() if integ is None else integ
    bw = hw.w_source_matrix(L, basis, p_basis)
    bv = hc.source_matrix(L, basis, p_basis, "vel")
    out, counts = [], {}
    for kind, B in (("w", bw), ("vel", bv)):
        kets = [source(L, f, kind) for f in p_basis]
        pr = parts(L, basis, kets, Z, lam, True, integ)
        HX = sub.arb_matrix(pr, prec)
        counts[kind] = sum(p[2] for row in pr for p in row)
        old = flint.ctx.prec
        flint.ctx.prec = prec
        try:
            out.append(flint.arb(E) * flint.arb_mat(B) - HX)
        finally:
            flint.ctx.prec = old
    return out[0], out[1], counts


# ------------------------------------------------------------------------------------------------------------------
# model bases

def model_bases(omega=1, sets=(("3/5", "2"), ("1", "3/2"))):
    """Small channel bases on two generic exponent pairs (both orders for ³S and ³Pᵉ through their symmetrization)."""
    sets = [(Fraction(a), Fraction(b)) for a, b in sets]
    return {L: hc.channel_basis(L, omega + (2 if L == "S" else 0), sets) for L in CHANNELS}


def model_p_basis(omega=1, sets=(("3/5", "2"), ("1", "3/2"))):
    return hc.p_basis_of(omega, [(Fraction(a), Fraction(b)) for a, b in sets])


def steep_even(L, rungs, top=2, others=("3/5", "2"), max_c=1):
    """Steep functions as he_2p_channels.chan_for adds them (steep electron power <= 1, c <= max_c, degree <= top)."""
    out = []
    for kap in rungs:
        for o in others:
            if L == "De":
                out += [(k, f) for k, f in hc.channel_basis("De", top, [(kap, o)]) if f.a <= 1 and f.c <= max_c]
                out += [(k, f) for k, f in hc.channel_basis("De", top, [(o, kap)])
                        if k == 1 and f.b <= 1 and f.c <= max_c]
            else:
                out += [f for f in hc.channel_basis(L, top, [(kap, o)]) if f.a <= 1 and f.c <= max_c]
    return out


def bases_1s2p(L, Z=2):
    """Bases that hold the length functions of the 1s2p state (he_2p_channels.main's (I3) bases) plus one generic
    pair, so that rows outside L's span are tested too."""
    Z = to_fmpq(Z)
    own = [(Z / 2, Z)]
    gen = [(Fraction(3, 5), Fraction(2))]
    if L == "S":
        return hc.channel_basis("S", 2, own) + hc.channel_basis("S", 1, gen)
    return hc.channel_basis(L, 1, own) + hc.channel_basis(L, 1, gen)


def lam_matrices(L, basis, Z=2, lam=1):
    H, S = hc.channel_matrices(L, basis, Z)
    if lam != 1:
        H = H + (to_fmpq(lam) - 1) * hc.repulsion_matrix(L, basis)
    return H, S


# ------------------------------------------------------------------------------------------------------------------
# checks

def check_e1(L, basis, p_basis):
    """(E1): the pairing without H equals b_w, b_vel and b_len exactly. Returns {kind: equal}."""
    res = {}
    targets = {"w": hw.w_source_matrix(L, basis, p_basis), "vel": hc.source_matrix(L, basis, p_basis, "vel"),
               "len": hc.source_matrix(L, basis, p_basis, "len")}
    for kind, T in targets.items():
        kets = [source(L, f, kind) for f in p_basis]
        M = sub.exact_matrix(parts(L, basis, kets, act=False))
        res[kind] = (M == T)
    return res


def check_e2(L, basis, lam=1, Z=2):
    """(E2): <H F_n|F_l> by this route equals the exact H[n, l] (lam 1 or 0). Returns (equal, n)."""
    H, _ = lam_matrices(L, basis, Z, lam)
    items = _items(L, basis)
    kets = [ket_of_basis(L, kl, phi) for kl, phi in items]
    M = sub.exact_matrix(parts(L, basis, kets, Z, lam, True))
    return M == H, len(items)


def setup_1s2p(L, Z=2, extra=()):
    Z = to_fmpq(Z)
    basis = bases_1s2p(L, Z) + list(extra)
    small = bases_1s2p(L, Z)
    f0 = Primitive(0, 0, 0, Z / 2, Z)
    E0 = -Z * Z / 2 - Z * Z / 8
    _, S_small = lam_matrices(L, small, Z, 0)
    l_small = hc.source_matrix(L, small, [f0], "len")
    c = S_small.solve(l_small)
    # the length function must lie in the small span exactly: S c = l and <L|L> = c^T l
    return basis, small, f0, E0, c


def check_e3(L, Z=2, prec=384):
    """(E3) on 1s2p, lam 0: c^T zeta - <v|v> and c^T eta - <v|Y> (arb balls), with the values."""
    Z = to_fmpq(Z)
    basis, small, f0, E0, c = setup_1s2p(L, Z)
    integ = sub.Integrator()
    eta, zeta, counts = eta_zeta(L, small, [f0], E0, Z, 0, integ, prec)
    v = source(L, f0, "vel")
    Y = source(L, f0, "w")
    vb = first_half(L, v)
    vv = pair_value(L, vb, v, integ)
    vy = pair_value(L, vb, Y, integ)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        ca = flint.arb_mat([[flint.arb(c[i, 0])] for i in range(c.nrows())])
        cz = (ca.transpose() * zeta)[0, 0]
        ce = (ca.transpose() * eta)[0, 0]
        vv_a, vy_a = sub._arb(vv[0], vv[1]), sub._arb(vy[0], vy[1])
        res = dict(n=len(small), cz=cz, vv=vv_a, dz=cz - vv_a, ce=ce, vy=vy_a, de=ce - vy_a, counts=counts,
                   ns_vv=vv[2], ns_vy=vy[2], patterns=dict(integ.patterns))
    finally:
        flint.ctx.prec = old
    return res


def h_minus_e_first_half(L, kn, phi, Z, lam, E):
    return bra(L, kn, phi, Z, lam, True) + [(kn, lin((-to_fmpq(E), mono(phi.a, phi.b, phi.c))), phi)]


def h_minus_e_ket(L, terms, Z, lam, E):
    """The whole function (H - E) sum_m c_m F_m as a ket: each first-half term and its exchange image."""
    ket = {}
    for cm, (km, phi) in terms:
        g = phi.swapped()
        for c, mons, _ in h_minus_e_first_half(L, km, phi, Z, lam, E):
            ket.setdefault(c, []).append((lin((cm, mons)), phi))
            ket.setdefault(IMAGE[L][c], []).append((lin((SIGN[L] * cm, _swap(mons))), g))
    return ket


def check_e4(L, rungs=("5", "10", "40", "160", "640", "2560"), Z=2, prec=384, max_c=1):
    """(E4): zeta by routes A and B on the 1s2p basis plus steep functions; the largest |A - B|/max(1, |A|) per group."""
    Z = to_fmpq(Z)
    steep = steep_even(L, rungs, max_c=max_c)
    basis, small, f0, E0, c = setup_1s2p(L, Z, steep)
    items_small = _items(L, small)
    terms = [(c[m, 0], items_small[m]) for m in range(len(items_small)) if c[m, 0] != 0]
    t = time.time()
    integA = sub.Integrator()
    _, zA, counts = eta_zeta(L, basis, [f0], E0, Z, 0, integA, prec)
    tA = time.time() - t
    ket = h_minus_e_ket(L, terms, Z, 0, E0)
    integB = sub.Integrator()
    rows, nsB = [], 0
    for kn, phi in _items(L, basis):
        ex, sg, ns = pair_value(L, h_minus_e_first_half(L, kn, phi, Z, 0, E0), ket, integB)
        rows.append((ex, sg))
        nsB += ns
    tB = time.time() - t - tA
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        worst = {}
        for n, (kn, phi) in enumerate(_items(L, basis)):
            a = zA[n, 0]
            b = sub._arb(*rows[n])
            d = abs(a - b) / max(flint.arb(1), abs(a))
            grp = "small" if n < len(small) else f"kappa {max(phi.alpha, phi.beta)}, c {phi.c}"
            if grp not in worst or d.upper() > worst[grp][0].upper():
                worst[grp] = (d, n, a)
        res = dict(n=len(basis), n_small=len(small), n_L=len(terms), worst=worst, nsA=counts["vel"], nsB=nsB,
                   patA=dict(integA.patterns), patB=dict(integB.patterns), tA=tA, tB=tB,
                   singular_rows=sum(1 for r in rows if r[1] != 0))
    finally:
        flint.ctx.prec = old
    return res


def model_p_state(omega=2, sets=(("3/5", "2"), ("1", "3/2"))):
    """A model P state with c up to omega (so q = phi_r/r is nonzero): primitives and rational coefficients."""
    pb = model_p_basis(omega, sets)
    x = [Q(k % 5 - 2, k % 3 + 1) for k in range(len(pb))]
    return pb, x


def check_e5(L, n_each=4, omega_p=2, rungs=("10",), dps=80):
    """(E5): singular integrals met by eta and zeta on an interacting model (P state with c >= 1, steep rung) against
    he_pl2.quad_I at 80 digits; returns the pattern counts and the largest relative difference per pattern."""
    import he_pl2
    pb, _ = model_p_state(omega_p)
    basis = model_bases(1)[L] + steep_even(L, rungs)
    integ = sub.Integrator()
    seen = {}
    for kind in ("w", "vel"):
        kets = [source(L, f, kind) for f in pb]
        for kn, phi in _items(L, basis):
            b = bra(L, kn, phi, 2, 1, True)
            for ket in kets:
                for (A, B), mons in pair_terms(L, b, ket).items():
                    for idx, v in mons.items():
                        if v != 0 and min(idx) < -1:
                            pat = "r1^-2" if idx[0] == -2 else ("r2^-2" if idx[1] == -2 else "r^-2")
                            seen.setdefault((kind, pat), {})[(idx, A, B)] = True
    worst = {}
    for (kind, pat), cases in seen.items():
        for (idx, A, B) in list(cases)[:n_each]:
            with mp.workdps(dps):
                closed = integ.singular(idx, A, B)
                i, j, k = idx
                quad = he_pl2.quad_I(i, j, k, 0, str(A), str(B)) if pat != "r1^-2" else \
                    he_pl2.quad_I(j, i, k, 0, str(B), str(A))
                d = abs(closed - quad) / abs(quad)
            key = (kind, pat)
            worst[key] = max(worst.get(key, mp.mpf(0)), d)
    return {k: len(v) for k, v in seen.items()}, worst


R1D = lin((1, {(2, 0, 0): Q(1)}), (1, po.DOT))          # r1^2 + d
DR2 = lin((1, po.DOT), (1, {(0, 2, 0): Q(1)}))          # d + r2^2


def rh_first_half(L, f, Z=2, lam=1):
    """The first half of the channel's part of R (x) H Phi_f as a bra: H(x1 phi_f) = x1 a + x2 b (po.py's identity (2),
    he_2p_sub.po_bra), then R (x) as in he_2p_channels' length sources: ³S (r1^2 + d) a + (d + r2^2) b; ³Pᵉ the factor
    (b - a) of (r1 x r2); ³Dᵉ kind 1 2a, kind 2 2b, kind 3 a + b."""
    a, b = sub.po_bra(f, Z, lam, True)
    if L == "S":
        return [(0, lin((1, mul(R1D, a)), (1, mul(DR2, b))), f)]
    if L == "Pe":
        return [(0, lin((1, b), (-1, a)), f)]
    return [(1, lin((2, a)), f), (2, lin((2, b)), f), (3, lin((1, a), (1, b)), f)]


def check_e6(L, omega_p=1, sets=(("3/5", "2"), ("1", "3/2")), prec=384):
    """(E6): [H, R] = -grad on an interacting model P state (lam 1, c up to omega_p, so that q = phi_r/r != 0 and eta
    meets r^-2). With L = R (x) Phi = sum_n c_n F_n in the channel basis (he_2p_channels.chan_for holds it),

        sum_n c_n <H F_n|K> = <R (x) H Phi|K> - <v|K>     for K = Y (w Phi) and K = v (grad Phi),

    the left side by this module's route (H on the channel functions, the integrals of eta and zeta), the right side by
    pairing P-state functions with each other (other exponent pairs, so other singular integrals). Returns per source
    (left, right, difference, singular monomials on each side)."""
    fr = [(Fraction(a), Fraction(b)) for a, b in sets]
    pb, x = model_p_state(omega_p, sets)
    basis = hc.chan_for(omega_p, fr)[L]
    _, S = lam_matrices(L, basis, 2, 1)
    xc = flint.fmpq_mat([[v] for v in x])
    c = S.solve(hc.source_matrix(L, basis, pb, "len") * xc)
    integ = sub.Integrator()
    out = {}
    old = flint.ctx.prec
    for kind in ("w", "vel"):
        kets = [source(L, f, kind) for f in pb]
        pr = parts(L, basis, kets, 2, 1, True, integ)
        nl = sum(p[2] for row in pr for p in row)
        flint.ctx.prec = prec
        try:
            HK = sub.arb_matrix(pr, prec)
            ca = flint.arb_mat([[flint.arb(c[i, 0])] for i in range(c.nrows())])
            xa = flint.arb_mat([[flint.arb(v)] for v in x])
            left = (ca.transpose() * HK * xa)[0, 0]
        finally:
            flint.ctx.prec = old
        right = flint.arb(0)
        nr = 0
        for f, xf in zip(pb, x):
            brh = rh_first_half(L, f)
            bv = first_half(L, source(L, f, "vel"))
            for g, xg, K in zip(pb, x, kets):
                e1, s1, n1 = pair_value(L, brh, K, integ)
                e2, s2, n2 = pair_value(L, bv, K, integ)
                nr += n1 + n2
                flint.ctx.prec = prec
                try:
                    right += flint.arb(xf * xg) * (sub._arb(e1, s1) - sub._arb(e2, s2))
                finally:
                    flint.ctx.prec = old
        flint.ctx.prec = prec
        try:
            out[kind] = dict(left=left, right=right, diff=left - right, ns_left=nl, ns_right=nr)
        finally:
            flint.ctx.prec = old
    out["n"], out["n_p"], out["patterns"] = len(basis), len(pb), dict(integ.patterns)
    return out


# ------------------------------------------------------------------------------------------------------------------
# readings on the shared 2³P state (estimates)

def readings(omega, steep=(), prec=384, channels=CHANNELS, verbose=True, extra=0):
    """Per channel, the W parts (estimates): at k = 0 the subtracted form's plateau -R_W(0)/10,
    -(1/5) W_L eta^T (H - E S)^-1 zeta / N ("sub"), against the direct form's projection of F3's W part,
    (1/5) W_L yw^T (E S - H) yv / N with y = S^-1 b ("dir"); A3_N's W part (1/5) W_L eta^T S^-1 zeta / N ("A"); and the
    direct form's G3_N W part (1/5) W_L bw^T S^-1 bv / N ("G", section 63's large-k limit over 5). In ³S the 2³S level
    lies below E, so H - E S is indefinite there; k = 0 is far from its pole (k0 about 0.042). Bases: chan_for, with
    `extra` more powers in each channel (run 57, after the first push)."""
    from states import STATE_SETUPS, solve_state
    st = solve_state("2^3P", omega, prec=prec)
    sets = STATE_SETUPS["2^3P"]["sets"]
    chan = hc.chan_for(omega, sets, extra, steep=steep)
    out = {}
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in st.x])
        N = 6 * st.s
        E = st.energy
        for L in channels:
            t = time.time()
            basis = chan[L]
            H, S = hc.channel_matrices(L, basis)
            Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
            integ = sub.Integrator()
            flint.ctx.prec = prec
            eta, zeta, counts = eta_zeta(L, basis, st.basis, E, 2, 1, integ, prec)
            flint.ctx.prec = prec
            et, ze = eta * xa, zeta * xa
            bw = flint.arb_mat(hw.w_source_matrix(L, basis, st.basis)) * xa
            bv = flint.arb_mat(hc.source_matrix(L, basis, st.basis, "vel")) * xa
            M0 = Ha - E * Sa
            w5 = flint.arb(hc.WEIGHTS[L]) / 5
            subv = -w5 * (et.transpose() * M0.solve(ze))[0, 0] / N
            yw, yv = Sa.solve(bw), Sa.solve(bv)
            dirv = w5 * (yw.transpose() * (E * Sa - Ha) * yv)[0, 0] / N
            A = w5 * (et.transpose() * Sa.solve(ze))[0, 0] / N
            G = w5 * (bw.transpose() * yv)[0, 0] / N
            out[L] = dict(n=len(basis), sub=subv, dir=dirv, A=A, G=G, counts=counts, patterns=dict(integ.patterns),
                          seconds=round(time.time() - t, 1))
            if verbose:
                r = out[L]
                print(f"  omega {omega}, steep {list(steep) or 'none'}, extra {extra}, {L}: {r['n']} functions; "
                      f"sub {r['sub'].str(12)}, "
                      f"dir {r['dir'].str(12)}, dir - sub {(r['dir'] - r['sub']).str(5)}; A3_N W part {r['A'].str(10)};"
                      f" G3_N W part {r['G'].str(10)}; singular monomials {counts} {r['patterns']} ({r['seconds']} s)",
                      flush=True)
    finally:
        flint.ctx.prec = old
    return out


# ------------------------------------------------------------------------------------------------------------------

def checks(verbose=True):
    mb = model_bases(1)
    pb = model_p_basis(1)
    out = {}
    for L in CHANNELS:
        t = time.time()
        e1 = check_e1(L, mb[L], pb)
        e2 = {lam: check_e2(L, mb[L], lam)[0] for lam in (1, 0)}
        out[L] = dict(e1=e1, e2=e2)
        if verbose:
            print(f"(E1) {L}: {len(mb[L])} functions x {len(pb)} P primitives: pairing without H = b_w {e1['w']}, "
                  f"b_vel {e1['vel']}, b_len {e1['len']} (exact)", flush=True)
            print(f"(E2) {L}: <H F_n|F_l> = exact H[n, l]: lam 1 {e2[1]}, lam 0 {e2[0]}  ({time.time() - t:.1f} s)",
                  flush=True)
    for L in CHANNELS:
        t = time.time()
        r = check_e3(L)
        out[L]["e3"] = r
        if verbose:
            print(f"(E3) {L}: 1s2p, lam 0, {r['n']} functions: c^T zeta = {r['cz'].str(15)}, <v|v> = {r['vv'].str(15)}, "
                  f"difference {r['dz'].str(3)}; c^T eta = {r['ce'].str(15)}, <v|Y> = {r['vy'].str(15)}, difference "
                  f"{r['de'].str(3)}; singular monomials in eta, zeta {r['counts']}, in <v|v> {r['ns_vv']}, in <v|Y> "
                  f"{r['ns_vy']}; patterns {r['patterns']}  ({time.time() - t:.1f} s)", flush=True)
    return out


def main(argv):
    if argv and argv[0] == "read":
        omega = int(argv[1])
        steep = tuple(argv[2:])
        readings(omega, steep)
        return
    if argv and argv[0] == "e4":
        for L in (argv[1].split(",") if len(argv) > 1 else CHANNELS):
            r = check_e4(L)
            print(f"(E4) {L}: 1s2p (lam 0), {r['n']} functions ({r['n_small']} of (E3)'s basis, L on {r['n_L']}; steep "
                  f"c <= 1 on std5); route A {r['tA']:.1f} s, {r['nsA']} singular monomials {r['patA']}; route B "
                  f"{r['tB']:.1f} s, {r['nsB']} singular monomials {r['patB']}; rows with a singular part in B: "
                  f"{r['singular_rows']}", flush=True)
            for grp, (d, n, a) in r["worst"].items():
                print(f"  {grp}: largest |A - B|/max(1, |A|) = {d.str(3)} (row {n}, zeta_A = {a.str(12)})", flush=True)
        return
    if argv and argv[0] == "e6":
        for L in (argv[1].split(",") if len(argv) > 1 else CHANNELS):
            t = time.time()
            r = check_e6(L)
            for kind in ("w", "vel"):
                d = r[kind]
                print(f"(E6) {L}, K = {'Y' if kind == 'w' else 'v'}: model P state (omega 1, {r['n_p']} primitives, c <= 1, "
                      f"lam 1), {r['n']} channel functions: sum_n c_n <H F_n|K> = {d['left'].str(15)}, "
                      f"<R (x) H Phi|K> - <v|K> = {d['right'].str(15)}, difference {d['diff'].str(3)}; singular "
                      f"monomials {d['ns_left']} (left), {d['ns_right']} (right)", flush=True)
            print(f"     patterns met {r['patterns']}  ({time.time() - t:.1f} s)", flush=True)
        return
    if argv and argv[0] == "e5":
        for L in CHANNELS:
            t = time.time()
            counts, worst = check_e5(L)
            print(f"(E5) {L}: distinct singular integrals met on the model (P state omega 2 with c <= 2, channel basis "
                  f"omega 1 + rung 10): {counts}; largest relative difference closed form - quadrature (80 digits, "
                  f"first 4 of each): " + ", ".join(f"{k} {mp.nstr(v, 3)}" for k, v in worst.items())
                  + f"  ({time.time() - t:.1f} s)", flush=True)
        return
    checks()


if __name__ == "__main__":
    main(sys.argv[1:])
