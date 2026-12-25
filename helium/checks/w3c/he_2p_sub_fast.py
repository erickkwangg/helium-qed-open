"""W3c (blind checker), run 59: he_2p_sub's sigma (the subtracted form's T+ sources of P_L3 for 2³P in ³Fᵒ, ³Dᵒ and
³Pᵒ), the source matrix b and ³Pᵒ's exact H and S, by block matrix products (NOTES.md section 72). No integral over k,
no QED number, no claim.

Why (section 67 item 4, section 71's Next (2)). he_2p_sub builds sigma element by element in Python (pair_terms
multiplies the bra's and the ket's polynomials for every pair, then integrates monomial by monomial): at omega 6 with
std5, sigma took 651, 423 and 1 180 s in ³Fᵒ, ³Dᵒ and ³Pᵒ, and R3c's po.build_matrices 348 s more in ³Pᵒ (section 71).
Rule HE2P-E3 needs omega 6 and 7 with a ladder.

How. Every quantity built here is a pairing, divided by pi^2 and summed over components,

    element(n, j) = 2 sum_c' Int P_n,c'(r1, r2, r) Q_j,c'(r1, r2, r) e^(-A r1 - B r2),

of a bra polynomial P_n,c' (row n, on the bra's exponential pair, paired with the ket's kind c') and a ket polynomial
Q_j,c' (column j, on the ket's pair; A, B the sums of the two pairs):
  ³Fᵒ, ³Dᵒ: P_n,c' = sum_c C_(c, c') K_(kn, c) phi_n (act) or C_(kn, c') phi_n (not act), as he_2p_sub.pair_terms with
            bra_basis; Q from he_2p_odd.tplus_source (X_f) or he_2p_sub.ket_basis (a basis function);
  ³Pᵒ:      P_n,1 = a R1SQ + b DOT, P_n,2 = a DOT + b R2SQ with (a, b) = he_2p_sub.po_bra (po_pair_terms); Q from
            he_2p_odd.tplus_po_source or he_2p_sub.po_ket_basis.
With m a monomial of P and m' one of Q the integral is I_AB(m + m'), so for the bras of one pair and the kets' parts of
one pair the block is a bilinear form,

    block = sum_c' U_c' M_c' X_c',   U_c'[n, m] = P_n,c'[m],  M_c'[m, m'] = I_AB(m + m'),  X_c'[m', j] = Q_j,c'[m'],

two FLINT products per kind. M's regular entries (every index >= -1) are exact (IntegralTable, as he_2p_sub), so the exact
part of every element is the same rational as he_2p_sub's; its singular entries (one index -2) come from
he_2p_sub.Integrator.singular, the same closed forms at 200 digits, and enter through an arb_mat product on the rows and
columns of M that hold them. The polynomials are he_2p_sub's own (its bra_basis, po_bra, ket_basis, po_ket_basis and
he_2p_odd's sources); only the grouping is new.

Checks (`checks`; tests/test_w3c_2p_sub_fast.py), on model bases and on the shared 2³P state at omega 2:
  (F1) the pairing of he_2p_sub, element by element: the exact parts equal (fmpq), the singular parts within 1e-100
       (sigma's <H F_n|X_f> in ³Fᵒ, ³Dᵒ (he_2p_sub.h_source_parts) and ³Pᵒ (po_parts));
  (F2) b (act False, ket X_f) equal to he_2p_odd.source_matrix and po_source_vector exactly; with a basis function as
       the ket, S (act False) and H (act True, lam 1 and 0) equal to he_2p_odd.fast_matrices (³Fᵒ, ³Dᵒ) and to R3c's
       po.build_matrices (³Pᵒ) exactly;
  (F3) readings at omega 2 with std5 equal to he_2p_sub.readings's on the same bases (the printed 12 digits).

Run:  python helium/checks/w3c/he_2p_sub_fast.py                       (the checks (F1) to (F3))
      python helium/checks/w3c/he_2p_sub_fast.py read OMEGA [KAPPA ...]  (he_2p_sub.readings by the fast build: the same
                                                                         bases, the same printed lines)
      python helium/checks/w3c/he_2p_sub_fast.py readch OMEGA CHANNEL[,CHANNEL] [KAPPA ...]   (the given channels only)
      python helium/checks/w3c/he_2p_sub_fast.py helium OMEGA CHANNEL[,CHANNEL] [KAPPA ...]   ((F1) and (F2) on the
                                                                         shared state's odd bases at OMEGA)
      python helium/checks/w3c/he_2p_sub_fast.py same PATH 'NEW HEADER' 'OLD HEADER'   (a block of readings in PATH
          against the block of he_2p_sub_readings2_output.txt with that header, field by field)
      python helium/checks/w3c/he_2p_sub_fast.py even OMEGA CHANNEL[,CHANNEL] [KAPPA ...]   ((F4): eta's and zeta's parts
          and b_w, b_vel against he_2p_sub_even's element route and he_2p_w's, he_2p_channels' builds, on the shared
          state's even bases)
      python helium/checks/w3c/he_2p_sub_fast.py evenread OMEGA EXTRA CHANNEL[,CHANNEL] [KAPPA ...]   (he_2p_sub_even's
          readings by blocks)
      python helium/checks/w3c/he_2p_sub_fast.py evensame PATH   (every even reading line in PATH against the same
          key's line in he_2p_sub_even_readings_output.txt)
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_odd as odd  # noqa: E402
import he_2p_sub as sub  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pe import lin, mul  # noqa: E402

Q = flint.fmpq


# ------------------------------------------------------------------------------------------------------------------
# the r2^-2 closed form, with its series tail summed directly

def _tail(y, p, dps):
    """sum_{m > p} y^m / m for 0 < y < 1/2, summed term by term at dps + 20 digits until a term falls below 10^-(dps + 15)
    of the sum (the rest is then below twice that: y < 1/2). he_pl3_sub._t2 takes this branch with mpmath's nsum (Shanks
    extrapolation), about 1.4 s a call at 200 digits, which was most of sigma's time (section 72)."""
    with mp.workdps(dps + 20):
        y = +y
        eps = mp.mpf(10) ** (-(dps + 15))
        m = p + 1
        ym = y ** m
        tot = mp.mpf(0)
        while True:
            t = ym / m
            tot += t
            if t < eps * tot:
                return tot
            ym *= y
            m += 1


def t2_fast(p, q, A, B):
    """he_pl3_sub._t2 with the nsum branch replaced by _tail (at the caller's working precision)."""
    if q >= 0:
        import math
        return mp.fsum(mp.mpf(math.factorial(q)) / math.factorial(l) / B ** (q - l + 1)
                       * math.factorial(p + l) / (A + B) ** (p + l + 1) for l in range(q + 1))
    import math
    y = A / (A + B)
    if y < mp.mpf(1) / 2:
        br = _tail(y, p, mp.mp.dps)
    else:
        br = mp.log(1 + A / B) - mp.fsum(y ** m / m for m in range(1, p + 1))
    return mp.mpf(math.factorial(p)) / A ** (p + 1) * br


def rm2_fast(i, k, A, B, dps=200):
    """he_pl3_sub.rm2_exact (I_0(i, -2, k) / pi^2, i, k >= -1; A, B strings 'p/q') with t2_fast in place of _t2."""
    import math
    from fractions import Fraction
    with mp.workdps(dps):
        A = mp.mpf(Fraction(A).numerator) / Fraction(A).denominator
        B = mp.mpf(Fraction(B).numerator) / Fraction(B).denominator
        n = k + 2
        tot = mp.mpf(0)
        for m in range(1, n + 1, 2):
            c = mp.mpf(2 * math.comb(n, m)) / n
            p1, q1 = i + 1 + n - m, m - 1
            full = mp.mpf(math.factorial(p1) * math.factorial(q1)) / (A ** (p1 + 1) * B ** (q1 + 1))
            tot += c * (full - t2_fast(p1, q1, A, B))
            tot += c * t2_fast(i + 1 + m, n - m - 1, A, B)
        return +(8 * tot)


class FastIntegrator(sub.Integrator):
    """he_2p_sub.Integrator with rm2_fast for the r2^-2 and r1^-2 patterns (r^-2 as there, he_pl2.r2_exact)."""

    def singular(self, idx, A, B):
        key = (idx, A, B)
        if key not in self.sing:
            i, j, k = idx
            if j == -2 and i >= -1 and k >= -1:
                v, pat = rm2_fast(i, k, str(A), str(B), self.dps), "r2^-2"
            elif i == -2 and j >= -1 and k >= -1:
                v, pat = rm2_fast(j, k, str(B), str(A), self.dps), "r1^-2"
            else:
                return super().singular(idx, A, B)
            self.sing[key] = v
            self.patterns[pat] = self.patterns.get(pat, 0) + 1
        return self.sing[key]


def rm2_check(integ_old, integ_new):
    """max relative difference between rm2_exact (he_2p_sub.Integrator) and rm2_fast over every r2^-2 and r1^-2 value
    both integrators hold."""
    worst = mp.mpf(0)
    n = 0
    with mp.workdps(sub.DPS):
        for key, v in integ_new.sing.items():
            (i, j, k), A, B = key
            if (i == -2 or j == -2) and key in integ_old.sing:
                w = integ_old.sing[key]
                worst = max(worst, abs(v - w) / abs(w))
                n += 1
    return worst, n


# ------------------------------------------------------------------------------------------------------------------
# the engine

def _arb_of_mpf(v, dps):
    with mp.workdps(dps):
        return flint.arb(mp.nstr(v, dps - 5))


def bilinear(rows, cols, integ=None, prec=384, stats=None):
    """(exact fmpq_mat, singular arb_mat at prec bits) of element(n, j) = sum over column j's keys of
    sum_c' sum_{m, m'} P[m] I_AB(m + m') Q[m'] (no factor 2), rows = [((alpha, beta), {c': P})] (one pair per row),
    cols = [{(alpha, beta): {c': Q}}] (any number of pairs per column)."""
    integ = FastIntegrator() if integ is None else integ
    nr, nc = len(rows), len(cols)
    ex = [[Q(0)] * nc for _ in range(nr)]
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        sg = flint.arb_mat(nr, nc)
        rgroups, cgroups = {}, {}
        for n, (key, _) in enumerate(rows):
            rgroups.setdefault(key, []).append(n)
        for j, d in enumerate(cols):
            for key in d:
                cgroups.setdefault(key, []).append(j)
        nblocks = nlook = nsing = 0
        for rkey, rlist in rgroups.items():
            for ckey, clist in cgroups.items():
                A, B = rkey[0] + ckey[0], rkey[1] + ckey[1]
                kinds = sorted({c for n in rlist for c in rows[n][1]} & {c for j in clist for c in cols[j][ckey]})
                tot_ex = None
                tot_sg = None
                for c in kinds:
                    Ps = [rows[n][1].get(c, {}) for n in rlist]
                    Qs = [cols[j][ckey].get(c, {}) for j in clist]
                    Mb = sorted({m for p in Ps for m, v in p.items() if v != 0})
                    Mk = sorted({m for q in Qs for m, v in q.items() if v != 0})
                    if not Mb or not Mk:
                        continue
                    rb = {m: r for r, m in enumerate(Mb)}
                    rk = {m: s for s, m in enumerate(Mk)}
                    U = [[Q(0)] * len(Mb) for _ in rlist]
                    for r, p in enumerate(Ps):
                        Ur = U[r]
                        for m, v in p.items():
                            if v != 0:
                                Ur[rb[m]] = v
                    X = [[Q(0)] * len(clist) for _ in Mk]
                    for s, q in enumerate(Qs):
                        for m, v in q.items():
                            if v != 0:
                                X[rk[m]][s] = v
                    need = (max(max(m[0], m[1]) for m in Mb) + max(max(m[0], m[1]) for m in Mk)
                            + max(m[2] for m in Mb) + max(m[2] for m in Mk) + 3)
                    tab = integ.table(A, B, max(need, 0))
                    val = tab.value
                    M = [[Q(0)] * len(Mk) for _ in Mb]
                    sing = []
                    for r, m in enumerate(Mb):
                        Mr = M[r]
                        for s, mk in enumerate(Mk):
                            i, j2, k = m[0] + mk[0], m[1] + mk[1], m[2] + mk[2]
                            if i >= -1 and j2 >= -1 and k >= -1:
                                Mr[s] = val(i, j2, k)
                            else:
                                sing.append((r, s, integ.singular((i, j2, k), A, B)))
                    nlook += len(Mb) * len(Mk)
                    Uf, Xf, Mf = flint.fmpq_mat(U), flint.fmpq_mat(X), flint.fmpq_mat(M)
                    if len(Mb) * len(clist) < len(rlist) * len(Mk):
                        blk = Uf * (Mf * Xf)
                    else:
                        blk = (Uf * Mf) * Xf
                    tot_ex = blk if tot_ex is None else tot_ex + blk
                    if sing:
                        nsing += len(sing)
                        srows = sorted({r for r, _, _ in sing})
                        scols = sorted({s for _, s, _ in sing})
                        pr = {r: t for t, r in enumerate(srows)}
                        pc = {s: t for t, s in enumerate(scols)}
                        Ms = flint.arb_mat(len(srows), len(scols))
                        for r, s, v in sing:
                            Ms[pr[r], pc[s]] = _arb_of_mpf(v, integ.dps)
                        Us = flint.arb_mat([[U[t][r] for r in srows] for t in range(len(rlist))])
                        Xs = flint.arb_mat([X[s] for s in scols])
                        sblk = Us * (Ms * Xs)
                        tot_sg = sblk if tot_sg is None else tot_sg + sblk
                    nblocks += 1
                if tot_ex is not None:
                    for t, n in enumerate(rlist):
                        row = ex[n]
                        for u, j in enumerate(clist):
                            row[j] += tot_ex[t, u]
                if tot_sg is not None:
                    for t, n in enumerate(rlist):
                        for u, j in enumerate(clist):
                            sg[n, j] += tot_sg[t, u]
        if stats is not None:
            stats.update(blocks=nblocks, lookups=nlook, singular_entries=nsing, patterns=dict(integ.patterns))
        E = flint.fmpq_mat(ex) if nr and nc else flint.fmpq_mat(nr, nc)
        return E, sg
    finally:
        flint.ctx.prec = old


# ------------------------------------------------------------------------------------------------------------------
# rows and columns from he_2p_sub's own polynomials

def odd_rows(channel, basis, Z=2, lam=1, act=True):
    """[((alpha, beta), {c': P_n,c'})] of the docstring for ³Fᵒ or ³Dᵒ (basis = [(kind, Primitive)])."""
    C = odd.contractions(channel)
    Z, lam = to_fmpq(Z), to_fmpq(lam)
    out = []
    for kn, phi in basis:
        polys = {}
        for c, bmon, _ in sub.bra_basis(channel, kn, phi, Z, lam, act):
            for (cc, c2), w in C.items():
                if cc == c:
                    polys[c2] = lin((1, polys.get(c2, {})), (1, mul(w, bmon)))
        out.append(((phi.alpha, phi.beta), polys))
    return out


def po_rows(basis, Z=2, lam=1, act=True):
    """[((alpha, beta), {1: P_n,1, 2: P_n,2})] of the docstring for ³Pᵒ (basis = [Primitive], R3c's po functions)."""
    Z, lam = to_fmpq(Z), to_fmpq(lam)
    out = []
    for phi in basis:
        a, b = sub.po_bra(phi, Z, lam, act)
        p1 = lin((1, mul(sub.R1SQ, a)), (1, mul(sub.DOT, b)))
        p2 = lin((1, mul(sub.DOT, a)), (1, mul(sub.R2SQ, b)))
        out.append(((phi.alpha, phi.beta), {1: p1, 2: p2}))
    return out


def cols_of(kets):
    """[{(alpha, beta): {c': Q}}] from kets in he_2p_sub's form {c': [(monomials, Primitive)]}."""
    out = []
    for ket in kets:
        d = {}
        for c2, items in ket.items():
            for monos, kp in items:
                dd = d.setdefault((kp.alpha, kp.beta), {})
                dd[c2] = lin((1, dd.get(c2, {})), (1, monos))
        out.append(d)
    return out


def x_cols(channel, p_basis, form="vel"):
    if channel == "Po":
        return cols_of([odd.tplus_po_source(f, form) for f in p_basis])
    return cols_of([odd.tplus_source(channel, f, form) for f in p_basis])


def basis_cols(channel, basis):
    if channel == "Po":
        return cols_of([sub.po_ket_basis(phi) for phi in basis])
    return cols_of([sub.ket_basis(channel, kl, phi) for kl, phi in basis])


def rows_of(channel, basis, Z=2, lam=1, act=True):
    return po_rows(basis, Z, lam, act) if channel == "Po" else odd_rows(channel, basis, Z, lam, act)


# ------------------------------------------------------------------------------------------------------------------
# what he_2p_sub.readings needs

def source_b(channel, basis, p_basis, form="vel", integ=None):
    """Exact b[n, f] = <F_n|X_f> / pi^2 (he_2p_odd.source_matrix, po_source_vector)."""
    Ex, Sg = bilinear(rows_of(channel, basis, act=False), x_cols(channel, p_basis, form), integ)
    if any(Sg[i, j] != 0 for i in range(Sg.nrows()) for j in range(Sg.ncols())):
        raise ValueError("singular integrals in b")
    return 2 * Ex


def hx_parts(channel, basis, p_basis, Z=2, lam=1, integ=None, prec=384, stats=None):
    """(exact, singular) parts of <H F_n|X_f> / pi^2 (velocity), as he_2p_sub.h_source_parts and po_parts give them."""
    Ex, Sg = bilinear(rows_of(channel, basis, Z, lam, True), x_cols(channel, p_basis), integ, prec, stats)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        return 2 * Ex, 2 * Sg
    finally:
        flint.ctx.prec = old


def sigma_fast(channel, basis, p_basis, E, Z=2, lam=1, integ=None, prec=384, Bv=None, stats=None):
    """sigma[n, f] = E b[n, f] - <H F_n|X_f> (arb_mat), and b (fmpq_mat): he_2p_sub.sigma_matrix and po_sigma_matrix."""
    integ = FastIntegrator() if integ is None else integ
    Bv = source_b(channel, basis, p_basis, "vel", integ) if Bv is None else Bv
    Ex, Sg = hx_parts(channel, basis, p_basis, Z, lam, integ, prec, stats)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        return flint.arb(E) * flint.arb_mat(Bv) - (flint.arb_mat(Ex) + Sg), Bv
    finally:
        flint.ctx.prec = old


def matrices(channel, basis, Z=2, lam=1, integ=None):
    """Exact (H, S) / pi^2 with H on the bra (equal to the ket form by Hermiticity on regular functions; (F2) checks it)."""
    cols = basis_cols(channel, basis)
    Sx, Ss = bilinear(rows_of(channel, basis, Z, lam, False), cols, integ)
    Hx, Hs = bilinear(rows_of(channel, basis, Z, lam, True), cols, integ)
    for M in (Ss, Hs):
        if any(M[i, j] != 0 for i in range(M.nrows()) for j in range(M.ncols())):
            raise ValueError("singular integrals in H or S")
    return 2 * Hx, 2 * Sx


# ------------------------------------------------------------------------------------------------------------------
# the even channels (he_2p_sub_even, run 57): eta = E b_w - <H F|Y> and zeta = E b_vel - <H F|v> in ³S, ³Pᵉ and ³Dᵉ

EVEN_KET_KINDS = {"S": (0,), "Pe": (0,), "De": (1, 2, 3)}


def even_rows(L, basis, Z=2, lam=1, act=True):
    """[((alpha, beta), {c': P_n,c'})] with P_n,c' = sum_c weight(L, c, c') (bra term of kind c), from
    he_2p_sub_even.bra and .weight (its pair_terms, regrouped)."""
    import he_2p_sub_even as ev
    out = []
    for kn, phi in ev._items(L, basis):
        polys = {}
        for c, bmon, _ in ev.bra(L, kn, phi, Z, lam, act):
            for c2 in EVEN_KET_KINDS[L]:
                polys[c2] = lin((1, polys.get(c2, {})), (1, mul(ev.weight(L, c, c2), bmon)))
        out.append(((phi.alpha, phi.beta), polys))
    return out


def even_sources(L, basis, p_basis, E, Z=2, lam=1, integ=None, prec=384, stats=None):
    """(eta, zeta, b_w, b_vel): eta and zeta as arb_mat (he_2p_sub_even.eta_zeta), b_w and b_vel exact (the pairing
    with the bra not acted on; he_2p_w.w_source_matrix and he_2p_channels.source_matrix, which checks_even compares)."""
    import he_2p_sub_even as ev
    integ = FastIntegrator() if integ is None else integ
    rows1, rows0 = even_rows(L, basis, Z, lam, True), even_rows(L, basis, Z, lam, False)
    res = []
    for kind in ("w", "vel"):
        cols = cols_of([ev.source(L, f, kind) for f in p_basis])
        B, Bs = bilinear(rows0, cols, integ, prec)
        if any(Bs[i, j] != 0 for i in range(Bs.nrows()) for j in range(Bs.ncols())):
            raise ValueError("singular integrals in b")
        Ex, Sg = bilinear(rows1, cols, integ, prec, stats)
        old = flint.ctx.prec
        flint.ctx.prec = prec
        try:
            res.append((flint.arb(E) * flint.arb_mat(2 * B) - 2 * (flint.arb_mat(Ex) + Sg), 2 * B, 2 * Ex, 2 * Sg))
        finally:
            flint.ctx.prec = old
    (eta, bw, _, _), (zeta, bv, _, _) = res
    return eta, zeta, bw, bv, res


def compare_even(L, basis, p_basis, Z=2, lam=1, prec=384):
    """(F4): eta's and zeta's <H F|source> parts against he_2p_sub_even.parts (exact parts equal, singular within
    1e-100), b_w and b_vel against he_2p_w.w_source_matrix and he_2p_channels.source_matrix exactly."""
    import he_2p_channels as hc
    import he_2p_sub_even as ev
    import he_2p_w as hw
    io, inew = sub.Integrator(), FastIntegrator()
    t = time.time()
    _, _, bw, bv, res = even_sources(L, basis, p_basis, Q(-2), Z, lam, inew, prec)
    t_new = time.time() - t
    out = dict(t_new=t_new, b_w=bw == hw.w_source_matrix(L, basis, p_basis),
               b_vel=bv == hc.source_matrix(L, basis, p_basis, "vel"))
    t = time.time()
    for (kind, (_, _, Ex, Sg)) in zip(("w", "vel"), res):
        kets = [ev.source(L, f, kind) for f in p_basis]
        parts = ev.parts(L, basis, kets, Z, lam, True, io)
        same = all(parts[i][j][0] == Ex[i, j] for i in range(len(basis)) for j in range(len(p_basis)))
        old = flint.ctx.prec
        flint.ctx.prec = prec
        try:
            D = flint.arb_mat(len(basis), len(p_basis))
            for i in range(len(basis)):
                for j in range(len(p_basis)):
                    D[i, j] = _arb_of_mpf(parts[i][j][1], sub.DPS) - Sg[i, j]
            out[f"{kind}_same"] = same
            out[f"{kind}_dmax"] = _max_abs(D)
            out[f"{kind}_smax"] = _max_abs(Sg)
        finally:
            flint.ctx.prec = old
    out["t_old"] = time.time() - t
    out["rm2"] = rm2_check(io, inew)
    out["patterns_old"], out["patterns_new"] = dict(io.patterns), dict(inew.patterns)
    return out


def even_readings(omega, steep=(), prec=384, channels=("S", "Pe", "De"), extra=0, show=None):
    """he_2p_sub_even.readings with eta, zeta, b_w and b_vel by blocks (the same bases, state and formulas)."""
    import he_2p_channels as hc
    from states import STATE_SETUPS, solve_state
    st = solve_state("2^3P", omega, prec=prec)
    chan = hc.chan_for(omega, STATE_SETUPS["2^3P"]["sets"], extra, steep=steep)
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
            t1 = time.time()
            Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
            integ = FastIntegrator()
            eta, zeta, Bw, Bv, _ = even_sources(L, basis, st.basis, E, 2, 1, integ, prec)
            t2 = time.time()
            flint.ctx.prec = prec
            et, ze = eta * xa, zeta * xa
            bw, bv = flint.arb_mat(Bw) * xa, flint.arb_mat(Bv) * xa
            M0 = Ha - E * Sa
            w5 = flint.arb(hc.WEIGHTS[L]) / 5
            subv = -w5 * (et.transpose() * M0.solve(ze))[0, 0] / N
            yw, yv = Sa.solve(bw), Sa.solve(bv)
            dirv = w5 * (yw.transpose() * (E * Sa - Ha) * yv)[0, 0] / N
            A = w5 * (et.transpose() * Sa.solve(ze))[0, 0] / N
            G = w5 * (bw.transpose() * yv)[0, 0] / N
            out[L] = dict(n=len(basis), sub=subv, dir=dirv, A=A, G=G, patterns=dict(integ.patterns),
                          t_mat=t1 - t, t_src=t2 - t1, seconds=time.time() - t)
            if show is not None:
                r = out[L]
                print(f"  omega {omega}, steep {list(steep) or 'none'}, extra {extra}, {L}: {r['n']} functions; "
                      f"sub {r['sub'].str(12)}, dir {r['dir'].str(12)}, dir - sub {(r['dir'] - r['sub']).str(5)}; "
                      f"A3_N W part {r['A'].str(10)}; G3_N W part {r['G'].str(10)}; by blocks: matrices "
                      f"{r['t_mat']:.1f} s, sources {r['t_src']:.1f} s, {r['patterns']} ({r['seconds']:.1f} s)",
                      flush=True)
    finally:
        flint.ctx.prec = old
    return out


# ------------------------------------------------------------------------------------------------------------------
# checks

def _max_abs(M):
    m = flint.arb(0)
    for i in range(M.nrows()):
        for j in range(M.ncols()):
            v = abs(M[i, j])
            if v.upper() > m.upper():
                m = v
    return m


def compare_parts(channel, basis, p_basis, Z=2, lam=1, prec=384):
    """(F1): (exact parts equal?, max |singular difference|, singular count, times) against he_2p_sub's element route."""
    kets = ([odd.tplus_po_source(f, "vel") for f in p_basis] if channel == "Po"
            else [odd.tplus_source(channel, f, "vel") for f in p_basis])
    io, inew = sub.Integrator(), FastIntegrator()
    t = time.time()
    parts = (sub.po_parts(basis, kets, Z, lam, True, io) if channel == "Po"
             else sub.h_source_parts(channel, basis, kets, Z, lam, True, io))
    t_old = time.time() - t
    t = time.time()
    Ex, Sg = hx_parts(channel, basis, p_basis, Z, lam, inew, prec)
    t_new = time.time() - t
    rm2_rel, rm2_n = rm2_check(io, inew)
    same = all(parts[i][j][0] == Ex[i, j] for i in range(len(basis)) for j in range(len(p_basis)))
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        D = flint.arb_mat(len(basis), len(p_basis))
        for i in range(len(basis)):
            for j in range(len(p_basis)):
                D[i, j] = _arb_of_mpf(parts[i][j][1], sub.DPS) - Sg[i, j]
        dmax = _max_abs(D)
        smax = _max_abs(Sg)
    finally:
        flint.ctx.prec = old
    ns = sum(p[2] for row in parts for p in row)
    return dict(same=same, dmax=dmax, smax=smax, ns=ns, t_old=t_old, t_new=t_new, rm2_rel=rm2_rel, rm2_n=rm2_n,
                patterns_old=dict(io.patterns), patterns_new=dict(inew.patterns))


def compare_exact(channel, basis, p_basis, Z=2, lams=(1, 0)):
    """(F2): b (vel and len), S and H (each lam) by the engine against he_2p_odd's and R3c's builds, exactly."""
    out = {}
    for form in ("vel", "len"):
        mine = source_b(channel, basis, p_basis, form)
        if channel == "Po":
            ref = flint.fmpq_mat(len(basis), len(p_basis))
            for j, f in enumerate(p_basis):
                cv = odd.po_source_vector(basis, f, form)
                for i in range(len(basis)):
                    ref[i, j] = cv[i, 0]
        else:
            ref = odd.source_matrix(channel, basis, p_basis, form)
        out[f"b_{form}"] = mine == ref
    for lam in lams:
        H, S = matrices(channel, basis, Z, lam)
        if channel == "Po":
            import po
            Hr, Sr = po.build_matrices(basis, Z, sign=-1, lam=lam)
        else:
            Hr, Sr = odd.fast_matrices(channel, basis, Z, lam)
        out[f"S_lam{lam}"] = S == Sr
        out[f"H_lam{lam}"] = H == Hr
    return out


def model_case(channel):
    """The model bases of he_2p_sub's checks ((S1), (S2) and its main's (S4) bases), each with a steep pair (10, 3/5), and
    he_2p_sub.model_p_basis."""
    pb = sub.model_p_basis()
    if channel == "Po":
        import po
        basis = po.po_set(2, "1", "2") + po.po_set(2, "3/5", "2") + po.po_set(1, "10", "3/5", max_a=1, max_c=1)
    else:
        basis = odd.model_basis(channel, omega=1) + [(k, f) for k, f in odd.odd_set(channel, 1, "10", "3/5") if f.a <= 1]
    return basis, pb


def checks(verbose=True):
    ok = True
    res = {}
    for ch in ("Fo", "Do", "Po"):
        basis, pb = model_case(ch)
        f1 = compare_parts(ch, basis, pb)
        f2 = compare_exact(ch, basis, pb)
        res[ch] = (f1, f2)
        good = (f1["same"] and f1["dmax"] < flint.arb("1e-100") and f1["rm2_rel"] < mp.mpf("1e-180")
                and all(f2.values()))
        ok = ok and good
        if verbose:
            print(f"(F1) {ch} model ({len(basis)} x {len(pb)}): exact parts equal {f1['same']}, singular parts max "
                  f"|difference| {f1['dmax'].str(3)} (largest |singular part| {f1['smax'].str(3)}, {f1['ns']} singular "
                  f"monomials in the element route); element route {f1['t_old']:.1f} s, blocks {f1['t_new']:.1f} s; "
                  f"rm2_fast against rm2_exact on {f1['rm2_n']} values: max relative {mp.nstr(f1['rm2_rel'], 3)}; distinct "
                  f"singular integrals {f1['patterns_old']} (element route), {f1['patterns_new']} (blocks)", flush=True)
            print(f"(F2) {ch} model: " + ", ".join(f"{k} {v}" for k, v in f2.items()), flush=True)
    return ok, res


def helium_case(omega=2, steep=("5", "10", "40", "160", "640", "2560"), channels=("Fo", "Do", "Po")):
    """(F1) and (F2) on the shared 2³P state's odd bases (he_2p_t0.t_chan) at omega with these rungs."""
    import he_2p_t0 as t0
    from states import STATE_SETUPS, solve_state
    st = solve_state("2^3P", omega, prec=384)
    chan = t0.t_chan(omega, STATE_SETUPS["2^3P"]["sets"], steep=steep)
    out = {}
    for ch in channels:
        f1 = compare_parts(ch, chan[ch], st.basis)
        f2 = compare_exact(ch, chan[ch], st.basis, lams=(1,))
        out[ch] = (len(chan[ch]), f1, f2)
    return out


# ------------------------------------------------------------------------------------------------------------------
# readings (he_2p_sub.readings by the fast build)

def readings(omega, steep=(), prec=384, channels=("Fo", "Do", "Po"), st=None, show=None, steep_max_c=1,
             steep_both=False):
    """he_2p_sub.readings with H, S (³Pᵒ), b and sigma by blocks; ³Fᵒ and ³Dᵒ's H and S by he_2p_odd.fast_matrices."""
    import he_2p_t0 as t0
    from states import STATE_SETUPS, solve_state
    st = solve_state("2^3P", omega, prec=prec) if st is None else st
    chan = t0.t_chan(omega, STATE_SETUPS["2^3P"]["sets"], steep=steep, steep_max_c=steep_max_c, steep_both=steep_both)
    out = dict(omega=omega, steep=steep, n_p=len(st.basis), E=st.energy, ch={})
    for L in channels:
        basis = chan[L]
        t = time.time()
        integ = FastIntegrator()
        if L == "Po":
            H, S = matrices("Po", basis, 2, 1, integ)
        else:
            H, S = odd.fast_matrices(L, basis, 2)
        Bv = source_b(L, basis, st.basis, "vel", integ)
        t1 = time.time()
        stats = {}
        sig, _ = sigma_fast(L, basis, st.basis, st.energy, 2, 1, integ, prec, Bv, stats)
        t2 = time.time()
        old = flint.ctx.prec
        flint.ctx.prec = prec
        try:
            xa = flint.arb_mat([[v] for v in st.x])
            N = 6 * st.s
            w = t0.TWEIGHTS[L]
            Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
            b = flint.arb_mat(Bv) * xa
            s = sig * xa
            M0 = Ha - st.energy * Sa
            sub0 = 3 * w * (s.transpose() * M0.solve(s))[0, 0] / (10 * N)
            y = Sa.solve(b)
            dir0 = 3 * w * (y.transpose() * M0 * y)[0, 0] / (10 * N)
            a3t = -3 * w * (s.transpose() * Sa.solve(s))[0, 0] / (10 * N)
            g3t = -3 * w * (b.transpose() * y)[0, 0] / (10 * N)
            out["ch"][L] = dict(n=len(basis), sub0=sub0, dir0=dir0, a3t=a3t, g3t=g3t, sing=stats["singular_entries"],
                                patterns=dict(integ.patterns), t_build=t1 - t, t_sigma=t2 - t1)
            if L == "Po":
                out["ch"][L].update(sub.po_own_level(H, S, Ha, Sa, s, b, st.energy, N, w, prec))
        finally:
            flint.ctx.prec = old
        if show is not None:
            show(L, out["ch"][L])
    return out


def print_channel(L, d):
    """he_2p_sub.print_channel, with 'singular entries of M' (distinct per block) in place of its monomial count."""
    print(f"  {L} ({d['n']} functions; matrices and b {d['t_build']:.1f} s, sigma {d['t_sigma']:.1f} s, {d['sing']} "
          f"singular entries of M, patterns {d['patterns']}): k = 0, subtracted (3/10) w s^T (H - E S)^-1 s / N = "
          f"{d['sub0'].str(12)}, direct (3/10) w y^T (H - E S) y / N = {d['dir0'].str(12)}, difference "
          f"{(d['dir0'] - d['sub0']).str(5)}; A3 T part -(3/10) w s^T S^-1 s / N = {d['a3t'].str(12)}; G3 T part "
          f"-(3/10) w b^T S^-1 b / N = {d['g3t'].str(12)}", flush=True)
    if "kp" in d:
        print(f"    own level: k_p = {d['kp'].str(6)}, u^T b = {d['c'].str(6)}, u^T sigma = {d['c_sub'].str(6)}, its part of "
              f"the k = 0 reading -(3/10) w (u^T sigma)^2/(k_p N) = {d['pole0'].str(6)}; the reading without it "
              f"{(d['sub0'] - d['pole0']).str(12)}", flush=True)


READINGS2 = os.path.join(HERE, "he_2p_sub_readings2_output.txt")


def ladder(steep):
    return {("5", "10", "40", "160", "640", "2560"): "std5", (): "none"}.get(tuple(steep), ",".join(steep))
_FIELDS = (("sub0", r"subtracted \(3/10\) w s\^T \(H - E S\)\^-1 s / N = \[([^\]]+)\]"),
           ("dir0", r"direct \(3/10\) w y\^T \(H - E S\) y / N = \[([^\]]+)\]"),
           ("a3t", r"A3 T part -\(3/10\) w s\^T S\^-1 s / N = \[([^\]]+)\]"),
           ("g3t", r"G3 T part -\(3/10\) w b\^T S\^-1 b / N = \[([^\]]+)\]"))


def _ball(text):
    """(mid, radius) as mpf of an arb print '1.234 +/- 5e-12' (radius 0 if none)."""
    mid, _, rad = text.partition("+/-")
    return mp.mpf(mid.strip()), (mp.mpf(rad.strip()) if rad else mp.mpf(0))


def parse_channels(lines):
    """{channel: {field: (mid, radius)}} from reading lines in he_2p_sub's or this module's print_channel format."""
    import re
    out = {}
    for line in lines:
        m = re.match(r"^  (Fo|Do|Po) \((\d+) functions", line)
        if not m:
            continue
        d = {"n": int(m.group(2))}
        for name, pat in _FIELDS:
            f = re.search(pat, line)
            if f:
                d[name] = _ball(f.group(1))
        out[m.group(1)] = d
    return out


def stored(header, path=READINGS2):
    """parse_channels of the block of a stored output that starts with the line '== ' + header (the first such block)."""
    lines = open(path, encoding="utf-8").read().split("\n")
    starts = [i for i, line in enumerate(lines) if line == "== " + header]
    if not starts:
        raise KeyError(header)
    s = starts[0] + 1
    e = next((i for i in range(s, len(lines)) if lines[i].startswith("== ") or lines[i].startswith("# ")), len(lines))
    return parse_channels(lines[s:e])


def agree(new, old, slack=mp.mpf("2e-12")):
    """{channel: {field: |new - old| - (radii + slack)}} (agreement where every value is <= 0), and whether all agree."""
    out, ok = {}, True
    for ch, d in old.items():
        if ch not in new:
            continue
        out[ch] = {}
        for name, _ in _FIELDS:
            if name in d and name in new[ch]:
                (a, ra), (b, rb) = new[ch][name], d[name]
                gap = abs(a - b) - (ra + rb + slack * max(1, abs(b)))
                out[ch][name] = gap
                ok = ok and gap <= 0
        ok = ok and new[ch]["n"] == d["n"]
    return out, ok


def as_parsed(r):
    """readings' output in parse_channels' form (mid and radius of each arb)."""
    out = {}
    for ch, d in r["ch"].items():
        out[ch] = {"n": d["n"]}
        for name, _ in _FIELDS:
            x = d[name]
            out[ch][name] = (mp.mpf(x.mid().str(40, radius=False)), mp.mpf(x.rad().str(5, radius=False)))
    return out


EVEN_READINGS = os.path.join(HERE, "he_2p_sub_even_readings_output.txt")


def parse_even(lines):
    """{(omega, steep, extra, L): {'n', 'sub', 'dir', 'A', 'G'}} from even reading lines (he_2p_sub_even's format,
    'extra' optional) as (mid, radius)."""
    import re
    pat = re.compile(r"^  omega (\d+), steep (none|\[.*?\]), (?:extra (\d+), )?(S|Pe|De): (\d+) functions; "
                     r"sub \[([^\]]+)\], dir \[([^\]]+)\], .*?A3_N W part \[([^\]]+)\]; G3_N W part \[([^\]]+)\]")
    out = {}
    for line in lines:
        m = pat.match(line)
        if not m:
            continue
        steep = () if m.group(2) == "none" else tuple(re.findall(r"'([^']+)'", m.group(2)))
        key = (int(m.group(1)), steep, int(m.group(3) or 0), m.group(4))
        out[key] = dict(n=int(m.group(5)), sub=_ball(m.group(6)), dir=_ball(m.group(7)), A=_ball(m.group(8)),
                        G=_ball(m.group(9)))
    return out


def compare_even_lines(new, old, slack=mp.mpf("2e-12")):
    """[(key, {field: |new - old|}, agree)] over the keys both hold (agreement: within the radii + slack * max(1, |old|);
    the same number of functions)."""
    rows = []
    for key in sorted(set(new) & set(old)):
        a, b = new[key], old[key]
        d, ok = {}, a["n"] == b["n"]
        for f in ("sub", "dir", "A", "G"):
            d[f] = abs(a[f][0] - b[f][0])
            ok = ok and d[f] <= a[f][1] + b[f][1] + slack * max(1, abs(b[f][0]))
        rows.append((key, d, ok))
    return rows


def print_even_case(omega, steep, channels):
    """(F4) on the shared 2³P state's even bases (he_2p_channels.chan_for) at omega with these rungs."""
    import he_2p_channels as hc
    from states import STATE_SETUPS, solve_state
    st = solve_state("2^3P", omega, prec=384)
    chan = hc.chan_for(omega, STATE_SETUPS["2^3P"]["sets"], 0, steep=steep)
    print(f"(F4) on the shared 2³P state at omega {omega}, even bases of he_2p_channels.chan_for with steep "
          f"{', '.join(steep) or 'none'}:", flush=True)
    for L in channels:
        r = compare_even(L, chan[L], st.basis)
        print(f"  {L} ({len(chan[L])} functions): W source: exact parts equal {r['w_same']}, singular max |difference| "
              f"{r['w_dmax'].str(3)} (largest {r['w_smax'].str(3)}); velocity source: exact parts equal {r['vel_same']}, "
              f"singular max |difference| {r['vel_dmax'].str(3)} (largest {r['vel_smax'].str(3)}); b_w {r['b_w']}, b_vel "
              f"{r['b_vel']}; rm2_fast against rm2_exact on {r['rm2'][1]} values: max relative {mp.nstr(r['rm2'][0], 3)};"
              f" element route {r['t_old']:.1f} s, blocks {r['t_new']:.1f} s; distinct singular integrals "
              f"{r['patterns_old']} and {r['patterns_new']}", flush=True)


def print_helium_case(omega, steep, channels):
    print(f"(F1), (F2) on the shared 2³P state at omega {omega}, odd bases of he_2p_t0.t_chan with steep "
          f"{', '.join(steep) or 'none'}:", flush=True)
    for ch, (n, f1, f2) in helium_case(omega, steep, channels).items():
        print(f"  {ch} ({n} functions): exact parts equal {f1['same']}, singular parts max |difference| "
              f"{f1['dmax'].str(3)} (largest |singular part| {f1['smax'].str(3)}); rm2_fast against rm2_exact on "
              f"{f1['rm2_n']} values: max relative {mp.nstr(f1['rm2_rel'], 3)}; element route {f1['t_old']:.1f} s, blocks "
              f"{f1['t_new']:.1f} s; distinct singular integrals {f1['patterns_old']} and {f1['patterns_new']}; "
              + ", ".join(f"{k} {v}" for k, v in f2.items()), flush=True)


def compare_block(new_header, old_header, new_path, old_path=READINGS2):
    """Print, per channel and field, a block of this module's readings against a stored he_2p_sub block."""
    new, old = stored(new_header, new_path), stored(old_header, old_path)
    gaps, ok = agree(new, old)
    print(f"'{new_header}' against '{old_header}' ({os.path.basename(old_path)}):", flush=True)
    for ch, d in gaps.items():
        diffs = ", ".join(f"{k} |new - old| {mp.nstr(abs(new[ch][k][0] - old[ch][k][0]), 3)}" for k in d)
        print(f"  {ch} ({new[ch]['n']} and {old[ch]['n']} functions): {diffs}; within the printed radii + 2e-12: "
              f"{all(v <= 0 for v in d.values())}", flush=True)
    print(f"  all agree: {ok}", flush=True)
    return ok


def main(argv):
    if argv and argv[0] == "even":
        # even OMEGA CHANNEL[,CHANNEL] [KAPPA ...]: (F4) on the shared state's even bases
        print_even_case(int(argv[1]), tuple(argv[3:]), tuple(argv[2].split(",")))
        return
    if argv and argv[0] == "evenread":
        # evenread OMEGA EXTRA CHANNEL[,CHANNEL] [KAPPA ...]: he_2p_sub_even.readings by blocks
        omega, extra, chans, steep = int(argv[1]), int(argv[2]), tuple(argv[3].split(",")), tuple(argv[4:])
        even_readings(omega, steep, channels=chans, extra=extra, show=True)
        return
    if argv and argv[0] == "evensame":
        # evensame NEW_PATH: every even reading line in NEW_PATH against he_2p_sub_even_readings_output.txt's
        new = parse_even(open(argv[1], encoding="utf-8").read().split("\n"))
        old = parse_even(open(EVEN_READINGS, encoding="utf-8").read().split("\n"))
        rows = compare_even_lines(new, old)
        for key, d, ok in rows:
            print(f"  omega {key[0]}, steep {ladder(key[1])}, extra {key[2]}, {key[3]}: "
                  + ", ".join(f"{f} |new - old| {mp.nstr(v, 3)}" for f, v in d.items()) + f"; agree {ok}", flush=True)
        print(f"  {len(rows)} lines compared, all agree: {all(ok for _, _, ok in rows)}", flush=True)
        return
    if argv and argv[0] == "same":
        # same NEW_PATH 'NEW HEADER' 'OLD HEADER': a block of this module's output against a stored he_2p_sub block
        compare_block(argv[2], argv[3], argv[1])
        return
    if argv and argv[0] == "helium":
        # helium OMEGA CHANNEL[,CHANNEL] [KAPPA ...]: (F1) and (F2) on the shared state's odd bases
        print_helium_case(int(argv[1]), tuple(argv[3:]), tuple(argv[2].split(",")))
        return
    if argv and argv[0] in ("read", "readch"):
        if argv[0] == "readch":
            omega, chans, steep = int(argv[1]), tuple(argv[2].split(",")), tuple(argv[3:])
        else:
            omega, chans, steep = int(argv[1]), ("Fo", "Do", "Po"), tuple(argv[2:])
        print(f"omega {omega}, steep {', '.join(steep) or 'none'}, steep c <= 1 in ³Fᵒ and ³Dᵒ, both orders False, "
              f"channels {', '.join(chans)}, by blocks (he_2p_sub_fast; each channel printed when done)", flush=True)
        r = readings(omega, steep, channels=chans, show=print_channel)
        print(f"  (N_P {r['n_p']}; E = {r['E'].str(15)})", flush=True)
        return
    t = time.time()
    ok, _ = checks()
    print(f"model checks {'pass' if ok else 'FAIL'} ({time.time() - t:.1f} s)", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
