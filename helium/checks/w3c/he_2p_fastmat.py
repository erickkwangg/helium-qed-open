"""W3c (blind checker), run 43: the exact ³Pᵉ and ³Dᵉ channel matrices of he_2p_channels, built by block matrix products
(NOTES.md section 56). No helium number: built, timed and checked on model bases only (run 43 broke the blind rule at its
start, NOTES.md section 0).

Why. R3c's pe.build_matrices and de.build_matrices (written before W3 started) evaluate, for every ordered pair (i, j) of
basis functions, the ket's action (pe.K_action, or de.couplings), multiply it by the weight (|r1 x r2|^2, or the
contraction C_ac) and sum coefficient times Hylleraas integral over the monomials, all in Python: n^2 times work that
depends on the ket alone. Run 42's ω 6 trial of a model state (³Dᵉ size 1 248) spent 21 of its 34 minutes there.

How. The same exact sums, regrouped. For a bra f (³Dᵉ: of kind a) and a ket g,

    element(f, g) = 2 sum_{h in {g, g~}} sum_m V_h[m] I_{f.alpha + h.alpha, f.beta + h.beta}(f.a + m1, f.b + m2, f.c + m3),

where V_h is a polynomial in (r1, r2, r) that depends on the ket (and, for ³Dᵉ, on the bra's kind a) only:
  ³Pᵉ: S: |r1 x r2|^2 h;  H: |r1 x r2|^2 K h;  both forms with the sign s (+1 for the triplet, pe.build_matrices);
  ³Dᵉ: S: C_(a, b) h;  H: sum_c C_(a, c) K_(b, c) h, with b = kb for h = g and b = PARTNER[kb], sign -1, for h = g~
       (de.channel_pair and de.build_matrices).
So for the bras of one kind and one exponent pair, and the kets' forms of one exponent pair, every integral comes from one
table, and the block is G V with G[i, m] = I(f_i + m) (one cached table lookup per bra and monomial) and V[m, j] the kets'
polynomials as columns: one FLINT fmpq_mat product per block, in C. Every step is exact rational arithmetic, so the result
must equal R3c's matrices entry by entry; `main` and tests/test_w3c_2p_fastmat.py check that, and that H and S are exactly
symmetric (R3c's H comes from a non-symmetric formula; here the symmetry tests the regrouping, the couplings being R3c's).

Run:  python helium/checks/w3c/he_2p_fastmat.py OMEGA [KAPPA,...]     (model bases of he_2p_channels.chan_for on the pair
      (3/5, 2), the steep ladder KAPPA,... with partners 3/5 and 2: builds ³Pᵉ and ³Dᵉ both ways, compares them exactly
      and prints the times; the same bases as run 40's and run 42's model trials)
      python helium/checks/w3c/he_2p_fastmat.py fast OMEGA [KAPPA,...]   (the fast build only, timed)
      python helium/checks/w3c/he_2p_fastmat.py src OMEGA [KAPPA,...]    (the source matrices both ways, see source_check)
      python helium/checks/w3c/he_2p_fastmat.py same NEW OLD   (two he_2p_prod_b outputs: are their rows identical?)
      python helium/checks/w3c/he_2p_fastmat.py solves OMEGA [KAPPA,...]   (one k's solves three ways, see solve_timing)

Also here, by the same blocks: source_matrix, equal to he_2p_channels.source_matrix entry by entry (checked by `src` and the
test). It is not made the default there: the sources took seconds, not minutes, in every model trial (section 56).
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import flint  # noqa: E402
import de  # noqa: E402
import pe  # noqa: E402
from integrals import IntegralTable, to_fmpq  # noqa: E402
from pe import lin, mono, mul  # noqa: E402

Q = flint.fmpq


def _scaled(poly, s):
    return poly if s == 1 else {m: s * v for m, v in poly.items()}


def _merge(out, key, sp, hp):
    """Add the (S, H) polynomials of one ket form to out[key] (both forms share a key when alpha == beta)."""
    if key in out:
        out[key] = (lin((1, out[key][0]), (1, sp)), lin((1, out[key][1]), (1, hp)))
    else:
        out[key] = (sp, hp)


def pe_ket(g, Z, sign=1):
    """{(alpha, beta): (S poly, H poly)} of the ³Pᵉ function (r1 x r2)[g + sign g~] as a ket (pe.Elements.pair)."""
    out = {}
    for h, s in ((g, 1), (g.swapped(), sign)):
        sp = mul(pe.W, mono(h.a, h.b, h.c))
        hp = mul(pe.W, pe.K_action(h, Z))
        _merge(out, (h.alpha, h.beta), _scaled(sp, s), _scaled(hp, s))
    return out


def de_ket(kb, g, Z, a):
    """{(alpha, beta): (S poly, H poly)} of the ³Dᵉ function of kind kb on g as a ket, against bras of kind a
    (de.channel_pair(a, f, kb, g) minus de.channel_pair(a, f, PARTNER[kb], g~), as de.build_matrices)."""
    out = {}
    for h, b, s in ((g, kb, 1), (g.swapped(), de.PARTNER[kb], -1)):
        sp = mul(de.CONTRACTIONS[(a, b)], mono(h.a, h.b, h.c))
        hp = {}
        for (bb, c), mon in de.couplings(h, Z).items():
            if bb == b:
                hp = lin((1, hp), (1, mul(de.CONTRACTIONS[(a, c)], mon)))
        _merge(out, (h.alpha, h.beta), _scaled(sp, s), _scaled(hp, s))
    return out


def block_build(bras, kets_for_kind, kinds, max_index, ncols, npolys, stats=None):
    """npolys lists of rows (len(bras) x ncols, exact, no factor): entry (i, j) of list t is, over the keys (alpha, beta)
    of column j, sum_m poly_t[m] I_{f.alpha + alpha, f.beta + beta}(f.a + m1, f.b + m2, f.c + m3), f the i-th bra.
    bras = [(kind, Primitive)] in basis order (kind None where the polynomials do not depend on the bra);
    kets_for_kind(kind) = [{(alpha, beta): (poly_1, ..., poly_npolys)}] over the columns, against bras of that kind."""
    n = len(bras)
    tables = {}
    out = [[[Q(0)] * ncols for _ in range(n)] for _ in range(npolys)]
    groups = {}
    for i, (ka, f) in enumerate(bras):
        groups.setdefault((ka, f.alpha, f.beta), []).append((i, f.a, f.b, f.c))
    nblocks = nlook = 0
    for ka in kinds:
        bykey = {}
        for j, polys in enumerate(kets_for_kind(ka)):
            for key, ps in polys.items():
                bykey.setdefault(key, []).append((j, ps))
        for key, cols in bykey.items():
            monos = sorted({m for _, ps in cols for poly in ps for m in poly})
            row = {m: r for r, m in enumerate(monos)}
            V = [flint.fmpq_mat(len(monos), len(cols)) for _ in range(npolys)]
            for c, (_, ps) in enumerate(cols):
                for t, poly in enumerate(ps):
                    for m, v in poly.items():
                        V[t][row[m], c] = v
            js = [j for j, _ in cols]
            for (k2, al, be), members in groups.items():
                if k2 != ka:
                    continue
                tk = (al + key[0], be + key[1])
                T = tables.get(tk)
                if T is None:
                    T = tables[tk] = IntegralTable(tk[0], tk[1], max_index)
                val = T.value
                G = flint.fmpq_mat([[val(a + p, b + q, c + s) for (p, q, s) in monos] for (_, a, b, c) in members])
                for t in range(npolys):
                    X = G * V[t]
                    rows_t = out[t]
                    for r, (i, _, _, _) in enumerate(members):
                        Ri = rows_t[i]
                        for c, j in enumerate(js):
                            Ri[j] += X[r, c]
                nblocks += 1
                nlook += len(members) * len(monos)
    if stats is not None:
        stats.update(blocks=nblocks, lookups=nlook, tables=len(tables))
    return [flint.fmpq_mat(rows_t) if n and ncols else flint.fmpq_mat(n, ncols) for rows_t in out]


def pe_matrices(basis, Z=2, sign=1, stats=None):
    """Exact (H, S) of pe.build_matrices(basis, Z, sign), by blocks."""
    Z = to_fmpq(Z)
    kets = [pe_ket(g, Z, sign) for g in basis]
    S, H = block_build([(None, f) for f in basis], lambda ka: kets, [None],
                       2 * max(f.a + f.b + f.c for f in basis) + 14, len(basis), 2, stats)
    return 2 * H, 2 * S


def de_matrices(basis, Z=2, stats=None):
    """Exact (H, S) of de.build_matrices(basis, Z), by blocks; basis = [(kind, Primitive)], kind 1 or 3."""
    Z = to_fmpq(Z)
    kinds = sorted({k for k, _ in basis})
    S, H = block_build(basis, lambda ka: [de_ket(kb, g, Z, ka) for kb, g in basis], kinds,
                       2 * max(f.a + f.b + f.c for _, f in basis) + 14, len(basis), 2, stats)
    return 2 * H, 2 * S


def _summed(parts, weight=None):
    """{(alpha, beta): (poly,)}: the [(monos, ket)] parts of a source, each times the weight, summed per ket exponent pair."""
    out = {}
    for monos, ket in parts:
        poly = mul(weight, monos) if weight is not None else monos
        key = (ket.alpha, ket.beta)
        out[key] = (lin((1, out[key][0]), (1, poly)),) if key in out else (poly,)
    return out


def source_matrix(channel, basis, p_basis, form, stats=None):
    """Exact he_2p_channels.source_matrix(channel, basis, p_basis, form), by blocks: B[n, f] = <channel function n | source
    of Phi_f> / pi^2, f over the P-state primitives (form 'vel' or 'len')."""
    import he_2p_channels as hc
    mp_ = max(hc._max_power(basis), hc._max_power(p_basis)) + 4
    max_index = 2 * mp_ + 14                         # po, pe and de Elements(mp_): the same tables
    m = len(p_basis)
    if channel == "S":
        cols = [_summed(hc.s_source(f, form)) for f in p_basis]
        (B,) = block_build([(None, g) for g in basis], lambda ka: cols, [None], max_index, m, 1, stats)
    elif channel == "Pe":
        cols = [_summed(hc.pe_source(f, form), pe.W) for f in p_basis]
        (B,) = block_build([(None, g) for g in basis], lambda ka: cols, [None], max_index, m, 1, stats)
    else:
        srcs = [hc.de_source(f, form) for f in p_basis]

        def de_cols(ka):
            out = []
            for src in srcs:
                parts = [(mul(de.CONTRACTIONS[(ka, c)], monos), ket) for c, ps in src.items() for monos, ket in ps]
                out.append(_summed(parts))
            return out
        (B,) = block_build(basis, de_cols, sorted({k for k, _ in basis}), max_index, m, 1, stats)
    return 2 * B


def model_bases(omega, steep=()):
    """he_2p_channels.chan_for on the pair (3/5, 2), partners 3/5 and 2 (run 40's and run 42's model trials)."""
    from fractions import Fraction
    import he_2p_channels as hc
    return hc.chan_for(omega, [(Fraction(3, 5), Fraction(2))], 0, steep=tuple(steep), others=("3/5", "2"))


def is_symmetric(M):
    n = M.nrows()
    return all(M[i, j] == M[j, i] for i in range(n) for j in range(i + 1, n))


def source_check(omega, steep):
    """Both source matrices (block and he_2p_channels.source_matrix), both forms, every channel, on chan_for's bases for
    a synthetic P basis on the pairs (3/5, 2) and (5/2, 5/2) (run 42's synthetic states; not helium's): equal, and timed."""
    from fractions import Fraction
    import he_2p_channels as hc
    sets = [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))]
    pb = hc.p_basis_of(omega, sets)
    chan = hc.chan_for(omega, sets, 0, steep=tuple(steep), others=("3/5", "2"))
    for L, basis in chan.items():
        for form in ("vel", "len"):
            t0 = time.time()
            B = source_matrix(L, basis, pb, form)
            tf = time.time() - t0
            t0 = time.time()
            B0 = hc.source_matrix(L, basis, pb, form)
            to = time.time() - t0
            print(f"sources, omega {omega}, steep {','.join(steep) if steep else '-'}, {L} {len(basis)} x {len(pb)}, {form}: "
                  f"by blocks {tf:.2f} s, he_2p_channels {to:.2f} s; equal entry by entry: {B == B0}", flush=True)


def same_rows(new, old):
    """The rows lines of two he_2p_prod_b outputs (basis limit and every k P_L2 printed by both), compared as strings: the
    matrices are exact, so the same trial on the new build must print the same digits and radii."""
    import re

    def lines(path):
        out = {}
        for line in open(path, encoding="utf-8"):
            m = re.match(r"\s+k =\s+(\d+): (k P_L2 = \[[^]]*\])", line)
            if m:
                out[m.group(1)] = m.group(2)
            elif "basis limit of k P_L2" in line:
                out["limit"] = line.strip()
        return out
    a, b = lines(new), lines(old)
    common = [k for k in b if k in a]
    print(f"rows of {os.path.basename(new)} against {os.path.basename(old)}: {len(common)} lines in both, identical: "
          f"{sum(a[k] == b[k] for k in common)}; differing: {[k for k in common if a[k] != b[k]]}", flush=True)
    return all(a[k] == b[k] for k in common) and len(common) == len(b)


def solve_timing(omega, steep, kname="1000", prec=384):
    """Run 40's model control state (the product a = 3/5, b = 2; not helium's) on chan_for's bases, one k: each channel's
    prec-bit solve of (H - (E - k) S) u = b by FLINT's default (certified balls), "lu" and "approx" (midpoints only, no
    error bounds), timed, and the channel's part of k P_L2, -k W_L d^T u / N, by each (as he_2p_prod_b.rows forms it)."""
    import mpmath as mp
    import he_2p_b2 as b2
    import he_2p_channels as hc
    import he_2p_dj as dj
    import he_2p_prod_b as pbm
    import he_pl2 as hp
    mp.mp.dps = hp.DPS
    pb, x = pbm.terms_state([("3/5", "2", "1")])
    N = b2.constants(pb, x)["N"]
    E = pbm.energy(pb, x)
    chan = model_bases(omega, steep)
    dj.set_state(pb, x)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[flint.arb(v)] for v in x])
        k = flint.arb(kname)
        tot = {}
        for L, basis in chan.items():
            t0 = time.time()
            H, S = hc.channel_matrices(L, basis)
            b = flint.arb_mat(hc.source_matrix(L, basis, pb, "vel")) * xa
            d = flint.arb_mat([[flint.arb(mp.nstr(v, hp.DPS + 5))] for v in dj.d_vector(L, basis)])
            M = flint.arb_mat(H) - (flint.arb(E) - k) * flint.arb_mat(S)
            tb = time.time() - t0
            parts = []
            for alg in (None, "lu", "approx"):
                t0 = time.time()
                try:
                    u = M.solve(b, algorithm=alg)
                except ZeroDivisionError:          # ball LU without preconditioning could not certify a pivot
                    parts.append(f"{alg or 'default'} {time.time() - t0:.1f} s: failed (a pivot's ball contains 0)")
                    tot[alg] = None
                    continue
                ts = time.time() - t0
                v = -k * hc.WEIGHTS[L] * (d.transpose() * u)[0, 0] / flint.arb(N)
                if tot.get(alg, 0) is not None:
                    tot[alg] = tot.get(alg, flint.arb(0)) + v
                parts.append(f"{alg or 'default'} {ts:.1f} s: {v.str(16)}")
            print(f"solves, omega {omega}, k = {kname}, {L} size {len(basis)} (matrices, sources and d in {tb:.1f} s): "
                  + "; ".join(parts), flush=True)
        print(f"solves, omega {omega}, k = {kname}: k P_L2 by default {tot[None].str(16)}, by lu "
              f"{tot['lu'].str(16) if tot['lu'] is not None else 'failed'}, by approx "
              f"{tot['approx'].mid().str(16, radius=False)}; approx minus default "
              f"{(tot['approx'].mid() - tot[None].mid()).str(3, radius=False)}", flush=True)
    finally:
        flint.ctx.prec = old


def main(argv):
    if argv[:1] == ["same"]:
        same_rows(argv[1], argv[2])
        return
    mode = argv[0] if argv[:1] in (["fast"], ["src"], ["solves"]) else "both"
    if mode != "both":
        argv = argv[1:]
    omega = int(argv[0])
    steep = tuple(argv[1].split(",")) if len(argv) > 1 and argv[1] != "-" else ()
    print(f"# python helium/checks/w3c/he_2p_fastmat.py {'' if mode == 'both' else mode + ' '}{' '.join(argv)}   (W3c run "
          f"43; model bases on (3/5, 2), partners 3/5 and 2; no helium number)", flush=True)
    if mode == "src":
        source_check(omega, steep)
        return
    if mode == "solves":
        solve_timing(omega, steep)
        return
    chan = model_bases(omega, steep)
    for L in ("Pe", "De"):
        basis = chan[L]
        st = {}
        t0 = time.time()
        H, S = pe_matrices(basis, 2, +1, st) if L == "Pe" else de_matrices(basis, 2, st)
        tf = time.time() - t0
        line = (f"omega {omega}, steep {','.join(steep) if steep else '-'}, {L} size {len(basis)}: by blocks {tf:.1f} s "
                f"({st['blocks']} blocks, {st['lookups']} table lookups, {st['tables']} tables); symmetric H, S: "
                f"{is_symmetric(H)}, {is_symmetric(S)}")
        if mode == "both":
            t0 = time.time()
            H0, S0 = pe.build_matrices(basis, 2, +1) if L == "Pe" else de.build_matrices(basis, 2)
            to = time.time() - t0
            line += f"; R3c's build {to:.1f} s (ratio {to / tf:.1f}); equal entry by entry: H {H == H0}, S {S == S0}"
        print(line, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
