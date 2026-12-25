"""W3c (blind checker), run 55: exact checks in ³Fᵒ and ³Dᵒ on model bases that hold steep functions with c <= 2 (the
power of r = r12) on rungs up to 2 560, for the jump of NOTES.md section 67 items 5 and 6. No helium state, no QED
number, no rule (NOTES.md section 68).

Section 67 found that rung 2 560's four steep functions with c = 2 make the subtracted form's k = 0 reading jump above
the direct one on a shared 2³P state, which a correct sigma cannot do while H - E S is positive (Cauchy-Schwarz for the
form of H - E). Run 55 broke the blind rule at its start (section 0), so it reads nothing on a shared 2³P state. It tests
the three ingredients of that bound on model bases built like he_2p_t0.t_chan's steep part (pairs (kappa, o), o in
(3/5, 2), total degree <= 2, the steep electron's a <= 1, c <= 2; the ladder std5 = 5, 10, 40, 160, 640, 2 560):

(C1) he_2p_sub's (S2) on those functions: <H F_n|F_l> by the sigma route (H on the bra, he_2p_odd.couplings) equals
     he_2p_odd.fast_matrices' exact H (H on the ket, block products), every entry, lam 1 and 0.
(C2) (S3) row by row on the non-interacting 1s2p state Phi0 (lam 0, E0 = -Z^2/2 - Z^2/8): X = -(1/2)(H0 - E0) L with
     L = Q2 Phi0 = sum_m c_m F_m in the basis (he_2p_sub.check_s3), so for every basis function F_n
         route A: sigma_n = E0 b_n - <H0 F_n|X>         (he_2p_sub.sigma_matrix: the T+ tables, the closed forms)
         route B: sigma_n = (1/2) <(H0 - E0) F_n|(H0 - E0) L>   (the couplings on both sides).
     Route B pairs two H-acted regular functions, so its singular integrals (r1^-2 by exchange, r2^-2) come from other
     monomials and exponent pairs than route A's. (S3) of run 54 tested only c^T sigma, which sees the rows of L's
     functions; this tests every row, the steep ones included.
(C3) H - E S is positive definite on those bases (an LDL^T in arb with every pivot certainly > 0), lam 1 and 0, at
     E = -2.126 (below the lam = 0 bottom of ³Fᵒ, -Z^2(1/2 + 1/32) = -2.125, 1s4f, and so below the lam = 1 one, since
     1/r12 > 0) and at E = -2.1332 (near the 2³P level): the premise of the bound. Only pass or fail is printed.
(C4), (C5) what the rounding that run 55 fixed in he_2p_sub (`2 * sg` at mpmath's default 53 bits) does: the k = 0 form
     sigma^T (H - E S)^-1 sigma and A3_N's form sigma^T S^-1 sigma with sigma full and rounded, without and with the top
     rung's c = 2 functions, on 1s2p (C4) and on an interacting model P state with lam 1 (C5). Model numbers only.

(C2) also in ³Pᵒ (c2_po; option c2po), on po_check_s3's basis with t_chan's ³Pᵒ steep functions (c <= 1).

Run from this folder: python he_2p_sub_c2.py [c1|c2|c3|c4|c5|c2po ...]   (output in he_2p_sub_c2_output.txt)
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402

import derive_odd_channels as dc  # noqa: E402
import he_2p_odd as odd  # noqa: E402
import he_2p_sub as sub  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pe import lin, mono  # noqa: E402
from solver import Primitive  # noqa: E402

Q = flint.fmpq
STD5 = ("5", "10", "40", "160", "640", "2560")
OTHERS = ("3/5", "2")


def steep_part(channel, rungs, max_c=2, top=2, others=OTHERS):
    """Steep functions as he_2p_t0.t_chan makes them (steep electron first, a <= 1, c <= max_c), on these rungs."""
    out = []
    for kap in rungs:
        for o in others:
            out += [(k, f) for k, f in odd.odd_set(channel, top, kap, o) if f.a <= 1 and f.c <= max_c]
    return out


def small_1s2p_basis(channel, Z=2):
    """he_2p_sub.check_s3's basis: omega 1 on (Z/2, Z), (Z, Z/2) and (3/5, 2); it holds L = Q2 Phi0."""
    Z = to_fmpq(Z)
    return (odd.odd_set(channel, 1, Z / 2, Z) + odd.odd_set(channel, 1, Z, Z / 2)
            + odd.odd_set(channel, 1, "3/5", "2"))


def _swap(mons):
    return {(j, i, k): v for (i, j, k), v in mons.items()}


def h_minus_e_first_half(channel, kn, phi, Z, lam, E):
    """The first half of (H - E) F_n as a bra [(kind c, monomials, Primitive)]."""
    bra = sub.bra_basis(channel, kn, phi, Z, lam, True)
    return bra + [(kn, lin((-to_fmpq(E), mono(phi.a, phi.b, phi.c))), phi)]


def h_minus_e_ket(channel, terms, Z, lam, E):
    """The whole function (H - E) sum_m c_m F_m as a ket {kind: [(monomials, Primitive)]}: each first-half term
    (c, monomials, phi) and its exchange image (PARTNER[c], -s * monomials with r1 <-> r2, phi swapped), as
    he_2p_sub.ket_basis and he_2p_odd.tplus_source build theirs."""
    sx = dc.EXCHANGE_SIGN[channel]
    ket = {}
    for cm, (km, phi) in terms:
        g = phi.swapped()
        for c, mons, _ in h_minus_e_first_half(channel, km, phi, Z, lam, E):
            ket.setdefault(c, []).append((lin((cm, mons)), phi))
            ket.setdefault(dc.PARTNER[channel][c], []).append((lin((-sx * cm, _swap(mons))), g))
    return ket


# ------------------------------------------------------------------------------------------------------------------

def c1(channel, rungs=("640", "2560"), lam_values=(1, 0), verbose=True):
    """(C1): (S2) on odd.model_basis(omega 1) plus the steep functions with c <= 2 on these rungs."""
    basis = odd.model_basis(channel, omega=1) + steep_part(channel, rungs)
    out = {}
    for lam in lam_values:
        t = time.time()
        ok, _ = sub.check_s2(channel, basis, lam=lam)
        out[lam] = ok
        if verbose:
            print(f"(C1) {channel}: (S2) on {len(basis)} functions (model basis omega 1 + steep c <= 2 on rungs "
                  f"{', '.join(rungs)}), lam {lam}: exact equality {ok} ({time.time() - t:.1f} s)", flush=True)
    return out


def c2(channel, rungs=STD5, max_c=2, Z=2, prec=384, verbose=True):
    """(C2): sigma by routes A and B on the 1s2p basis plus the steep functions; returns the largest
    |A - B| / max(1, |A|) over the rows, per group of rows, and the singular patterns met."""
    Z = to_fmpq(Z)
    small = small_1s2p_basis(channel, Z)
    basis = small + steep_part(channel, rungs, max_c)
    f0 = Primitive(0, 0, 0, Z / 2, Z)
    E0 = -Z * Z / 2 - Z * Z / 8
    t = time.time()
    _, S_small = odd.fast_matrices(channel, small, Z, lam=0)
    l_small = odd.source_matrix(channel, small, [f0], "len")
    c = S_small.solve(l_small)
    terms = [(c[m, 0], small[m]) for m in range(len(small)) if c[m, 0] != 0]
    integ = sub.Integrator()
    sigA, nsA = sub.sigma_matrix(channel, basis, [f0], E0, Z, 0, integ, prec)
    tA = time.time() - t
    ket = h_minus_e_ket(channel, terms, Z, 0, E0)
    integB = sub.Integrator()
    rows, nsB = [], 0
    for kn, phi in basis:
        ex, sg, ns = integB.integrate(sub.pair_terms(channel, h_minus_e_first_half(channel, kn, phi, Z, 0, E0), ket))
        rows.append((ex, sg))
        nsB += ns
    tB = time.time() - t - tA
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        worst = {}
        for n, (kn, phi) in enumerate(basis):
            a = sigA[n, 0]
            b = sub._arb(*rows[n])
            d = abs(a - b) / max(flint.arb(1), abs(a))
            grp = "small" if n < len(small) else f"kappa {phi.alpha}, c {phi.c}"
            if grp not in worst or d.upper() > worst[grp][0].upper():
                worst[grp] = (d, n, a)
        exact_rows = sum(1 for n in range(len(basis)) if rows[n][1] == 0)
        res = dict(n=len(basis), n_small=len(small), n_L=len(terms), worst=worst, nsA=nsA, nsB=nsB,
                   patA=dict(integ.patterns), patB=dict(integB.patterns), exact_rows=exact_rows, tA=tA, tB=tB)
    finally:
        flint.ctx.prec = old
    if verbose:
        print(f"(C2) {channel}: 1s2p (lam 0, E0 = {E0}), {res['n']} functions ({res['n_small']} of check_s3's basis, "
              f"L on {res['n_L']} of them; steep c <= {max_c} on rungs {', '.join(rungs)}); route A {tA:.1f} s, "
              f"{nsA} singular monomials {res['patA']}; route B {tB:.1f} s, {nsB} singular monomials {res['patB']}",
              flush=True)
        for grp, (d, n, a) in worst.items():
            print(f"  {grp}: largest |A - B|/max(1, |A|) = {d.str(3)} (row {n}, sigma_A = {a.str(12)})", flush=True)
    return res


def ldl_pivots_positive(M):
    """Every pivot of an LDL^T of the symmetric arb_mat M is certainly > 0 (then M is positive definite); returns
    (True or the index of the first pivot not certainly > 0, the smallest pivot's midpoint)."""
    n = M.nrows()
    A = [[M[i, j] for j in range(n)] for i in range(n)]
    d = []
    Lm = [[None] * n for _ in range(n)]
    for j in range(n):
        s = A[j][j]
        for k in range(j):
            s -= Lm[j][k] * Lm[j][k] * d[k]
        if not s > 0:
            return j, s
        d.append(s)
        for i in range(j + 1, n):
            t = A[i][j]
            for k in range(j):
                t -= Lm[i][k] * Lm[j][k] * d[k]
            Lm[i][j] = t / s
    return True, min(d, key=lambda v: v.mid())


def c3(channel, rungs=STD5, max_c=2, energies=(Q(-2126, 1000), Q(-21332, 10000)), lam_values=(1, 0), prec=640,
       verbose=True):
    """(C3): H - E S positive definite on the 1s2p basis of (C2) and on odd.model_basis(omega 1), each with the steep
    functions; pass or fail only."""
    out = {}
    for name, base in (("check_s3's basis", small_1s2p_basis(channel)), ("model basis", odd.model_basis(channel, omega=1))):
        basis = base + steep_part(channel, rungs, max_c)
        for lam in lam_values:
            t = time.time()
            H, S = odd.fast_matrices(channel, basis, 2, lam)
            old = flint.ctx.prec
            flint.ctx.prec = prec
            try:
                Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
                for E in energies:
                    ok, _ = ldl_pivots_positive(Ha - flint.arb(E) * Sa)
                    out[(name, lam, str(E))] = ok is True
                    if verbose:
                        print(f"(C3) {channel}, {name} + steep c <= {max_c} on {', '.join(rungs)} ({len(basis)} "
                              f"functions), lam {lam}, E = {float(E.p) / float(E.q)}: H - E S positive definite "
                              f"{ok is True}" + ("" if ok is True else f" (pivot {ok} not certainly > 0)")
                              + f" ({time.time() - t:.1f} s)", flush=True)
            finally:
                flint.ctx.prec = old
    return out


def c4(channel, rungs=STD5, max_c=2, Z=2, prec=384, verbose=True):
    """(C4) the run-54 rounding on the 1s2p model (lam 0; model numbers, not helium ones): with sigma as he_2p_sub now
    makes it (full) and with its singular parts rounded to 53 bits (what `2 * sg` outside mp.workdps did before run 55),
    sigma_I^T (H0 - E0 S)_II^-1 sigma_I (the k = 0 reading's form, which cannot exceed <X|(H0 - E0)|X>) and
    sigma_I^T S_II^-1 sigma_I (A3_N's form, which cannot exceed ||(E0 - H0) X||^2), on the basis I without the top
    rung's c = 2 functions and on the whole basis."""
    import mpmath as mp
    Z = to_fmpq(Z)
    small = small_1s2p_basis(channel, Z)
    basis = small + steep_part(channel, rungs, max_c)
    f0 = Primitive(0, 0, 0, Z / 2, Z)
    E0 = -Z * Z / 2 - Z * Z / 8
    t = time.time()
    H0, S = odd.fast_matrices(channel, basis, Z, lam=0)
    Bv = odd.source_matrix(channel, basis, [f0], "vel")
    parts = sub.h_source_parts(channel, basis, [odd.tplus_source(channel, f0, "vel")], Z, 0, True, sub.Integrator())
    top = to_fmpq(rungs[-1])
    keep = [n for n, (k, f) in enumerate(basis) if not (f.alpha == top and f.c == 2)]
    out = {}
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Ha, Sa = flint.arb_mat(H0), flint.arb_mat(S)
        M = Ha - flint.arb(E0) * Sa
        for variant in ("full", "53-bit"):
            if variant == "full":
                pv = parts
            else:
                pv = []
                for row in parts:
                    with mp.workdps(15):
                        pv.append([(ex, +sg, ns) for ex, sg, ns in row])
            sig = flint.arb(E0) * flint.arb_mat(Bv) - sub.arb_matrix(pv, prec)
            for name, idx in (("without the top rung's c = 2", keep), ("whole basis", list(range(len(basis))))):
                s = flint.arb_mat([[sig[i, 0]] for i in idx])
                Mi = flint.arb_mat([[M[i, j] for j in idx] for i in idx])
                Si = flint.arb_mat([[Sa[i, j] for j in idx] for i in idx])
                try:
                    k0 = (s.transpose() * Mi.solve(s))[0, 0]
                    a3 = (s.transpose() * Si.solve(s))[0, 0]
                except ZeroDivisionError:
                    k0 = a3 = None
                out[(variant, name)] = (len(idx), k0, a3)
                if verbose:
                    print(f"(C4) {channel}, 1s2p + steep c <= {max_c} on {', '.join(rungs)}, sigma {variant}, {name} "
                          f"({len(idx)} functions): sigma^T (H0 - E0 S)^-1 sigma = "
                          f"{k0.str(15) if k0 is not None else 'arb solve failed'}, sigma^T S^-1 sigma = "
                          f"{a3.str(15) if a3 is not None else 'arb solve failed'} ({time.time() - t:.1f} s)", flush=True)
    finally:
        flint.ctx.prec = old
    return out


def po_steep_part(rungs, max_c=1, top=2, others=OTHERS):
    """³Pᵒ steep functions as he_2p_t0.t_chan makes them: (kappa, o) with a <= 1, c <= max_c, and (o, kappa) with b <= 1."""
    import po
    out = []
    for kap in rungs:
        for o in others:
            out += po.po_set(top, kap, o, max_a=1, max_c=max_c)
            out += [f for f in po.po_set(top, o, kap, max_c=max_c) if f.b <= 1]
    return out


def po_h_minus_e_first_half(phi, Z, lam, E):
    """(a - E phi, b): the first half x1 (a - E phi) + x2 b of (H - E) F on the po basis (he_2p_sub.po_bra)."""
    a, b = sub.po_bra(phi, Z, lam, True)
    return lin((1, a), (-to_fmpq(E), mono(phi.a, phi.b, phi.c))), b


def po_h_minus_e_ket(terms, Z, lam, E):
    """The whole function (H - E) sum_m c_m F_m on the po basis as a ket {1: [...], 2: [...]} (x1 and x2 parts): the
    first half x1 a + x2 b and its exchange image -(x2 a~ + x1 b~), ~ = r1 <-> r2 with phi swapped (he_2p_sub.po_ket_basis
    for F itself)."""
    ket = {1: [], 2: []}
    for cm, phi in terms:
        g = phi.swapped()
        a, b = po_h_minus_e_first_half(phi, Z, lam, E)
        ket[1] += [(lin((cm, a)), phi), (lin((-cm, _swap(b))), g)]
        ket[2] += [(lin((cm, b)), phi), (lin((-cm, _swap(a))), g)]
    return ket


def c2_po(rungs=STD5, max_c=1, Z=2, omega=2, prec=384, verbose=True):
    """(C2) in ³Pᵒ on he_2p_sub.po_check_s3's basis plus t_chan's ³Pᵒ steep functions: sigma by route A
    (po_sigma_matrix) against route B, (1/2) <(H0 - E0) F_n|(H0 - E0) L>, every row."""
    import po
    Z = to_fmpq(Z)
    small = po.po_set(omega, Z / 2, Z) + po.po_set(omega, Z, Z / 2) + po.po_set(omega, "3/5", "2")
    basis = small + po_steep_part(rungs, max_c)
    f0 = Primitive(0, 0, 0, Z / 2, Z)
    E0 = -Z * Z / 2 - Z * Z / 8
    t = time.time()
    _, S_small = po.build_matrices(small, Z, sign=-1, lam=0)
    c = S_small.solve(odd.po_source_vector(small, f0, "len"))
    terms = [(c[m, 0], small[m]) for m in range(len(small)) if c[m, 0] != 0]
    integ = sub.Integrator()
    sigA, nsA = sub.po_sigma_matrix(basis, [f0], E0, Z, 0, integ, prec)
    tA = time.time() - t
    ket = po_h_minus_e_ket(terms, Z, 0, E0)
    integB = sub.Integrator()
    rows, nsB = [], 0
    for phi in basis:
        ex, sg, ns = integB.integrate(sub.po_pair_terms(po_h_minus_e_first_half(phi, Z, 0, E0), phi, ket))
        rows.append((ex, sg))
        nsB += ns
    tB = time.time() - t - tA
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        worst = {}
        for n, phi in enumerate(basis):
            a = sigA[n, 0]
            d = abs(a - sub._arb(*rows[n])) / max(flint.arb(1), abs(a))
            grp = "small" if n < len(small) else f"steep ({phi.alpha}, {phi.beta}), c {phi.c}"
            if grp not in worst or d.upper() > worst[grp][0].upper():
                worst[grp] = (d, n, a)
        res = dict(n=len(basis), n_small=len(small), n_L=len(terms), worst=worst, nsA=nsA, nsB=nsB,
                   patA=dict(integ.patterns), patB=dict(integB.patterns), tA=tA, tB=tB)
    finally:
        flint.ctx.prec = old
    if verbose:
        print(f"(C2) Po: 1s2p (lam 0, E0 = {E0}), {res['n']} functions ({res['n_small']} of po_check_s3's basis, L on "
              f"{res['n_L']} of them; t_chan's steep functions, c <= {max_c}, on rungs {', '.join(rungs)}); route A "
              f"{tA:.1f} s, {nsA} singular monomials {res['patA']}; route B {tB:.1f} s, {nsB} singular monomials "
              f"{res['patB']}", flush=True)
        for grp, (d, n, a) in worst.items():
            print(f"  {grp}: largest |A - B|/max(1, |A|) = {d.str(3)} (row {n}, sigma_A = {a.str(12)})", flush=True)
    return res


MODEL_PAIRS = (("1", "2"), ("2", "1"), ("3/5", "2"), ("2", "3/5"), ("1", "3/2"), ("3/2", "1"))


def c5(channel, omega=3, rungs=STD5, max_c=2, E=Q(-21332, 10000), prec=384, verbose=True):
    """(C5) the same comparison as (C4) on a model with lam = 1: the model P state of he_2p_sub.model_p_basis (every
    coefficient 1; not a helium state), E = -2.1332 (below the ³Fᵒ and ³Dᵒ spectra, (C3)), and a model channel basis,
    odd_set at omega on six generic exponent pairs (MODEL_PAIRS, not a shared state's) plus the steep functions. Here X
    carries r^-1 factors from the model state's c = 1 primitives, so sigma meets the r^-2 closed form too."""
    import mpmath as mp
    pb = sub.model_p_basis()
    basis = []
    for al, be in MODEL_PAIRS:
        basis += odd.odd_set(channel, omega, al, be)
    basis += steep_part(channel, rungs, max_c)
    t = time.time()
    H, S = odd.fast_matrices(channel, basis, 2, 1)
    Bv = odd.source_matrix(channel, basis, pb, "vel")
    integ = sub.Integrator()
    parts = sub.h_source_parts(channel, basis, [odd.tplus_source(channel, f, "vel") for f in pb], 2, 1, True, integ)
    top = to_fmpq(rungs[-1])
    keep = [n for n, (k, f) in enumerate(basis) if not (f.alpha == top and f.c == 2)]
    out = {}
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
        M = Ha - flint.arb(E) * Sa
        xa = flint.arb_mat([[1] for _ in pb])
        for variant in ("full", "53-bit"):
            if variant == "full":
                pv = parts
            else:
                pv = []
                for row in parts:
                    with mp.workdps(15):
                        pv.append([(ex, +sg, ns) for ex, sg, ns in row])
            sig = (flint.arb(E) * flint.arb_mat(Bv) - sub.arb_matrix(pv, prec)) * xa
            for name, idx in (("without the top rung's c = 2", keep), ("whole basis", list(range(len(basis))))):
                s = flint.arb_mat([[sig[i, 0]] for i in idx])
                Mi = flint.arb_mat([[M[i, j] for j in idx] for i in idx])
                Si = flint.arb_mat([[Sa[i, j] for j in idx] for i in idx])
                try:
                    k0 = (s.transpose() * Mi.solve(s))[0, 0]
                    a3 = (s.transpose() * Si.solve(s))[0, 0]
                except ZeroDivisionError:
                    k0 = a3 = None
                out[(variant, name)] = (len(idx), k0, a3)
                if verbose:
                    print(f"(C5) {channel}, model P state ({len(pb)} primitives), lam 1, E = -2.1332, odd_set omega "
                          f"{omega} on {len(MODEL_PAIRS)} pairs + steep c <= {max_c} on {', '.join(rungs)}, sigma "
                          f"{variant}, {name} ({len(idx)} functions): sigma^T (H - E S)^-1 sigma = "
                          f"{k0.str(15) if k0 is not None else 'arb solve failed'}, sigma^T S^-1 sigma = "
                          f"{a3.str(15) if a3 is not None else 'arb solve failed'} ({time.time() - t:.1f} s); "
                          f"singular patterns {dict(integ.patterns)}", flush=True)
    finally:
        flint.ctx.prec = old
    return out


def main(argv):
    what = argv or ["c1", "c2", "c3", "c4", "c5", "c2po"]
    if "c2po" in what:
        c2_po()
    for ch in ("Fo", "Do"):
        if "c1" in what:
            c1(ch)
        if "c2" in what:
            c2(ch)
        if "c3" in what:
            c3(ch)
        if "c4" in what:
            c4(ch)
        if "c5" in what:
            c5(ch)


if __name__ == "__main__":
    main(sys.argv[1:])
