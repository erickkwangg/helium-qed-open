"""W3c run 17: the subtracted form of P_L3(k) for helium 2³S (blind; NOTES.md section 27). Pointwise only: no integral
over k and no value of E_L3 is formed here. Every number printed is an estimate on a finite basis, except the code
checks, which compare two routes to the same exact quantity.

With A = E - H, X = T+ psi / (-i), Y = W+ psi / (-i), v = P psi / (-i) and N = <psi|psi> (he_pl3.py), the exact split
G = (A - k)^-1 = -1/k - A/k^2 + A G A / k^2 gives, for any k > 0,

    P_L3(k) = G3 k + F3 + R(k)/10,
    G3 = -(3 ||X||^2 - 2 <Y|v>) / (10 N),     F3 = -(3 <X|A|X> - 2 <Y|A|v>) / (10 N),
    R(k) = [3 <A X| G |A X> - 2 <A Y| G |A v>] / N.

E_L3 subtracts G3 k^2 + F3 k from k P_L3 exactly (YPP18 `eqL3`), so its k integral needs only k R(k)/10 and the large-k
constants of that remainder (A3, B3, C3, D3): G3 and F3 drop out. On the bases of he_pl3.py, with the source vectors

    sigma_k = <F_k| A |X> = E tau_k - <H F_k|X>        (³Dᵉ, R3c's de.py basis),
    eta_m   = <F_m| A |Y> = E omega_m - <H F_m|Y>,     zeta_m = <F_m| A |v> = E b_m - <H F_m|v>     (³Pᵒ, po.py),

    R_N(k) = -[3 sigma^T (H_D - (E - k) S_D)^-1 sigma - 2 eta^T (H_P - (E - k) S_P)^-1 zeta] / N.

H acts on the basis function, which is regular: by de.py, H(P[t_b] g) = sum_c P[t_c] K_bc g, and by po.py,
H(x1 g) = x1 (K0 g - g_1/r1 - g_r/r) + x2 g_r/r. So <H F|X> is a sum of integrals of the kind he_pl2 already does
(the psi side carries 1/r1 and 1/r, the basis side at most 1/r1 and 1/r; every product is integrable term by term,
r^-2 at worst, which he_pl2's r2_exact does exactly).

Checks built in (`check`): (1) with H replaced by the identity the same code gives tau, omega and b of he_pl3.py;
(2) with X, Y or v replaced by a basis function F_l, <H F_k|F_l> equals the exact rational H_D[k, l] or H_P[k, l] of
de.py and po.py (a second route to the same matrix element, through he_pl2's integrals); (3) at every k the plateau
P_N(k) - G3 k - R_N(k)/10 (P_N the direct form of he_pl3.py, G3 psi's exact value) estimates psi's own F3, and at k = 0
it is -R_N(0)/10, whose T part is a lower bound on psi's (the basis value of <f|(H - E)^-1|f> for f = (H - E) X, with
H - E > 0 on ³Dᵉ, is variational from below).

Run:  python helium/checks/w3c/he_pl3_sub.py check OMEGA_D OMEGA_P OMEGA_PSI
      python helium/checks/w3c/he_pl3_sub.py a3 OMEGA_PSI...      (the simple terms of appendix C's printed A3 on psi)
      python helium/checks/w3c/he_pl3_sub.py OMEGA_D OMEGA_P OMEGA_PSI [LADDER|none [WORKERS]]
      (main takes the r2^-2 integrals in closed form, `use_exact_rm2`, which makes the steep ladder's source vectors
      take seconds instead of hours; the rows without the ladder in he_pl3_sub_output.txt for omega 4 to 6 were made
      before that, with the quadrature, which agrees to far more digits than are printed. With WORKERS > 1 the other
      non-standard integrals are computed in parallel and cached in he_pl2_ladder's file, W3C_QCACHE; run 17 used
      WORKERS 1 throughout.)
"""
import math
import os
import sys
import time
from fractions import Fraction
from functools import lru_cache

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_pl3 as h3  # noqa: E402
hp, de, po = h3.hp, h3.de, h3.po
from pe import lin, mono, mul  # noqa: E402

Q = flint.fmpq
Z = 2
R1SQ, R2SQ, DOT = h3.R1SQ, h3.R2SQ, h3.DOT


# --- the r2^-2 integrals in closed form (run 17) ---------------------------------------------------------------------
# With H acting on a steep basis function, every non-standard integral the source vectors need has j = -2 (3 010 of
# 3 010 on omega 1 + the dense ladder), and he_pl2's 80-digit quadrature took about 1.2 s each, hours for a ladder basis.
# In Hylleraas coordinates I_0(i, -2, k) / pi^2 = 8 Int dr1 dr2 r1^(i+1) r2^-1 e^(-A r1 - B r2) F, with
# F = [(r1 + r2)^n - |r1 - r2|^n] / n and n = k + 2 (the r integral done). Split at r2 = r1: for r2 < r1, F / r2 is a
# polynomial; for r2 > r1, F = (2/n) sum_{m odd} C(n, m) r1^m r2^(n - m), so F / r2 has r2^-1 only when m = n. With
# T2(p, q) = Int dr1 r1^p e^(-A r1) Int_{r1}^inf dr2 r2^q e^(-B r2): for q >= 0 a finite sum, and
# T2(p, -1) = p!/A^(p+1) [ln(1 + A/B) - sum_{m=1..p} y^m / m] = p!/A^(p+1) sum_{m > p} y^m / m, y = A/(A + B)
# (the second form when y < 1/2, which avoids the cancellation). The r2 < r1 part is the full product of Gamma
# integrals minus T2. Worked at 200 digits; it agrees with the quadrature to 5e-63 or better (tests).

def _t2(p, q, A, B):
    if q >= 0:
        return mp.fsum(mp.mpf(math.factorial(q)) / math.factorial(l) / B ** (q - l + 1)
                       * math.factorial(p + l) / (A + B) ** (p + l + 1) for l in range(q + 1))
    y = A / (A + B)
    if y < mp.mpf(1) / 2:
        br = mp.nsum(lambda m: y ** m / m, [p + 1, mp.inf])
    else:
        br = mp.log(1 + A / B) - mp.fsum(y ** m / m for m in range(1, p + 1))
    return mp.mpf(math.factorial(p)) / A ** (p + 1) * br


def rm2_exact(i, k, A, B, dps=200):
    """I_0(i, -2, k) / pi^2 for i >= -1, k >= -1 (A, B strings 'p/q', as he_pl2.quad_I)."""
    with mp.workdps(dps):
        A = mp.mpf(Fraction(A).numerator) / Fraction(A).denominator
        B = mp.mpf(Fraction(B).numerator) / Fraction(B).denominator
        n = k + 2
        tot = mp.mpf(0)
        for m in range(1, n + 1, 2):
            c = mp.mpf(2 * math.comb(n, m)) / n
            p1, q1 = i + 1 + n - m, m - 1                      # r2 < r1
            full = mp.mpf(math.factorial(p1) * math.factorial(q1)) / (A ** (p1 + 1) * B ** (q1 + 1))
            tot += c * (full - _t2(p1, q1, A, B))
            tot += c * _t2(i + 1 + m, n - m - 1, A, B)          # r2 > r1
        return +(8 * tot)


_REAL_QUAD = hp.quad_I


@lru_cache(maxsize=None)
def quad_exact_first(i, j, k, e, A, B):
    """he_pl2.quad_I with the r2^-2 (and, by exchange, r1^-2) cases in closed form."""
    if e == 0 and k >= -1:
        if j == -2 and i >= -1:
            return rm2_exact(i, k, A, B)
        if i == -2 and j >= -1:
            return rm2_exact(j, k, B, A)
    return _REAL_QUAD(i, j, k, e, A, B)


def use_exact_rm2():
    hp.quad_I = quad_exact_first
    hp.integral.cache_clear()
    hp.contracted.cache_clear()


def _fn(prim, monos):
    return {(prim.alpha, prim.beta): {k: v for k, v in monos.items() if v != 0}}


def d_vectors(dbasis, ch, act=True):
    """<H F_k|X> / pi^2 (act) or <F_k|X> / pi^2 (not act) on R3c's ³Dᵉ basis, X = sum_c P[t_c] h_c (ch's h1, h2, h3)."""
    for c in (1, 2, 3):
        hp.register(f"x{c}", hp.clean(ch[f"h{c}"]))
    out = []
    for kind, prim in dbasis:
        terms = [((kind, c), mon) for (b, c), mon in de.couplings(prim, Z).items() if b == kind] if act else \
            [((kind, kind), mono(prim.a, prim.b, prim.c))]
        tot = mp.mpf(0)
        for (_, c), mon in terms:
            f = _fn(prim, mon)
            for a in (1, 2, 3):
                if hp.PSI_FN[f"x{a}"]:
                    tot += hp.fast_integral(f, f"x{a}", extra=de.CONTRACTIONS[(c, a)])
        out.append(2 * tot)
    return out


def p_vectors(pbasis, A, B, act=True, tag="y"):
    """<H F_m|x1 A + x2 B> / pi^2 (act) or <F_m|x1 A + x2 B> / pi^2 on R3c's ³Pᵒ basis (F_m = x1 phi_m - x2 phi~_m)."""
    hp.register(tag + "A", hp.clean(A))
    hp.register(tag + "B", hp.clean(B))
    out = []
    for prim in pbasis:
        if act:
            K0, f, f1, f2, fr = po.k0_action(prim, Z, 1)
            fr_r = mul(fr, mono(0, 0, -1))
            al = lin((1, K0), (-1, mul(f1, mono(-1, 0, 0))), (-1, fr_r))
            be = fr_r
        else:
            al, be = mono(prim.a, prim.b, prim.c), {}
        tot = mp.mpf(0)
        for mons, wA, wB in ((al, R1SQ, DOT), (be, DOT, R2SQ)):
            if not mons:
                continue
            f = _fn(prim, mons)
            if hp.PSI_FN[tag + "A"]:
                tot += hp.fast_integral(f, tag + "A", extra=wA)
            if hp.PSI_FN[tag + "B"]:
                tot += hp.fast_integral(f, tag + "B", extra=wB)
        out.append(2 * tot)
    return out


def source_vectors(s):
    """sigma, eta, zeta (lists of mpf, / pi^2) for a he_pl3.PL3 object s."""
    E = s.E
    tau = d_vectors(s.dbasis, s.ch, act=False)
    htau = d_vectors(s.dbasis, s.ch, act=True)
    om = p_vectors(s.pbasis, s.ch["AW"], s.ch["BW"], act=False, tag="y")
    hom = p_vectors(s.pbasis, s.ch["AW"], s.ch["BW"], act=True, tag="y")
    bb = p_vectors(s.pbasis, s.ch["u"], s.ch["w"], act=False, tag="v")
    hb = p_vectors(s.pbasis, s.ch["u"], s.ch["w"], act=True, tag="v")
    sigma = [E * t - h for t, h in zip(tau, htau)]
    eta = [E * t - h for t, h in zip(om, hom)]
    zeta = [E * t - h for t, h in zip(bb, hb)]
    return {"tau": tau, "omega": om, "b": bb, "sigma": sigma, "eta": eta, "zeta": zeta}


class Sub:
    """R_N(k) and the plateau on a he_pl3.PL3 basis."""

    def __init__(self, s, workers=1):
        self.s = s
        t0 = time.time()
        if workers > 1:           # collect the non-standard integrals, compute them in parallel into he_pl2_ladder's
            import he_x1r1        # cache file (W3C_QCACHE), then read them from it (he_x1r1.fill_quad)
            self.nquad = he_x1r1.fill_quad(lambda: source_vectors(s), workers)
        self.v = source_vectors(s)
        self.seconds = round(time.time() - t0, 1)
        self.sig = flint.arb_mat([[h3._arb(x)] for x in self.v["sigma"]])
        self.eta = flint.arb_mat([[h3._arb(x)] for x in self.v["eta"]])
        self.zeta = flint.arb_mat([[h3._arb(x)] for x in self.v["zeta"]])

    def R_parts(self, k):
        """(T part, W part) of R_N(k): -3 sigma^T M_D^-1 sigma / N and +2 eta^T M_P^-1 zeta / N."""
        s, k = self.s, flint.arb(k)
        MD = s.HD - (s.Ea - k) * s.SD
        MP = s.HP - (s.Ea - k) * s.SP
        t = -3 * (self.sig.transpose() * MD.solve(self.sig))[0, 0] / s.norma
        w = 2 * (self.eta.transpose() * MP.solve(self.zeta))[0, 0] / s.norma
        return t, w

    def R(self, k):
        t, w = self.R_parts(k)
        return t + w

    def A3_N(self):
        """-(3 sigma^T S^-1 sigma - 2 eta^T S^-1 zeta) / (10 N): the basis's lim k R_N(k)/10."""
        s = self.s
        t = (self.sig.transpose() * s.SD.solve(self.sig))[0, 0]
        w = (self.eta.transpose() * s.SP.solve(self.zeta))[0, 0]
        return -(3 * t - 2 * w) / (10 * s.norma), -3 * t / (10 * s.norma), 2 * w / (10 * s.norma)


def check(omega_d, omega_p, omega_psi):
    """Checks (1) and (2) of the docstring on small bases; prints the largest relative differences."""
    mp.mp.dps = hp.DPS
    s = h3.PL3(omega_psi, omega_d, omega_p)
    tau0 = h3.tau_vector(s.dbasis, s.ch)
    om0 = h3.omega_vector(s.pbasis, s.ch)
    b0 = po.b_vector(s.pbasis, s.basis_psi, s.x)
    v = source_vectors(s)

    def rel(a, b):
        return max(abs(mp.mpf(x) - mp.mpf(y)) / max(abs(mp.mpf(y)), mp.mpf(10) ** -30) for x, y in zip(a, b))
    print(f"check (1), identity in place of H: tau {mp.nstr(rel(v['tau'], tau0), 3)}  omega {mp.nstr(rel(v['omega'], om0), 3)}"
          f"  b {mp.nstr(rel(v['b'], [hp._mpf(x) for x in b0]), 3)}")
    worst_d, worst_p = check_h(s.dbasis, s.pbasis)
    return v, worst_d, worst_p


def check_h(dbasis, pbasis):
    """Check (2): <H F_k|F_l> through d_vectors / p_vectors (F_l in the place of X, Y or v) against de.py's and po.py's
    exact H; returns the largest |difference| / max(|H_kl|, 1) on each basis."""
    mp.mp.dps = hp.DPS
    HD, _ = de.build_matrices(dbasis, 2)
    HP, _ = po.build_matrices(pbasis, 2, sign=-1, lam=1)
    worst_d = mp.mpf(0)
    for l, (kind, prim) in enumerate(dbasis):
        phi, phit = hp.prim_fn(prim), hp.prim_fn(prim.swapped())
        if kind == 1:
            ch = {"h1": phi, "h2": hp.fscale(phit, -1), "h3": {}}
        else:
            ch = {"h1": {}, "h2": {}, "h3": hp.fadd(phi, phit, -1)}
        col = d_vectors(dbasis, ch, act=True)
        for kk in range(len(dbasis)):
            ex = hp._mpf(HD[kk, l])
            worst_d = max(worst_d, abs(col[kk] - ex) / max(abs(ex), 1))
    worst_p = mp.mpf(0)
    for l, prim in enumerate(pbasis):
        col = p_vectors(pbasis, hp.prim_fn(prim), hp.fscale(hp.prim_fn(prim.swapped()), -1), act=True, tag="c")
        for kk in range(len(pbasis)):
            ex = hp._mpf(HP[kk, l])
            worst_p = max(worst_p, abs(col[kk] - ex) / max(abs(ex), 1))
    print(f"check (2), <H F_k|F_l> by this route against the exact H: ³Dᵉ (N {len(dbasis)}) {mp.nstr(worst_d, 3)}"
          f"  ³Pᵒ (N {len(pbasis)}) {mp.nstr(worst_p, 3)}")
    return worst_d, worst_p


def printed_a3_simple(omega_psi, pp=True):
    """The terms of YPP18 appendix C's printed A3 (source lines 889 to 905) that are integrable monomial by monomial, on
    psi: -(4/5)<(E - V)^2>, -2 pi Z <delta(r1) + delta(r2)>, -2 <1/r^2>, and -6 <(p1.p2)^2> + 6 <p1^2 p2^2> (as the
    squared norm of grad1.grad2 psi and <lap1 psi|lap2 psi>), each before the printed overall 1/10 (section 6 found the
    first two a factor 10 too small for one electron). The other terms (the Z^2 one over r1^3 r2^3, the p2 ... p2 one and
    2 Z r1.r / (r1^3 r)) are not evaluated here. Also prints <p1^2> (= -E by the virial theorem for a scaled psi) and
    <p1.p2> as checks of the two new routes."""
    mp.mp.dps = hp.DPS
    basis, x, E = hp.solve_psi(omega_psi)
    psi, _, _, _ = hp.psi_functions(basis, x)
    N = hp.psi_expect(psi, {(0, 0, 0): Q(1)})

    def ex(m):
        return hp.psi_expect(psi, {m: Q(1)}) / N
    i_r1, i_r, i_r1s, i_rs = ex((-1, 0, 0)), ex((0, 0, -1)), ex((-2, 0, 0)), ex((0, 0, -2))
    i_r1r2, i_r1r = ex((-1, -1, 0)), ex((-1, 0, -1))
    # (E - V)^2 with V = -Z/r1 - Z/r2 + 1/r; psi is antisymmetric, so <f(r1, r)> = <f(r2, r)>
    ev2 = E ** 2 + 2 * Z ** 2 * i_r1s + i_rs + 4 * E * Z * i_r1 - 2 * E * i_r + 2 * Z ** 2 * i_r1r2 - 4 * Z * i_r1r
    d4 = 32 * hp.delta_sum(basis, x) / N               # 4 pi <delta(r1) + delta(r2)>, as he_pl2.rows
    ta, tb, tc = -mp.mpf(4) / 5 * ev2, -Z * d4 / 2, -2 * i_rs
    print(f"omega_psi {omega_psi}: <(E-V)^2> {mp.nstr(ev2, 12)}  4pi<d(r1)+d(r2)> {mp.nstr(d4, 12)}  <1/r^2> {mp.nstr(i_rs, 12)}")
    print(f"  -(4/5)<(E-V)^2> {mp.nstr(ta, 10)}  -2 pi Z <d(r1)+d(r2)> {mp.nstr(tb, 10)}  sum {mp.nstr(ta + tb, 10)}"
          f"  (times 1/10: {mp.nstr((ta + tb) / 10, 10)});  -2<1/r^2> {mp.nstr(tc, 8)}")
    if not pp:
        return ta, tb, tc
    use_exact_rm2()
    L1 = hp.clean(hp.lap1(psi))
    L2 = hp.clean(_swap(hp.lap1(_swap(psi))))
    G = grad12(psi)
    p2p2, pp2 = hp.pair_integral(L1, L2) / N, hp.pair_integral(G, G) / N
    td = -6 * pp2 + 6 * p2p2
    print(f"  <p1^2 p2^2> {mp.nstr(p2p2, 15)}  <(p1.p2)^2> {mp.nstr(pp2, 15)}  -6<(p1.p2)^2> + 6<p1^2 p2^2> {mp.nstr(td, 12)}"
          f";  checks: <p1^2> {mp.nstr(-hp.pair_integral(psi, L1) / N, 15)} (-E {mp.nstr(-E, 15)}),"
          f"  <p1.p2> {mp.nstr(-hp.pair_integral(psi, G) / N, 15)}")
    print(f"  evaluated terms together, before the 1/10: {mp.nstr(ta + tb + tc + td, 10)}")
    return ta, tb, tc, td


def _swap(f):
    """f(r2, r1, r) as a function dict."""
    return {(B, A): {(q, p, s): v for (p, q, s), v in m.items()} for (A, B), m in f.items()}


def grad12(f):
    """grad1.grad2 f = C12 f_12 + C2 f_2r - 2 f_r/r - C1 f_1r - f_rr (pe.MP_action's bracket; C12 = r1^.r2^,
    C1 = r1^.r^, C2 = r2^.r^ with r_vec = r1 - r2)."""
    from pe import C1, C2, C12
    f1, f2, fr = hp.fd1(f), hp.fd2(f), hp.fdr(f)
    out = hp.fmulmono(hp.fd2(f1), C12)
    out = hp.fadd(out, hp.fdr(fr), -1)
    out = hp.fadd(out, hp.fmulmono(fr, mono(0, 0, -1)), -2)
    out = hp.fadd(out, hp.fmulmono(hp.fdr(f1), C1), -1)
    out = hp.fadd(out, hp.fmulmono(hp.fdr(f2), C2), 1)
    return hp.clean(out)


KS = ["0", "0.01", "0.1", "1", "4", "16", "64", "256", "1024", "4096"]


def main(omega_d, omega_p, omega_psi, ladder=None, ks=KS, workers=1, exact=True):
    t0 = time.time()
    if exact:
        use_exact_rm2()
    s = h3.PL3(omega_psi, omega_d, omega_p, ladder=ladder)
    ex = h3.exact_constants(s.psi, s.E, s.norm, s.ch)
    g3 = h3._arb(ex["G3_def"])
    sub = Sub(s, workers)
    print(f"omega_psi {omega_psi}  omega_D {omega_d}  omega_P {omega_p}  ladder {ladder}  N_D {s.nd}  N_P {s.np}  "
          f"(source vectors {sub.seconds} s)")
    print(f"  psi's exact G3 {mp.nstr(ex['G3_def'], 20)};  YPP18's printed F3 on psi {mp.nstr(ex['F3_ypp'], 15)}")
    a3, a3t, a3w = sub.A3_N()
    print(f"  basis A3_N {a3.str(12, radius=False)}  (T part {a3t.str(10, radius=False)}, W part {a3w.str(10, radius=False)})")
    print("  k        P_N(k) direct           R_N(k)/10              plateau P_N - G3 k - R_N/10   R_N T part   R_N W part")
    for kk in ks:
        p = s.P(kk)
        rt, rw = sub.R_parts(kk)
        r = (rt + rw) / 10
        plat = p - g3 * flint.arb(kk) - r
        print(f"  {kk:6s} {p.str(18, radius=False):>22s} {r.str(18, radius=False):>22s} {plat.str(16, radius=False):>22s}"
              f" {rt.str(10, radius=False):>16s} {rw.str(10, radius=False):>16s}")
    print(f"seconds {round(time.time() - t0, 1)}")
    return s, sub


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "a3":               # a3 OMEGA_PSI...
        for om in sys.argv[2:]:
            printed_a3_simple(int(om))
        sys.exit(0)
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        check(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
        sys.exit(0)
    od, opp, ops = (int(a) for a in sys.argv[1:4])
    main(od, opp, ops, sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] != "none" else None,
         workers=int(sys.argv[5]) if len(sys.argv) > 5 else 1)
