"""W3c (blind checker), run 71: P_ver of helium 2³P begun: H_B and Q between the functions of the ³S and ³Pᵉ channels,
and P_ver's sources there (NOTES.md section 85; section 83's plan, item 2; ³Dᵉ is in he_2p_verd.py, run 72). Blind to the lead (section 0). Every value on a finite basis
is an estimate; the checks compare two routes to the same exact quantity. No integral over k, no value of E_L1, no QED
number.

P_ver(k) (YPP18 arXiv:1808.00806v3, source lines 383 to 401; he_pl1_ver.py for 2³S) in the even channels L = ³S, ³Pᵉ,
³Dᵉ with run 36's weights W_L (he_2p_channels), chi_L = [H_L - (E - k) S_L]^-1 b_L:

    P_ver(k) = sum_L W_L [x_L^T (HB_L - 2 k QB_L - (k^2/2 + <H_B>) S_L) x_L + 2 q_L^T x_L + k b_L^T x_L] / N - <P^2>/2,
    q_L = <chi|Q_B|Psi_L(grad Phi)>  (Q_B times the velocity source function),  Q_B = Q - E/2,
    HB_L(E) = HB0_L - (E^2/2) S_L + 2 E Qm_L,  QB_L(E) = Qm_L - (E/2) S_L  (he_pl1_fast's split, E-free build),

as for 2³S (the decomposition sum_ij <P^i Phi^j|G|P^i Phi^j> = sum_L W_L <Psi_L|G|Psi_L> holds for every scalar operator,
so for H_B, Q_B and G alike). This file does the ³S and ³Pᵉ channels. ³S functions are scalar, chi = g(1, 2) - g(2, 1), and H_B
between two scalar functions f, g is run 25's he_pl1_ver.hb_scalar made bilinear (the same terms; derivatives in
Hylleraas coordinates, grad1 f = x1 f_1/r1 + r f_r/r, grad2 f = x2 f_2/r2 - r f_r/r, rho_1 = r . x1, rho_2 = r . x2):

    mult  = Int f g (E - V)(E - 1/r)                              (H_B's first term is -mult/2)
    lap   = Int (lap1 f)(lap2 g)                                  (+lap/4; by parts, no delta term: lap2 g's 1/r part is
                                                                   2 g_r/r and g_r vanishes at r = 0 for odd g)
    pfp   = sum_a Int (1/r1 + 1/r2) grad_a f . grad_a g            (-(Z/4) pfp)
       grad1 f . grad1 g = f_1 g_1 + f_r g_r + (f_1 g_r + f_r g_1) rho_1/(r1 r)
       grad2 f . grad2 g = f_2 g_2 + f_r g_r - (f_2 g_r + f_r g_2) rho_2/(r2 r)
    breit = Int grad1 f . B . grad2 g,  B^ik = d^ik/r + r^i r^k/r^3  (-breit/2)
       grad1 f . grad2 g / r = f_1 g_2 d/(r1 r2 r) - f_1 g_r rho_1/(r1 r^2) + f_r g_2 rho_2/(r2 r^2) - f_r g_r/r
       (r . grad1 f)(r . grad2 g)/r^3 = f_1 g_2 rho_1 rho_2/(r1 r2 r^3) - f_1 g_r rho_1/(r1 r^2)
                                        + f_r g_2 rho_2/(r2 r^2) - f_r g_r/r

(rho_1 rho_2 / r^3 = Dl^2/(4 r^3) - r/4 as he_pl1_ver.rho_rho). The lap and breit forms put grad1 on the bra and grad2
on the ket, so they are symmetric only for exchange-odd functions and right formulas: check (c2). Every element is
2 <first half of chi_i|O|chi_j> (O symmetric under exchange, chi_j odd).

³Pᵉ functions are c (g(1, 2) + g(2, 1)) with c = r1 x r2; the forms reduce to scalar ones with c^2 = |r1 x r2|^2 and
the vector identities in the comment above element_pe (derived in run 71): lap_e (c f) = c [lap_e f + 2 f_e/r_e
+ 2 f_r/r], r . grad1 c = c, r . grad2 c = -c, sum_k c^k grad_e c^k = grad_e(c^2)/2, and c^2/r^3 = -Dl^2/(4 r^3)
+ (r1^2 + r2^2)/(2 r) - r/4, so again only the e = 2 kernel, r^-2 and r_a^-2 appear. The ³Pᵉ source is
grad x Phi = c (B_1/r1 - A_2/r2) and its length function R x Phi = c (B - A).

The ³S source: Psi_0(grad Phi) = grad . Phi = 3(A + B) + r1 A_1 + (d/r2) A_2 + (d/r1) B_1 + r2 B_2 for
Phi = x1 A + x2 B (he_2p_channels.s_source's form; d = r1 . r2), so q_S,i = 2 Int X_i Q (grad . Phi) - (E/2) b_S,i with
X_i the first half: every integral finite term by term (r_a^-2 at worst).

Checks (`check`):
  (c1) the kinetic energy from the gradient forms, plus V, equals the channel's exact H (solver.py, rational), and the
       overlap its exact S;
  (c2) each part of H_B (mult, lap, pfp, breit) and Q is symmetric, on a basis with steep functions;
  (c3) on one scalar function the bilinear form's diagonal equals run 25's he_pl1_ver.hb_scalar, part by part;
  (c4) with Q -> 1 the source equals run 36's exact b_S, and b_S by grad . Phi equals it too;
  (c5) R . Phi (the ³S length function, in the span of chan_for's ³S basis) as one function against rho^T M rho with
       rho = S^-1 l: the element route and the matrix route agree for HB0, Qm and the source.
`check_pe` makes (c1), (c2), (c4) and (c5) for ³Pᵉ; `sabotage` breaks one term of each kind on purpose.
Also (`s_state`): the lowest ³S state of the channel basis (2³S) and its <H_B(E_s)>, against run 25's 2³S value
(section 36, -2.164 478 04 on S(10); another basis, so an estimate of the channel basis's quality, not a check).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver.py check [OMEGA [WORKERS]]
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver.py check_pe [OMEGA [WORKERS]]
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver.py sabotage
      python helium/checks/w3c/he_2p_ver.py identities   (the ³Pᵉ identities in SymPy, with two controls)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver.py s_state OMEGA [LADDER [WORKERS]]
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_dpsi as dp  # noqa: E402  (sets the paths to R3c's code and helium/wavefunctions)
import he_2p_channels as C  # noqa: E402
from pe import mono  # noqa: E402
from states import STATE_SETUPS  # noqa: E402

hv, hp, ea = dp.hv, dp.hp, dp.ea
Q = flint.fmpq
Z = dp.Z
SETS = STATE_SETUPS["2^3P"]["sets"]
ONE = {(0, 0, 0): Q(1)}
QMON = {(-1, 0, 0): Q(-Z, 4), (0, -1, 0): Q(-Z, 4), (0, 0, -1): Q(1, 2)}     # Q = -(Z/4)(1/r1 + 1/r2) + 1/(2r)
VMON = {(-1, 0, 0): Q(-Z), (0, -1, 0): Q(-Z), (0, 0, -1): Q(1)}            # V
MU0 = hv.mults(Q(0))[0]                                                     # (E - V)(E - 1/r) at E = 0: V/r
DMON = hv.DMON
INV1, INV2, RHO1, RHO2, RM1, RM2, F12 = hv.INV[1], hv.INV[2], hv.RHO[1], hv.RHO[2], hv.RM1, hv.RM2, hv.F12
RP1 = hv.RP1
mm, integ, rho_rho = hv.mm, hv.integ, hv.rho_rho
W1 = {"one": mm(ONE, RHO1, INV1, RM1), "f": mm(F12, RHO1, INV1, RM1)}     # rho_1/(r1 r) [times 1/r1 + 1/r2]
W2 = {"one": mm(ONE, RHO2, INV2, RM1), "f": mm(F12, RHO2, INV2, RM1)}
WW = {"one": ONE, "f": F12}
B12 = mm(DMON, INV1, INV2, RM1)
B1R = mm(RHO1, INV1, RM2)
BR2 = mm(RHO2, INV2, RM2)
INV12 = mm(INV1, INV2)
NAMES = ("S", "T", "V", "Qm", "mult0", "lap", "pfp", "breit")
BROKEN = {}          # for `sabotage`: {"breit": -1} flips one term of the Breit form's common part, {"lap": 3} the 2
                     # of lap2's 2 g_r/r term, {"pe": -1} the sign of ³Pᵉ's second Breit part


class SF:
    """A scalar function dict with the partials the forms need."""

    def __init__(self, f):
        f = hp.clean(f)
        self.f = f
        self.d1, self.d2, self.dr = hp.clean(hp.fd1(f)), hp.clean(hp.fd2(f)), hp.clean(hp.fdr(f))
        self.l1, self.l2 = hp.clean(hp.lap1(f)), hp.clean(ea.lap2(f))
        if "lap" in BROKEN:
            self.l2 = hp.clean(hp.fadd(self.l2, hp.fmulmono(self.dr, mono(0, 0, -1)), BROKEN["lap"] - 2))


def element(f, g):
    """{name: Int ... / pi^2} for SF bra f and SF ket g: S, T (kinetic), V, Qm, mult0 (E = 0), lap, pfp, breit."""
    out = {"S": integ(f.f, g.f), "V": integ(f.f, g.f, VMON), "Qm": integ(f.f, g.f, QMON),
           "mult0": integ(f.f, g.f, MU0), "lap": integ(f.l1, g.l2)}
    rr = {w: integ(f.dr, g.dr, WW[w]) for w in WW}
    g11 = {w: integ(f.d1, g.d1, WW[w]) + rr[w] + integ(f.d1, g.dr, W1[w]) + integ(f.dr, g.d1, W1[w]) for w in WW}
    g22 = {w: integ(f.d2, g.d2, WW[w]) + rr[w] - integ(f.d2, g.dr, W2[w]) - integ(f.dr, g.d2, W2[w]) for w in WW}
    out["T"] = (g11["one"] + g22["one"]) / 2
    out["pfp"] = g11["f"] + g22["f"]
    common = -integ(f.d1, g.dr, B1R) + BROKEN.get("breit", 1) * integ(f.dr, g.d2, BR2) - integ(f.dr, g.dr, RM1)
    b1 = integ(f.d1, g.d2, B12) + common
    b2 = rho_rho(f.d1, g.d2, 1, 2, INV12) + common
    out["breit"] = b1 + b2
    return out


# ---------------------------------------------------------------------------------------------------------------
# ³Pᵉ: X = c f with c = r1 x r2 (pe.py's functions, scalar factor phi(1, 2) + phi(2, 1)). With u_e = sum_k c^k grad_e c^k
# = grad_e(c^2)/2 and K_ee' = sum_km (d_em c^k)(d_e'm c^k) (K_11 = 2 r2^2, K_22 = 2 r1^2, K_12 = -2 d), and
# u_1 . grad1 g = c^2 (g_1/r1 + g_r/r), u_1 . grad2 g = u_2 . grad1 g = -c^2 g_r/r, u_2 . grad2 g = c^2 (g_2/r2 + g_r/r):
#   sum_km Int w d_em(c f) d_e'm(c g) = Int w [K_ee' f g + c^2 (f U_ee' g + g U_e'e f + grad_e f . grad_e' g)],
#   lap_e (c f) = c [lap_e f + 2 f_e/r_e + 2 f_r/r]  (lap_e c = 0, 2 grad_e c . grad_e f = 2 c (f_e/r_e + f_r/r)),
#   r . grad1 c = c, r . grad2 c = -c, so sum_k (r . grad1 X^k)(r . grad2 X'^k)/r^3 = c^2 (f + r . grad1 f)(-g + r . grad2 g)/r^3,
# c^2 = r1^2 r2^2 - d^2 = [-Dl^2 + 2 (r1^2 + r2^2) r^2 - r^4]/4, so c^2/r^3 = -Dl^2/(4 r^3) + (r1^2 + r2^2)/(2 r) - r/4:
# the e = 2 kernel and r^-1 only. (Derived in run 71 with the vector identities in the comments; checked by (c1), (c2).)

def _m(*terms):
    out = {}
    for c, mon in terms:
        out[mon] = out.get(mon, Q(0)) + Q(c)
    return {k: v for k, v in out.items() if v != 0}


C2 = hv.mul({(2, 2, 0): Q(1)}, ONE)
C2 = {k: v for k, v in hp.fadd({(0, 0): C2}, {(0, 0): hv.mul(DMON, DMON)}, -1)[(0, 0)].items() if v != 0}
C3R = _m((Q(1, 2), (2, 0, -1)), (Q(1, 2), (0, 2, -1)), (Q(-1, 4), (0, 0, 1)))       # c^2/r^3 + Dl^2/(4 r^3)
KPE = {(1, 1): {(0, 2, 0): Q(2)}, (2, 2): {(2, 0, 0): Q(2)}, (1, 2): hv.mul(DMON, {(0, 0, 0): Q(-2)})}
KPE[(2, 1)] = KPE[(1, 2)]


def _u(f, e, ep):
    """U_ee' f: (u_e . grad_e' f)/c^2 as a function dict."""
    if e == ep:
        fe = f.d1 if e == 1 else f.d2
        return hp.clean(hp.fadd(hp.fmulmono(fe, hv.INV[e]), hp.fmulmono(f.dr, RM1)))
    return hp.clean(hp.fscale(hp.fmulmono(f.dr, RM1), -1))


def _gdot(f, g, e, ep, w):
    """Int w grad_e f . grad_e' g (scalar functions; w a monomial dict)."""
    if e == ep == 1:
        return (integ(f.d1, g.d1, w) + integ(f.dr, g.dr, w) + integ(f.d1, g.dr, mm(w, RHO1, INV1, RM1))
                + integ(f.dr, g.d1, mm(w, RHO1, INV1, RM1)))
    if e == ep == 2:
        return (integ(f.d2, g.d2, w) + integ(f.dr, g.dr, w) - integ(f.d2, g.dr, mm(w, RHO2, INV2, RM1))
                - integ(f.dr, g.d2, mm(w, RHO2, INV2, RM1)))
    if (e, ep) == (1, 2):
        return (integ(f.d1, g.d2, mm(w, DMON, INV1, INV2)) - integ(f.d1, g.dr, mm(w, RHO1, INV1, RM1))
                + integ(f.dr, g.d2, mm(w, RHO2, INV2, RM1)) - integ(f.dr, g.dr, w))
    raise ValueError((e, ep))


def _gpe(f, g, e, ep, w):
    """sum_km Int w d_em(c f) d_e'm(c g)."""
    wc = hv.mul(w, C2)
    return (integ(f.f, g.f, hv.mul(w, KPE[(e, ep)])) + integ(f.f, _u(g, e, ep), wc) + integ(g.f, _u(f, ep, e), wc)
            + _gdot(f, g, e, ep, wc))


def _lpe(f, e):
    """lap_e f + 2 f_e/r_e + 2 f_r/r (the scalar factor of lap_e (c f))."""
    fe = f.d1 if e == 1 else f.d2
    lf = f.l1 if e == 1 else f.l2
    out = hp.fadd(lf, hp.fmulmono(fe, hv.INV[e]), 2)
    return hp.clean(hp.fadd(out, hp.fmulmono(f.dr, RM1), 2))


def _c2r3(f, g, extra):
    """Int f g extra c^2/r^3 = Int f g extra [-Dl^2/(4 r^3) + C3R]."""
    return integ(f, g, hv.mul(extra, {(0, 0, 0): Q(-1, 4)}), e=2) + integ(f, g, hv.mul(extra, C3R))


def element_pe(f, g):
    """{name: Int ... / pi^2} for ³Pᵉ bra c f and ket c g (f, g SF scalar factors), as `element`."""
    out = {"S": integ(f.f, g.f, C2), "V": integ(f.f, g.f, hv.mul(VMON, C2)), "Qm": integ(f.f, g.f, hv.mul(QMON, C2)),
           "mult0": integ(f.f, g.f, hv.mul(MU0, C2)), "lap": integ(_lpe(f, 1), _lpe(g, 2), C2)}
    out["T"] = (_gpe(f, g, 1, 1, ONE) + _gpe(f, g, 2, 2, ONE)) / 2
    out["pfp"] = _gpe(f, g, 1, 1, F12) + _gpe(f, g, 2, 2, F12)
    # second Breit part: c^2/r^3 (f + f_1 rho_1/r1 + f_r r)(-g + g_2 rho_2/r2 - g_r r)
    b2 = (-_c2r3(f.f, g.f, ONE) + _c2r3(f.f, g.d2, mm(RHO2, INV2)) - _c2r3(f.f, g.dr, RP1)
          - _c2r3(f.d1, g.f, mm(RHO1, INV1)) + _c2r3(f.d1, g.d2, mm(RHO1, RHO2, INV1, INV2))
          - _c2r3(f.d1, g.dr, mm(RHO1, INV1, RP1)) - _c2r3(f.dr, g.f, RP1) + _c2r3(f.dr, g.d2, mm(RHO2, INV2, RP1))
          - _c2r3(f.dr, g.dr, mm(RP1, RP1)))
    out["breit"] = _gpe(f, g, 1, 2, RM1) + BROKEN.get("pe", 1) * b2
    return out


def pe_first_half(prim):
    return SF(hp.prim_fn(prim))


def pe_full(prim):
    return SF(hp.fadd(hp.prim_fn(prim), hp.prim_fn(prim.swapped())))


def hb_parts(el):
    """H_B's four parts at E = 0 from an element's raw integrals."""
    return {"mult": -el["mult0"] / 2, "lap": el["lap"] / 4, "pfp": -mp.mpf(Z) / 4 * el["pfp"], "breit": -el["breit"] / 2}


def first_half(prim):
    return SF(hp.prim_fn(prim))


def full(prim):
    return SF(ea.basis_fn(prim))


_G = {}


def _row_worker(job):
    mp.mp.dps = ea.DPS
    rows, sym = job
    basis = _G["basis"]
    fh, _, elf = CHAN[_G["L"]]
    out = []
    for i in rows:
        fi = fh(basis[i])
        for j in (range(len(basis)) if sym else range(i, len(basis))):
            el = elf(fi, _G["full"][j])
            out.append((i, j, {k: mp.nstr(2 * v, ea.DPS + 5) for k, v in el.items()}))
    return out


def build(basis, workers=4, sym=False, L="S"):
    """{name: n x n list of mpf} on channel L's basis (³S or ³Pᵉ): 2 <X_i|O|chi_j>; sym=False fills j >= i and mirrors,
    sym=True computes every (i, j) from its own bra (for check (c2))."""
    mp.mp.dps = ea.DPS
    dp.hb.install()             # run 26's fast integrals (he_pl1_hb; equal to the plain route at 50 digits, section 37)
    n = len(basis)
    _G.clear()
    _G.update(basis=basis, full=[CHAN[L][1](p) for p in basis], L=L)
    jobs = [(list(range(i, n, 4 * workers)), sym) for i in range(min(n, 4 * workers))]
    mats = {k: [[None] * n for _ in range(n)] for k in NAMES}
    if workers > 1:
        import multiprocessing as mpc
        with mpc.get_context("fork").Pool(workers) as pool:
            parts = list(pool.imap_unordered(_row_worker, jobs))
    else:
        parts = list(map(_row_worker, jobs))
    for part in parts:
        for i, j, vals in part:
            for k, v in vals.items():
                mats[k][i][j] = mp.mpf(v)
                if not sym:
                    mats[k][j][i] = mp.mpf(v)
    return mats


CHAN = {"S": (first_half, full, element), "Pe": (pe_first_half, pe_full, element_pe)}


def curl_phi(vec):
    """The scalar factor of c = r1 x r2 in grad x Phi: B_1/r1 - A_2/r2 (he_2p_channels.pe_source's form)."""
    return hp.clean(hp.fadd(hp.fmulmono(vec.d[1][2], INV1), hp.fmulmono(vec.d[2][1], INV2), -1))


def div_phi(vec):
    """grad . Phi for Phi = x1 A + x2 B (vec a he_pl1_ver.Vec): 3(A + B) + r1 A_1 + (d/r2) A_2 + (d/r1) B_1 + r2 B_2."""
    A, B = vec.V[1], vec.V[2]
    out = hp.fscale(hp.fadd(A, B), 3)
    out = hp.fadd(out, hp.fmulmono(vec.d[1][1], mono(1, 0, 0)))
    out = hp.fadd(out, hp.fmulmono(hp.fmulmono(vec.d[2][1], mono(0, -1, 0)), DMON))
    out = hp.fadd(out, hp.fmulmono(hp.fmulmono(vec.d[1][2], mono(-1, 0, 0)), DMON))
    out = hp.fadd(out, hp.fmulmono(vec.d[2][2], mono(0, 1, 0)))
    return hp.clean(out)


def r_dot_phi(vec):
    """R . Phi = (r1^2 + d) A + (d + r2^2) B (the ³S length function)."""
    A, B = vec.V[1], vec.V[2]
    w1 = {(2, 0, 0): Q(3, 2), (0, 2, 0): Q(1, 2), (0, 0, 2): Q(-1, 2)}      # r1^2 + d
    w2 = {(2, 0, 0): Q(1, 2), (0, 2, 0): Q(3, 2), (0, 0, 2): Q(-1, 2)}      # d + r2^2
    return hp.clean(hp.fadd(hp.fmulmono(A, w1), hp.fmulmono(B, w2)))


def _src_worker(idx):
    mp.mp.dps = ea.DPS
    D, basis = _G["D"], _G["basis"]
    out = []
    for i in idx:
        X = hp.prim_fn(basis[i])
        out.append((i, mp.nstr(2 * integ(X, D), ea.DPS + 5), mp.nstr(2 * integ(X, D, QMON), ea.DPS + 5)))
    return out


def sources(basis, D, workers=4):
    """(b, q): b_i = 2 Int X_i D and q_i = 2 Int X_i Q D for the scalar source function D (X_i the first half)."""
    mp.mp.dps = ea.DPS
    dp.hb.install()
    _G.clear()
    _G.update(D=D, basis=basis)
    n = len(basis)
    jobs = [list(range(i, n, 4 * workers)) for i in range(min(n, 4 * workers))]
    b, q = [None] * n, [None] * n
    if workers > 1:
        import multiprocessing as mpc
        with mpc.get_context("fork").Pool(workers) as pool:
            parts = list(pool.imap_unordered(_src_worker, jobs))
    else:
        parts = list(map(_src_worker, jobs))
    for part in parts:
        for i, bv, qv in part:
            b[i], q[i] = mp.mpf(bv), mp.mpf(qv)
    return b, q


def _qmp(x):
    return mp.mpf(int(x.p)) / int(x.q)


def _rel(M, Ex):
    """max |M - Ex| / max |Ex| for an mpf matrix M and a flint fmpq_mat Ex."""
    n = Ex.nrows()
    big = max(abs(_qmp(Ex[i, j])) for i in range(n) for j in range(n))
    return max(abs(M[i][j] - _qmp(Ex[i, j])) for i in range(n) for j in range(n)) / big


def check(omega=2, workers=4, steep=("10", "640")):
    """Checks (c1) to (c5) on chan_for(omega)'s ³S basis with steep pairs (kappa, 3/5) and (kappa, 2)."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    basis = C.chan_for(omega, SETS, 0, steep=steep)["S"]
    n = len(basis)
    mats = build(basis, workers, sym=True)
    t1 = time.time()
    H, S = C.channel_matrices("S", basis)
    out = {"omega": omega, "steep": list(steep), "n": n, "seconds build (all pairs)": round(t1 - t0)}
    Hm = [[mats["T"][i][j] + mats["V"][i][j] for j in range(n)] for i in range(n)]
    out["(c1) H"] = mp.nstr(_rel(Hm, H), 3)
    out["(c1) S"] = mp.nstr(_rel(mats["S"], S), 3)
    asym = {}
    for name in ("mult0", "lap", "pfp", "breit", "Qm", "S", "T"):
        M = mats[name]
        big = max(abs(M[i][j]) for i in range(n) for j in range(n))
        asym[name] = mp.nstr(max(abs(M[i][j] - M[j][i]) for i in range(n) for j in range(n)) / big, 3)
    out["(c2) asymmetry"] = asym
    # (c3) one scalar function: a sum of three channel functions, against he_pl1_ver.hb_scalar
    f = {}
    for c, p in zip((Q(1), Q(-2, 3), Q(5, 7)), (basis[1], basis[5], basis[-1])):
        f = hp.fadd(f, ea.basis_fn(p), c)
    f = hp.clean(f)
    E = Q(-2133, 1000)
    sc = hv.hb_scalar(f, E)
    el = element(SF(f), SF(f))
    MU, _ = hv.mults(E)
    mine = {"mult": -integ(f, f, MU) / 2, "lap": el["lap"] / 4, "pfp": -mp.mpf(Z) / 4 * el["pfp"],
            "breit": -el["breit"] / 2}
    out["(c3) against hb_scalar"] = {k: mp.nstr(abs(mine[k] - sc[k]) / abs(sc[k]), 3) for k in mine}
    # (c4) sources on the shared state
    st = dp.State(omega)
    D = div_phi(st.vec)
    b, q1 = sources(basis, D, workers)
    bex = C.source_matrix("S", basis, st.basis, "vel") * flint.fmpq_mat([[x] for x in st.xq])
    bigb = max(abs(_qmp(bex[i, 0])) for i in range(n))
    out["(c4) b by grad . Phi"] = mp.nstr(max(abs(b[i] - _qmp(bex[i, 0])) for i in range(n)) / bigb, 3)
    _G.clear()
    _G.update(D=D, basis=basis)
    ones = [2 * integ(hp.prim_fn(basis[i]), D, ONE) for i in range(n)]
    out["(c4) Q -> 1"] = mp.nstr(max(abs(ones[i] - _qmp(bex[i, 0])) for i in range(n)) / bigb, 3)
    # (c5) R . Phi as one function against rho^T M rho
    q = q1
    RP = r_dot_phi(st.vec)
    lex = C.source_matrix("S", basis, st.basis, "len") * flint.fmpq_mat([[x] for x in st.xq])
    old = flint.ctx.prec
    flint.ctx.prec = 400
    try:
        Sa = flint.arb_mat(S)
        rho = Sa.solve(flint.arb_mat(lex))
        resid = Sa * rho - flint.arb_mat(lex)
        rv = [mp.mpf(rho[i, 0].mid().str(70, radius=False)) for i in range(n)]
        RPrec = {}
        for c, p in zip(rv, basis):
            RPrec = hp.fadd(RPrec, ea.basis_fn(p), dp.qfrac(c))
        diff = hp.clean(hp.fadd(RPrec, RP, -1))
        out["(c5) R.Phi - sum rho chi, largest coefficient"] = mp.nstr(
            max((abs(_qmp(v)) for m in diff.values() for v in m.values()), default=mp.mpf(0)), 3)
        one = element(SF(RP), SF(RP))
        mat = {}
        for name in ("Qm", "mult0", "lap", "pfp", "breit", "S"):
            M = mats[name]
            mat[name] = mp.fsum(rv[i] * M[i][j] * rv[j] for i in range(n) for j in range(n))
        out["(c5) element - matrix"] = {k: mp.nstr(abs(one[k] - mat[k]) / abs(one[k]), 3) for k in mat}
        qsrc = integ(RP, D, QMON)
        out["(c5) source: Int R.Phi Q grad.Phi - rho^T q"] = mp.nstr(
            abs(qsrc - mp.fsum(rv[i] * q[i] for i in range(n))) / abs(qsrc), 3)
        out["(c5) residual of S rho = l"] = mp.nstr(max(abs(mp.mpf(resid[i, 0].mid().str(30, radius=False)))
                                                         for i in range(n)), 3)
    finally:
        flint.ctx.prec = old
    out["seconds"] = round(time.time() - t0)
    print(out, flush=True)
    return out


def sabotage(omega=1, workers=4):
    """Check (c2) with one term broken on purpose: it must fail in that part only (³S: a term of the Breit form's
    common part flipped, or lap2's 2 g_r/r made 3 g_r/r; ³Pᵉ: the second Breit part's sign flipped)."""
    out = {}
    for name, val, L in (("breit", -1, "S"), ("lap", 3, "S"), ("pe", -1, "Pe")):
        BROKEN.clear()
        BROKEN[name] = val
        basis = C.chan_for(omega, SETS, 0, steep=("10",))[L]
        n = len(basis)
        mats = build(basis, workers, sym=True, L=L)
        asym = {}
        for part in ("lap", "breit"):
            M = mats[part]
            big = max(abs(M[i][j]) for i in range(n) for j in range(n))
            asym[part] = mp.nstr(max(abs(M[i][j] - M[j][i]) for i in range(n) for j in range(n)) / big, 3)
        out[f"{name} broken"] = asym
    BROKEN.clear()
    print(out, flush=True)
    return out


def check_pe(omega=1, workers=4, steep=("10",)):
    """Checks (c1), (c2), (c4) and (c5) for the ³Pᵉ channel on chan_for(omega)'s ³Pᵉ basis: T + V and S against
    he_2p_channels' exact matrices (R3c's pe.py by block products), each part's symmetry, b_Pe from c (B_1/r1 - A_2/r2)
    against run 36's exact source, and R x Phi = c (B - A) as one function against rho^T M rho, rho = S^-1 l."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    basis = C.chan_for(omega, SETS, 0, steep=steep)["Pe"]
    n = len(basis)
    mats = build(basis, workers, sym=True, L="Pe")
    t1 = time.time()
    H, S = C.channel_matrices("Pe", basis)
    out = {"omega": omega, "steep": list(steep), "n": n, "seconds build (all pairs)": round(t1 - t0)}
    Hm = [[mats["T"][i][j] + mats["V"][i][j] for j in range(n)] for i in range(n)]
    out["(c1) H"] = mp.nstr(_rel(Hm, H), 3)
    out["(c1) S"] = mp.nstr(_rel(mats["S"], S), 3)
    asym = {}
    for name in ("mult0", "lap", "pfp", "breit", "Qm", "S", "T"):
        M = mats[name]
        big = max(abs(M[i][j]) for i in range(n) for j in range(n))
        asym[name] = mp.nstr(max(abs(M[i][j] - M[j][i]) for i in range(n) for j in range(n)) / big, 3)
    out["(c2) asymmetry"] = asym
    st = dp.State(omega)
    D = curl_phi(st.vec)
    b = [2 * integ(hp.prim_fn(p), D, C2) for p in basis]
    q = [2 * integ(hp.prim_fn(p), D, hv.mul(QMON, C2)) for p in basis]
    bex = C.source_matrix("Pe", basis, st.basis, "vel") * flint.fmpq_mat([[x] for x in st.xq])
    bigb = max(abs(_qmp(bex[i, 0])) for i in range(n))
    out["(c4) b by c (B_1/r1 - A_2/r2)"] = mp.nstr(max(abs(b[i] - _qmp(bex[i, 0])) for i in range(n)) / bigb, 3)
    lex = C.source_matrix("Pe", basis, st.basis, "len") * flint.fmpq_mat([[x] for x in st.xq])
    RX = hp.clean(hp.fadd(st.vec.V[2], st.vec.V[1], -1))            # R x Phi = c (B - A)
    old = flint.ctx.prec
    flint.ctx.prec = 400
    try:
        Sa = flint.arb_mat(S)
        rho = Sa.solve(flint.arb_mat(lex))
        rv = [mp.mpf(rho[i, 0].mid().str(70, radius=False)) for i in range(n)]
        rec = {}
        for c, p in zip(rv, basis):
            rec = hp.fadd(rec, pe_full(p).f, dp.qfrac(c))
        diff = hp.clean(hp.fadd(rec, RX, -1))
        out["(c5) (B - A) - sum rho chi, largest coefficient"] = mp.nstr(
            max((abs(_qmp(v)) for m in diff.values() for v in m.values()), default=mp.mpf(0)), 3)
        one = element_pe(SF(RX), SF(RX))
        mat = {}
        for name in ("Qm", "mult0", "lap", "pfp", "breit", "S", "T"):
            M = mats[name]
            mat[name] = mp.fsum(rv[i] * M[i][j] * rv[j] for i in range(n) for j in range(n))
        out["(c5) element - matrix"] = {k: mp.nstr(abs(one[k] - mat[k]) / abs(one[k]), 3) for k in mat}
        qsrc = integ(RX, D, hv.mul(QMON, C2))
        out["(c5) source"] = mp.nstr(abs(qsrc - mp.fsum(rv[i] * q[i] for i in range(n))) / abs(qsrc), 3)
    finally:
        flint.ctx.prec = old
    out["seconds"] = round(time.time() - t0)
    print(out, flush=True)
    return out


def pe_identities(controls=True):
    """The ³Pᵉ identities above element_pe, in SymPy on Cartesian coordinates (x1 = (a1, a2, a3), x2 = (b1, b2, b3)), for
    generic scalar functions F(r1, r2, r) and G(r1, r2, r) (their partials up to second order as symbols, the chain
    rule applied by hand-free code): K_ee'; the gradient form sum_km d_em(c F) d_e'm(c G) against
    K_ee' F G + c^2 (F U_ee' G + G U_e'e F + grad_e F . grad_e' G); lap_e (c F) against c [lap_e F + 2 F_e/r_e + 2 F_r/r];
    the second Breit part against c^2 (F + r . grad1 F)(-G + r . grad2 G)/r^3; and c^2 in r1, r2, r. Returns
    {name: residual} (all 0), and with controls the residuals of two wrong forms (nonzero)."""
    import sympy as sp
    x1 = sp.Matrix(sp.symbols("a1:4", real=True))
    x2 = sp.Matrix(sp.symbols("b1:4", real=True))
    rv = x1 - x2
    R = {"1": sp.sqrt(x1.dot(x1)), "2": sp.sqrt(x2.dot(x2)), "r": sp.sqrt(rv.dot(rv))}
    c = x1.cross(x2)
    names = ("1", "2", "r")

    def fn(letter):
        f0 = sp.Symbol(letter)
        f1 = {n: sp.Symbol(f"{letter}_{n}") for n in names}
        f2 = {(a, b): sp.Symbol(f"{letter}_{''.join(sorted(a + b))}") for a in names for b in names}
        return f0, f1, f2

    funcs = [fn("F"), fn("G")]

    def D(expr, var):
        out = sp.diff(expr, var)
        for f0, f1, f2 in funcs:
            out += sp.diff(expr, f0) * sum(f1[n] * sp.diff(R[n], var) for n in names)
            for n in names:
                out += sp.diff(expr, f1[n]) * sum(f2[(n, m)] * sp.diff(R[m], var) for m in names)
        return out

    X = {1: list(x1), 2: list(x2)}

    def grad(expr, e):
        return sp.Matrix([D(expr, v) for v in X[e]])

    def lap(expr, e):
        return sum(D(D(expr, v), v) for v in X[e])

    (F, F1, _), (G, G1, _) = funcs
    c2 = c.dot(c)
    d = x1.dot(x2)
    K = {(1, 1): 2 * x2.dot(x2), (2, 2): 2 * x1.dot(x1), (1, 2): -2 * d, (2, 1): -2 * d}

    def U(f1, e, ep):
        if e == ep:
            return f1[str(e)] / R[str(e)] + f1["r"] / R["r"]
        return -f1["r"] / R["r"]

    res = {}
    for (e, ep), kv in K.items():
        lhs = sum(D(c[k], v) * D(c[k], w) for k in range(3) for v, w in zip(X[e], X[ep]))
        res[f"K_{e}{ep}"] = sp.expand(lhs - kv)
        lhs = sum(D(c[k] * F, v) * D(c[k] * G, w) for k in range(3) for v, w in zip(X[e], X[ep]))
        rhs = kv * F * G + c2 * (F * U(G1, e, ep) + G * U(F1, ep, e) + grad(F, e).dot(grad(G, ep)))
        res[f"grad form {e}{ep}"] = sp.simplify(sp.expand(lhs - rhs))
    for e in (1, 2):
        for k in range(3):
            lhs = lap(c[k] * F, e)
            rhs = c[k] * (lap(F, e) + 2 * F1[str(e)] / R[str(e)] + 2 * F1["r"] / R["r"])
            res[f"lap{e} c^{k + 1}"] = sp.simplify(sp.expand(lhs - rhs))
    lhs = sum(rv.dot(grad(c[k] * F, 1)) * rv.dot(grad(c[k] * G, 2)) for k in range(3))
    rhs = c2 * (F + rv.dot(grad(F, 1))) * (-G + rv.dot(grad(G, 2)))
    res["breit2"] = sp.simplify(sp.expand(lhs - rhs))
    Dl = x1.dot(x1) - x2.dot(x2)
    res["c^2"] = sp.expand(c2 - (-Dl ** 2 + 2 * (x1.dot(x1) + x2.dot(x2)) * rv.dot(rv) - rv.dot(rv) ** 2) / 4)
    out = {"residuals": {k: str(v) for k, v in res.items()}}
    if controls:
        lhs = sum(D(c[k] * F, v) * D(c[k] * G, w) for k in range(3) for v, w in zip(X[1], X[1]))
        rhs = K[(1, 1)] * F * G + c2 * (F * (-G1["r"] / R["r"]) + G * U(F1, 1, 1) + grad(F, 1).dot(grad(G, 1)))
        out["control U_11 -> U_12"] = sp.simplify(sp.expand(lhs - rhs)) != 0
        lhs = lap(c[0] * F, 1)
        rhs = c[0] * (lap(F, 1) + 2 * F1["1"] / R["1"] + F1["r"] / R["r"])
        out["control lap 2 F_r/r -> F_r/r"] = sp.simplify(sp.expand(lhs - rhs)) != 0
    return out


def _arbm(M, n):
    return flint.arb_mat([[flint.arb(mp.nstr(M[i][j], ea.DPS + 5)) for j in range(n)] for i in range(n)])


def s_state(omega, ladder="r4", workers=4, prec=384):
    """The lowest ³S state s of chan_for(omega, ladder) (2³S), its energy and <s|H_B(E_s)|s>; and the double pole's
    coefficient sᵀ M(k0) s = <s|H_B(E_s)|s> - <H_B> of 2³P (with <H_B> from he_2p_dpsi's ³Pᵒ elements)."""
    import he_2p_pk as pk
    import he_2p_pwf as pw
    mp.mp.dps = ea.DPS
    t0 = time.time()
    steep = pw.LADDERS[ladder]
    basis = C.chan_for(omega, SETS, 0, steep=steep)["S"]
    n = len(basis)
    mats = build(basis, workers)
    t1 = time.time()
    ch = pk.Channels(omega, prec=prec, steep=steep)
    out = {"omega": omega, "ladder": ladder, "n": n, "seconds build": round(t1 - t0)}
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        d = ch.data["S"]
        s = d["s"]
        Es = d["Es"]
        H, S = C.channel_matrices("S", basis)
        Hm = [[mats["T"][i][j] + mats["V"][i][j] for j in range(n)] for i in range(n)]
        out["(c1) H"] = mp.nstr(_rel(Hm, H), 3)
        HB0 = _arbm({i: {j: mp.fsum(hb_parts({k: mats[k][i][j] for k in NAMES}).values()) for j in range(n)}
                     for i in range(n)}, n)
        Qm, Sa = _arbm(mats["Qm"], n), _arbm(mats["S"], n)
        HBs = HB0 - (Es * Es / 2) * Sa + 2 * Es * Qm
        hbs = (s.transpose() * HBs * s)[0, 0]
        out["E_s"] = Es.mid().str(16, radius=False)
        out["k0"] = ch.k0.mid().str(16, radius=False)
        out["<s|H_B(E_s)|s>"] = hbs.mid().str(16, radius=False)
        out["<s|Q|s>"] = (s.transpose() * Qm * s)[0, 0].mid().str(16, radius=False)
        out["c = s^T b"] = d["c"].mid().str(16, radius=False)
    finally:
        flint.ctx.prec = old
    out["seconds"] = round(time.time() - t0)
    print(out, flush=True)
    return out


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or args[0] == "check":
        om = int(args[1]) if len(args) > 1 else 2
        w = int(args[2]) if len(args) > 2 else 4
        check(om, w)
    elif args[0] == "check_pe":
        check_pe(int(args[1]) if len(args) > 1 else 1, int(args[2]) if len(args) > 2 else 4)
    elif args[0] == "sabotage":
        sabotage()
    elif args[0] == "identities":
        print(pe_identities(), flush=True)
    elif args[0] == "s_state":
        s_state(int(args[1]), args[2] if len(args) > 2 else "r4", int(args[3]) if len(args) > 3 else 4)
