"""W3c (blind checker), run 37: the source of the current correction delta_j of 2³P in its three intermediate-state channels
(³S, ³Pᵉ, ³Dᵉ), for P_L2(k) of 2³P (NOTES.md section 50). No integral over k, no QED number, no rule.

For each Cartesian component j of the 2³P state Phi (he_2p_channels.py; N = sum_j <Phi^j|Phi^j>), YPP18 v3 `eq:PL2:0` reads

    P_L2(k) = sum_j <Phi^j| delta_j^i (E - H - k)^-1 P^i |Phi^j> / N,
    delta_j = i[H^(4), R] = -i D,   D^i = 1/2 [grad1^i lap1 + grad2^i lap2 - B^ik grad^k],   B^ik = delta^ik/r + r^i r^k/r^3,

with P = -i grad, grad = grad1 + grad2, R = r1 + r2 (NOTES.md section 2; B is divergence-free, so p1^i B^ik = B^ki p1^i). The
phases cancel (delta_j is Hermitian, D anti-Hermitian, all functions real), and the rank-2 tensors split as in
he_2p_channels.py, with the same weights:

    P_L2(k) = sum_L W_L d_L^T [(E - k) S_L - H_L]^-1 b_L / N,    d_L[n] = <chi_n|(D Phi)_L>,   b_L[n] = <chi_n|(grad Phi)_L>.

Every channel function enters through a tensor Xi_n^ij with <chi_n|(X)_L> = sum_ij <Xi_n^ij|X^ij> for X^ij = X^i Phi^j:
  ³S:  Xi = delta^ij chi,  chi = g - g~;
  ³Pᵉ: Xi = eps^kij chi^k = (r1^i r2^j - r2^i r1^j) G,  chi^k = (r1 x r2)^k G,  G = g + g~;
  ³Dᵉ: Xi = 2 chi^ij (D : Psi_2 = 2 D : grad Phi for symmetric traceless chi); kind 1: chi = P[t1] g - P[t2] g~,
       kind 3: chi = P[t3](g - g~), P[.] the traceless part, t1 = r1 r1, t2 = r2 r2, t3 = r1 r2 + r2 r1.
Tensors are stored as delta^ij s0 + sum_ab r_a^i r_b^j s_ab (a, b = 1, 2; the first index is the derivative's), vectors as
sum_a r_a^j v_a; contractions need only r_a . r_b in {r1^2, d, r2^2}, d = r1 . r2. Functions are he_pl2.py's dicts
(A, B) -> {(p, q, s): coefficient}, times exp(-A r1 - B r2).

d_L[n] = sum_ij <Xi^ij|D^i Phi^j> in two parts:
  kinetic: Xi and Phi are both odd under exchange, so 1/2 <Xi|(grad1 lap1 + grad2 lap2) Phi> = <Xi^ij|grad1^i lap1 Phi^j>
           = -<div1 Xi|lap1 Phi>, (div1 Xi)^j = grad1^i Xi^ij, by parts (lap1 Phi ~ 1/r1 and 1/r, Xi regular: no surface term);
           grad1 s = r1 s_1/r1 + r s_r/r (r = r1 - r2), lap1 (r1^j phi) = r1^j lap1 phi + 2 grad1^j phi;
  Breit:   -1/2 <Xi^ij|B^ik T^kj> = -1/2 Int [Xi : T / r + tau . sigma / r^3],  T^kj = grad^k Phi^j (he_2p_channels.py's
           velocity tensor: s0 = phi, s11 = phi_1/r1, s21 = phi_2/r2 for r1 phi), tau^j = r^i Xi^ij, sigma^j = r^k T^kj.
           tau . sigma = r^2 Xi0 T0 + sum of products of two of r.r1 = (Dl + r^2)/2 and r.r2 = (Dl - r^2)/2 (Dl = r1^2 - r2^2)
           times regular functions, so tau . sigma / r^3 is a sum of Dl^2/r^3, Dl/r, r and 1/r terms, each integrable term by
           term (|Dl| <= r (r1 + r2)); the integrals are he_pl2.py's (exact table, k3_exact, r2_exact, quad_I).
  Run 38: the kinetic part's I(-2, j, k), k >= -1 (every quad_I call of d_entry, NOTES.md section 51), now comes from
  he_im2.py's closed form (QUAD = False); QUAD = True is run 37's path. Run 37's outputs were made with QUAD = True.

Checks (`main`; tests/test_w3c_2p_dj.py):
  (U) with T = grad Phi in place of D Phi, sum_ij <Xi^ij|T^ij> equals run 36's velocity source (he_2p_channels.source_matrix,
      exact rationals through R3c's contractions, an independent code path): checks every Xi and the tensor algebra.
  (K) ³S: <chi|D . Phi> = -<D chi|Phi> (D anti-Hermitian), the right side from he_pl2.a_vector with psi = chi (run 5's 2³S
      code: it applies D to the scalar and dots with the vector, by parts the other way).
  (J) sum_L W_L d_L^T S_L^-1 l_L = (5/4) <p1^2 + p2^2> + 2 <1/r> (both summed over components) for any real Phi whose
      length functions R (x) Phi lie in the channel spans: sum_ij <D^i Phi^j|R^i Phi^j> = <[H^(4), R^i] R^i>, which for real
      Phi is 1/2 <[[H^(4), R^i], R^i]>; the double commutator is (5/2)(p1^2 + p2^2) + 4/r (kinetic: sum_i [[p^4, x^i], x^i]
      = -20 p^2; Breit: sum_k [[p1^i B^ij p2^j, R^k], R^k] = -2 B^kk = -8/r; the contact terms commute with R). This is
      he_pl2.py's k = 0 guard of 2³S, here for the three channels and YPP18's weights together.

Run:  python helium/checks/w3c/he_2p_dj.py            (the checks U, K, J; output he_2p_dj_output.txt)
      python helium/checks/w3c/he_2p_dj.py sabotage      (the checks with one piece broken on purpose; each must fail)
      python helium/checks/w3c/he_2p_dj.py rows OMEGA [KAPPA,... [K,...]]   (P_L2(k) of the shared 2³P state at a few k, the
                                                     2³S pole deflated; with steep pairs as in he_2p_pk.py's ladder trial,
                                                     '-' for none; K,... extra k values after KS, run 38)
      python helium/checks/w3c/he_2p_dj.py a2 OMEGA ...  (A_2 = lim k P_L2 on a complete basis, from the state itself)
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import he_2p_channels as hc  # noqa: E402
import he_pl2 as hp  # noqa: E402
import he_im2 as im2  # noqa: E402
from pe import mono, mul  # noqa: E402

Q = flint.fmpq
HALF = Q(1, 2)
R11 = {(2, 0, 0): Q(1)}
R22 = {(0, 2, 0): Q(1)}
DOT = hp.DOT
ONE = {(0, 0, 0): Q(1)}
INV_R = {(0, 0, -1): Q(1)}
DLR = {(2, 0, -1): Q(1), (0, 2, -1): Q(-1)}          # Dl / r
RONE = {(0, 0, 1): Q(1)}                             # r
R_DOT_RA = {1: hp.P1, 2: hp.P2}                      # r . r1 = r1^2 - d, r . r2 = d - r2^2
RA_DOT_R1 = {1: R11, 2: DOT}                         # r_a . r1
FAC = {1: (HALF, HALF), 2: (HALF, -HALF)}            # r . r_a = (coefficient of Dl) Dl + (coefficient of r^2) r^2
AB = ((1, 1), (1, 2), (2, 1), (2, 2))


def rdot(a, b):
    return R11 if a == b == 1 else (R22 if a == b == 2 else DOT)


def _lin(*terms):
    out = {}
    for c, m in terms:
        for k, v in m.items():
            out[k] = out.get(k, Q(0)) + c * v
    return {k: v for k, v in out.items() if v != 0}


# ------------------------------------------------------------------------------------------------------------------
# The channel tensors Xi and the tensors of the state

def xi_of(channel, item):
    """Xi of one channel function as {0: s0, (a, b): s_ab} (he_pl2 functions with fmpq coefficients)."""
    if channel == "S":
        return {0: hp.fadd(hp.prim_fn(item), hp.prim_fn(item.swapped()), -1)}
    if channel == "Pe":
        G = hp.fadd(hp.prim_fn(item), hp.prim_fn(item.swapped()))
        return {(1, 2): G, (2, 1): hp.fscale(G, -1)}
    kind, g = item
    f, ft = hp.prim_fn(g), hp.prim_fn(g.swapped())
    if kind == 1:
        s0 = hp.fadd(hp.fmulmono(f, R11), hp.fmulmono(ft, R22), -1)
        return {(1, 1): hp.fscale(f, 2), (2, 2): hp.fscale(ft, -2), 0: hp.fscale(s0, Q(-2, 3))}
    h = hp.fadd(f, ft, -1)
    return {(1, 2): hp.fscale(h, 2), (2, 1): hp.fscale(h, 2), 0: hp.fscale(hp.fmulmono(h, DOT), Q(-4, 3))}


def div1_tensor(X):
    """(div1 X)^j = grad1^i X^ij as {1: v1, 2: v2} (coefficients of r1^j, r2^j)."""
    out = {1: {}, 2: {}}
    if 0 in X:
        s = X[0]
        s1 = hp.fmulmono(hp.fd1(s), mono(-1, 0, 0))
        sr = hp.fmulmono(hp.fdr(s), mono(0, 0, -1))
        out[1] = hp.fadd(hp.fadd(out[1], s1), sr)
        out[2] = hp.fadd(out[2], sr, -1)
    for key, s in X.items():
        if key == 0:
            continue
        a, b = key
        if a == 1:
            out[b] = hp.fadd(out[b], s, 3)                 # (grad1 . r1) = 3
        if b == 1:
            out[a] = hp.fadd(out[a], s)                    # r_a^i grad1^i r1^j = r_a^j
        s1 = hp.fmulmono(hp.fmulmono(hp.fd1(s), mono(-1, 0, 0)), RA_DOT_R1[a])
        sr = hp.fmulmono(hp.fmulmono(hp.fdr(s), mono(0, 0, -1)), R_DOT_RA[a])
        out[b] = hp.fadd(hp.fadd(out[b], s1), sr)
    return {k: hp.clean(v) for k, v in out.items()}


def state_functions(p_basis, x):
    """For Phi = sum_f x_f (r1 phi_f - r2 phi~_f): T = grad Phi (tensor), L = lap1 Phi (vector), V = Phi (vector)."""
    phi, phit = {}, {}
    for f, xv in zip(p_basis, x):
        phi = hp.fadd(phi, hp.fscale(hp.prim_fn(f), xv))
        phit = hp.fadd(phit, hp.fscale(hp.prim_fn(f.swapped()), xv))
    T = {0: hp.fadd(phi, phit, -1),
         (1, 1): hp.fmulmono(hp.fd1(phi), mono(-1, 0, 0)),
         (2, 1): hp.fmulmono(hp.fd2(phi), mono(0, -1, 0)),
         (1, 2): hp.fscale(hp.fmulmono(hp.fd1(phit), mono(-1, 0, 0)), -1),
         (2, 2): hp.fscale(hp.fmulmono(hp.fd2(phit), mono(0, -1, 0)), -1)}
    phi_r = hp.fmulmono(hp.fdr(phi), mono(0, 0, -1))
    L = {1: hp.fadd(hp.fadd(hp.lap1(phi), hp.fmulmono(hp.fd1(phi), mono(-1, 0, 0)), 2), phi_r, 2),
         2: hp.fadd(hp.fscale(phi_r, -2), hp.lap1(phit), -1)}
    V = {1: phi, 2: hp.fscale(phit, -1)}
    return ({k: hp.clean(v) for k, v in T.items()}, {k: hp.clean(v) for k, v in L.items()},
            {k: hp.clean(v) for k, v in V.items()})


def _tname(key):
    return "dj_T0" if key == 0 else f"dj_T{key[0]}{key[1]}"


def register_state(p_basis, x):
    """Register the state's T, L and V with he_pl2 (names dj_T0, dj_T11, ..., dj_L1, dj_L2, dj_V1, dj_V2, apart from
    he_pl2.a_vector's L1, u, w; registering clears he_pl2's contraction cache, and here he_im2's too)."""
    T, L, V = state_functions(p_basis, x)
    for key, g in T.items():
        hp.register(_tname(key), g)
    for a in (1, 2):
        hp.register(f"dj_L{a}", L[a])
        hp.register(f"dj_V{a}", V[a])
    im2.contracted.cache_clear()


QUAD = False      # run 38: False takes I(-2, j, k) from he_im2's closed form; True is run 37's path (he_pl2.quad_I)


def fi(f, name, extra, e=0):
    if not f:
        return mp.mpf(0)
    if QUAD:
        return hp.fast_integral(f, name, e=e, extra=extra)
    return im2.fast_integral(f, name, e=e, extra=extra)


# ------------------------------------------------------------------------------------------------------------------
# Contractions with the registered state

def contract_T(X, extra):
    """Int X : T  extra / pi^2 (T the registered grad Phi)."""
    tot = mp.mpf(0)
    if 0 in X:
        tot += 3 * fi(X[0], _tname(0), extra)
        for ab in AB:
            tot += fi(X[0], _tname(ab), mul(rdot(*ab), extra))
    for key, s in X.items():
        if key == 0:
            continue
        a, b = key
        tot += fi(s, _tname(0), mul(rdot(a, b), extra))
        for c, d in AB:
            tot += fi(s, _tname((c, d)), mul(mul(rdot(a, c), rdot(b, d)), extra))
    return tot


def _two_factors(f, name, poly, x, y):
    """Int f g poly (r.r_x)(r.r_y) / r^3 / pi^2 = Dl^2/r^3, Dl/r and r terms."""
    ax, bx = FAC[x]
    ay, by = FAC[y]
    c2, c1, c0 = ax * ay, ax * by + bx * ay, bx * by
    v = hp._mpf(c2) * fi(f, name, poly, e=2) if c2 != 0 else mp.mpf(0)
    ex = _lin((c1, mul(poly, DLR)), (c0, mul(poly, RONE)))
    if ex:
        v += fi(f, name, ex)
    return v


def tau_sigma(X):
    """Int tau . sigma / r^3 / pi^2, tau^j = r^i X^ij, sigma^j = r^k T^kj."""
    tot = mp.mpf(0)
    if 0 in X:
        tot += fi(X[0], _tname(0), INV_R)
        for c, d in AB:
            tot += _two_factors(X[0], _tname((c, d)), ONE, c, d)
    for key, s in X.items():
        if key == 0:
            continue
        a, b = key
        tot += _two_factors(s, _tname(0), ONE, a, b)
        for c, d in AB:
            tot += _two_factors(s, _tname((c, d)), rdot(b, d), a, c)
    return tot


def d_entry(X, parts=False):
    """sum_ij <X^ij|D^i Phi^j> / pi^2 for the registered state: (kinetic, Breit) or their sum."""
    dv = div1_tensor(X)
    kin = mp.mpf(0)
    for b in (1, 2):
        for d in (1, 2):
            kin -= fi(dv[b], f"dj_L{d}", rdot(b, d))
    br = -(contract_T(X, INV_R) + tau_sigma(X)) / 2
    return (kin, br) if parts else kin + br


def d_vector(channel, basis, parts=False):
    return [d_entry(xi_of(channel, item), parts) for item in basis]


def u_vector(channel, basis):
    """sum_ij <Xi^ij|grad^i Phi^j> / pi^2 (check U against he_2p_channels.source_matrix(..., 'vel'))."""
    return [contract_T(xi_of(channel, item), ONE) for item in basis]


def state_scalars():
    """(<p1^2 + p2^2>, <1/r>) summed over components, / pi^2, for the registered state (V, L): <p1^2 + p2^2> = -2 <Phi|lap1 Phi>
    by exchange symmetry."""
    p2 = mp.mpf(0)
    ir = mp.mpf(0)
    for b in (1, 2):
        for d in (1, 2):
            p2 += -2 * fi(_VF[b], f"dj_L{d}", rdot(b, d))
            ir += fi(_VF[b], f"dj_V{d}", mul(rdot(b, d), INV_R))
    return p2, ir


_VF = {}


def set_state(p_basis, x):
    """Register the state and keep its V (fmpq coefficients) for state_scalars."""
    register_state(p_basis, x)
    _, _, V = state_functions(p_basis, x)
    _VF.clear()
    _VF.update(V)


# ------------------------------------------------------------------------------------------------------------------
# The checks

SETS = [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))]


def _xrat(n):
    return [Q(k % 5 - 2, k % 3 + 1) for k in range(n)]


def check_u(p_omega=1, sets=SETS, chan=None):
    """max over channels and functions of |sum_ij <Xi^ij|T^ij> - (source_matrix vel) x| (T = grad Phi, Phi rational)."""
    pb = hc.p_basis_of(p_omega, sets)
    x = _xrat(len(pb))
    set_state(pb, x)
    chan = chan if chan is not None else hc.chan_for(p_omega, sets)
    out = {}
    for L, basis in chan.items():
        u = u_vector(L, basis)
        ref = hc.source_matrix(L, basis, pb, "vel") * hc._col(x)
        out[L] = (len(basis), max(abs(u[i] - hp._mpf(ref[i, 0])) for i in range(len(basis))),
                  max(abs(hp._mpf(ref[i, 0])) for i in range(len(basis))))
    return out


def check_k(p_omega=1, chan_omega=2, sets=((Fraction(3, 5), Fraction(2)),)):
    """³S: max over chi_n of |<chi_n|D . Phi> - sum_f x_f a_f(psi = chi_n)|, a from he_pl2.a_vector (run 5's code)."""
    pb = hc.p_basis_of(p_omega, sets)
    x = _xrat(len(pb))
    basis = hc.channel_basis("S", chan_omega, sets)
    set_state(pb, x)
    mine = [d_entry(xi_of("S", g), parts=True) for g in basis]
    worst, scale = mp.mpf(0), mp.mpf(0)
    for n, g in enumerate(basis):
        _, L1, u, w = hp.psi_functions([g], [Q(1)])
        a = hp.a_vector(pb, L1, u, w, parts=True)
        ref = sum((hp._mpf(xv) * (k_ + b_) for xv, (k_, b_) in zip(x, a)), mp.mpf(0))
        worst = max(worst, abs(mine[n][0] + mine[n][1] - ref))
        scale = max(scale, abs(ref))
    return len(basis), len(pb), worst, scale


def check_j(p_omega=1, sets=SETS, weights=None):
    """(J): sum_L W_L d_L^T S_L^-1 l_L against (5/4)<p1^2 + p2^2> + 2<1/r>, for a rational P state; returns
    (left, right, per-channel terms)."""
    weights = weights or hc.WEIGHTS
    pb = hc.p_basis_of(p_omega, sets)
    x = _xrat(len(pb))
    set_state(pb, x)
    chan = hc.chan_for(p_omega, sets)
    xc = hc._col(x)
    left, parts = mp.mpf(0), {}
    for L, basis in chan.items():
        _, S = hc.channel_matrices(L, basis)
        y = S.solve(hc.source_matrix(L, basis, pb, "len") * xc)
        d = d_vector(L, basis)
        t = hp._mpf(weights[L]) * sum((d[i] * hp._mpf(y[i, 0]) for i in range(len(basis))), mp.mpf(0))
        parts[L] = t
        left += t
    p2, ir = state_scalars()
    return left, mp.mpf(5) / 4 * p2 + 2 * ir, parts


def main():
    mp.mp.dps = hp.DPS
    t = time.time()
    res = check_u()
    for L, (n, worst, scale) in res.items():
        print(f"(U) {L:2s}: {n} channel functions, max |Xi : grad Phi - run 36's velocity source| = {mp.nstr(worst, 3)}"
              f" (largest entry {mp.nstr(scale, 6)})", flush=True)
    print(f"    ({time.time() - t:.1f} s)", flush=True)
    t = time.time()
    n, m, worst, scale = check_k()
    print(f"(K) ³S against he_pl2.a_vector (psi = chi_n, F = the {m} P functions, x rational): {n} channel functions, "
          f"max |difference| = {mp.nstr(worst, 3)} (largest entry {mp.nstr(scale, 6)})  ({time.time() - t:.1f} s)", flush=True)
    t = time.time()
    left, right, parts = check_j()
    print(f"(J) sum_L W_L d^T S^-1 l = {mp.nstr(left, 30)}", flush=True)
    print(f"    (5/4)<p1^2 + p2^2> + 2<1/r> = {mp.nstr(right, 30)}; difference {mp.nstr(left - right, 3)}"
          f"  ({time.time() - t:.1f} s)", flush=True)
    for L, v in parts.items():
        print(f"     {L}: {mp.nstr(v, 20)}")
    t = time.time()
    w = dict(hc.WEIGHTS)
    w["Pe"] = Q(1, 3)
    left2, right2, _ = check_j(weights=w)
    print(f"(J') the same with W_Pe = 1/3 (must fail): difference {mp.nstr(left2 - right2, 6)}  ({time.time() - t:.1f} s)",
          flush=True)


def sabotage():
    """Each check with one piece broken on purpose (each must then fail): (S1) (J) with the Breit part's tau . sigma / r^3
    term left out; (S2) (J) with (grad1 . r1) = 2 in div1_tensor (the s_ab branch, used by ³Pᵉ and ³Dᵉ only); (S3) (U) with
    the trace term of the ³Dᵉ kind-3 tensor halved; (J') of `main` is the weight W_Pe = 1/3."""
    global tau_sigma, div1_tensor, xi_of
    mp.mp.dps = hp.DPS
    good_ts, good_div, good_xi = tau_sigma, div1_tensor, xi_of
    out = {}
    try:
        tau_sigma = lambda X: mp.mpf(0)                       # noqa: E731
        left, right, _ = check_j()
        out["S1"] = left - right
    finally:
        tau_sigma = good_ts

    def bad_div(X):
        o = good_div(X)
        for key, s in X.items():
            if key != 0 and key[0] == 1:
                o[key[1]] = hp.clean(hp.fadd(o[key[1]], s, -1))
        return o
    try:
        div1_tensor = bad_div
        left, right, _ = check_j()
        out["S2"] = left - right
    finally:
        div1_tensor = good_div

    def bad_xi(channel, item):
        X = good_xi(channel, item)
        if channel == "De" and item[0] == 3:
            X[0] = hp.fscale(X[0], HALF)
        return X
    try:
        xi_of = bad_xi
        res = check_u()
        out["S3"] = res["De"][1]
    finally:
        xi_of = good_xi
    return out


# ------------------------------------------------------------------------------------------------------------------
# P_L2(k) of the shared 2³P state (pointwise; no integral over k)

KS = ("0", "1/100", "1/10", "1", "10", "100", "1000", "10000")


def rows(omega, prec=384, steep=(), ks=KS):
    """P_L2(k) = -sum_L W_L d_L^T M_L(k)^-1 b_L / N, M = H - (E - k) S, on he_2p_pk.Channels (the shared 2³P state at omega,
    channels containing its length functions). In ³S the 2³S pole is deflated as in he_2p_pk.py: with s, c = s^T b,
    b_perp = b - S s c (he_2p_pk), c_D = s^T d and d_perp = d - S s c_D,
        -d^T M^-1 b = c c_D/(k0 - k) - d_perp^T y(k),   y(k) = (M + S s s^T S)^-1 b_perp   (no pole),
    so the residue of P_L2 is A_D = W_S c c_D / N. Prints: (a) pole + smooth minus the plain solves; (b) A_D read off plain
    solves at k0 -+ 1e-30; (c) the k = 0 guard: the solve, the mixed form sum_L W_L d^T S^-1 l / N (exact on these bases
    by (J)) and (5/4)<p1^2 + p2^2>/N + 2<1/r>/N of the state; (d) k P_L2(k) at large k against the basis's limit
    -sum_L W_L d^T S^-1 b / N."""
    import he_2p_pk as pk
    from states import STATE_SETUPS
    mp.mp.dps = hp.DPS
    t0 = time.time()
    ch = pk.Channels(omega, prec=prec, steep=steep)
    chan = hc.chan_for(omega, STATE_SETUPS["2^3P"]["sets"], 0, steep=steep)
    pb = ch.st.basis
    x = []
    for v in ch.st.x:
        fr = Fraction(v.str(60, radius=False))
        x.append(Q(fr.numerator, fr.denominator))         # exact rationals of 60-digit decimals, as he_pl2.solve_psi
    set_state(pb, x)
    t1 = time.time()
    dv = {L: d_vector(L, basis) for L, basis in chan.items()}
    t2 = time.time()
    p2, ir = state_scalars()
    with ch._ctx():
        N = ch.N
        dd, ll = {}, {}
        for L, basis in chan.items():
            dd[L] = flint.arb_mat([[flint.arb(mp.nstr(v, hp.DPS + 5))] for v in dv[L]])
            ll[L] = flint.arb_mat(hc.source_matrix(L, basis, pb, "len")) * flint.arb_mat([[v] for v in ch.st.x])
        d = ch.data["S"]
        cD = (d["s"].transpose() * dd["S"])[0, 0]
        dperp = dd["S"] - d["Ss"] * cD
        AD = hc.WEIGHTS["S"] * d["c"] * cD / N

        def plain(L, k):
            e = ch.data[L]
            M = e["H"] - (ch.E - k) * e["S"]
            return -hc.WEIGHTS[L] * (dd[L].transpose() * M.solve(e["b"]))[0, 0] / N

        def smooth_s(k):
            M = d["H"] - (ch.E - k) * d["S"] + d["Ss"] * d["Ss"].transpose()
            return -hc.WEIGHTS["S"] * (dperp.transpose() * M.solve(d["bperp"]))[0, 0] / N

        print(f"omega {omega}: N_P {len(pb)}, channel sizes " + ", ".join(f"{L} {e['n']}" for L, e in ch.data.items())
              + f"; k0 = {ch.k0.str(12)}; d vectors in {t2 - t1:.1f} s (state {t1 - t0:.1f} s)", flush=True)
        print(f"  residue of P(k): A = {ch.A.str(12)}; of P_L2(k): A_D = W_S c c_D / N = {AD.str(15)} "
              f"(c = {d['c'].str(12)}, c_D = {cD.str(12)})", flush=True)
        delta = flint.arb("1e-30")
        side = [(ch.k0 - k) * plain("S", k) for k in (ch.k0 - delta, ch.k0 + delta)]
        print(f"  (b) A_D from plain solves at k0 -+ 1e-30: {((side[0] + side[1]) / 2).str(15)}; minus A_D: "
              f"{((side[0] + side[1]) / 2 - AD).str(3)}", flush=True)
        mixed = sum((hc.WEIGHTS[L] * (dd[L].transpose() * ch.data[L]["S"].solve(ll[L]))[0, 0] for L in chan),
                    flint.arb(0)) / N
        guard = flint.arb(mp.nstr(mp.mpf(5) / 4 * p2 + 2 * ir, hp.DPS)) / N
        for name in ks:
            k = pk.kval(name, ch.k0)
            sm = smooth_s(k) + plain("Pe", k) + plain("De", k)
            tot = AD / (ch.k0 - k) + sm
            pl = plain("S", k) + plain("Pe", k) + plain("De", k)
            line = (f"  k = {name:>6s}: P_L2 = {tot.str(15)}  (smooth part {sm.str(12)}); (a) minus the plain solves "
                    f"{(tot - pl).str(3)}")
            if name == "0":
                line += (f"\n  (c) k = 0: solve {tot.str(15)}, mixed {mixed.str(15)}, (5/4)<p1^2 + p2^2>/N + 2<1/r>/N = "
                         f"{guard.str(15)}; solve minus guard {(tot - guard).str(3)}, mixed minus guard {(mixed - guard).str(3)}")
            else:
                line += f"; k P_L2 = {(k * tot).str(12)}"
            print(line, flush=True)
        lim = -sum((hc.WEIGHTS[L] * (dd[L].transpose() * ch.data[L]["S"].solve(ch.data[L]["b"]))[0, 0] for L in chan),
                   flint.arb(0)) / N
        per = {L: (-hc.WEIGHTS[L] * (dd[L].transpose() * ch.data[L]["S"].solve(ch.data[L]["b"]))[0, 0] / N).str(10)
               for L in chan}
        print(f"  (d) basis limit of k P_L2: -sum_L W_L d^T S^-1 b / N = {lim.str(12)} (" +
              ", ".join(f"{L} {v}" for L, v in per.items()) + f")  ({time.time() - t0:.1f} s)", flush=True)


def a2_exact(omega, prec=384):
    """A_2 of the shared 2³P state: the k -> infinity limit of k P_L2(k) on a complete basis, -sum_ij <D^i Phi^j|grad^i Phi^j>/N
    = -<delta_j . P>/N, from d_entry with the state's own T = grad Phi in place of a channel tensor (x as 60-digit rationals,
    as in `rows`). Also (J) on the state directly: d_entry of the length tensor R^i Phi^j against (5/4)<p1^2 + p2^2> + 2<1/r>.
    Returns (A_2, J difference / N, N, seconds)."""
    from states import solve_state
    mp.mp.dps = hp.DPS
    t0 = time.time()
    st = solve_state("2^3P", omega, prec=prec)
    x = []
    for v in st.x:
        fr = Fraction(v.str(60, radius=False))
        x.append(Q(fr.numerator, fr.denominator))
    set_state(st.basis, x)
    T, _, V = state_functions(st.basis, x)
    N = mp.mpf((6 * st.s).str(50, radius=False))
    a2 = -d_entry(T) / N
    RPhi = {(1, 1): V[1], (1, 2): V[2], (2, 1): V[1], (2, 2): V[2]}     # R^i Phi^j = (r1^i + r2^i)(r1^j phi - r2^j phi~)
    p2, ir = state_scalars()
    jdiff = (d_entry(RPhi) - (mp.mpf(5) / 4 * p2 + 2 * ir)) / N
    return a2, jdiff, N, time.time() - t0


if __name__ == "__main__":
    if sys.argv[1:2] == ["a2"]:
        for om in sys.argv[2:]:
            a2, jd, N, sec = a2_exact(int(om))
            print(f"omega {om}: A_2 = -<delta_j . P>/N = {mp.nstr(a2, 20)};  (J) on the state's own R Phi: difference / N = "
                  f"{mp.nstr(jd, 3)}  ({sec:.1f} s)", flush=True)
    elif sys.argv[1:2] == ["rows"]:
        rows(int(sys.argv[2]), steep=tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 and sys.argv[3] != "-" else (),
             ks=KS + tuple(sys.argv[4].split(",")) if len(sys.argv) > 4 else KS)
    elif sys.argv[1:2] == ["sabotage"]:
        t = time.time()
        for key, v in sabotage().items():
            print(f"({key}) {'(J) difference' if key != 'S3' else '(U) max |difference|'} = {mp.nstr(v, 6)}", flush=True)
        print(f"({time.time() - t:.1f} s)")
    else:
        main()
