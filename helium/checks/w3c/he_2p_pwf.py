"""W3c (blind checker), run 70: P_pwf(k) of helium 2³P in the three even channels, its Q part by parts and its delta psi
part, at k >= 0 with the 2³S pole deflated (NOTES.md section 84; section 83's plan, item 1). Blind to the lead
(section 0). Every value on a finite basis is an estimate; the checks compare two routes to the same exact quantity. No
integral over k, no value of E_L1, no QED number.

P_pwf(k) = 2 <delta psi|P G(k) P|Phi>/N, delta psi = delta psi_X - (Q - <Q>) Phi (X = A or B, section 83; the Q term is
the same in both forms, since Q_B = Q - E/2), Q = -(Z/4)(1/r1 + 1/r2) + 1/(2r), G(k) = (E - H - k)^-1. In the even
channels L = ³S, ³Pᵉ, ³Dᵉ with run 36's weights W_L (he_2p_channels):

    T_d(k) = 2 sum_L W_L d_L^T [(E - k) S_L - H_L]^-1 b_L / N,       d_L = B_L c   (c: delta psi on the ³Pᵒ basis)
    T_Q(k) = -2 sum_L W_L q'_L^T [(E - k) S_L - H_L]^-1 b_L / N,     q'_L = q_L - <Q> b_L

with b_L = <chi|Psi_L(Phi)> run 36's velocity sources and q_L = <chi|Psi_L(Q Phi)>. P_pwf = T_d + T_Q.

The Q sources by parts. grad Q = (Z/4)(r1/r1^3 + r2/r2^3) brings (r1^2 - r^2)/r2^3 pairs that diverge term by term
(section 33), so the derivative is moved onto the channel function, as section 35 did for 2³S. Each channel function is
chi = X - P12 X with first half X, and Q Phi is odd under exchange, so q_L = 2 <(adjoint of the projection) X|Q Phi>:

    ³S   X = g:          <chi|grad . (Q Phi)> = -<grad chi|Q Phi>,  grad g = x1 (g_1/r1) + x2 (g_2/r2)
    ³Pᵉ  X = (r1 x r2) g: <chi|curl (Q Phi)> = +<curl chi|Q Phi>,   curl X = x1 [(g_1/r1) d + g_2 r2 + 2 g]
                                                                           + x2 [-g_1 r1 - (g_2/r2) d - 2 g]
    ³Dᵉ  X = P[t] g:      <chi|Psi_2(Q Phi)> = 2 <chi^ij|d^i (Q Phi^j)> = -2 <d^i chi^ij|Q Phi^j>,
         kind 1 (t1 = r1 r1): d^i X^ij = x1 [(10/3) g + (2/3) g_1 r1 + (g_2/r2) d] + x2 [-(r1^2/3)(g_2/r2)]
         kind 3 (t3 = r1 r2 + r2 r1): d^i X^ij = x1 [(10/3) g + (1/3)(g_1/r1) d + g_2 r2]
                                               + x2 [(10/3) g + g_1 r1 + (1/3)(g_2/r2) d]

(d = r1 . r2; g_a = dg/dr_a at fixed r; in grad1 + grad2 the r-derivatives cancel). So q_S = -2 <grad g|Q Phi>,
q_Pe = +2 <curl X|Q Phi>, q_De = -4 <div X|Q Phi>, each a he_pl1_ver.vec_dot with Q as the weight: every integral is
finite term by term (r_a^-2 and r^-1 r_a^-1 at worst). No surface terms: Q Phi ~ 1/r_a at a nucleus and 1/r at r = 0.

Checks (`check`):
  (Q1) with Q -> 1 the by-parts vectors equal run 36's velocity sources B_L x (exact rationals, an independent code
       path: the source functions there carry the derivative on Phi) in all three channels; this tests the three
       vector formulas above and their normalization (a wrong term or factor fails it, see `sabotage`);
  (Q2) at k = 0, on channel bases that hold R Phi's length functions, the length form -2 sum_L W_L q'_L^T S_L^-1 l_L/N
       equals the closed form 2 <(Q - <Q>) Phi|R . grad Phi>/N of he_2p_dpsi.closed_k0 (rgrad's vector function): two
       codes for one integral, which tests Q's insertion (the negative powers) as well;
  (a)  at k != k0 the deflated form plus its pole equals the plain solves (section 49's check (a)).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf.py check [OMEGA ...]
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf.py sabotage
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf.py rows OMEGA [LADDER [WORKERS]]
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

hv, hp, ea, hf = dp.hv, dp.hp, dp.ea, dp.hf
Q = flint.fmpq
Z = dp.Z
SETS = STATE_SETUPS["2^3P"]["sets"]
QMON = {(-1, 0, 0): Q(-Z, 4), (0, -1, 0): Q(-Z, 4), (0, 0, -1): Q(1, 2)}     # Q = -(Z/4)(1/r1 + 1/r2) + 1/(2r)
ONE = {(0, 0, 0): Q(1)}
DMON = {(2, 0, 0): Q(1, 2), (0, 2, 0): Q(1, 2), (0, 0, 2): Q(-1, 2)}        # d = r1 . r2
R1SQ = {(2, 0, 0): Q(1)}
COEF = {"S": -2, "Pe": 2, "De": -4}
LADDERS = {"r4": ("10", "40", "160", "640", "2560"), "r4x": ("10", "40", "160", "640", "2560", "10240", "40960"), "r2": ("10", "20", "40", "80", "160", "320", "640", "1280", "2560"),
           "r2x": ("10", "20", "40", "80", "160", "320", "640", "1280", "2560", "5120", "10240", "20480", "40960"),
           "half": ("10", "15", "20", "30", "40", "60", "80", "120", "160", "240", "320", "480", "640", "960", "1280",
                    "1920", "2560"),                # rule HE2P-E2's main ladder (he_el2p_rows.LADDERS)
           "none": ()}


def _fn(prim):
    """The primitive as a function dict with fmpq exponent keys (the state's own key type)."""
    return {(Q(str(prim.alpha)), Q(str(prim.beta))): mono(prim.a, prim.b, prim.c)}


def _lin(*terms):
    out = {}
    for c, f in terms:
        out = hp.fadd(out, f, c)
    return hp.clean(out)


def adjoint_vec(L, item, broken=None):
    """(A, B) of the vector x1 A + x2 B that the channel function's first half gives under the adjoint of channel L's
    projection (grad, curl or div; module docstring). `broken` changes one term on purpose (for `sabotage`)."""
    if L == "De":
        kind, prim = item
    else:
        kind, prim = None, item
    g = _fn(prim)
    g1, g2 = hp.fd1(g), hp.fd2(g)
    u1 = hp.fmulmono(g1, mono(-1, 0, 0))            # g_1 / r1
    u2 = hp.fmulmono(g2, mono(0, -1, 0))            # g_2 / r2
    g1r1 = hp.fmulmono(g1, mono(1, 0, 0))           # g_1 r1
    g2r2 = hp.fmulmono(g2, mono(0, 1, 0))           # g_2 r2
    u1d, u2d = hp.fmulmono(u1, DMON), hp.fmulmono(u2, DMON)
    if L == "S":
        return hp.clean(u1), hp.clean(u2)
    if L == "Pe":
        two = Q(3) if broken == "Pe" else Q(2)
        return _lin((1, u1d), (1, g2r2), (two, g)), _lin((-1, g1r1), (-1, u2d), (-2, g))
    if kind == 1:
        ten = Q(11, 3) if broken == "De" else Q(10, 3)
        return _lin((ten, g), (Q(2, 3), g1r1), (1, u2d)), _lin((Q(-1, 3), hp.fmulmono(u2, R1SQ)))
    if kind == 3:
        return _lin((Q(10, 3), g), (Q(1, 3), u1d), (1, g2r2)), _lin((Q(10, 3), g), (1, g1r1), (Q(1, 3), u2d))
    raise ValueError(f"unknown ³Dᵉ kind {kind}")


def weighted(pair, weight):
    """(YW_1, YW_2), YW_a = sum_c V_c weight G_ac, so that vec_dot(X, V, weight) = sum_a integ(X_a, YW_a)."""
    out = []
    for a in (1, 2):
        tot = {}
        for c in (1, 2):
            tot = hp.fadd(tot, hp.fmulmono(pair[c - 1], hv.mul(weight, hv.G[(a, c)])))
        out.append(hp.clean(tot))
    return tuple(out)


_G = {}


def _qworker(job):
    mp.mp.dps = ea.DPS
    L, idx = job
    YW, chan, broken = _G["YW"], _G["chan"], _G["broken"]
    out = []
    for i in idx:
        X = adjoint_vec(L, chan[L][i], broken)
        v = COEF[L] * (hv.integ(X[0], YW[0]) + hv.integ(X[1], YW[1]))
        out.append((L, i, mp.nstr(v, ea.DPS + 5)))
    return out


def q_vectors(chan, pair, weight=QMON, broken=None, workers=4):
    """{L: [q_L,i]} as mpf: q_L,i = COEF_L <adjoint X_i|weight * V> / pi^2 for V = x1 pair[0] + x2 pair[1] (Q Phi's
    channel sources with weight = QMON; run 36's velocity sources of V with weight = ONE)."""
    mp.mp.dps = ea.DPS
    hp_install = getattr(dp.hb, "install", None)
    if hp_install:
        hp_install()
    _G.clear()
    _G.update(YW=weighted(pair, weight), chan=chan, broken=broken)
    jobs = []
    for L, basis in chan.items():
        n = len(basis)
        jobs += [(L, list(range(i, n, 4 * workers))) for i in range(min(n, 4 * workers))]
    res = {L: [None] * len(b) for L, b in chan.items()}
    if workers > 1:
        import multiprocessing as mpc
        with mpc.get_context("fork").Pool(workers) as pool:
            for part in pool.imap_unordered(_qworker, jobs):
                for L, i, v in part:
                    res[L][i] = mp.mpf(v)
    else:
        for part in map(_qworker, jobs):
            for L, i, v in part:
                res[L][i] = mp.mpf(v)
    return res


def _qmp(q):
    return mp.mpf(int(q.p)) / int(q.q)


def _arb(v, prec):
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        return flint.arb(mp.nstr(v, ea.DPS + 5)) if not isinstance(v, flint.fmpq) else flint.arb(v)
    finally:
        flint.ctx.prec = old


def check_q1(omega=2, steep=("10",), broken=None):
    """(Q1): max relative |by parts (Q -> 1) - B_L x| per channel, on chan_for(omega) plus steep pairs."""
    mp.mp.dps = ea.DPS
    st = dp.State(omega)
    chan = C.chan_for(omega, SETS, 0, steep=steep)
    pair = (st.vec.V[1], st.vec.V[2])
    bp = q_vectors(chan, pair, ONE, broken)
    xc = flint.fmpq_mat([[v] for v in st.xq])
    out = {}
    for L, basis in chan.items():
        B = C.source_matrix(L, basis, st.basis, "vel") * xc
        worst = mp.mpf(0)
        for i in range(len(basis)):
            ex = _qmp(B[i, 0])
            worst = max(worst, abs(bp[L][i] - ex) / max(abs(ex), mp.mpf(10) ** -30))
        out[L] = (len(basis), worst)
    return out


def closed_q(st):
    """<Q> and the closed form 2 <(Q - <Q>) Phi|R . grad Phi>/N (he_2p_dpsi.closed_k0's Q part)."""
    Y = dp.rgrad(st.vec)
    X = (st.vec.V[1], st.vec.V[2])
    N = hv.vec_dot(X, X)
    qav = hv.vec_dot(X, X, hf.QQ) / N
    return qav, 2 * (hv.vec_dot(X, Y, hf.QQ) / N + 3 * qav), N


def check_q2(omega, prec=384):
    """(Q2) at k = 0 on chan_for(omega): the length form against the closed form; also the solve form (it differs by
    Phi's residual) and (Q1) on the same bases."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    st = dp.State(omega)
    chan = C.chan_for(omega, SETS, 0)
    pair = (st.vec.V[1], st.vec.V[2])
    qv = q_vectors(chan, pair, QMON)
    one = q_vectors(chan, pair, ONE)
    qav, closed, Nmp = closed_q(st)
    t1 = time.time()
    xc = flint.fmpq_mat([[v] for v in st.xq])
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        E = flint.arb(st.Eq)
        N = flint.arb(mp.nstr(Nmp, ea.DPS + 5))
        qa = flint.arb(mp.nstr(qav, ea.DPS + 5))
        length, solve, q1 = flint.arb(0), flint.arb(0), {}
        for L, basis in chan.items():
            H, S = C.channel_matrices(L, basis)
            Bv = C.source_matrix(L, basis, st.basis, "vel") * xc
            Bl = C.source_matrix(L, basis, st.basis, "len") * xc
            b, l_ = flint.arb_mat(Bv), flint.arb_mat(Bl)
            Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
            qq = flint.arb_mat([[flint.arb(mp.nstr(v, ea.DPS + 5))] for v in qv[L]]) - qa * b
            w = flint.arb(C.WEIGHTS[L])
            length += -2 * w * (qq.transpose() * Sa.solve(l_))[0, 0] / N
            solve += -2 * w * (qq.transpose() * (Sa * E - Ha).solve(b))[0, 0] / N
            q1[L] = max(abs(one[L][i] - _qmp(Bv[i, 0])) / max(abs(_qmp(Bv[i, 0])), mp.mpf(10) ** -30)
                        for i in range(len(basis)))
    finally:
        flint.ctx.prec = old
    lm = mp.mpf(length.mid().str(40, radius=False))
    sv = mp.mpf(solve.mid().str(40, radius=False))
    print(f"(Q2) omega {omega} (channels {', '.join(f'{L} {len(b)}' for L, b in chan.items())}): <Q> = {mp.nstr(qav, 16)};"
          f" T_Q(0) by the length form {mp.nstr(lm, 16)}, closed form {mp.nstr(closed, 16)}, difference "
          f"{mp.nstr(lm - closed, 3)}; by the solves {mp.nstr(sv, 16)} (solves - closed {mp.nstr(sv - closed, 3)}); "
          f"(Q1) on these bases {', '.join(f'{L} {mp.nstr(v, 2)}' for L, v in q1.items())}  "
          f"(vectors {t1 - t0:.0f} s, all {time.time() - t0:.0f} s)", flush=True)
    return dict(length=lm, closed=closed, solve=sv, qav=qav, q1=q1)


def sabotage():
    """(Q1) with one term broken on purpose in the ³Pᵉ and in the ³Dᵉ vector: the check must fail."""
    for L in ("Pe", "De"):
        r = check_q1(2, steep=(), broken=L)
        print(f"(Q1) with the {L} vector broken: {', '.join(f'{c} {mp.nstr(v[1], 3)}' for c, v in r.items())}", flush=True)


def lap_P_vec(vec):
    """(grad1 + grad2)^2 V^j for V^j = x1^j A + x2^j B: x1^j [lap_P A + 2 (A_1 + B_1)/r1] + x2^j [lap_P B + 2 (A_2 + B_2)/r2]
    (d^i d^i (x1^j A) = 2 d^j A + x1^j d^i d^i A and d^j A = A_1 x1^j/r1 + A_2 x2^j/r2; lap_P of a scalar from
    he_pl1_a, section 35)."""
    import he_pl1_a as pa
    A, B = vec.V[1], vec.V[2]
    inv1, inv2 = mono(-1, 0, 0), mono(0, -1, 0)
    X1 = _lin((1, pa.lap_P(A)), (2, hp.fmulmono(hp.fadd(hp.fd1(A), hp.fd1(B)), inv1)))
    X2 = _lin((1, pa.lap_P(B)), (2, hp.fmulmono(hp.fadd(hp.fd2(A), hp.fd2(B)), inv2)))
    return X1, X2


def a1_direct(st, fb=None, coefs=None):
    """A1's parts on Phi directly, by parts (no surface terms; every integral finite term by term, as in section 35):
    <P^2> = -<Phi|lap_P Phi>/N, the Q part 2 <grad((Q - <Q>) Phi)|grad Phi>/N = -2 [<Q Phi|lap_P Phi> - <Q> <Phi|lap_P Phi>]/N
    and, for delta psi = sum c_i F_i on fb, -2 <grad dpsi|grad Phi>/N = 2 <dpsi|lap_P Phi>/N. The basis limits
    lim k T_u of `rows` must approach these as the channel ladders reach further."""
    mp.mp.dps = ea.DPS
    X = (st.vec.V[1], st.vec.V[2])
    Lp = lap_P_vec(st.vec)
    N = hv.vec_dot(X, X)
    pl = hv.vec_dot(X, Lp)
    qav = hv.vec_dot(X, X, hf.QQ) / N
    out = {"P2": -pl / N, "Q": -2 * (hv.vec_dot(X, Lp, hf.QQ) - qav * pl) / N, "<Q>": qav}
    for k, c in (coefs or {}).items():
        out[k] = 2 * hv.vec_dot(dp.vec_of(fb, c), Lp) / N
    return out


QPARTS = {"nuclear": {(-1, 0, 0): Q(-Z, 4), (0, -1, 0): Q(-Z, 4)}, "e-e": {(0, 0, -1): Q(1, 2)}}


def q_split(omega, ladder="r4", workers=4):
    """Which part of Q the channels' large-k limit misses: for Q's nuclear part -(Z/4)(1/r1 + 1/r2) and its e-e part
    1/(2r) separately, the basis limit 2 sum_L W_L (q_w - <w> b)^T S^-1 b/N against the direct
    2 <grad((w - <w>) Phi)|grad Phi>/N = -2 [<w Phi|lap_P Phi> - <w> <Phi|lap_P Phi>]/N (a1_direct's route)."""
    import he_2p_pk as pk
    mp.mp.dps = ea.DPS
    t0 = time.time()
    st = dp.State(omega)
    steep = LADDERS[ladder]
    ch = pk.Channels(omega, prec=PREC, steep=steep)
    chan = C.chan_for(omega, SETS, 0, steep=steep)
    pair = (st.vec.V[1], st.vec.V[2])
    X, Lp = pair, lap_P_vec(st.vec)
    N = hv.vec_dot(X, X)
    pl = hv.vec_dot(X, Lp)
    out = {}
    with ch._ctx():
        ys = {L: ch.data[L]["S"].solve(ch.data[L]["b"], algorithm="approx") for L in chan}
        for name, w in QPARTS.items():
            qv = q_vectors(chan, pair, w, workers=workers)
            wav = hv.vec_dot(X, X, w) / N
            direct = -2 * (hv.vec_dot(X, Lp, w) - wav * pl) / N
            lim = flint.arb(0)
            for L in chan:
                b = ch.data[L]["b"]
                u = flint.arb_mat([[flint.arb(mp.nstr(v, ea.DPS + 5))] for v in qv[L]]) - flint.arb(mp.nstr(wav, ea.DPS + 5)) * b
                lim += 2 * flint.arb(C.WEIGHTS[L]) * (u.transpose() * ys[L])[0, 0] / N
            lm = mp.mpf(lim.mid().str(30, radius=False))
            out[name] = dict(avg=wav, direct=direct, limit=lm)
            print(f"q_split omega {omega}, ladder {ladder} ({', '.join(f'{L} {len(b)}' for L, b in chan.items())}): "
                  f"{name}: <w> {mp.nstr(wav, 12)}, direct {mp.nstr(direct, 12)}, basis limit {mp.nstr(lm, 12)}, "
                  f"limit - direct {mp.nstr(lm - direct, 4)}  ({time.time() - t0:.0f} s)", flush=True)
    return out


KS = ("0", "0.01", "0.1", "1", "10", "100", "1000", "10000", "100000")
PREC = 384


def rows(omega, ladder="r4", workers=4, ks=KS, dladder="r4", deg=3, max_c=1, check_k="1", others=None, approx=False,
         extra=0):
    """P_pwf's two parts at the nodes ks on chan_for(omega, steep = LADDERS[ladder]) with the 2³S pole of the ³S
    channel deflated (he_2p_pk.Channels: s, k0, Ss, b_perp), for delta psi in forms (B) and (A) (he_2p_dpsi.solve on the
    shared basis at omega plus the steep set dladder/deg/max_c) and for the Q part. Each part u (a source vector per
    channel) gives T_u(k) = sgn_u 2 [W_S (s^T u)(s^T b)/(N (k0 - k)) - W_S u_perp^T M_S^-1 b_perp/N
    + sum_{Pe, De} W_L u^T ((E - k) S_L - H_L)^-1 b_L/N], M_S = H - (E - k) S + Ss Ss^T, sgn +1 for delta psi, -1 for Q.
    Check (a) at check_k: the same from plain solves. Also the basis's limit lim k T_u = -sgn_u 2 sum_L W_L u^T S^-1 b/N.
    approx (run 85, NOTES.md section 101): the channels from he_2p_pk_approx.Channels (s refined by approximate
    solves) and check (a)'s plain solves approximate too, for ladders on which the ball solves fail (r2xq).
    extra (run 87, NOTES.md section 103): chan_for's `extra`, that many more powers on Phi's own exponent sets in
    every channel (he_2p_pk.Channels' extra), at the same Phi and delta psi; 0 builds exactly as before."""
    import he_2p_pk as pk
    import he_2p_pk_approx as pka
    mp.mp.dps = ea.DPS
    if others:      # the exponents paired with the channels' steep electron (chan_for's default: 3/5 and 2)
        C.chan_for.__defaults__ = (0, (), tuple(others))
    t0 = time.time()
    st = dp.State(omega)
    fb = dp.phi_basis(omega) + dp.steep_set(dladder, deg, max_c=max_c)
    raw = dp.raw_source(fb, st, workers)
    sh = dp.a_shift(fb, st, workers)
    sol = {"B": dp.solve(fb, st, raw), "A": dp.solve(fb, st, raw, [v[1] for v in sh])}
    t1 = time.time()
    steep = LADDERS[ladder]
    ch = (pka.Channels if approx else pk.Channels)(omega, prec=PREC, extra=extra, steep=steep)
    chan = C.chan_for(omega, SETS, extra, steep=steep)
    t2 = time.time()
    pair = (st.vec.V[1], st.vec.V[2])
    qv = q_vectors(chan, pair, QMON, workers=workers)
    qav, closed, _ = closed_q(st)
    a1 = a1_direct(st, fb, {k: r["c"] for k, r in sol.items()})
    t3 = time.time()
    out = {"omega": omega, "ladder": ladder, "others": list(C.chan_for.__defaults__[2]), "dpsi": f"{dladder}, deg {deg}, max_c {max_c}", "N_dpsi": len(fb),
           "channels": {L: len(b) for L, b in chan.items()}, "E2": {k: dp.fmt(r["E2"], 16) for k, r in sol.items()},
           "<Q>": mp.nstr(qav, 20), "T_Q(0) closed": mp.nstr(closed, 20),
           "A1 direct": {k: mp.nstr(v, 16) for k, v in a1.items()}}
    if approx:
        out["approx"] = True
    if extra:
        out["extra"] = extra
    with ch._ctx():
        N = ch.N
        src = {}
        for L, basis in chan.items():
            Bv = flint.arb_mat(C.source_matrix(L, basis, fb, "vel"))
            b = ch.data[L]["b"]
            u = {k: Bv * flint.arb_mat([[v] for v in r["c"]]) for k, r in sol.items()}
            u["Q"] = flint.arb_mat([[flint.arb(mp.nstr(v, ea.DPS + 5))] for v in qv[L]]) - flint.arb(mp.nstr(qav, ea.DPS + 5)) * b
            src[L] = u
        t4 = time.time()
        sgn = {"B": 1, "A": 1, "Q": -1}
        d = ch.data["S"]
        s_dot = {k: (d["s"].transpose() * src["S"][k])[0, 0] for k in sgn}
        perp = {k: src["S"][k] - d["Ss"] * s_dot[k] for k in sgn}
        WS = flint.arb(C.WEIGHTS["S"])
        resid = {k: 2 * sgn[k] * WS * s_dot[k] * d["c"] / N for k in sgn}
        out["k0"] = ch.k0.mid().str(20, radius=False)
        out["residue"] = {k: v.mid().str(16, radius=False) for k, v in resid.items()}
        lim = {k: flint.arb(0) for k in sgn}
        for L in chan:
            e = ch.data[L]
            y = e["S"].solve(e["b"], algorithm="approx")
            for k in sgn:
                lim[k] += -2 * sgn[k] * flint.arb(C.WEIGHTS[L]) * (src[L][k].transpose() * y)[0, 0] / N
        out["limit"] = {k: v.mid().str(16, radius=False) for k, v in lim.items()}
        table = []
        for kstr in ks:
            k = flint.arb(kstr)
            M = d["H"] - (ch.E - k) * d["S"] + d["Ss"] * d["Ss"].transpose()
            y = M.solve(d["bperp"], algorithm="approx")
            row = {k_: resid[k_] / (ch.k0 - k) - 2 * sgn[k_] * WS * (perp[k_].transpose() * y)[0, 0] / N for k_ in sgn}
            for L in ("Pe", "De"):
                e = ch.data[L]
                y = (e["H"] - (ch.E - k) * e["S"]).solve(e["b"], algorithm="approx")
                for k_ in sgn:
                    row[k_] += -2 * sgn[k_] * flint.arb(C.WEIGHTS[L]) * (src[L][k_].transpose() * y)[0, 0] / N
            entry = {"k": kstr, **{k_: v.mid().str(20, radius=False) for k_, v in row.items()}}
            if kstr == check_k:
                plain = {k_: flint.arb(0) for k_ in sgn}
                for L in chan:
                    e = ch.data[L]
                    M = e["H"] - (ch.E - k) * e["S"]
                    y = M.solve(e["b"], algorithm="approx") if approx else M.solve(e["b"])
                    for k_ in sgn:
                        plain[k_] += -2 * sgn[k_] * flint.arb(C.WEIGHTS[L]) * (src[L][k_].transpose() * y)[0, 0] / N
                entry["(a)"] = {k_: (row[k_] - plain[k_]).mid().str(3, radius=False) for k_ in sgn}
            table.append(entry)
            kk = mp.mpf(kstr)
            print(f"  k {kstr:>7}: T_d (B) {mp.nstr(mp.mpf(entry['B']), 14):>18}  T_d (A) {mp.nstr(mp.mpf(entry['A']), 14):>18}"
                  f"  T_Q {mp.nstr(mp.mpf(entry['Q']), 14):>18}   k P_pwf (B) {mp.nstr(kk * (mp.mpf(entry['B']) + mp.mpf(entry['Q'])), 14)}"
                  + (f"   (a) {entry['(a)']}" if "(a)" in entry else ""), flush=True)
        out["rows"] = table
    out["seconds"] = dict(dpsi=round(t1 - t0), channels=round(t2 - t1), q=round(t3 - t2), sources=round(t4 - t3),
                          rows=round(time.time() - t4))
    print(f"rows omega {omega}, channel ladder {ladder} {out['channels']}, delta psi N {len(fb)}: k0 {out['k0']}; "
          f"residues {out['residue']}; basis limits lim k T {out['limit']}; <Q> {out['<Q>']}, T_Q(0) closed "
          f"{out['T_Q(0) closed']}; A1's parts on Phi directly {out['A1 direct']}; seconds {out['seconds']}", flush=True)
    return out


if __name__ == "__main__":
    mp.mp.dps = ea.DPS
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "check":
        for om in (sys.argv[2:] or ["2"]):
            t0 = time.time()
            r = check_q1(int(om))
            print(f"(Q1) omega {om}, chan_for + steep (10, 3/5), (10, 2): "
                  f"{', '.join(f'{L} N {n} max rel {mp.nstr(v, 3)}' for L, (n, v) in r.items())}  "
                  f"({time.time() - t0:.0f} s)", flush=True)
            check_q2(int(om))
    elif cmd == "sabotage":
        sabotage()
    elif cmd == "qsplit":
        a = sys.argv[2:]
        q_split(int(a[0]), a[1] if len(a) > 1 else "r4", int(a[2]) if len(a) > 2 else 4)
    elif cmd == "rows":
        import json
        a = sys.argv[2:]
        oth = a[3].split(",") if len(a) > 3 else None
        r = rows(int(a[0]), a[1] if len(a) > 1 else "r4", int(a[2]) if len(a) > 2 else 4, others=oth)
        tag = "" if oth is None else "_o" + "_".join(o.replace("/", "") for o in oth)
        path = os.path.join(HERE, "he_2p_pwf_rows", f"{r['ladder']}_w{r['omega']}{tag}.json")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as fh:
            json.dump(r, fh, indent=1)
    else:
        raise SystemExit(__doc__)
