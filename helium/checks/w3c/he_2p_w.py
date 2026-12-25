"""W3c (blind checker), run 50: the source of P_L3's W term for 2³P in the even channels ³S, ³Pᵉ, ³Dᵉ, and an exact
by-parts identity that tests it together with the weights and normalizations (NOTES.md section 63). Model bases only: no
helium number, no rule, no integral over k.

P_L3's third term (YPP18 v3 `eq:PL3c`) for the 2³P state is -2 (k^2/10) <W (E - H - k)^-1 P>. With W = -i w and P = -i grad
the phases cancel, and YPP18's angular decomposition (he_2p_channels.py) gives

    <W G P> = sum_L W_L <Psi_L[w]|G_L|Psi_L[grad]> / N = -sum_L W_L b_L[w]^T (H_L - (E - k) S_L)^-1 b_L[vel] / N,

W_L = 1/3, 1/2, 1/4, N = sum_j <Phi^j|Phi^j> (everything divided by pi^2). The source functions of one P-state primitive,
Phi_f = r1 phi_f(1, 2) - r2 phi~_f (phi~_f = phi_f(2, 1)), derived and checked in ypp18_eq30.py ((E2), (E3); table W_TERMS,
alpha~ and beta~ by its exchange map, evaluated on phi~_f):

    ³S:  [6 r1^2 phi + r1^2 alpha + d beta](phi_f) - [6 r2^2 phi + r2^2 alpha~ + d beta~](phi~_f)
    ³Pᵉ: (r1 x r2) [-beta(phi_f) - beta~(phi~_f)]
    ³Dᵉ: P[t1] 2 alpha(phi_f) - P[t2] 2 alpha~(phi~_f) + P[t3] [beta(phi_f) - beta~(phi~_f)]

with alpha = r1 phi_1 - phi + (r1^2 + d - 2 r2^2) q, beta = r2 phi_2 + (r2^2 + d - 2 r1^2) q, q = phi_r/r, d = r1 . r2.

Identity (IW), from ypp18_eq30.py (E4) by parts: for the P-state primitives f, g,

    C + C^T = -5 M,   C = sum_L W_L B_L[w]^T S_L^-1 B_L[len],   M_fg = sum_j <Phi_f^j|(r1^2 + r2^2)|Phi_g^j> / pi^2,

exact (every entry) when the channel bases contain the length functions R (x) Phi_g (he_2p_channels.chan_for). M comes
from pstate.py's overlaps of the primitives with r1^2 and r2^2 moved into their powers (another code path); B_L[len] is
he_2p_channels's checked length source. A wrong coefficient in W_TERMS breaks (IW) (`sabotage`). (IW) sees only C + C^T,
so (WP) also checks the builder pointwise: SymPy applies w to explicit primitives and the three parts are compared at one
point (`check_builder_pointwise`). (W0) is (IW)'s k = 0 form on the shared 2³P states (`shared_state_w0`).

(WK) is <W G(k) P> pointwise with the 2³S pole deflated (`WChannels`, `w_pointwise`).

Run:  python helium/checks/w3c/he_2p_w.py [omega ...]   (WP, IW on two model bases, the sabotage cases, then the k = 0
                                                      identity (W0) on the shared 2³P states at these omega)
      python helium/checks/w3c/he_2p_w.py pointwise omega ...   ((WK) on the shared 2³P states)
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import he_2p_channels as hc  # noqa: E402
import ypp18_eq30 as yq  # noqa: E402
from he_2p_channels import DOT, R1SQ, R2SQ, WEIGHTS, _m, channel_matrices, p_basis_of  # noqa: E402
from pe import d1, d2, dr, lin, mono, mul  # noqa: E402
from pstate import build_components_p  # noqa: E402
from solver import Primitive  # noqa: E402
import de  # noqa: E402
import pe  # noqa: E402
import po  # noqa: E402

Q = flint.fmpq
POLY = {"1": mono(0, 0, 0), "r1sq": R1SQ, "r2sq": R2SQ, "d": DOT}


def _F(f, key):
    m = _m(f)
    if key == "phi":
        return m
    if key == "r1phi1":
        return mul(mono(1, 0, 0), d1(m, f.alpha))
    if key == "r2phi2":
        return mul(mono(0, 1, 0), d2(m, f.beta))
    if key == "q":
        return mul(dr(m), mono(0, 0, -1))
    raise KeyError(key)


def ab(f, name, half, table=None):
    """alpha or beta (half 1) or alpha~ or beta~ (half 2) of primitive f, as monomials (times f's exponential)."""
    tab = yq.W_TERMS if table is None else table
    t = tab[name] if half == 1 else [(c, yq.EXCHANGE[p], yq.EXCHANGE[F]) for c, p, F in tab[name]]
    return lin(*[(Q(c), mul(POLY[p], _F(f, F))) for c, p, F in t])


def w_sources(f, table=None):
    """{channel: source} of Phi_f in he_2p_channels's formats: S and Pe [(monos, ket)], De {kind: [(monos, ket)]}."""
    ft = f.swapped()
    a1, b1 = ab(f, "alpha", 1, table), ab(f, "beta", 1, table)
    a2, b2 = ab(ft, "alpha", 2, table), ab(ft, "beta", 2, table)
    s1 = lin((6, mul(R1SQ, _m(f))), (1, mul(R1SQ, a1)), (1, mul(DOT, b1)))
    s2 = lin((6, mul(R2SQ, _m(ft))), (1, mul(R2SQ, a2)), (1, mul(DOT, b2)))
    return {"S": [(s1, f), (lin((-1, s2)), ft)],
            "Pe": [(lin((-1, b1)), f), (lin((-1, b2)), ft)],
            "De": {1: [(lin((2, a1)), f)], 2: [(lin((-2, a2)), ft)], 3: [(b1, f), (lin((-1, b2)), ft)]}}


def _max_power(basis):
    return max((p.a + p.b + p.c) for p in (b[1] if isinstance(b, tuple) else b for b in basis))


def w_source_matrix(channel, basis, p_basis, table=None):
    """B[n, f] = <channel function n | W source of Phi_f> / pi^2 (exact), integrated as he_2p_channels.source_matrix."""
    mp = max(_max_power(basis), _max_power(p_basis)) + 8
    n, m = len(basis), len(p_basis)
    B = flint.fmpq_mat(n, m)
    srcs = [w_sources(f, table)[channel] for f in p_basis]
    if channel in ("S", "Pe"):
        el = po.Elements(mp) if channel == "S" else pe.Elements(mp)
        for i, g in enumerate(basis):
            for j, src in enumerate(srcs):
                B[i, j] = 2 * sum((el.integral(g, monos, ket) for monos, ket in src), Q(0))
    else:
        el = de.Elements(mp)
        for i, (ka, g) in enumerate(basis):
            for j, src in enumerate(srcs):
                tot = Q(0)
                for c, parts in src.items():
                    for monos, ket in parts:
                        tot += el.integral(g, de.CONTRACTIONS[(ka, c)], monos, ket)
                B[i, j] = 2 * tot
    return B


def r2sum_matrix(p_basis):
    """M_fg = sum_j <Phi_f^j|(r1^2 + r2^2)|Phi_g^j> / pi^2 = 6 [S(f, g with a + 2) + S(f, g with b + 2)] (pstate.py)."""
    n = len(p_basis)
    up_a = [Primitive(g.a + 2, g.b, g.c, g.alpha, g.beta) for g in p_basis]
    up_b = [Primitive(g.a, g.b + 2, g.c, g.alpha, g.beta) for g in p_basis]
    S = build_components_p(list(p_basis) + up_a + up_b)[0]
    M = flint.fmpq_mat(n, n)
    for i in range(n):
        for j in range(n):
            M[i, j] = 6 * (S[i, n + j] + S[i, 2 * n + j])
    return M


def identity_iw(p_basis, chan, table=None):
    """(IW): returns (max |(C + C^T + 5 M)_fg|, max |5 M_fg|, {L: C_L}) on these primitives and channel bases."""
    n = len(p_basis)
    C = flint.fmpq_mat(n, n)
    parts = {}
    for L, basis in chan.items():
        _, S = channel_matrices(L, basis)
        Bw = w_source_matrix(L, basis, p_basis, table)
        Bl = hc.source_matrix(L, basis, p_basis, "len")
        CL = WEIGHTS[L] * (Bw.transpose() * S.solve(Bl))
        parts[L] = CL
        C += CL
    M = r2sum_matrix(p_basis)
    R = C + C.transpose() + 5 * M
    worst = max(abs(R[i, j]) for i in range(n) for j in range(n))
    scale = max(abs(5 * M[i, j]) for i in range(n) for j in range(n))
    return worst, scale, parts


def shared_state_w0(omega, prec=384):
    """The k = 0 identity of the W term on the shared 2³P state at omega (states.solve_state), on channel bases that
    contain its length functions (he_2p_channels.chan_for): per channel the solve form -W_L b_w^T (H - E S)^-1 b_vel / N
    and the mixed form W_L b_w^T S^-1 l / N. With P = i[H, R], G(0) P Phi = -i R Phi on the span, so for an exact state
    <W G(0) P> = <w^i Phi^j|R^i Phi^j>/N, and by (IW) the mixed forms sum to -(5/2) x^T M x / N = -(5/2) <r1^2 + r2^2>
    exactly for any x; the solve forms differ from the mixed ones by the state's own error only. Returns (state, rows,
    the mixed sum, -(5/2) <r1^2 + r2^2>)."""
    from states import STATE_SETUPS, solve_state
    sets = STATE_SETUPS["2^3P"]["sets"]
    st = solve_state("2^3P", omega, prec=prec)
    pb = st.basis
    chan = hc.chan_for(omega, sets)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    rows = {}
    try:
        xa = flint.arb_mat([[v] for v in st.x])
        N = 6 * st.s
        E = st.energy
        mixed_sum = flint.arb(0)
        for L, basis in chan.items():
            t0 = time.time()
            H, S = channel_matrices(L, basis)
            Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
            bw = flint.arb_mat(w_source_matrix(L, basis, pb)) * xa
            bv = flint.arb_mat(hc.source_matrix(L, basis, pb, "vel")) * xa
            l_ = flint.arb_mat(hc.source_matrix(L, basis, pb, "len")) * xa
            solve0 = -WEIGHTS[L] * (bw.transpose() * (Ha - E * Sa).solve(bv))[0, 0] / N
            mixed = WEIGHTS[L] * (bw.transpose() * Sa.solve(l_))[0, 0] / N
            mixed_sum += mixed
            rows[L] = dict(n=len(basis), solve0=solve0, mixed=mixed, sec=time.time() - t0)
        target = -flint.arb(5) / 2 * (xa.transpose() * flint.arb_mat(r2sum_matrix(pb)) * xa)[0, 0] / N
    finally:
        flint.ctx.prec = old
    return st, rows, mixed_sum, target


def check_builder_pointwise(cases=((0, 0, 0, "1", "2"), (1, 0, 1, "3/5", "2"), (2, 1, 2, "5/2", "1/3"),
                                   (0, 2, 1, "7/4", "9/8")), digits=40):
    """(WP) The builder's source functions against w applied directly by SymPy to the explicit primitive
    Phi_f^j = r1^j phi_f(1, 2) - r2^j phi_f(2, 1), phi_f = r1^a r2^b r^c e^(-alpha r1 - beta r2), at a fixed point in general
    position: the trace (³S), eps . (³Pᵉ, against (r1 x r2) times the builder's scalar) and the symmetric traceless part
    (³Dᵉ, against sum_c P[t_c] s_c). Independent of W_TERMS' SymPy checks and of every integral; it tests the halves and
    signs, which (IW) sees only through C + C^T. Returns the largest |difference| over all cases and components."""
    import sympy as sp
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    R1, R2 = sp.Matrix(X[0:3]), sp.Matrix(X[3:6])
    r1, r2, r = sp.sqrt(R1.dot(R1)), sp.sqrt(R2.dot(R2)), sp.sqrt((R1 - R2).dot(R1 - R2))
    point = dict(zip(X, (sp.Rational(3, 10), sp.Rational(-7, 10), sp.Rational(11, 10), sp.Rational(-13, 10),
                         sp.Rational(2, 5), sp.Rational(9, 10))))

    def dl(i, j):
        return 1 if i == j else 0

    def M(Rv, i, j):
        return 2 * dl(i, j) * Rv.dot(Rv) - Rv[i] * Rv[j]

    def w(expr, i):
        return sum(M(R1, l, i) * sp.diff(expr, X[l]) + M(R2, l, i) * sp.diff(expr, X[3 + l]) for l in range(3))

    def rat(v):
        return sp.Rational(int(v.p), int(v.q))

    def val(monos, ket):
        poly = sum(rat(v) * r1 ** p * r2 ** q * r ** s_ for (p, q, s_), v in monos.items())
        return poly * sp.exp(-rat(ket.alpha) * r1 - rat(ket.beta) * r2)

    def num(e):
        return sp.N(e.subs(point), digits)

    worst = sp.Integer(0)
    cross = R1.cross(R2)
    t = {1: {(i, j): R1[i] * R1[j] for i in range(3) for j in range(3)},
         2: {(i, j): R2[i] * R2[j] for i in range(3) for j in range(3)},
         3: {(i, j): R1[i] * R2[j] + R2[i] * R1[j] for i in range(3) for j in range(3)}}
    pt = {c: yq.DO.traceless(tc, 2) for c, tc in t.items()}
    for a, b, c, al, be in cases:
        al, be = sp.Rational(al), sp.Rational(be)
        f = Primitive(a, b, c, Q(int(al.p), int(al.q)), Q(int(be.p), int(be.q)))
        phi12 = r1 ** a * r2 ** b * r ** c * sp.exp(-al * r1 - be * r2)
        phi21 = r2 ** a * r1 ** b * r ** c * sp.exp(-al * r2 - be * r1)
        Phi = [R1[j] * phi12 - R2[j] * phi21 for j in range(3)]
        act = {(i, j): w(Phi[j], i) for i in range(3) for j in range(3)}
        tr = sum(act[(i, i)] for i in range(3))
        src = w_sources(f)
        diffs = [num(tr - sum(val(m_, k) for m_, k in src["S"]))]
        spe = sum(val(m_, k) for m_, k in src["Pe"])
        for m in range(3):
            v = sum(yq.eps(m, i, j) * act[(i, j)] for i in range(3) for j in range(3))
            diffs.append(num(v - cross[m] * spe))
        sde = {kc: sum(val(m_, k) for m_, k in parts) for kc, parts in src["De"].items()}
        for i in range(3):
            for j in range(3):
                v = act[(i, j)] + act[(j, i)] - sp.Rational(2, 3) * dl(i, j) * tr
                diffs.append(num(v - sum(pt[kc][(i, j)] * sde[kc] for kc in sde)))
        scale = max(abs(num(tr)), sp.Integer(1))
        worst = max([worst] + [abs(d) / scale for d in diffs])
    return worst


class WChannels:
    """<W G(k) P> of the shared 2³P state at omega, pointwise in k, with the 2³S pole of the ³S channel deflated as
    he_2p_pk.Channels does for P(k) (NOTES.md section 49), on the same channel bases and the same deflation vector s:

        -W_S b_w^T M(k)^-1 b_v / N = A_w/(k0 - k) - W_S b_w,perp^T y(k) / N,   A_w = W_S c_w c_v / N,

    c = s^T b, b_perp = b - S s c, y(k) = (M(k) + mu S s s^T S)^-1 b_v,perp (no pole); the ³Pᵉ and ³Dᵉ channels by plain
    solves. P_L3's W term is -(k^2/5) <W G P>. Pointwise values only: no integral over k."""

    def __init__(self, omega, prec=384, steep=()):
        import he_2p_pk as pk
        from states import STATE_SETUPS
        self.ch = ch = pk.Channels(omega, prec=prec, steep=steep)
        self.prec, self.k0, self.N, self.E = prec, ch.k0, ch.N, ch.E
        chan = hc.chan_for(omega, STATE_SETUPS["2^3P"]["sets"], steep=steep)
        with ch._ctx():
            xa = flint.arb_mat([[v] for v in ch.st.x])
            for L, basis in chan.items():
                if len(basis) != ch.data[L]["n"]:
                    raise AssertionError("channel bases differ from he_2p_pk's")
                ch.data[L]["bw"] = flint.arb_mat(w_source_matrix(L, basis, ch.st.basis)) * xa
            d = ch.data["S"]
            d["cw"] = (d["s"].transpose() * d["bw"])[0, 0]
            d["bwperp"] = d["bw"] - d["Ss"] * d["cw"]
            self.Aw = WEIGHTS["S"] * d["cw"] * d["c"] / self.N

    def plain(self, L, k):
        with self.ch._ctx():
            d = self.ch.data[L]
            M = d["H"] - (self.E - k) * d["S"]
            return -WEIGHTS[L] * (d["bw"].transpose() * M.solve(d["b"]))[0, 0] / self.N

    def s_smooth(self, k, mu=1):
        with self.ch._ctx():
            d = self.ch.data["S"]
            M = d["H"] - (self.E - k) * d["S"] + mu * d["Ss"] * d["Ss"].transpose()
            y = M.solve(d["bperp"])
            return -WEIGHTS["S"] * (d["bwperp"].transpose() * y)[0, 0] / self.N

    def total(self, k, at_pole=False):
        """(pole part A_w/(k0 - k), or None when at_pole, and the smooth part)."""
        with self.ch._ctx():
            smooth = self.s_smooth(k) + self.plain("Pe", k) + self.plain("De", k)
            return (None if at_pole else self.Aw / (self.k0 - k)), smooth

    def large_k_limit(self):
        """lim -k <W G P> on the basis: sum_L W_L b_w^T S^-1 b_v / N."""
        with self.ch._ctx():
            return sum((WEIGHTS[L] * (d["bw"].transpose() * d["S"].solve(d["b"]))[0, 0] / self.N
                        for L, d in self.ch.data.items()), flint.arb(0))


def w_pointwise(omega, ks=("0", "1/10", "1", "10", "100", "1000", "10000"), delta="1e-12"):
    """Checks of WChannels on the shared state: (a) deflated = plain at each k; (b) A_w from plain solves at k0 -+ delta;
    (c) the k = 0 value equals the solve forms of (W0); (d) -k <W G P> against its large-k limit."""
    wc = WChannels(omega)
    with wc.ch._ctx():
        out = dict(n_p=len(wc.ch.st.basis), k0=wc.k0, Aw=wc.Aw, rows=[])
        dl = flint.arb(delta)
        side = [(wc.k0 - k) * wc.plain("S", k) for k in (wc.k0 - dl, wc.k0 + dl)]
        out["Aw_plain"] = (side[0] + side[1]) / 2
        for name in ks:
            k = flint.arb(flint.fmpq(*[int(v) for v in (name.split("/") + ["1"])[:2]]))
            pole, smooth = wc.total(k)
            plain = sum((wc.plain(L, k) for L in ("S", "Pe", "De")), flint.arb(0))
            out["rows"].append(dict(k=name, total=pole + smooth, smooth=smooth, plain=plain))
        out["limit"] = wc.large_k_limit()
        st, rows, msum, target = shared_state_w0(omega)
        out["w0_solve"] = sum((r["solve0"] for r in rows.values()), flint.arb(0))
    return out


def print_pointwise(omegas):
    for om in omegas:
        t = time.time()
        o = w_pointwise(om)
        print(f"(WK) shared 2³P at omega {om} (N_P {o['n_p']}): k0 = {o['k0'].str(12)}; A_w = W_S c_w c_v/N = "
              f"{o['Aw'].str(15)}, from plain solves at k0 -+ 1e-12: {o['Aw_plain'].str(15)}; k = 0 value minus (W0)'s "
              f"solve form: {(o['rows'][0]['total'] - o['w0_solve']).str(3)}; large-k limit sum_L W_L b_w^T S^-1 b_v/N = "
              f"{o['limit'].str(12)}  ({time.time() - t:.1f} s)", flush=True)
        for r in o["rows"]:
            num_, _, den = r["k"].partition("/")
            kk = flint.arb(int(num_)) / int(den or 1)
            tail = f"  -k <W G P> {(-kk * r['total']).str(12)}" if r["k"] != "0" else ""
            print(f"    k {r['k']:>6}: <W G P> {r['total'].str(15)}  deflated - plain {(r['total'] - r['plain']).str(3)}"
                  f"{tail}", flush=True)


SETS = [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))]


def sabotage_tables():
    """W_TERMS with one coefficient changed, one case per term of alpha and beta."""
    out = []
    for name in ("alpha", "beta"):
        for k in range(len(yq.W_TERMS[name])):
            tab = {nm: list(v) for nm, v in yq.W_TERMS.items()}
            c, p, F = tab[name][k]
            tab[name][k] = (c + 1, p, F)
            out.append((f"{name} term {k} ({c} {p} {F} -> {c + 1})", tab))
    return out


def main(argv=()):
    if argv and argv[0] == "pointwise":
        print_pointwise([int(a) for a in argv[1:]])
        return
    t = time.time()
    wp = check_builder_pointwise()
    print(f"(WP) builder against SymPy's w on explicit primitives (4 primitives, one point, 13 components each): "
          f"max relative |difference| = {float(wp):.3g}  ({time.time() - t:.1f} s)", flush=True)
    if wp > 1e-30:
        raise AssertionError("(WP) fails")
    cases = [("omega 1, sets (3/5, 2) and (5/2, 5/2)", 1, SETS), ("omega 2, set (1, 2)", 2, [(Fraction(1), Fraction(2))])]
    for label, om, sets in cases:
        t = time.time()
        pb = p_basis_of(om, sets)
        chan = hc.chan_for(om, sets)
        worst, scale, parts = identity_iw(pb, chan)
        sizes = ", ".join(f"{L} {len(b)}" for L, b in chan.items())
        print(f"(IW) {label}: {len(pb)} P primitives; channels {sizes}; max |C + C^T + 5M| = {worst} "
              f"(max |5M| = {float(scale.p) / float(scale.q):.6g})  ({time.time() - t:.1f} s)", flush=True)
        if worst != 0:
            raise AssertionError("(IW) fails")
    pb = p_basis_of(1, SETS)
    chan = hc.chan_for(1, SETS)
    for label, tab in ([] if "nosabotage" in argv else sabotage_tables()):
        worst, scale, _ = identity_iw(pb, chan, tab)
        print(f"(IW) sabotage, {label}: max |C + C^T + 5M| = {float(worst.p) / float(worst.q):.3g}"
              f" ({'caught' if worst != 0 else 'NOT CAUGHT'})", flush=True)
        if worst == 0:
            raise AssertionError(f"sabotage not caught: {label}")
    for om in [int(a) for a in argv if a.isdigit()]:
        t = time.time()
        st, rows, msum, target = shared_state_w0(om)
        print(f"(W0) shared 2³P at omega {om} (N_P {len(st.basis)}, E = {st.energy.str(15)}):", flush=True)
        ssum = sum((r["solve0"] for r in rows.values()), flint.arb(0))
        for L, r in rows.items():
            print(f"    {L:2s} (N {r['n']}): k = 0 solve {r['solve0'].str(12)}  mixed {r['mixed'].str(12)}  "
                  f"difference {(r['solve0'] - r['mixed']).str(3)}  ({r['sec']:.1f} s)", flush=True)
        print(f"    sum: solve {ssum.str(12)}, mixed {msum.str(15)}; -(5/2)<r1^2 + r2^2> = {target.str(15)}; "
              f"mixed - that = {(msum - target).str(3)}; solve - that = {(ssum - target).str(3)}"
              f"  ({time.time() - t:.1f} s)", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
