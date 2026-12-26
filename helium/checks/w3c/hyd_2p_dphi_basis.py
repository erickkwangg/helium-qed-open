"""W3c run 79: the 2p electron's dphi on finite bases with and without steep functions, in the one-electron model
(hydrogen-like 2p): how an error eps = dphi_basis - dphi moves A1, the rows' 1/k^2 term D and appendix A's printed T1
(helium/checks/w3c/NOTES.md section 94). One electron only: no helium number, no value of E_L1.

Section 93 (run 78) found that steep functions on the 2p electron in delta psi's basis move the helium rows' D-type
term by about twice T2's change. For one electron the exact dphi of 2p is known (section 90, run 75:
hyd_2p_pl1_tail.dphi_2p, dphi = g phi with g = Z/(2r) - (Z^2/3) ln r - Z^3 r/48 + d), so what a finite basis does
can be measured against exact values.

The identity (`identity`, SymPy). For phi an exact eigenfunction, (H - E) grad phi = -(grad V) phi, so for any eps
with finite integrals
    2<grad eps|(H - E) grad phi> = -2<grad eps|(grad V) phi> = 2<eps|div((grad V) phi)>
                                 = 8 pi Z <eps|delta3(r) phi> + 2Z <eps|K phi>,      K = (r/r^3) . grad,
because div grad V = 4 pi Z delta3(r) and grad V . grad = Z K for V = -Z/r. On 2p, phi(0) = 0. So an error eps moves
the rows' D (the 1/k^2 coefficient of dphi's part 2<grad dphi|G(k)|grad phi>/N, G = -1/k + (H - E)/k^2 - ...) by
+2Z<eps|K phi>/N, and appendix A's T1 = -2Z<dphi_A|K phi>/N by -2Z<eps|K phi>/N: equal and opposite. The gap
(rows' D - printed D1) moves by twice T1's change. `identity` checks the two sides on the exact dphi in SymPy (the
rows' dphi part of D1 from section 90's channel split, against 2Z<dphi|K phi>/N) and checks the operator algebra on a
generic function.

The bases (`bases`): Phi's analogue CORE = {x^m r^n e^(-r Z/2): n = 0..7}, then the steep rungs of run 77's psteep
ladder r4 (kappa = 8 * 4^j, j = 0..6, up to 32 768) with degree 3 (x^m r^n e^(-kappa r), n = 0..3) added one rung at a
time. On each, dphi_basis solves (E - H) dphi = (H4 - E4) phi by a bordered Galerkin solve (<phi|dphi> = 0), in FLINT
balls at PREC bits.

For each basis (`table`): dA1 = -2<grad eps|grad phi>/N, dT1 = -2Z<eps|K phi>/N, dD by the channel split
2 sum_l W_l <u_l(grad eps)|(H - E) u_l(grad phi)>/N (section 90's split), its identity value -dT1, and the rows'
W(k) = k[k dT_d(k) - dA1] with dT_d(k) = 2<grad eps|G(k)|grad phi>/N on section 90's ladder L240 (check L200), at
half decades from 10 to 1e11, so that W's approach to dD can be read on the helium window (100, 1e5) and beyond.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/hyd_2p_dphi_basis.py            (output hyd_2p_dphi_basis_output.txt)
"""
import functools
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

import hyd_2p_pl1_tail as tp  # noqa: E402
import hyd_2p_tail as h2  # noqa: E402

r = h2.r
PREC = 400
ZDEF = 2
CORE_N = 8
RUNGS = tuple(8 * 4 ** j for j in range(7))
DEG = 3
KS = tuple(sp.Integer(10) ** (sp.Rational(p, 2)) for p in range(2, 23))       # 10 .. 1e11, half decades
WINDOW = (100, 100000)


# --- exact pieces (SymPy) ---------------------------------------------------------------------------------------------

def identity(Z=ZDEF):
    """The identity of the docstring, exact: (a) on a generic radial h, div((grad V) S_1 h) = Z S_1 (h + r h')/r^3 away
    from 0 (no delta term on S_1 h); (b) on the exact dphi of 2p, the rows' dphi part of D1 (section 90's channel split,
    2 sum_l W_l pair(u_l(grad dphi), (H - E) u_l(grad phi))/N) equals 2Z<dphi|K phi>/N, and T1's dphi part is its
    negative. Returns the exact values."""
    Zs = sp.Integer(Z)
    h = sp.Function("h")
    x, y, z = sp.symbols("x y z", real=True)
    R = sp.sqrt(x ** 2 + y ** 2 + z ** 2)
    F = x * h(R)                                        # S_1 h, m = x
    V = -Zs / R
    div = sum(sp.diff(sp.diff(V, q) * F, q) for q in (x, y, z))
    lapV = sum(sp.diff(V, q, 2) for q in (x, y, z))
    K = sum(q * sp.diff(F, q) for q in (x, y, z)) / R ** 3          # (r/r^3) . grad F
    res_a = sp.simplify(div - lapV * F - Zs * K)
    rho = sp.Symbol("rho", positive=True)
    kf = K * R ** 3 / x                                             # r . grad (x h)/x = h + r h'
    kf = sp.simplify(kf.subs(R, rho).doit().subs(x ** 2, rho ** 2 - y ** 2 - z ** 2))
    st = tp.state("2p", Z)
    beta, E, N = st["beta"], st["E"], st["N"]
    f = sp.exp(-beta * r)
    rows_d = 0
    for l, (w, df, dd, uf) in st["ch"].items():
        hf = tp.split(-h2.a_op(uf, l, Zs, E), beta)
        rows_d += 2 * w * tp.pair(dd, hf, l, 2 * beta)
    rows_d = sp.nsimplify(sp.expand(rows_d / N))
    kphi = tp.split((f + r * sp.diff(f, r)) / r ** 3, beta)
    k_d = sp.nsimplify(sp.expand(2 * Zs * tp.pair(tp.split(st["g"] * f, beta), kphi, 1, 2 * beta) / N))
    a1 = sp.nsimplify(sp.expand(-2 * tp.pair(tp.split(sp.diff(st["g"] * f, r), beta), tp.split(sp.diff(f, r), beta), 1,
                                             2 * beta) / N))
    # why dA1 = 0 on any basis that holds phi and x r e^(-beta r): (E - H)(x r e^(-beta r)) = (2/r - beta) phi, and
    # <grad eps|grad phi> = 2E<eps|phi> + 2Z<eps|phi/r>, both zero by <phi|eps> = 0 and Galerkin orthogonality
    a1_reason = sp.simplify(h2.a_op(r * f, 1, Zs, E) - (2 / r - beta) * f)
    return {"lapV": sp.simplify(lapV), "residual (a)": res_a, "r.grad(x h)/x": kf,
            "(E-H)(x r f) - (2/r - beta) phi": a1_reason, "rows D dphi part": rows_d, "2Z<dphi|K phi>/N": k_d,
            "T1 dphi part": -k_d, "A1 dphi part": a1, "A1 exact": tp.exact_constants("2p", Z)["A1"]}


def identity2():
    """The two-electron operator step behind the identity, for P = grad_1 + grad_2 and V = -Z/r1 - Z/r2 + 1/r12, on a
    generic F(r1, r2) away from the coalescence points (SymPy): P(1/r12) = 0, P^2 V = 0 there (its delta terms are
    4 pi Z [delta3(r1) + delta3(r2)]; the r12 parts cancel), and
        P . ((P V) F) = Z (K1 + K2) F + Z [(r1/r1^3) . grad_2 + (r2/r2^3) . grad_1] F,   K_i = (r_i/r_i^3) . grad_i.
    So for an exact eigenfunction Phi and any eps, 2<P eps|(H - E) P Phi> = -2Z<eps|(K1 + K2) Phi> ... with the sign
    of the docstring: the rows' D moves by -dT2 + X + Delta,
    X = 2Z<eps|[(r1/r1^3) . grad_2 + (r2/r2^3) . grad_1] Phi>/N,
    Delta = 8 pi Z <eps|[delta3(r1) + delta3(r2)] Phi>/N. In one electron X = Delta = 0 (2p: phi(0) = 0)."""
    Zs = sp.Symbol("Z", positive=True)
    c1 = sp.symbols("x1 y1 z1", real=True)
    c2 = sp.symbols("x2 y2 z2", real=True)
    r1 = sp.sqrt(sum(q ** 2 for q in c1))
    r2 = sp.sqrt(sum(q ** 2 for q in c2))
    r12 = sp.sqrt(sum((a - b) ** 2 for a, b in zip(c1, c2)))
    F = sp.Function("F")(*c1, *c2)
    V = -Zs / r1 - Zs / r2 + 1 / r12
    P = lambda f, a: sp.diff(f, c1[a]) + sp.diff(f, c2[a])
    p_r12 = [sp.simplify(P(1 / r12, a)) for a in range(3)]
    p2v = sp.simplify(sum(P(P(V, a), a) for a in range(3)))
    lhs = sum(P(P(V, a) * F, a) for a in range(3))
    K1 = sum(c1[a] * sp.diff(F, c1[a]) for a in range(3)) / r1 ** 3
    K2 = sum(c2[a] * sp.diff(F, c2[a]) for a in range(3)) / r2 ** 3
    X = (sum(c1[a] * sp.diff(F, c2[a]) for a in range(3)) / r1 ** 3
         + sum(c2[a] * sp.diff(F, c1[a]) for a in range(3)) / r2 ** 3)
    res = sp.simplify(lhs - p2v * F - Zs * (K1 + K2) - Zs * X)
    control = sp.simplify(lhs - p2v * F - Zs * (K1 + K2)) != 0          # without X the step fails
    return {"P(1/r12)": p_r12, "P^2 V": p2v, "residual": res, "control without X fails": control}


# --- finite bases, in FLINT balls -------------------------------------------------------------------------------------

def _q(x):
    x = sp.nsimplify(x)
    return flint.arb(int(x.p)) / flint.arb(int(x.q))


def _g(m):
    """Gamma(m) for an integer m >= 1, as an arb."""
    return flint.arb(m).gamma()


def mom(m, s):
    """Int_0^inf r^m e^(-s r) dr = m!/s^(m+1), m > -1 an integer."""
    assert m > -1, m
    return _g(m + 1) / s ** (m + 1)


def bases(Z=ZDEF):
    """{name: [(a, b), ...]}: h = r^a e^(-b r) (b an exact rational) for CORE and CORE plus rungs 0..j."""
    beta = sp.Rational(Z, 2)
    core = [(n, beta) for n in range(CORE_N)]
    out = {"core": core}
    for j in range(len(RUNGS)):
        out["core+%d" % RUNGS[j]] = core + [(n, sp.Integer(k)) for k in RUNGS[:j + 1] for n in range(DEG + 1)]
    return out


def _deriv(comps):
    """h' for h = sum c r^a e^(-b r): as [(c, a, b)] (terms with a zero coefficient dropped)."""
    out = []
    for c, a, b in comps:
        if a:
            out.append((c * a, a - 1, b))
        out.append((-c * _q(b), a, b))
    return out


def _int(comps1, comps2, extra):
    """Int r^extra h1 h2 dr for two sums of r^a e^(-b r) terms."""
    tot = flint.arb(0)
    for c1, a1, b1 in comps1:
        for c2, a2, b2 in comps2:
            tot += c1 * c2 * mom(a1 + a2 + extra, _q(b1) + _q(b2))
    return tot


def _src_comps(Z):
    """(H4 - E4) phi's radial part (pointwise -lap^2 phi/8 - E4 phi, section 90) as [(c, p, beta)]."""
    beta = sp.Rational(Z, 2)
    f = sp.exp(-beta * r)
    E4 = tp.dphi_2p(Z)[1]
    src = -tp.lap(tp.lap(f, 1), 1) / 8 - E4 * f
    sp_ = tp.split(src, beta)
    assert all(j == 0 for (p, j) in sp_)
    return [(_q(q), p, beta) for (p, j), q in sp_.items()]


def solve_dphi(basis, Z=ZDEF):
    """dphi on the basis by the bordered Galerkin solve; returns [(c, a, b)] (phi is basis[0])."""
    Zq = flint.arb(Z)
    E = _q(sp.Rational(-Z * Z, 8))
    n = len(basis)
    one = [[(flint.arb(1), a, b)] for a, b in basis]
    dv = [_deriv(c) for c in one]
    M = flint.arb_mat(n + 1, n + 1)
    rhs = flint.arb_mat(n + 1, 1)
    src = _src_comps(Z)
    for i in range(n):
        for j in range(n):
            S = _int(one[i], one[j], 4)
            T = _int(dv[i], dv[j], 4) / 2
            V = -Zq * _int(one[i], one[j], 3)
            M[i, j] = E * S - T - V
        M[i, n] = _int(one[i], one[0], 4)
        M[n, i] = M[i, n]
        rhs[i, 0] = _int(one[i], src, 4)
    x = M.solve(rhs)
    return [(x[i, 0], a, b) for i, (a, b) in enumerate(basis)], x[n, 0]


@functools.lru_cache(maxsize=None)
def exact_parts(Z=ZDEF):
    """The exact dphi's <grad dphi|grad phi>, <dphi|K phi> and channel-split D numerator, as SymPy numbers (no N)."""
    st = tp.state("2p", Z)
    beta, E = st["beta"], st["E"]
    f = sp.exp(-beta * r)
    gf = st["g"] * f
    gg = tp.pair(tp.split(sp.diff(gf, r), beta), tp.split(sp.diff(f, r), beta), 1, 2 * beta)
    gk = tp.pair(tp.split(gf, beta), tp.split((f + r * sp.diff(f, r)) / r ** 3, beta), 1, 2 * beta)
    dn = 0
    for l, (w, df, dd, uf) in st["ch"].items():
        dn += 2 * w * tp.pair(dd, tp.split(-h2.a_op(uf, l, sp.Integer(Z), E), beta), l, 2 * beta)
    return {"gg": sp.expand(gg), "gk": sp.expand(gk), "dn": sp.expand(dn), "N": st["N"]}


def _chan_u(comps, l):
    """u_l(grad (x^m h)) for h = sum c r^a e^(-b r): l = 0: h + r h'/3; l = 2: h'/r (section 90's split)."""
    hp = _deriv(comps)
    if l == 0:
        return list(comps) + [(c / 3, a + 1, b) for c, a, b in hp]
    return [(c, a - 1, b) for c, a, b in hp]


def basis_parts(comps, Z=ZDEF):
    """<grad h|grad phi>, <h|K phi> and the channel-split D numerator for dphi_basis = x^m h (arb; no N)."""
    st = tp.state("2p", Z)
    beta, E = st["beta"], st["E"]
    f = sp.exp(-beta * r)
    fc = [(flint.arb(1), 0, beta)]
    gg = _int(_deriv(comps), _deriv(fc), 4)
    kphi = [(_q(q), p, beta) for (p, j), q in tp.split((f + r * sp.diff(f, r)) / r ** 3, beta).items()]
    gk = _int(comps, kphi, 4)
    dn = flint.arb(0)
    for l, (w, df, dd, uf) in st["ch"].items():
        hf = [(_q(q), p, beta) for (p, j), q in tp.split(-h2.a_op(uf, l, sp.Integer(Z), E), beta).items()]
        dn += 2 * _q(w) * _int(_chan_u(comps, l), hf, 2 * l + 2)
    return {"gg": gg, "gk": gk, "dn": dn}


def ladder_source(comps, l, zetas):
    """Int r^(2l+2) e^(-zeta_i r) u_l(grad dphi_basis) dr on the ladder, as an arb column."""
    u = _chan_u(comps, l)
    v = flint.arb_mat(len(zetas), 1)
    for i, zt in enumerate(zetas):
        tot = flint.arb(0)
        for c, a, b in u:
            tot += c * mom(a + 2 * l + 2, zt + _q(b))
        v[i, 0] = tot
    return v


def table(Z=ZDEF, ladder="L240", ks=KS, prec=PREC, names=None):
    """Per basis: dA1, dT1, dD (channel split), -dT1 (identity), W(k) on the ladder; and the exact dphi's values."""
    out = {"Z": Z, "ladder": ladder, "rows": {}}
    ex = exact_parts(Z)
    with tp.h2._prec(prec):
        N = _q(ex["N"])
        exg, exk, exd = (tp.arb_of(ex[key]) for key in ("gg", "gk", "dn"))
        t0 = time.time()
        R = tp.Rows("2p", Z, tp.LADDERS[ladder], prec=prec)
        out["build s"] = time.time() - t0
        bs = bases(Z)
        if names is not None:
            bs = {key: bs[key] for key in names}
        sols = {}
        for name, basis in bs.items():
            comps, lam = solve_dphi(basis, Z)
            bp = basis_parts(comps, Z)
            dA1 = -2 * (bp["gg"] - exg) / N
            dT1 = -2 * flint.arb(Z) * (bp["gk"] - exk) / N
            dD = (bp["dn"] - exd) / N
            srcs = {l: ladder_source(comps, l, R.zetas) for l in R.ch}
            sols[name] = {"dA1": dA1, "dT1": dT1, "dD": dD, "lambda": lam, "srcs": srcs, "n": len(basis)}
        Er = R.E
        Ws = {name: [] for name in sols}
        for k in ks:
            ka = tp.arb_of(k)
            xs = {}
            for l, e in R.ch.items():
                M = e["H"] + (ka - Er) * e["S"]
                xs[l] = M.solve(e["cf"])
            td_ex = sum((-2 * e["w"] * sum((e["cd"][i, 0] * xs[l][i, 0] for i in range(R.n)), flint.arb(0))
                         for l, e in R.ch.items()), flint.arb(0)) / N
            for name, s in sols.items():
                td = sum((-2 * e["w"] * sum((s["srcs"][l][i, 0] * xs[l][i, 0] for i in range(R.n)), flint.arb(0))
                          for l, e in R.ch.items()), flint.arb(0)) / N
                Ws[name].append((k, ka * (ka * (td - td_ex) - s["dA1"])))
        for name, s in sols.items():
            out["rows"][name] = {"n": s["n"], "dA1": s["dA1"], "dT1": s["dT1"], "dD": s["dD"], "lambda": s["lambda"],
                                 "W": Ws[name]}
    return out


def product_angular():
    """SymPy check of product_x's reduction: the angular integrals of the four one-electron matrix elements are
    delta_am times the stated radial factors (s = S(r), p_m = x_m F(r), eps_m = x_m H(r), generic S, F, H):
    <s|x_a/r^3|p_m> -> (4pi/3) Int r S F, <eps_m|d_a s> -> (4pi/3) Int r^3 H S', <eps_m|x_a/r^3|s> -> (4pi/3) Int r H S,
    <s|d_a p_m> -> 4pi Int r^2 S (F + r F'/3); and, with radial integrals as symbols and N = <s|s> * 4pi I4,
    -(2Z/N) sum_(a,m) [...] assembles to product_x's -(8 Z^4/I4)[I2 J2 - (Z/3) I1 J1] at <s|s> = pi/Z^3."""
    rr, th, ph = sp.symbols("r theta phi", positive=True)
    S, F, H = (sp.Function(nm) for nm in ("S", "F", "H"))
    xs = [rr * sp.sin(th) * sp.cos(ph), rr * sp.sin(th) * sp.sin(ph), rr * sp.cos(th)]
    n = [q / rr for q in xs]

    def ang(expr):
        return sp.simplify(sp.integrate(sp.integrate(sp.expand(expr) * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2 * sp.pi)))

    res = []
    dS, dF = sp.diff(S(rr), rr), sp.diff(F(rr), rr)
    for a in range(3):
        for m in range(3):
            d = 1 if a == m else 0
            # <s|x_a/r^3|p_m>: integrand S x_a x_m F / r^3 (times r^2 dr dOmega)
            res.append(ang(S(rr) * xs[a] * xs[m] * F(rr) / rr ** 3) - d * sp.Rational(4, 3) * sp.pi * S(rr) * F(rr) / rr)
            # <eps_m|d_a s>: d_a S(r) = S'(r) x_a/r
            res.append(ang(xs[m] * H(rr) * dS * n[a]) - d * sp.Rational(4, 3) * sp.pi * rr * H(rr) * dS)
            # <eps_m|x_a/r^3|s>
            res.append(ang(xs[m] * H(rr) * xs[a] * S(rr) / rr ** 3) - d * sp.Rational(4, 3) * sp.pi * H(rr) * S(rr) / rr)
            # <s|d_a p_m>: d_a (x_m F) = delta_am F + x_m F'(r) x_a/r
            res.append(ang(S(rr) * (d * F(rr) + xs[m] * dF * n[a])) - d * 4 * sp.pi * S(rr) * (F(rr) + rr * dF / 3))
    res = [sp.simplify(v) for v in res]
    Zs, I1, I2, J1, J2, I4 = sp.symbols("Z I1 I2 J1 J2 I4", positive=True)
    pi43 = sp.Rational(4, 3) * sp.pi
    ss = 4 * sp.pi * sp.integrate(rr ** 2 * sp.exp(-2 * Zs * rr), (rr, 0, sp.oo))           # <s|s> for s = e^(-Zr)
    terms = 3 * (pi43 * I1 * pi43 * (-Zs) * J1 + pi43 * I2 * 4 * sp.pi * J2)                # sum over a = m
    X = -2 * Zs / (ss * 4 * sp.pi * I4) * terms
    assembled = sp.simplify(X - (-8 * Zs ** 4 / I4 * (I2 * J2 - Zs / 3 * I1 * J1)))
    return {"residuals": res, "all zero": all(v == 0 for v in res), "<s|s>": ss, "assembly residual": assembled}


def product_x(Z=ZDEF, names=None, prec=PREC):
    """The cross term X of `identity2` on the non-interacting 1s2p 3P state Phi_m = [s(1) p_m(2) - p_m(1) s(2)]/sqrt 2
    (s = e^(-Zr), p_m = x_m e^(-Zr/2)), for eps = [s(1) eps_m(2) - eps_m(1) s(2)]/sqrt 2 with eps_m the 2p electron's
    error of each basis. Parity and <eps|p> = 0 leave
        dT2 = -2Z<eps|K p>/<p|p> = dT1,   Delta = 0,
        X = -(2Z/N) sum_(a,m) [<s|x_a/r^3|p_m><eps_m|d_a s> + <eps_m|x_a/r^3|s><s|d_a p_m>],   N = <s|s> sum_m <p_m|p_m>,
    and the angular sums give X = -(8Z^4/I4)[I2 J2 - (Z/3) I1 J1] with I4 = Int r^4 f^2, I1 = Int r e^(-Zr) f,
    J2 = Int r^2 e^(-Zr)(f + r f'/3), I2 = Int r h e^(-Zr), J1 = Int r^3 h e^(-Zr) (h = eps's radial part, f = e^(-Zr/2)).
    The two-electron element reduces to these products because <s|p> = <eps|s> = 0 (parity), <s|x_a/r^3|s> =
    <s|d_a s> = 0 (odd integrands) and <eps|p> = 0 (the bordered solve; returned per basis); the angular factors and
    the assembly are checked in SymPy by product_angular. I1, J2 and I4 are checked against direct SymPy integrals.
    As eps concentrates at the nucleus, X/dT1 -> 4 Z^3 J2 = 128/81. Returns {basis: (dT1, X, X/dT1, <eps|p>/4pi)}."""
    Zs = sp.Integer(Z)
    beta = Zs / 2
    f = sp.exp(-beta * r)
    I4 = sp.integrate(r ** 4 * f ** 2, (r, 0, sp.oo))
    I1 = sp.integrate(r * sp.exp(-Zs * r) * f, (r, 0, sp.oo))
    J2 = sp.integrate(r ** 2 * sp.exp(-Zs * r) * (f + r * sp.diff(f, r) / 3), (r, 0, sp.oo))
    assert (I4, I1, J2) == (24 / Zs ** 5, sp.Rational(4, 9) / Zs ** 2, sp.Rational(32, 81) / Zs ** 3)
    st = tp.state("2p", Z)
    gsplit = tp.split(st["g"] * f, beta)
    ex = {m: sum(q * tp.mom(p + m, Zs + beta, j) for (p, j), q in gsplit.items()) for m in (1, 3)}
    out = {}
    with tp.h2._prec(prec):
        exI2, exJ1 = tp.arb_of(sp.expand(ex[1])), tp.arb_of(sp.expand(ex[3]))
        bs = bases(Z)
        if names is not None:
            bs = {key: bs[key] for key in names}
        zq = [(flint.arb(1), 0, Zs)]
        for name, basis in bs.items():
            comps, _ = solve_dphi(basis, Z)
            I2 = _int(comps, zq, 1) - exI2
            J1 = _int(comps, zq, 3) - exJ1
            X = -8 * _q(Zs ** 4 / I4) * (I2 * _q(J2) - _q(Zs / 3 * I1) * J1)
            bp = basis_parts(comps, Z)
            dT1 = -2 * flint.arb(Z) * (bp["gk"] - tp.arb_of(exact_parts(Z)["gk"])) / _q(exact_parts(Z)["N"])
            eps_p = _int(comps, [(flint.arb(1), 0, beta)], 4)          # <eps|p>/(4 pi): the exact dphi's is 0
            out[name] = (dT1, X, X / dT1, eps_p)
    return out


def fit_window(W, lo, hi):
    """W = D + (E + F ln k)/sqrt k on lo <= k <= hi (least squares at 30 digits): D and the largest residual."""
    pts = [(mp.mpf(str(sp.N(k, 40))), tp.to_mp(w)) for k, w in W if lo <= sp.N(k) <= hi]
    basis = [lambda k: 1, lambda k: 1 / mp.sqrt(k), lambda k: mp.log(k) / mp.sqrt(k)]
    A = mp.matrix([[g(k) for g in basis] for k, _ in pts])
    y = mp.matrix([w for _, w in pts])
    c = mp.lu_solve(A.T * A, A.T * y)
    res = max(abs(sum(c[j] * basis[j](k) for j in range(3)) - w) for k, w in pts)
    return c[0], res


def main():
    mp.mp.dps = 30
    t0 = time.time()
    print(__doc__.split("\n\n")[0])
    print()
    idn = identity(ZDEF)
    print("identity (exact, SymPy), Z = %d:" % ZDEF)
    for key, v in idn.items():
        print("  %-22s %s" % (key, v))
    assert idn["residual (a)"] == 0 and idn["rows D dphi part"] == idn["2Z<dphi|K phi>/N"]
    print()
    id2 = identity2()
    print("two-electron operator step (SymPy, generic F, away from coalescences):")
    for key, v in id2.items():
        print("  %-22s %s" % (key, v))
    assert id2["residual"] == 0 and id2["P^2 V"] == 0 and all(v == 0 for v in id2["P(1/r12)"])
    assert id2["control without X fails"]
    print()
    res = {}
    for lad in ("L240", "L200"):
        res[lad] = table(ZDEF, lad)
        print("ladder %s built in %.0f s" % (lad, res[lad]["build s"]))
    main_t, chk = res["L240"], res["L200"]
    print()
    print("Z = %d; eps = dphi_basis - dphi; dD by the channel split; W(k) = k[k dT_d - dA1] on L240" % ZDEF)
    print("%-12s %3s %12s %12s %12s %12s %10s" % ("basis", "n", "dA1", "dT1", "dD", "dD + dT1", "lambda"))
    for name, e in main_t["rows"].items():
        print("%-12s %3d %12s %12s %12s %12s %10s" % (name, e["n"], mp.nstr(tp.to_mp(e["dA1"]), 6),
              mp.nstr(tp.to_mp(e["dT1"]), 6), mp.nstr(tp.to_mp(e["dD"]), 6),
              mp.nstr(tp.to_mp(e["dD"] + e["dT1"]), 3), mp.nstr(tp.to_mp(e["lambda"]), 3)))
    print()
    print("W(k) on L240 (and the largest |L240 - L200| over the k shown), against dD:")
    names = list(main_t["rows"])
    head = "%-8s" % "k" + "".join("%13s" % nm.replace("core+", "+") for nm in names)
    print(head)
    for i, k in enumerate(KS):
        line = "%-8s" % mp.nstr(mp.mpf(str(sp.N(k, 30))), 3)
        line += "".join("%13s" % mp.nstr(tp.to_mp(main_t["rows"][nm]["W"][i][1]), 6) for nm in names)
        print(line)
    print("%-8s" % "dD" + "".join("%13s" % mp.nstr(tp.to_mp(main_t["rows"][nm]["dD"]), 6) for nm in names))
    diff = {nm: max(abs(tp.to_mp(main_t["rows"][nm]["W"][i][1] - chk["rows"][nm]["W"][i][1])) for i in range(len(KS)))
            for nm in names}
    print("%-8s" % "L240-200" + "".join("%13s" % mp.nstr(diff[nm], 2) for nm in names))
    print()
    print("fits W = D + (E + F ln k)/sqrt k on the helium window %s and on (1e7, 1e11), against dD:" % (WINDOW,))
    for nm in names:
        e = main_t["rows"][nm]
        d1, r1 = fit_window(e["W"], *WINDOW)
        d2, r2 = fit_window(e["W"], 10 ** 7, 10 ** 11)
        dd = tp.to_mp(e["dD"])
        print("  %-12s window: %12s (res %8s)  high: %12s (res %8s)  dD %12s  window/dD %8s" % (
            nm, mp.nstr(d1, 6), mp.nstr(r1, 2), mp.nstr(d2, 8), mp.nstr(r2, 2), mp.nstr(dd, 8), mp.nstr(d1 / dd, 4)))
    print()
    pa = product_angular()
    print("non-interacting 1s2p 3P state (s = e^(-Zr), p = x e^(-Zr/2)): product_angular's 36 angular factors exact: %s,"
          " <s|s> = %s, assembly residual %s" % (pa["all zero"], pa["<s|s>"], pa["assembly residual"]))
    assert pa["all zero"] and pa["assembly residual"] == 0
    print("eps = [s(1) eps(2) - eps(1) s(2)]/sqrt 2: dT2 = dT1, Delta = 0, and the rows' D moves by -dT2 + X")
    print("%-12s %12s %12s %10s %14s %10s" % ("basis", "dT2 = dT1", "X", "X/dT2", "dD/dT2", "<eps|p>"))
    for name, (d, x, rt, ep) in product_x(ZDEF).items():
        print("%-12s %12s %12s %10s %14s %10s" % (name, mp.nstr(tp.to_mp(d), 6), mp.nstr(tp.to_mp(x), 6),
              mp.nstr(tp.to_mp(rt), 6), mp.nstr(tp.to_mp(rt) - 1, 6), mp.nstr(tp.to_mp(ep), 2)))
    print("limit of X/dT2 for an error at the nucleus: 4 Z^3 J2 = 128/81 = %s" % mp.nstr(mp.mpf(128) / 81, 6))
    print()
    print("total %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
