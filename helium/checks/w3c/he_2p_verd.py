"""W3c (blind checker), run 72: P_ver of helium 2³P in the ³Dᵉ channel, by one generic form for tensor functions T f
(T a polynomial tensor in x1, x2 with lap_e T = 0, f a scalar Hylleraas function), whose polynomial weights SymPy
computes from the tensors themselves (NOTES.md section 86; section 85's item 1). Blind to the lead (section 0). Every
value on a finite basis is an estimate; the checks compare two routes to the same exact quantity. No integral over k,
no value of E_L1, no QED number.

The forms are he_2p_ver's (run 71): S, T, V, Qm, mult0 (multiplicative), lap = Int (lap1 X).(lap2 Y), pfp =
sum_e Int (1/r1 + 1/r2) grad_e X . grad_e Y, breit = Int grad1 X . B . grad2 Y with B^ik = d^ik/r + r^i r^k/r^3, each
summed over the tensor components I. For bra X^I = T_a^I f and ket Y^I = T_c^I g the product rule gives, with the pair's
invariants (all polynomials in r1^2, r2^2 and d = r1 . r2, found by SymPy on Cartesian coordinates):

    C = sum_I T_a^I T_c^I,  K_ee' = sum_Im d_em T_a^I d_e'm T_c^I,  A_e . v = sum_Im (d_em T_a^I) T_c^I v^m,
    B_e' . v = sum_Im T_a^I (d_e'm T_c^I) v^m  (v = x1, x2),  u.M.v = sum_Imn (d_1m T_a^I)(d_2n T_c^I) u^m v^n,
    P11 = sum_I (r.grad1 T_a^I)(r.grad2 T_c^I),  P10 = sum_I (r.grad1 T_a^I) T_c^I,  P01 = sum_I T_a^I (r.grad2 T_c^I):

  gradient form  sum_Im Int w d_em X^I d_e'm Y^I = Int w [K_ee' f g + f A_e.grad_e' g + g B_e'.grad_e f
                                                        + C grad_e f . grad_e' g],
  lap            Int [C lap1 f lap2 g + 2 lap1 f B_2.grad2 g + 2 lap2 g A_1.grad1 f + 4 sum_mn M^mn d_1m f d_2n g]
                 (lap_e (T f) = T lap_e f + 2 sum_m d_em T d_em f, since lap_e T = 0, asserted in SymPy),
  breit          the gradient form (1, 2) with w = 1/r, plus sum_I (r.grad1 X^I)(r.grad2 Y^I)/r^3 with
                 r.grad1 X = (r.grad1 T) f + T (rho_1 f_1/r1 + r f_r), r.grad2 Y = (r.grad2 T) g + T (rho_2 g_2/r2 - r g_r),

and grad1 f = x1 f_1/r1 + r f_r/r, grad2 f = x2 f_2/r2 - r f_r/r (rho_1 = r . x1, rho_2 = r . x2). In the 1/r^3 terms
each polynomial weight W (even in r) is split into its r^0 part, which must be Dl^2 q(r1, r2) (Dl = r1^2 - r2^2; the
division is asserted exact: each such W vanishes to second order at x1 = x2), and the rest: Int F G W/r^3 =
Int F G q Dl^2/r^3 (he_pl1_ver's e = 2 kernel) + Int F G (W - Dl^2 q) r^-3 (powers r^-1 and up). The terms of a tensor
pair are merged into one list {part: {(f part, g part, e): weight}} (made once, then reused for every element).

Tensors (kinds): "1" (³S, one component 1), "c" (³Pᵉ, c = r1 x r2), and ³Dᵉ's 1, 2, 3: P[t1], P[t2], P[t3] with
t1 = r1 r1, t2 = r2 r2, t3 = r1 r2 + r2 r1 and P[t] = t - delta tr(t)/3 (R3c's de.py; its C_ab are reproduced exactly).
³Dᵉ basis functions: kind 1, P[t1] phi(1, 2) - P[t2] phi(2, 1); kind 3, P[t3] [phi(1, 2) - phi(2, 1)]. Sources for
Phi = x1 A + x2 B (he_2p_channels.de_source with A = sum x_f phi_f, B = -sum x_f phi~_f): velocity
sum_c P[t_c] s_c with s = (2 A_1/r1, 2 B_2/r2, A_2/r2 + B_1/r1), length (2A, 2B, A + B).

Checks (`check_gen`, `check_de`):
  (g1) the generic form with T = 1 and T = c against he_2p_ver.element and element_pe (run 71's own reductions, other
       code), part by part, on pairs of ³S and ³Pᵉ channel functions (worst difference over the largest element: some
       elements are 0 up to rounding, so a per-element ratio would compare rounding noise with rounding noise);
  (g2) SymPy's C_ab for ³Dᵉ against de.CONTRACTIONS (R3c), exactly; lap_e T = 0 for every component; every Dl^2
       division exact;
  (c1) ³Dᵉ: T + V against the exact H (he_2p_fastmat.de_matrices, rational) and S against the exact S;
  (c2) each part symmetric (every (i, j) from its own bra), on a basis with steep functions;
  (c4) the velocity source with Q -> 1 against run 36's exact b (he_2p_channels.source_matrix);
  (c5) the length function as one function against rho^T M rho, rho = S^-1 l.
`sabotage_de` breaks one invariant of each kind on purpose. `pver0`: P_ver(0) in closed form on the length functions of
the three channels, against run 69's P_L1(0) - P_pwf(0); `pver_n0`: P_ver,N(0) by the channel solves, and the same
matrices with x = -rho, which must give the closed form (section 86).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_verd.py check_gen [OMEGA [WORKERS]]
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_verd.py check_de [OMEGA [WORKERS]]
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_verd.py sabotage_de
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_verd.py pver0 OMEGA ...   (P_ver(0) in closed form, `pver0`)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_verd.py pver_n0 OMEGA ... (P_ver,N(0) by the channel solves)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_verd.py timing_de OMEGA LADDER  (³Dᵉ on a steep ladder, timed)
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_ver as ver  # noqa: E402
from pe import mono  # noqa: E402

C, dp, hv, hp, ea = ver.C, ver.dp, ver.hv, ver.hp, ver.ea
import de  # noqa: E402  (R3c's, on the path set by he_2p_channels)

Q = flint.fmpq
SF, integ, mm, mul = ver.SF, ver.integ, ver.mm, hv.mul
ONE, DMON, F12 = ver.ONE, ver.DMON, ver.F12
INV1, INV2, RHO1, RHO2, RM1, RM2 = ver.INV1, ver.INV2, ver.RHO1, ver.RHO2, ver.RM1, ver.RM2
RM3 = mono(0, 0, -3)
MULTS = {"S": ONE, "V": ver.VMON, "Qm": ver.QMON, "mult0": ver.MU0}
SPARTS = ("f", "d1", "d2", "dr", "l1", "l2")
BROKEN = {}             # for `sabotage_de`: {"K": (key, factor)} scales one invariant before the terms are made


# ---------------------------------------------------------------------------------------------------------------
# the invariants, by SymPy

def _sym():
    import sympy as sp
    x1 = sp.Matrix(sp.symbols("a1:4", real=True))
    x2 = sp.Matrix(sp.symbols("b1:4", real=True))
    return sp, x1, x2


def tensor(kind, sp, x1, x2):
    """The components of tensor kind ("1", "c", 1, 2 or 3) as a list of SymPy polynomials."""
    if kind == "1":
        return [sp.Integer(1)]
    if kind == "c":
        return list(x1.cross(x2))
    t = {1: x1 * x1.T, 2: x2 * x2.T, 3: x1 * x2.T + x2 * x1.T}[kind]
    return list(t - sp.eye(3) * t.trace() / 3)


def to_invariant(expr, sp, x1, x2):
    """A rotation-invariant polynomial in x1, x2 as {(i, j, k): Fraction} meaning sum v r1^(2i) r2^(2j) d^k (unique,
    since r1^2, r2^2 and d are algebraically independent); the match is asserted exact."""
    expr = sp.expand(expr)
    if expr == 0:
        return {}
    gens = list(x1) + list(x2)
    deg = sp.Poly(expr, *gens).total_degree()
    cands = [(i, j, n - i - j) for n in range(deg // 2 + 1) for i in range(n + 1) for j in range(n + 1 - i)]
    us = sp.symbols(f"u0:{len(cands)}")
    r1s, r2s, d = x1.dot(x1), x2.dot(x2), x1.dot(x2)
    trial = sum(u * r1s ** i * r2s ** j * d ** k for u, (i, j, k) in zip(us, cands))
    eqs = sp.Poly(sp.expand(trial - expr), *gens).coeffs()
    sol = sp.solve(eqs, us, dict=True)
    if len(sol) != 1:
        raise ValueError("not an invariant polynomial")
    sol = sol[0]
    if sp.expand(trial.subs(sol) - expr) != 0 or any(u not in sol for u in us):
        raise ValueError("no exact match")
    return {cand: Fraction(int(sp.numer(sol[u])), int(sp.denom(sol[u]))) for u, cand in zip(us, cands)
            if sol[u] != 0}


def invariants(ka, kc):
    """The pair's invariants as {name: {(i, j, k): Fraction}} (see the docstring), and checks: lap_e T = 0."""
    sp, x1, x2 = _sym()
    Ta, Tc = tensor(ka, sp, x1, x2), tensor(kc, sp, x1, x2)
    X = {1: list(x1), 2: list(x2)}
    r = list(x1 - x2)
    for T in (Ta, Tc):
        for comp in T:
            for e in (1, 2):
                if sp.expand(sum(sp.diff(comp, v, 2) for v in X[e])) != 0:
                    raise ValueError("lap T != 0")
    D = lambda f, e, m: sp.diff(f, X[e][m])                                     # noqa: E731
    rd = lambda f, e: sum(r[m] * D(f, e, m) for m in range(3))                  # noqa: E731
    I = range(len(Ta))
    out = {"C": sum(Ta[i] * Tc[i] for i in I)}
    for e, ep in ((1, 1), (2, 2), (1, 2)):
        out[f"K{e}{ep}"] = sum(D(Ta[i], e, m) * D(Tc[i], ep, m) for i in I for m in range(3))
    for e in (1, 2):
        for u in (1, 2):
            out[f"A{e}x{u}"] = sum(D(Ta[i], e, m) * Tc[i] * X[u][m] for i in I for m in range(3))
            out[f"B{e}x{u}"] = sum(Ta[i] * D(Tc[i], e, m) * X[u][m] for i in I for m in range(3))
    for u in (1, 2):
        for v in (1, 2):
            out[f"M{u}{v}"] = sum(D(Ta[i], 1, m) * D(Tc[i], 2, n) * X[u][m] * X[v][n]
                                  for i in I for m in range(3) for n in range(3))
    out["P11"] = sum(rd(Ta[i], 1) * rd(Tc[i], 2) for i in I)
    out["P10"] = sum(rd(Ta[i], 1) * Tc[i] for i in I)
    out["P01"] = sum(Ta[i] * rd(Tc[i], 2) for i in I)
    return {k: to_invariant(v, sp, x1, x2) for k, v in out.items()}


def hyl(inv):
    """{(i, j, k): Fraction} (r1^(2i) r2^(2j) d^k) as a Hylleraas monomial dict {(p, q, s): fmpq}."""
    out = {}
    for (i, j, k), v in inv.items():
        m = mono(2 * i, 2 * j, 0)
        for _ in range(k):
            m = mul(m, DMON)
        for key, val in m.items():
            out[key] = out.get(key, Q(0)) + Q(v.numerator, v.denominator) * val
    return {k: v for k, v in out.items() if v != 0}


def _lin(*terms):
    out = {}
    for c, m in terms:
        for key, v in m.items():
            out[key] = out.get(key, Q(0)) + Q(c) * v
    return {k: v for k, v in out.items() if v != 0}


def dl2_split(W):
    """W (even in r) = Dl^2 q + rest: (q, rest), q a polynomial in r1, r2 (exact division asserted), rest with r^2 and up."""
    import sympy as sp
    r1, r2 = sp.symbols("r1 r2")
    W0 = {k: v for k, v in W.items() if k[2] == 0 and v != 0}
    rest = {k: v for k, v in W.items() if k[2] != 0 and v != 0}
    if any(k[2] % 2 or k[2] < 0 for k in W):
        raise ValueError("W not even in r")
    if not W0:
        return {}, rest
    p = sum(sp.Rational(int(v.p), int(v.q)) * r1 ** a * r2 ** b for (a, b, _), v in W0.items())
    qt, rem = sp.div(sp.Poly(p, r1, r2), sp.Poly((r1 ** 2 - r2 ** 2) ** 2, r1, r2))
    if not rem.is_zero:
        raise ValueError("r^0 part of W not divisible by Dl^2")
    q = {}
    for (a, b), v in qt.terms():
        q[(int(a), int(b), 0)] = Q(int(sp.numer(v)), int(sp.denom(v)))
    return q, rest


_TERMS = {}


def pair_terms(ka, kc):
    """{part: {(f part, g part, e): weight}}: Int over the components of part(T_ka f, T_kc g) = sum over the list of
    integ(f.<f part>, g.<g part>, weight, e). Made once per pair (SymPy, a few seconds), then cached."""
    key = (ka, kc, tuple(sorted(BROKEN.items())))
    if key in _TERMS:
        return _TERMS[key]
    iv = invariants(ka, kc)
    if "K" in BROKEN:
        name, fac = BROKEN["K"]
        iv[name] = {k: v * fac for k, v in iv[name].items()}
    W = {k: hyl(v) for k, v in iv.items()}
    Cw = W["C"]
    out = {}

    def add(part, fa, ga, w, c=1, e=0):
        if not w:
            return
        d = out.setdefault(part, {}).setdefault((fa, ga, e), {})
        for mon, v in w.items():
            d[mon] = d.get(mon, Q(0)) + Q(c) * v

    def r3(part, fa, ga, Wp, extra, c=1):
        """Int F G extra Wp / r^3, Wp even in r."""
        q, rest = dl2_split(Wp)
        add(part, fa, ga, mul(q, extra), c, e=2)
        add(part, fa, ga, mm(rest, RM3, extra), c)

    def grad(part, e, ep, w, fac):
        add(part, "f", "f", mul(w, W[f"K{e}{ep}"]), fac)
        ax1, ax2 = W[f"A{e}x1"], W[f"A{e}x2"]
        ar = _lin((1, ax1), (-1, ax2))
        if ep == 1:
            add(part, "f", "d1", mm(w, ax1, INV1), fac)
            add(part, "f", "dr", mm(w, ar, RM1), fac)
        else:
            add(part, "f", "d2", mm(w, ax2, INV2), fac)
            add(part, "f", "dr", mm(w, ar, RM1), -fac)
        bx1, bx2 = W[f"B{ep}x1"], W[f"B{ep}x2"]
        br = _lin((1, bx1), (-1, bx2))
        if e == 1:
            add(part, "d1", "f", mm(w, bx1, INV1), fac)
            add(part, "dr", "f", mm(w, br, RM1), fac)
        else:
            add(part, "d2", "f", mm(w, bx2, INV2), fac)
            add(part, "dr", "f", mm(w, br, RM1), -fac)
        wc = mul(w, Cw)
        if e == ep == 1:
            add(part, "d1", "d1", wc, fac)
            add(part, "dr", "dr", wc, fac)
            add(part, "d1", "dr", mm(wc, RHO1, INV1, RM1), fac)
            add(part, "dr", "d1", mm(wc, RHO1, INV1, RM1), fac)
        elif e == ep == 2:
            add(part, "d2", "d2", wc, fac)
            add(part, "dr", "dr", wc, fac)
            add(part, "d2", "dr", mm(wc, RHO2, INV2, RM1), -fac)
            add(part, "dr", "d2", mm(wc, RHO2, INV2, RM1), -fac)
        else:
            add(part, "d1", "d2", mm(wc, DMON, INV1, INV2), fac)
            add(part, "d1", "dr", mm(wc, RHO1, INV1, RM1), -fac)
            add(part, "dr", "d2", mm(wc, RHO2, INV2, RM1), fac)
            add(part, "dr", "dr", wc, -fac)

    for name, w in MULTS.items():
        add(name, "f", "f", mul(w, Cw))
    grad("T", 1, 1, ONE, Q(1, 2))
    grad("T", 2, 2, ONE, Q(1, 2))
    grad("pfp", 1, 1, F12, 1)
    grad("pfp", 2, 2, F12, 1)
    # lap: C l1 l2 + 2 l1 (B_2 . grad2 g) + 2 l2 (A_1 . grad1 f) + 4 sum M^mn d1m f d2n g
    add("lap", "l1", "l2", Cw)
    b2x2, b2r = W["B2x2"], _lin((1, W["B2x1"]), (-1, W["B2x2"]))
    add("lap", "l1", "d2", mul(b2x2, INV2), 2)
    add("lap", "l1", "dr", mul(b2r, RM1), -2)
    a1x1, a1r = W["A1x1"], _lin((1, W["A1x1"]), (-1, W["A1x2"]))
    add("lap", "d1", "l2", mul(a1x1, INV1), 2)
    add("lap", "dr", "l2", mul(a1r, RM1), 2)
    x1mx2 = W["M12"]
    x1mr = _lin((1, W["M11"]), (-1, W["M12"]))
    rmx2 = _lin((1, W["M12"]), (-1, W["M22"]))
    rmr = _lin((1, W["M11"]), (-1, W["M12"]), (-1, W["M21"]), (1, W["M22"]))
    add("lap", "d1", "d2", mm(x1mx2, INV1, INV2), 4)
    add("lap", "d1", "dr", mm(x1mr, INV1, RM1), -4)
    add("lap", "dr", "d2", mm(rmx2, INV2, RM1), 4)
    add("lap", "dr", "dr", mul(rmr, RM2), -4)
    # breit: the gradient form (1, 2) with 1/r, and the r r / r^3 part
    grad("breit", 1, 2, RM1, 1)
    r3("breit", "f", "f", W["P11"], ONE)
    r3("breit", "f", "d2", mul(W["P10"], RHO2), INV2)
    add("breit", "f", "dr", mul(W["P10"], RM2), -1)
    r3("breit", "d1", "f", mul(W["P01"], RHO1), INV1)
    add("breit", "dr", "f", mul(W["P01"], RM2), 1)
    r3("breit", "d1", "d2", mm(Cw, RHO1, RHO2), mm(INV1, INV2))
    add("breit", "d1", "dr", mm(Cw, RHO1, INV1, RM2), -1)
    add("breit", "dr", "d2", mm(Cw, RHO2, INV2, RM2), 1)
    add("breit", "dr", "dr", mul(Cw, RM1), -1)
    for part in ver.NAMES:
        out.setdefault(part, {})
    out = {p: {k: {m: v for m, v in w.items() if v != 0} for k, w in d.items()} for p, d in out.items()}
    _TERMS[key] = out
    return out


def all_terms(kinds):
    for a in kinds:
        for c in kinds:
            pair_terms(a, c)


def element_t(ka, f, kc, g):
    """{name: Int ... / pi^2} for bra T_ka f and ket T_kc g (f, g SF), summed over the components."""
    terms = pair_terms(ka, kc)
    return {part: mp.fsum(integ(getattr(f, fa), getattr(g, ga), w, e=e) for (fa, ga, e), w in d.items() if w)
            for part, d in terms.items()}


def element_list(bra, ket):
    """Sum of element_t over a bra list and a ket list of (kind, SF)."""
    tot = {k: mp.mpf(0) for k in ver.NAMES}
    for ka, f in bra:
        for kc, g in ket:
            for k, v in element_t(ka, f, kc, g).items():
                tot[k] += v
    return tot


# ---------------------------------------------------------------------------------------------------------------
# the ³Dᵉ channel

def de_first_half(item):
    kind, prim = item
    return [(kind, SF(hp.prim_fn(prim)))]


def de_full(item):
    kind, prim = item
    if kind == 1:
        return [(1, SF(hp.prim_fn(prim))), (2, SF(hp.fscale(hp.prim_fn(prim.swapped()), -1)))]
    return [(3, SF(hp.fadd(hp.prim_fn(prim), hp.prim_fn(prim.swapped()), -1)))]


ver.CHAN["De"] = (de_first_half, de_full, element_list)
ver.CHAN["Sg"] = (lambda p: [("1", ver.first_half(p))], lambda p: [("1", ver.full(p))], element_list)
ver.CHAN["Peg"] = (lambda p: [("c", ver.pe_first_half(p))], lambda p: [("c", ver.pe_full(p))], element_list)


def de_source_fns(vec, form):
    """[(kind, scalar function)] of the ³Dᵉ source of Phi = x1 A + x2 B: velocity (2 A_1/r1, 2 B_2/r2,
    A_2/r2 + B_1/r1), length (2A, 2B, A + B)."""
    A, B = vec.V[1], vec.V[2]
    if form == "vel":
        s1 = hp.fscale(hp.fmulmono(vec.d[1][1], INV1), 2)
        s2 = hp.fscale(hp.fmulmono(vec.d[2][2], INV2), 2)
        s3 = hp.fadd(hp.fmulmono(vec.d[2][1], INV2), hp.fmulmono(vec.d[1][2], INV1))
    else:
        s1, s2, s3 = hp.fscale(A, 2), hp.fscale(B, 2), hp.fadd(A, B)
    return [(1, hp.clean(s1)), (2, hp.clean(s2)), (3, hp.clean(s3))]


def de_sources(basis, src, weight=None):
    """(b_i, q_i) = (2 sum_c Int C_(a_i c) X_i s_c, the same with Q): X_i the first half's scalar factor."""
    out_b, out_q = [], []
    for kind, prim in basis:
        X = hp.prim_fn(prim)
        b = q = mp.mpf(0)
        for c, s in src:
            Cw = hyl(invariants_c(kind, c))
            b += 2 * integ(X, s, Cw)
            q += 2 * integ(X, s, mul(ver.QMON, Cw))
        out_b.append(b)
        out_q.append(q)
    return out_b, out_q


_CINV = {}


def invariants_c(ka, kc):
    if (ka, kc) not in _CINV:
        sp, x1, x2 = _sym()
        Ta, Tc = tensor(ka, sp, x1, x2), tensor(kc, sp, x1, x2)
        _CINV[(ka, kc)] = to_invariant(sum(a * c for a, c in zip(Ta, Tc)), sp, x1, x2)
    return _CINV[(ka, kc)]


def contraction_check():
    """(g2): SymPy's C_ab for ³Dᵉ against R3c's de.CONTRACTIONS, exactly: {pair: True/False}."""
    out = {}
    for a in (1, 2, 3):
        for c in (1, 2, 3):
            mine = hyl(invariants_c(a, c))
            ref = {k: v for k, v in de.CONTRACTIONS[(a, c)].items() if v != 0}
            out[f"{a}{c}"] = mine == ref
    return out


def _asym(M, n):
    big = max(abs(M[i][j]) for i in range(n) for j in range(n))
    return max(abs(M[i][j] - M[j][i]) for i in range(n) for j in range(n)) / big


def check_gen(omega=1, workers=4, steep=("10",), npairs=6):
    """(g1): the generic form with T = 1 and T = c against he_2p_ver.element and element_pe on pairs of channel
    functions (the first, a middle and the last function, and steep ones), part by part (relative)."""
    mp.mp.dps = ea.DPS
    dp.hb.install()
    t0 = time.time()
    all_terms(("1",))
    all_terms(("c",))
    chan = C.chan_for(omega, ver.SETS, 0, steep=steep)
    out = {"omega": omega, "steep": list(steep), "seconds terms": round(time.time() - t0)}
    for L, kind, fh, full, elf in (("S", "1", ver.first_half, ver.full, ver.element),
                                   ("Pe", "c", ver.pe_first_half, ver.pe_full, ver.element_pe)):
        basis = chan[L]
        n = len(basis)
        idx = sorted(set([0, n // 3, n // 2, n - 1, n - 2, 1]))[:npairs]
        worst = {k: mp.mpf(0) for k in ver.NAMES}
        big = {k: mp.mpf(0) for k in ver.NAMES}
        for i in idx:
            for j in idx:
                fi, gj = fh(basis[i]), full(basis[j])
                a = elf(fi, gj)
                b = element_t(kind, fi, kind, gj)
                for k in ver.NAMES:
                    worst[k] = max(worst[k], abs(a[k] - b[k]))
                    big[k] = max(big[k], abs(a[k]))
        out[f"(g1) {L}: generic - run 71's, worst over {len(idx) ** 2} pairs / largest element"] = {
            k: mp.nstr(worst[k] / big[k], 3) for k in ver.NAMES}
    out["(g2) C_ab = de.CONTRACTIONS"] = contraction_check()
    out["seconds"] = round(time.time() - t0)
    print(out, flush=True)
    return out


def check_de(omega=1, workers=4, steep=("10",)):
    """(c1), (c2), (c4), (c5) for ³Dᵉ on chan_for(omega)'s ³Dᵉ basis (see the docstring)."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    all_terms((1, 2, 3))
    t1 = time.time()
    basis = C.chan_for(omega, ver.SETS, 0, steep=steep)["De"]
    n = len(basis)
    mats = ver.build(basis, workers, sym=True, L="De")
    t2 = time.time()
    H, S = C.channel_matrices("De", basis)
    out = {"omega": omega, "steep": list(steep), "n": n, "seconds terms": round(t1 - t0),
           "seconds build (all pairs)": round(t2 - t1)}
    Hm = [[mats["T"][i][j] + mats["V"][i][j] for j in range(n)] for i in range(n)]
    out["(c1) H"] = mp.nstr(ver._rel(Hm, H), 3)
    out["(c1) S"] = mp.nstr(ver._rel(mats["S"], S), 3)
    out["(c2) asymmetry"] = {k: mp.nstr(_asym(mats[k], n), 3) for k in ("mult0", "lap", "pfp", "breit", "Qm", "S", "T")}
    st = dp.State(omega)
    b, q = de_sources(basis, de_source_fns(st.vec, "vel"))
    bex = C.source_matrix("De", basis, st.basis, "vel") * flint.fmpq_mat([[x] for x in st.xq])
    bigb = max(abs(ver._qmp(bex[i, 0])) for i in range(n))
    out["(c4) b by the velocity source functions"] = mp.nstr(
        max(abs(b[i] - ver._qmp(bex[i, 0])) for i in range(n)) / bigb, 3)
    lsrc = de_source_fns(st.vec, "len")
    lex = C.source_matrix("De", basis, st.basis, "len") * flint.fmpq_mat([[x] for x in st.xq])
    lb, _ = de_sources(basis, lsrc)
    bigl = max(abs(ver._qmp(lex[i, 0])) for i in range(n))
    out["(c4) l by the length source functions"] = mp.nstr(
        max(abs(lb[i] - ver._qmp(lex[i, 0])) for i in range(n)) / bigl, 3)
    old = flint.ctx.prec
    flint.ctx.prec = 400
    try:
        Sa = flint.arb_mat(S)
        rho = Sa.solve(flint.arb_mat(lex))
        rv = [mp.mpf(rho[i, 0].mid().str(70, radius=False)) for i in range(n)]
        rec = {1: {}, 2: {}, 3: {}}
        for c, item in zip(rv, basis):
            for kind, sf in de_full(item):
                rec[kind] = hp.fadd(rec[kind], sf.f, dp.qfrac(c))
        worst = mp.mpf(0)
        for kind, s in lsrc:
            diff = hp.clean(hp.fadd(rec[kind], s, -1))
            worst = max([worst] + [abs(ver._qmp(v)) for m in diff.values() for v in m.values()])
        out["(c5) length function - sum rho chi, largest coefficient"] = mp.nstr(worst, 3)
        ell = [(kind, SF(s)) for kind, s in lsrc]
        one = element_list(ell, ell)
        mat = {}
        for name in ("Qm", "mult0", "lap", "pfp", "breit", "S", "T"):
            M = mats[name]
            mat[name] = mp.fsum(rv[i] * M[i][j] * rv[j] for i in range(n) for j in range(n))
        out["(c5) element - matrix"] = {k: mp.nstr(abs(one[k] - mat[k]) / abs(one[k]), 3) for k in mat}
        vsrc = de_source_fns(st.vec, "vel")
        qsrc = mp.mpf(0)
        for kl, s in lsrc:
            for kv, sv in vsrc:
                qsrc += integ(s, sv, mul(ver.QMON, hyl(invariants_c(kl, kv))))
        out["(c5) source: Int (length function) Q (velocity source) - rho^T q"] = mp.nstr(
            abs(qsrc - mp.fsum(rv[i] * q[i] for i in range(n))) / abs(qsrc), 3)
    finally:
        flint.ctx.prec = old
    out["seconds"] = round(time.time() - t0)
    print(out, flush=True)
    return out


def sabotage_de(omega=1, workers=4):
    """(c2) on ³Dᵉ with one invariant scaled by 3/2 on purpose (every pair's terms remade): A_1 . x1 (T, pfp, lap and
    Breit), M12 (lap only) and P10 (Breit only); each must break the symmetry of the parts it enters."""
    out = {}
    basis = C.chan_for(omega, ver.SETS, 0, steep=("10",))["De"]
    n = len(basis)
    for name in ("A1x1", "M12", "P10"):
        BROKEN.clear()
        BROKEN["K"] = (name, Fraction(3, 2))
        _TERMS.clear()
        all_terms((1, 2, 3))
        mats = ver.build(basis, workers, sym=True, L="De")
        out[f"{name} x 3/2"] = {k: mp.nstr(_asym(mats[k], n), 3) for k in ("T", "lap", "pfp", "breit")}
    BROKEN.clear()
    _TERMS.clear()
    print(out, flush=True)
    return out


def pver0(omega, hb_av=None):
    """P_ver(0) in closed form on the shared state at omega (section 85's item 3; section 33, item 4): with x_L(0) =
    -rho_L (since (H - E)^-1 grad Phi = -R Phi for an eigenstate),
        P_ver(0) = sum_L W_L [<l_L|H_B(E) - <H_B>|l_L> - 2 <l_L|Q_B|v_L>]/N - <P^2>/2,
    l_L the channel parts of R (x) Phi (³S: R . Phi; ³Pᵉ: c (B - A); ³Dᵉ: (2A, 2B, A + B)) and v_L those of grad (x) Phi
    (he_2p_ver.div_phi, curl_phi; de_source_fns), each as one function; H_B(E) = HB0 - (E^2/2) + 2 E Q and
    Q_B = Q - E/2. <H_B> from he_2p_dpsi.first (run 69's elements), <P^2> from he_2p_pwf.a1_direct (run 70's).
    Check: sum_L W_L <l_L|v_L> = sum_ij <R^i Phi^j|grad^i Phi^j> = -3 N by parts. Every number is an estimate on this
    state; it is compared with run 69's P_L1(0) - P_pwf(0) on the same state (section 83's table), which the exact
    state would meet exactly."""
    import he_2p_pwf as pw
    mp.mp.dps = ea.DPS
    t0 = time.time()
    if hb_av is None:
        r = dp.first(omega)
        hb_av = mp.mpf(dp.fmt(r["HB"], 45))
    dp.hb.install()
    all_terms((1, 2, 3))
    st = dp.State(omega)
    vec = st.vec
    E = mp.mpf(dp.fmt(st.E, 45))
    X = (vec.V[1], vec.V[2])
    N = hv.vec_dot(X, X)
    p2 = pw.a1_direct(st)["P2"]
    out = {"omega": omega, "E": mp.nstr(E, 16), "<H_B>": mp.nstr(hb_av, 14), "<P^2>": mp.nstr(p2, 14)}
    chans = {}
    RP, DS = ver.r_dot_phi(vec), ver.div_phi(vec)
    el = ver.element(SF(RP), SF(RP))
    chans["S"] = (el, integ(RP, DS, ver.QMON), integ(RP, DS))
    RX, DC = hp.clean(hp.fadd(vec.V[2], vec.V[1], -1)), ver.curl_phi(vec)
    el = ver.element_pe(SF(RX), SF(RX))
    chans["Pe"] = (el, integ(RX, DC, mul(ver.QMON, ver.C2)), integ(RX, DC, ver.C2))
    lsrc, vsrc = de_source_fns(vec, "len"), de_source_fns(vec, "vel")
    ell = [(k, SF(f)) for k, f in lsrc]
    el = element_list(ell, ell)
    lq = mp.fsum(integ(f, g, mul(ver.QMON, hyl(invariants_c(a, c)))) for a, f in lsrc for c, g in vsrc)
    l1 = mp.fsum(integ(f, g, hyl(invariants_c(a, c))) for a, f in lsrc for c, g in vsrc)
    chans["De"] = (el, lq, l1)
    tot, byparts = mp.mpf(0), mp.mpf(0)
    for L, (el, lq, l1) in chans.items():
        w = mp.mpf(int(C.WEIGHTS[L].p)) / int(C.WEIGHTS[L].q)
        hb0 = mp.fsum(ver.hb_parts(el).values())
        hbE = hb0 - E * E / 2 * el["S"] + 2 * E * el["Qm"]
        term = hbE - hb_av * el["S"] - 2 * (lq - E / 2 * l1)
        out[L] = {"W <l|H_B(E)|l>/N": mp.nstr(w * hbE / N, 12), "W <l|l>/N": mp.nstr(w * el["S"] / N, 12),
                  "-2 W <l|Q_B|v>/N": mp.nstr(-2 * w * (lq - E / 2 * l1) / N, 12), "W term/N": mp.nstr(w * term / N, 12)}
        tot += w * term / N
        byparts += w * l1 / N
    out["sum_L W_L <l_L|v_L>/N (exactly -3 by parts)"] = mp.nstr(byparts, 20)
    out["P_ver(0)"] = mp.nstr(tot - p2 / 2, 14)
    out["seconds"] = round(time.time() - t0)
    print(out, flush=True)
    return out


def pver_n0(omega, workers=3, hb_av=None, prec=400, ladder=None):
    """P_ver,N(0) by the channel solves on chan_for(omega)'s three even bases (no steep functions; they hold the length
    functions exactly): x_L = [H_L - E S_L]^-1 b_L with the exact H, S and b (run 36's code, rational), then
    sum_L W_L [x^T (HB_L(E) - <H_B> S_L) x + 2 q_L^T x]/N - <P^2>/2 with q_L = q_raw - (E/2) b (P_ver's matrix route at
    k = 0); and the same with x = -rho, rho = S^-1 l, which must equal `pver0`'s closed form (the matrix assembly of all
    three channels against the elements on the length functions). The solve and the closed form differ by the state's
    error only (they are equal for an eigenstate, since (H - E)^-1 grad Phi = -R Phi): a guard for a later rule.
    With ladder (a name in he_2p_pwf.LADDERS) the bases also get that ladder's steep pairs."""
    import he_2p_pwf as pw
    mp.mp.dps = ea.DPS
    t0 = time.time()
    if hb_av is None:
        hb_av = mp.mpf(dp.fmt(dp.first(omega)["HB"], 45))
    dp.hb.install()
    all_terms((1, 2, 3))
    st = dp.State(omega)
    vec = st.vec
    E = mp.mpf(dp.fmt(st.E, 45))
    X = (vec.V[1], vec.V[2])
    N = hv.vec_dot(X, X)
    p2 = pw.a1_direct(st)["P2"]
    chan = C.chan_for(omega, ver.SETS, 0, steep=pw.LADDERS[ladder] if ladder else ())
    xq = flint.fmpq_mat([[x] for x in st.xq])
    out = {"omega": omega, "ladder": ladder, "sizes": {L: len(b) for L, b in chan.items()}}
    tot_solve, tot_rho = mp.mpf(0), mp.mpf(0)
    old = flint.ctx.prec
    for L in ("S", "Pe", "De"):
        t1 = time.time()
        basis = chan[L]
        n = len(basis)
        mats = ver.build(basis, workers, L=L)
        H, S = C.channel_matrices(L, basis)
        b = C.source_matrix(L, basis, st.basis, "vel") * xq
        lv = C.source_matrix(L, basis, st.basis, "len") * xq
        if L == "S":
            _, qr = ver.sources(basis, ver.div_phi(vec), workers)
        elif L == "Pe":
            D = ver.curl_phi(vec)
            qr = [2 * integ(hp.prim_fn(p), D, mul(ver.QMON, ver.C2)) for p in basis]
        else:
            _, qr = de_sources(basis, de_source_fns(vec, "vel"))
        flint.ctx.prec = prec
        try:
            Ea = flint.arb(mp.nstr(E, ea.DPS + 5))
            Sa = flint.arb_mat(S)
            x = (flint.arb_mat(H) - Ea * Sa).solve(flint.arb_mat(b))
            rho = Sa.solve(flint.arb_mat(lv))
            HB0 = ver._arbm({i: {j: mp.fsum(ver.hb_parts({k: mats[k][i][j] for k in ver.NAMES}).values())
                                 for j in range(n)} for i in range(n)}, n)
            Qm, Sm = ver._arbm(mats["Qm"], n), ver._arbm(mats["S"], n)
            hb = flint.arb(mp.nstr(hb_av, ea.DPS + 5))
            M = HB0 - (Ea * Ea / 2) * Sm + 2 * Ea * Qm - hb * Sm
            qv = flint.arb_mat([[flint.arb(mp.nstr(qr[i], ea.DPS + 5)) - Ea / 2 * flint.arb(b[i, 0])] for i in range(n)])
            w = flint.arb(C.WEIGHTS[L])
            ts = w * ((x.transpose() * M * x)[0, 0] + 2 * (qv.transpose() * x)[0, 0])
            tr = w * ((rho.transpose() * M * rho)[0, 0] - 2 * (qv.transpose() * rho)[0, 0])
            ts, tr = mp.mpf(ts.mid().str(45, radius=False)), mp.mpf(tr.mid().str(45, radius=False))
            dx = max(abs(mp.mpf((x[i, 0] + rho[i, 0]).mid().str(20, radius=False))) for i in range(n))
            big = max(abs(mp.mpf(rho[i, 0].mid().str(20, radius=False))) for i in range(n))
        finally:
            flint.ctx.prec = old
        out[L] = {"n": n, "W term/N, solve": mp.nstr(ts / N, 12), "W term/N, x = -rho": mp.nstr(tr / N, 12),
                  "max|x + rho| / max|rho|": mp.nstr(dx / big, 3), "seconds": round(time.time() - t1)}
        tot_solve += ts / N
        tot_rho += tr / N
    out["P_ver,N(0), solve"] = mp.nstr(tot_solve - p2 / 2, 14)
    out["P_ver(0), x = -rho (closed form by matrices)"] = mp.nstr(tot_rho - p2 / 2, 14)
    out["solve - closed"] = mp.nstr(tot_solve - tot_rho, 4)
    out["seconds"] = round(time.time() - t0)
    print(out, flush=True)
    return out


def timing_de(omega=4, ladder="r4", workers=3, npairs=40, seed=72):
    """³Dᵉ on chan_for(omega) with a steep ladder of he_2p_pwf.LADDERS (rule-like bases; section 86's item 1): the full
    build (j >= i, mirrored) timed, (c1) T + V and S against the exact H and S on the whole basis, and (c2) on npairs
    random pairs (i, j) computed from both bras (steep functions included)."""
    import random
    import he_2p_pwf as pw
    mp.mp.dps = ea.DPS
    all_terms((1, 2, 3))
    basis = C.chan_for(omega, ver.SETS, 0, steep=pw.LADDERS[ladder])["De"]
    n = len(basis)
    t0 = time.time()
    mats = ver.build(basis, workers, L="De")
    t1 = time.time()
    H, S = C.channel_matrices("De", basis)
    t2 = time.time()
    Hm = [[mats["T"][i][j] + mats["V"][i][j] for j in range(n)] for i in range(n)]
    out = {"omega": omega, "ladder": ladder, "n": n, "elements (j >= i)": n * (n + 1) // 2,
           "seconds build": round(t1 - t0), "ms per element and worker": round(1000 * (t1 - t0) * workers / (n * (n + 1) // 2), 1),
           "seconds exact H, S": round(t2 - t1), "(c1) H": mp.nstr(ver._rel(Hm, H), 3), "(c1) S": mp.nstr(ver._rel(mats["S"], S), 3)}
    rng = random.Random(seed)
    pairs = [(rng.randrange(n), rng.randrange(n)) for _ in range(npairs)]
    worst = {k: mp.mpf(0) for k in ("lap", "pfp", "breit", "mult0", "Qm")}
    big = {k: max(abs(mats[k][i][j]) for i in range(n) for j in range(n)) for k in worst}
    small = []
    for i, j in pairs:
        a = element_list(de_first_half(basis[i]), de_full(basis[j]))
        b = element_list(de_first_half(basis[j]), de_full(basis[i]))
        for k in worst:
            worst[k] = max(worst[k], abs(a[k] - b[k]) / big[k])
        small.append(abs(mats["lap"][i][j]) / big["lap"])
    out[f"(c2) on {npairs} random pairs, both bras, over the part's largest element"] = {
        k: mp.nstr(v, 3) for k, v in worst.items()}
    out["smallest |lap element| of those pairs over the largest"] = mp.nstr(min(small), 3)
    out["seconds"] = round(time.time() - t0)
    print(out, flush=True)
    return out


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or args[0] == "check_gen":
        check_gen(int(args[1]) if len(args) > 1 else 1, int(args[2]) if len(args) > 2 else 4)
    elif args[0] == "check_de":
        check_de(int(args[1]) if len(args) > 1 else 1, int(args[2]) if len(args) > 2 else 4)
    elif args[0] == "sabotage_de":
        sabotage_de()
    elif args[0] == "pver0":
        for om in args[1:]:
            pver0(int(om))
    elif args[0] == "pver_n0":
        for om in args[1:]:
            pver_n0(int(om))
    elif args[0] == "timing_de":
        timing_de(int(args[1]) if len(args) > 1 else 4, args[2] if len(args) > 2 else "r4")
