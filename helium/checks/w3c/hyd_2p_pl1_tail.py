"""W3c (blind checker), run 75: exact rows of P_L1(k) for the one-electron hydrogen-like 2p state by a radial reduction,
its large-k constants, and rule HE-E1's tail estimator calibrated on them (NOTES.md section 90). One electron only (and the
product state 1s(r1) 2p(r2), whose rows are the sum of the two): no helium state, no value of E_L1, no QED number. Every
number is an estimate in the sense of PREREGISTRATION.md section 2 (finite basis; FLINT ball arithmetic for the solves).

Why: rule HE-E1 (2³S) took its tail shape beyond K = 1e4, y = k^1.5 R = E + F ln k + (G + H ln k)/sqrt k + I/k (EFGHI),
from He⁺(1s)'s exact rows (section 42). A 2³P state also has a 2p electron, whose part of P_L1's tail had never been
calibrated (section 83's plan, item 4; section 79 did the same for E_L3).

Definition (YPP18 = arXiv:1808.00806v3, `eqL12` and `H4`, one electron, as hyd_pl1.py; V = -Z/r, phi^m = x^m f(r),
summed over m and divided by N = sum_m <phi^m|phi^m>):
    P_L1(k) = (1/N) sum_m [2 <grad dphi^m|G|grad phi^m> + <G grad phi^m|(H4 - E4)|G grad phi^m>],
    G = (E - H - k)^-1,   H4 = -p^4/8 + (Z pi/2) delta^3(r),   dphi = (E - H)'^-1 (H4 - E4) phi,
with <p^4> = |p^2 .|^2 between the intermediate functions (hyd_pl1.py's direct form).

The 2p perturbed function, derived in SymPy (`dphi_2p`; no hand algebra): on 2p, (H4 - E4) phi is pointwise
-(1/8) lap^2 phi - E4 phi (phi(0) = 0, so the delta term drops), E4 = -|p^2 phi|^2/(8N), and the ansatz
dphi = g phi, g = a/r + b ln r + c r + d, solves (E - H) dphi = (H4 - E4) phi identically for one (a, b, c); d makes
<phi|dphi> = 0. For 1s, g is hyd_pl1.py's closed form (derived in SymPy in tests/test_w3c_hyd_pl1.py).

Radial reduction (as hyd_2p_tail.py): d_a (x^m h(r)) = delta_am (h + r h'/3) + H2_am h'/r, so for 2p grad phi and
grad dphi live in l = 0 (S = delta_am, weight W_0 = 3) and l = 2 (S = H2_am, W_2 = 2/3; hyd_2p_tail.weights); for 1s,
d_a h(r) = x_a h'/r in l = 1 (W = 1). In channel l, on chi_n = S(x) e^(-zeta_n r) (radial measure r^(2l+2) dr, the
weights and the 4 pi of the angles taken out):
    S_l, H_l as hyd_2p_tail.py;  p^2 chi = S (2(l+1) zeta/r - zeta^2) e^(-zeta r), so with s = zeta + zeta'
    P4_l = 4(l+1)^2 zeta zeta' (2l)!/s^(2l+1) - 2(l+1) zeta zeta' s (2l+1)!/s^(2l+2) + zeta^2 zeta'^2 (2l+2)!/s^(2l+3);
    the delta term, in l = 0 only: (Z/8) (sum_n x_n)^2 (chi_n(0) = 1; (Z pi/2)/(4 pi) = Z/8).
With M_l(k) = H_l + (k - E) S_l, x_l = M_l^-1 c_l(grad phi) (G = -M^-1 on the basis), the l-th part of N P_L1 is
    W_l [-2 c_l(grad dphi) . x_l + x_l^T (-(1/8) P4_l + (Z/8)[l = 0] 1 1^T - E4 S_l) x_l],
and c_n(u) = Int r^(2l+2) e^(-zeta_n r) u(r) dr for u = e^(-beta r) sum_p (q_p + q'_p ln r) r^p: exact sums of
Gamma(m + 1) s^-(m+1) (1 or digamma(m + 1) - ln s), the coefficients q at 130 digits, in arb.

Large k: k P_L1 = A1 + B1/sqrt k + (C1 ln k + D1)/k + ...; on 2p, B1 = C1 = 0 (they need s-wave density at the
nucleus; tested on the rows). A1 = -2 <grad dphi|grad phi>/N (YPP18 `A1`), exact. The first two terms of
G = -1/k + (H - E)/k^2 - ... give the candidate
    D1 = [2 <grad dphi|(H - E)|grad phi> + <grad phi|(H4 - E4)|grad phi>]/N,
exact if the expansion's next terms are of higher order; for 1s they are not (its D1 has logs). The rows decide: with a
wrong D1, y = k^1.5 R runs like sqrt k times the error.

Tail calibration, rule HE-E1's estimator (he_el1.FORM = EFGHI, WINDOW = (300, 1e4), hep_el1_tail.fit and t_beyond,
unchanged): R = k P_L1 - A1 - B1/sqrt k - (C1 ln k + D1)/k with the state's exact constants, y = k^1.5 R at the P2
nodes of G(12) (he_el2.weights), T = the fitted shape's integral over (K, inf), K = 1e4. The truth
    T_true = Int_K^inf R dk
is Gauss-Legendre in ln k on [1e4, 1e6], [1e6, 1e8], [1e8, 1e10] (NT = 12 nodes each) on the exact rows, plus
2 y_last/1e5 beyond 1e10 (its share is printed); checked with NT + 4 nodes and with the check ladder. The rows: MAIN =
L240 = (240, 0.002 Z, 1.1) and CHECK = L200 = (200, 0.003 Z, 1.12); section 79's L96 and L120 are too sparse for this
integrand above 1e6 (`ladders`).

Run:  python helium/checks/w3c/hyd_2p_pl1_tail.py          (output hyd_2p_pl1_tail_output.txt; 7 minutes on four workers
      for the rows, which are stored in hyd_2p_pl1_tail_rows/ and read back on a rerun)
      python helium/checks/w3c/hyd_2p_pl1_tail.py ladders  (output hyd_2p_pl1_tail_ladders_output.txt: y on five ladders,
      the trials behind the choice of L240 and L200; about a minute)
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

import he_el2  # noqa: E402
import hep_el1_tail as ht  # noqa: E402
import hyd_2p_tail as h2  # noqa: E402
import hyd_el2  # noqa: E402

PREC = 400
LADDERS = dict(h2.LADDERS)      # L96 (96, 0.01 Z, 1.22), L120 (120, 0.01 Z, 1.19), L72: too sparse for 2p above 1e6
LADDERS.update({"L200": (200, "0.003", "1.12"), "L240": (240, "0.002", "1.1")})   # 2p's ladders (run 75's trials)
MAIN, CHECK = "L240", "L200"
NT = 12
WORKERS = 4
K = 10000
FORM, WINDOW = "EFGHI", (300, 10000)            # rule HE-E1's (he_el1.FORM, he_el1.WINDOW)
SUBWINDOWS = ((700, 10000), (300, 6000))        # rule HE-E1's u_tail sub-windows (he_el1.SUBWINDOWS)
r = h2.r
LR = sp.Symbol("LR")            # stands for ln r in the split


# --- exact data --------------------------------------------------------------------------------------------------------

def lap(h, l):
    """The radial Laplacian on S_l(x) h(r): h'' + 2(l + 1) h'/r."""
    return sp.diff(h, r, 2) + 2 * (l + 1) * sp.diff(h, r) / r


def split(expr, beta):
    """expr = e^(-beta r) sum_p (q_p + q'_p ln r) r^p: return {(p, j): q} with j = 0 or 1 the power of ln r (exact)."""
    poly = sp.expand(sp.powsimp(sp.expand(expr) * sp.exp(beta * r)))
    poly = sp.expand(poly.subs(sp.log(r), LR))
    out = {}
    for term in sp.Add.make_args(poly):
        j = sp.degree(term, LR) if term.has(LR) else 0
        assert j in (0, 1), term
        t0 = term.subs(LR, 1) if j else term
        c, p = t0.as_coeff_exponent(r)
        assert not c.has(r) and not c.has(LR), term
        out[(int(p), j)] = out.get((int(p), j), 0) + c
    return {key: v for key, v in out.items() if v != 0}


def mom(m, s, j):
    """Int_0^inf r^m (ln r)^j e^(-s r) dr, exact (m an integer > -1, j = 0 or 1)."""
    assert m > -1, m
    base = sp.factorial(m) / s ** (m + 1)
    return base if j == 0 else base * (sp.harmonic(m) - sp.EulerGamma - sp.log(s))


def pair(da, db, l, s):
    """Int_0^inf r^(2l+2) e^(-s r) a(r) b(r) dr for split data da, db (at most one ln r in each product)."""
    tot = 0
    for (p, j), q in da.items():
        for (pp, jj), qq in db.items():
            assert j + jj <= 1
            tot += q * qq * mom(p + pp + 2 * l + 2, s, j + jj)
    return sp.expand(tot)


@functools.lru_cache(maxsize=None)
def dphi_2p(Z):
    """The 2p perturbed function: (g, E4, residual, overlap), dphi = g phi, by the SymPy ansatz of the docstring."""
    Z = sp.Integer(Z)
    beta = Z / 2
    f = sp.exp(-beta * r)
    E = -Z ** 2 / 8
    a, b, c, d = sp.symbols("a b c d")
    one = {(0, 0): sp.Integer(1)}
    nrm = mom(4, 2 * beta, 0)
    lf = split(lap(f, 1), beta)
    E4 = sp.nsimplify(-pair(lf, lf, 1, 2 * beta) / (8 * nrm))
    E4_pointwise = sp.nsimplify(-pair(one, split(lap(lap(f, 1), 1), beta), 1, 2 * beta) / (8 * nrm))
    assert E4 == E4_pointwise           # no boundary term between |p^2 phi|^2 and <phi|lap^2 phi> on 2p
    src = -lap(lap(f, 1), 1) / 8 - E4 * f
    g = a / r + b * sp.log(r) + c * r + d
    res = split(h2.a_op(g * f, 1, Z, E) - src, beta)
    sol = sp.solve(list(res.values()), [a, b, c], dict=True)
    assert len(sol) == 1, sol
    g = g.subs(sol[0])
    dval = sp.solve(pair(split(g * f, beta), one, 1, 2 * beta), d)
    assert len(dval) == 1
    g = sp.expand(g.subs(d, dval[0]))
    residual = split(h2.a_op(g * f, 1, Z, E) - src, beta)
    overlap = sp.simplify(pair(split(g * f, beta), one, 1, 2 * beta))
    return g, E4, residual, overlap


def c0_1s(Z):
    """hyd_pl1.c0 in SymPy: dphi(1s) = g phi, g = Z/(4r) - (Z^2/2) ln r + c0."""
    Z = sp.Integer(Z)
    return -Z ** 2 / 4 + Z ** 2 / 2 * (sp.Rational(3, 2) - sp.EulerGamma - sp.log(2 * Z))


@functools.lru_cache(maxsize=None)
def state(name, Z):
    """Exact data: E, E4, N, beta and per channel l: (W_l, split of u_l(grad phi), split of u_l(grad dphi))."""
    Zs = sp.Integer(Z)
    W = h2.weights()
    if name == "2p":
        beta = Zs / 2
        f = sp.exp(-beta * r)
        E = -Zs ** 2 / 8
        g, E4, _, _ = dphi_2p(Z)
        N = mom(4, 2 * beta, 0) * W["V1"]
        h = sp.expand(g * f)
        parts = {0: (W["D0"], f + r * sp.diff(f, r) / 3, h + r * sp.diff(h, r) / 3),
                 2: (W["H2"], sp.diff(f, r) / r, sp.diff(h, r) / r)}
    elif name == "1s":
        beta = Zs
        f = sp.exp(-beta * r)
        E = -Zs ** 2 / 2
        E4 = -Zs ** 4 / 8
        g = Zs / (4 * r) - Zs ** 2 / 2 * sp.log(r) + c0_1s(Z)
        N = mom(2, 2 * beta, 0)
        h = sp.expand(g * f)
        parts = {1: (W["V1"], sp.diff(f, r) / r, sp.diff(h, r) / r)}
    else:
        raise ValueError(name)
    ch = {l: (w, split(uf, beta), split(ud, beta), sp.expand(uf)) for l, (w, uf, ud) in parts.items()}
    return {"name": name, "Z": Zs, "E": E, "E4": E4, "N": sp.nsimplify(N), "beta": beta, "ch": ch, "g": g}


def join(d, beta):
    return sp.exp(-beta * r) * sum(q * r ** p * (sp.log(r) if j else 1) for (p, j), q in d.items())


@functools.lru_cache(maxsize=None)
def exact_constants(name, Z):
    """A1 exact; for 2p, B1 = C1 = 0 and the candidate D1 of the docstring; for 1s, hyd_pl1.exact's (projected D1)."""
    st = state(name, Z)
    beta, Zs, E4 = st["beta"], st["Z"], st["E4"]
    A = 0
    D = 0
    p2 = 0
    for l, (w, df, dd, uf) in st["ch"].items():
        A += -2 * w * pair(dd, df, l, 2 * beta)
        p2 += w * pair(df, df, l, 2 * beta)
        if name == "2p":
            hf = split(-h2.a_op(uf, l, Zs, st["E"]), beta)              # (H - E) on grad phi's l part
            D += 2 * w * pair(dd, hf, l, 2 * beta)
            lf = split(lap(uf, l), beta)
            v = -pair(lf, lf, l, 2 * beta) / 8 - E4 * pair(df, df, l, 2 * beta)
            if l == 0:
                v += Zs / 8 * uf.subs(r, 0) ** 2
            D += w * v
    N = st["N"]
    out = {"A1": sp.expand(A / N), "p2": sp.nsimplify(p2 / N)}
    if name == "2p":
        out.update({"B1": sp.Integer(0), "C1": sp.Integer(0), "D1": sp.expand(D / N)})
    else:
        out.update({"B1": sp.sqrt(2) * Zs ** 5, "C1": Zs ** 6,
                    "D1": Zs ** 6 * (-sp.Rational(11, 2) + 7 * sp.log(2) - 2 * sp.log(Zs))})
    return out


@functools.lru_cache(maxsize=None)
def printed_d1_2p(Z):
    """YPP18 appendix A's printed D1 (W3c's transcription in he_d1.py's docstring, source lines 735 to 766 of the v3
    file) reduced to one electron (no electron 2: the r = r12, p2 and r2 terms drop) on hydrogen 2p, term by term:
        T1 = -2 Z <H_A (E - H)'^-1 (r/r^3 . grad)> = -2 Z <dphi_A|K phi>/N,  dphi_A = dphi + (Q - <Q>) phi, Q = -Z/(4r)
             (hyd_pl1.py's one-electron Q; K phi^m = x^m (f + r f')/r^3),
        T2 = E4 (<2/r12> - 4E) -> -4 E E4,   T3 = <(Z/r)(E - V)^2>,
        T4 = -<X>/2, X = (Z^2/r^2)(E - V) - (1/2) p (Z^2/r^2) p,   T5 = (Z/2) <p pi delta3(r) p> = (Z/8) <p 4pi delta p>,
    and the bracket times pi Z delta3(r), with the regularization of <1/r^3>, is zero on 2p (phi(0) = 0). Exact."""
    st = state("2p", Z)
    Zs, beta, E, E4, N = st["Z"], st["beta"], st["E"], st["E4"], st["N"]
    f = sp.exp(-beta * r)
    one = {(0, 0): sp.Integer(1)}
    inv_r = pair(split(f / r, beta), one, 1, 2 * beta) / mom(4, 2 * beta, 0)
    gA = sp.expand(st["g"] - Zs / (4 * r) + Zs / 4 * inv_r)
    T1 = -2 * Zs * pair(split(gA * f, beta), split((f + r * sp.diff(f, r)) / r ** 3, beta), 1, 2 * beta) / N
    T2 = -4 * E * E4
    T3 = Zs * pair(split(f * (E + Zs / r) ** 2 / r, beta), one, 1, 2 * beta) / N
    grad_r2 = sum(w * pair(df, split(uf / r ** 2, beta), l, 2 * beta) for l, (w, df, dd, uf) in st["ch"].items())
    T4 = -(Zs ** 2 * pair(split(f * (E + Zs / r) / r ** 2, beta), one, 1, 2 * beta) - Zs ** 2 * grad_r2 / 2) / (2 * N)
    w0, _, _, u0 = st["ch"][0]
    T5 = w0 * Zs / 8 * u0.subs(r, 0) ** 2 / N
    terms = {key: sp.nsimplify(sp.expand(v)) for key, v in (("T1", T1), ("T2", T2), ("T3", T3), ("T4", T4), ("T5", T5))}
    terms["total"] = sp.nsimplify(sum(terms.values()))
    terms["p_4pi_delta_p"] = sp.nsimplify(3 / N)       # 3 f(0)^2/(N/4pi), hyd_2p_tail.p_delta_p
    return terms


# --- rows on a ladder, by arb solves -----------------------------------------------------------------------------------

def arb_of(q):
    """An exact SymPy number (rationals, EulerGamma, logs) as an arb, through 130 digits."""
    q = sp.nsimplify(q) if q.is_Rational else q
    if q.is_Rational:
        return flint.arb(int(q.p)) / flint.arb(int(q.q))
    return flint.arb(str(sp.N(q, 130)))


class Rows:
    def __init__(self, name, Z, ladder=LADDERS["L96"], prec=PREC):
        self.prec = prec
        self.name, self.Z = name, Z
        with h2._prec(prec):
            self._build(ladder)

    def _build(self, ladder):
        st = state(self.name, self.Z)
        n, z0, gr = ladder
        Z = flint.arb(int(st["Z"]))
        self.E, self.E4, self.N = arb_of(st["E"]), arb_of(st["E4"]), arb_of(st["N"])
        beta = arb_of(st["beta"])
        zetas = [flint.arb(z0) * Z * flint.arb(gr) ** i for i in range(n)]
        self.n = n
        self.zetas = zetas
        self._cache = {}
        self.ch = {}
        for l, (w, df, dd, _) in st["ch"].items():
            f2, f1, f0 = (flint.arb(int(sp.factorial(2 * l + m))) for m in (2, 1, 0))
            S = flint.arb_mat(n, n)
            H = flint.arb_mat(n, n)
            P4 = flint.arb_mat(n, n)
            for i in range(n):
                for j in range(n):
                    a, b = zetas[i], zetas[j]
                    s = a + b
                    S[i, j] = f2 / s ** (2 * l + 3)
                    H[i, j] = f1 * ((l + 1) * a * b - Z * s) / s ** (2 * l + 3)
                    P4[i, j] = (4 * (l + 1) ** 2 * a * b * f0 / s ** (2 * l + 1)
                                - 2 * (l + 1) * a * b * s * f1 / s ** (2 * l + 2) + a ** 2 * b ** 2 * f2 / s ** (2 * l + 3))
            V = -P4 / 8 - self.E4 * S
            if l == 0:
                for i in range(n):
                    for j in range(n):
                        V[i, j] += Z / 8
            self.ch[l] = {"S": S, "H": H, "V": V, "w": arb_of(w), "cf": self._vec(df, l, beta),
                          "cd": self._vec(dd, l, beta)}

    def _vec(self, dat, l, beta):
        v = flint.arb_mat(self.n, 1)
        terms = [(p + 2 * l + 2, j, arb_of(q)) for (p, j), q in dat.items()]
        for i in range(self.n):
            s = self.zetas[i] + beta
            tot = flint.arb(0)
            for m, j, q in terms:
                assert m > -1
                base = flint.arb(m + 1).gamma() / s ** (m + 1)
                tot += q * base * (1 if j == 0 else flint.arb(m + 1).digamma() - s.log())
            v[i, 0] = tot
        return v

    def kp(self, k):
        """k P_L1(k) at k (a decimal string or integer), as an arb (cached by k)."""
        key = str(k)
        if key not in self._cache:
            with h2._prec(self.prec):
                self._cache[key] = self._kp(k)
        return self._cache[key]

    def _kp(self, k):
        k = flint.arb(k)
        tot = flint.arb(0)
        for l, e in self.ch.items():
            M = e["H"] + (k - self.E) * e["S"]
            x = M.solve(e["cf"])
            Vx = e["V"] * x
            t = sum((-2 * e["cd"][i, 0] * x[i, 0] + x[i, 0] * Vx[i, 0] for i in range(self.n)), flint.arb(0))
            tot += e["w"] * t
        return k * tot / self.N

    def p2_basis(self):
        """sum_l W_l c_l^T S_l^-1 c_l / N: <p^2> on the basis (tends to the exact <p^2> as the ladder fills)."""
        with h2._prec(self.prec):
            tot = flint.arb(0)
            for l, e in self.ch.items():
                x = e["S"].solve(e["cf"])
                tot += e["w"] * sum((e["cf"][i, 0] * x[i, 0] for i in range(self.n)), flint.arb(0))
            return tot / self.N


def to_mp(a):
    return mp.mpf(a.mid().str(60, radius=False))


def radius(a):
    return float(a.rad())


# --- the calibration ---------------------------------------------------------------------------------------------------

def consts_mp(name, Z):
    c = exact_constants(name, Z)
    return {key: mp.mpf(sp.N(c[key], 60)) for key in ("A1", "B1", "C1", "D1")}


def R_of(kp, k, c):
    return kp - c["A1"] - c["B1"] / mp.sqrt(k) - (c["C1"] * mp.log(k) + c["D1"]) / k


def kstr(k):
    with mp.workdps(60):
        return mp.nstr(mp.mpf(k), 45, strip_zeros=False)


def truth_nodes(nt):
    with mp.workdps(60):
        return [(kstr(k), w) for a, b in ((10 ** 4, 10 ** 6), (10 ** 6, 10 ** 8), (10 ** 8, 10 ** 10))
                for k, w in h2.gl_panel(mp.mpf(a), mp.mpf(b), nt)]


HIGH = list(range(4, 23))       # half decades 1e2 .. 1e11


def high_ks():
    return [kstr(mp.mpf(10) ** (mp.mpf(e2) / 2)) for e2 in HIGH]


def all_ks():
    p2 = [ks for ks, (panel, _) in he_el2.weights().items() if panel == "P2"]
    return p2 + [k for k, _ in truth_nodes(NT)] + [k for k, _ in truth_nodes(NT + 4)] + high_ks()


_JOB = None


def _kp_job(ks):
    v = _JOB.kp(ks)
    return v.mid().str(60, radius=False), float(v.rad())


ROWS_DIR = os.path.join(HERE, "hyd_2p_pl1_tail_rows")


def rows_of(name, Z, lab, workers=WORKERS):
    """{k string: (k P_L1 as mpf, ball radius)} at every node of the calibration, on ladder lab; stored in ROWS_DIR."""
    import json
    import multiprocessing as mpc
    global _JOB
    _JOB = Rows(name, Z, LADDERS[lab])
    path = os.path.join(ROWS_DIR, f"{name}_Z{Z}_{lab}.json")
    if os.path.exists(path):
        d = json.load(open(path))["rows"]
        return {k: (mp.mpf(a), rad) for k, (a, rad) in d.items()}, _JOB
    ks = all_ks()
    with mpc.get_context("fork").Pool(workers) as pool:
        vals = pool.map(_kp_job, ks, chunksize=1)
    os.makedirs(ROWS_DIR, exist_ok=True)
    with open(path, "w") as fh:
        json.dump({"what": f"k P_L1(k) of hydrogen-like {name}, Z = {Z}, ladder {lab} {LADDERS[lab]}, FLINT arb at "
                           f"{PREC} bits: [midpoint, ball radius] (W3c run 75, hyd_2p_pl1_tail.py)",
                   "rows": dict(zip(ks, vals))}, fh, indent=0)
    return {k: (mp.mpf(a), rad) for k, (a, rad) in zip(ks, vals)}, _JOB


def truth(R, c, nt=NT):
    """T_true = Int_1e4^inf R dk on the rows R, its y at 1e10 and the share beyond 1e10 (2 y/sqrt k)."""
    tot = sum(w * R_of(R[k][0], mp.mpf(k), c) for k, w in truth_nodes(nt))
    k = mp.mpf(10) ** 10
    last = k ** mp.mpf("1.5") * R_of(R[kstr(k)][0], k, c)
    beyond = 2 * last / mp.sqrt(k)
    return tot + beyond, last, beyond


def p2_points(R, c):
    """(k, y) at G(12)'s P2 nodes."""
    pts = []
    for ks, (panel, _) in he_el2.weights().items():
        if panel == "P2":
            k = mp.mpf(ks)
            pts.append((k, k ** mp.mpf("1.5") * R_of(R[ks][0], k, c)))
    return sorted(pts)


def estimate(pts, form, window):
    sel = [p for p in pts if window[0] <= p[0] <= window[1]]
    sol, rms = ht.fit(sel, form)
    return ht.t_beyond(form, sol, K), sol, rms, len(sel)


def main():
    mp.mp.dps = 40
    t0 = time.time()
    print("W3c run 75: one-electron P_L1(k) of 2p by a radial reduction, and rule HE-E1's tail estimator on it "
          "(NOTES.md section 90; one electron only, no helium number)\n")

    print("1. The 2p perturbed function dphi = g phi (SymPy ansatz):")
    for Z in (1, 2):
        g, E4, res, ov = dphi_2p(Z)
        print(f"  Z = {Z}: g = {g};  E4 = {E4} (textbook -(Z^4/2n^4)(n/(l+1/2) - 3/4) = "
              f"{-sp.Integer(Z) ** 4 / 32 * (sp.Rational(4, 3) - sp.Rational(3, 4))});  residual terms left {len(res)};  "
              f"<phi|dphi> = {ov}")
    print("\n2. Exact constants (A1 = -2<grad dphi|grad phi>/N; 2p: the candidate D1 from the first two terms of G):")
    for name in ("2p", "1s"):
        for Z in (1, 2):
            c = exact_constants(name, Z)
            print(f"  {name}, Z = {Z}: <p^2> = {c['p2']},  A1 = {c['A1']},  B1 = {c['B1']},  C1 = {c['C1']},  "
                  f"D1 = {c['D1']} = {sp.N(c['D1'], 15)}")
    print("  YPP18 appendix A's printed D1 reduced to one electron on 2p (printed_d1_2p; he_d1.py's transcription):")
    for Z in (1, 2):
        d = printed_d1_2p(Z)
        print(f"  Z = {Z}: T1 (-2Z<dphi_A|K phi>) {d['T1']}, T2 (-4E E4) {d['T2']}, T3 (<(Z/r)(E - V)^2>) {d['T3']}, "
              f"T4 (-<X>/2) {d['T4']}, T5 ((Z/2)<p pi delta p>) {d['T5']}; sum {d['total']}, minus the candidate D1 "
              f"{sp.nsimplify(d['total'] - exact_constants('2p', Z)['D1'])}; <p 4pi delta p> = {d['p_4pi_delta_p']}")
    print(f"  [{time.time() - t0:.0f} s]\n")

    print("3. The radial code on 1s against hyd_pl1.py (another code: its own matrices and sources, mpmath LU at 60 "
          "digits), Z = 2, ladder L96:")
    import hyd_pl1
    with mp.workdps(60):
        R1 = Rows("1s", 2, LADDERS["L96"])
        old = hyd_pl1.Rows(2, hyd_pl1.LADDERS[2])
        worst = 0
        for ks in ("3", "100", "12345.5", "1e7"):
            a = to_mp(R1.kp(ks))
            b = mp.mpf(ks) * old.pl1(mp.mpf(ks))
            worst = max(worst, abs(a - b) / abs(b))
            print(f"  k = {ks}: k P_L1 = {mp.nstr(a, 25)} (this code), {mp.nstr(b, 25)} (hyd_pl1); relative "
                  f"{mp.nstr((a - b) / b, 3)}")
        print(f"  largest relative difference {mp.nstr(worst, 3)}")
    print(f"  [{time.time() - t0:.0f} s]\n")

    for Z in (2, 1):
        c = consts_mp("2p", Z)
        R, Rm = rows_of("2p", Z, MAIN)
        Rc, Rcm = rows_of("2p", Z, CHECK)
        print(f"4. The 2p rows at large k, Z = {Z}: {MAIN} {LADDERS[MAIN]} and {CHECK} {LADDERS[CHECK]} (largest ball "
              f"radius {max(v[1] for v in R.values()):.1e}); y = k^1.5 (k P_L1 - A1 - D1/k) with the candidate D1:")
        p2x = mp.mpf(sp.N(exact_constants("2p", Z)["p2"], 50))
        print(f"  <p^2> on the basis minus exact: {mp.nstr(to_mp(Rm.p2_basis()) - p2x, 3)} ({MAIN}), "
              f"{mp.nstr(to_mp(Rcm.p2_basis()) - p2x, 3)} ({CHECK})")
        print("  k        k P_L1 (main)                  (kP - A1) k (main)     y (main)            y (check) - y (main)")
        hy = []
        for ks in high_ks():
            k = mp.mpf(ks)
            y = k ** mp.mpf("1.5") * R_of(R[ks][0], k, c)
            yc = k ** mp.mpf("1.5") * R_of(Rc[ks][0], k, c)
            hy.append((k, y))
            print(f"  {mp.nstr(k, 3):8s} {mp.nstr(R[ks][0], 26):30s} {mp.nstr((R[ks][0] - c['A1']) * k, 16):22s} "
                  f"{mp.nstr(y, 12):19s} {mp.nstr(yc - y, 3)}")
        k8 = mp.mpf(10) ** 8
        print(f"  B1 = 0: (kP - A1) sqrt k at 1e8 = {mp.nstr((R[kstr(k8)][0] - c['A1']) * mp.sqrt(k8), 6)}")
        sel = [(k, (R[kstr(k)][0] - c["A1"]) * k) for k, _ in hy if 10 ** 5 <= k <= 10 ** 10]
        A = mp.matrix([[1, 1 / mp.sqrt(k), mp.log(k) / mp.sqrt(k), 1 / k] for k, _ in sel])
        sol = mp.qr_solve(A, mp.matrix([v for _, v in sel]))[0]
        print(f"  D1 fitted on the main rows (1e5 to 1e10, D1 + (E + F ln k)/sqrt k + G/k): {mp.nstr(sol[0], 15)}; "
              f"candidate {mp.nstr(c['D1'], 15)}; fitted - candidate {mp.nstr(sol[0] - c['D1'], 3)}")
        for lo, hi in ((10 ** 4, 10 ** 10), (10 ** 6, 10 ** 10), (10 ** 6, 10 ** 11)):
            for form in ("EGHI", "EFGHI"):
                selh = [p for p in hy if lo <= p[0] <= hi]
                sol, rms = ht.fit(selh, form)
                print(f"  fit {form} of y from {mp.nstr(lo, 2)} to {mp.nstr(hi, 2)} ({len(selh)} points): "
                      + ", ".join(f"{nm} {mp.nstr(s, 8)}" for nm, s in zip(ht.NAMES[form], sol)) + f"; rms {mp.nstr(rms, 3)}")
        pdp = 3 / state("2p", Z)["N"]          # 3 f(0)^2/(N/4pi), f(0) = 1, as hyd_2p_tail.p_delta_p
        print(f"  <p 4pi delta p> (m-averaged, 3 f(0)^2/(N/4pi)) = {pdp}; the fitted E over Z^2 sqrt2 <p 4pi delta p>: "
              f"{mp.nstr(ht.fit([p for p in hy if 10 ** 6 <= p[0] <= 10 ** 11], 'EGHI')[0][0] / (Z ** 2 * mp.sqrt(2) * mp.mpf(sp.N(pdp, 30))), 8)}")
        print(f"  [{time.time() - t0:.0f} s]\n")

        print(f"5. Rule HE-E1's estimator on the exact 2p rows, Z = {Z} (K = 1e4; T - true):")
        T_true, last, beyond = truth(R, c)
        T_true2, _, _ = truth(R, c, NT + 4)
        T_truec, _, _ = truth(Rc, c)
        print(f"  true tail {mp.nstr(T_true, 12)} ({MAIN}, {NT} nodes per two decades); with {NT + 4} nodes "
              f"{mp.nstr(T_true2 - T_true, 3)}; {CHECK} {mp.nstr(T_truec - T_true, 3)}; y at 1e10 {mp.nstr(last, 8)}, "
              f"share beyond 1e10 {mp.nstr(beyond, 4)}")
        pts = p2_points(R, c)
        ptsc = p2_points(Rc, c)
        print("  P2 nodes (k, y): " + ", ".join(f"({mp.nstr(k, 5)}, {mp.nstr(y, 8)})" for k, y in pts))
        print(f"  {CHECK} - {MAIN} in y on P2: {mp.nstr(max(abs(a[1] - b[1]) for a, b in zip(pts, ptsc)), 3)}")
        for form in ("EFGHI", "EGHI", "EFGH", "EFGI", "EGH"):
            for win in (WINDOW,) + SUBWINDOWS + ((100, 10000),):
                T, sol, rms, n = estimate(pts, form, win)
                print(f"    {form:6s} window {str(win):14s}: n {n:2d}  tail {mp.nstr(T, 10):14s} - true "
                      f"{mp.nstr(T - T_true, 3):10s} ({mp.nstr((T - T_true) / abs(T_true), 2)} rel)  rms {mp.nstr(rms, 3)}"
                      "  coefficients " + ", ".join(mp.nstr(s, 6) for s in sol))
        T, sol, rms, n = estimate(pts, FORM, WINDOW)
        err = T - T_true
        sub = [estimate(pts, FORM, w)[0] - T for w in SUBWINDOWS]
        print(f"  rule HE-E1's form and window: error {mp.nstr(err, 4)} in I1 ({mp.nstr(err * 2 / (3 * mp.pi), 4)} in "
              f"E_L1); its sub-windows move T by {mp.nstr(sub[0], 3)} and {mp.nstr(sub[1], 3)}")
        if Z == 2:
            print(f"  He+ (1s, Z = 2), the same estimator (rule HE-E1's hep, NOTES.md section 45): -0.0872 in I1. So on "
                  f"the product state 1s(r1) 2p(r2) at Z = 2 the error is {mp.nstr(err - mp.mpf('0.0872'), 4)} (the fit "
                  f"is linear in y, so the errors add); 2p's share {mp.nstr(err / mp.mpf('-0.0872'), 3)}")
        print(f"  [{time.time() - t0:.0f} s]\n")
    print(f"total {time.time() - t0:.0f} s")


def ladders():
    """y of 2p (Z = 2) on sparser ladders against the main one, at k = 1e4 .. 1e10 (run 75's ladder trials)."""
    mp.mp.dps = 40
    c = consts_mp("2p", 2)
    trial = {"L96": LADDERS["L96"], "L120": LADDERS["L120"], "L160": (160, "0.01", "1.15"), "L200": LADDERS["L200"],
             "L240": LADDERS["L240"]}
    ks = [kstr(mp.mpf(10) ** e) for e in range(4, 11)]
    print("y = k^1.5 (k P_L1 - A1 - D1/k) of hydrogen 2p, Z = 2, on five ladders (n, z0/Z, ratio):")
    ys = {}
    for lab, lad in trial.items():
        R = Rows("2p", 2, lad)
        ys[lab] = [mp.mpf(k) ** mp.mpf("1.5") * R_of(to_mp(R.kp(k)), mp.mpf(k), c) for k in ks]
    print("  k      " + "".join(f"{lab + ' ' + str(trial[lab]):34s}" for lab in trial))
    for i, k in enumerate(ks):
        print(f"  {mp.nstr(mp.mpf(k), 2):6s} " + "".join(f"{mp.nstr(ys[lab][i], 10):34s}" for lab in trial))
    print("  minus L240:")
    for i, k in enumerate(ks):
        print(f"  {mp.nstr(mp.mpf(k), 2):6s} " + "".join(f"{mp.nstr(ys[lab][i] - ys['L240'][i], 3):34s}" for lab in trial))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "ladders":
        ladders()
    else:
        main()
