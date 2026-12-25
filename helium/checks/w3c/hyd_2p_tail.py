"""W3c (blind checker), run 66: exact rows of P_L3(k) for the one-electron hydrogen-like 1s and 2p states by a radial
reduction, and rule HE-E3's tail estimator calibrated on them (NOTES.md section 79). One electron only (and the product
state 1s(r1) 2p(r2), whose rows are the sum of the two): no helium state, no value of E_L3, no QED number. Every number is
an estimate in the sense of PREREGISTRATION.md section 2 (finite basis, ball arithmetic for the solves).

Why: rule HE-E3 (2³S) took its tail shape beyond K = 1e4, y = k^1.5 Rs = E + (G + H ln k)/sqrt k + I/k (EGHI), from
He⁺(1s)'s exact rows (section 31). A 2³P state also has a 2p electron. Its own part of the tail was never calibrated. This
script measures it on the exact one-electron 2p rows, and on 1s + 2p, before any rule for E_L3 of 2³P is written.

Definitions as in hyd_2p_pl3.py (one electron, V = -Z/r, phi^m = x^m f(r)): X = (x_j d_i phi^m) made symmetric and
traceless in ij, Y = 2 r^2 d_j phi^m - x_j (x . grad) phi^m, v = d_j phi^m, a_Q = (E - H) Q, G = (E - H - k)^-1, and
    k R(k)/10 = (k/10N) [3 sum <a_X|G|a_X> - 2 sum <a_Y|G|a_v>],   N = sum_m <phi^m|phi^m>,
whose large-k form is A3 + B3/sqrt k + (C3 ln k + D3)/k + ..., with (hyd_2p_pl3.py) A3 = -(3|a_X|^2 - 2 a_Y.a_v)/(10N)
and, for 2p, D3 = (3 <a_X|(H - E)|a_X> - 2 <(H - E) a_Y|a_v>)/(10N).

Radial reduction (derived here by hand only as far as the split into solid harmonics; every coefficient is SymPy, and the
split is checked by the exact A3, D3 below against hyd_2p_pl3.py's independent Cartesian quadrature). Each source is a sum
of g(r) S(x), S a solid harmonic of degree l, so (E - H)(g S) = [E g + (g'' + 2(l+1) g'/r)/2 + Z g/r] S and G acts in
channel l alone. Summed over components, <g S|G|h S> = w_l <g|G_l|h> with radial measure r^(2l+2) dr and the angular
weight w_l = sum_comp Int |S(n)|^2 dOmega (SymPy, `weights`). With x_i x_j x_m = H3_ijm + (r^2/5)(d_ij x_m + d_im x_j +
d_jm x_i) and x_j x_m = H2_jm + (r^2/3) d_jm:
  2p (f = e^(-Z r/2), E = -Z^2/8):
    X: l = 1, g = f/2 + r f'/5, S = d_im x_j + d_jm x_i - (2/3) d_ij x_m;   l = 3, g = f'/r, S = H3_ijm
    Y: l = 0, g = r^2 (5 f + r f')/3, S = d_jm;                               l = 2, g = r f' - f, S = H2_jm
    v: l = 0, g = f + r f'/3, S = d_jm;                                       l = 2, g = f'/r, S = H2_jm
  1s (f = e^(-Z r), E = -Z^2/2; S = 1):
    X: l = 2, g = f'/r, S = H2_ij;   Y: l = 1, g = r f', S = x_j;   v: l = 1, g = f'/r, S = x_j.
Basis per channel (as hyd_pl3.py): S(x) e^(-zeta_n r) on an even-tempered ladder; with s = zeta + zeta',
    S_l = (2l+2)!/s^(2l+3),  H_l = (2l+1)! ((l+1) zeta zeta' - Z s)/s^(2l+3),  M_l(k) = H_l + (k - E) S_l,
and <a|G|b> = -c_a^T M_l^-1 c_b with c_n = Int r^(2l+2) e^(-zeta_n r) a(r) dr (exact sums of Gamma functions).
The solves are FLINT arb_mat at PREC bits (ball arithmetic; the radii are printed).

Tail calibration, rule HE-E3's estimator (he_el3.fit_tail, t_of, unchanged): Rs = k R/10 - A3 - B3/sqrt k - (C3 ln k +
D3)/k with each state's exact constants (2p: B3 = C3 = 0, tested on the rows), y = k^1.5 Rs at the P2 nodes of G(12)
(he_el3.weights), fit on a window, T = the fitted shape's integral over (K, inf), K = 1e4. The truth
    T_true = Int_K^inf Rs dk
is Gauss-Legendre in ln k on [1e4, 1e6], [1e6, 1e8], [1e8, 1e10] (NT nodes each) on the exact rows, plus 2 E_inf/sqrt(1e10)
beyond, E_inf being y at the last node (its share is printed). The quadrature is checked with NT and NT + 8 nodes, and the
rows with a second ladder.

Run:  python helium/checks/w3c/hyd_2p_tail.py            (output hyd_2p_tail_output.txt; about 2 minutes)
      python helium/checks/w3c/hyd_2p_tail.py cutoffs    (output hyd_2p_tail_cutoffs_output.txt; the same estimator with
      K = 10^3, 10^3.5 and 10^4, fitted on 12 Gauss-Legendre nodes in ln k on [1e2, K] as in section 58; about a minute)
      python helium/checks/w3c/hyd_2p_tail.py pstates    (output hyd_2p_tail_pstates_output.txt; added after the first
      push: the k^-3/2 coefficient E of the 2p and 3p tails against -(5 sqrt2/3) Z^2 <p 4pi delta p>; under a minute)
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

import he_el3  # noqa: E402
import hyd_el2  # noqa: E402

PREC = 400                      # bits for the arb solves
LADDERS = {"L96": (96, "0.01", "1.22"), "L72": (72, "0.02", "1.3"), "L120": (120, "0.01", "1.19")}
# (n, z0/Z, ratio): L96 and L72 as hyd_el3.py's; L120 reaches four times further in zeta, a little denser
NT = 20
r = sp.symbols("r", positive=True)


# --- the radial sources, exact -----------------------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def weights():
    """w_l / 4 pi for each tensor S of the docstring, by SymPy on the unit sphere."""
    th, ph = sp.symbols("theta phi", real=True)
    n = [sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)]
    d = lambda a, b: 1 if a == b else 0
    R3 = range(3)
    S = {
        "X1": [[[d(i, m) * n[j] + d(j, m) * n[i] - sp.Rational(2, 3) * d(i, j) * n[m] for m in R3] for j in R3] for i in R3],
        "X3": [[[n[i] * n[j] * n[m] - (d(i, j) * n[m] + d(i, m) * n[j] + d(j, m) * n[i]) / 5 for m in R3] for j in R3]
               for i in R3],
        "H2": [[n[j] * n[m] - sp.Rational(1, 3) * d(j, m) for m in R3] for j in R3],
        "D0": [[d(j, m) for m in R3] for j in R3],
        "V1": [n[j] for j in R3],
    }
    out = {}
    for key, T in S.items():
        flat = list(sp.flatten(T))
        dens = sp.simplify(sum(t ** 2 for t in flat))
        out[key] = sp.nsimplify(sp.integrate(sp.integrate(dens * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2 * sp.pi))
                                / (4 * sp.pi))
    return out


def state(name, Z):
    """Exact data of the one-electron state: E, N/4pi, and per part ('X', 'Y', 'v') the list of (l, g, w_l/4pi)."""
    Z = sp.Integer(Z)
    W = weights()
    if name in ("2p", "3p"):
        f = sp.exp(-Z * r / 2) if name == "2p" else (1 - Z * r / 6) * sp.exp(-Z * r / 3)
        fp = sp.diff(f, r)
        E = -Z ** 2 / 8 if name == "2p" else -Z ** 2 / 18
        N = sp.integrate(f ** 2 * r ** 4, (r, 0, sp.oo)) * W["V1"]
        parts = {"X": [(1, f / 2 + r * fp / 5, W["X1"]), (3, fp / r, W["X3"])],
                 "Y": [(0, r ** 2 * (5 * f + r * fp) / 3, W["D0"]), (2, r * fp - f, W["H2"])],
                 "v": [(0, f + r * fp / 3, W["D0"]), (2, fp / r, W["H2"])]}
        beta = Z / 2 if name == "2p" else Z / 3
    elif name == "1s":
        f = sp.exp(-Z * r)
        fp = sp.diff(f, r)
        E = -Z ** 2 / 2
        N = sp.integrate(f ** 2 * r ** 2, (r, 0, sp.oo))
        parts = {"X": [(2, fp / r, W["H2"])], "Y": [(1, r * fp, W["V1"])], "v": [(1, fp / r, W["V1"])]}
        beta = Z
    else:
        raise ValueError(name)
    return {"name": name, "Z": Z, "E": E, "N": N, "parts": parts, "beta": beta}


def a_op(g, l, Z, E):
    """(E - H) on g(r) S_l, radial part."""
    return E * g + (sp.diff(g, r, 2) + 2 * (l + 1) * sp.diff(g, r) / r) / 2 + Z * g / r


def laurent(expr, beta):
    """expr = e^(-beta r) sum_p q_p r^p: return {p: q_p} (exact)."""
    poly = sp.expand(sp.simplify(expr * sp.exp(beta * r)))
    out = {}
    for term in sp.Add.make_args(poly):
        c, p = term.as_coeff_exponent(r)
        assert not c.has(r), term
        out[int(p)] = out.get(int(p), 0) + c
    return out


def sources(st):
    """Per channel l: the Laurent data of a_X, a_Y, a_v, and the weights."""
    Z, E, beta = st["Z"], st["E"], st["beta"]
    ch = {}
    for part, lst in st["parts"].items():
        for l, g, w in lst:
            ch.setdefault(l, {"w": w})
            ch[l][part] = laurent(a_op(g, l, Z, E), beta)
            ch[l][part + "_g"] = g
    return ch


def pair(da, db, l, beta2):
    """Int_0^inf r^(2l+2) e^(-beta2 r) a(r) b(r) dr for Laurent data da, db (exact; asserts convergence)."""
    tot = 0
    for p, q in da.items():
        for pp, qq in db.items():
            n = p + pp + 2 * l + 2
            assert n > -1, (p, pp, l)
            tot += q * qq * sp.factorial(n) / beta2 ** (n + 1)
    return sp.nsimplify(tot)


def exact_constants(st):
    """A3 and (for 2p) D3 in closed form, from the radial sources; B3, C3, D3 of 1s from hyd_pl3.py's docstring."""
    ch = sources(st)
    Z, E, beta = st["Z"], st["E"], st["beta"]
    A = 0
    D = 0
    two_p = st["name"] in ("2p", "3p")      # 1s's D3 pairing needs finite parts (hyd_s_pl3.py); its closed form is used
    for l, c in ch.items():
        w = c["w"]
        if "X" in c:
            A += 3 * w * pair(c["X"], c["X"], l, 2 * beta)
            if two_p:
                hx = laurent(-a_op(sp.exp(-beta * r) * sum(q * r ** p for p, q in c["X"].items()), l, Z, E), beta)
                D += 3 * w * pair(c["X"], hx, l, 2 * beta)
        if "Y" in c:
            A -= 2 * w * pair(c["Y"], c["v"], l, 2 * beta)
            if two_p:
                hy = laurent(-a_op(sp.exp(-beta * r) * sum(q * r ** p for p, q in c["Y"].items()), l, Z, E), beta)
                D -= 2 * w * pair(hy, c["v"], l, 2 * beta)
    A3 = sp.nsimplify(-A / (10 * st["N"]))
    if two_p:
        return {"A3": A3, "B3": sp.Integer(0), "C3": sp.Integer(0), "D3": sp.nsimplify(D / (10 * st["N"]))}
    Z = st["Z"]
    return {"A3": A3, "B3": 8 * sp.sqrt(2) * Z ** 5, "C3": -8 * Z ** 6,     # hyd_el3.constants (its docstring)
            "D3": Z ** 6 * (-10 + 24 * sp.log(2) + 16 * sp.log(Z))}


def p_delta_p(st):
    """<p . 4 pi delta(r) p> on the m-averaged p state, sum_m |grad phi^m(0)|^2 4 pi / N = 3 f(0)^2/(N/4pi), exact."""
    g = st["parts"]["v"][0][1]          # the l = 0 part of v = grad phi is f + r f'/3, which is f(0) at r = 0
    return sp.nsimplify(3 * sp.limit(g, r, 0) ** 2 / st["N"])


# --- rows on a ladder, by arb solves -----------------------------------------------------------------------------------

class _prec:
    """FLINT's working precision for a block, restored afterwards (so no other code sees PREC)."""
    def __init__(self, bits):
        self.bits = bits

    def __enter__(self):
        self.old = flint.ctx.prec
        flint.ctx.prec = self.bits

    def __exit__(self, *exc):
        flint.ctx.prec = self.old


class Rows:
    def __init__(self, st, ladder=LADDERS["L96"], prec=PREC):
        self.prec = prec
        with _prec(prec):
            self._build(st, ladder)

    def _build(self, st, ladder):
        n, z0, g = ladder
        self.st = st
        Z = flint.arb(int(st["Z"]))
        self.E = flint.arb(str(sp.Rational(st["E"]).p)) / flint.arb(str(sp.Rational(st["E"]).q))
        beta = flint.arb(str(sp.Rational(st["beta"]).p)) / flint.arb(str(sp.Rational(st["beta"]).q))
        zetas = [flint.arb(z0) * Z * flint.arb(g) ** i for i in range(n)]
        self.n = n
        self._cache = {}
        self.ch = {}
        for l, c in sources(st).items():
            fs, fh = flint.arb(sp.factorial(2 * l + 2).p), flint.arb(sp.factorial(2 * l + 1).p)
            S = flint.arb_mat(n, n)
            H = flint.arb_mat(n, n)
            for i in range(n):
                for j in range(n):
                    s = zetas[i] + zetas[j]
                    S[i, j] = fs / s ** (2 * l + 3)
                    H[i, j] = fh * ((l + 1) * zetas[i] * zetas[j] - Z * s) / s ** (2 * l + 3)

            def vec(dat):
                v = flint.arb_mat(n, 1)
                for i in range(n):
                    tot = flint.arb(0)
                    for p, q in dat.items():
                        q = sp.Rational(q)
                        m = p + 2 * l + 3
                        tot += flint.arb(q.p) / flint.arb(q.q) * flint.arb(sp.factorial(m - 1).p) / (zetas[i] + beta) ** m
                    v[i, 0] = tot
                return v
            entry = {"S": S, "H": H, "w": flint.arb(sp.Rational(c["w"]).p) / flint.arb(sp.Rational(c["w"]).q)}
            for part in ("X", "Y", "v"):
                if part in c:
                    entry[part] = vec(c[part])
            self.ch[l] = entry
        Nq = sp.Rational(st["N"] / sp.Integer(1)) if st["N"].is_Rational else None
        assert Nq is not None
        self.N = flint.arb(Nq.p) / flint.arb(Nq.q)

    def kr(self, k):
        """k R(k)/10 at k (a decimal string or integer), as an arb (cached by k)."""
        key = str(k)
        if key not in self._cache:
            with _prec(self.prec):
                self._cache[key] = self._kr(k)
        return self._cache[key]

    def _kr(self, k):
        k = flint.arb(k)
        tot = flint.arb(0)
        for l, e in self.ch.items():
            M = e["H"] + (k - self.E) * e["S"]
            if "X" in e:
                x = M.solve(e["X"])
                tot += -3 * e["w"] * sum((e["X"][i, 0] * x[i, 0] for i in range(self.n)), flint.arb(0))
            if "Y" in e:
                x = M.solve(e["v"])
                tot += 2 * e["w"] * sum((e["Y"][i, 0] * x[i, 0] for i in range(self.n)), flint.arb(0))
        return k * tot / (10 * self.N)


def to_mp(a):
    return mp.mpf(a.mid().str(60, radius=False))


# --- the calibration ---------------------------------------------------------------------------------------------------

def gl_panel(a, b, n):
    x, w = hyd_el2.gl(n)
    sa, sb = mp.log(a), mp.log(b)
    return [(mp.exp((sb - sa) / 2 * xi + (sa + sb) / 2), wi * (sb - sa) / 2 * mp.exp((sb - sa) / 2 * xi + (sa + sb) / 2))
            for xi, wi in zip(x, w)]


def rs_of(kr, k, c):
    return kr - c["A3"] - c["B3"] / mp.sqrt(k) - (c["C3"] * mp.log(k) + c["D3"]) / k


def truth(rowsets, c, nt=NT):
    """T_true = Int_1e4^inf Rs dk on the exact rows (sum over rowsets), its last y and the share beyond 1e10."""
    tot, last = mp.mpf(0), None
    for a, b in ((10 ** 4, 10 ** 6), (10 ** 6, 10 ** 8), (10 ** 8, 10 ** 10)):
        for k, w in gl_panel(mp.mpf(a), mp.mpf(b), nt):
            kr = sum(to_mp(R.kr(mp.nstr(k, 50))) for R in rowsets)
            tot += w * rs_of(kr, k, c)
    k = mp.mpf(10) ** 10
    kr = sum(to_mp(R.kr(mp.nstr(k, 50))) for R in rowsets)
    last = k ** mp.mpf("1.5") * rs_of(kr, k, c)
    beyond = 2 * last / mp.sqrt(k)
    return tot + beyond, last, beyond


def fit_high(rows, c, e_lo, e_hi):
    """EGHI least squares on y at k = 10^(e/2), e = e_lo .. e_hi (half decades), on the exact rows."""
    pts = []
    for e2 in range(e_lo, e_hi + 1):
        k = mp.mpf(10) ** (mp.mpf(e2) / 2)
        pts.append((k, k ** mp.mpf("1.5") * rs_of(to_mp(rows.kr(mp.nstr(k, 50))), k, c)))
    sol, T, rms = he_el3.fit_tail(pts, "EGHI")
    return sol, rms


def estimator_lines(pts, T_true, label):
    out = []
    for form in ("EGHI", "EGHI+d", "EGH", "EGI", "eFGH"):
        for win in ((300, 10000), (700, 10000), (300, 8100), (100, 10000)):
            sel = [q for q in pts if win[0] <= q[0] <= win[1]]
            npar = {"EGHI": 4, "EGHI+d": 5, "EGH": 3, "EGI": 3, "eFGH": 4}[form]
            if len(sel) < npar + 1:
                continue
            sol, T, rms = he_el3.fit_tail(sel, form)
            Tt = T - (sol[4] * (he_el3.K - 1) if form == "EGHI+d" else 0)
            out.append(f"    {label} {form:6s} window {win}: n {len(sel)}  tail {mp.nstr(Tt, 10)}  - true "
                       f"{mp.nstr(Tt - T_true, 3)} ({mp.nstr((Tt - T_true) / abs(T_true), 2)} rel)  rms {mp.nstr(rms, 3)}  "
                       "coefficients " + ", ".join(mp.nstr(x, 6) for x in sol))
    return out


def main():
    mp.mp.dps = 40
    t0 = time.time()
    W = weights()
    print("angular weights w_l/4pi: " + ", ".join(f"{k} {v}" for k, v in W.items()))
    st1, st2 = state("1s", 2), state("2p", 2)
    c1x, c2x = exact_constants(st1), exact_constants(st2)
    import hyd_el3
    ex1 = hyd_el3.constants(2)
    c1 = {k: mp.mpf(sp.N(v, 50)) for k, v in c1x.items()}
    for k in ("A3", "B3", "C3", "D3"):
        assert abs(c1[k] - ex1[k]) < mp.mpf(10) ** -30, k
    c2 = {k: mp.mpf(sp.N(v, 50)) for k, v in c2x.items()}
    pdp = p_delta_p(st2)
    e_conj = -5 * sp.sqrt(2) / 3 * st2["Z"] ** 2 * pdp
    print(f"1s (Z = 2): A3 {c1x['A3']} by the radial sources, equal to hyd_el3.constants(2) with its B3, C3, D3")
    print(f"2p (Z = 2): exact A3 {c2x['A3']} = {mp.nstr(c2['A3'], 15)}, D3 {c2x['D3']} = {mp.nstr(c2['D3'], 15)} "
          f"(hyd_2p_pl3.py by Cartesian quadrature: -0.46667, 6.53333); <p 4pi delta p> = {pdp}")
    R1 = Rows(st1)
    R2 = {nm: Rows(st2, LADDERS[nm]) for nm in ("L96", "L72", "L120")}
    print(f"builds: {time.time() - t0:.1f} s")
    # (a) 1s: the new radial rows against he_el3's cached He+ rows (hyd_el3's code) at the P2 nodes
    rows_hep, _ = he_el3.hep_rows()
    mp.mp.dps = 40
    Wt = he_el3.weights()
    p2 = sorted((ks for ks, (pan, _) in Wt.items() if pan == "P2"), key=mp.mpf)
    dmax = max(abs(to_mp(R1.kr(ks)) - rows_hep[ks]) for ks in p2)
    print(f"(a) 1s on L96: the radial rows minus he_el3's cached He+ rows (hyd_el3.Rows) at the 12 P2 nodes: "
          f"max |diff| {mp.nstr(dmax, 3)}")
    print("    2p: k R/10 on L96, its ball radius, L96 - L72, L96 - L120, and y = k^1.5 (kR/10 - A3 - D3/k):")
    for e in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12):
        a = R2["L96"].kr(10 ** e)
        kr = to_mp(a)
        k = mp.mpf(10) ** e
        print(f"  k 1e{e}: kR/10 {mp.nstr(kr, 16)}  radius {mp.nstr(mp.mpf(a.rad().str(5, radius=False)), 2)}  "
              f"L96 - L72 {mp.nstr(kr - to_mp(R2['L72'].kr(10 ** e)), 3)}  L96 - L120 "
              f"{mp.nstr(kr - to_mp(R2['L120'].kr(10 ** e)), 3)}  y {mp.nstr(k ** mp.mpf('1.5') * rs_of(kr, k, c2), 10)}")
    # (b) 2p: the next terms
    print("(b) 2p: y at k = 10^(e/2) on L96 and L120, and E, G from neighbouring pairs on L120 (y = E + G/sqrt k):")
    prev = None
    for e2 in range(4, 23):
        k = mp.mpf(10) ** (mp.mpf(e2) / 2)
        ys = {nm: k ** mp.mpf("1.5") * rs_of(to_mp(R2[nm].kr(mp.nstr(k, 50))), k, c2) for nm in ("L96", "L120")}
        y = ys["L120"]
        line = f"  k 10^{e2 / 2:.1f}: y L96 {mp.nstr(ys['L96'], 12)}  L120 {mp.nstr(y, 12)}"
        if prev is not None:
            k0, y0 = prev
            G = (y - y0) / (1 / mp.sqrt(k) - 1 / mp.sqrt(k0))
            line += f"  E {mp.nstr(y - G / mp.sqrt(k), 10)}  G {mp.nstr(G, 8)}"
        print(line)
        prev = (k, y)
    for nm, (lo, hi) in (("L96", (12, 20)), ("L120", (12, 20)), ("L120", (12, 22)), ("L120", (8, 20))):
        sol, rms = fit_high(R2[nm], c2, lo, hi)
        print(f"  EGHI on {nm} at k = 10^{lo / 2:.0f} to 10^{hi / 2:.0f} (half decades): E {mp.nstr(sol[0], 10)}, G "
              f"{mp.nstr(sol[1], 7)}, H {mp.nstr(sol[2], 7)}, I {mp.nstr(sol[3], 7)}, rms {mp.nstr(rms, 2)}")
    print(f"  -(5 sqrt2/3) Z^2 <p 4pi delta p> = {e_conj} = {mp.nstr(mp.mpf(sp.N(e_conj, 30)), 10)} (an observation "
          "to test, not derived)")
    # (c) rule HE-E3's estimator on the exact rows
    print(f"(c) rule HE-E3's tail estimator (he_el3.fit_tail) on exact rows at the P2 nodes of G(12), K = 1e4; "
          "'tail' is T, minus d0 (K - 1) for EGHI+d:")
    ref = he_el3.hep_reference()
    base = he_el3.estimate(rows_hep, ex1, form="EGHI")
    T1 = ref - base["Q0"] - base["Q12"]
    print(f"  1s: true tail {mp.nstr(T1, 12)} (rule H-E3's I3 by its scaling law minus Q0 + Q12 on the cached rows, "
          "as he_el3.calib)")
    pts1 = [(mp.mpf(ks), mp.mpf(ks) ** mp.mpf("1.5") * rs_of(rows_hep[ks], mp.mpf(ks), ex1)) for ks in p2]
    for line in estimator_lines(pts1, T1, "1s"):
        print(line)
    Tt, last, beyond = truth([R2["L96"]], c2)
    Tt2, _, _ = truth([R2["L96"]], c2, NT + 8)
    Tt120, last120, _ = truth([R2["L120"]], c2)
    print(f"  2p: true tail {mp.nstr(Tt, 12)} (L96, NT = {NT}; NT + 8: {mp.nstr(Tt2 - Tt, 3)}; L120: "
          f"{mp.nstr(Tt120 - Tt, 3)}; y(1e10) {mp.nstr(last, 8)} on L96, {mp.nstr(last120, 8)} on L120; beyond 1e10 "
          f"{mp.nstr(beyond, 4)})")
    pts2 = [(mp.mpf(ks), mp.mpf(ks) ** mp.mpf("1.5") * rs_of(to_mp(R2["L96"].kr(ks)), mp.mpf(ks), c2)) for ks in p2]
    print("    y at the P2 nodes: " + ", ".join(f"{mp.nstr(k, 5)}: {mp.nstr(y, 8)}" for k, y in pts2))
    for line in estimator_lines(pts2, Tt, "2p"):
        print(line)
    print("  1s + 2p (the product state 1s(r1) 2p(r2)): the fit is linear in y, so its error is the sum of the two above.")
    print(f"done in {time.time() - t0:.0f} s")


def t_of_K(sol, K, form="EGHI"):
    """he_el3.t_of for a general cut K: the integral over (K, inf) of y/k^1.5."""
    Km, L = mp.mpf(K), mp.log(K)
    if form == "EGHI":
        E, G, H, I = sol
        return 2 * E / mp.sqrt(Km) + (G + H * (L + 1)) / Km + 2 * I / (3 * Km ** mp.mpf("1.5"))
    if form == "EGH":
        E, G, H = sol
        return 2 * E / mp.sqrt(Km) + (G + H * (L + 1)) / Km
    raise ValueError(form)


def cutoffs():
    """The same estimator with a lower cut K (10^3, 10^3.5, 10^4), fitted on 12 Gauss-Legendre nodes in ln k on
    [1e2, K] (section 58's panel), on the exact 1s and 2p rows; truth = the tail beyond 1e4 of `main` plus the rows'
    integral over [K, 1e4] (24 nodes in ln k)."""
    mp.mp.dps = 40
    t0 = time.time()
    import hyd_el3
    st1, st2 = state("1s", 2), state("2p", 2)
    ex1 = hyd_el3.constants(2)
    c2 = {k: mp.mpf(sp.N(v, 50)) for k, v in exact_constants(st2).items()}
    R1, R2 = Rows(st1), Rows(st2)
    rows_hep, _ = he_el3.hep_rows()
    mp.mp.dps = 40
    base = he_el3.estimate(rows_hep, ex1, form="EGHI")
    T1 = he_el3.hep_reference() - base["Q0"] - base["Q12"]
    T2, _, _ = truth([R2], c2)
    print(f"tails beyond 1e4 (as in main): 1s {mp.nstr(T1, 12)}, 2p {mp.nstr(T2, 12)}")
    for nm, R, c, T4 in (("1s", R1, ex1, T1), ("2p", R2, c2, T2)):
        for eK in ("3", "3.5", "4"):
            K = mp.mpf(10) ** mp.mpf(eK)
            mid = sum((w * rs_of(to_mp(R.kr(mp.nstr(k, 50))), k, c) for k, w in gl_panel(K, mp.mpf(10) ** 4, 24)),
                      mp.mpf(0)) if eK != "4" else mp.mpf(0)
            Tt = T4 + mid
            nodes = gl_panel(mp.mpf(100), K, 12)
            pts = [(k, k ** mp.mpf("1.5") * rs_of(to_mp(R.kr(mp.nstr(k, 50))), k, c)) for k, _ in nodes]
            print(f"{nm} K = 10^{eK}: true tail {mp.nstr(Tt, 12)}")
            for form in ("EGHI", "EGH"):
                for kmin in (100, 200, 300):
                    sel = [q for q in pts if q[0] >= kmin]
                    A = mp.matrix([he_el3.design(form, k) for k, _ in sel])
                    sol, res = mp.qr_solve(A, mp.matrix([v for _, v in sel]))
                    T = t_of_K(list(sol), K, form)
                    print(f"  {form:4s} kmin {kmin}: n {len(sel)}  T {mp.nstr(T, 10)}  T - true {mp.nstr(T - Tt, 3)} "
                          f"({mp.nstr((T - Tt) / abs(Tt), 2)} rel)  rms {mp.nstr(res / mp.sqrt(len(sel)), 3)}  E "
                          f"{mp.nstr(sol[0], 7)}")
    print(f"done in {time.time() - t0:.0f} s")


def p_states():
    """The k^-3/2 coefficient E of y on the 2p and 3p states (Z = 2) at large k, against -(5 sqrt2/3) Z^2 <p 4pi delta p>
    (section 79 item 2's observation): A3, D3 exact, rows on L96 and L120, EGHI fits at half decades."""
    mp.mp.dps = 40
    t0 = time.time()
    for nm in ("2p", "3p"):
        st = state(nm, 2)
        cx = exact_constants(st)
        c = {k: mp.mpf(sp.N(v, 50)) for k, v in cx.items()}
        pdp = p_delta_p(st)
        conj = mp.mpf(sp.N(-5 * sp.sqrt(2) / 3 * st["Z"] ** 2 * pdp, 40))
        print(f"{nm} (Z = 2): A3 {cx['A3']}, D3 {cx['D3']}, <p 4pi delta p> {pdp}, -(5 sqrt2/3) Z^2 <p 4pi delta p> "
              f"{mp.nstr(conj, 10)}")
        R = {lad: Rows(st, LADDERS[lad]) for lad in ("L96", "L120")}
        for e in (4, 6, 8, 10):
            k = mp.mpf(10) ** e
            ys = [k ** mp.mpf("1.5") * rs_of(to_mp(R[lad].kr(10 ** e)), k, c) for lad in ("L96", "L120")]
            print(f"  k 1e{e}: y L96 {mp.nstr(ys[0], 10)}, L120 {mp.nstr(ys[1], 10)}")
        for lad, (lo, hi) in (("L120", (8, 20)), ("L120", (12, 20)), ("L96", (8, 18))):
            sol, rms = fit_high(R[lad], c, lo, hi)
            print(f"  EGHI on {lad}, k = 10^{lo / 2:.0f} to 10^{hi / 2:.0f}: E {mp.nstr(sol[0], 10)} (E/conjecture - 1 = "
                  f"{mp.nstr(sol[0] / conj - 1, 2)}), G {mp.nstr(sol[1], 6)}, H {mp.nstr(sol[2], 6)}, rms {mp.nstr(rms, 2)}")
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "cutoffs":
        cutoffs()
    elif len(sys.argv) > 1 and sys.argv[1] == "pstates":
        p_states()
    else:
        main()
