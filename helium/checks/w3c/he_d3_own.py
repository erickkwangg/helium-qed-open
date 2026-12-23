"""W3c run 20: psi's own D3 of P_L3 for helium 2³S by finite parts (blind; NOTES.md section 30). An estimate (exact
algebra, double-precision quadrature on a finite trial function), not a proof; no integral over k and no value of E_L3.

The one-electron form of run 19 (hyd_s_pl3.own_constants, NOTES.md section 29), written for two electrons:

    D3(psi) = (1/10) FP [3 <a_X|(H - E)|a_X> - 2 <(H - E) a_Y|a_v>] / N + kappa Lam,   kappa = 4/5 + (1/2) ln 2 - gamma_E,

with a_X = (E - H) X, a_Y = (E - H) Y, a_v = (E - H) v (X, Y, v of he_pl3_sub.py: T+ psi, W+ psi, P psi divided by -i),
FP the finite part over r1 > eps and r2 > eps with the angles taken first around each nucleus (as he_own_d.py, run 9,
did for P_L2), and Lam the coefficient of ln eps of the same normalized pairing. kappa is run 19's one-electron constant,
fixed on hydrogen 1s and exact on 2s and 3s; carrying it over unchanged is the assumption tested here (as run 9 carried
over run 8's gamma). The same pairing gives psi's own B3 = (5 sqrt 2/7) P1 (P1 the 1/eps coefficient) and C3 = -Lam/2,
and the convergent A3(psi) = -(3 ||a_X||^2 - 2 <a_Y|a_v>)/(10 N).

Route.
* Exact algebra (fmpq coefficients, function dicts of he_pl2): X = sum_c P[t_c] h_c (he_pl3.channels) and H acting on the
  ³Dᵉ channels by R3c's couplings, on the ³Pᵒ vectors by po.py's identity (as he_a3_own.a_channels, here with Z and the
  e-e term as parameters). a_X, (H - E) a_X, a_Y, (H - E) a_Y and a_v are exact; the pairings are exact sums of monomials
  r1^p r2^q r^s e^(-A r1 - B r2), the tensor pairing through de.CONTRACTIONS, the vector one through r1.r2.
* The angular average of each monomial in closed form and a 2-D Gauss-Legendre quadrature in (r1, r2), over r1 < r2
  and (swapped) r2 < r1, as he_own_d.fp_region. New here: monomials with p < -4 occur (down to -6: the contraction
  P[t_1]:P[t_2] has r1^0 monomials whose angular average vanishes at leading order), so the subtraction at r1 -> 0 is
  general: for p' = p + 2 <= -1 the terms e_j r1^(p'+j), j <= -1 - p', of e^(-A r1) m_s(r1/r2) are subtracted and
  their finite parts added back exactly (e_j = sum_{i+2k=j} (-A)^i/i! mu_k r2^(-2k), m_s = sum mu_k t^(2k)); the
  remainder is formed without cancellation (series for small x = A r1 and small t). The coefficients of 1/eps^2, 1/eps
  and ln eps are returned; the 1/eps^2 one must vanish.

Checks coded here: (1) a product state phi_a(r1) phi_b(r2) of hydrogen s states (Z = 1, e-e interaction off), where every
constant is the sum of the one-electron ones (the cross terms vanish: the non-interacting H keeps each electron's l, and
X, Y, v are sums of one-electron operators): A3 = A3(1s) + A3(2s) = -3 - 33/80, B3 = 9 sqrt 2, C3 = -9 and
D3 = (-10 + 24 ln 2) + (21/160 + ln 2) (sections 6 and 29); (2) on helium, A3(psi) against run 18's he_a3_own.py (H3's
3-D quadrature, another route), the 1/eps and ln eps coefficients against psi's cusp (B3 = 2 sqrt 2 S, C3 = -2 Z S with
S = 4 pi sum_a Int (d psi/d r_a at r_a = 0)^2 / N, the c^2 scaling of section 29), the two halves (equal by symmetry),
and two grids.

Run:  python helium/checks/w3c/he_d3_own.py product          (check 1)
      python helium/checks/w3c/he_d3_own.py OMEGA_PSI ...     (helium 2³S)
      python helium/checks/w3c/he_d3_own.py                   (both; he_d3_own_output.txt)
      python helium/checks/w3c/he_d3_own.py rows OMEGA:D3 ...  (run 19's densex rows against psi's own D3)
      python helium/checks/w3c/he_d3_own.py rdep               (poles against the cusp sum on products with an r12 factor)
      python helium/checks/w3c/he_d3_own.py parts              (D3, B3 with one constant per part, from the stored output)
      python helium/checks/w3c/he_d3_own.py grids OMEGA ...    (finer r2 grids: panels to 1e-10 and 1e-12, 24 and 32 nodes)
"""
import ast
import math
import os
import sys
import time
from fractions import Fraction

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_own_d as od  # noqa: E402
import he_pl3 as h3  # noqa: E402
import he_pl3_sub as hs  # noqa: E402
from he_d2 import fprod  # noqa: E402

hp, de = h3.hp, h3.de
Q = hp.Q
KAPPA = 0.8 + 0.5 * math.log(2.0) - 0.57721566490153286061
# one constant per part (hyd_s_pl3_parts.py, run 20): fitted on hydrogen 1s, 2s and a trial function, the l = 2 part
# (X) needs kappa_X = kappa + 3/40 and B/P1 = 2 sqrt2/3, the l = 1 part (Y, v) kappa_Y = kappa - 3/10 and B/P1 = sqrt2
# (candidates read off the fits, to about 2e-4; they average back to kappa and 5 sqrt2/7 at the s-state ratios 4 and 6)
KAPPA_X, KAPPA_Y = KAPPA + 3 / 40, KAPPA - 3 / 10
CB_X, CB_Y = 2 * math.sqrt(2) / 3, math.sqrt(2)


def _m(a, b, c, v=1):
    return {(a, b, c): Q(v)}


def _q(x):
    x = Fraction(x)
    return Q(x.numerator, x.denominator)


# ---------------------------------------------------------------------------------------------------------------------
# exact algebra

class Ham:
    """H on S-state functions and on the ³Dᵉ channels and ³Pᵒ vectors (he_a3_own.a_channels with Z, e-e as parameters)."""

    def __init__(self, Z, ee=True):
        self.Z = _q(Z)
        self.V = {(-1, 0, 0): -self.Z, (0, -1, 0): -self.Z}
        if ee:
            self.V[(0, 0, -1)] = Q(1)

    def HS(self, f):
        l1 = hp.lap1(f)
        l2 = hs._swap(hp.lap1(hs._swap(f)))
        out = hp.fadd(hp.fscale(l1, Q(-1, 2)), hp.fscale(l2, Q(-1, 2)))
        return hp.clean(hp.fadd(out, hp.fmulmono(f, self.V)))

    @staticmethod
    def g1r1(f):
        return hp.fmulmono(hp.fd1(f), _m(-1, 0, 0))

    @staticmethod
    def g2r2(f):
        return hp.fmulmono(hp.fd2(f), _m(0, -1, 0))

    @staticmethod
    def grr(f):
        return hp.fmulmono(hp.fdr(f), _m(0, 0, -1))

    def tensor(self, g):
        """H (sum_c P[t_c] g_c) = sum_c P[t_c] (K g)_c (R3c's de.py couplings)."""
        g1, g2, g3 = g
        HS, g1r1, g2r2, grr = self.HS, self.g1r1, self.g2r2, self.grr
        k1 = lin((1, HS(g1)), (-2, g1r1(g1)), (-2, grr(g1)), (2, grr(g3)))
        k2 = lin((1, HS(g2)), (-2, g2r2(g2)), (-2, grr(g2)), (2, grr(g3)))
        k3 = lin((1, grr(g1)), (1, grr(g2)), (1, HS(g3)), (-1, g1r1(g3)), (-1, g2r2(g3)), (-2, grr(g3)))
        return k1, k2, k3

    def vector(self, v):
        """H (x1 A + x2 B) = x1 (H_S A - A_1/r1 - A_r/r + B_r/r) + x2 (H_S B - B_2/r2 - B_r/r + A_r/r) (po.py)."""
        A, B = v
        a = lin((1, self.HS(A)), (-1, self.g1r1(A)), (-1, self.grr(A)), (1, self.grr(B)))
        b = lin((1, self.HS(B)), (-1, self.g2r2(B)), (-1, self.grr(B)), (1, self.grr(A)))
        return a, b


def lin(*terms):
    out = {}
    for c, f in terms:
        out = hp.fadd(out, f, Q(c) if not isinstance(c, type(Q(1))) else c)
    return hp.clean(out)


def e_minus_h(Hm, E, fs, kind):
    """(E - H) applied to a tuple of channel functions (kind 'T' or 'V')."""
    Hf = Hm.tensor(fs) if kind == "T" else Hm.vector(fs)
    return tuple(lin((E, f), (-1, g)) for f, g in zip(fs, Hf))


def tensor_pair(f, g):
    """sum_{c,d} P[t_c]:P[t_d] f_c g_d as a function dict."""
    out = {}
    for c in (1, 2, 3):
        for d in (1, 2, 3):
            out = hp.fadd(out, hp.fmulmono(fprod(f[c - 1], g[d - 1]), de.CONTRACTIONS[(c, d)]))
    return hp.clean(out)


def vector_pair(f, g):
    """(x1 A + x2 B) . (x1 C + x2 D) as a function dict."""
    (A, B), (C, D) = f, g
    out = hp.fmulmono(fprod(A, C), _m(2, 0, 0))
    out = hp.fadd(out, hp.fmulmono(hp.fadd(fprod(A, D), fprod(B, C)), hp.DOT))
    return hp.clean(hp.fadd(out, hp.fmulmono(fprod(B, D), _m(0, 2, 0))))


def integrands(psi, E, Z, ee=True):
    """The exact integrands of N, ||X||^2, <Y|v>, A3 (times N) and the D3 pairing (times N), and the cusp sum S N."""
    Hm = Ham(Z, ee)
    E = _q(E)
    ch = h3.channels(psi)
    X = (ch["h1"], ch["h2"], ch["h3"])
    Y = (ch["AW"], ch["BW"])
    v = (ch["u"], ch["w"])
    aX = e_minus_h(Hm, E, X, "T")
    aY = e_minus_h(Hm, E, Y, "V")
    av = e_minus_h(Hm, E, v, "V")
    waX = tuple(hp.fscale(f, -1) for f in e_minus_h(Hm, E, aX, "T"))       # (H - E) a_X
    waY = tuple(hp.fscale(f, -1) for f in e_minus_h(Hm, E, aY, "V"))       # (H - E) a_Y
    out = {"norm": hp.clean(fprod(psi, psi)), "XX": tensor_pair(X, X), "Yv": vector_pair(Y, v)}
    out["A3"] = lin((Q(-3, 10), tensor_pair(aX, aX)), (Q(2, 10), vector_pair(aY, av)))
    out["D3X"] = lin((Q(3, 10), tensor_pair(aX, waX)))
    out["D3Y"] = lin((Q(-2, 10), vector_pair(waY, av)))
    return out


# ---------------------------------------------------------------------------------------------------------------------
# the finite part, general in the power of r1

def mu(n, k):
    """Coefficient of t^(2k) in m_s(t) = <r^s>/r2^s (n = s + 2): C(n, 2k+1)/n, or 1/(2k+1) for n = 0."""
    if k == 0:
        return 1.0
    if n == 0:
        return 1.0 / (2 * k + 1)
    c = 1.0
    for i in range(2 * k + 1):
        c *= (n - i)
    return c / (math.factorial(2 * k + 1) * n)


def exp_tail(x, a, terms=40):
    """e^(-x) - sum_{i<=a} (-x)^i/i!, without cancellation for small x."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = x < 1.0
    xs = x[small]
    acc = np.zeros_like(xs)
    term = np.ones_like(xs)
    for i in range(1, a + terms + 1):
        term = term * (-xs) / i
        if i > a:
            acc = acc + term
    out[small] = acc
    xl = x[~small]
    poly = np.zeros_like(xl)
    term = np.ones_like(xl)
    poly += term
    for i in range(1, a + 1):
        term = term * (-xl) / i
        poly += term
    out[~small] = np.exp(-xl) - poly
    return out


def ms_tail(n, t, J, terms=80):
    """m_s(t) - sum_{2k<=J} mu_k t^(2k), without cancellation for small t."""
    t = np.asarray(t, dtype=float)
    out = np.empty_like(t)
    small = t < 0.25
    ts = t[small]
    acc = np.zeros_like(ts)
    t2 = ts * ts
    pw = np.ones_like(ts)
    for k in range(1, terms):
        pw = pw * t2
        if 2 * k > J:
            c = mu(n, k)
            if c == 0.0:
                break
            acc = acc + c * pw
    out[small] = acc
    tl = t[~small]
    val = od.m_s(n, tl)
    k = 0
    while 2 * k <= J:
        val = val - mu(n, k) * tl ** (2 * k)
        k += 1
    out[~small] = val
    return out


def prepare(S):
    out = []
    for (fa, fb), m in S.items():
        groups = {}
        for (p, q, s), v in m.items():
            if v != 0:
                groups.setdefault(s, []).append((p, q, float(int(v.p)) / float(int(v.q))))
        out.append((float(int(fa.p)) / float(int(fa.q)), float(int(fb.p)) / float(int(fb.q)), groups))
    return out


def fp_region(prep, nt=16, nr=16, tdepth=4, rdepth=8):
    """FP Int Int_{r1 < r2} 16 pi^2 r1^2 r2^2 <f> dr1 dr2 (finite part at r1 -> 0) and the r2 integrals of the
    coefficients of 1/eps^o (o >= 1, key o) and ln eps (key 0)."""
    r2, wr = od.r_nodes(nr, rdepth)
    t, wt = od.t_nodes(nt, tdepth)
    T = t[None, :]
    R2 = r2[:, None]
    R1 = R2 * T
    total = np.zeros_like(r2)
    poles = {2: np.zeros_like(r2), 1: np.zeros_like(r2), 0: np.zeros_like(r2)}     # eps^-o (o >= 1), ln eps (0)
    pref = 16 * math.pi ** 2
    lnr2 = np.log(r2)
    for A, B, groups in prep:
        eB = np.exp(-B * r2)
        x = A * R1
        e_x = np.exp(-x)
        for s, mons in groups.items():
            n = s + 2
            byp = {}
            for p, q, v in mons:
                byp[p] = byp.get(p, 0.0) + v * r2 ** (q + 2 + s)
            ms = od.m_s(n, T)
            reg = np.zeros_like(R1)
            for p, rq in byp.items():
                rq = rq * eB
                pp = p + 2                                     # power of r1 with the measure
                if pp >= 0:
                    reg += R1 ** pp * rq[:, None]
                    continue
                J = -1 - pp
                brk = e_x * ms_tail(n, T.ravel(), J).reshape(T.shape)
                k = 0
                while 2 * k <= J:
                    brk = brk + mu(n, k) * T ** (2 * k) * exp_tail(x.ravel(), J - 2 * k).reshape(x.shape)
                    k += 1
                total += pref * rq * (np.sum(wt * brk * R1 ** pp, axis=1) * r2)
                for j in range(J + 1):                          # e_j r1^(pp + j), added back as finite parts
                    ej = np.zeros_like(r2)
                    for kk in range(j // 2 + 1):
                        i = j - 2 * kk
                        ej += (-A) ** i / math.factorial(i) * mu(n, kk) * r2 ** (-2 * kk)
                    m = pp + j
                    c = pref * rq * ej
                    if m == -1:
                        total += c * lnr2
                        poles[0] += -c
                    else:
                        total += c * r2 ** (m + 1) / (m + 1)
                        order = -m - 1
                        poles.setdefault(order, np.zeros_like(r2))
                        poles[order] += c / order
            total += pref * np.sum(wt * reg * ms * e_x, axis=1) * r2
    return float(np.sum(wr * total)), {k: float(np.sum(wr * v)) for k, v in poles.items()}


def fp_integral(S, **kw):
    a1, p1 = fp_region(prepare(S), **kw)
    a2, p2 = fp_region(prepare(od.swap(S)), **kw)
    return a1 + a2, {k: p1.get(k, 0.0) + p2.get(k, 0.0) for k in sorted(set(p1) | set(p2))}, (a1, a2)


def cusp_sum(psi):
    """4 pi sum_a Int (d psi/d r_a at r_a = 0)^2 d3r_other (he_own_d.g_squared, which includes the 4 pi of d3r)."""
    return 4 * math.pi * (od.g_squared(psi) + od.g_squared(od.swap(psi)))


# ---------------------------------------------------------------------------------------------------------------------
# the constants

GRIDS = ({"tdepth": 2}, {"nt": 32, "nr": 24, "tdepth": 2})


def constants(psi, E, Z, ee=True, grids=GRIDS, verbose=True):
    t0 = time.time()
    I = integrands(psi, E, Z, ee)
    tb = time.time() - t0
    res = {"build s": round(tb, 1), "monomials D3": sum(len(m) for k in ("D3X", "D3Y") for m in I[k].values())}
    for gi, kw in enumerate(grids):
        t1 = time.time()
        N = fp_integral(I["norm"], **kw)[0]
        xx = fp_integral(I["XX"], **kw)[0] / N
        yv = fp_integral(I["Yv"], **kw)[0] / N
        a3, pa, _ = fp_integral(I["A3"], **kw)
        dX, pX, hX = fp_integral(I["D3X"], **kw)
        dY, pY, hY = fp_integral(I["D3Y"], **kw)
        d3, halves = dX + dY, (hX[0] + hY[0], hX[1] + hY[1])
        pd = {k: pX.get(k, 0.0) + pY.get(k, 0.0) for k in sorted(set(pX) | set(pY))}
        S = cusp_sum(psi) / N
        lam = pd[0] / N
        out = {"N": N, "||X||^2/N": xx, "<Y|v>/N": yv, "A3": a3 / N, "A3 poles": {k: v / N for k, v in pa.items()},
               "FP/N": d3 / N, "poles eps^-o, o >= 2": {k: v / N for k, v in pd.items() if k >= 2},
               "P1 (eps^-1)": pd[1] / N, "Lam (ln eps)": lam,
               "B3": 5 * math.sqrt(2) / 7 * pd[1] / N, "C3": -lam / 2, "D3": d3 / N + KAPPA * lam,
               "X part (FP, P1, Lam)": (dX / N, pX[1] / N, pX[0] / N), "Y part (FP, P1, Lam)": (dY / N, pY[1] / N, pY[0] / N),
               "D3 per part": d3 / N + KAPPA_X * pX[0] / N + KAPPA_Y * pY[0] / N,
               "B3 per part": CB_X * pX[1] / N + CB_Y * pY[1] / N,
               "cusp S": S, "B3 - 2 sqrt2 S": 5 * math.sqrt(2) / 7 * pd[1] / N - 2 * math.sqrt(2) * S,
               "C3 + 2 Z S": -lam / 2 + 2 * float(Z) * S, "halves": (halves[0] / N, halves[1] / N),
               "quad s": round(time.time() - t1, 1)}
        res[f"grid {gi}"] = out
        if verbose:
            print(f"  grid {gi} {kw or 'default'}:")
            for k, v in out.items():
                print(f"    {k:16s} {v}")
    if verbose:
        print(f"  build {res['build s']} s, D3 pairing {res['monomials D3']} monomials")
    return res


def product_case(verbose=True):
    """phi_a(r1) phi_b(r2), phi_a = 1s, phi_b = 2s (Z = 1, unnormalized), e-e off: the one-electron sums."""
    psi = {(Q(1), Q(1, 2)): {(0, 0, 0): Q(1), (0, 1, 0): Q(-1, 2)}}
    E = Fraction(-5, 8)
    exact = {"A3": -3 - 33 / 80, "B3": 9 * math.sqrt(2), "C3": -9.0,
             "D3": (-10 + 24 * math.log(2)) + (21 / 160 + math.log(2))}
    if verbose:
        print("product state 1s(r1) 2s(r2), Z = 1, no e-e interaction: exact A3 -3.4125, B3 9 sqrt 2, C3 -9, "
              f"D3 = -10 + 24 ln 2 + 21/160 + ln 2 = {exact['D3']:.12f}")
    res = constants(psi, E, 1, ee=False, verbose=verbose)
    for g in [k for k in res if k.startswith("grid")]:
        o = res[g]
        if verbose:
            print(f"  {g}: A3 - exact {o['A3'] - exact['A3']:.2e}  B3 - exact {o['B3'] - exact['B3']:.2e}  "
                  f"C3 - exact {o['C3'] - exact['C3']:.2e}  D3 - exact {o['D3'] - exact['D3']:.2e}")
    return res, exact


def a3_own_runs(path=os.path.join(HERE, "he_a3_own_output.txt")):
    """Run 18's A3(psi) (he_a3_own.py, H3's 3-D quadrature with the partition), by omega_psi: the last order printed."""
    out, om = {}, None
    if not os.path.exists(path):
        return out
    for line in open(path, encoding="utf-8"):
        parts = line.split()
        if line.startswith("omega_psi"):
            om = int(parts[1])
        elif om is not None and "A3(psi)" in line and "no partition" not in line:
            out[om] = float(parts[parts.index("A3(psi)") + 1])
    return out


def helium_case(om, verbose=True, **kw):
    mp.mp.dps = hp.DPS
    basis, xs, E = hp.solve_psi(om)
    psi, _, _, _ = hp.psi_functions(basis, xs)
    Ef = Fraction(mp.nstr(E, 60))
    if verbose:
        print(f"helium 2³S, psi omega {om} (N_psi {len(basis)}), E = {mp.nstr(E, 16)}")
    res = constants(psi, Ef, 2, verbose=verbose, **kw)
    ref = a3_own_runs().get(om)
    if verbose and ref is not None:
        for g in [k for k in res if k.startswith("grid")]:
            print(f"  {g}: A3 here - A3 of he_a3_own.py (run 18, H3's 3-D rule) {res[g]['A3'] - ref:.2e}")
    return res


def per_part_from_output(path=os.path.join(HERE, "he_d3_own_output.txt")):
    """D3 and B3 with one constant per part, from the grid-0 numbers stored in he_d3_own_output.txt (its main block was
    made before the per-part lines were added to constants())."""
    out, om, grid = {}, None, None
    for line in open(path, encoding="utf-8"):
        if line.startswith("helium 2"):
            om = int(line.split()[4])
        elif line.startswith("product state"):
            om = "product"
        elif line.strip().startswith("grid 0 {"):
            grid = 0
        elif line.strip().startswith("grid 1 {"):
            grid = 1
        elif om is not None and grid == 0 and line.startswith("    ") and not line.startswith("     "):
            key, val = line[4:20].strip(), line[21:].strip()          # constants() prints f"    {k:16s} {v}"
            if key in ("FP/N", "D3", "B3", "cusp S"):
                out.setdefault(om, {})[key] = float(val)
            elif key.startswith("X part") or key.startswith("Y part"):
                key, val = line[4:24].strip(), line[25:].strip()
                out.setdefault(om, {})[key] = ast.literal_eval(val)
    res = {}
    for om, d in out.items():
        if "X part (FP, P1, Lam)" not in d:
            continue
        fx, px, lx = d["X part (FP, P1, Lam)"]
        fy, py, ly = d["Y part (FP, P1, Lam)"]
        res[om] = {"D3 one kappa": d["D3"], "D3 per part": fx + fy + KAPPA_X * lx + KAPPA_Y * ly,
                   "B3 one constant": d["B3"], "B3 per part": CB_X * px + CB_Y * py,
                   "2 sqrt2 S": 2 * math.sqrt(2) * d["cusp S"], "Lam_X - 4 Lam_Y": lx - 4 * ly, "P1_X - 6 P1_Y": px - 6 * py}
    return res


def rdep_cases():
    """Products with an r12 factor (not eigenstates): the 1/eps and ln eps coefficients against the cusp sum S. They
    differ, because electron 2's W operator puts x1 (-2 r2^2 psi_r/r) into Y near r1 = 0, a term linear in r1 that the
    nuclear potential turns into a cusp-like Z r1^ term of a_Y (NOTES.md section 30). E only enters at higher order;
    -1/2 is used throughout."""
    cases = {"1s1s (1 + r/2)": {(Q(1), Q(1)): {(0, 0, 0): Q(1), (0, 0, 1): Q(1, 2)}},
             "1s2s (1 + r)": {(Q(1), Q(1, 2)): {(0, 0, 0): Q(1), (0, 1, 0): Q(-1, 2), (0, 0, 1): Q(1), (0, 1, 1): Q(-1, 2)}},
             "e^(-r1-r2) (r1 - r2) r": {(Q(1), Q(1)): {(1, 0, 1): Q(1), (0, 1, 1): Q(-1)}}}
    out = []
    for name, psi in cases.items():
        for Z, ee in ((1, False), (2, True)):
            I = integrands(psi, Fraction(-1, 2), Z, ee)
            N = fp_integral(I["norm"])[0]
            pX, pY = fp_integral(I["D3X"])[1], fp_integral(I["D3Y"])[1]
            S = cusp_sum(psi) / N
            out.append((name, Z, ee, (pX[1] + pY[1]) / N / (2.8 * S) - 1, (pX[0] + pY[0]) / N / (4 * Z * S) - 1))
    return out


def rows_against_own(omega_psi, d3_own, windows=((64, 512), (128, 1024), (256, 2048), (512, 4096), (1024, 8192))):
    """The densex rows of he_pl3_reach_output.txt with A3, B3, C3 fixed as in he_d3.rows_fits (run 19) and D3 = psi's
    own from this file: D_eff(k) - D3(psi), D_eff = k (k R/10 - A3 - B3/sqrt k - C3 ln k/k), and least-squares fits of
    sqrt(k) (D_eff - D3(psi)) = E ln k + F (the next terms, k^-1.5 ln k and k^-1.5) on windows, with their rms."""
    import he_d3
    mp.mp.dps = 40
    rows, A, B, C, _ = he_d3._rows_setup(omega_psi)
    ks = sorted(k for k in rows if 64 <= k <= 65536)
    pts = []
    for k in ks:
        kk = mp.mpf(k)
        deff = float(kk * (rows[k] - A - B / mp.sqrt(kk) - C * mp.log(kk) / kk))
        pts.append((k, deff, deff - d3_own, (deff - d3_own) * math.sqrt(k)))
    fits = []
    for lo, hi in windows:
        sel = [(k, y) for k, _, _, y in pts if lo <= k <= hi]
        if len(sel) < 3:
            continue
        X = np.array([[math.log(k), 1.0] for k, _ in sel])
        y = np.array([v for _, v in sel])
        coef = np.linalg.lstsq(X, y, rcond=None)[0]
        fits.append((lo, hi, coef[0], coef[1], float(np.sqrt(np.mean((X @ coef - y) ** 2))), len(sel)))
    return pts, fits


def main_rows(pairs):
    for om, d3 in pairs:
        pts, fits = rows_against_own(om, d3)
        print(f"rows of densex at omega_psi {om} against psi's own D3 = {d3:.4f} (A3, B3, C3 as in he_d3.rows_fits):")
        for k, deff, dd, y in pts:
            print(f"  k {k:7d}  D_eff {deff:10.3f}  D_eff - D3(psi) {dd:9.3f}  sqrt(k)(D_eff - D3(psi)) {y:10.2f}")
        for lo, hi, E, F, rms, n in fits:
            print(f"  fit sqrt(k)(D_eff - D3(psi)) = E ln k + F on k = {lo}-{hi} ({n} rows): E {E:9.2f}  F {F:9.2f}  "
                  f"rms {rms:7.3f}")


HEADER = """W3c run 20: psi's own D3 of P_L3 for helium 2³S by finite parts (he_d3_own.py, NOTES.md section 30). Blind to
the lead. D3(psi) = (1/10) FP[3 <a_X|(H - E)|a_X> - 2 <(H - E) a_Y|a_v>]/N + kappa Lam, kappa = 4/5 + ln2/2 - gamma
(run 19's one-electron constant, carried over); B3 = (5 sqrt2/7) P1, C3 = -Lam/2; A3 = -(3||a_X||^2 - 2<a_Y|a_v>)/(10 N).
Exact algebra; closed angular averages; Gauss-Legendre in (r1, r2) with the r1 -> 0 Laurent terms subtracted exactly.
Grid 0: 16 nodes per panel, t panels at 0.1, 0.5, 0.9 (tdepth 2), r2 as he_own_d; grid 1: 32 nodes in t, 24 in r2.
(Finer grading toward t = r1/r2 = 1 only adds round-off: single monomials go like r12^-6 there and cancel in sum.)
Estimates (double precision); no integral over k, no value of E_L3.
Made by  python helium/checks/w3c/he_d3_own.py
"""


def main(argv):
    if not argv:
        print(HEADER)
        product_case()
        print()
        for om in (3, 4, 5, 6, 7):
            helium_case(om)
            print()
        return
    if argv[0] == "grids":
        mp.mp.dps = hp.DPS
        extra = ({"tdepth": 2, "nr": 24, "rdepth": 10}, {"tdepth": 2, "nt": 24, "nr": 32, "rdepth": 12})
        for om in [int(a) for a in argv[1:]]:
            basis, xs, E = hp.solve_psi(om)
            psi, _, _, _ = hp.psi_functions(basis, xs)
            res = constants(psi, Fraction(mp.nstr(E, 60)), 2, grids=extra, verbose=False)
            for gi, kw in enumerate(extra):
                o = res[f"grid {gi}"]
                print(f"omega_psi {om}, r2 grid {kw}: D3 one kappa {o['D3']:.6f}  D3 per part {o['D3 per part']:.6f}  "
                      f"A3 {o['A3']:.10f}  halves {o['halves'][0]:.6f} {o['halves'][1]:.6f}")
        return
    if argv[0] == "parts":
        print("one constant per part (kappa_X = kappa + 3/40, kappa_Y = kappa - 3/10; B/P1 = 2 sqrt2/3 and sqrt2), from the")
        print("grid-0 numbers stored above:")
        for om, d in per_part_from_output().items():
            print(f"  {str(om):8s} " + "  ".join(f"{k} {v:.6f}" for k, v in d.items()))
        return
    if argv[0] == "rdep":
        print("products with an r12 factor: P1/((14/5) S) - 1 and Lam/(4 Z S) - 1 (zero when only the cusp enters)")
        for name, Z, ee, a, b in rdep_cases():
            print(f"  {name:24s} Z {Z} e-e {'on ' if ee else 'off'}  P1/((14/5)S) - 1 {a: .3e}   Lam/(4ZS) - 1 {b: .3e}")
        return
    if argv[0] == "rows":
        main_rows([(int(a.split(":")[0]), float(a.split(":")[1])) for a in argv[1:]])
        return
    for a in argv:
        if a == "product":
            product_case()
        else:
            helium_case(int(a))


if __name__ == "__main__":
    main(sys.argv[1:])
