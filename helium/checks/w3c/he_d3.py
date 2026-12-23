"""W3c run 19: appendix C's final D3 of P_L3 (YPP18, arXiv:1808.00806v3, source lines 1105 to 1123) on the 2³S trial
function psi of he_pl2.py, under the two readings of NOTES.md section 12, against the D3 that run 18 fitted to the rows.

The printed formula (atomic units; r = r1 - r2, p = (p1 - p2)/2 = -i grad_r, as in task H3's quadrature.py):
    D3 = (1/5) < -3 p 4 pi d3(r) p + 16/r^4
                 + [ 2 Z (d^ij/r1^3 - 3 r1^i r1^j/r1^5) r^i r^j/r^3 - 20 X1 + (3/4) p1 4 pi Z d3(r1) p1
                     - 14 Z r1.r/(r1^3 r^3)
                     + (7E/2 + (7Z/2)/r2 - (23/6)/r2 - (7/4) p2^2 - 83 Z^2/4 + 10 Z^2 ln 2) 4 pi Z d3(r1) + (1 <-> 2) ] >,
with X1 = (Z^2/r1^2)(E - V - p2^2/2) - (1/2) p1 (Z^2/r1^2) p1 (appendix A, source line 764) and appendix A's regularized
<1/r1^3> (source lines 760 to 762), as in he_d2.py. YPP18 (lines 1124 to 1127): p1 4 pi Z d3(r1) p1 "should be calculated
with the implicit projection into the L = 0 state between p1 operators". For one electron (section 6) the 1s rows
need this term to vanish. For two electrons it can mean (section 12):
  (a) total L = 0 between the p's: zero on every S state (p1 psi has total L = 1);
  (b) l1 = 0, the s-wave of electron 1 about the nucleus: near r1 = 0, grad1 psi = psi_1 r1^ + psi_r r^, the first part
      (the cusp, -Z psi(0, r2) r1^ for the exact state) has no s-wave in r1^, the second tends to -r2^ psi_r(0, r2, r2).
      So (b) keeps P1b = <4 pi d3(r1) psi_r(0, r2, r2)^2>, a correlation term (psi_r = d psi/d r12).
  The unprojected, direction-averaged value would be P1b + P1c with P1c = <4 pi d3(r1) psi_1(0, r2, r2)^2> (about Z^2 d0).
The formula's terms by name, each with its (1 <-> 2) partner (|psi|^2 is symmetric, so the partner doubles it):
    pdp_r  = -(3/5) Q6T,  Q6T = <p 4 pi d3(r) p> = 16 Int R^2 psi_1(R, R, 0)^2 dR / n   (exact; grad_r psi at r = 0 is
             psi_1(R, R, 0) R^ for a triplet, since psi_r(R, R, 0) = 0 and psi_2 = -psi_1 there),
    r4     = (16/5) <1/r^4>                      (H3's quadrature, Q10; finite for a triplet),
    tensor = (4/5) Z Q62,  Q62 = <(1 - 3 x^2)/(r1^3 r)>,  x = cos(r1, r)   (he_d2's naming),
    X1     = -8 <X1>,
    q18    = -(28/5) Z Q18,  Q18 = <x/(r1^2 r^2)>,
    delta  = (2/5) Z [(7E/2 - 83 Z^2/4 + 10 Z^2 ln 2) d0 + (7Z/2 - 23/6) d1 - (7/4) dp],
    pdp1   = (3/10) Z P1,  P1 = 0 (a), P1b (b), P1b + P1c (no projection),
with d0, d1, dp of he_d2.delta_terms (exact) and n = Int |psi|^2 d3r1 d3r2 / pi^2 (he_d2's norm). <X1>, and for omega_psi
3 to 6 also d0, d1, dp, Q62, Q18, come from he_d2_output.txt (run 6); d0, d1, dp are recomputed here exactly as a check,
Q62 and Q18 by the same quadrature.

Checks made here:
  - consistency(): the final formula equals D3^L (source lines 1057 to 1068) plus D3^H (lines 1092 to 1097) after the
    identity of lines 1100 to 1105, term by term in exact rationals, for every term that is not a constant times
    4 pi Z d3(r1) (those carry the 1/eps poles and are fixed by the 1s rows, section 6);
  - the identity itself on psi, < p^i (d^ij/r^3 - 3 r^i r^j/r^5) p^j > = Q6T/6 - <1/r^4>/2 + (Z/2) Q18 (an identity for
    an eigenstate; on psi it holds up to psi's residual), its left side by the quadrature (angles first around r = 0);
  - d0 from the profile psi(0, r, r) against he_d2.delta_terms; Q6T exact against the quadrature's fit of the gradient
    density near r = 0; the quadrature's norm, <1/r> and <1/r1> against exact values; orders 12 and 16.

Every number printed is an estimate on psi (double-precision quadrature for Q10, Q62, Q18 and the identity), except
the exact rational consistency check. No integral over k; no value of E_L3.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_d3.py [OMEGA_PSI ...]     (default 3 4 5 6; he_d3_output.txt)
      python helium/checks/w3c/he_d3.py rows [OMEGA_PSI ...]   (the rows' D3 under three fit forms; default 5 6)
"""
import math
import os
import re
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_d2  # noqa: E402
import he_pl2 as P  # noqa: E402

Z = 2


# ---------------------------------------------------------------------------------------------------------------
# exact rational consistency of the printed final D3 with D3^L + D3^H and the identity (source lines 1057 to 1123)

def consistency():
    """Coefficients, in units of the final formula's (1/5)<...> bracket, of each operator, from D3^L + D3^H with the
    identity p^i(d^ij/r^3 - 3r^ir^j/r^5)p^j = (1/6) p 4pi d3(r) p - 1/(2 r^4) + (1/4)(Z r1/r1^3 - Z r2/r2^3).r/r^3.
    Per-electron terms are counted once (their (1 <-> 2) partners carry the same coefficient)."""
    L = Fr(3)                                    # D3^L = 3 < (1/3) pTp - (23/90) p4pid p + (37/30)/r^4 + (1/2){...} >
    half = Fr(1, 2)
    low = {
        "p4pi_d(r)p": L * Fr(-23, 90) + L * Fr(1, 3) * Fr(1, 6),
        "1/r^4": L * Fr(37, 30) + L * Fr(1, 3) * Fr(-1, 2),
        "Z r1.r/(r1^3 r^3)": L * half * Fr(-61, 30) + L * Fr(1, 3) * Fr(1, 4),
        "Z tensor(r1) rr/r^3": L * half * Fr(4, 15),
        "p1 4piZ d(r1) p1": L * half * Fr(1, 10),
        "(Z^2/r1^2)(E - V)": L * half * Fr(-8, 3),
        "p1 (Z^2/r1^2) p1": L * half * Fr(4, 3),
        "p2^2 Z^2/r1^2": L * half * Fr(4, 3),
        "E 4piZ d(r1)": L * half * Fr(7, 15),
        "(Z/r2) 4piZ d(r1)": L * half * Fr(7, 15),
        "p2^2 4piZ d(r1)": L * half * Fr(-7, 30),
        "(1/r2) 4piZ d(r1)": L * half * Fr(-23, 45),
    }
    # the final formula, (1/5) < ... >; X1 = (Z^2/r1^2)(E - V - p2^2/2) - (1/2) p1 (Z^2/r1^2) p1, so -20 X1 gives
    # -20 (Z^2/r1^2)(E - V), +10 p2^2 Z^2/r1^2 and +10 p1 (Z^2/r1^2) p1
    f = Fr(1, 5)
    final = {
        "p4pi_d(r)p": f * -3, "1/r^4": f * 16, "Z r1.r/(r1^3 r^3)": f * -14, "Z tensor(r1) rr/r^3": f * 2,
        "p1 4piZ d(r1) p1": f * Fr(3, 4), "(Z^2/r1^2)(E - V)": f * -20, "p1 (Z^2/r1^2) p1": f * 10,
        "p2^2 Z^2/r1^2": f * 10, "E 4piZ d(r1)": f * Fr(7, 2), "(Z/r2) 4piZ d(r1)": f * Fr(7, 2),
        "p2^2 4piZ d(r1)": f * Fr(-7, 4), "(1/r2) 4piZ d(r1)": f * Fr(-23, 6),
    }
    return {k: (low[k], final[k], low[k] == final[k]) for k in final}


# ---------------------------------------------------------------------------------------------------------------
# exact profiles of psi and its derivatives on the lines r1 = 0 and r = 0

def profile(f, line):
    """f (a he_pl2 function dict) on a line, as {(n, beta): c} for sum c t^n e^(-beta t):
    'r1=0': r1 = 0, r2 = r = t (terms with r1^0);  'coal': r1 = r2 = t, r = 0 (terms with r^0)."""
    out = {}
    for (A, B), m in f.items():
        for (p, q, s), v in m.items():
            if v == 0:
                continue
            if line == "r1=0":
                if p < 0 or s < 0:
                    raise ValueError("singular on r1 = 0")
                if p > 0:
                    continue
                key = (q + s, B)
            else:
                if s < 0 or p < 0 or q < 0:
                    raise ValueError("singular on r = 0")
                if s > 0:
                    continue
                key = (p + q, A + B)
            out[key] = out.get(key, 0) + v
    return {k: v for k, v in out.items() if v != 0}


def mom(g, extra):
    """Int_0^inf t^extra g(t)^2 dt (mpf, exact sum)."""
    tot = mp.mpf(0)
    items = list(g.items())
    for (n1, b1), c1 in items:
        for (n2, b2), c2 in items:
            nn = n1 + n2 + extra
            tot += P._mpf(c1 * c2) * mp.factorial(nn) / (P._mpf(b1) + P._mpf(b2)) ** (nn + 1)
    return tot


def exact_terms(omega_psi):
    mp.mp.dps = P.DPS
    basis, xs, E = P.solve_psi(omega_psi)
    psi, _, _, _ = P.psi_functions(basis, xs)
    psi2 = he_d2.fprod(psi, psi)
    norm = he_d2.integrate(psi2)
    g0 = profile(psi, "r1=0")
    h = profile(P.clean(P.fdr(psi)), "r1=0")
    c1 = profile(P.clean(P.fd1(psi)), "r1=0")
    t = profile(P.clean(P.fd1(psi)), "coal")
    tr = profile(P.clean(P.fdr(psi)), "coal")         # psi_r(R, R, 0): zero for a triplet (a check)
    d0, d1, dp = he_d2.delta_terms(basis, xs, norm)
    out = {"omega_psi": omega_psi, "N_psi": len(basis), "E": E, "norm": norm, "d0": d0, "d1": d1, "dp": dp,
           "d0_profile": 16 * mom(g0, 2) / norm,
           "P1b": 16 * mom(h, 2) / norm, "P1c": 16 * mom(c1, 2) / norm,
           "Q6T": 16 * mom(t, 2) / norm, "psi_r_coal_sq": 16 * mom(tr, 2) / norm if tr else mp.mpf(0)}
    out["rm1"] = he_d2.integrate(P.fmulmono(psi2, he_d2.mono(0, 0, -1))) / norm
    # the cusp ratio as he_d2.cusp_ratio defines it: -<d3(r1) psi_1 psi>/<d3(r1) psi^2>
    num = mp.mpf(0)
    for (n1, b1), v1 in c1.items():
        for (n2, b2), v2 in g0.items():
            nn = n1 + n2 + 2
            num += P._mpf(v1 * v2) * mp.factorial(nn) / (P._mpf(b1) + P._mpf(b2)) ** (nn + 1)
    out["cusp"] = -num / mom(g0, 2)
    return out, basis, xs, E


# ---------------------------------------------------------------------------------------------------------------
# quadrature (task H3's rule): Q10, Q62, Q18, the identity's left side, checks

def quad_terms(basis, xs, E, n=16, rmax=90.0, chunk=20000):
    import flint
    import quadrature
    from states import TripletState
    old = flint.ctx.prec
    flint.ctx.prec = 512
    try:
        xa = flint.arb_mat([[flint.arb(mp.nstr(P._mpf(v), 60))] for v in xs])
    finally:
        flint.ctx.prec = old
    st = TripletState("2S3", "S", basis, xa, energy=E)
    ev = quadrature.Evaluator(st.float_coefficients())
    r1, r2, r, w, idx, ro, wo = quadrature.triangle_rule(n, rmax)
    sums = {}
    for start in range(0, r1.size, chunk):
        sl = slice(start, start + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        Fd, Fs = ev(a1, a2, a), ev(a2, a1, a)
        F, F1, F2, F12 = Fd.T
        G, G1, G2, G12 = Fs[:, 0], Fs[:, 2], Fs[:, 1], Fs[:, 3]
        v1, v2, vr = quadrature.frame(a1, a2, a)
        u1, u2, ur = v1 / a1[:, None], v2 / a2[:, None], vr / a[:, None]
        P1, P2, P12 = F1 - G1, F2 - G2, F12 - G12
        g1 = P1[:, None] * u1 + P12[:, None] * ur
        g2 = P2[:, None] * u2 - P12[:, None] * ur
        gr = 0.5 * (g1 - g2)
        gr2 = (gr ** 2).sum(axis=1)
        rgr = (gr * ur).sum(axis=1)
        rho = (F - G) ** 2
        x = quadrature.cos_r1_r(a1, a2, a)
        vals = {"norm": rho, "Q10": rho / a ** 4, "Q62": rho * (1 - 3 * x ** 2) / (a1 ** 3 * a),
                "Q18": rho * x / (a1 ** 2 * a ** 2), "ident_lhs": (gr2 - 3 * rgr ** 2) / a ** 3,
                "rm1": rho / a, "r1m1": rho / a1}
        for key, v in vals.items():
            sums[key] = sums.get(key, 0.0) + float(np.sum(w[sl] * v))
    nq = sums.pop("norm")
    res = {k: v / nq for k, v in sums.items()}
    res["norm_ratio"] = nq / (2 * math.pi ** 2 * float(st.s.mid()))
    return res


# ---------------------------------------------------------------------------------------------------------------
# run 6's stored averages

def stored_averages(path=os.path.join(HERE, "he_d2_output.txt")):
    out, cur = {}, None
    for line in open(path, encoding="utf-8"):
        m = re.match(r"omega_psi (\d+)\s+N_psi", line)
        if m:
            cur = out.setdefault(int(m.group(1)), {})
            continue
        m = re.match(r"\s{2}(\w+)\s+(-?[0-9.]+(?:e[-+]?\d+)?)\s*$", line)
        if m and cur is not None:
            cur[m.group(1)] = mp.mpf(m.group(2))
        if line.startswith("rows:"):
            cur = None
    return out


def d3_parts(E, X1, d0, d1, dp, Q62, Q18, Q10, Q6T, P1):
    ln2 = mp.log(2)
    E = mp.mpf(E)
    return {
        "pdp_r": -mp.mpf(3) / 5 * Q6T,
        "r4": mp.mpf(16) / 5 * Q10,
        "tensor": mp.mpf(4) / 5 * Z * Q62,
        "X1": -8 * X1,
        "q18": -mp.mpf(28) / 5 * Z * Q18,
        "delta": mp.mpf(2) / 5 * Z * ((7 * E / 2 - mp.mpf(83) * Z ** 2 / 4 + 10 * Z ** 2 * ln2) * d0
                                      + (mp.mpf(7) * Z / 2 - mp.mpf(23) / 6) * d1 - mp.mpf(7) / 4 * dp),
        "pdp1": mp.mpf(3) / 10 * Z * P1,
    }


def main(omegas):
    print("consistency of the final D3 with D3^L + D3^H and the identity (exact rationals; per-electron terms once):")
    for k, (lo, fi, ok) in consistency().items():
        print(f"  {k:22s} from D3^L {str(lo):>8s}   final {str(fi):>8s}   {'equal' if ok else 'DIFFERENT'}")
    stored = stored_averages()
    for om in omegas:
        t0 = time.time()
        ex, basis, xs, E = exact_terms(om)
        t1 = time.time()
        qs = {n: quad_terms(basis, xs, E, n=n) for n in (12, 16)}
        t2 = time.time()
        q = qs[16]
        print(f"\nomega_psi {om}  N_psi {ex['N_psi']}  E {mp.nstr(E, 15)}  (exact part {t1 - t0:.1f} s, "
              f"quadrature orders 12 and 16 {t2 - t1:.1f} s)")
        print(f"  exact: d0 {mp.nstr(ex['d0'], 15)} (from the profile {mp.nstr(ex['d0_profile'], 15)}), "
              f"d1 {mp.nstr(ex['d1'], 15)}, dp {mp.nstr(ex['dp'], 15)}")
        print(f"  exact: Q6T = <p 4pi d3(r) p> {mp.nstr(ex['Q6T'], 15)};  <4pi d3(r) psi_r^2 at r1 = r2> "
              f"{mp.nstr(ex['psi_r_coal_sq'], 3)} (zero for a triplet)")
        print(f"  exact: P1b = <4pi d3(r1) psi_r(0,r2,r2)^2> {mp.nstr(ex['P1b'], 15)};  "
              f"P1c = <4pi d3(r1) psi_1(0,r2,r2)^2> {mp.nstr(ex['P1c'], 15)} (Z^2 d0 = {mp.nstr(Z**2 * ex['d0'], 15)}); "
              f"cusp {mp.nstr(ex['cusp'], 12)}")
        for n in (12, 16):
            qq = qs[n]
            print(f"  quadrature order {n}: Q10 {qq['Q10']:.12f}  Q62 {qq['Q62']:.12f}  Q18 {qq['Q18']:.12f}  "
                  f"<pTp> {qq['ident_lhs']:.12f}  norm ratio - 1 {qq['norm_ratio'] - 1:.1e}")
        print(f"  checks: <1/r> exact {mp.nstr(ex['rm1'], 13)} quadrature {q['rm1']:.13f}")
        rhs = float(ex["Q6T"]) / 6 - q["Q10"] / 2 + Z / 2 * q["Q18"]
        print(f"  identity on psi: <p^i(d^ij/r^3 - 3r^ir^j/r^5)p^j> {q['ident_lhs']:.10f}   Q6T/6 - <1/r^4>/2 + (Z/2) Q18 "
              f"{rhs:.10f}   difference {q['ident_lhs'] - rhs:.2e}")
        st = stored.get(om)
        if st is None or "X1" not in st:
            print("  <X1> not stored for this omega_psi (he_d2_output.txt): no D3")
            continue
        for key in ("d0", "d1", "dp"):
            print(f"  stored {key} {mp.nstr(st[key], 15)} (recomputed minus stored {mp.nstr(ex[key] - st[key], 3)})")
        print(f"  stored Q62 {mp.nstr(st['Q62'], 15)}, Q18 {mp.nstr(st['Q18'], 15)} (this run's order 16 minus stored: "
              f"{q['Q62'] - float(st['Q62']):.1e}, {q['Q18'] - float(st['Q18']):.1e});  <X1> {mp.nstr(st['X1'], 15)}")
        for label, P1 in (("(a) total L = 0", mp.mpf(0)), ("(b) l1 = 0", ex["P1b"]),
                          ("no projection", ex["P1b"] + ex["P1c"])):
            parts = d3_parts(E, st["X1"], ex["d0"], ex["d1"], ex["dp"], mp.mpf(q["Q62"]), mp.mpf(q["Q18"]),
                             mp.mpf(q["Q10"]), ex["Q6T"], P1)
            tot = sum(parts.values())
            print(f"  D3 {label:16s} {mp.nstr(tot, 12):>16s}   parts: " +
                  "  ".join(f"{k} {mp.nstr(v, 9)}" for k, v in parts.items()))


# ---------------------------------------------------------------------------------------------------------------
# the rows' D3 (he_pl3_reach_output.txt, run 18 and this run): how much it depends on the fitted form

def _rows_setup(omega_psi, ladder="densex"):
    import he_pl3_tail as T
    blk = T.blocks(os.path.join(HERE, "he_pl3_reach_output.txt"))
    rows = blk[(omega_psi, ladder)]
    d4, rho = T.constants(omega_psi)
    B = 2 * mp.sqrt(2) * Z ** 2 * d4 * (1 + rho)
    C = -2 * Z ** 3 * d4 * (1 + rho)
    return rows, T.own_a3()[omega_psi], B, C, blk


FORMS = {
    "D E F": [lambda k: 1 / k, lambda k: mp.log(k) / k ** 1.5, lambda k: 1 / k ** 1.5],
    "D E F G": [lambda k: 1 / k, lambda k: mp.log(k) / k ** 1.5, lambda k: 1 / k ** 1.5, lambda k: 1 / k ** 2],
    "D E F G H": [lambda k: 1 / k, lambda k: mp.log(k) / k ** 1.5, lambda k: 1 / k ** 1.5, lambda k: 1 / k ** 2,
                  lambda k: mp.log(k) / k ** 2],
}


def rows_fits(omega_psi, kmax=2896):
    """D3 from the rows with A3, B3, C3 of psi fixed (A3 from he_a3_own_output.txt, B3 and C3 of appendix C times
    1 + rho, as in he_pl3_tail), for three forms of the terms after D3/k, on every window of neighbouring nodes (k in
    steps of about sqrt 2) from k = 64 up to kmax. Also D_eff(k) = k (k R/10 - A3 - B3/sqrt k - C3 ln k/k)."""
    mp.mp.dps = 40
    rows, A, B, C, _ = _rows_setup(omega_psi)
    ks = sorted(k for k in rows if k >= 64)
    deff = {k: mp.mpf(k) * (rows[k] - A - B / mp.sqrt(k) - C * mp.log(k) / k) for k in ks}
    out = {}
    for name, funcs in FORMS.items():
        n = len(funcs)
        vals = []
        for i in range(len(ks) - n + 1):
            win = ks[i:i + n]
            if win[-1] > kmax:
                break
            M = mp.matrix([[f(mp.mpf(k)) for f in funcs] for k in win])
            y = mp.matrix([rows[k] - A - B / mp.sqrt(k) - C * mp.log(k) / k for k in win])
            vals.append((win[0], win[-1], mp.lu_solve(M, y)[0]))
        out[name] = vals
    return out, deff, A, B, C


def reach_deff(omega_psi=5):
    """D_eff on the three ladders of run 18 (dense, ext, densex) and extrapolated in 1/kappa_max (2 densex - ext)."""
    mp.mp.dps = 40
    _, A, B, C, blk = _rows_setup(omega_psi)
    out = []
    for k in (256, 1024, 4096, 16384, 65536, 262144, 1048576):
        kk = mp.mpf(k)
        v = [kk * (blk[(omega_psi, L)][k] - A - B / mp.sqrt(kk) - C * mp.log(kk) / kk) for L in ("dense", "ext", "densex")]
        out.append((k, v, 2 * v[2] - v[1]))
    return out


def main_rows(omegas):
    for om in omegas:
        fits, deff, A, B, C = rows_fits(om)
        print(f"\nrows: omega_psi {om}, densex; A3 {mp.nstr(A, 12)}, B3 {mp.nstr(B, 10)}, C3 {mp.nstr(C, 10)} fixed")
        print("  D_eff(k) = k (k R/10 - A3 - B3/sqrt k - C3 ln k/k): " +
              ", ".join(f"{k} {mp.nstr(v, 7)}" for k, v in deff.items() if k <= 65536))
        for name, vals in fits.items():
            d = [v for _, _, v in vals]
            print(f"  form {name:10s} D3 on windows from k = {vals[0][0]} to {vals[-1][1]}: " +
                  ", ".join(mp.nstr(v, 6) for v in d) + f"   (range {mp.nstr(min(d), 6)} to {mp.nstr(max(d), 6)})")
    print("\nD_eff on run 18's three ladders at omega_psi 5 (dense, ext, densex) and extrapolated in 1/kappa_max:")
    for k, v, x in reach_deff(5):
        print(f"  {k:8d}  " + "  ".join(mp.nstr(a, 9) for a in v) + f"   extrapolated {mp.nstr(x, 9)} "
              f"(minus densex {mp.nstr(x - v[2], 3)})")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "rows":
        main_rows([int(a) for a in sys.argv[2:]] or [5, 6])
    else:
        main([int(a) for a in sys.argv[1:]] or [3, 4, 5, 6])
