#!/usr/bin/env python3
"""Task N6c (blind checker), step 1b: fold the beyond-alpha^7 part of the per-excitation function.

Inputs: n6c_kernel.json (this checker's series coefficients of J_rem, from the printed potential), the
checker's own He+ 1s oscillator strengths (below), and the radial contact weights of 2^3S and 2^3P from
the project's wave-function code (helium/wavefunctions/states.py, allowed by the task).

Model (the delta-form normalization; the frozen 1s(Z) core times an outer orbital gives the same):
    E_rem = (1/(2 Z^3)) int_0^oo dR W(R) T(R)   [alpha^7 m],
    W(R)  = radial density of <4 pi delta^3(r1) delta(r2 - R)>  (int W dR = Q1, int W/R dR = Q3),
    T(R)  = sum_u f_u (w_u^3 alpha / pi) J_rem(w_u alpha R),
since one excitation gives V_w = (f w^3 alpha^6/pi) J(x) hartree = (f w^3 alpha/pi) J(x) alpha^7 m, and a
frozen 1s(Z) core has <4 pi delta^3(r1)> = 2 Z^3 per outer electron in the antisymmetrized product.

He+ 1s oscillator strengths (Z scales energies by Z^2; f is Z-independent):
  discrete  f_n = 2^8 n^5 (n-1)^(2n-4) / (3 (n+1)^(2n+4)), w_n = Z^2 (1 - 1/n^2)/2;
  continuum df/dw = (16/(3 Z^2)) exp(-4 arctan(k)/k) / ((1 - exp(-2 pi/k)) (w/Z^2)^4), w = Z^2 (1 + k^2)/2,
            (the n -> i/k continuation of f_n n^3, with the Sommerfeld factor); checked below by the sum rules
            S(-2) = 9/(2Z^4), S(-1) = 2/Z^2, S(0) = 1, S(1) = 2Z^2/3, S(2) = 4Z^4/3 and by the 1s Bethe logarithm
            ln(k0/Ry) = 2.984 128 555 765 5 (Drake & Swainson, Phys. Rev. A 41, 1243 (1990), Table I).
Quadrature: continuum in v = ln k (trapezoid, exponentially convergent; Gauss-Legendre pieces for the
split by w), R in rho = ln R (trapezoid). J_rem in float64 by Chebyshev interpolation in ln x of 60-digit
values (series for x <= 16, far zone beyond).

Outputs: n6c_fold_output.txt, n6c_fold.json. Exploratory (D-010); all numbers are estimates.
"""

import json
import math
import pathlib
import sys
import time

import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

OUT = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


ALPHA = 1 / 137.035999084   # CODATA 2018
Z = 2
KER = json.loads((HERE / "n6c_kernel.json").read_text())

# ---------------------------------------------------------------------------------------------
# J_rem: 60-digit evaluation, then Chebyshev tables in u = ln x
# ---------------------------------------------------------------------------------------------
mp.mp.dps = 60
P = [mp.mpf(v) for v in KER["J_rem_series_P"]]
Q = [mp.mpf(v) for v in KER["J_rem_series_Q"]]
FIN1 = mp.mpf(KER["Itil_reg_1"])


def Itil_int(n):
    if n == 5:
        return mp.mpf(11) / 4
    if n == 6:
        return 3 * mp.pi / 2
    if n == 7:
        return mp.mpf(23) / 4
    if n % 2 == 0:
        return mp.mpf(0)
    return -4 * mp.gamma(n - 6) * (n - 3) * (n - 5) * (n * n - 6 * n + 16) * mp.sin(mp.pi * n / 2) / mp.power(2, n)


ITIL = {n: Itil_int(n) for n in range(5, 300)}


def a47(x):
    return (mp.pi / 2) / x**4 - mp.mpf(7) / 6 / x**3 + (mp.pi / 2) / x**2 + (mp.mpf(22) / 15 * mp.log(x) - FIN1) / x


def J_far(x):
    tot, prev = mp.mpf(0), None
    for n in range(5, 300):
        if ITIL[n] == 0:
            continue
        term = (-1) ** (n + 1) * ITIL[n] / x**n
        if prev is not None and abs(term) > abs(prev):
            break
        tot += term
        prev = term
        if abs(term) < mp.mpf(10) ** -40 * abs(tot):
            break
    return tot


def J_rem_mp(x):
    x = mp.mpf(x)
    if x <= 16:
        with mp.workdps(90):
            lx = mp.log(x)
            tot, xp = mp.mpf(0), mp.mpf(1)
            for m in range(len(P)):
                tot += xp * (P[m] + Q[m] * lx)
                xp *= x
            return tot
    return J_far(x) - a47(x)


U_LO, U_HI, SEG, NCH = math.log(1e-5), math.log(40.0), 0.5, 22
segs = []
u0 = U_LO
while u0 < U_HI - 1e-12:
    u1 = min(u0 + SEG, U_HI)
    nodes = np.cos(np.pi * (np.arange(NCH) + 0.5) / NCH)
    us = 0.5 * (u0 + u1) + 0.5 * (u1 - u0) * nodes
    vals = np.array([float(J_rem_mp(mp.e ** mp.mpf(float(uu)))) for uu in us])
    coef = np.polynomial.chebyshev.chebfit(nodes, vals, NCH - 1)
    segs.append((u0, u1, coef))
    u0 = u1
SEG_LO = np.array([sg[0] for sg in segs])
SEG_HI = np.array([sg[1] for sg in segs])
COEF = np.array([sg[2] for sg in segs])
P_f = np.array([float(v) for v in P[:12]])
Q_f = np.array([float(v) for v in Q[:12]])
FIN1_f = float(FIN1)
FAR_N = [n for n in range(5, 40) if ITIL[n] != 0]
FAR_C = np.array([float((-1) ** (n + 1) * ITIL[n]) for n in FAR_N])


def J_rem_np(x):
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    u = np.log(x)
    small = x < 1e-5
    big = x >= 40.0
    mid = ~(small | big)
    if small.any():
        xs, ls = x[small], u[small]
        acc = np.zeros_like(xs)
        for m in range(11, -1, -1):
            acc = acc * xs + (P_f[m] + Q_f[m] * ls)
        out[small] = acc
    if mid.any():
        um = u[mid]
        idx = np.clip(np.searchsorted(SEG_HI, um), 0, len(segs) - 1)
        tloc = (2 * um - (SEG_LO[idx] + SEG_HI[idx])) / (SEG_HI[idx] - SEG_LO[idx])
        # Clenshaw per point
        b1 = np.zeros_like(um)
        b2 = np.zeros_like(um)
        for j in range(NCH - 1, 0, -1):
            b1, b2 = 2 * tloc * b1 - b2 + COEF[idx, j], b1
        out[mid] = tloc * b1 - b2 + COEF[idx, 0]
    if big.any():
        xb = x[big]
        far = np.zeros_like(xb)
        for n, c in zip(FAR_N, FAR_C):
            far += c * (1 / xb) ** n
        a = (np.pi / 2) / xb**4 - (7 / 6) / xb**3 + (np.pi / 2) / xb**2 + ((22 / 15) * np.log(xb) - FIN1_f) / xb
        out[big] = far - a
    return out


# accuracy check of the float64 J_rem against 60-digit values at off-node points
errs = []
for xv in np.exp(np.linspace(math.log(2e-6), math.log(5e3), 97)):
    ref = float(J_rem_mp(mp.mpf(float(xv))))
    errs.append(abs(J_rem_np(np.array([xv]))[0] - ref))
say(f"float64 J_rem against 60-digit values at 97 points, x = 2e-6 .. 5e3: max abs error {max(errs):.2e}")
assert max(errs) < 1e-13

# ---------------------------------------------------------------------------------------------
# He+ 1s oscillator strengths
# ---------------------------------------------------------------------------------------------
NDISC = 80


def f_disc(n):
    n = mp.mpf(n)
    return mp.mpf(2) ** 8 * n**5 * (n - 1) ** (2 * n - 4) / (3 * (n + 1) ** (2 * n + 4))


fd = [float(f_disc(n)) for n in range(2, NDISC + 1)]
wd = [Z**2 * (1 - 1 / n**2) / 2 for n in range(2, NDISC + 1)]
# discrete tail n > NDISC: f_n by the formula up to 2e5, then the n^-3 law; lumped at its f-weighted mean energy
nn = np.arange(NDISC + 1, 200001, dtype=float)
logf = (math.log(2**8 / 3) + 5 * np.log(nn) - 8 * np.log(nn)
        + (2 * nn - 4) * np.log1p(-1 / nn) - (2 * nn + 4) * np.log1p(1 / nn))
ft = np.exp(logf)
Cinf = ft[-1] * nn[-1] ** 3
f_tail = ft.sum() + Cinf / (2 * nn[-1] ** 2)
w_tail = (ft * Z**2 * (1 - 1 / nn**2) / 2).sum() / ft.sum()
f_tail_var = (ft * (Z**2 * (1 - 1 / nn**2) / 2 - w_tail) ** 2).sum() / ft.sum()
say(f"discrete: f_2 = {fd[0]:.15f} (0.416 2...), n <= {NDISC}: {sum(fd):.15f}; tail {f_tail:.6e} at w = {w_tail:.10f}"
    f" (spread {math.sqrt(f_tail_var):.1e})")


def dfdk(k):
    """oscillator-strength density per unit k (w = Z^2 (1 + k^2)/2, dw = Z^2 k dk)."""
    k = np.asarray(k, dtype=float)
    om = (1 + k * k) / 2
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        som = np.where(k > 1e-3, -np.expm1(-2 * np.pi / np.maximum(k, 1e-300)), 1.0)
        val = (16 / 3) * np.exp(-4 * np.arctan(k) / k) / (som * om**4) * k
    return val


def w_of_k(k):
    return Z**2 * (1 + k * k) / 2


# continuum nodes: trapezoid in v = ln k
HV = 0.05
v = np.arange(-14.0, 46.0 + 1e-9, HV)
kc = np.exp(v)
wc = w_of_k(kc)
fc = dfdk(kc) * kc * HV   # weight per node (dk = k dv)

W_ALL = np.concatenate([np.array(wd), [w_tail], wc])
F_ALL = np.concatenate([np.array(fd), [f_tail], fc])

say("sum rules of the checker's He+ 1s spectrum (Z = 2):")
lnw = np.log(W_ALL)
for p_, exact in ((-2, 9 / (2 * Z**4)), (-1, 2 / Z**2), (0, 1.0), (1, 2 * Z**2 / 3), (2, 4 * Z**4 / 3)):
    val = float((F_ALL * W_ALL**p_).sum())
    say(f"  S({p_:+d}) = {val:.13f}   exact {exact:.13f}   diff {val - exact:.1e}")
    assert abs(val - exact) < 3e-10 * max(1, exact)
S2 = float((F_ALL * W_ALL**2).sum())
lnk0 = float((F_ALL * W_ALL**2 * lnw).sum()) / S2
lnk0_ry_H = lnk0 - 2 * math.log(Z) + math.log(2)
say(f"  Bethe log: ln k0 = {lnk0:.12f} (hartree, Z = 2); as ln(k0/Ry) for H: {lnk0_ry_H:.12f} (literature 2.984128555765)")
assert abs(lnk0_ry_H - 2.984128555765) < 1e-9

# ---------------------------------------------------------------------------------------------
# radial weights
# ---------------------------------------------------------------------------------------------
HR = 0.02
rho = np.arange(math.log(1e-7), math.log(400.0) + 1e-9, HR)
Rn = np.exp(rho)
Rw = Rn * HR   # dR = R d rho


def T_of_R(Rvals, wsel=None):
    """T(R) = sum_u f_u (w_u^3 alpha/pi) J_rem(w_u alpha R), optionally restricted by a mask on W_ALL."""
    Wv, Fv = (W_ALL, F_ALL) if wsel is None else (W_ALL[wsel], F_ALL[wsel])
    out = np.zeros_like(Rvals)
    for i, Rv in enumerate(Rvals):
        out[i] = np.dot(Fv * Wv**3, J_rem_np(Wv * ALPHA * Rv)) * ALPHA / math.pi
    return out


t0 = time.time()
T_R = T_of_R(Rn)
say(f"T(R) on {len(Rn)} radial nodes x {len(W_ALL)} spectral nodes: {time.time() - t0:.1f} s")


def hyd_density(n, l, r):
    """|r R_nl(r)|^2 for hydrogen (charge 1)."""
    if (n, l) == (2, 0):
        return (1 / 8) * r**2 * (2 - r) ** 2 * np.exp(-r)
    if (n, l) == (2, 1):
        return (1 / 24) * r**4 * np.exp(-r)
    if (n, l) == (3, 2):
        return (16 / (81**2 * 30)) * r**6 * np.exp(-2 * r / 3)
    raise ValueError


results = {"alpha": ALPHA, "Z": Z, "S2": S2, "lnk0_hartree": lnk0}
say("")
say("Test: frozen 1s(Z=2) core x hydrogenic outer orbital (charge 1); remainder beyond alpha^7 in alpha^7 m")
for (n, l, lab) in ((2, 0, "2s"), (2, 1, "2p"), (3, 2, "3d")):
    dens = hyd_density(n, l, Rn)
    norm = float(np.dot(dens, Rw))
    val = float(np.dot(dens * T_R, Rw))
    say(f"  {lab}: norm {norm:.12f}, E_rem = {val:.7f}")
    results[f"hyd_{lab}"] = val

# correlated states
from states import load_cached_state  # noqa: E402

CACHE = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path("/tmp/n6c_cache")


def contact_weight(st, Rvals):
    g = st._delta_r1_function()
    mp.mp.dps = 40
    terms = [(mp.mpf(c.mid().str(40, radius=False)), n_, mp.mpf(int(lam.p)) / int(lam.q)) for (n_, lam), c in g.terms.items()]
    s_ = mp.mpf(st.s.mid().str(40, radius=False))
    out = np.empty_like(Rvals)
    for i, Rv in enumerate(Rvals):
        Rm = mp.mpf(float(Rv))
        gv = mp.fsum(c * Rm**n_ * mp.e ** (-lam * Rm) for c, n_, lam in terms)
        D = gv * gv if st.sym == "S" else Rm**2 * gv * gv / 3
        out[i] = float(8 * Rm**2 * D / s_)
    mp.mp.dps = 60
    return out


# split masks by core excitation energy
EDGES = [2, 10, 172]
say("")
for state, omegas in (("2^3S", (8, 10)), ("2^3P", (8, 10))):
    for om in omegas:
        path = CACHE / f"{state.replace('^', '')}_{om}.json"
        st = load_cached_state(str(path))
        Wr = contact_weight(st, Rn)
        q1 = float(np.dot(Wr, Rw))
        q3 = float(np.dot(Wr / Rn, Rw))
        Q1x = float(st.Q1().mid())
        Q3x = float(st.Q3().mid())
        E = float(np.dot(Wr * T_R, Rw)) / (2 * Z**3)
        say(f"{state} Omega = {om}: quadrature Q1 {q1:.12f} (exact {Q1x:.12f}), Q3 {q3:.12f} (exact {Q3x:.12f});"
            f" E_rem = {E:.7f} alpha^7 m")
        assert abs(q1 - Q1x) < 1e-9 * Q1x and abs(q3 - Q3x) < 1e-9 * Q3x
        results[f"{state}_Omega{om}"] = {"E_rem": E, "Q1_quad": q1, "Q3_quad": q3}
    # split by w (at the largest Omega), by Gauss-Legendre pieces in k (and the discrete part)
    shares = {}
    kcuts = [math.sqrt(2 * e - 1) for e in EDGES]   # w = Z^2 (1+k^2)/2 < e Z^2  <=>  k < sqrt(2e - 1)
    xg, wg = np.polynomial.legendre.leggauss(120)

    def cont_piece(ka, kb):
        if kb is None:   # [ka, oo): v = ln(k/ka) in [0, 50]
            pieces = [(0, 2), (2, 6), (6, 14), (14, 30), (30, 52)]
            ks, ws = [], []
            for a_, b_ in pieces:
                vv = 0.5 * (a_ + b_) + 0.5 * (b_ - a_) * xg
                kk = ka * np.exp(vv)
                ks.append(kk)
                ws.append(0.5 * (b_ - a_) * wg * kk)
            kk, ww = np.concatenate(ks), np.concatenate(ws)
        else:
            if ka == 0:
                # v = ln k on [-16, ln kb]
                vv = 0.5 * (-16 + math.log(kb)) + 0.5 * (math.log(kb) + 16) * xg
                kk = np.exp(vv)
                ww = 0.5 * (math.log(kb) + 16) * wg * kk
            else:
                kk = 0.5 * (ka + kb) + 0.5 * (kb - ka) * xg
                ww = 0.5 * (kb - ka) * wg
        wv = w_of_k(kk)
        fv = dfdk(kk) * ww
        Tp = np.array([np.dot(fv * wv**3, J_rem_np(wv * ALPHA * Rv)) * ALPHA / math.pi for Rv in Rn])
        return float(np.dot(Wr * Tp, Rw)) / (2 * Z**3)

    disc_w = np.concatenate([np.array(wd), [w_tail]])
    disc_f = np.concatenate([np.array(fd), [f_tail]])
    Td = np.array([np.dot(disc_f * disc_w**3, J_rem_np(disc_w * ALPHA * Rv)) * ALPHA / math.pi for Rv in Rn])
    E_disc = float(np.dot(Wr * Td, Rw)) / (2 * Z**3)
    pieces = [cont_piece(0, kcuts[0]), cont_piece(kcuts[0], kcuts[1]), cont_piece(kcuts[1], kcuts[2]),
              cont_piece(kcuts[2], None)]
    E_tot_split = E_disc + sum(pieces)
    say(f"  split by core excitation energy w (Omega = {omegas[-1]}): discrete {E_disc:.7f}; continuum"
        f" w < 2Z^2 {pieces[0]:.7f}, 2-10 Z^2 {pieces[1]:.7f}, 10-172 Z^2 {pieces[2]:.7f}, > 172 Z^2 {pieces[3]:.7f};"
        f" sum {E_tot_split:.7f} (trapezoid total {E:.7f}, diff {E_tot_split - E:.1e})")
    assert abs(E_tot_split - E) < 1e-8
    cum = [E_disc + pieces[0], E_disc + pieces[0] + pieces[1], E_disc + pieces[0] + pieces[1] + pieces[2]]
    for e, c in zip(EDGES, cum):
        shares[f"below_{e}Z2"] = c / E
    say(f"  cumulative share of the remainder from w < 2, 10, 172 Z^2 hartree: "
        + ", ".join(f"{100 * shares[f'below_{e}Z2']:.2f}%" for e in EDGES)
        + f" (discrete alone {100 * E_disc / E:.2f}%)")
    results[f"{state}_split"] = {"discrete": E_disc, "pieces": pieces, "shares": shares}

(HERE / "n6c_fold.json").write_text(json.dumps(results, indent=1))
(HERE / "n6c_fold_output.txt").write_text("\n".join(OUT) + "\n")
say("wrote n6c_fold.json and n6c_fold_output.txt")
