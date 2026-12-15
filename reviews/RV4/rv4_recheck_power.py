#!/usr/bin/env python3
"""RV4, second run: the finite-power factor re-checked with rate equations (populations only),
at helium's own recoil (no scaling), with code that shares nothing with rv4_gobe.py.

EXPLORATORY (DEVIATIONS.md D-011).  Estimates (double precision).

Why.  The first run obtained the effect of finite light power on LU16's centre from a density-matrix
solver with the recoil scaled up 4 times (and 2 times in a convergence run).  Here the same question
is put to a different and cruder model: rate equations for the populations a_n, b_n of the momentum
family y_n = y_0 + 2 delta n (Doppler shift, MHz), with saturation to all orders but no coherences:

   beam 1 moves atoms a_n <-> b_{n+1} at the rate R1_n = 2 g^2 gab / (gab^2 + (D - delta - y_n)^2),
   beam 2 moves atoms a_n <-> b_{n-1} at the rate R2_n = 2 g^2 gab / (gab^2 + (D - delta + y_n)^2),
   b decays at Gb; a fraction beta gb / Gb of it returns to a at n + u, u = -1, 0, +1 (weights 1/5, 3/5, 1/5);
   a decays at Ga and is fed uniformly.

The intermodulated signal is F(g, g) - F(g, 0) - F(0, g), F = sum of b_n.  If the rate equations and
the density matrix agree on how the fitted centre moves with power, the insensitivity of b to the
light power does not hinge on either code.

Usage:  python reviews/RV4/rv4_recheck_power.py       (about 2 minutes)
Output: rv4_recheck_power_output.txt, rv4_recheck_power.json
"""
import json
import math
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
DELTA = 0.144290
GA_RAD = 1e3 / (2 * math.pi * 98.0)
GB_RAD = 11.26
BETA = 5.0 / 9.0
BROAD, W0 = 48.2, 18.5
PRESS = (0.100, 0.150, 0.200)
D_GRID = np.linspace(-60.0, 60.0, 25)
G2_PER_MW = None      # filled from rv4_lu16.json (the Rabi coupling per mW; an input, not a result of the solver)

lines = []


def out(s=""):
    lines.append(s)
    print(s, flush=True)


def fluor(D, g1sq, g2sq, Ga, Gb, gab, delta=DELTA, span=None, offsets=(0.0, 0.5)):
    """Total upper-level population (arbitrary units) for an array of detunings D, by block elimination
    of the block-tridiagonal rate equations (2 x 2 blocks), averaged over two offsets of the family."""
    D = np.atleast_1d(np.asarray(D, float))
    S = 2 * max(g1sq, g2sq) / gab * (1 / Ga + 1 / Gb)
    if span is None:
        span = np.max(np.abs(D)) + 30 * gab * math.sqrt(1 + 2 * S)
    N = int(span / (2 * delta)) + 2
    bg = BETA * GB_RAD
    tot = np.zeros_like(D)
    for off in offsets:
        n = np.arange(-N, N + 1)
        y = (n + off) * 2 * delta                                   # (Nn,)
        R1 = 2 * g1sq * gab / (gab**2 + (D[:, None] - delta - y[None, :]) ** 2)     # (nD, Nn)
        R2 = 2 * g2sq * gab / (gab**2 + (D[:, None] - delta + y[None, :]) ** 2)
        Nn = len(n)
        nD = len(D)
        z = np.zeros((nD, 1))
        R1m = np.concatenate([z, R1[:, :-1]], axis=1)                # R1_{n-1}
        R2p = np.concatenate([R2[:, 1:], z], axis=1)                 # R2_{n+1}
        # blocks: B_n x_n + C_n x_{n+1} + A_n x_{n-1} = rhs_n,  x = (a, b)
        B = np.zeros((nD, Nn, 2, 2))
        B[:, :, 0, 0] = -Ga - R1 - R2
        B[:, :, 0, 1] = 0.6 * bg
        B[:, :, 1, 1] = -Gb - R1m - R2p
        C = np.zeros((nD, Nn, 2, 2))
        C[:, :, 0, 1] = R1 + 0.2 * bg
        C[:, :, 1, 0] = R2p
        A = np.zeros((nD, Nn, 2, 2))
        A[:, :, 0, 1] = R2 + 0.2 * bg
        A[:, :, 1, 0] = R1m
        rhs = np.zeros((nD, Nn, 2))
        rhs[:, :, 0] = -1.0
        # forward elimination
        Bp = B[:, 0].copy(); rp = rhs[:, 0].copy()
        XU = np.empty((nD, Nn - 1, 2, 2)); Xb = np.empty((nD, Nn, 2))
        for i in range(Nn - 1):
            inv = np.linalg.inv(Bp)
            XU[:, i] = inv @ C[:, i]
            Xb[:, i] = np.einsum("dij,dj->di", inv, rp)
            Bp = B[:, i + 1] - A[:, i + 1] @ XU[:, i]
            rp = rhs[:, i + 1] - np.einsum("dij,dj->di", A[:, i + 1], Xb[:, i])
        x = np.empty((nD, Nn, 2))
        x[:, -1] = np.einsum("dij,dj->di", np.linalg.inv(Bp), rp)
        for i in range(Nn - 2, -1, -1):
            x[:, i] = Xb[:, i] - np.einsum("dij,dj->di", XU[:, i], x[:, i + 1])
        tot += x[:, :, 1].sum(axis=1) * 2 * delta
    return tot / len(offsets)


def cross(D, g2, Ga, Gb, gab, delta=DELTA):
    S = 2 * g2 / gab * (1 / Ga + 1 / Gb)
    span = np.max(np.abs(D)) + 30 * gab * math.sqrt(1 + 2 * S)
    return (fluor(D, g2, g2, Ga, Gb, gab, delta, span) - fluor(D, g2, 0.0, Ga, Gb, gab, delta, span)
            - fluor(D, 0.0, g2, Ga, Gb, gab, delta, span))


def lorentz_fit(D, S):
    """Centre and FWHM of A g^2/((D-c)^2+g^2) + off fitted by least squares (variable projection)."""
    D = np.asarray(D, float); S = np.asarray(S, float)

    def resid(p):
        f = p[1] ** 2 / ((D - p[0]) ** 2 + p[1] ** 2)
        M = np.vstack([f, np.ones_like(f)]).T
        coef, *_ = np.linalg.lstsq(M, S, rcond=None)
        return M @ coef - S

    w = np.abs(S - S[[0, -1]].mean())
    p = np.array([float(np.sum(D * w) / np.sum(w)), 15.0])
    for _ in range(300):
        r = resid(p)
        J = np.empty((len(D), 2))
        for i in range(2):
            e = np.zeros(2); e[i] = 1e-6 * max(1.0, abs(p[i]))
            J[:, i] = (resid(p + e) - resid(p - e)) / (2 * e[i])
        step, *_ = np.linalg.lstsq(J, -r, rcond=None)
        p = p + step
        if np.max(np.abs(step)) < 1e-12:
            break
    return float(p[0]), float(2 * abs(p[1]))


def rates(eta, P):
    return GA_RAD + eta * BROAD * P, GB_RAD + (1 - eta) * BROAD * P, 0.5 * (W0 + BROAD * P)


def main():
    res = {}
    first = json.loads((HERE / "rv4_lu16.json").read_text())
    g2mw = first["g2_per_mW"]
    out("RV4 second run: finite light power by rate equations at helium's own recoil (estimates)")
    out("=" * 100)

    # ---- 1. weak light: the rate equations must give the fourth-order centre
    Ga, Gb, gab = rates(0.5, 0.100)
    form = (Gb - Ga) / (Ga + Gb - BETA * GB_RAD)
    c, w = lorentz_fit(D_GRID, cross(D_GRID, 0.01, Ga, Gb, gab))
    out(f"1. Weak light (g^2 = 0.01 MHz^2), model eta = 0.50, 100 mTorr: fitted centre {c / DELTA:+.4f} delta (formula {form:+.4f}), FWHM {w:.2f} MHz")
    res["weak"] = {"b": c / DELTA, "formula": form, "fwhm": w}

    # ---- 2. local signal against the density-matrix tables
    out("")
    out("2. Local signal (no beam average), model eta = 0.50, homogeneous width: fitted centre against the light intensity")
    out("   rate equations (this script, recoil x 1)  |  density matrix (first run's tables, recoil x 4, and x 2 where available)")
    tabs = {}
    for kap, fn in ((4, "rv4_saturation.json"), (2, "rv4_saturation_kappa2.json")):
        f = HERE / fn
        if f.exists():
            tabs[kap] = json.loads(f.read_text())
    loc = {}
    for P in PRESS:
        Ga, Gb, gab = rates(0.5, P)
        out(f"   {1e3 * P:.0f} mTorr (Gamma_a {Ga:.3f}, Gamma_b {Gb:.3f}, gamma_ab {gab:.3f} MHz)")
        row = []
        for g2 in (0.7071067811865476, 5.656854249492381, 16.0, 45.25483399593904, 128.0):
            c, w = lorentz_fit(D_GRID, cross(D_GRID, g2, Ga, Gb, gab))
            dm = {}
            for kap, t in tabs.items():
                tt = t["tables"]["eta0.50_hom"][f"{P:.3f}"]
                k = int(np.argmin(np.abs(np.array(tt["g2"]) - g2)))
                cd, wd = lorentz_fit(np.array(t["D"]), np.array(tt["signal"][k]))
                dm[kap] = (cd / (kap * t["delta"]), wd)
            txt = "  ".join(f"x{kap}: b = {v[0]:+.4f} delta, FWHM {v[1]:6.2f}" for kap, v in sorted(dm.items(), reverse=True))
            out(f"      g^2 = {g2:7.3f} MHz^2:  b = {c / DELTA:+.4f} delta, FWHM {w:6.2f} MHz   |  {txt}")
            row.append({"g2": g2, "b": c / DELTA, "fwhm": w, "dm": {str(k): v for k, v in dm.items()}})
        loc[f"{P:.3f}"] = row
    res["local"] = loc

    # ---- 3. Gaussian beam, LU16's zero-power extrapolation and straight line in pressure
    out("")
    out("3. Gaussian beam and LU16's procedure (zero-power line at each pressure, then the straight line in pressure):")
    out("   ratio of the resulting b0 to the fourth-order b0, rate equations at recoil x 1")
    G2 = 512.0 / np.sqrt(2.0) ** np.arange(0, 24)          # MHz^2, descending, as the first run's grid and a little lower
    G2 = G2[G2 <= 400.0]
    power_sets = {"3-11 mW": (3.0, 5.0, 7.0, 9.0, 11.0), "5.5-22 mW": (5.5, 11.0, 16.5, 22.0), "11-30 mW": (11.0, 15.0, 20.0, 25.0, 30.0)}
    fac = {}
    for eta in (0.5, 0.25):
        table = {}
        pert = []
        for P in PRESS:
            Ga, Gb, gab = rates(eta, P)
            sig = np.array([cross(D_GRID, float(g2), Ga, Gb, gab) for g2 in G2])        # (n_g, n_D)
            table[P] = sig
            pert.append(lorentz_fit(D_GRID, sig[-1])[0] / DELTA)                        # weakest light = fourth order
        pert0 = np.polyfit(PRESS, pert, 1)[1]
        for scale in (0.5, 1.0, 2.0):
            for pname, pset in power_sets.items():
                if g2mw * scale * max(pset) > G2[0]:
                    continue
                c0 = []
                for P in PRESS:
                    sig = table[P]
                    red = sig / G2[:, None] ** 2
                    lg = np.log(G2[::-1]); redr = red[::-1]
                    cen = []
                    for pw in pset:
                        gpk = g2mw * scale * pw
                        x = np.linspace(lg[0], math.log(gpk), 240)
                        vals = np.stack([np.interp(x, lg, redr[:, j]) for j in range(redr.shape[1])], axis=1) * np.exp(2 * x)[:, None]
                        dx = x[1] - x[0]
                        integ = dx * (vals.sum(axis=0) - 0.5 * (vals[0] + vals[-1])) + 0.5 * redr[0] * G2[-1] ** 2
                        cen.append(lorentz_fit(D_GRID, integ)[0] / DELTA)
                    c0.append(np.polyfit(pset, cen, 1)[1])
                b0 = np.polyfit(PRESS, c0, 1)[1]
                key = f"eta{eta:.2f}_hom|{scale}|{pname}"
                dmv = first["saturation"].get(key)
                dmtxt = "  -   "
                if dmv:
                    dmtxt = f"{dmv['b0'] / dmv['b0_pert']:.4f} (recoil x4)"
                    if "ratio_kappa1_linear" in dmv:
                        dmtxt += f", {dmv['ratio_kappa1_extrapolated']:.4f} to {dmv['ratio_kappa1_linear']:.4f} (extrapolated to x1)"
                fac[key] = b0 / pert0
                out(f"   eta = {eta:.2f}, scale {scale:3.1f}, powers {pname:10s}: rate equations {b0 / pert0:.4f}   density matrix (rv4_lu16.json) {dmtxt}")
    vals = list(fac.values())
    out(f"   rate equations: factor from {min(vals):.4f} to {max(vals):.4f}")
    res["factor"] = fac
    res["factor_range"] = [min(vals), max(vals)]
    (HERE / "rv4_recheck_power.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "rv4_recheck_power_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
