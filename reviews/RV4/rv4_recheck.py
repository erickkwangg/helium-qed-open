#!/usr/bin/env python3
"""RV4, second run: an independent re-check of the decisive steps, with code that shares nothing
with rv4_perturbative.py, rv4_gobe.py, rv4_lu16.py or rv4_3d_table.py (it reads their JSON outputs
only to compare numbers at the end of each section).

EXPLORATORY (DEVIATIONS.md D-011).  Every number is an estimate (double precision).

Method.  Rate equations for the populations of the two levels as functions of the atom's Doppler
shift y = k v / 2 pi (MHz), solved on a grid, with the photon momentum put in by hand:

  * an atom in the lower level a absorbs from beam 1 when y = D - delta (D = laser detuning from
    nu0, delta = recoil frequency) and lands in the upper level b at y + 2 delta;
  * beam 2 (opposite direction) is absorbed by a-atoms at y = -(D - delta) and stimulates emission
    of b-atoms at y = -(D + delta);
  * a b-atom that decays to a changes y by -2 delta u, u = direction cosine of the photon along the
    beams, distributed as (3/8)(1 + u^2) (linear dipole at right angles to the beams);
  * the single-atom response is a Lorentzian of half-width gamma_ab;
  * collisions: rate c_i P for level i; a part of them is "strong" (the atom is lost to the narrow
    line: other J, other M, or thermalized), the rest moves y by a kernel W_i.

The intermodulated signal at lowest order is the change of the net absorption of beam 2 caused by
beam 1 (the other order is the mirror image y -> -y and gives the same function of D).  No closed
formula for the line shape is used: all convolutions are numerical (FFT on a periodic grid).

Sections
  1. no collisions: the three components and their weights, read off a resolved line (large recoil);
     centre of one fitted Lorentzian for helium's numbers;
  2. collisions as loss: b at LU16's three pressures and after LU16's straight line, against rv4_lu16.json;
  3. weak collisions: the kernel formula of rv4_lu16.py against the grid, for a Lorentzian kernel; the same
     physical choice with a Gaussian kernel (a choice the first run did not make);
  4. LU16's excess width taken as inhomogeneous (a Gaussian) instead of homogeneous;
  5. the collision shares from the three measured broadenings, with the uncertainty propagated;
  6. the 3D arithmetic of rv4_3d_table.py, redone from reviews/RV3/rv3_inputs_blind.json.

Usage:  python reviews/RV4/rv4_recheck.py        (about 1 minute)
Output: rv4_recheck_output.txt, rv4_recheck.json
"""
import json
import math
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent

# ----------------------------------------------------------------------------- inputs (sources: rv4_lu16.py header)
H_PLANCK = 6.62607015e-34
C_LIGHT = 299792458.0
M_HE4 = 4.002603254 * 1.66053906660e-27
NU_LU16 = 510059755.352e6                                   # Hz
DELTA = H_PLANCK * NU_LU16**2 / (2 * M_HE4 * C_LIGHT**2) / 1e6   # MHz
GA_RAD = 1e3 / (2 * math.pi * 98.0)                         # MHz, 2 3P0 (98 ns)
GB_RAD = 11.26                                              # MHz, 3 3D1
BETA = 5.0 / 9.0
PRESS = np.array([0.100, 0.150, 0.200])                     # Torr
BROAD, W0 = 48.2, 18.5                                      # MHz/Torr and MHz (LU16, owner's reading)

lines = []


def out(s=""):
    lines.append(s)
    print(s, flush=True)


# ----------------------------------------------------------------------------- the grid solver
class Grid:
    def __init__(self, delta, n=1 << 16, per_delta=4):
        self.delta = delta
        self.h = delta / per_delta
        self.n = n
        self.y = (np.arange(n) - n // 2) * self.h
        self.per_delta = per_delta
        # return kernel: y changes by -2 delta u, p(u) = (3/8)(1 + u^2), |u| <= 1  (trapezoid on the grid)
        k = np.arange(-2 * per_delta, 2 * per_delta + 1)
        u = k / (2.0 * per_delta)
        w = 0.375 * (1 + u * u)
        w[0] *= 0.5; w[-1] *= 0.5
        w /= w.sum()
        ker = np.zeros(n)
        ker[(k + n // 2) % n] = w
        self.ret_hat = np.fft.fft(np.fft.ifftshift(ker))

    def lor(self, centre, g):
        """Normalized Lorentzian of half-width g centred at `centre`, on the grid."""
        return (g / math.pi) / (g * g + (self.y - centre) ** 2)

    def kernel_hat(self, kind, w):
        """Fourier transform of a normalized collision kernel of half-width at half-maximum w."""
        if kind == "lorentz":
            ker = (w / math.pi) / (w * w + self.y**2)
        elif kind == "gauss":
            s = w / math.sqrt(2 * math.log(2))
            ker = np.exp(-self.y**2 / (2 * s * s))
        else:
            raise ValueError(kind)
        ker = ker / ker.sum()
        return np.fft.fft(np.fft.ifftshift(ker))

    def signal(self, D, Ga, Gb, gab, beta_gb, weak_a=0.0, weak_b=0.0, ka_hat=None, kb_hat=None, Gret=None,
               parts=False):
        """Dip signal at detuning D (positive = less fluorescence), per unit pump and probe rate.
        Ga, Gb: total rates out of the velocity class of a and of b (radiative + all collisions);
        weak_a, weak_b: the part of those rates that only moves the atom by the kernel (ka_hat, kb_hat);
        beta_gb: rate at which b-atoms decay to a;  Gret: if given, the return to a is fed by a separate
        population that decays at Gret (b-atoms taken from the laser-coupled state without change of
        velocity still return); otherwise by the b population itself."""
        d = self.delta
        s_a = -self.lor(D - d, gab)                 # hole burnt by beam 1
        s_b = +self.lor(D + d, gab)                 # the same atoms, in b, two recoils faster
        sb_hat = np.fft.fft(s_b)
        nb_hat = sb_hat / (Gb - (weak_b * kb_hat if weak_b else 0.0))
        nret_hat = nb_hat if Gret is None else sb_hat / Gret
        den_a = Ga - (weak_a * ka_hat if weak_a else 0.0)
        hole = np.fft.ifft(np.fft.fft(s_a) / den_a).real
        back = np.fft.ifft(beta_gb * self.ret_hat * nret_hat / den_a).real
        nb = np.fft.ifft(nb_hat).real
        pa = self.lor(-(D - d), gab)                # beam 2 absorbed by a-atoms
        pb = self.lor(-(D + d), gab)                # beam 2 stimulating b-atoms
        s_hole = -self.h * np.dot(pa, hole)
        s_back = -self.h * np.dot(pa, back)
        s_peak = +self.h * np.dot(pb, nb)
        if parts:
            return s_hole, s_peak, s_back
        return s_hole + s_peak + s_back


def lorentz_fit(D, S):
    """Least-squares fit of A g^2 / ((D - c)^2 + g^2) + off.  Returns (centre, FWHM).  Variable projection:
    (A, off) are linear; (c, g) by Gauss-Newton with a numerical Jacobian."""
    D = np.asarray(D, float); S = np.asarray(S, float)

    def resid(p):
        c, g = p
        f = g * g / ((D - c) ** 2 + g * g)
        A = np.vstack([f, np.ones_like(f)]).T
        coef, *_ = np.linalg.lstsq(A, S, rcond=None)
        return A @ coef - S

    w = S - S.min()
    c = float(np.sum(D * w) / np.sum(w))
    half = w.max() / 2
    above = D[w > half]
    g = max(0.5 * (above.max() - above.min()), 0.5 * (D[1] - D[0]))
    p = np.array([c, g])
    for _ in range(200):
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


def line3(v):
    slope, icpt = np.polyfit(PRESS, np.asarray(v, float), 1)
    return float(icpt), float(slope)


D_FIT = np.linspace(-60.0, 60.0, 25)


def fitted_b(grid, **kw):
    S = np.array([grid.signal(float(D), **kw) for D in D_FIT])
    c, w = lorentz_fit(D_FIT, S)
    return c / grid.delta, w


def main():
    res = {}
    first = json.loads((HERE / "rv4_lu16.json").read_text())
    out("RV4 second run: independent re-check by rate equations on a velocity grid (estimates)")
    out("=" * 100)
    out(f"recoil frequency {1e3 * DELTA:.3f} kHz; radiative rates/2pi {GA_RAD:.4f} (2 3P0) and {GB_RAD:.2f} MHz (3 3D1); beta = 5/9")

    # ---------------------------------------------------------------- 1. no collisions
    out("")
    out("1. No collisions")
    # (a) the three parts separately (hole, peak, returned atoms), on a test line with a large recoil:
    #     area and mean position of each part, by numerical integration over D
    gab_r, d_r = 0.05, 2.0
    gr = Grid(d_r, n=1 << 17, per_delta=64)
    Ga, Gb, bg = 0.7, 2.9, 0.45 * 2.9          # arbitrary test rates; beta gb_rad = 1.305
    Dw = np.linspace(-d_r - 6.0, d_r + 6.0, 5601)
    P3 = np.array([gr.signal(float(D), Ga, Gb, gab_r, bg, parts=True) for D in Dw])
    area = [float(np.trapezoid(P3[:, i], Dw)) for i in range(3)]
    mean = [float(np.trapezoid(Dw * P3[:, i], Dw) / area[i]) for i in range(3)]
    var_back = float(np.trapezoid((Dw - mean[2]) ** 2 * P3[:, 2], Dw) / area[2])
    r_peak, r_back = area[1] / area[0], area[2] / area[0]
    out(f"   (a) test line with a large recoil (delta = {d_r}, gamma_ab = {gab_r}, Gamma_a = {Ga}, Gamma_b = {Gb}, beta gamma_b = {bg:.3f});")
    out("       the three parts of the grid signal integrated over the detuning:")
    out(f"       hole in a:       area 1 (reference),   mean position {mean[0] / d_r:+.4f} delta   (rate picture: +1)")
    out(f"       peak in b:       area {r_peak:+.4f} (Ga/Gb = {Ga / Gb:.4f}),   mean position {mean[1] / d_r:+.4f} delta   (-1)")
    out(f"       returned atoms:  area {r_back:+.4f} (-beta gb/Gb = {-bg / Gb:.4f}),   mean position {mean[2] / d_r:+.4f} delta   (0),")
    out(f"                        variance {var_back / d_r**2:.3f} delta^2 beyond the Lorentzian wings (<u^2> = 2/5 would give 0.400 plus the wings)")
    cog = (area[0] * mean[0] + area[1] * mean[1] + area[2] * mean[2]) / sum(area) / d_r
    form_t = (Gb - Ga) / (Ga + Gb - bg)
    out(f"       centre of gravity of the whole line: {cog:+.4f} delta;  first run's formula (Gb - Ga)/(Ga + Gb - beta gb): {form_t:+.4f}")
    res["resolved"] = {"peak_over_hole": r_peak, "Ga_over_Gb": Ga / Gb, "back_over_hole": r_back, "minus_beta_gb_over_Gb": -bg / Gb,
                       "mean_positions_over_delta": [m / d_r for m in mean], "cog": cog, "formula": form_t}
    # (b) helium, radiative rates only
    g = Grid(DELTA)
    gab0 = 0.5 * (GA_RAD + GB_RAD)
    b_fit, w_fit = fitted_b(g, Ga=GA_RAD, Gb=GB_RAD, gab=gab0, beta_gb=BETA * GB_RAD)
    form = (GB_RAD - GA_RAD) / (GA_RAD + GB_RAD - BETA * GB_RAD)
    out(f"   (b) helium, radiative rates only: one Lorentzian fitted to the grid signal: centre {b_fit:+.4f} delta, FWHM {w_fit:.3f} MHz")
    out(f"       first run's formula (Gb - Ga)/(Ga + Gb - beta gb) = {form:+.4f};  natural width {2 * gab0:.3f} MHz")
    res["radiative"] = {"b_fit": b_fit, "fwhm": w_fit, "formula": form}
    # (c) the limits asked for by the task
    b_h, _ = fitted_b(g, Ga=GA_RAD, Gb=400.0, gab=gab0, beta_gb=0.0)
    b_s, _ = fitted_b(g, Ga=3.0, Gb=3.0, gab=gab0, beta_gb=0.0)
    g0 = Grid(1e-9, n=1 << 16, per_delta=4); g0.h = g.h; g0.y = g.y        # no recoil: delta -> 0 on the same grid
    g0.ret_hat = np.ones(g.n)
    S0 = np.array([g0.signal(float(D), GA_RAD, GB_RAD, gab0, BETA * GB_RAD) for D in D_FIT])
    asym = float(np.max(np.abs(S0 - S0[::-1])) / np.max(np.abs(S0)))
    out(f"   (c) limits: lower-level hole alone (Gb = 400 MHz, no return): {b_h:+.4f} delta (+1 expected, formula {(400 - GA_RAD) / (400 + GA_RAD):+.4f});")
    out(f"       symmetric doublet (Ga = Gb, no return): {b_s:+.5f} delta;  no recoil: line symmetric to {asym:.1e} of its height")
    res["limits"] = {"hole_alone": b_h, "symmetric": b_s, "no_recoil_asymmetry": asym}

    # ---------------------------------------------------------------- 2. collisions as loss
    out("")
    out("2. Collisions as loss, LU16's three pressures and straight line (grid) against the first run (formula)")
    out("    eta = share of the lower level in the broadening taken as loss")
    rows = {}
    for eta in (0.0, 0.3, 0.39004149, 0.5, 1.0):
        bs = []
        for P in PRESS:
            Ga = GA_RAD + eta * BROAD * P
            Gb = GB_RAD + (1 - eta) * BROAD * P
            gab = 0.5 * (W0 + BROAD * P)
            bs.append(fitted_b(g, Ga=Ga, Gb=Gb, gab=gab, beta_gb=BETA * GB_RAD)[0])
        b0, slope = line3(bs)
        key = f"{eta:.2f},0.00"
        ref = first["strong_grid"].get(key, {}).get("b0")
        if abs(eta - 0.39004149) < 1e-6:
            ref = first["choices"]["loss; lower-level share from the three measured broadenings (central)"]
        rows[f"{eta:.4f}"] = {"b": bs, "b0": b0, "first_run_b0": ref}
        out(f"    eta = {eta:.2f}: b/delta = {bs[0]:+.4f} {bs[1]:+.4f} {bs[2]:+.4f};  LU16's line: b0 = {b0:+.4f} delta = {1e3 * DELTA * b0:6.1f} kHz"
            f"   (first run {ref:+.4f}, difference {1e3 * DELTA * (b0 - ref):+.2f} kHz)")
    res["loss"] = rows
    out("    rates of the two levels given separately (the width stays LU16's measured one):")
    extra = {}
    na = first.get("nonadditive_over_delta", {})
    cases = [("c_a = 25.0, c_b = 35.6 (each line's broadening given to its more sensitive level)", 25.0, 35.6, GB_RAD,
              "loss; rates not additive: c_a = 25.0 (1083 nm line), c_b = 35.6 (2 3S-3 3D line)"),
             ("c_a = 25.0, c_b = 48.2", 25.0, 48.2, GB_RAD, "loss; rates not additive: c_a = 25.0, c_b = 48.2 (LU16's own line)"),
             ("c_a = 24.4 (calculated total scattering), c_b = 35.6", 24.4, 35.6, GB_RAD,
              "loss; rates not additive: c_a = 24.4 (calculated total), c_b = 35.6"),
             ("central rates 18.8, 29.4, upper level 13.15 ns (12.10 MHz; the level diagram of arXiv:1504.04968v1)", 0.39004149 * BROAD,
              (1 - 0.39004149) * BROAD, 1e3 / (2 * math.pi * 13.15), None)]
    for label, ca, cb, gbr, key in cases:
        bs = [fitted_b(g, Ga=GA_RAD + ca * P, Gb=gbr + cb * P, gab=0.5 * (W0 + BROAD * P), beta_gb=BETA * gbr)[0] for P in PRESS]
        b0 = line3(bs)[0]
        ref = na.get(key) if key else None
        extra[label] = {"b0": b0, "first_run_b0": ref}
        out(f"    {label}: b0 = {b0:+.4f} delta = {1e3 * DELTA * b0:6.1f} kHz"
            + (f"   (rv4_lu16.py, formula: {ref:+.4f})" if ref is not None else ""))
    res["loss_separate_rates"] = extra

    # ---------------------------------------------------------------- 3. weak collisions
    out("")
    out("3. Weak collisions.  First run's kernel rows recomputed on the grid with its own calibrated rates")
    out("   (Lorentzian kernel), then the same rows with a Gaussian kernel of the same half-width and the same rates")
    out("    c_a  strong  s_b   w  |  first run b0/delta | grid, Lorentzian kernel | grid, Gaussian kernel | Gaussian - Lorentzian (kHz)")
    kern = []
    worst_l = 0.0
    sel = [r for r in first["kernel_scan"] if r["w"] in (20.0, 85.0)]
    for r in sel:
        ca, cb, sa, sb, w, wx = r["ca"], r["cb"], r["sa"], r["sb"], r["w"], r["w_extra"]
        vals = {}
        for kind in ("lorentz", "gauss"):
            k_hat = g.kernel_hat(kind, w)
            bs = []
            for P in PRESS:
                Ga, Gb = GA_RAD + ca * P, GB_RAD + cb * P
                gab = 0.5 * (GA_RAD + GB_RAD + wx) + 0.5 * (ca + cb) * P
                bs.append(fitted_b(g, Ga=Ga, Gb=Gb, gab=gab, beta_gb=BETA * GB_RAD, weak_a=(1 - sa) * ca * P,
                                   weak_b=(1 - sb) * cb * P, ka_hat=k_hat, kb_hat=k_hat)[0])
            vals[kind] = line3(bs)[0]
        worst_l = max(worst_l, abs(vals["lorentz"] - r["b0"]))
        kern.append({"ca": ca, "strong_a": r["strong_a"], "sb": sb, "w": w, "first": r["b0"], "lorentz": vals["lorentz"], "gauss": vals["gauss"]})
        out(f"   {ca:5.1f} {r['strong_a']:6.1f} {sb:5.2f} {w:4.0f} |      {r['b0']:+.4f}        |      {vals['lorentz']:+.4f}          |"
            f"      {vals['gauss']:+.4f}        |   {1e3 * DELTA * (vals['gauss'] - vals['lorentz']):+6.1f}")
    dg = [1e3 * DELTA * (k["gauss"] - k["lorentz"]) for k in kern]
    out(f"   largest |grid - first run| for the Lorentzian kernel: {1e3 * DELTA * worst_l:.2f} kHz")
    out(f"   Gaussian instead of Lorentzian kernel at the same rates: {min(dg):+.1f} to {max(dg):+.1f} kHz")
    out("   (the rates were calibrated for the Lorentzian kernel; the Gaussian rows are a sensitivity, not a re-calibrated model)")
    res["kernel"] = {"rows": kern, "worst_lorentz_kHz": 1e3 * DELTA * worst_l, "gauss_minus_lorentz_kHz": [min(dg), max(dg)]}

    # ---------------------------------------------------------------- 4. inhomogeneous excess width
    out("")
    out("4. LU16's width at zero pressure beyond the natural width (5.6 MHz) taken as inhomogeneous (a Gaussian")
    out("   convolved with the line, as a small crossing angle of the beams would give) instead of homogeneous")
    eta = 0.39004149
    bs_h, bs_i, ws_i = [], [], []
    Dw = np.linspace(-200.0, 200.0, 801)
    for P in PRESS:
        Ga = GA_RAD + eta * BROAD * P
        Gb = GB_RAD + (1 - eta) * BROAD * P
        gab_nat = 0.5 * (GA_RAD + GB_RAD + BROAD * P)
        S = np.array([g.signal(float(D), Ga, Gb, gab_nat, BETA * GB_RAD) for D in Dw])
        # Gaussian whose convolution with the zero-pressure natural line has FWHM 18.5 MHz (Voigt width formula
        # fL/2 + sqrt(fL^2/4 + fG^2), fL = 12.88): fG = sqrt((18.5 - fL/2)^2 - fL^2/4)
        fL = GA_RAD + GB_RAD
        fG = math.sqrt((W0 - fL / 2) ** 2 - fL * fL / 4)
        sg = fG / (2 * math.sqrt(2 * math.log(2)))
        ker = np.exp(-(Dw[:, None] - Dw[None, :]) ** 2 / (2 * sg * sg))
        ker /= ker.sum(axis=1, keepdims=True)
        Sc = ker @ S
        m = np.abs(Dw) <= 60.0 + 1e-9
        c, w = lorentz_fit(Dw[m][::10], Sc[m][::10])
        bs_i.append(c / DELTA); ws_i.append(w)
        bs_h.append(fitted_b(g, Ga=Ga, Gb=Gb, gab=0.5 * (W0 + BROAD * P), beta_gb=BETA * GB_RAD)[0])
    b0_h, b0_i = line3(bs_h)[0], line3(bs_i)[0]
    out(f"   Gaussian FWHM {fG:.2f} MHz; fitted FWHM at the three pressures {ws_i[0]:.2f}, {ws_i[1]:.2f}, {ws_i[2]:.2f} MHz")
    out(f"   b0 homogeneous: {b0_h:+.4f} delta;  inhomogeneous: {b0_i:+.4f} delta;  difference {1e3 * DELTA * (b0_i - b0_h):+.2f} kHz")
    res["inhomogeneous"] = {"b0_hom": b0_h, "b0_inhom": b0_i, "gauss_fwhm": fG, "fwhm": ws_i}

    # ---------------------------------------------------------------- 5. shares from three broadenings
    out("")
    out("5. One collision rate per level from three measured broadenings (MHz/Torr, FWHM)")
    B1, u1 = 25.0, 0.2        # 2 3S - 2 3P   (arXiv:physics/0401074v1)
    B2, u2 = 35.6, 1.7        # 2 3S - 3 3D   (DO97)
    B3, u3 = 48.2, 4.8        # 2 3P - 3 3D   (LU16)
    rng = np.random.default_rng(20261215)
    smp = rng.normal([B1, B2, B3], [u1, u2, u3], size=(400000, 3))
    cP = 0.5 * (smp[:, 0] + smp[:, 2] - smp[:, 1])
    cD = 0.5 * (smp[:, 1] + smp[:, 2] - smp[:, 0])
    cS = 0.5 * (smp[:, 0] + smp[:, 1] - smp[:, 2])
    eta_s = cP / smp[:, 2]
    out(f"   2 3P: {cP.mean():.1f} +- {cP.std():.1f};  3 3D: {cD.mean():.1f} +- {cD.std():.1f};  2 3S: {cS.mean():.1f} +- {cS.std():.1f};"
        f"  share of 2 3P in LU16's line: {eta_s.mean():.3f} +- {eta_s.std():.3f}  (Monte Carlo over the three uncertainties)")
    out(f"   first run: 18.8, 29.4, 6.2 (each +- 2.5), share 0.39 +- 0.02")
    out("   The share is better known than either rate because LU16's own broadening enters both; it rests on the")
    out("   assumption that a broadening is the sum of one rate per level, which neglects the interference of the")
    out("   two levels' scattering amplitudes.")
    res["shares"] = {"cP": [float(cP.mean()), float(cP.std())], "cD": [float(cD.mean()), float(cD.std())],
                     "cS": [float(cS.mean()), float(cS.std())], "eta": [float(eta_s.mean()), float(eta_s.std())]}

    # ---------------------------------------------------------------- 6. the 3D arithmetic
    out("")
    out("6. The 3D arithmetic redone from reviews/RV3/rv3_inputs_blind.json (MHz)")
    inp = json.loads((ROOT / "reviews" / "RV3" / "rv3_inputs_blind.json").read_text())["inputs"]
    from decimal import Decimal as Dc

    def v(k):
        return Dc(inp[k]["value"])

    def u(k):
        e = inp[k]
        return float(e["u"]) if e.get("u") is not None else math.hypot(float(e["u_stat"]), float(e["u_sys"]))

    EI, nuSP, nuLU, nuDO = v("C25_EI_2_3S1_exp"), v("H24_nu_2_3S1_2_3P0"), v("LU16_nu_2_3P0_3_3D1"), v("DO97_nu_2_3S1_3_3D1")
    nuHU, nuRE = v("HU18_nu_2_1S0_3_1D2"), v("RE18_nu_2_3S1_2_1S0")
    T3, T1, Tint = v("Y20_EI_3_3D1_theory"), v("Y20_EI_3_1D2_theory"), v("Y20_interval_3_1D2_3_3D1_theory")
    x_lu = float(EI - nuSP - nuLU - T3); u_lu = math.hypot(u("H24_nu_2_3S1_2_3P0"), u("LU16_nu_2_3P0_3_3D1"))
    x_do = float(EI - nuDO - T3); u_do = u("DO97_nu_2_3S1_3_3D1")
    x_hu = float(EI - nuRE - nuHU - T1); u_hu = math.hypot(u("RE18_nu_2_3S1_2_1S0"), u("HU18_nu_2_1S0_3_1D2"))
    interval_exp = float(nuHU + nuRE - nuSP - nuLU)
    u_int = math.sqrt(u("HU18_nu_2_1S0_3_1D2") ** 2 + u("RE18_nu_2_3S1_2_1S0") ** 2 + u("H24_nu_2_3S1_2_3P0") ** 2 + u("LU16_nu_2_3P0_3_3D1") ** 2)
    conflict = float(Tint) - interval_exp
    out(f"   as published: x(LU16+H24) = {x_lu:+.4f}({u_lu:.4f}), x(DO97) = {x_do:+.4f}({u_do:.4f}), x(HU18+RE18) = {x_hu:+.4f}({u_hu:.4f})")
    out(f"   3 1D2 - 3 3D1 interval: experiment {interval_exp:.3f}({u_int:.3f}), theory {float(Tint):.3f}; theory - experiment = {conflict:+.4f}")
    u_anchor = u("C25_EI_2_3S1_exp"); u_th = u("Y20_EI_3_3D1_theory")

    def common(b, ub=0.0):
        xs = [x_lu + b, x_do, x_hu]
        us = [math.hypot(u_lu, ub), u_do, u_hu]
        w = [1 / s**2 for s in us]
        m = sum(wi * xi for wi, xi in zip(w, xs)) / sum(w)
        um = 1 / math.sqrt(sum(w))
        chi2 = sum(wi * (xi - m) ** 2 for wi, xi in zip(w, xs))
        return m, um, chi2, xs[0], us[0], w[2] / sum(w)

    tab = {}
    out("   b (kHz)        | interval th-exp | x(LU16)        | common x        chi2(2) | sigma from 0 / +0.100 / +0.118 (theory 0.023 and anchor 0.006 included)")
    for label, b, ub in (("0", 0.0, 0.0), ("144 (delta)", DELTA, 0.0), ("120", 0.120, 0.0), ("150", 0.150, 0.0),
                         ("175", 0.175, 0.0), ("200", 0.200, 0.0), ("210", 0.210, 0.0), ("175 +- 20", 0.175, 0.020),
                         ("175 +- 30", 0.175, 0.030)):
        m, um, chi2, xl, ul, wh = common(b, ub)
        ut = math.sqrt(um**2 + u_th**2 + u_anchor**2)
        sig = [(m - t) / ut for t in (0.0, 0.100, 0.118)]
        tab[label] = {"interval": conflict - b, "u_interval": math.hypot(u_int, ub), "x_lu16": xl, "u_x_lu16": ul,
                      "x": m, "u_x": um, "chi2": chi2, "sigma": sig, "weight_hu18": wh}
        out(f"   {label:14s} | {conflict - b:+.3f}({math.hypot(u_int, ub):.3f})   | {xl:+.3f}({ul:.3f})  | {m:+.4f}({um:.4f})  {chi2:6.2f} |"
            f"  {sig[0]:+.1f} / {sig[1]:+.1f} / {sig[2]:+.1f}")
    res["table3d"] = tab
    res["x_published"] = {"lu16": [x_lu, u_lu], "do97": [x_do, u_do], "hu18": [x_hu, u_hu], "conflict": [conflict, u_int]}
    # the same two rows in the first run's table (same inputs; agreement checks the arithmetic of both)
    ref = json.loads((HERE / "rv4_3d_table.json").read_text())["rows"]
    worst = 0.0
    for mine, theirs in (("0", "none (as published)"), ("144 (delta)", "one recoil, delta")):
        worst = max(worst, abs(tab[mine]["x"] - ref[theirs]["x_common"]), abs(tab[mine]["chi2"] - ref[theirs]["chi2"]) / 100,
                    abs(tab[mine]["interval"] - ref[theirs]["interval_th_minus_exp"]))
    out(f"   against rv4_3d_table.json, rows b = 0 and b = delta (common x, chi2/100, interval): largest difference {worst:.1e}")
    res["table3d_vs_first_run"] = worst
    # without HU18
    for label, b, ub in (("175 +- 20", 0.175, 0.020),):
        xs = [x_lu + b, x_do]; us = [math.hypot(u_lu, ub), u_do]
        w = [1 / s**2 for s in us]
        m = sum(wi * xi for wi, xi in zip(w, xs)) / sum(w); um = 1 / math.sqrt(sum(w))
        chi2 = sum(wi * (xi - m) ** 2 for wi, xi in zip(w, xs))
        out(f"   without HU18 (b = {label}): x = {m:+.4f}({um:.4f}), chi2 = {chi2:.2f} for 1 dof")
        res["without_hu18"] = {"x": m, "u": um, "chi2": chi2}
    # what the data ask of b, without any line-shape model
    b_closure = float(nuSP + nuLU - nuDO)
    out(f"   theory-free closure (LU16 + H24) - DO97 = {b_closure:+.4f}({math.hypot(u_lu, u_do):.4f}): the data alone ask b = {1e3 * b_closure:.0f} +- {1e3 * math.hypot(u_lu, u_do):.0f} kHz")
    out(f"   interval against theory: b = {1e3 * conflict:.0f} +- {1e3 * u_int:.0f} (exp) +- 23 (Y20) kHz")
    res["b_asked"] = {"closure": [b_closure, math.hypot(u_lu, u_do)], "interval": [conflict, u_int]}

    (HERE / "rv4_recheck.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "rv4_recheck_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
