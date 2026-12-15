#!/usr/bin/env python3
"""RV4 item 2: b, the offset of LU16's own procedure from the true frequency nu0 of 2 3P0 - 3 3D1.

LU16's procedure (reviews/RV4/LU16_reading.md): intermodulated fluorescence in cells at 100, 150
and 200 mTorr; each spectrum fitted with one Lorentzian; the centre extrapolated to zero light
power at each pressure; then a straight line to zero pressure.  No recoil correction.

The line shape comes from rv4_perturbative.py (exact fourth order: three Lorentzians) and, at finite
power, from the density-matrix solver (rv4_gobe.py, tables of rv4_saturation.py).

Sections
  0. inputs and their sources
  1. collisions as loss (strong collisions): b at each pressure and after LU16's extrapolation,
     over the share of the loss between the two levels and the part of the broadening that is
     pure dephasing
  2. one Lorentzian fitted to the three-Lorentzian line: centre against centre of gravity, fit window
  3. weak (velocity-changing) collisions that leave the atom near its velocity class: a kernel
     model, calibrated to LU16's broadening and bounded by LU16's zero-pressure width
  4. finite light power: beam-averaged signal from the density-matrix tables, LU16's zero-power
     extrapolation, effect on b
  5. what the model says about LU16's measured pressure shift
  6. b and its uncertainty

Units: MHz for frequencies and rates (rates divided by 2 pi); kHz where written.
Every number is an ESTIMATE; u is the spread over the model choices listed in section 6.

Usage:  python reviews/RV4/rv4_lu16.py
Output: rv4_lu16_output.txt, rv4_lu16.json
"""
import itertools
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rv4_gobe import lorentz_fit  # noqa: E402

# ----------------------------------------------------------------------------- 0. inputs
H_PLANCK = 6.62607015e-34          # J s (exact, SI)
C_LIGHT = 299792458.0              # m/s (exact, SI)
U_AMU = 1.66053906660e-27          # kg, CODATA 2018
M_HE4 = 4.002603254 * U_AMU        # kg, atomic mass of 4He (AME2020, as in rv3_recoil.py)
NU_LU16 = 510059755.352            # MHz, LU16 (abstract; reviews/RV3/rv3_inputs_blind.json)
DELTA = H_PLANCK * (NU_LU16 * 1e6) ** 2 / (2 * M_HE4 * C_LIGHT**2) / 1e6      # MHz
TAU_A_NS = 98.0                    # ns, 2 3P lifetime: arXiv:2411.09958v1, section on the method ("natural lifetime of 98 ns")
GA_RAD = 1e3 / (2 * math.pi * TAU_A_NS)                                       # MHz
GB_RAD = 11.26                     # MHz, natural width of 3 3D1: arXiv:2103.14365v4 ("11.26 MHz calculated theoretically");
GB_RAD_ALT = 11.35                 #      the same paper quotes a measured 11.35(6) MHz
BETA = 5.0 / 9.0                   # branching 3 3D1 -> 2 3P0, exact LS algebra (rv4_checks.py)
# LU16, from reviews/RV4/LU16_reading.md (one transcription by the owner)
PRESSURES = np.array([0.100, 0.150, 0.200])      # Torr
BROAD, U_BROAD = 48.2, 4.8         # MHz/Torr, pressure broadening of the fitted FWHM
W0, U_W0 = 18.5, 0.8               # MHz, FWHM at zero power and zero pressure
PSHIFT, U_PSHIFT = 633.0, 173.0    # kHz/Torr, pressure shift of the fitted centre (sign not given in the reading)
P_EXAMPLE_MW = 11.0                # mW, total laser power of LU16's example spectrum (200 mTorr)
BEAM_DIAMETER_MM = 3.5             # mm, "beam diameter (1/e)" of the precursor arXiv:1504.04968v1 (LU16's own is not in the reading)
D_FIT = np.linspace(-60.0, 60.0, 25)             # MHz, fit window used for one-Lorentzian fits

lines = []


def out(s=""):
    lines.append(s)
    print(s, flush=True)


def lor(x, g):
    return g / (g * g + x * x)


def line_fit3(y):
    """Unweighted straight line through the three pressures: (intercept at P = 0, slope per Torr)."""
    slope, icpt = np.polyfit(PRESSURES, np.asarray(y, float), 1)
    return float(icpt), float(slope)


# ----------------------------------------------------------------------------- 1. strong collisions
def b_formula(Ga, Gb, gb_rad=GB_RAD, beta=BETA):
    """Centre of gravity of the fourth-order line in units of delta (rv4_perturbative.py)."""
    return (Gb - Ga) / (Ga + Gb - beta * gb_rad)


def strong_model(eta, phi, broad=BROAD, gb_rad=GB_RAD, beta=BETA, ga_rad=GA_RAD):
    """Collisions remove atoms from the velocity class.  The total loss rate of the two levels is
    (1 - phi) * broad * P (the rest of the broadening is pure dephasing); a fraction eta of it is in
    the lower level.  Returns b/delta at the three pressures, and intercept and slope of the line."""
    loss = (1 - phi) * broad * PRESSURES
    Ga = ga_rad + eta * loss
    Gb = gb_rad + (1 - eta) * loss
    b = b_formula(Ga, Gb, gb_rad, beta)
    icpt, slope = line_fit3(b)
    return b, icpt, slope


def three_line(D, Ga, Gb, gab, delta=None, gb_rad=GB_RAD, beta=BETA):
    """Fourth-order line (rv4_perturbative.py), u-distribution {-1: 1/5, 0: 3/5, +1: 1/5}; overall sign and
    size dropped (positive = the dip)."""
    d = DELTA if delta is None else delta
    ret = 0.6 * lor(D, gab) + 0.2 * (lor(D + d, gab) + lor(D - d, gab))
    return lor(D - d, gab) / Ga + lor(D + d, gab) / Gb - beta * gb_rad / (Ga * Gb) * ret


# ----------------------------------------------------------------------------- 3. weak collisions (kernel model)
def kernel_line(D, P, ctot, eta, sa, sb, wa, wb, w_extra=0.0, jmax=60):
    """Fourth-order line when a fraction (1 - s_i) of the collisions of level i only moves the atom in
    velocity, by a Lorentzian kernel of half-width w_i (in Doppler shift k v / 2 pi, MHz); the fraction
    s_i removes it for good (J-changing, large-angle).  Every collision interrupts the optical phase:
    gamma_ab = natural + extra + (c_a + c_b) P / 2.  After j weak collisions the atom contributes a
    Lorentzian of half-width gamma_ab + j w / 2 in the detuning (derivation in REPORT.md section 2.3)."""
    ca, cb = eta * ctot, (1 - eta) * ctot
    Ga, Gb = GA_RAD + ca * P, GB_RAD + cb * P
    xa, xb = (1 - sa) * ca * P / Ga, (1 - sb) * cb * P / Gb
    gab = (GA_RAD + GB_RAD + w_extra) / 2 + (ca + cb) * P / 2
    ja = np.arange(jmax + 1)
    wa_j, wb_j = xa**ja, xb**ja
    hole = sum(wa_j[j] * lor(D - DELTA, gab + j * wa / 2) for j in range(jmax + 1) if wa_j[j] > 1e-9)
    peak = sum(wb_j[j] * lor(D + DELTA, gab + j * wb / 2) for j in range(jmax + 1) if wb_j[j] > 1e-9)
    ret = 0.0
    for j1 in range(jmax + 1):
        if wa_j[j1] <= 1e-9:
            break
        for j2 in range(jmax + 1):
            if wa_j[j1] * wb_j[j2] <= 1e-9:
                break
            ret = ret + wa_j[j1] * wb_j[j2] * lor(D, gab + (j1 * wa + j2 * wb) / 2)
    return hole / Ga + peak / Gb - BETA * GB_RAD / (Ga * Gb) * ret


def kernel_procedure(ctot, eta, sa, sb, wa, wb, w_extra=0.0):
    """LU16's procedure on the kernel model: fitted centres and widths at the three pressures,
    straight lines to zero pressure."""
    cs, ws = [], []
    for P in PRESSURES:
        c, w, a, o = lorentz_fit(D_FIT, kernel_line(D_FIT, P, ctot, eta, sa, sb, wa, wb, w_extra))
        cs.append(c / DELTA); ws.append(w)
    b0, bslope = line_fit3(cs)
    w0, wslope = line_fit3(ws)
    return {"b": cs, "b0": b0, "b_slope": bslope, "fwhm": ws, "w0": w0, "w_slope": wslope}


def bisect(f, lo, hi, target, n=40):
    flo = f(lo) - target
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        fm = f(mid) - target
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return 0.5 * (lo + hi)


def kernel_calibrated(eta, sa, sb, wa, wb, broad=BROAD):
    """Choose the total collision rate so that the fitted width grows by LU16's broadening, and the extra
    zero-pressure width (>= 0) so that the width extrapolates to LU16's 18.5 MHz where that is possible."""
    def cal(w_extra):
        ctot = bisect(lambda c: kernel_procedure(c, eta, sa, sb, wa, wb, w_extra)["w_slope"], 1.0, 200.0, broad)
        return ctot, kernel_procedure(ctot, eta, sa, sb, wa, wb, w_extra)

    ctot, r = cal(0.0)
    w_extra = 0.0
    if r["w0"] < W0:
        w_extra = bisect(lambda we: cal(we)[1]["w0"], 0.0, 12.0, W0, n=25)
        ctot, r = cal(w_extra)
    r.update({"ctot": ctot, "w_extra": w_extra})
    return r


# ----------------------------------------------------------------------------- 4. finite power
def rabi_g2_per_mw(beam_diameter_mm=BEAM_DIAMETER_MM):
    """g^2 = (Omega / 4 pi)^2 in MHz^2 at the beam centre per mW of TOTAL power (two equal beams), for the
    M = 0 -> M = 0 component driven by linear polarization: Omega^2 = 6 pi c^2 A I / (hbar omega^3) with
    A = beta * gamma_b the partial decay rate 3 3D1 -> 2 3P0, and I = P_beam / (pi r_e^2) for an intensity
    profile exp(-r^2 / r_e^2) with 2 r_e the quoted diameter."""
    hbar = H_PLANCK / (2 * math.pi)
    omega = 2 * math.pi * NU_LU16 * 1e6
    A = BETA * 2 * math.pi * GB_RAD * 1e6
    om2_per_I = 6 * math.pi * C_LIGHT**2 * A / (hbar * omega**3)          # (rad/s)^2 per W/m^2
    r_e = 0.5e-3 * beam_diameter_mm
    I_per_mw = 0.5e-3 / (math.pi * r_e**2)                                # W/m^2 at the centre per mW total
    return om2_per_I * I_per_mw / (4 * math.pi) ** 2 / 1e12               # MHz^2 per mW


def beam_average(table, g2_peak, n=240):
    """Signal of a Gaussian beam with peak g^2 = g2_peak: integral of S_loc(D; G) dG / G from 0 to the peak.
    S_loc / G^2 is interpolated linearly in ln G; below the table it is the constant fourth-order value."""
    g2 = np.array(table["g2"]); order = np.argsort(g2)
    g2 = g2[order]; sig = np.array(table["signal"])[order]               # (n_g, n_D)
    red = sig / g2[:, None] ** 2
    lg = np.log(g2)
    tail = 0.5 * red[0] * g2[0] ** 2                                      # integral of c G^2 dG/G from 0 to G_min
    if g2_peak <= g2[0]:
        return 0.5 * red[0] * g2_peak**2
    x = np.linspace(lg[0], math.log(g2_peak), n)
    vals = np.stack([np.interp(x, lg, red[:, j]) for j in range(red.shape[1])], axis=1) * np.exp(2 * x)[:, None]
    dx = x[1] - x[0]
    integ = dx * (vals.sum(axis=0) - 0.5 * (vals[0] + vals[-1]))
    return tail + integ


def local_signal(table, g2_val):
    g2 = np.array(table["g2"]); order = np.argsort(g2)
    g2 = g2[order]; red = np.array(table["signal"])[order] / g2[:, None] ** 2
    lg = np.log(g2)
    x = min(max(math.log(g2_val), lg[0]), lg[-1])
    return np.array([np.interp(x, lg, red[:, j]) for j in range(red.shape[1])]) * g2_val**2


def main():
    res = {}
    out("RV4 item 2: the offset b of LU16's procedure from nu0 (2 3P0 - 3 3D1), in units of the recoil frequency")
    out("=" * 108)
    out("0. Inputs")
    out(f"   recoil frequency delta = h nu^2 / (2 M c^2) = {1e3 * DELTA:.2f} kHz")
    out(f"   radiative rates / 2 pi: lower level 2 3P0 {GA_RAD:.4f} MHz ({TAU_A_NS:.0f} ns), upper level 3 3D1 {GB_RAD:.2f} MHz "
        f"({1e3 / (2 * math.pi * GB_RAD):.2f} ns); natural FWHM of the line {GA_RAD + GB_RAD:.2f} MHz")
    out(f"   (LU16 quotes 11.2 MHz as the natural width: that is the upper level alone; the lower level adds {GA_RAD:.2f} MHz)")
    out(f"   branching 3 3D1 -> 2 3P0: beta = 5/9;  LU16: pressures {', '.join(f'{1e3 * p:.0f}' for p in PRESSURES)} mTorr, "
        f"broadening {BROAD}({U_BROAD}) MHz/Torr, zero-pressure FWHM {W0}({U_W0}) MHz")
    res["delta_kHz"] = 1e3 * DELTA
    res["natural_fwhm_MHz"] = GA_RAD + GB_RAD

    # ---- 1
    out("")
    out("1. Collisions as loss from the velocity class (fourth order; b/delta = (Gb - Ga)/(Ga + Gb - beta gb))")
    b_rad = b_formula(GA_RAD, GB_RAD)
    out(f"   no collisions at all: b = {b_rad:.4f} delta = {1e3 * DELTA * b_rad:.1f} kHz")
    out("   eta = share of the loss in the lower level; phi = part of the broadening that is pure dephasing")
    out("    eta   phi |  b/delta at 100, 150, 200 mTorr | LU16's straight line: b0/delta   b0 (kHz) | recoil part of the 'pressure shift' (kHz/Torr)")
    grid = {}
    for phi in (0.0, 0.25, 0.5, 1.0):
        for eta in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0):
            b, icpt, slope = strong_model(eta, phi)
            grid[f"{eta:.2f},{phi:.2f}"] = {"b": list(map(float, b)), "b0": icpt, "slope": slope}
            out(f"   {eta:5.2f} {phi:5.2f} |  {b[0]:+.4f}  {b[1]:+.4f}  {b[2]:+.4f}  |   {icpt:+.4f}   {1e3 * DELTA * icpt:7.1f}   |  {1e3 * DELTA * slope:+8.1f}")
            if phi == 1.0:
                break
    res["strong_grid"] = grid
    # sensitivity to the other inputs, at eta = 0.3, phi = 0
    base = strong_model(0.3, 0.0)[1]
    sens = {
        "broadening +1 sigma (53.0 MHz/Torr)": strong_model(0.3, 0.0, broad=BROAD + U_BROAD)[1],
        "broadening -1 sigma (43.4 MHz/Torr)": strong_model(0.3, 0.0, broad=BROAD - U_BROAD)[1],
        "upper width 11.35 MHz (measured)": strong_model(0.3, 0.0, gb_rad=GB_RAD_ALT)[1],
        "lower lifetime 97 ns": strong_model(0.3, 0.0, ga_rad=1e3 / (2 * math.pi * 97.0))[1],
        "pressures all 5% higher": None,
    }
    out(f"   sensitivity at eta = 0.3, phi = 0 (b0 = {base:.4f} delta):")
    for k, v in sens.items():
        if v is not None:
            out(f"      {k}: b0 = {v:.4f} delta ({1e3 * DELTA * (v - base):+.1f} kHz)")
    out("      pressures all 5% higher or lower: no change of b0 beyond the broadening line above (only products c*P enter,")
    out("      and c is fitted to the same pressures)")
    res["sensitivity_eta0.3"] = {k: v for k, v in sens.items() if v is not None}

    # ---- 2
    out("")
    out("2. One Lorentzian fitted to the three-Lorentzian line (eta = 0.3, phi = 0, gamma_ab = measured half-width)")
    fits = {}
    for win, npt in ((40.0, 17), (60.0, 25), (100.0, 41), (200.0, 81)):
        row = []
        for P in PRESSURES:
            Ga = GA_RAD + 0.3 * BROAD * P; Gb = GB_RAD + 0.7 * BROAD * P; gab = (W0 + BROAD * P) / 2
            Dg = np.linspace(-win, win, npt)
            c, w, a, o = lorentz_fit(Dg, three_line(Dg, Ga, Gb, gab))
            row.append((c / DELTA, b_formula(Ga, Gb), w))
        fits[f"{win:.0f}"] = row
        out(f"   window +-{win:3.0f} MHz: fitted centre / centre of gravity - 1 = "
            + ", ".join(f"{r[0] / r[1] - 1:+.1e}" for r in row) + ";  fitted FWHM " + ", ".join(f"{r[2]:.3f}" for r in row) + " MHz")
    out("   => for collisions that act as loss, the fit window and the line width do not matter: every component has")
    out("      the same width, so the fitted centre is the centre of gravity (to (delta/width)^2).")
    res["fit_vs_cog"] = {k: [[float(x) for x in r] for r in v] for k, v in fits.items()}

    # ---- 3
    out("")
    out("3. Weak collisions: kernel model, calibrated to the broadening (48.2 MHz/Torr of the fitted FWHM)")
    out("   s = fraction of a level's collisions that remove the atom for good; w = half-width of the velocity kernel")
    out("   of the others, as a Doppler shift (MHz); eta = lower level's share of the total collision rate")
    out("    eta   s_a   s_b    w  | total rate (MHz/Torr)  extra width |  b/delta at the 3 pressures | b0/delta  b0 (kHz) | zero-pressure FWHM (LU16: 18.5(8))")
    kern = []
    for eta, sa, sb, w in itertools.product((0.15, 0.30, 0.50), (1.0, 0.6, 0.3), (1.0, 0.5), (20.0, 40.0, 80.0)):
        if sa == 1.0 and sb == 1.0 and w != 20.0:
            continue                                   # no weak collisions: w is irrelevant
        r = kernel_calibrated(eta, sa, sb, w, w)
        ok = r["w0"] <= W0 + 2 * U_W0
        r.update({"eta": eta, "sa": sa, "sb": sb, "w": w, "allowed": bool(ok)})
        kern.append(r)
        out(f"   {eta:5.2f} {sa:5.2f} {sb:5.2f} {w:5.0f} |      {r['ctot']:6.1f}          {r['w_extra']:5.2f}    |  "
            f"{r['b'][0]:+.3f} {r['b'][1]:+.3f} {r['b'][2]:+.3f}  |  {r['b0']:+.4f}  {1e3 * DELTA * r['b0']:7.1f} |  {r['w0']:6.2f}"
            + ("" if ok else "   EXCLUDED (too wide at zero pressure)"))
    res["kernel_scan"] = kern
    allowed = [r for r in kern if r["allowed"]]
    out(f"   allowed rows: {len(allowed)} of {len(kern)};  b0/delta from {min(r['b0'] for r in allowed):.3f} to {max(r['b0'] for r in allowed):.3f}")

    # ---- 4
    out("")
    out("4. Finite light power (density-matrix tables of rv4_saturation.py), LU16's zero-power extrapolation")
    satfile = HERE / "rv4_saturation.json"
    sat_summary = {}
    if not satfile.exists():
        out("   rv4_saturation.json not found: run rv4_saturation.py first.  Section skipped.")
    else:
        sat = json.loads(satfile.read_text())
        kap = sat["kappa"]; Dg = np.array(sat["D"])
        g2mw = rabi_g2_per_mw()
        out(f"   Rabi coupling at the beam centre: g^2 = {g2mw:.3f} MHz^2 per mW of total power (beam diameter {BEAM_DIAMETER_MM} mm at 1/e")
        out("   of the intensity, two equal beams, linear polarization); 'scale' multiplies it (beam size and profile are not known for LU16)")
        power_sets = {"3-11 mW": (3.0, 5.0, 7.0, 9.0, 11.0), "5.5-22 mW": (5.5, 11.0, 16.5, 22.0), "11-30 mW": (11.0, 15.0, 20.0, 25.0, 30.0)}
        out("   model        scale  powers     | zero-power centre / fourth-order centre at 100, 150, 200 mTorr | b0/delta (finite power)  (fourth order)  ratio")
        for name, mdl in sat["models"].items():
            eta, width = mdl["eta"], mdl["width"]
            pert = []
            for P in PRESSURES:
                Ga = GA_RAD + eta * BROAD * P; Gb = GB_RAD + (1 - eta) * BROAD * P
                pert.append(b_formula(Ga, Gb))
            pert0 = line_fit3(pert)[0]
            for scale in (0.5, 1.0, 2.0):
                for pname, pset in power_sets.items():
                    c0s = []
                    for P in PRESSURES:
                        tab = sat["tables"][name][f"{P:.3f}"]
                        cen = []
                        for pw in pset:
                            sig = beam_average(tab, g2mw * scale * pw)
                            cen.append(lorentz_fit(Dg, sig)[0] / (kap * sat["delta"]))
                        slope, icpt = np.polyfit(pset, cen, 1)
                        c0s.append(float(icpt))
                    b0 = line_fit3(c0s)[0]
                    key = f"{name}|{scale}|{pname}"
                    sat_summary[key] = {"c0": c0s, "pert": pert, "b0": b0, "b0_pert": pert0}
                    out(f"   {name:12s} {scale:4.1f}  {pname:10s} |      {c0s[0] / pert[0]:.4f}    {c0s[1] / pert[1]:.4f}    {c0s[2] / pert[2]:.4f}"
                        f"                         |   {b0:+.4f}          {pert0:+.4f}      {b0 / pert0:.4f}")
        ratios = [v["b0"] / v["b0_pert"] for v in sat_summary.values()]
        out(f"   ratio b0(finite power, LU16's extrapolation) / b0(fourth order): {min(ratios):.4f} to {max(ratios):.4f}")
        # the size of the power dependence itself, for the record
        tab = sat["tables"]["eta0.25_hom"]["0.200"]
        out("   power dependence of the fitted centre itself (model eta0.25_hom, 200 mTorr, scale 1, Gaussian beam):")
        for pw in (1.0, 5.5, 11.0, 22.0, 44.0):
            sig = beam_average(tab, g2mw * pw)
            c, w, a, o = lorentz_fit(Dg, sig)
            out(f"      total power {pw:5.1f} mW: b = {c / (kap * sat['delta']):+.4f} delta, FWHM = {w:.2f} MHz")
        res["saturation"] = sat_summary
        res["saturation_ratio_range"] = [min(ratios), max(ratios)]
        res["g2_per_mW"] = g2mw

    # ---- 5
    out("")
    out("5. The model's part of LU16's 'pressure shift' (LU16: 633(173) kHz/Torr; the reading gives no sign)")
    for eta in (0.1, 0.2, 0.3, 0.5):
        b, icpt, slope = strong_model(eta, 0.0)
        out(f"   eta = {eta:.1f}: the recoil displacement falls by {-1e3 * DELTA * slope:.0f} kHz/Torr between 100 and 200 mTorr; "
            f"a true collisional shift of {PSHIFT:.0f} {'+' if slope < 0 else '-'} {abs(1e3 * DELTA * slope):.0f} = "
            f"{PSHIFT - 1e3 * DELTA * slope:.0f} kHz/Torr would be needed if LU16's shift is to higher frequency")
    out("   Curvature that three pressures could show: the middle point lies off the straight line through the outer two by")
    for eta in (0.1, 0.3, 0.5):
        b = strong_model(eta, 0.0)[0]
        out(f"      eta = {eta:.1f}: {1e3 * DELTA * (b[1] - 0.5 * (b[0] + b[2])):+.1f} kHz")

    # ---- 6
    out("")
    out("6. b and its uncertainty under LU16's procedure (estimate; u = spread over model choices, not a standard deviation)")
    choices = {}
    for eta in (0.10, 0.20, 0.30, 0.40, 0.50):
        choices[f"loss, eta = {eta:.2f}, no pure dephasing"] = strong_model(eta, 0.0)[1]
    for eta in (0.20, 0.30):
        choices[f"loss, eta = {eta:.2f}, a quarter of the broadening is pure dephasing"] = strong_model(eta, 0.25)[1]
    for r in allowed:
        if (r["sa"], r["sb"]) != (1.0, 1.0) and r["eta"] in (0.15, 0.30):
            choices[f"kernel, eta = {r['eta']:.2f}, s_a = {r['sa']}, s_b = {r['sb']}, w = {r['w']:.0f} MHz"] = r["b0"]
    vals = np.array(list(choices.values()))
    central = strong_model(0.30, 0.0)[1]
    lo, hi = float(vals.min()), float(vals.max())
    sat_lo, sat_hi = res.get("saturation_ratio_range", [1.0, 1.0])
    out(f"   central choice: collisions as loss, eta = 0.30, no pure dephasing: b0 = {central:.3f} delta = {1e3 * DELTA * central:.0f} kHz")
    out(f"   defensible choices ({len(vals)}): b0 from {lo:.3f} to {hi:.3f} delta = {1e3 * DELTA * lo:.0f} to {1e3 * DELTA * hi:.0f} kHz")
    out(f"   finite-power factor on b0 (section 4): {sat_lo:.3f} to {sat_hi:.3f}")
    b_c = central * 0.5 * (sat_lo + sat_hi)
    b_lo = lo * sat_lo
    b_hi = hi * sat_hi
    u = max(b_hi - b_c, b_c - b_lo)
    out(f"   => b = {b_c:.2f} delta, range {b_lo:.2f} to {b_hi:.2f} delta:  b = {1e3 * DELTA * b_c:.0f} kHz, "
        f"range {1e3 * DELTA * b_lo:.0f} to {1e3 * DELTA * b_hi:.0f} kHz;  quoted as b = {1e3 * DELTA * b_c:.0f} +- {1e3 * DELTA * u:.0f} kHz")
    out("   outside the defensible set, for orientation: all the loss in the lower level (eta = 1): "
        f"{1e3 * DELTA * strong_model(1.0, 0.0)[1]:.0f} kHz; no loss at all: {1e3 * DELTA * b_rad:.0f} kHz; "
        f"no return of atoms (beta = 0), eta = 0.3: {1e3 * DELTA * strong_model(0.3, 0.0, beta=0.0)[1]:.0f} kHz")
    res["choices"] = choices
    res["b_over_delta"] = {"central": b_c, "low": b_lo, "high": b_hi, "u": u}
    res["b_kHz"] = {"central": 1e3 * DELTA * b_c, "low": 1e3 * DELTA * b_lo, "high": 1e3 * DELTA * b_hi, "u": 1e3 * DELTA * u}
    res["b_no_collisions_over_delta"] = b_rad

    (HERE / "rv4_lu16.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "rv4_lu16_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
