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
     pure dephasing; where the collision literature puts that share
  2. one Lorentzian fitted to the three-Lorentzian line: centre against centre of gravity, fit window
  3. weak (velocity-changing) collisions that leave the atom near its velocity class: a kernel
     model with the lower level's rates taken from the literature and the upper level's rate
     calibrated to LU16's broadening
  4. upper-level collisions that change M but not the velocity: the atom is lost to the laser but
     still returns to 2 3P0
  5. finite light power: beam-averaged signal from the density-matrix tables, LU16's zero-power
     extrapolation, effect on b
  6. what the model says about LU16's measured pressure shift
  7. b and its uncertainty

Units: MHz for frequencies and rates (rates divided by 2 pi); kHz where written.
Every number is an ESTIMATE; u is the spread over the model choices listed in section 6.

Usage:  python reviews/RV4/rv4_lu16.py
Output: rv4_lu16_output.txt, rv4_lu16.json
"""
import itertools
import json
import re
import math
import multiprocessing as mp
import os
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
BETA = 5.0 / 9.0                   # branching 3 3D1 -> 2 3P0, exact LS algebra (rv4_checks.py, A1)
# LU16, from reviews/RV4/LU16_reading.md (one transcription by the owner)
PRESSURES = np.array([0.100, 0.150, 0.200])      # Torr
BROAD, U_BROAD = 48.2, 4.8         # MHz/Torr, pressure broadening of the fitted FWHM
W0, U_W0 = 18.5, 0.8               # MHz, FWHM at zero power and zero pressure
PSHIFT, U_PSHIFT = 633.0, 173.0    # kHz/Torr, pressure shift of the fitted centre (sign not given in the reading)
P_EXAMPLE_MW = 11.0                # mW, total laser power of LU16's example spectrum (200 mTorr)
BEAM_DIAMETER_MM = 3.5             # mm, "beam diameter (1/e)" of the precursor arXiv:1504.04968v1 (LU16's own is not in the reading)
D_FIT = np.linspace(-60.0, 60.0, 25)             # MHz, fit window used for one-Lorentzian fits
# Collision data used to choose the model (all for helium in its ground state as the partner)
BROAD_DO97, U_BROAD_DO97 = 35.6, 1.7   # MHz/Torr (FWHM), two-photon line 2 3S1 - 3 3D1: Dorrer et al., PRL 78, 3658 (1997),
#                                        DOI 10.1103/PhysRevLett.78.3658, text on the pressure study (read in the reprint
#                                        bound into the thesis HAL tel-00204773); shift +0.4(3) MHz/Torr, same place
SHIFT_DO97, U_SHIFT_DO97 = 0.4, 0.3
BROAD_1083, U_BROAD_1083 = 25.0, 0.2   # MHz/Torr (FWHM), saturation line 2 3S - 2 3P at 1083 nm: arXiv:physics/0401074v1,
SHIFT_1083, U_SHIFT_1083 = -1.41, 0.02  # text after eq. (3): "-1.41(2) MHz/Torr and 25.0(2) MHz/Torr"
# Vrinceanu and Sadeghpour, New J. Phys. 12, 065039 (2010), DOI 10.1088/1367-2630/12/6/065039, section 3 (text to Fig. 2),
# cross sections at room temperature in square angstrom:
SIG_P_TOTAL = 267.0                # total scattering, 2 3P (calculated)
SIG_S_TOTAL = 140.0                # total scattering, 2 3S (calculated)
SIG_P_JMIX = (68.0, 75.0)          # 2 3P0 -> 2 3P1,2: measured 68(3) (Schearer 1967, as quoted there), calculated 75
SIG_P_TRANSFER = 80.0              # excitation transfer to the other atom, 2 3P (calculated)
SIG_P_DIFFUSION = 91.0             # diffusion (momentum transfer), 2 3P (calculated)
K_BOLTZ = 1.380649e-23             # J/K (exact, SI)
T_CELL = 300.0                     # K, assumed gas temperature (rates scale as sqrt(T) at fixed density)


def rate_per_sigma(T=T_CELL):
    """Collision rate / 2 pi in MHz per Torr for a cross section of 1 square angstrom: n <v_rel> sigma / 2 pi,
    n = P / (k T), <v_rel> = sqrt(8 k T / (pi mu)), mu = M/2."""
    n = 133.322368 / (K_BOLTZ * T)
    v = math.sqrt(8 * K_BOLTZ * T / (math.pi * M_HE4 / 2))
    return n * v * 1e-20 / (2 * math.pi) / 1e6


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


def loss_model(ca, cb, cb_ret=None, hole_only=False):
    """Fourth-order centre of gravity for loss rates ca, cb (MHz/Torr) of the velocity class in the lower and
    the upper level.  cb_ret (<= cb) is the part of the upper level's collisions that also prevents the return
    to 2 3P0 at the old velocity (section 4).  hole_only drops the upper-level term (the case of perpendicular
    polarizations, Borde 1977; for orientation only).  Returns b/delta at the three pressures, LU16's
    intercept and slope."""
    cb_ret = cb if cb_ret is None else cb_ret
    Ga = GA_RAD + ca * PRESSURES
    Gb = GB_RAD + cb * PRESSURES
    Gret = GB_RAD + cb_ret * PRESSURES
    wa, wb, wr = 1 / Ga, (0.0 if hole_only else 1 / Gb), BETA * GB_RAD / (Ga * Gret)
    b = (wa - wb) / (wa + wb - wr)
    icpt, slope = line_fit3(b)
    return b, icpt, slope


def three_line(D, Ga, Gb, gab, delta=None, gb_rad=GB_RAD, beta=BETA):
    """Fourth-order line (rv4_perturbative.py), u-distribution {-1: 1/5, 0: 3/5, +1: 1/5}; overall sign and
    size dropped (positive = the dip)."""
    d = DELTA if delta is None else delta
    ret = 0.6 * lor(D, gab) + 0.2 * (lor(D + d, gab) + lor(D - d, gab))
    return lor(D - d, gab) / Ga + lor(D + d, gab) / Gb - beta * gb_rad / (Ga * Gb) * ret


# ----------------------------------------------------------------------------- 3. weak collisions (kernel model)
def kernel_line(D, P, ctot, eta, sa, sb, wa, wb, w_extra=0.0, jmax=60, ret_frac=1.0, deph=0.0):
    """Fourth-order line when a fraction (1 - s_i) of the collisions of level i only moves the atom in
    velocity, by a Lorentzian kernel of half-width w_i (in Doppler shift k v / 2 pi, MHz); the fraction
    s_i removes it for good (J-changing, large-angle).  Every collision interrupts the optical phase:
    gamma_ab = (natural + extra + (c_a + c_b + deph) P) / 2, deph being a pure-dephasing rate with no effect on
    the populations.  After j weak collisions the atom contributes a Lorentzian of half-width gamma_ab + j w / 2
    in the detuning, with the same area (REPORT.md section 3.2).  ret_frac < 1 (used with s_b = 1 only): that
    part of the upper level's collisions prevents the return to 2 3P0; the rest removes the atom from the laser
    but not from the return (section 4)."""
    ca, cb = eta * ctot, (1 - eta) * ctot
    Ga, Gb = GA_RAD + ca * P, GB_RAD + cb * P
    Gret = GB_RAD + ret_frac * cb * P
    xa, xb = (1 - sa) * ca * P / Ga, (1 - sb) * cb * P / Gb
    gab = (GA_RAD + GB_RAD + w_extra) / 2 + (ca + cb + deph) * P / 2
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
    return hole / Ga + peak / Gb - BETA * GB_RAD / (Ga * Gret) * ret


def kernel_procedure(ctot, eta, sa, sb, wa, wb, w_extra=0.0, ret_frac=1.0, deph=0.0):
    """LU16's procedure on the kernel model: fitted centres and widths at the three pressures,
    straight lines to zero pressure."""
    cs, ws = [], []
    for P in PRESSURES:
        c, w, a, o = lorentz_fit(D_FIT, kernel_line(D_FIT, P, ctot, eta, sa, sb, wa, wb, w_extra, ret_frac=ret_frac, deph=deph))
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


W_EXTRA = W0 - (GA_RAD + GB_RAD)      # MHz, LU16's zero-pressure width beyond the natural width


def kernel_calibrated(ca, strong_a, sb, w, broad=BROAD, ret_frac=1.0, phi=0.0):
    """Kernel model with the lower level's collision rate ca (MHz/Torr) fixed, of which strong_a removes the atom
    for good.  The upper level's rate cb is chosen so that the fitted width grows by `broad` per Torr (a part phi
    of which is pure dephasing), and the homogeneous excess width so that the width extrapolates to LU16's
    18.5 MHz (one correction step; a negative excess is not allowed)."""
    sa = min(1.0, strong_a / ca)
    deph = phi * broad

    def proc(cb, w_extra):
        return kernel_procedure(ca + cb, ca / (ca + cb), sa, sb, w, w, w_extra, ret_frac=ret_frac, deph=deph)

    w_extra = W_EXTRA
    for _ in range(2):
        cb = bisect(lambda c: proc(c, w_extra)["w_slope"], 0.5, 150.0, broad, n=30)
        r = proc(cb, w_extra)
        w_extra = max(0.0, w_extra - (r["w0"] - W0))
    r.update({"ca": ca, "cb": cb, "strong_a": min(strong_a, ca), "sa": sa, "sb": sb, "w": w,
              "w_extra": w_extra, "broad": broad, "ret_frac": ret_frac, "phi": phi})
    return r


def _factorial_row(args):
    return kernel_calibrated(*args)


# ----------------------------------------------------------------------------- 5. finite power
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
    out("All numbers are estimates (double precision); see section 7 for what the uncertainty means.")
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
    out("   The straight line does not recover the zero-pressure value (1.45 delta): b falls steeply below 100 mTorr and")
    out("   flattens, so LU16's intercept keeps part of the collisional change.")

    out("")
    out("   Where the collision literature puts the lower level's share:")
    k = rate_per_sigma()
    out(f"   (a) three measured broadenings, taken as sums of one rate per level (MHz/Torr, FWHM): 2 3S-2 3P {BROAD_1083}({U_BROAD_1083}),")
    out(f"       2 3S-3 3D {BROAD_DO97}({U_BROAD_DO97}), 2 3P-3 3D {BROAD}({U_BROAD}) (LU16)")
    cP = 0.5 * (BROAD_1083 + BROAD - BROAD_DO97)
    cD = 0.5 * (BROAD_DO97 + BROAD - BROAD_1083)
    cS = 0.5 * (BROAD_1083 + BROAD_DO97 - BROAD)
    u_c = 0.5 * math.sqrt(U_BROAD_1083**2 + U_BROAD**2 + U_BROAD_DO97**2)
    eta_emp = cP / BROAD
    # d eta / d(inputs): eta = (B1 + B - B2) / (2 B)
    u_eta = math.sqrt((U_BROAD_1083 / (2 * BROAD)) ** 2 + (U_BROAD_DO97 / (2 * BROAD)) ** 2
                      + ((BROAD_DO97 - BROAD_1083) / (2 * BROAD**2) * U_BROAD) ** 2)
    out(f"       => 2 3P: {cP:.1f}, 3 3D: {cD:.1f}, 2 3S: {cS:.1f}, each +- {u_c:.1f};  share of 2 3P in LU16's line: eta = {eta_emp:.2f} +- {u_eta:.2f}")
    out(f"   (b) calculated cross sections (New J. Phys. 12, 065039): 1 square angstrom = {k:.4f} MHz/Torr at {T_CELL:.0f} K;")
    cP_tot = k * SIG_P_TOTAL
    cP_j = (k * SIG_P_JMIX[0], k * SIG_P_JMIX[1])
    cP_strong = k * (SIG_P_JMIX[1] + SIG_P_TRANSFER)
    out(f"       2 3P total scattering {SIG_P_TOTAL:.0f} -> {cP_tot:.1f} MHz/Torr (eta <= {cP_tot / BROAD:.2f}); of this, leaving J = 0: "
        f"{cP_j[0]:.1f}-{cP_j[1]:.1f}; with excitation transfer: {cP_strong:.1f}; diffusion {k * SIG_P_DIFFUSION:.1f}; 2 3S total {k * SIG_S_TOTAL:.1f}")
    out("   The two agree that the lower level carries 0.4 to 0.5 of the collisions, and that between a quarter and all of")
    out("   its collisions remove the atom from the velocity class for good.")
    res["collision_rates"] = {"cP_emp": cP, "cD_emp": cD, "cS_emp": cS, "u": u_c, "eta_emp": eta_emp, "u_eta": u_eta,
                              "MHz_per_Torr_per_A2": k, "cP_total": cP_tot, "cP_jmix": list(cP_j), "cP_strong": cP_strong}
    b_emp = loss_model(cP, BROAD - cP)
    b_tot = loss_model(cP_tot, BROAD - cP_tot)
    out(f"   loss model at (a): b0 = {b_emp[1]:.4f} delta = {1e3 * DELTA * b_emp[1]:.1f} kHz;  with all of (b)'s total scattering as loss: "
        f"b0 = {b_tot[1]:.4f} delta = {1e3 * DELTA * b_tot[1]:.1f} kHz")
    # sensitivity to the other inputs, at the empirical share
    base = b_emp[1]
    sens = {
        "broadening +1 sigma (53.0 MHz/Torr)": strong_model(eta_emp, 0.0, broad=BROAD + U_BROAD)[1],
        "broadening -1 sigma (43.4 MHz/Torr)": strong_model(eta_emp, 0.0, broad=BROAD - U_BROAD)[1],
        "upper width 11.35 MHz (measured)": strong_model(eta_emp, 0.0, gb_rad=GB_RAD_ALT)[1],
        "lower lifetime 97 ns": strong_model(eta_emp, 0.0, ga_rad=1e3 / (2 * math.pi * 97.0))[1],
        f"eta + {u_eta:.2f}": strong_model(eta_emp + u_eta, 0.0)[1],
        f"eta - {u_eta:.2f}": strong_model(eta_emp - u_eta, 0.0)[1],
    }
    out(f"   sensitivity at eta = {eta_emp:.2f}, phi = 0 (b0 = {base:.4f} delta):")
    for kk, v in sens.items():
        out(f"      {kk}: b0 = {v:.4f} delta ({1e3 * DELTA * (v - base):+.1f} kHz)")
    out("      pressures all 5% higher or lower: no change beyond the broadening line (only products rate * P enter,")
    out("      and the rate is fitted to the same pressures)")
    res["sensitivity"] = sens

    # ---- 2
    out("")
    out(f"2. One Lorentzian fitted to the three-Lorentzian line (eta = {eta_emp:.2f}, phi = 0, gamma_ab = measured half-width)")
    fits = {}
    for win, npt in ((40.0, 17), (60.0, 25), (100.0, 41), (200.0, 81)):
        row = []
        for P in PRESSURES:
            Ga = GA_RAD + cP * P; Gb = GB_RAD + (BROAD - cP) * P; gab = (W0 + BROAD * P) / 2
            Dg = np.linspace(-win, win, npt)
            c, w, a, o = lorentz_fit(Dg, three_line(Dg, Ga, Gb, gab))
            row.append((c / DELTA, b_formula(Ga, Gb), w))
        fits[f"{win:.0f}"] = row
        out(f"   window +-{win:3.0f} MHz: fitted centre / centre of gravity - 1 = "
            + ", ".join(f"{r[0] / r[1] - 1:+.1e}" for r in row) + ";  fitted FWHM " + ", ".join(f"{r[2]:.3f}" for r in row) + " MHz")
    out("   => for collisions that act as loss, the fit window and the line width do not matter: every component has")
    out("      the same width, so the fitted centre is the centre of gravity (to (delta/width)^2).")
    res["fit_vs_cog"] = {kk: [[float(x) for x in r] for r in v] for kk, v in fits.items()}

    # ---- 3
    out("")
    out("3. Weak collisions: kernel model.  Lower level: total collision rate c_a, of which 'strong' removes the atom for good")
    out("   and the rest moves it by a Lorentzian kernel of half-width w (as a Doppler shift, MHz).  Upper level: rate c_b")
    out("   calibrated so that the fitted FWHM grows by 48.2 MHz/Torr; a fraction s_b of it is strong.  Every collision")
    out(f"   interrupts the optical phase.  LU16's zero-pressure width beyond the natural width ({W_EXTRA:.2f} MHz) is homogeneous.")
    out("    c_a  strong   s_b    w  |  c_b (calibrated)  c_a/(c_a+c_b) |  b/delta at the 3 pressures | b0/delta  b0 (kHz) | zero-pressure FWHM (LU16: 18.5(8))")
    kern = []
    ca_set = (round(cP, 1), round(cP_tot, 1))
    strong_set = (round(cP_j[1], 1), round(cP_strong, 1), 1e9)
    for ca, strong, sb, w in itertools.product(ca_set, strong_set, (1.0, 0.5), (20.0, 40.0, 85.0)):
        if strong >= ca and sb == 1.0 and w != 20.0:
            continue                                   # no weak collisions: w is irrelevant
        r = kernel_calibrated(ca, strong, sb, w)
        ok = abs(r["w0"] - W0) <= 2 * U_W0
        r["allowed"] = bool(ok)
        kern.append(r)
        out(f"   {ca:5.1f} {r['strong_a']:6.1f} {sb:5.2f} {w:5.0f} |      {r['cb']:6.1f}          {ca / (ca + r['cb']):5.2f}     |  "
            f"{r['b'][0]:+.3f} {r['b'][1]:+.3f} {r['b'][2]:+.3f}  |  {r['b0']:+.4f}  {1e3 * DELTA * r['b0']:7.1f} |  {r['w0']:6.2f}  (excess {r['w_extra']:.2f})"
            + ("" if ok else "   EXCLUDED (zero-pressure width off by more than 2 sigma)"))
    res["kernel_scan"] = kern
    allowed = [r for r in kern if r["allowed"]]
    out(f"   allowed rows: {len(allowed)} of {len(kern)};  b0/delta from {min(r['b0'] for r in allowed):.3f} to {max(r['b0'] for r in allowed):.3f}")
    out("   (the homogeneous excess width is lowered where the kernel itself bends the width curve, so that every row")
    out("   reproduces LU16's 18.5 MHz at zero pressure: that width excludes nothing)")
    out("   Weak collisions broaden a component without changing its area, so the more of the lower level's collisions are")
    out("   weak, the longer its hole lives and the larger b.  A kernel narrower than about 20 MHz (12 m/s) is not expected:")
    out("   the diffraction angle lambda_dB / (2 pi a) of thermal He-He scattering already corresponds to 15-20 m/s.")

    # ---- 4
    out("")
    out("4. Upper-level collisions that change M (or the phase) but not the velocity: the atom is lost to the laser (which")
    out("   drives M = 0 only) but still decays to 2 3P0 at its old velocity.  cb_ret = the part of c_b that prevents the return.")
    mvar = {}
    for frac in (1.0, 0.5, 0.0):
        b, icpt, slope = loss_model(cP, BROAD - cP, cb_ret=frac * (BROAD - cP))
        mvar[f"{frac:.1f}"] = icpt
        out(f"   cb_ret = {frac:.1f} c_b: b/delta = {b[0]:+.4f} {b[1]:+.4f} {b[2]:+.4f};  b0 = {icpt:.4f} delta = {1e3 * DELTA * icpt:.1f} kHz")
    out("   (cb_ret = 0 is an extreme: collisions that change J, quench, or deflect the atom all prevent the return.)")
    res["m_changing"] = mvar

    # ---- 4b: all combinations
    out("")
    out("4b. All combinations of the choices (kernel model; 'all' strong, s_b = 1, full return, no dephasing is the loss model)")
    f_ca = (round(cP - u_c, 1), round(cP, 1), round(cP + u_c, 1), round(cP_tot, 1))
    f_strong = (round(cP_j[0], 1), round(cP_strong, 1), 1e9)
    f_w = (20.0, 40.0, 85.0)
    f_upper = ((1.0, 1.0), (0.5, 1.0), (1.0, 0.5))          # (s_b, ret_frac)
    f_broad = (BROAD - U_BROAD, BROAD, BROAD + U_BROAD)
    f_phi = (0.0, 0.25)
    jobs = []
    for ca, strong, w, (sb, rf), broad, phi in itertools.product(f_ca, f_strong, f_w, f_upper, f_broad, f_phi):
        if strong >= ca and sb == 1.0 and w != f_w[0]:
            continue                                   # no weak collisions at all: w is irrelevant
        jobs.append((ca, strong, sb, w, broad, rf, phi))
    with mp.Pool(min(4, os.cpu_count() or 1)) as pool:
        rows = pool.map(_factorial_row, jobs, chunksize=8)
    good = [r for r in rows if abs(r["w0"] - W0) <= 2 * U_W0 and r["cb"] > 0.6]
    b0s = np.array([r["b0"] for r in good])
    out(f"   lower-level rate c_a in {f_ca} MHz/Torr; strong part in ({f_strong[0]}, {f_strong[1]}, all); kernel half-width in {f_w} MHz;")
    out(f"   upper level (s_b, part of c_b that prevents the return) in {f_upper}; broadening in ({f_broad[0]:.1f}, {f_broad[1]:.1f}, {f_broad[2]:.1f}) MHz/Torr;")
    out(f"   pure-dephasing part of the broadening in {f_phi}")
    out(f"   {len(rows)} combinations, {len(good)} reproduce LU16's zero-pressure width within 2 sigma with a calibrated upper-level rate")
    q = np.percentile(b0s, [0, 5, 25, 50, 75, 95, 100])
    out("   b0/delta: min {:.3f}, 5% {:.3f}, 25% {:.3f}, median {:.3f}, 75% {:.3f}, 95% {:.3f}, max {:.3f}".format(*q))
    out("   b0 (kHz): min {:.0f}, 5% {:.0f}, 25% {:.0f}, median {:.0f}, 75% {:.0f}, 95% {:.0f}, max {:.0f}".format(*(1e3 * DELTA * q)))
    rmin = min(good, key=lambda r: r["b0"]); rmax = max(good, key=lambda r: r["b0"])

    def describe(r):
        return (f"c_a {r['ca']}, strong {r['strong_a']:.1f}, w {r['w']:.0f}, s_b {r['sb']}, return part {r['ret_frac']}, "
                f"broadening {r['broad']:.1f}, dephasing {r['phi']}; calibrated c_b {r['cb']:.1f}")
    out(f"   lowest:  {describe(rmin)}")
    out(f"   highest: {describe(rmax)}")
    res["factorial"] = {"n": len(rows), "n_good": len(good), "percentiles": list(map(float, q)),
                        "lowest": {k2: rmin[k2] for k2 in ("ca", "strong_a", "w", "sb", "ret_frac", "broad", "phi", "cb", "b0")},
                        "highest": {k2: rmax[k2] for k2 in ("ca", "strong_a", "w", "sb", "ret_frac", "broad", "phi", "cb", "b0")},
                        "rows": [[r["ca"], r["strong_a"], r["w"], r["sb"], r["ret_frac"], r["broad"], r["phi"], round(r["cb"], 3),
                                  round(r["b0"], 5), round(r["w0"], 3)] for r in rows]}

    # ---- 5
    out("")
    out("5. Finite light power (density-matrix tables of rv4_saturation.py), LU16's zero-power extrapolation")
    satfile = HERE / "rv4_saturation.json"
    satfile2 = HERE / "rv4_saturation_kappa2.json"
    sat_summary = {}
    if not satfile.exists():
        out("   rv4_saturation.json not found: run rv4_saturation.py first.  Section skipped.")
    else:
        g2mw = rabi_g2_per_mw()
        out(f"   Rabi coupling at the beam centre: g^2 = {g2mw:.3f} MHz^2 per mW of total power (beam diameter {BEAM_DIAMETER_MM} mm at 1/e")
        out("   of the intensity, two equal beams, linear polarization); 'scale' multiplies it (beam size and profile are not known for LU16)")
        power_sets = {"3-11 mW": (3.0, 5.0, 7.0, 9.0, 11.0), "5.5-22 mW": (5.5, 11.0, 16.5, 22.0), "11-30 mW": (11.0, 15.0, 20.0, 25.0, 30.0)}

        def power_summary(sat):
            """LU16's zero-power line and pressure line on the tables of one recoil scaling."""
            kap = sat["kappa"]; Dg = np.array(sat["D"])
            summ = {}
            for name, mdl in sat["models"].items():
                eta, width = mdl["eta"], mdl["width"]
                pert = []
                for P in PRESSURES:
                    Ga = GA_RAD + eta * BROAD * P; Gb = GB_RAD + (1 - eta) * BROAD * P
                    gab = (W0 + BROAD * P) / 2 if width == "hom" else (GA_RAD + GB_RAD + BROAD * P) / 2
                    pert.append(lorentz_fit(Dg, three_line(Dg, Ga, Gb, gab, delta=kap * DELTA))[0] / (kap * DELTA))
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
                        summ[f"{name}|{scale}|{pname}"] = {"c0": c0s, "pert": pert, "b0": b0, "b0_pert": pert0}
            return summ

        sat = json.loads(satfile.read_text())
        kap = sat["kappa"]; Dg = np.array(sat["D"])
        sat_summary = power_summary(sat)
        sat2 = json.loads(satfile2.read_text()) if satfile2.exists() else None
        sat2_summary = power_summary(sat2) if sat2 is not None else None
        if sat2_summary is None:
            out(f"   The tables use a recoil {kap} times helium's; the reference is the fourth-order line fitted in the same way.")
            out("   model        scale  powers     | LU16's intercept: finite power / fourth order")
        else:
            out(f"   Tables with the recoil scaled by {kap} and by 2 (second run); the reference is the fourth-order line fitted in the same way.")
            out("   The ratio depends on the scaling at high power, so it is extrapolated to helium's own recoil (x1).")
            def scaling_rows(path):
                rows = []
                for line in path.read_text().splitlines():
                    mm = re.match(r"\s+S =\s*([\d.]+):\s+kappa = \d+: ([+-][\d.]+)\s+kappa = \d+: ([+-][\d.]+)", line)
                    if mm:
                        rows.append({"S": float(mm.group(1)), "b_kappa": float(mm.group(2)), "b_half": float(mm.group(3))})
                return rows
            chk4 = scaling_rows(HERE / "rv4_saturation_output.txt")
            chk = scaling_rows(HERE / "rv4_saturation_kappa2_output.txt")
            assert len(chk) == len(chk4) == 4, (len(chk), len(chk4))
            assert all(abs(a["b_half"] - b["b_kappa"]) < 1e-9 for a, b in zip(chk4, chk))
            out("   Order of the dependence, from the direct runs at x4, x2 and x1 (one model, local signal; rv4_saturation.py):")
            orders = {}
            for r4, r2 in zip(chk4, chk):
                d42 = r2["b_kappa"] - r4["b_kappa"]; d21 = r2["b_half"] - r2["b_kappa"]
                orders[f"{r2['S']:.3f}"] = [d42, d21]
                out(f"      S = {r2['S']:6.3f}: b/delta' = {r4['b_kappa']:+.5f} (x4), {r2['b_kappa']:+.5f} (x2), {r2['b_half']:+.5f} (x1);"
                    f" successive differences {d42:+.5f}, {d21:+.5f}" + (f", ratio {d42 / d21:.1f}" if abs(d21) > 1e-4 else " (noise)"))
            out("      (ratio 2: linear in the scaling; 4: quadratic).  At high power it is linear, at low power quadratic and tiny.")
            out("   Both forms are carried: f1 = f2 + (f2 - f4)/4 (quadratic) and f2 + (f2 - f4)/2 (linear).")
            out("   model        scale  powers     | LU16's intercept, finite power / fourth order: recoil x4    x2    x1 quadratic   x1 linear")
            res["recoil_scaling_order"] = orders
        ratios = []
        for key, v in sat_summary.items():
            name, scale, pname = key.split("|")
            f4 = v["b0"] / v["b0_pert"]
            if sat2_summary is None:
                ratios.append(f4)
                out(f"   {name:12s} {float(scale):4.1f}  {pname:10s} |   {f4:.4f}")
            else:
                f2 = sat2_summary[key]["b0"] / sat2_summary[key]["b0_pert"]
                f1 = f2 + (f2 - f4) / 4
                f1l = f2 + (f2 - f4) / 2
                v["ratio_kappa4"], v["ratio_kappa2"], v["ratio_kappa1_extrapolated"] = f4, f2, f1
                v["ratio_kappa1_linear"] = f1l
                ratios += [f1, f1l]
                out(f"   {name:12s} {float(scale):4.1f}  {pname:10s} |                                              {f4:.4f}  {f2:.4f}  {f1:.4f}         {f1l:.4f}")
        out(f"   ratio b0(finite power, LU16's extrapolation) / b0(fourth order): {min(ratios):.4f} to {max(ratios):.4f}"
            + ("" if sat2_summary is None else "  (extrapolated to helium's recoil, both forms)"))
        tab = sat["tables"]["eta0.50_hom"]["0.200"]
        out("   power dependence of the fitted centre and width themselves (model eta0.50_hom, 200 mTorr, scale 1, Gaussian beam):")
        pw_list = (1.0, 5.5, 11.0, 22.0, 44.0)
        wid = []
        for pw in pw_list:
            sig = beam_average(tab, g2mw * pw)
            c, w, a, o = lorentz_fit(Dg, sig)
            wid.append(w)
            out(f"      total power {pw:5.1f} mW: b = {c / (kap * sat['delta']):+.4f} delta, FWHM = {w:.2f} MHz")
        w_true = W0 + BROAD * 0.2
        w_lin = wid[1] - 5.5 * (wid[3] - wid[1]) / 16.5
        out(f"      the width is not linear in power: a straight line through 5.5 and 22 mW meets zero power at {w_lin:.1f} MHz,")
        out(f"      {w_lin - w_true:+.1f} MHz from the model's true zero-power width ({w_true:.1f} MHz).  If LU16's powers were this high, a part")
        out("      of its zero-pressure excess width and of its broadening is this; b is insensitive to it (section 1, broadening).")
        res["saturation"] = sat_summary
        res["saturation_ratio_range"] = [min(ratios), max(ratios)]
        res["g2_per_mW"] = g2mw
        res["width_linear_extrapolation_excess_MHz"] = w_lin - w_true

    # ---- 6
    out("")
    out("6. The model's part of LU16's 'pressure shift' (LU16: 633(173) kHz/Torr; the reading gives no sign)")
    for eta in (0.3, round(eta_emp, 2), 0.5):
        b, icpt, slope = strong_model(eta, 0.0)
        out(f"   eta = {eta:.2f}: the recoil displacement falls by {-1e3 * DELTA * slope:.0f} kHz/Torr between 100 and 200 mTorr; "
            f"the true collisional shift would be {PSHIFT - 1e3 * DELTA * slope:.0f} kHz/Torr if LU16's shift is to higher frequency, "
            f"{-PSHIFT - 1e3 * DELTA * slope:.0f} if to lower")
    add = SHIFT_DO97 - SHIFT_1083
    u_add = math.hypot(U_SHIFT_DO97, U_SHIFT_1083)
    out(f"   If level shifts add: shift(2 3P-3 3D) = shift(2 3S-3 3D) - shift(2 3S-2 3P) = {SHIFT_DO97} - ({SHIFT_1083}) = {add:+.2f}({u_add:.2f}) MHz/Torr.")
    out("   LU16's 0.63(17) is below that with or without the recoil part; the comparison cannot fix the collision model.")
    out("   Curvature that three pressures could show: the middle point lies off the straight line through the outer two by")
    for eta in (0.3, round(eta_emp, 2), 0.5):
        b = strong_model(eta, 0.0)[0]
        out(f"      eta = {eta:.2f}: {1e3 * DELTA * (b[1] - 0.5 * (b[0] + b[2])):+.1f} kHz   (far below LU16's scatter)")
    res["pressure_shift_additive_MHz_per_Torr"] = [add, u_add]

    # ---- 7
    out("")
    out("7. b and its uncertainty under LU16's procedure (estimate; u is half the spread over the model choices,")
    out("   not a standard deviation)")
    choices = {}
    choices["loss; lower-level share from the three measured broadenings (central)"] = b_emp[1]
    choices["loss; lower-level rate = all of the calculated total scattering"] = b_tot[1]
    choices[f"loss; lower-level share + {u_eta:.2f}"] = strong_model(eta_emp + u_eta, 0.0)[1]
    choices[f"loss; lower-level share - {u_eta:.2f}"] = strong_model(eta_emp - u_eta, 0.0)[1]
    choices["loss; share 0.50 (upper level no more sensitive than the lower)"] = strong_model(0.50, 0.0)[1]
    choices["loss; share 0.30"] = strong_model(0.30, 0.0)[1]
    choices["loss; a quarter of the broadening is pure dephasing"] = strong_model(eta_emp, 0.25)[1]
    choices["loss; broadening + 1 sigma"] = sens["broadening +1 sigma (53.0 MHz/Torr)"]
    choices["loss; broadening - 1 sigma"] = sens["broadening -1 sigma (43.4 MHz/Torr)"]
    choices["loss; half of the upper level's collisions leave the return intact"] = mvar["0.5"]
    # Second run: the other limit of how the levels' collision rates combine in a line width.  Section 1(a) took a
    # broadening as the SUM of one rate per level.  For collisions that are strong for both levels at once the width
    # is set by the LARGER of the two rates (the phase is lost either way), and each level still loses atoms at its
    # own full rate.  In that limit the 1083 nm line gives c_a = 25.0 for 2 3P (the calculated total scattering gives
    # 24.4), and the upper level's rate is DO97's 35.6 or, at most, LU16's own 48.2.
    nonadd = {
        f"loss; rates not additive: c_a = {BROAD_1083} (1083 nm line), c_b = {BROAD_DO97} (2 3S-3 3D line)": loss_model(BROAD_1083, BROAD_DO97)[1],
        f"loss; rates not additive: c_a = {BROAD_1083}, c_b = {BROAD} (LU16's own line)": loss_model(BROAD_1083, BROAD)[1],
        f"loss; rates not additive: c_a = {cP_tot:.1f} (calculated total), c_b = {BROAD_DO97}": loss_model(cP_tot, BROAD_DO97)[1],
    }
    choices.update(nonadd)
    for r in allowed:
        if r["sa"] < 1.0 or r["sb"] < 1.0:
            choices[f"kernel; c_a = {r['ca']}, strong {r['strong_a']:.1f}, s_b = {r['sb']}, w = {r['w']:.0f} MHz"] = r["b0"]
    vals = np.array(list(choices.values()))
    central = b_emp[1]
    lo1, hi1 = float(vals.min()), float(vals.max())
    k_lo = min(choices, key=choices.get); k_hi = max(choices, key=choices.get)
    sat_lo, sat_hi = res.get("saturation_ratio_range", [1.0, 1.0])
    sat_mid = 0.5 * (sat_lo + sat_hi)
    out(f"   central choice (loss, share {eta_emp:.2f}): b0 = {central:.3f} delta = {1e3 * DELTA * central:.0f} kHz")
    out(f"   one choice changed at a time ({len(vals)} cases): b0 from {lo1:.3f} delta ({k_lo})")
    out(f"      to {hi1:.3f} delta ({k_hi}) = {1e3 * DELTA * lo1:.0f} to {1e3 * DELTA * hi1:.0f} kHz")
    lo, hi = float(q[0]), float(q[-1])
    out(f"   all combinations (section 4b): b0 from {lo:.3f} to {hi:.3f} delta = {1e3 * DELTA * lo:.0f} to {1e3 * DELTA * hi:.0f} kHz")
    out("   collision rates of the two levels not additive in the width (second run; the larger rate sets the width):")
    for kk, vv in nonadd.items():
        out(f"      {kk}: b0 = {vv:.3f} delta = {1e3 * DELTA * vv:.0f} kHz")
    lo = min(lo, min(nonadd.values()))
    out(f"   range with these: {lo:.3f} to {hi:.3f} delta = {1e3 * DELTA * lo:.0f} to {1e3 * DELTA * hi:.0f} kHz")
    out(f"   finite-power factor on b0 (section 5): {sat_lo:.3f} to {sat_hi:.3f}")
    b_lo, b_hi = lo * sat_lo, hi * sat_hi
    b_lo_set, b_hi_set = b_lo, b_hi
    # two further choices, found in the second run (rv4_recheck.py), widen the range at its ends:
    #  (i) the shape of the weak-collision kernel (Gaussian instead of Lorentzian, same rates);
    #  (ii) unequal weights in LU16's pressure fit (uncertainty of a point twice as large at one end as at the other)
    extra_lo = extra_hi = 0.0
    rfile = HERE / "rv4_recheck.json"
    if rfile.exists():
        gk = json.loads(rfile.read_text())["kernel"]["gauss_minus_lorentz_kHz"]
        extra_lo += min(0.0, gk[0]) / (1e3 * DELTA); extra_hi += max(0.0, gk[1]) / (1e3 * DELTA)
        out(f"   kernel shape (rv4_recheck.py, section 3): Gaussian instead of Lorentzian moves single rows by {gk[0]:+.1f} to {gk[1]:+.1f} kHz")
    wfit = {}
    for wname, sig in (("uncertainty twice as large at 100 mTorr", (2.0, 1.5, 1.0)), ("uncertainty twice as large at 200 mTorr", (1.0, 1.5, 2.0))):
        cf = np.polyfit(PRESSURES, b_emp[0], 1, w=1 / np.array(sig))
        wfit[wname] = float(cf[1])
    w_lo, w_hi = min(wfit.values()) - central, max(wfit.values()) - central
    extra_lo += min(0.0, w_lo); extra_hi += max(0.0, w_hi)
    out("   weights of LU16's pressure fit (not known): central model, " + "; ".join(f"{k}: {1e3 * DELTA * v:.1f} kHz" for k, v in wfit.items())
        + f"  (equal weights {1e3 * DELTA * central:.1f})")
    b_lo, b_hi = b_lo + extra_lo, b_hi + extra_hi
    out(f"   all combinations with the finite-power factor: {1e3 * DELTA * b_lo_set:.0f} to {1e3 * DELTA * b_hi_set:.0f} kHz; "
        f"with these two choices added at the ends: {1e3 * DELTA * b_lo:.0f} to {1e3 * DELTA * b_hi:.0f} kHz")
    b_mid, u = 0.5 * (b_lo + b_hi), 0.5 * (b_hi - b_lo)
    b_lo1, b_hi1 = lo1 * sat_lo, hi1 * sat_hi
    b_c = central * sat_mid
    out(f"   one at a time, with the finite-power factor: {1e3 * DELTA * b_lo1:.0f} to {1e3 * DELTA * b_hi1:.0f} kHz "
        f"({1e3 * DELTA * 0.5 * (b_lo1 + b_hi1):.0f} +- {1e3 * DELTA * 0.5 * (b_hi1 - b_lo1):.0f})")
    out(f"   => b = {1e3 * DELTA * b_mid:.0f} +- {1e3 * DELTA * u:.0f} kHz  (middle and half-width of the widened range; = {b_mid:.2f} +- {u:.2f} delta)")
    out(f"      central model with the middle finite-power factor: {1e3 * DELTA * b_c:.0f} kHz;  the range read as a flat distribution")
    out(f"      has a standard deviation of {1e3 * DELTA * u / math.sqrt(3):.0f} kHz")
    out("   LU16's frequency is too high by b: nu0 = nu(LU16) - b.")
    wts = {"equal weights": (11 / 6, 2 / 6, -7 / 6), "middle point dropped": (2.0, 0.0, -1.0),
           "200 mTorr dropped": (3.0, -2.0, 0.0), "100 mTorr dropped": (0.0, 4.0, -3.0)}
    out("   LU16's weights in the pressure fit are not known; the central model's intercept for other weightings:")
    for kk, ww in wts.items():
        out(f"      {kk}: {1e3 * DELTA * float(np.dot(ww, b_emp[0])):.1f} kHz")
    out("   Outside the set, for orientation:")
    out(f"      no collisions at all (pure radiative): {1e3 * DELTA * b_rad:.0f} kHz;  all the loss in the lower level: {1e3 * DELTA * strong_model(1.0, 0.0)[1]:.0f} kHz;")
    out(f"      no return of atoms to 2 3P0 (beta = 0), central share: {1e3 * DELTA * strong_model(eta_emp, 0.0, beta=0.0)[1]:.0f} kHz;")
    out(f"      none of the upper level's collisions prevents the return: {1e3 * DELTA * mvar['0.0']:.0f} kHz;")
    out(f"      RV3's value (share 0.5, loss): {1e3 * DELTA * strong_model(0.5, 0.0)[1]:.0f} kHz;  one recoil: {1e3 * DELTA:.0f} kHz;")
    perp = loss_model(cP, BROAD - cP, hole_only=True)
    out(f"      beams polarized at right angles (only the lower level's hole is probed; not the set-up of LU16's precursor): {1e3 * DELTA * perp[1]:.0f} kHz")
    res["choices"] = choices
    res["b_over_delta"] = {"central_model": b_c, "mid": b_mid, "low": b_lo, "high": b_hi, "u": u,
                           "one_at_a_time_low": b_lo1, "one_at_a_time_high": b_hi1,
                           "set_low": b_lo_set, "set_high": b_hi_set}
    res["pressure_fit_weights_over_delta"] = wfit
    res["nonadditive_over_delta"] = nonadd
    res["b_kHz"] = {kk: 1e3 * DELTA * v for kk, v in res["b_over_delta"].items()}
    res["b_no_collisions_over_delta"] = b_rad
    res["b_perpendicular_kHz"] = 1e3 * DELTA * perp[1]
    res["b_weightings_kHz"] = {kk: 1e3 * DELTA * float(np.dot(ww, b_emp[0])) for kk, ww in wts.items()}

    (HERE / "rv4_lu16.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "rv4_lu16_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
