#!/usr/bin/env python3
"""RV2 item 2, part 3, and the item-1 tension redone with the complete potential (estimates).

Inputs made by the other RV2 scripts:
  rv2_complete_potential.json   T(s) on a grid for RV1's kernel and for the complete kernel
  rv2_3d_comparison_results.json  theory minus experiment for the 3D levels, from the papers

A. The real 2^3S wave function (RV1's radial weight, reviews/RV1/F_overall/
   thomson_real_wavefunction.py, which runs reviews/RV1/G_wavefunctions/indep_hyl.py):
   RV1's model numbers are reproduced with this script's T(s), then the complete kernel is used.
   For 2^3S the published theory is complete through alpha^7, so the quantity to set against the
   anomaly is the REMAINDER beyond alpha^7.  The long-range potential does not hold where the
   outer electron is inside the core; for 2^3S this is a model number, as RV1 said of its own.
B. Hydrogenic nd and np outer orbitals (zeff = 1): the n dependence of the energy beyond alpha^6.
C. The 3D tension of rv2_3d_comparison.py redone with the complete shift, and the three readings
   side by side: published theory, published theory + the alpha^7 long-range term alone,
   published theory + everything beyond alpha^6.

Every number here is an ESTIMATE.  Accuracy: the T grids agree with a second route to 2e-7;
the interpolation and radial quadrature are tested below against rv2_complete_potential.py
(3d row) and against RV1's printed 2^3S row.  Exploratory (DEVIATIONS.md D-008).

Run:  python3 reviews/RV2/rv2_predictions.py     (about 3 minutes)
"""
import importlib.util
import json
import pathlib
import tempfile

import numpy as np
import sympy as sp
from sympy.physics.hydrogen import R_nl

HERE = pathlib.Path(__file__).resolve().parent
RV1F = HERE.parent / "RV1" / "F_overall"

ALPHA = 1 / 137.035999084
LNK0 = 2.984128555765498
EULER = 0.5772156649015329
Z = 2
KX = json.load(open(HERE / "rv2_kernel_exact.json"))
C_COMPLETE = float(KX["c_complete"])
C_MODEL = float(KX["c_model"])
CP = json.load(open(HERE / "rv2_complete_potential.json"))
CMP = json.load(open(HERE / "rv2_3d_comparison_results.json"))
A7M = CMP["alpha7m_MHz"]
F0 = {"model": -2 * np.pi / 3, "complete": -11 * np.pi / 15}
CC = {"model": C_MODEL, "complete": C_COMPLETE}
out = []


def w(line=""):
    out.append(line)
    print(line, flush=True)


def Phi7(s, which):
    return -2 * F0[which] * (np.log(s) + LNK0 - np.log(2.0) + CC[which])


SG = np.array(CP["s_grid"])
TG = {"model": np.array(CP["T_model_grid"]), "complete": np.array(CP["T_complete_grid"])}


def T(s, which):
    """T(s) from the grid (linear in ln s); below the grid: Phi7 + remainder scaled as sqrt(s)."""
    s = np.asarray(s, dtype=float)
    o = np.interp(np.log(np.maximum(s, SG[0])), np.log(SG), TG[which])
    lo = s < SG[0]
    if np.any(lo):
        rem0 = TG[which][0] - Phi7(SG[0], which)
        o[lo] = Phi7(s[lo], which) + rem0 * np.sqrt(s[lo] / SG[0])
    return o


X64, W64 = np.polynomial.legendre.leggauss(64)


def quad_nodes(rmax, nsub=160, rmin=1e-5):
    edges = np.concatenate(([0.0], np.exp(np.linspace(np.log(rmin), np.log(rmax), nsub + 1))))
    xm, hh = 0.5 * (edges[:-1] + edges[1:]), 0.5 * (edges[1:] - edges[:-1])
    return (xm[:, None] + hh[:, None] * X64[None, :]).ravel(), (hh[:, None] * W64[None, :]).ravel()


def hydrogenic_density(n, l, zeff=1):
    r = sp.symbols("r", positive=True)
    R = R_nl(n, l, r, sp.Integer(zeff))
    return sp.lambdify(r, sp.simplify(R**2 * r**2), "numpy")


def main():
    w("RV2 item 2, part 3: predictions with the complete potential, and the 3D tension redone (estimates)")
    w("=" * 100)
    w(f"1 alpha^7 m = {A7M:.6f} MHz;  T(s) grids from rv2_complete_potential.json ({len(SG)} points, s = {SG[0]:.0e} to {SG[-1]:.0f})")
    for sv, row in CP["T_table"].items():
        s0 = float(sv)
        assert abs(T(np.array([s0]), "model")[0] - row[0]) < 3e-4 and abs(T(np.array([s0]), "complete")[0] - row[1]) < 3e-4, sv
    w("interpolation test: the grid reproduces the ten directly computed values of T_model and T_complete to 3e-4")

    # ---------------------------------------------------------------- A. real 2^3S weight
    spec = importlib.util.spec_from_file_location("thomson_real_wavefunction", RV1F / "thomson_real_wavefunction.py")
    trw = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(trw)
    r, wq = quad_nodes(70.0, nsub=120, rmin=1e-4)
    s = Z**2 * ALPHA * r
    pref = 2 * Z / (3 * np.pi**2)
    w()
    w("A. The 2^3S level with a real (explicitly correlated) wave function: E = (2Z/(3 pi^2)) <4 pi delta^3(r1) T(Z^2 alpha r2)/r2>")
    w("   radial weight from RV1's thomson_real_wavefunction.wavefunction_weight (Hylleraas, two basis sizes)")
    w(f"   {'omega':>5s} {'Q1':>10s} {'Q3':>10s} {'Q52':>10s} | {'model: a7 term':>14s} {'beyond a6':>10s} {'remainder':>10s} |"
      f" {'complete: a7 term':>17s} {'beyond a6':>10s} {'remainder':>10s}")
    rows = {}
    with tempfile.TemporaryDirectory() as tmp:
        for omega in (8, 10):
            weight, E, N = trw.wavefunction_weight(omega, tmp)
            wr = weight(r)
            q1, q3 = np.sum(wq * wr), np.sum(wq * wr / r)
            q52 = np.sum(wq * wr * (np.log(r) + EULER) / r)
            res = {}
            for which in ("model", "complete"):
                e7 = pref * np.sum(wq * wr * Phi7(s, which) / r)
                ex = pref * np.sum(wq * wr * T(s, which) / r)
                res[which] = (e7, ex, ex - e7)
            parts = []
            for lo, hi in ((0, 1), (1, 2), (2, 4), (4, 8), (8, 70)):
                m = (r >= lo) & (r < hi)
                parts.append(pref * np.sum(wq[m] * wr[m] * (T(s[m], "complete") - Phi7(s[m], "complete")) / r[m]))
            rows[omega] = (q1, q3, q52, res, parts)
            w(f"   {omega:5d} {q1:10.6f} {q3:10.6f} {q52:10.6f} | {res['model'][0]:14.4f} {res['model'][1]:10.4f} {res['model'][2]:10.4f} |"
              f" {res['complete'][0]:17.4f} {res['complete'][1]:10.4f} {res['complete'][2]:10.4f}")
    w("   PYP21 (arXiv:2103.01037v2) Table 4, 2^3S: Q1 = 16.592071, Q3 = 4.648724, Q52 = 8.125982")
    w("   RV1's printed model row (thomson_real_wavefunction_output.txt): +0.3529, -3.0729, -3.4259")
    q1, q3, q52, res, parts = rows[10]
    unit = (8 * Z / (9 * np.pi))
    closed_c = 1.1 * unit * ((np.log(Z**2 * ALPHA) + LNK0 - np.log(2.0) + C_COMPLETE - EULER) * q3 + q52)
    ex3 = 1.1 * unit * ((np.log(2 * ALPHA) - 193.0 / 165) * q3 + q52)
    partner = 1.1 * unit * q3 * (np.log(Z**2) + LNK0 - np.log(2.0))
    w(f"   complete alpha^7 term in closed form, (88 Z/(90 pi)) [(ln(Z^2 alpha) + ln(k0/2) + c - gamma) Q3 + Q52] = {closed_c:.4f}")
    w(f"     = three-body term of E_exch, (88 Z/(90 pi)) [(ln(2 alpha) - 193/165) Q3 + Q52] = {ex3:.4f}")
    w(f"       + its low-energy partner (88 Z/(90 pi)) Q3 ln(Z^2 k0/2) = {partner:.4f};  sum {ex3 + partner:.4f}")
    w("   where the complete remainder comes from (omega = 10), by r2 in a.u.:")
    w("     0-1: %.3f   1-2: %.3f   2-4: %.3f   4-8: %.3f   beyond 8: %.3f   sum %.3f" % (*parts, sum(parts)))
    rem23S = res["complete"][2]
    w(f"   2^3S remainder beyond alpha^7: model {res['model'][2]:.3f}, complete {rem23S:.3f} alpha^7 m = {rem23S*A7M:+.4f} MHz;"
      f" ratio {rem23S/res['model'][2]:.3f} (RV1 guessed 1.1)")
    w("   the 2^3S anomaly in the same units: -3.505(384) alpha^7 m (E_I: experiment - theory = +0.477(52) MHz)")
    w("   CAUTION: about half of this comes from r2 < 4 a.u., where the outer electron overlaps the core's")
    w("   tail and exchange is not small; the long-range potential is not derived for that region.")

    # ---------------------------------------------------------------- B. n dependence
    w()
    w("B. Hydrogenic outer orbitals (zeff = 1), energy beyond alpha^6 with the complete potential")
    w(f"   {'orbital':>8s} {'beyond a6 [a7m]':>16s} {'x n^3':>9s} {'[kHz]':>9s} | {'a7 term alone':>14s} {'x n^3':>9s} | {'model beyond a6':>15s}")
    prefH = 4 * Z**4 / (3 * np.pi**2)
    nd = {}
    for (n, l) in ((3, 2), (4, 2), (5, 2), (6, 2), (8, 2), (10, 2), (2, 1), (3, 1), (4, 1), (6, 1), (10, 1), (24, 1)):
        dens = hydrogenic_density(n, l)
        rr, ww = quad_nodes(min(6.0 * n * n + 60.0, 60.0 / (Z**2 * ALPHA)), nsub=200)
        d = dens(rr)
        assert abs(np.sum(ww * d) - 1) < 1e-6, (n, l, np.sum(ww * d))   # 24p: the grid ends at s = 60 (rho = 2055 a.u.)
        ss = Z**2 * ALPHA * rr
        ec = prefH * np.sum(ww * d * T(ss, "complete") / rr)
        em = prefH * np.sum(ww * d * T(ss, "model") / rr)
        e7 = prefH * np.sum(ww * d * Phi7(ss, "complete") / rr)
        nd[(n, l)] = (ec, e7, em)
        w(f"   {str(n) + 'spdf'[l]:>8s} {ec:16.4f} {ec*n**3:9.2f} {ec*A7M*1e3:9.2f} | {e7:14.4f} {e7*n**3:9.2f} | {em:15.4f}")
    e3d = nd[(3, 2)]
    ref = CP["orbital_averages_alpha7m"]["3d, zeff = 1"]
    assert abs(e3d[0] - ref["complete"][1]) < 2e-4 and abs(e3d[2] - ref["model"][1]) < 2e-4 and abs(e3d[1] - ref["complete"][0]) < 2e-4
    w("   (3d row agrees with rv2_complete_potential.py to 2e-4: an independent radial quadrature and density)")
    w("   The all-order energy falls as 1/n^3 (a quantum-defect-like shift); the alpha^7 term alone does not:")
    w("   its n^3-scaled value grows with n, because (1/rho) ln rho is not a short-range potential.")
    w(f"   8d: {nd[(8,2)][0]*A7M*1e3:+.1f} kHz, so the 2^3S_1 - 8^3D_1 route to E_I(2^3S_1) is untouched at its 54 kHz.")
    w(f"   24p: {nd[(24,1)][0]*A7M*1e3:+.2f} kHz (arXiv:2501.06096v1 expects long-range Casimir-Polder effects 'well below 1 kHz' there).")

    # ---------------------------------------------------------------- C. the 3D tension
    shift_c = -e3d[0] * A7M       # on the ionization energy, MHz (level goes down, E_I goes up)
    shift_m = -e3d[2] * A7M
    shift_7 = -e3d[1] * A7M
    w()
    w("C. The 3D comparison with three versions of the theory (E_I, MHz; 'th-exp' from rv2_3d_comparison.py)")
    w(f"   what is added to the published E_I(3D): model (RV1) {shift_m:+.4f}; complete potential {shift_c:+.4f};"
      f" complete alpha^7 term alone {shift_7:+.4f}")
    w(f"   {'comparison':58s} {'th-exp':>8s} {'sigma':>7s} | {'published':>9s} {'+model':>8s} {'+complete':>9s} {'+a7 only':>9s}   (in sigma)")
    R = CMP["routes_3D1"]
    table = []
    for key, lab in (("A  C25 - DO97 (2^3S_1 - 3^3D_1, two-photon)", "3^3D_1 route A: C25 - DO97"),
                     ("B  C25 - H24 - LU16 (via 2^3P_0)", "3^3D_1 route B: C25 - H24 - LU16"),
                     ("B0 C25 - Z17 - LU16 (superseded 2^3S-2^3P value)", "3^3D_1 route B0 (superseded Z17; A1's number)")):
        table.append((lab, float(R[key]["th_minus_exp"]), float(R[key]["sigma_quad"])))
    cmb = CMP["combined_H24_with_th"]
    table.append(("3^3D_1 A and B combined (correlation 0.25)", float(cmb["mean"]), float(cmb["sigma"])))
    cmb0 = CMP["combined_Z17_with_th"]
    table.append(("3^3D_1 A and B0 combined (superseded Z17)", float(cmb0["mean"]), float(cmb0["sigma"])))
    S = CMP["singlet_3D2"]
    for key, lab in (("[C25 E_I(2^3S_1) - RE18] - HU18", "3^1D_2: C25 - RE18 - HU18"),
                     ("CL21 E_I(2^1S_0) - HU18", "3^1D_2: CL21 - HU18"),
                     ("D26 E_I(2^1S_0) (theory-assisted) - HU18", "3^1D_2: D26 E_I(2^1S_0) - HU18")):
        table.append((lab, float(S[key]["th_minus_exp"]), float(S[key]["sigma"])))
    resC = {}
    for lab, d, sg in table:
        ns = [(d + x) / sg for x in (0.0, shift_m, shift_c, shift_7)]
        resC[lab] = dict(th_minus_exp=d, sigma=sg, nsig_published=ns[0], nsig_model=ns[1], nsig_complete=ns[2], nsig_a7_only=ns[3])
        w(f"   {lab:58s} {d:+8.4f} {sg:7.4f} | {ns[0]:+9.2f} {ns[1]:+8.2f} {ns[2]:+9.2f} {ns[3]:+9.2f}")
    w("   sigma = experiment (+) the published theory uncertainty (23 kHz triplet, 19 kHz singlet), in quadrature.")
    w("   A spin-independent shift cannot change the 3^1D_2 - 3^3D_1 interval, where theory - experiment is")
    sp3 = CMP["split_3D"]
    dsp = float(sp3["theory"]) - float(sp3["exp_H24_LU16"])
    ssp = float(np.hypot(float(sp3["u_exp"]), float(CMP["inputs"]["split_3D_th"]["sigma"])))
    w(f"   {dsp:+.4f} ({ssp:.4f}) MHz = {dsp/ssp:.1f} sigma (HU18 + RE18 - H24 - LU16 against Y20's 101 144.029(23)).")
    w("   So no single common shift fits both the triplet and the singlet 3D data:")
    # weighted common shift x of E_I(theory) for 3^3D_1 (combined) and 3^1D_2 (C25 route); shared: C25 (6 kHz), theory fully correlated
    d_t, s_t = float(cmb["mean"]), float(cmb["sigma"])
    d_s, s_s = float(S["[C25 E_I(2^3S_1) - RE18] - HU18"]["th_minus_exp"]), float(S["[C25 E_I(2^3S_1) - RE18] - HU18"]["sigma"])
    for lab, cov in (("theory uncertainties uncorrelated", 0.0060**2), ("theory uncertainties fully correlated", 0.0060**2 + 0.019 * 0.023)):
        C = np.array([[s_t**2, cov], [cov, s_s**2]])
        Ci = np.linalg.inv(C)
        one = np.ones(2)
        y = -np.array([d_t, d_s])                    # the shift of E_I(theory) each level asks for
        var = 1 / (one @ Ci @ one)
        xhat = var * (one @ Ci @ y)
        chi2 = (y - xhat) @ Ci @ (y - xhat)
        w(f"     best common E_I shift ({lab}): {xhat:+.4f} ({np.sqrt(var):.4f}) MHz, chi2 = {chi2:.1f} for 1 dof;"
          f" complete potential: {shift_c:+.4f}")
        resC["common_shift_" + lab.split()[-2]] = dict(x=float(xhat), sigma=float(np.sqrt(var)), chi2=float(chi2))

    json.dump({"alpha7m_MHz": A7M,
               "state_2_3S_real_wavefunction": {str(k): {"Q1": v[0], "Q3": v[1], "Q52": v[2],
                                                          "model": list(v[3]["model"]), "complete": list(v[3]["complete"])}
                                                 for k, v in rows.items()},
               "columns": ["alpha7_term", "beyond_alpha6", "remainder_beyond_alpha7"],
               "hydrogenic": {f"{n}{'spdf'[l]}": {"complete_beyond_alpha6": v[0], "complete_alpha7_term": v[1], "model_beyond_alpha6": v[2]}
                              for (n, l), v in nd.items()},
               "shift_EI_3D_MHz": {"model": shift_m, "complete": shift_c, "alpha7_only": shift_7},
               "tension": resC},
              open(HERE / "rv2_predictions.json", "w"), indent=1)
    open(HERE / "rv2_predictions_output.txt", "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
