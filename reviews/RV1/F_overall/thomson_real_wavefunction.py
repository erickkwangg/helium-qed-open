#!/usr/bin/env python3
"""RV1 reviewer's model with a real helium 2^3S wave function (exploratory, D-004; estimates).

thomson_remainder.py averaged the model over a hydrogenic outer orbital.  That stand-in puts
the outer electron too close: its mean ln r (weighted by 1/r) is 0.77 to 0.92, the true 2^3S
value is 1.171 (PYP21 Table 4, Q52/Q3 - gamma).  The model only needs psi(r1 = 0, r2), so here
it is averaged over an explicitly correlated 2^3S wave function instead:

    E = (2 Z/(3 pi^2)) < 4 pi delta^3(r1) T(Z^2 alpha r2)/r2 >        [alpha^7 m]

with T = Phi_7 (the alpha^7 truncation), T_ex (exact in alpha r2) or their difference.
For a frozen core this is the formula of thomson_remainder.py, since then
<4 pi delta^3(r1) g(r2)> = 2 Z^3 <g(rho)>.

The wave function comes from the area-G reviewer's independent Hylleraas code
(../G_wavefunctions/indep_hyl.py), run here as a subprocess for two basis sizes.
Checks printed: Q1, Q3 and Q52 from the same radial weight against PYP21 Table 4, and the
alpha^7 term against its closed form in Q3 and Q52.

Run:  python3 thomson_real_wavefunction.py   (about 2 minutes)
"""
import importlib.util
import json
import pathlib
import subprocess
import sys
import tempfile

import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("thomson_remainder", HERE / "thomson_remainder.py")
tr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tr)

Z = 2
ALPHA = tr.ALPHA
GAMMA = 0.5772156649015329
TABLE4 = {"Q1": 16.592071, "Q3": 4.648724, "Q52": 8.125982}   # PYP21 (arXiv:2103.01037v2) Table 4, 2^3S


def wavefunction_weight(omega, tmpdir):
    """w(r) with <4 pi delta^3(r1) g(r2)> = Int_0^inf w(r) g(r) dr, from indep_hyl.py at this omega."""
    out = pathlib.Path(tmpdir) / ("hyl_%d.json" % omega)
    subprocess.run([sys.executable, str(HERE.parent / "G_wavefunctions" / "indep_hyl.py"),
                    str(omega), "2", "1", "17", "20", str(out)], check=True, capture_output=True)
    res = json.loads(out.read_text())
    a, b = mp.mpf(2), mp.mpf(17) / 20
    mp.mp.dps = 40
    c = [mp.mpf(v) for v in res["coeffs"]]
    NT = mp.mpf(res["NT"])
    Pa, Pb = {}, {}
    # psi(0, r, r): basis r1^i r2^j r12^k e^{-a r1 - b r2} - (1 <-> 2), as in indep_hyl.delta_ops
    for (i, j, k), cn in zip(res["basis"], c):
        if i == 0:
            Pb[j + k] = Pb.get(j + k, 0) + cn
        if j == 0:
            Pa[i + k] = Pa.get(i + k, 0) + cn

    def weight(r):
        vals = []
        for x in r:
            xm = mp.mpf(float(x))
            pb = sum(cc * xm**m for m, cc in Pb.items())
            pa = sum(cc * xm**m for m, cc in Pa.items())
            psi = pb * mp.exp(-b * xm) - pa * mp.exp(-a * xm)
            vals.append(float(2 * xm**2 * psi**2 / NT))
        return np.array(vals)
    return weight, res["E"], res["N"]


def grid(rmax=70.0, n=6000):
    edges = rmax * (np.linspace(0, 1, n // 16 + 1))**2
    xm = 0.5 * (edges[:-1] + edges[1:])
    hh = 0.5 * (edges[1:] - edges[:-1])
    r = (xm[:, None] + hh[:, None] * tr.GL_X[None, :]).ravel()
    w = (hh[:, None] * tr.GL_W[None, :]).ravel()
    return r, w


def main():
    out = []
    w = out.append
    w("RV1 reviewer's model averaged over a real 2^3S wave function (exploratory, D-004; estimates)")
    f = tr.make_f()
    W = tr.make_W()
    with mp.workdps(25):
        cf = float(tr.tm.C_f())
    lnk0h = tr.LNK0 - np.log(2.0)
    sgrid = np.exp(np.linspace(np.log(2e-5), np.log(60.0), 700))
    Tgrid = np.array([tr.T_exact(s, W, f, npanels=600) for s in sgrid])

    def Tfun(s):
        return np.interp(np.log(s), np.log(sgrid), Tgrid)

    pref = 2 * Z / (3 * np.pi**2)
    r, wq = grid()
    s = Z**2 * ALPHA * r
    rows = {}
    with tempfile.TemporaryDirectory() as tmp:
        for omega in (8, 10):
            weight, E, N = wavefunction_weight(omega, tmp)
            wr = weight(r)
            q1 = np.sum(wq * wr)
            q3 = np.sum(wq * wr / r)
            q52 = np.sum(wq * wr * (np.log(r) + GAMMA) / r)
            e7 = pref * np.sum(wq * wr * tr.Phi7(s, cf) / r)
            eex = pref * np.sum(wq * wr * Tfun(s) / r)
            # closed form of the alpha^7 term in Q3 and Q52
            e7_closed = (8 * Z / (9 * np.pi)) * ((np.log(Z**2 * ALPHA) + lnk0h + 3 * cf / (2 * np.pi) - GAMMA) * q3 + q52)
            # where the remainder comes from: split of the r integral
            parts = []
            for lo, hi in ((0, 1), (1, 2), (2, 4), (4, 8), (8, 70)):
                m = (r >= lo) & (r < hi)
                parts.append(pref * np.sum(wq[m] * wr[m] * (Tfun(s[m]) - tr.Phi7(s[m], cf)) / r[m]))
            rows[omega] = (N, E, q1, q3, q52, e7, e7_closed, eex, parts)
    w("\nWave function: ../G_wavefunctions/indep_hyl.py, exponents (2, 17/20), two basis sizes.")
    w("Radial weight w(r) = 2 r^2 psi(0,r,r)^2 / <psi|psi>;  <4 pi delta^3(r1) g(r2)> = Int w g dr.")
    w("\n  omega   N     E                        Q1          Q3          Q52        <ln r2>_w")
    for omega, (N, E, q1, q3, q52, e7, e7c, eex, parts) in rows.items():
        w("  %-6d %-5d %-22s %10.6f  %10.6f  %10.6f  %8.5f" % (omega, N, E, q1, q3, q52, q52 / q3 - GAMMA))
    w("  PYP21 Table 4 (2^3S):                 %10.6f  %10.6f  %10.6f  %8.5f"
      % (TABLE4["Q1"], TABLE4["Q3"], TABLE4["Q52"], TABLE4["Q52"] / TABLE4["Q3"] - GAMMA))
    w("\nModel energies, E = (2Z/(3 pi^2)) <4 pi delta^3(r1) T(Z^2 alpha r2)/r2>, in alpha^7 m")
    w("(one mechanism, 80/88 of the three-body logarithm; multiply by 1.1 if the rest behaves alike):")
    w("  omega   alpha^7 term   (closed form in Q3, Q52)   exact (model)   remainder   remainder x 1.1")
    for omega, (N, E, q1, q3, q52, e7, e7c, eex, parts) in rows.items():
        w("  %-6d %12.4f   %12.4f             %12.4f  %10.4f  %10.4f" % (omega, e7, e7c, eex, eex - e7, 1.1 * (eex - e7)))
    w("  hydrogenic stand-ins (thomson_remainder_output.txt): 2s zeff=1: -0.26, -3.11, -2.85;  2s matched to Q3: -0.69, -3.83, -3.14")
    N, E, q1, q3, q52, e7, e7c, eex, parts = rows[10]
    w("\nWhere the remainder comes from (omega = 10), by r2 in a.u.:")
    w("  0-1: %.3f   1-2: %.3f   2-4: %.3f   4-8: %.3f   beyond 8: %.3f   sum %.3f" % (*parts, sum(parts)))
    w("\nFor scale: the 2^3S anomaly is -3.505(384) alpha^7 m (A1).")
    w("The published two-electron numbers for the same physics (PYP21 Table 5, non-contact parts,")
    w("noncontact_decomposition_output.txt): E_exch = -10.639, E_L = +9.853, sum -0.786.")
    unit = (8 * Z / (9 * np.pi)) * TABLE4["Q3"]
    ex3 = 1.1 * (8 * Z / (9 * np.pi)) * ((np.log(2 * ALPHA) - 193.0 / 165 ) * TABLE4["Q3"] + TABLE4["Q52"])
    mech = (Z / (2 * np.pi)) * ((16.0 / 9) * (np.log(2 * ALPHA) * TABLE4["Q3"] + TABLE4["Q52"])
                                 + (-272.0 / 135 + (8.0 / 45) * np.log(2)) * TABLE4["Q3"])
    w("  three-body term of E_exch, (88/45) Z delta(r1)/r2 [ln(2 alpha r2) + gamma - 193/165]: %.4f" % ex3)
    w("  the part of it that belongs to this mechanism (16/9 of the logarithm, constant -272/135 + (8/45) ln 2): %.4f" % mech)
    w("  so the finite low-energy partner the model implies in E_L is  alpha^7 term - that part = %.4f" % (e7c - mech))
    w("  = (8Z/(9 pi)) Q3 ln(Z^2 k0/2) = %.4f, with Z^2 k0/2 = 39.54 a.u., the Bethe-logarithm energy of He+(1s)."
      % (unit * (np.log(Z**2) + lnk0h)))
    w("  Published non-contact E_L: +9.853.  A cutoff-convention slip by a factor 2 (4) inside the logarithm")
    w("  of the three-body term would move it by %.2f (%.2f)." % (1.1 * unit * np.log(2), 1.1 * unit * np.log(4)))
    (HERE / "thomson_real_wavefunction_output.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
