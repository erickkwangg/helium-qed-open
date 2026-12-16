#!/usr/bin/env python3
"""Task R3 (W2), run 16: E_vi, the sixth of the seven parts of the alpha^6 m^2/M correction of
helium 2^3S (PYP16 = arXiv:1610.04060v1, herecoil.tex, eq. label `Evi`), from our own numbers.

    python helium/w2/recoil_e6_vi.py --omega 12        # one row -> recoil_e6_vi_rows/o12.json
    python helium/w2/recoil_e6_vi.py --assemble        # the value by the rule -> e6_recoil_vi_23S.json, .txt

What E_vi is. A sum over 35 expectation values in the UNPERTURBED state (w2_formulas.e6_recoil_evi,
checked in run 15 on the paper's own printed inputs), with coefficients that hold E, E4 = E^(4),
delta_M E = <P^2/2> and delta_M E^(4). 33 of the 35 operators are stored already (H3, H5; bases up
to Omega = 18). This script computes what was missing:

1. Q40 = p1^2 p2^2 P^2 (P = p1 + p2). All momenta commute, so with D_k = d/dx1_k + d/dx2_k
       Q40 = int sum_k (D_k lap1 psi)(D_k lap2 psi) / int psi^2,
   three derivatives on each side, each factor taken as a function (no delta function arises for
   a triplet: D_k psi is bounded, and lap of a bounded l = 1 kink is -2/r^2 times it, integrable).
   lap1 psi and lap2 psi are again functions of the triangle (r1, r2, r12), and D_k of such a
   function g is g_1 r1hat_k + g_2 r2hat_k (r12 does not change when both electrons are moved).
   So  sum_k (D_k A)(D_k B) = A_1 B_1 + A_2 B_2 + cos(theta12) (A_1 B_2 + A_2 B_1),
   A = lap1 psi, B = lap2 psi, subscripts = partial derivatives in r1, r2 at fixed r12. The
   Laplacians are built as coefficient tables (Laurent monomials r1^a r2^b r12^c times the
   exponentials): lap1 f = f_11 + (2/r1) f_1 + f_cc + (2/r12) f_c
                           + (r1/r12 + r12/r1 - r2^2/(r1 r12)) f_1c   (c stands for r12),
   and their derivatives by the same table rule. No Cartesian third derivatives are needed.
2. Q41 = P^2 p1^i (r^i r^j + delta^ij r^2)/r^3 p2^j. P commutes with every function of
   r = r1 - r2, so Q41 = int sum_k (d1_i D_k psi) K_ij (d2_j D_k psi) / int psi^2 with
   K = (delta_ij + rhat_i rhat_j)/r: second derivatives only (the Hessian of H5).
   (H5's note that Q41 needs third derivatives was too cautious.)
3. delta_M E^(4), the first-order change of E^(4) = <H_A> when the nucleus moves. Three parts:
   - stretching. P^2/2 = T + p1.p2, and H + t T only stretches the atom by 1 + t (run 15). The
     p^4 term of H^(4) counts four inverse lengths and the other terms three, so
         S4 = -4 <-(p1^4 + p2^4)/8> - 3 <the rest> = <p1^4 + p2^4>/8 - 3 E4
            = -4 E4 + (Z/4) Q1 - (1/2) <orbit-orbit>      (stored values of run 2 only);
   - mass polarization: M4 = d E4/d kappa under H + kappa p1.p2, with the operator H^(4) fixed:
         E4(kappa) = -(1/8) int (lap1 psi)^2 + (lap2 psi)^2 + (Z/4) Q1 - (1/2) <orbit-orbit>
     taken directly at the states of kappa = +-h, +-2h in the fixed basis (five-point formula).
     The reduction of <p^4> through the Schroedinger equation that run 2 used would need two
     more operators on a perturbed state; the direct form needs none;
   - the recoil term of the Breit Hamiltonian itself (PYP16 eq. label `07`, last line, with
     P_I = -(p1 + p2); its line 1817 prints the one-electron form):
         delta_M H^(4) = -(Z/2) sum_a p_a^i (delta^ij/r_a + r_a^i r_a^j/r_a^3) P^j,
         X4 = <delta_M H^(4)> = -(Z/2) X,   X = sum_a int (d_a psi)(1 + rhat_a rhat_a)/r_a (D psi).
   delta_M E^(4) = S4 + M4 + X4. S4 and X4 nearly cancel (each is about 17; the sum is below 0.1).
   Exact check (delta_m_e4_hydrogenic_1s): on a hydrogen-like 1s state S4 = Z^4, X4 = -Z^4, and
   the sum is 0, which is the known result: the (Z alpha)^4 energy of 1s has no term linear in m/M.

Checks without a reference value, stored in every row:
- the norm by both new integration passes against the exact overlap;
- Q27 = <p1^2 p2^2> twice more: from the Hessian's traces and from the Laplacian tables (two
  routes written independently), to be compared with H5's stored value of the same basis;
- <orbit-orbit> against run 2's stored value of the same basis;
- <p1^4 + p2^4> taken directly against run 2's reduction 4 <(E - V)^2> - 2 Q27: the two agree
  only for an exact eigenfunction, so their difference measures the basis and is REPORTED only;
- Hellmann-Feynman: the five-point dE/dkappa against the exact <p1.p2>;
- stretching, a known answer: at the states of H + t T, t = +-1/1000, the direct E4 pieces must
  follow (1 + t)^-4 (p^4) and (1 + t)^-3 (Q1, orbit-orbit).

RULE, fixed before any production row (run 16). Seen by the agent before this was written:
PYP16's Table 3 (E_vi = 56.945 69 for 2^3S) and both operator tables in full, including the
printed Q40 = 10.324 509, Q41 = 0.151 748 and delta_M E^(4) = 0.089 185 018; every number of runs
2, 12 and 15, among them all 33 stored operators (run 15 looked at them beside the printed ones);
and one test row of this script at Omega = 4 (48 functions, 98 s, not stored): Q40 = 10.3297,
Q41 = 0.152 31, X = 16.9063, M4 = 0.0461, both norms off by -5e-12, Q27 by the two routes equal
to 14 digits, Hellmann-Feynman -9.5e-11; with <p^4>/8 - 3 E4 of that same row this gives
delta_M E^(4) = 0.093 (my arithmetic). The five tests of tests/test_w2_recoil_e6_vi_ops.py had passed.
- Production rows: Omega = 8, 10, 12 (235, 411, 658 functions). h = 1/100, t = 1/1000.
  Quadrature orders on quadrature.symmetric_rule: at kappa = 0, 10 and 8 (the step is in u);
  at kappa = +-h, +-2h and at the stretched states, 8; at kappa = +-h also 10 (quadrature step
  of the derivative).
- The 33 stored operators, E and E4: the rows of H3, H5 and run 2 at Omega = 10 ... 18.
  delta_M E: run 12's <P^2>/2 (recoil_e5_23S.json).
  A(Omega) = the formula with Q40 = Q41 = delta_M E^(4) = 0. Value: Omega = 18 (the largest
  basis, as run 2's rule for E_Q and run 15's for S). u(A) = twice |A(18) - A(16)|.
- Q40, Q41, X: value = the row of Omega = 12 at order 10; u = twice |step from Omega = 10| +
  |order 10 - order 8|.
- S4: from the stored rows; value Omega = 18; u = twice |S4(18) - S4(16)|.
- M4: five-point derivative at order 8; value = the row of Omega = 12;
  u = twice |M4(12) - M4(10)| + |three-point at order 8 - three-point at order 10|
      + 4 h^2 |five-point - three-point| (assumes that the Taylor coefficients in kappa do not
      grow from the third to the fifth, as in run 15).
- delta_M E^(4) = S4(18) + M4(12) - (Z/2) X(12);  u = u(S4) + u(M4) + (Z/2) u(X).
- E_vi = the formula at the stored row of Omega = 18 with Q40(12), Q41(12) and delta_M E^(4);
  u = u(A) + |Q7/2| u(delta_M E^(4)) + (3/16) u(Q40) + (1/4) u(Q41) + |dE_vi/d(delta_M E)| u(delta_M E).
- No value if: a row of Omega = 10 or 12 is missing; or, in the row of Omega = 12: the norm of
  either pass (order 10) is off by more than 1e-8 (relative); Q27 by either route differs from
  H5's stored value by more than 1e-9; <orbit-orbit> differs from run 2's stored value by more
  than 1e-9; or |Hellmann-Feynman| > 1e-9.
- Reported and not in u: the stretching check; <p^4> direct against reduced.
- Compared in this run, after our number is pushed: E_vi against PYP16 Table 3 (a target record),
  as a row "E_vi of E^(6,1)" of compare_w2.py. Q40, Q41 and delta_M E^(4) are stored; the printed
  ones have no target record and are not compared by script.
All values are estimates.

ADDED AFTER THE RULE AND AFTER THE COMPARISON OF E_vi (run 16, 12:06 UTC; for the owner to judge):
the row "E^(4), (m/M)^1" of PYP21 Table 6. delta_M E^(4) times m alpha^4 (m/M) is the m alpha^4
recoil correction of the atom, and the same quantity of He+(1s) is exactly zero
(delta_m_e4_hydrogenic_1s), so in MHz it is that row as helium minus He+(1s):
    E41_MHz = delta_M E^(4) * mhz_per_unit(4) / MASS_RATIO,   u likewise.
Nothing is chosen here: delta_M E^(4) and its u are those the rule above fixed, stored in commit
87abb3c before I looked for a target record. But the rule's list of comparisons did not name
this row, and before adding it I had seen the published 4.284 MHz and worked out our 4.283 95 by
hand. The value in MHz is pushed before compare_w2.py is run with the new row.
"""

import argparse
import json
import math
import pathlib
import sys
import time
from fractions import Fraction

import flint
import mpmath as mp
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
sys.path.insert(0, str(HERE.parents[0] / "checks" / "h5"))
import eq_23S  # noqa: E402
import quadrature as qd  # noqa: E402
import recoil_e5 as re5  # noqa: E402
import w2_formulas as fm  # noqa: E402
from hessian import Evaluator2, _derive, cartesian_derivatives  # noqa: E402

mp.mp.dps = 40

Z_HE = 2
H_STEP = Fraction(1, 100)
T_STEP = Fraction(1, 1000)
ORDERS = {"high": 10, "low": 8}
OMEGAS = (8, 10, 12)
ROW_DIR = HERE / "recoil_e6_vi_rows"
OUT_JSON, OUT_TXT = HERE / "e6_recoil_vi_23S.json", HERE / "e6_recoil_vi_23S.txt"
CHECKS_DIR = HERE.parents[0] / "checks"
H5_NEW = (31, 32, 34, 35, 36, 37, 38, 39, 42, 43, 44, 45, 46, 47, 48, 49, 50)     # PYP16's Q31 ... Q50 that H5 stored
CARTESIAN = ("P4", "Q27", "OO", "X", "Q41")
LAPLACIAN = ("Q40", "Q27", "P4")


# ------------------------------------------------------------------------------------------------
# Laplacians as coefficient tables, and their derivatives (for Q40)

def _combine(*terms):
    """sum of factor * r1^da r2^db r12^dc * table over terms (factor, (da, db, dc), table)."""
    out = {}
    for factor, (da, db, dc), table in terms:
        for (a, b, c), x in table.items():
            key = (a + da, b + db, c + dc)
            out[key] = out.get(key, 0.0) + factor * x
    return out


def laplacians(table, al, be):
    """Tables of lap1 f and lap2 f for f = sum x r1^a r2^b r12^c exp(-al r1 - be r2):
        lap1 f = f_11 + (2/r1) f_1 + f_cc + (2/r12) f_c + 2 (r1hat . r12hat) f_1c,
        2 r1hat . r12hat = (r1^2 + r12^2 - r2^2)/(r1 r12),   and 1 <-> 2 for lap2."""
    d = lambda p, v: _derive(p, v, al, be)      # noqa: E731
    f1, f2, fc = d(table, "1"), d(table, "2"), d(table, "12")
    fcc, f1c, f2c = d(fc, "12"), d(f1, "12"), d(f2, "12")
    z = (0, 0, 0)
    lap1 = _combine((1, z, d(f1, "1")), (2, (-1, 0, 0), f1), (1, z, fcc), (2, (0, 0, -1), fc),
                    (1, (1, 0, -1), f1c), (1, (-1, 0, 1), f1c), (-1, (-1, 2, -1), f1c))
    lap2 = _combine((1, z, d(f2, "2")), (2, (0, -1, 0), f2), (1, z, fcc), (2, (0, 0, -1), fc),
                    (1, (0, 1, -1), f2c), (1, (0, -1, 1), f2c), (-1, (2, -1, -1), f2c))
    return lap1, lap2


LAURENT = ("psi", "A", "B", "A1", "A2", "B1", "B2")


class LaplacianTables:
    """psi = F(r1, r2, r12) - F(r2, r1, r12) of an S state, A = lap1 psi, B = lap2 psi and the
    partial derivatives of A and B in r1 and r2 at fixed r12, at given points (double precision)."""

    def __init__(self, coefficients):
        self.groups = []
        for (alpha, beta), table in coefficients.items():
            al, be = float(alpha), float(beta)
            swapped = {(b, a, c): -x for (a, b, c), x in table.items()}
            for a_, b_, f in ((al, be, dict(table)), (be, al, swapped)):
                A, B = laplacians(f, a_, b_)
                tables = {"psi": f, "A": A, "B": B, "A1": _derive(A, "1", a_, b_), "A2": _derive(A, "2", a_, b_),
                          "B1": _derive(B, "1", a_, b_), "B2": _derive(B, "2", a_, b_)}
                mons = sorted(set().union(*[set(p) for p in tables.values()]))
                index = {m: k for k, m in enumerate(mons)}
                C = np.zeros((len(mons), len(LAURENT)))
                for j, name in enumerate(LAURENT):
                    for m, x in tables[name].items():
                        C[index[m], j] += x
                self.groups.append((a_, b_, np.array(mons, dtype=int), C))

    def __call__(self, r1, r2, r12):
        out = np.zeros((r1.size, len(LAURENT)))
        for al, be, powers, C in self.groups:
            lo, hi = powers.min(axis=0), powers.max(axis=0)
            p1 = r1[:, None] ** np.arange(lo[0], hi[0] + 1, dtype=float)
            p2 = r2[:, None] ** np.arange(lo[1], hi[1] + 1, dtype=float)
            p12 = r12[:, None] ** np.arange(lo[2], hi[2] + 1, dtype=float)
            mon = p1[:, powers[:, 0] - lo[0]] * p2[:, powers[:, 1] - lo[1]] * p12[:, powers[:, 2] - lo[2]]
            out += (mon @ C) * np.exp(-al * r1 - be * r2)[:, None]
        return out


def laplacian_integrands(v, r1, r2, r12):
    psi, A, B, A1, A2, B1, B2 = v.T
    cos12 = (r1**2 + r2**2 - r12**2) / (2 * r1 * r2)
    return {"norm": psi**2, "Q40": A1 * B1 + A2 * B2 + cos12 * (A1 * B2 + A2 * B1), "Q27": A * B, "P4": A**2 + B**2}


def laplacian_pass(state, n, rmax=90.0, chunk=4000):
    """Q40, and Q27 and <p1^4 + p2^4> by the Laplacian tables, on the symmetric rule (S states)."""
    if state.sym != "S":
        raise ValueError("the Laplacian tables are written for S states")
    ev = LaplacianTables(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n, rmax)
    sums = {}
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        for k, val in laplacian_integrands(ev(r1[sl], r2[sl], r[sl]), r1[sl], r2[sl], r[sl]).items():
            sums[k] = sums.get(k, 0.0) + float(np.sum(w[sl] * val))
    norm = sums.pop("norm")
    out = {k: val / norm for k, val in sums.items()}
    out["norm_quadrature"] = norm
    return out


# ------------------------------------------------------------------------------------------------
# the operators that need the gradient and the Hessian only

def _bilinear(a, u, b):
    """sum over components and i, j of a_i (delta_ij + u_i u_j) b_j, per point."""
    return (np.einsum("nmi,nmi->n", a, b)
            + np.einsum("nm,nm->n", np.einsum("nmi,ni->nm", a, u), np.einsum("nmi,ni->nm", b, u)))


def cartesian_integrands(psi, grad, hess, r1, r2, r):
    v1, v2, vr = qd.frame(r1, r2, r)
    u1, u2, ur = v1 / r1[:, None], v2 / r2[:, None], vr / r[:, None]
    g1, g2 = grad[:, :, :3], grad[:, :, 3:]
    gP = g1 + g2
    lap1 = np.einsum("nmii->nm", hess[:, :, :3, :3])
    lap2 = np.einsum("nmii->nm", hess[:, :, 3:, 3:])
    # d1_i D_k psi and d2_j D_k psi, D_k = d1_k + d2_k
    left = hess[:, :, :3, :3] + hess[:, :, :3, 3:]
    right = hess[:, :, 3:, :3] + hess[:, :, 3:, 3:]
    q41 = (np.einsum("nmik,nmik->n", left, right)
           + np.einsum("nmk,nmk->n", np.einsum("nmik,ni->nmk", left, ur), np.einsum("nmjk,nj->nmk", right, ur))) / r
    return {"norm": (psi**2).sum(1), "P4": (lap1**2 + lap2**2).sum(1), "Q27": (lap1 * lap2).sum(1),
            "OO": _bilinear(g1, ur, g2) / r,
            "X": _bilinear(g1, u1, gP) / r1 + _bilinear(g2, u2, gP) / r2,
            "Q41": q41}


def cartesian_pass(state, n, rmax=90.0, chunk=4000):
    """<p1^4 + p2^4>, Q27, <orbit-orbit>, X and Q41 on the symmetric rule (as H5's bulk operators)."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n, rmax)
    sums = {}
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, grad, hess = cartesian_derivatives(ev, state.sym, r1[sl], r2[sl], r[sl])
        for k, val in cartesian_integrands(psi, grad, hess, r1[sl], r2[sl], r[sl]).items():
            sums[k] = sums.get(k, 0.0) + float(np.sum(w[sl] * val))
    norm = sums.pop("norm")
    out = {k: val / norm for k, val in sums.items()}
    out["norm_quadrature"] = norm / psi.shape[1]
    return out


def e4_direct(pieces, q1):
    """E4 = <H_A> of a triplet S state from <p1^4 + p2^4> taken directly, Q1 and <orbit-orbit>."""
    return -pieces["P4"] / 8 + Z_HE / 4 * q1 - pieces["OO"] / 2


def delta_m_e4_hydrogenic_1s():
    """(S4, X4) of the hydrogen-like 1s state, exact (SymPy): the stretching part
    <p^4>/8 - 3 E4 with E4 = <-p^4/8 + (pi Z/2) delta^3(r)>, and X4 = -(Z/2) <p^i (delta^ij/r +
    r^i r^j/r^3) p^j>. Their sum is the coefficient of m/M in the (Z alpha)^4 energy of 1s."""
    r = sp.symbols("r", positive=True)
    psi = sp.sqrt(fm.Z**3 / sp.pi) * sp.exp(-fm.Z * r)
    lap = sp.diff(psi, r, 2) + 2 * sp.diff(psi, r) / r
    p4 = sp.integrate(4 * sp.pi * r**2 * lap**2, (r, 0, sp.oo))
    e4 = -p4 / 8 + sp.pi * fm.Z / 2 * psi.subs(r, 0) ** 2
    x = sp.integrate(4 * sp.pi * r**2 * 2 * sp.diff(psi, r) ** 2 / r, (r, 0, sp.oo))
    return sp.simplify(p4 / 8 - 3 * e4), sp.simplify(-fm.Z / 2 * x)


def e4_recoil_hydrogen_literature():
    """The coefficient of m/M in the (Z alpha)^4 energy of hydrogen-like 1s from the two-body
    formula E = [f - 1] m_r - [f - 1]^2 m_r^2/(2 (m + M)) + (a term that vanishes for l = 0), f the
    Dirac energy factor (Mohr, Taylor and Newell, CODATA 2010, arXiv:1203.5425v1, paper.tex, eq.
    label `eq:relred`, lines 916 to 922; e-print SHA-256 0196d65d...101a2c; my transcription, not
    checked blind), with f - 1 = -Z^2 a^2/2 - Z^4 a^4/8 + ... for 1s."""
    a, x = sp.symbols("a x", positive=True)
    f1 = -fm.Z**2 * a**2 / 2 - fm.Z**4 * a**4 / 8
    mr = 1 / (1 + x)                                      # m_r/m, x = m/M;  m^2/(m + M) = x/(1 + x)
    energy = mr * f1 - x / (2 * (1 + x) ** 3) * f1**2
    series = sp.series(sp.expand(energy), a, 0, 5).removeO()
    return sp.simplify(sp.diff(series.coeff(a, 4), x).subs(x, 0))


# ------------------------------------------------------------------------------------------------
# one row

def _strings(d):
    return {k: repr(float(v)) for k, v in d.items()}


def compute_row(omega, sets=None, h=H_STEP, t=T_STEP, orders=None, log=print):
    orders = dict(ORDERS if orders is None else orders)
    start = time.time()
    basis, comp, M = re5.matrices(omega, sets)
    p1p2 = M / 2 - comp.T
    log(f"Omega = {omega}: {len(basis)} functions, matrices {time.time() - start:.0f} s")
    slope = Fraction(7442, 10**6)
    row = {"omega": omega, "N": len(basis), "h": str(h), "t": str(t), "orders": orders,
           "E": {}, "Q1": {}, "cartesian": {}, "cartesian_second": {}}
    for k in (0, -2, -1, 1, 2):
        st = re5.solve_at(basis, comp, p1p2, k * h, slope)
        row["E"][str(k)] = st.energy.str(40, radius=False)
        row["Q1"][str(k)] = st.Q1().str(40, radius=False)
        row["cartesian"][str(k)] = _strings(cartesian_pass(st, orders["low"]))
        if k in (-1, 1):
            row["cartesian_second"][str(k)] = _strings(cartesian_pass(st, orders["high"]))
        if k == 0:
            row["cartesian_high"] = _strings(cartesian_pass(st, orders["high"]))
            row["laplacian_high"] = _strings(laplacian_pass(st, orders["high"]))
            row["laplacian_low"] = _strings(laplacian_pass(st, orders["low"]))
            row["norm_exact"] = repr(2 * math.pi**2 * float(st.s.mid()))
            old = flint.ctx.prec
            flint.ctx.prec = st.prec
            try:
                row["p1p2_exact"] = re5.form(st, p1p2).str(40, radius=False)
                row["Q7_exact"] = re5.form(st, comp.W).str(40, radius=False)
            finally:
                flint.ctx.prec = old
        log(f"  kappa = {k} h: {time.time() - start:.0f} s")
    row["scaling"] = {}
    for sign in (-1, 1):
        st = re5.solve_at(basis, comp, comp.T, sign * t, Fraction(2175, 1000))
        row["scaling"][str(sign)] = dict(_strings(cartesian_pass(st, orders["low"])), Q1=st.Q1().str(40, radius=False),
                                         E=st.energy.str(40, radius=False))
        log(f"  t = {sign} * {t}: {time.time() - start:.0f} s")
    row["seconds"] = round(time.time() - start, 1)
    return row


# ------------------------------------------------------------------------------------------------
# the quantities of a row, and the rule

def _m(x):
    return mp.mpf(str(x))


def _frac(s):
    f = Fraction(s)
    return _m(f.numerator) / f.denominator


def row_quantities(row):
    h, t = _frac(row["h"]), _frac(row["t"])
    e4 = {k: e4_direct({n: _m(v) for n, v in row["cartesian"][k].items()}, _m(row["Q1"][k])) for k in row["cartesian"]}
    five = (8 * (e4["1"] - e4["-1"]) - (e4["2"] - e4["-2"])) / (12 * h)
    three = (e4["1"] - e4["-1"]) / (2 * h)
    second = {k: e4_direct({n: _m(v) for n, v in row["cartesian_second"][k].items()}, _m(row["Q1"][k])) for k in ("-1", "1")}
    three_second = (second["1"] - second["-1"]) / (2 * h)
    energy = {k: _m(v) for k, v in row["E"].items()}
    hf = (8 * (energy["1"] - energy["-1"]) - (energy["2"] - energy["-2"])) / (12 * h) - _m(row["p1p2_exact"])
    hi, lo = row["cartesian_high"], row["cartesian"]["0"]
    lap_hi, lap_lo = row["laplacian_high"], row["laplacian_low"]
    out = {"M4": five, "M4_three": three, "M4_quadrature": abs(three - three_second),
           "M4_differences": 4 * h**2 * abs(five - three), "hellmann_feynman": hf,
           "X": _m(hi["X"]), "X_quadrature": abs(_m(hi["X"]) - _m(lo["X"])),
           "Q41": _m(hi["Q41"]), "Q41_quadrature": abs(_m(hi["Q41"]) - _m(lo["Q41"])),
           "Q40": _m(lap_hi["Q40"]), "Q40_quadrature": abs(_m(lap_hi["Q40"]) - _m(lap_lo["Q40"])),
           "OO": _m(hi["OO"]), "P4_direct": _m(hi["P4"]), "P4_laplacian": _m(lap_hi["P4"]),
           "Q27_cartesian": _m(hi["Q27"]), "Q27_laplacian": _m(lap_hi["Q27"]),
           "E4_direct": e4_direct({n: _m(v) for n, v in hi.items()}, _m(row["Q1"]["0"])),
           "norm_cartesian": _m(hi["norm_quadrature"]) / _m(row["norm_exact"]) - 1,
           "norm_laplacian": _m(lap_hi["norm_quadrature"]) / _m(row["norm_exact"]) - 1}
    # stretching: the direct pieces at t = +-1/1000 against the exact law
    zero = {"P4": _m(lo["P4"]), "OO": _m(lo["OO"]), "Q1": _m(row["Q1"]["0"])}
    scaling = {}
    for name, d in (("P4", 4), ("OO", 3), ("Q1", 3)):
        dev = {s: _m(row["scaling"][str(s)][name]) / zero[name] * (1 + s * t) ** d - 1 for s in (-1, 1)}
        scaling[name] = abs(dev[1] - dev[-1]) / (2 * t)
    out["scaling_error"] = scaling
    return out


def stored_rows():
    """The 33 stored operators, E, E4 and <orbit-orbit> of each stored basis (H3, H5, run 2), with
    A = the formula of E_vi at Q40 = Q41 = delta_M E^(4) = 0 and the stretching part S4 of
    delta_M E^(4). {omega: {...}} (mpmath numbers)."""
    eq = json.loads((HERE / "eq_23S.json").read_text())
    h5 = {r["omega"]: r for r in json.loads((CHECKS_DIR / "h5" / "results_h5_23S.json").read_text())["runs"]}
    de = _m(json.loads((HERE / "recoil_e5_23S.json").read_text())["values"]["E21"])
    rows = {}
    for r in eq["rows"]:
        omega = r["omega"]
        Q, E = eq_23S.operator_values(omega)
        q = {i: _m(sp.N(Q[f"Q{i}"], 40)) for i in fm.EVI_OPERATORS if i < 31}
        q.update({i: _m(repr(h5[omega]["values"][f"Q{i}"])) for i in H5_NEW})
        e, e4, oo = _m(sp.N(E, 40)), _m(r["E4"]), _m(r["orbit_orbit"])
        q1 = _m(sp.N(Q["Q1"], 40))
        v2 = 2 * Z_HE**2 * (q[11] + q[12]) - 4 * Z_HE * q[13] + q[8]
        rows[omega] = {"E": e, "E4": e4, "dE": de, "Q": q, "OO": oo,
                       "A": evi({**q, 40: 0, 41: 0}, e, e4, de, 0),
                       "S4": -4 * e4 + mp.mpf(Z_HE) / 4 * q1 - oo / 2,
                       "P4_reduced": 4 * (v2 - 3 * e**2) - 2 * q[27], "Q27": q[27]}
    return rows


def evi(q, e, e4, de, de4):
    """w2_formulas.e6_recoil_evi at numbers (mpmath), Z = 2."""
    return _m(sp.N(fm.e6_recoil_evi({i: sp.Float(str(v), 40) for i, v in q.items()}, sp.Float(str(e), 40), sp.Float(str(e4), 40),
                                    sp.Float(str(de), 40), sp.Float(str(de4), 40), charge=Z_HE), 40))


def guards(row, quantities, stored):
    bad = []
    for name in ("norm_cartesian", "norm_laplacian"):
        if abs(quantities[name]) > 1e-8:
            bad.append(f"{name} off by {float(quantities[name]):+.1e}")
    if row["omega"] not in stored:
        return bad + ["no stored values at this Omega"]
    ref = stored[row["omega"]]
    for name in ("Q27_cartesian", "Q27_laplacian"):
        if abs(quantities[name] - ref["Q27"]) > 1e-9:
            bad.append(f"{name} differs from H5's stored Q27 by {float(quantities[name] - ref['Q27']):+.1e}")
    if abs(quantities["OO"] - ref["OO"]) > 1e-9:
        bad.append(f"<orbit-orbit> differs from run 2's stored value by {float(quantities['OO'] - ref['OO']):+.1e}")
    if abs(quantities["hellmann_feynman"]) > 1e-9:
        bad.append(f"Hellmann-Feynman {float(quantities['hellmann_feynman']):+.1e}")
    return bad


def apply_rule(rows, stored):
    """(result, note); result is None if the rule gives no value."""
    if 10 not in rows or 12 not in rows:
        return None, "a required row (Omega = 10 or 12) is missing"
    q = {o: row_quantities(rows[o]) for o in sorted(rows)}
    bad = guards(rows[12], q[12], stored)
    if bad:
        return None, "a guard fails in the row of Omega = 12: " + "; ".join(bad)
    omegas = sorted(stored)
    top, below = omegas[-1], omegas[-2]
    s = stored[top]
    step = lambda name: 2 * abs(q[12][name] - q[10][name])      # noqa: E731
    u = {"A": 2 * abs(s["A"] - stored[below]["A"]), "S4": 2 * abs(s["S4"] - stored[below]["S4"])}
    terms = {}
    for name in ("Q40", "Q41", "X"):
        terms[name] = {"basis": step(name), "quadrature": q[12][name + "_quadrature"]}
        u[name] = step(name) + q[12][name + "_quadrature"]
    terms["M4"] = {"basis": step("M4"), "quadrature": q[12]["M4_quadrature"], "differences": q[12]["M4_differences"]}
    u["M4"] = sum(terms["M4"].values())
    x4 = -mp.mpf(Z_HE) / 2 * q[12]["X"]
    de4 = s["S4"] + q[12]["M4"] + x4
    u["dE4"] = u["S4"] + u["M4"] + mp.mpf(Z_HE) / 2 * u["X"]
    full = {**s["Q"], 40: q[12]["Q40"], 41: q[12]["Q41"]}
    value = evi(full, s["E"], s["E4"], s["dE"], de4)
    u_de = _m(json.loads((HERE / "recoil_e5_23S.json").read_text())["u"]["E21"])
    slope_de = (evi(full, s["E"], s["E4"], s["dE"] + 1, de4) - value)
    u["E_vi"] = (u["A"] + abs(s["Q"][7]) / 2 * u["dE4"] + mp.mpf(3) / 16 * u["Q40"] + mp.mpf(1) / 4 * u["Q41"]
                 + abs(slope_de) * u_de)
    return {"E_vi": value, "A": s["A"], "dE4": de4, "S4": s["S4"], "M4": q[12]["M4"], "X4": x4, "X": q[12]["X"],
            "Q40": q[12]["Q40"], "Q41": q[12]["Q41"], "u": u, "terms": terms, "quantities": q,
            "stored_top": top, "stored_below": below,
            "new_terms": {"Q7/2 * dE4": s["Q"][7] / 2 * de4, "3/16 * Q40": mp.mpf(3) / 16 * q[12]["Q40"],
                          "-1/4 * Q41": -q[12]["Q41"] / 4}}, "the stored row of Omega = 18 with the new pieces of Omega = 12"


def _g(x, digits):
    return mp.nstr(x, digits)


def assemble(row_dir=ROW_DIR, out_json=OUT_JSON, out_txt=OUT_TXT):
    rows = {}
    for omega in OMEGAS:
        path = row_dir / f"o{omega}.json"
        if path.exists():
            rows[omega] = json.loads(path.read_text())
    stored = stored_rows()
    res, note = apply_rule(rows, stored)
    q = {o: row_quantities(rows[o]) for o in sorted(rows)}
    lines = ["R3 (W2), run 16: E_vi of the alpha^6 m^2/M correction of helium 2^3S (estimates)",
             "E_vi = A + (Q7/2) delta_M E4 + (3/16) Q40 - (1/4) Q41;  delta_M E4 = S4 + M4 - (Z/2) X",
             "",
             "from the stored values (H3, H5, run 2): A = the formula without Q40, Q41, delta_M E4;  S4 = -4 E4 + (Z/4) Q1 - <oo>/2",
             f"{'Omega':>5s} {'A':>20s} {'S4':>20s} {'<p^4> reduced':>20s}"]
    for o in sorted(stored):
        lines.append(f"{o:>5d} {_g(stored[o]['A'], 14):>20s} {_g(stored[o]['S4'], 14):>20s} {_g(stored[o]['P4_reduced'], 14):>20s}")
    lines += ["", "new in this run (kappa = 0 at order 10; M4 = dE4/dkappa, five-point, order 8):",
              f"{'Omega':>5s} {'N':>4s} {'Q40':>16s} {'Q41':>16s} {'X':>18s} {'M4':>16s} {'<p^4> direct':>18s} {'Hellmann-Feynman':>17s} {'seconds':>8s}"]
    for o in sorted(rows):
        lines.append(f"{o:>5d} {rows[o]['N']:>4d} {_g(q[o]['Q40'], 12):>16s} {_g(q[o]['Q41'], 12):>16s} {_g(q[o]['X'], 14):>18s} "
                     f"{_g(q[o]['M4'], 12):>16s} {_g(q[o]['P4_direct'], 14):>18s} {float(q[o]['hellmann_feynman']):>+17.1e} {rows[o]['seconds']:>8.0f}")
    lines += ["", "checks of each row: norms (relative), Q27 by two routes minus H5's stored value, <oo> minus run 2's, stretching errors (relative)",
              f"{'Omega':>5s} {'norm cart.':>11s} {'norm lapl.':>11s} {'Q27 cart.':>11s} {'Q27 lapl.':>11s} {'<oo>':>11s} {'p^4':>9s} {'oo':>9s} {'Q1':>9s}"]
    for o in sorted(rows):
        ref = stored.get(o)
        d27c = float(q[o]["Q27_cartesian"] - ref["Q27"]) if ref else float("nan")
        d27l = float(q[o]["Q27_laplacian"] - ref["Q27"]) if ref else float("nan")
        doo = float(q[o]["OO"] - ref["OO"]) if ref else float("nan")
        sc = q[o]["scaling_error"]
        lines.append(f"{o:>5d} {float(q[o]['norm_cartesian']):>+11.1e} {float(q[o]['norm_laplacian']):>+11.1e} {d27c:>+11.1e} {d27l:>+11.1e} "
                     f"{doo:>+11.1e} {float(sc['P4']):>9.1e} {float(sc['OO']):>9.1e} {float(sc['Q1']):>9.1e}")
    out = {"state": "2^3S", "label": "estimates; rule in the docstring of recoil_e6_vi.py (run 16)", "rule_outcome": note,
           "rows": {str(o): {"N": rows[o]["N"], "seconds": rows[o]["seconds"],
                             "Q40": _g(q[o]["Q40"], 15), "Q41": _g(q[o]["Q41"], 15), "X": _g(q[o]["X"], 15),
                             "M4": _g(q[o]["M4"], 15), "P4_direct": _g(q[o]["P4_direct"], 15),
                             "P4_laplacian": _g(q[o]["P4_laplacian"], 15), "E4_direct": _g(q[o]["E4_direct"], 15),
                             "hellmann_feynman": float(q[o]["hellmann_feynman"]),
                             "norm_cartesian": float(q[o]["norm_cartesian"]), "norm_laplacian": float(q[o]["norm_laplacian"]),
                             "Q27_cartesian": _g(q[o]["Q27_cartesian"], 15), "Q27_laplacian": _g(q[o]["Q27_laplacian"], 15),
                             "scaling_error": {k: float(v) for k, v in q[o]["scaling_error"].items()}}
                    for o in sorted(rows)},
           "stored_rows": {str(o): {"A": _g(stored[o]["A"], 16), "S4": _g(stored[o]["S4"], 16),
                                    "P4_reduced": _g(stored[o]["P4_reduced"], 16)} for o in sorted(stored)}}
    if res is None:
        lines += ["", f"NO value: {note}"]
    else:
        khz = _m(sp.N(fm.mhz_per_unit(6) / fm.MASS_RATIO, 30)) * 1000
        u = res["u"]
        out["values"] = {"E_vi": _g(res["E_vi"], 16), "A": _g(res["A"], 16), "delta_M_E4": _g(res["dE4"], 14),
                         "S4": _g(res["S4"], 16), "M4": _g(res["M4"], 14), "X4": _g(res["X4"], 16), "X": _g(res["X"], 16),
                         "Q40": _g(res["Q40"], 14), "Q41": _g(res["Q41"], 14), "E_vi_kHz": _g(res["E_vi"] * khz, 12)}
        out["u"] = {"E_vi": _g(u["E_vi"], 3), "A": _g(u["A"], 3), "delta_M_E4": _g(u["dE4"], 3), "S4": _g(u["S4"], 3),
                    "M4": _g(u["M4"], 3), "X4": _g(mp.mpf(Z_HE) / 2 * u["X"], 3), "X": _g(u["X"], 3),
                    "Q40": _g(u["Q40"], 3), "Q41": _g(u["Q41"], 3), "E_vi_kHz": _g(u["E_vi"] * khz, 3)}
        # added after the rule (see the end of the docstring): the m alpha^4 recoil row in MHz
        s4_ion, x4_ion = delta_m_e4_hydrogenic_1s()
        if sp.simplify(s4_ion + x4_ion) != 0:
            raise ArithmeticError("delta_M E4 of the hydrogen-like 1s state is not zero")
        mhz4 = _m(sp.N(fm.mhz_per_unit(4) / fm.MASS_RATIO, 30))
        out["values"]["E41_MHz"] = _g(res["dE4"] * mhz4, 14)
        out["u"]["E41_MHz"] = _g(u["dE4"] * mhz4, 3)
        out["u_terms"] = {k: {n: _g(v, 3) for n, v in d.items()} for k, d in res["terms"].items()}
        out["new_terms"] = {k: _g(v, 14) for k, v in res["new_terms"].items()}
        out["inputs"] = {"stored_omega": res["stored_top"], "stored_omega_below": res["stored_below"],
                         "delta_M_E": _g(stored[res["stored_top"]]["dE"], 20)}
        lines += ["", f"value by the rule ({note}); u in brackets",
                  f"A           = {_g(res['A'], 14)} ({_g(u['A'], 3)})",
                  f"Q40         = {_g(res['Q40'], 12)} ({_g(u['Q40'], 3)})",
                  f"Q41         = {_g(res['Q41'], 12)} ({_g(u['Q41'], 3)})",
                  f"S4          = {_g(res['S4'], 14)} ({_g(u['S4'], 3)})",
                  f"M4          = {_g(res['M4'], 12)} ({_g(u['M4'], 3)})",
                  f"X4 = -X     = {_g(res['X4'], 14)} ({_g(mp.mpf(Z_HE) / 2 * u['X'], 3)})",
                  f"delta_M E4  = {_g(res['dE4'], 12)} ({_g(u['dE4'], 3)})",
                  f"E_vi        = {_g(res['E_vi'], 14)} ({_g(u['E_vi'], 3)}) alpha^6 m^2/M = {_g(res['E_vi'] * khz, 9)} kHz ({_g(u['E_vi'] * khz, 3)})",
                  "", "added after the rule: the m alpha^4 recoil row, helium minus He+(1s) (the ion's term is exactly zero)",
                  f"E^(4,1)     = delta_M E4 * m alpha^4 (m/M) = {_g(res['dE4'] * mhz4, 10)} MHz ({_g(u['dE4'] * mhz4, 3)})"]
    out_json.write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines) + "\n"
    out_txt.write_text(text)
    sys.stdout.write(text)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omega", type=int)
    ap.add_argument("--out")
    ap.add_argument("--assemble", action="store_true")
    args = ap.parse_args()
    if args.omega is not None:
        row = compute_row(args.omega)
        out = pathlib.Path(args.out) if args.out else ROW_DIR / f"o{args.omega}.json"
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(row, indent=1) + "\n")
    if args.assemble:
        assemble()


if __name__ == "__main__":
    main()
