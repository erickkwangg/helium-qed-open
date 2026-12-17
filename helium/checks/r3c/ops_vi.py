"""R3c (blind checker), run 23: <Q_i> for the operators that are new in PYP16's E_vi (NOTES.md 8an). Own code.

PYP16 = arXiv:1610.04060v1 (`herecoil.tex`): operator column of table `oprsQ2` and eq. label `Evi` (as printed in
pyp16_ev.Q_TEXT and pyp16_ev.EVI). Every number from this file is an estimate (double-precision quadrature on variational
wave functions). Notation: psi(r1_vec, r2_vec) = Psi(r1, r2, r) real (2³S, triplet), p = -i grad, P = p1 + p2,
r_vec = r1_vec - r2_vec, n1 = r1_vec/r1, n2 = r2_vec/r2, n = r_vec/r, g1 = grad_1 psi, g2 = grad_2 psi, gP = g1 + g2.

Expectation values as integrals (my reading; each operator is a product of commuting momenta and functions):
  <p^i g^ij(x) q^j>        = int (d_i psi) g^ij (d'_j psi)  for single momenta p, q (the factors -i, +i cancel), so
  Q33 = <p1.p2>            = int g1.g2,      Q34..Q39 = <P f P> = int f |gP|^2  (f = 1/r1, 1/r, 1/r1^2, 1/(r1 r2), 1/(r1 r),
                                                                                1/r^2),
  Q42, Q43, Q45, Q46, Q50  = int (d psi)^T G (d' psi) with the printed tensors G;
  Q41 = <P^2 p1^i a^ij(r) p2^j>    = sum_k int (d1i phi_k) a^ij (d2j phi_k),  phi_k = (d1k + d2k) psi,  a = (r^i r^j + d^ij r^2)/r^3
                                     (P commutes with a(r), p1 and p2, so P^2 X = P^k X P^k);
  Q44 = <p1^i p2^k c^ij(r1) p2^k P^j> = int (d1i d2k psi) c^ij (d2k (d1j + d2j) psi),  c = (r1^i r1^j + d^ij r1^2)/r1^3;
  Q40 = <p1^2 p2^2 P^2>    = sum_ijk int T_ijk^2,  T_ijk = d1i d2j phi_k (all three commute; the form is finite for psi with
                             cusps: at most two derivatives in r1 or in r2 act on the cusp, and P does not act on r).
  T_ijk uses phi_k = f1 n1^k + f2 n2^k with f1 = Psi_1(r1, r2, r), f2 = Psi_2(r1, r2, r) (P r_vec = 0), so
      T_ijk = A[f1]_ij n1_k + (d2j f1)(d_ik - n1_i n1_k)/r1 + A[f2]_ij n2_k + (d1i f2)(d_jk - n2_j n2_k)/r2,
  A[f]_ij = d1i d2j f, from ops.cartesian applied to the partials of f1, f2 (third partials of Psi).
  Q31 = <4 pi delta^3(r1) p1.p2>: delta^3(r1) sets r1 = 0 with the direction of r1_vec averaged; there
      avg(grad1.grad2 psi) = -(Psi_2r + Psi_rr + 2 Psi_r / r2) at (0, r2, r2), so with g0(rho) = Psi(0, rho, rho),
      <Q31> = (16 pi^2/norm) int rho^2 g0 [Psi_2r + Psi_rr + 2 Psi_r/rho](0, rho, rho) d rho      (form A)
            = -(16 pi^2/norm) int rho^2 g0'(rho) Psi_r(0, rho, rho) d rho                            (form B: by parts in rho).

Second forms by integration by parts (used as checks of the quadrature, `byparts` keys; boundary terms vanish):
  Q32 = int (1/r1) (r2_vec . grad_1 psi^2)/r2^3        (r1.r2/(r1^3 r2^3) = -grad_1(1/r1) . r2_vec/r2^3),
  Q47 = int (1/r1) (r2_vec . grad_1 psi^2)/r2^2,
  Q48 = int (1/r) T48 . grad_2 psi^2 with T48 = -r1^i (r1^i r1^j - 3 d^ij r1^2)/r1^4  (r_vec/r^3 = grad_2 (1/r); div_2 T48 = 0),
  Q49 = -int (1/r) T49 . grad_2 psi^2, T49^j = r1^i (r2^i r2^j - 3 d^ij r2^2)/(r1^3 r2)   (div_2 T49 = 0, checked in SymPy),
  Q35, Q39 (f = f(r)): int f |gP|^2 = -int f psi (grad_P^2 psi)   (grad_P f = 0),
  Q34, Q37, Q38:       int f |gP|^2 = -int psi [(grad_P f).gP + f grad_P^2 psi];
  Q36 (f = 1/r1^2):    the same plus the flux through a small sphere at r1 = 0, which does not vanish for 1/r1^2:
                       B36 = -(16 pi^2/norm) int rho^2 g0 Psi_1(0, rho, rho) d rho  (`q31_terms`); Q36 = bp36 + B36.
"""
import math
from math import comb

import numpy as np

import ops

KEYMAP = {"0": (0, 0, 0), "1": (1, 0, 0), "2": (0, 1, 0), "r": (0, 0, 1), "11": (2, 0, 0), "22": (0, 2, 0),
          "rr": (0, 0, 2), "12": (1, 1, 0), "1r": (1, 0, 1), "2r": (0, 1, 1)}
MULTI = [(a, b, c) for a in range(4) for b in range(4) for c in range(4) if a + b + c <= 3]


def _deriv(C, a, b, c):
    for axis, n in ((0, a), (1, b), (2, c)):
        for _ in range(n):
            C = ops._dtensor(C, axis)
    return C


def F_partials3(state, r1, r2, r):
    """Partials d^a/dr1^a d^b/dr2^b d^c/dr^c of F (a + b + c <= 3) at the points: dict (a, b, c) -> array."""
    out = {m: np.zeros_like(r1) for m in MULTI}
    for al, be, C in state["groups"]:
        stack = np.stack([_deriv(C, *m) for m in MULTI])
        Pv = dict(zip(MULTI, ops._poly_eval(stack, r1, r2, r)))
        E = np.exp(-al * r1 - be * r2)
        for (a, b, c) in MULTI:
            s = np.zeros_like(r1)
            for a2 in range(a + 1):
                for b2 in range(b + 1):
                    s = s + comb(a, a2) * comb(b, b2) * (-al) ** (a - a2) * (-be) ** (b - b2) * Pv[(a2, b2, c)]
            out[(a, b, c)] += E * s
    return out


def psi_partials3(state, r1, r2, r):
    """Partials of Psi(r1, r2, r) = F(r1, r2, r) - F(r2, r1, r), all orders <= 3."""
    A = F_partials3(state, r1, r2, r)
    B = F_partials3(state, r2, r1, r)
    return {(a, b, c): A[(a, b, c)] - B[(b, a, c)] for (a, b, c) in MULTI}


def _keyed(P, shift):
    return {k: P[(m[0] + shift[0], m[1] + shift[1], m[2] + shift[2])] for k, m in KEYMAP.items()}


NAMES_VI = ["norm", "Q32", "Q33", "Q34", "Q35", "Q36", "Q37", "Q38", "Q39", "Q40", "Q41", "Q42", "Q43", "Q44", "Q45",
            "Q46", "Q47", "Q48", "Q49", "Q50",
            "bp32", "bp47", "bp48", "bp49", "bp34", "bp35", "bp36", "bp37", "bp38", "bp39"]


def integrands_vi(state, r1, r2, r):
    P3 = psi_partials3(state, r1, r2, r)
    psi, g, H, v1, v2, vr = ops.cartesian(_keyed(P3, (0, 0, 0)), r1, r2, r)
    _, gf1, Hf1, _, _, _ = ops.cartesian(_keyed(P3, (1, 0, 0)), r1, r2, r)
    _, gf2, Hf2, _, _, _ = ops.cartesian(_keyed(P3, (0, 1, 0)), r1, r2, r)
    dot = lambda a, b: np.einsum("mi,mi->m", a, b)
    g1, g2 = g[:, 0:3], g[:, 3:6]
    gP = g1 + g2
    n1 = v1 / r1[:, None]
    n2 = v2 / r2[:, None]
    n = vr / r[:, None]
    I3 = np.eye(3)[None]
    rho = psi * psi
    P2psi = (np.trace(H[:, 0:3, 0:3], axis1=1, axis2=2) + np.trace(H[:, 3:6, 3:6], axis1=1, axis2=2)
             + 2 * np.trace(H[:, 0:3, 3:6], axis1=1, axis2=2))          # (grad_1 + grad_2)^2 psi
    gP2 = dot(gP, gP)
    out = {"norm": rho, "Q32": rho * dot(v1, v2) / (r1 ** 3 * r2 ** 3), "Q33": dot(g1, g2)}
    fs = {"Q34": 1 / r1, "Q35": 1 / r, "Q36": 1 / r1 ** 2, "Q37": 1 / (r1 * r2), "Q38": 1 / (r1 * r), "Q39": 1 / r ** 2}
    for k, f in fs.items():
        out[k] = f * gP2
    # Q40
    A1 = Hf1[:, 0:3, 3:6]
    A2 = Hf2[:, 0:3, 3:6]
    Pn1 = (I3 - n1[:, :, None] * n1[:, None, :]) / r1[:, None, None]
    Pn2 = (I3 - n2[:, :, None] * n2[:, None, :]) / r2[:, None, None]
    T = (np.einsum("mij,mk->mijk", A1, n1) + np.einsum("mj,mik->mijk", gf1[:, 3:6], Pn1)
         + np.einsum("mij,mk->mijk", A2, n2) + np.einsum("mi,mjk->mijk", gf2[:, 0:3], Pn2))
    out["Q40"] = np.einsum("mijk,mijk->m", T, T)
    # Q41
    B1 = H[:, 0:3, 0:3] + H[:, 0:3, 3:6]          # B1[i, k] = d1i phi_k
    B2 = H[:, 3:6, 0:3] + H[:, 3:6, 3:6]          # B2[j, k] = d2j phi_k
    a_r = (n[:, :, None] * n[:, None, :] + I3) / r[:, None, None]
    out["Q41"] = np.einsum("mik,mij,mjk->m", B1, a_r, B2)
    # Q42, Q43: p1^i (r1^i r1^j + d^ij r1^2) / (r1^4 or r1^3 r2) P^j
    b1 = n1[:, :, None] * n1[:, None, :] + I3     # (r1^i r1^j + d^ij r1^2)/r1^2
    g1b1gP = np.einsum("mi,mij,mj->m", g1, b1, gP)
    out["Q42"] = g1b1gP / r1 ** 2
    out["Q43"] = g1b1gP / (r1 * r2)
    # Q44: p1^i p2^k c^ij(r1) p2^k P^j, c = b1 / r1
    Amix = H[:, 0:3, 3:6]                         # Amix[i, k] = d1i d2k psi
    out["Q44"] = np.einsum("mik,mij,mkj->m", Amix, b1, B2) / r1
    # Q45: p2^i (r^i r^j + d^ij r^2)(r1^j r1^k + d^jk r1^2)/(r1^3 r^3) P^k
    bn = n[:, :, None] * n[:, None, :] + I3
    out["Q45"] = np.einsum("mi,mij,mjk,mk->m", g2, bn, b1, gP) / (r1 * r)
    # Q46: p1^i (r1^i r1^j + d^ij r1^2)(r2^j r2^k + d^jk r2^2)/(r1^3 r2^3) p2^k
    b2 = n2[:, :, None] * n2[:, None, :] + I3
    out["Q46"] = np.einsum("mi,mij,mjk,mk->m", g1, b1, b2, g2) / (r1 * r2)
    # Q47 .. Q49 (multiplicative), contracted as printed
    r1r = dot(v1, vr)
    r1r2 = dot(v1, v2)
    rr2 = dot(vr, v2)
    out["Q47"] = rho * r1r2 / (r1 ** 3 * r2 ** 2)
    out["Q48"] = rho * (r1 ** 2 * r1r - 3 * r1 ** 2 * r1r) / (r1 ** 4 * r ** 3)
    out["Q49"] = rho * (r1r2 * rr2 - 3 * r2 ** 2 * r1r) / (r1 ** 3 * r2 * r ** 3)
    # Q50: p2^k r1^i/r1^3 (d^jk r2^i/r2 - d^ik r2^j/r2 - d^ij r2^k/r2 - r2^i r2^j r2^k/r2^3) p2^j
    g2r1, g2r2 = dot(g2, v1), dot(g2, v2)
    out["Q50"] = (dot(g2, g2) * r1r2 - 2 * g2r1 * g2r2 - r1r2 * g2r2 ** 2 / r2 ** 2) / (r1 ** 3 * r2)
    # second forms (by parts)
    grho1 = 2 * psi[:, None] * g1
    grho2 = 2 * psi[:, None] * g2
    out["bp32"] = dot(v2, grho1) / (r1 * r2 ** 3)
    out["bp47"] = dot(v2, grho1) / (r1 * r2 ** 2)
    T48 = -(r1 ** 2)[:, None] * v1 * (1 - 3) / r1[:, None] ** 4      # -r1^i (r1^i r1^j - 3 d^ij r1^2)/r1^4 = 2 r1^j / r1^2
    out["bp48"] = dot(T48, grho2) / r
    T49 = (r1r2[:, None] * v2 - 3 * (r2 ** 2)[:, None] * v1) / (r1 ** 3 * r2)[:, None]
    out["bp49"] = -dot(T49, grho2) / r
    out["bp35"] = -psi * P2psi / r
    out["bp39"] = -psi * P2psi / r ** 2
    # grad_P f for f(r1, r2): (df/dr1) n1 + (df/dr2) n2
    gPf = {"bp34": (-1 / r1 ** 2, 0 * r1, 1 / r1), "bp36": (-2 / r1 ** 3, 0 * r1, 1 / r1 ** 2),
           "bp37": (-1 / (r1 ** 2 * r2), -1 / (r1 * r2 ** 2), 1 / (r1 * r2)),
           "bp38": (-1 / (r1 ** 2 * r), 0 * r1, 1 / (r1 * r))}
    for k, (d1, d2, f) in gPf.items():
        gradf = d1[:, None] * n1 + d2[:, None] * n2
        out[k] = -psi * (dot(gradf, gP) + f * P2psi)
    return out


def expectation_values_vi(state, quad, chunk=20000):
    r1, r2, r, w = quad
    tot = {k: 0.0 for k in NAMES_VI}
    for order in (0, 1):
        a, b = (r1, r2) if order == 0 else (r2, r1)
        for s in range(0, len(w), chunk):
            sl = slice(s, s + chunk)
            vals = integrands_vi(state, a[sl], b[sl], r[sl])
            for k in NAMES_VI:
                tot[k] += float(np.dot(w[sl], vals[k]))
    norm = tot["norm"]
    return {k: (v / norm if k != "norm" else v) for k, v in tot.items()}


def q31_terms(state, n=48):
    """<4 pi delta^3(r1) p1.p2> by forms A and B (module docstring), over the exact norm state['norm']."""
    x, w = ops._composite(ops.R_BREAKS, n)
    z = np.zeros_like(x)
    P = psi_partials3(state, z, x, x)       # Psi and its partials at (0, rho, rho)
    g0 = P[(0, 0, 0)]
    dg0 = P[(0, 1, 0)] + P[(0, 0, 1)]
    f = 16 * math.pi ** 2 / state["norm"]
    formA = f * float(np.dot(w, x * x * g0 * (P[(0, 1, 1)] + P[(0, 0, 2)] + 2 * P[(0, 0, 1)] / x)))
    formB = -f * float(np.dot(w, x * x * dg0 * P[(0, 0, 1)]))
    q1 = f * float(np.dot(w, x * x * g0 * g0))
    # boundary term of the by-parts form of Q36 at r1 -> 0: Q36 = bp36 + B36 (module docstring)
    b36 = -f * float(np.dot(w, x * x * g0 * P[(1, 0, 0)]))
    return {"Q31": formA, "Q31_formB": formB, "Q1": q1, "B36": b36}
