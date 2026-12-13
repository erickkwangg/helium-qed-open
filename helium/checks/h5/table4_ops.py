"""Task H5: the PYP21 Table 4 operators not computed in H3, for 2³S and 2³P (exploratory, D-003).

Operators: PYP21 = arXiv:2103.01037v2, Table 4 (hea7lamb_v2.tex lines 760-835). All values are
**estimates** (double-precision quadrature of a finite variational wave function). Real wave
functions, p = −i∇, so a bilinear ⟨Ψ|A^i K^ij B^j|Ψ⟩ with first-order A, B is ∫ (∂_A Ψ) K (∂_B Ψ),
and with second-order A, B it is ∫ (∂∂Ψ) K (∂∂Ψ) (the factors (−i)² cancel in pairs).
P states are averaged over the three components m.

Three groups:
1. bulk_operators: integrands built from Ψ, ∇Ψ and the Hessian (helium/wavefunctions/hessian.py)
   on quadrature.symmetric_rule (resolves r1 → 0 and r2 → 0 alike; the triangle rule alone does not
   resolve r2 → 0, which H5 kernels such as 1/(r1² r2) need),
   on the triangle rule of quadrature.py (outer variable r12).
2. nucleus_operators: Q56 = 1/r1³ and Q57 = 1/r1⁴ with the definitions of PYP21r appendix E as
   C4a's checklist states them (lines 2755 and 2760 of arXiv:2012.00503v2):
     Q56 = lim_a [∫_a f/r dr + f(0)(γ + ln a)],
     Q57 = lim_a [∫_a f/r² dr − f(0)/a + f′(0)(γ + ln a)],
   f(r1) the angular-integrated density around the nucleus (shell function with outer variable r1).
3. contact_operators (r1 = 0): Q4 = 4πδ³(r1) p2², Q51 = 4π p1 δ³(r1) p1 with C4a's L = 0 rule
   (the cusp term −Zψ(0, r2) r̂1 of ∇1ψ dropped: the angular average of ∇1ψ at r1 = 0), and
   f(0), f′(0) for group 2. Q31 = 4π δ³(r1) p1·p2 is the angular average at r1 → 0 of
   −Ψ ∇1·∇2Ψ, from the Hessian at r1 = ε, extrapolated to ε = 0.
Not computed: Q40 = p1²p2²P², Q41 and none other (Q40 and Q41 need third derivatives).
"""

import math
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
import quadrature as qd  # noqa: E402
from hessian import Evaluator2, PARTIALS, cartesian_derivatives  # noqa: E402

GAMMA = qd.EULER_GAMMA
EPS3 = np.zeros((3, 3, 3))
EPS3[0, 1, 2] = EPS3[1, 2, 0] = EPS3[2, 0, 1] = 1
EPS3[0, 2, 1] = EPS3[2, 1, 0] = EPS3[1, 0, 2] = -1


def _dot(a, b):
    return np.einsum("ni,ni->n", a, b)


def bulk_integrands(psi, grad, hess, r1, r2, r):
    """Integrands of the Table 4 operators (averaged over components), at the given points."""
    nc = psi.shape[1]
    v1, v2, vr = qd.frame(r1, r2, r)
    g1, g2 = grad[:, :, :3], grad[:, :, 3:]
    gR, gr = g1 + g2, 0.5 * (g1 - g2)
    lap1 = np.einsum("nmii->nm", hess[:, :, :3, :3])
    lap2 = np.einsum("nmii->nm", hess[:, :, 3:, 3:])
    Hm = hess[:, :, :3, 3:]        # ∂1i ∂2j
    H22 = hess[:, :, 3:, 3:]
    rho = (psi**2).sum(1) / nc
    d1r, d2r, d12 = _dot(v1, vr), _dot(v2, vr), _dot(v1, v2)
    ur = vr / r[:, None]

    def avg(x):
        return x.sum(1) / nc

    def quad_form(a, K, b):        # Σ_m a_m^i K^ij b_m^j, K per point (n, 3, 3)
        return avg(np.einsum("nmi,nij,nmj->nm", a, K, b))

    eye = np.eye(3)[None]
    out = {
        "norm": rho,
        "Q8": rho / r**2,
        "Q11": rho / r1**2,
        "Q12": rho / (r1 * r2),
        "Q13": rho / (r1 * r),
        "Q14": rho / (r1 * r2 * r),
        "Q15": rho / (r1**2 * r2),
        "Q16": rho / (r1**2 * r),
        "Q17": rho / (r1 * r**2),
        "Q19": rho * d1r / (r1**3 * r**2),
        "Q20": rho * (d1r * d2r - 3 * r**2 * d12) / (r1**3 * r2**3 * r),
        "Q21": avg((g2**2).sum(2)) / r1**2,
        "Q22": avg((g1**2).sum(2)) / r1**2,
        "Q23": avg((g1**2).sum(2)) / r**2,
        "Q32": rho * d12 / (r1**3 * r2**3),
        "Q33": avg((g1 * g2).sum(2)),
        "Q34": avg((gR**2).sum(2)) / r1,
        "Q35": avg((gR**2).sum(2)) / r,
        "Q36": avg((gR**2).sum(2)) / r1**2,
        "Q37": avg((gR**2).sum(2)) / (r1 * r2),
        "Q38": avg((gR**2).sum(2)) / (r1 * r),
        "Q39": avg((gR**2).sum(2)) / r**2,
        "Q47": rho * d12 / (r1**3 * r2**2),
        "Q48": rho * (r1**2 * d1r - 3 * r1**2 * d1r) / (r1**4 * r**3),
        "Q49": rho * (d12 * d2r - 3 * r2**2 * d1r) / (r1**3 * r2 * r**3),
        "Q27": avg(lap1 * lap2),
        "Q28": avg(lap1 * lap2) / r1,
        "T_check": 0.5 * avg((grad**2).sum(2)),
    }
    # Q24 = p1^i (r^i r^j + δ^ij r²)/(r1 r³) p2^j
    K24 = (vr[:, :, None] * vr[:, None, :] + (r**2)[:, None, None] * eye) / (r1 * r**3)[:, None, None]
    out["Q24"] = quad_form(g1, K24, g2)
    # Q26 = p2^k (r1^i/r1³)(δ^jk r^i/r − δ^ik r^j/r − δ^ij r^k/r − r^i r^j r^k/r³) p2^j
    c = 1 / (r1**3 * r)
    K26 = ((d1r * c)[:, None, None] * eye
           - c[:, None, None] * (v1[:, :, None] * vr[:, None, :] + vr[:, :, None] * v1[:, None, :])
           - (d1r * c / r**2)[:, None, None] * vr[:, :, None] * vr[:, None, :])
    # index order: K26[n, k, j]  (v1_k vr_j term is the δ^ik r^j one; vr_k v1_j the δ^ij r^k one)
    out["Q26"] = quad_form(g2, K26, g2)
    # Q50: as Q26 with r⃗ → r⃗2 inside the bracket
    c50 = 1 / (r1**3 * r2)
    K50 = ((d12 * c50)[:, None, None] * eye
           - c50[:, None, None] * (v1[:, :, None] * v2[:, None, :] + v2[:, :, None] * v1[:, None, :])
           - (d12 * c50 / r2**2)[:, None, None] * v2[:, :, None] * v2[:, None, :])
    out["Q50"] = quad_form(g2, K50, g2)
    # Q29 = (p1 × p2)(1/r)(p1 × p2): c_k = ε_kij ∂1i ∂2j Ψ
    cross = np.einsum("kij,nmij->nmk", EPS3, Hm)
    out["Q29"] = avg((cross**2).sum(2)) / r
    # Q30 = p1^k p2^l (−δ^jl r^i r^k/r³ − δ^ik r^j r^l/r³ + 3 r^i r^j r^k r^l/r⁵) p1^i p2^j
    a = np.einsum("nmkj,nk->nmj", Hm, vr)      # Σ_k H_kj r_k
    b = np.einsum("nmij,nj->nmi", Hm, vr)      # Σ_j H_ij r_j
    rHr = np.einsum("nmij,ni,nj->nm", Hm, vr, vr)
    out["Q30"] = avg(-(a**2).sum(2) / r[:, None] ** 3 - (b**2).sum(2) / r[:, None] ** 3 + 3 * rHr**2 / r[:, None] ** 5)
    # Q42 = p1^i (r1^i r1^j + δ^ij r1²)/r1⁴ P^j ;  Q43: the same tensor over r1³ r2
    T1 = v1[:, :, None] * v1[:, None, :] + (r1**2)[:, None, None] * eye
    out["Q42"] = quad_form(g1, T1 / (r1**4)[:, None, None], gR)
    out["Q43"] = quad_form(g1, T1 / (r1**3 * r2)[:, None, None], gR)
    # Q44 = p1^i p2^k (r1^i r1^j + δ^ij r1²)/r1³ p2^k P^j : left ∂1i∂2k Ψ, right ∂2k(∂1j + ∂2j) Ψ
    right = np.transpose(Hm, (0, 1, 3, 2)) + H22    # [n, m, k, j] = ∂2k ∂1j + ∂2k ∂2j
    out["Q44"] = avg(np.einsum("nmik,nij,nmkj->nm", Hm, T1 / (r1**3)[:, None, None], right))
    # Q45 = p2^i (r^i r^j + δ^ij r²)(r1^j r1^k + δ^jk r1²)/(r1³ r³) P^k
    Tr = vr[:, :, None] * vr[:, None, :] + (r**2)[:, None, None] * eye
    out["Q45"] = quad_form(g2, np.einsum("nij,njk->nik", Tr, T1) / (r1**3 * r**3)[:, None, None], gR)
    # Q46 = p1^i (r1^i r1^j + δ^ij r1²)(r2^j r2^k + δ^jk r2²)/(r1³ r2³) p2^k
    T2 = v2[:, :, None] * v2[:, None, :] + (r2**2)[:, None, None] * eye
    out["Q46"] = quad_form(g1, np.einsum("nij,njk->nik", T1, T2) / (r1**3 * r2**3)[:, None, None], g2)
    # Q64 = p^i (δ^ij r² − 3 r^i r^j)/r⁵ p^j  (spherical prescription at r = 0: shells of r first)
    out["Q64"] = avg((gr**2).sum(2) - 3 * np.einsum("nmi,ni->nm", gr, ur) ** 2) / r**3
    return out


def bulk_operators(state, n=12, rmax=90.0, chunk=4000):
    ev = Evaluator2(state.float_coefficients())
    # symmetric rule: kernels here are singular at r2 = 0 as well as at r1 = 0
    r1, r2, r, w, idx, ro, wo = qd.symmetric_rule(n, rmax)
    sums = {}
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, grad, hess = cartesian_derivatives(ev, state.sym, r1[sl], r2[sl], r[sl])
        for k, v in bulk_integrands(psi, grad, hess, r1[sl], r2[sl], r[sl]).items():
            sums[k] = sums.get(k, 0.0) + float(np.sum(w[sl] * v))
    norm = sums.pop("norm")
    res = {k: v / norm for k, v in sums.items()}
    res["norm_quadrature"] = norm
    return res


# ------------------------------------------------------------------------------------------------
def _radial_rule(n=24):
    return qd._composite(0.0, 120.0, (0.05, 0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 15.0, 25.0, 40.0, 60.0, 90.0), n)


def contact_operators(state, n=24):
    """Q4, Q51, f(0) (= Q1) and f′(0) at r1 = 0, by 1D quadrature in r = r2. Normalized by 2π² s."""
    ev = Evaluator2(state.float_coefficients())
    r, w = _radial_rule(n)
    zero = np.zeros_like(r)
    A = ev(zero, r, r)          # F and partials at (0, r, r)
    B = ev(r, zero, r)          # F and partials at (r, 0, r)
    P = {name: j for j, name in enumerate(PARTIALS)}
    norm = 2 * math.pi**2 * float(state.s.mid())
    pref = 16 * math.pi**2 / norm   # 4π · ∫ d³r2 = 4π · 4π ∫ r² dr
    if state.sym == "S":
        g = A[:, P[""]] - B[:, P[""]]                                   # Ψ(0, r)
        gp = A[:, P["2"]] + A[:, P["12"]] - B[:, P["1"]] - B[:, P["12"]]  # d/dr Ψ(0, r)
        psi1 = A[:, P["1"]] - B[:, P["2"]]                              # ∂Ψ/∂r1 at r1 = 0
        psi12 = A[:, P["12"]] - B[:, P["12"]]                           # ∂Ψ/∂r12 at r1 = 0
        D = g**2
        D4 = gp**2                            # |∇2 Ψ(0, r2)|² = (dg/dr)²
        D51 = psi12**2                        # angular average of ∇1Ψ is −Ψ_12 r̂2
        Dp = 2 * g * psi1                     # angular average of ∂(Ψ²)/∂r1 at r1 = 0
    else:
        G = B[:, P[""]]                       # Ψ_m(0, r2) = −r2_m G
        Gp = B[:, P["1"]] + B[:, P["12"]]     # dG/dr
        F0 = A[:, P[""]]                      # F(0, r, r)
        G12 = B[:, P["12"]]                   # ∂G/∂r12 at r1 = 0 (G(r1, r2, r12) = F(r2, r1, r12))
        G1 = B[:, P["2"]]                     # ∂G/∂r1 at r1 = 0
        D = r**2 * G**2 / 3
        D4 = (3 * G**2 + 2 * r * G * Gp + r**2 * Gp**2) / 3
        D51 = (3 * F0**2 + 2 * r * F0 * G12 + r**2 * G12**2) / 3
        Dp = 2 * r**2 * G * G1 / 3
    integ = lambda D_: float(np.sum(w * r**2 * D_)) * pref  # noqa: E731
    return {"Q1_contact": integ(D), "Q4": integ(D4), "Q51": integ(D51), "f1_nucleus": integ(Dp)}


def q31(state, eps=(2e-4, 1e-4), n_r=24, n_angle=32):
    """Q31 = 4π ⟨δ³(r1) p1·p2⟩ = −4π ∫ d³r2 Ψ(0, r2) ⟨∇1·∇2 Ψ⟩_angles(r1 → 0), linear extrapolation in ε."""
    ev = Evaluator2(state.float_coefficients())
    r, w = _radial_rule(n_r)
    x, wx = qd._gl(n_angle)
    norm = 2 * math.pi**2 * float(state.s.mid())
    vals = []
    for e in eps:
        R2 = np.repeat(r, n_angle)
        C = np.tile(x, r.size)
        R1 = np.full(R2.shape, e)
        R12 = np.sqrt(R1**2 + R2**2 - 2 * R1 * R2 * C)
        psi, grad, hess = cartesian_derivatives(ev, state.sym, R1, R2, R12)
        mixed = np.einsum("nmii->nm", hess[:, :, :3, 3:])
        # Ψ(0, r2): use the r1 = ε value (error O(ε), removed by the extrapolation)
        prod = (psi * mixed).sum(1) / psi.shape[1]
        ang = (prod.reshape(r.size, n_angle) * wx).sum(1) / 2
        vals.append(-16 * math.pi**2 * float(np.sum(w * r**2 * ang)) / norm)
    return 2 * vals[1] - vals[0], vals


def nucleus_operators(state, f0, f1, n=12, rmax=90.0, chunk=20000):
    """Q56 and Q57 (PYP21r app. E definitions) from the shell function around the nucleus."""
    ev = qd.Evaluator(state.float_coefficients())
    mid, inner, outer, w, idx, ro, wo = qd.triangle_rule(n, rmax)
    r1, r, r2 = outer, mid, inner     # roles: outer variable is r1 here
    h = np.zeros(ro.size)
    norm = 0.0
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        loc = qd.local_quantities(ev, state.sym, r1[sl], r2[sl], r[sl])
        h += np.bincount(idx[sl], weights=w[sl] * loc["rho"], minlength=ro.size)
        norm += float(np.sum(w[sl] * loc["rho"]))
    f = h / wo / norm / ro**2          # f(r1) = ∫ dΩ1 ∫ d³r2 ρ, normalized
    inner_ = ro < 1.0
    q56 = float(np.sum(wo * np.where(inner_, (f - f0) / ro, f / ro))) + f0 * GAMMA
    q57 = float(np.sum(wo * np.where(inner_, (f - f0 - f1 * ro) / ro**2, f / ro**2))) - f0 + f1 * GAMMA
    win = (ro > 1e-3) & (ro < 0.05)
    fit = np.polyfit(ro[win], f[win], 3)
    return {"Q56": q56, "Q57": q57, "f0_fit": float(fit[-1]), "f1_fit": float(fit[-2])}
