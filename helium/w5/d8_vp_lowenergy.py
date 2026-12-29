"""W5 stage D8, part 1: the low-energy (one-photon) alpha^7 m vacuum-polarization operators.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D8; section 7, VP3).
Derived here, in exact arithmetic, without using any printed helium coefficient:

  1. The Uehling moments: omega(t)/t = (alpha/pi) [m1 + m2 t + m3 t^2 + ...], t = q0^2 - |q|^2,
     with m_n = int_4^oo dk2 u(k2) / k2^(n+1) and the one-loop spectral function
     u(k2) = (1/3) sqrt(1 - 4/k2) (1 + 2/k2) (m = 1). Standard QED input (as PYP21r line 2061
     prints it; C8 checked its moments).
  2. The electron-electron part: the one-photon exchange amplitude between the two electrons with
     one Uehling insertion in the photon propagator (Feynman gauge), expanded to second order in
     the momenta with free Dirac spinors normalized to u^dagger u = 1 (the Breit reduction). The
     insertion delta D_{mu nu} = g_{mu nu} omega(t)/t is a polynomial in t, so the interaction is
     local in space and time and needs no retardation expansion; t = q0^2 - |q|^2 with q0 of order
     alpha^2, so only -|q|^2 is kept at this order.
  3. The same expansion with a static point nucleus in place of electron 2 (the electron-nucleus
     part), as a check of the method: it must give the Uehling potential's q^4 moment plus the
     Darwin term of its leading moment.

Then the triplet-centroid reduction. A local two-body kernel K(P, p, p') (p = (p1 - p2)/2,
p' = (p1' - p2')/2, P = p1 + p2 = p1' + p2') is a matrix element <p'|O|p>. For a spatial wave
function odd under r1 <-> r2 (every triplet state, phi(R, r = 0) = 0), the only terms of a kernel
quadratic in the momenta that survive are the bilinears p'^i p^j, which give <p^i delta^3(r) p^j>;
constants, P^i P^j, P^i p^j, P^i p'^j, p^i p^j and p'^i p'^j all give zero (each leaves phi or its
R-derivative at r = 0). For a centroid (2^3S, or the 2^3P fine-structure centroid) the traceless
parts of rank-2 spatial and spin tensors average to zero, so <p^i delta p^j> -> (1/3) delta^ij
<p delta p> and a two-electron spin matrix X -> Tr(P_T X)/3 with P_T the triplet projector.
The script checks this reduction against the rules PYP21r states (q^2 -> -2 p.p', P^2 delta -> 0,
sigma_1.sigma_2 -> 1 in 3-vector notation) on the derived kernel.

Units: m = 1, e^2 = 4 pi alpha. Energies are written as alpha^2 times an operator in momentum
units; in atomic units the alpha^7 m operator <p delta^3(r) p> carries the coefficient printed.

Output: helium/w5/d8_vp_lowenergy_output.txt and d8_vp_lowenergy.json (exact strings).
Run:  python helium/w5/d8_vp_lowenergy.py   (about 10 s)

This script compares nothing with a printed helium coefficient; compare_d8.py does that, after
this output is pushed.
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

# ------------------------------------------------------------------------------------------------
# 1. Uehling moments


def uehling_moments(nmax=3):
    """m_n = int_4^oo dt u(t)/t^(n+1), n = 1..nmax, exact (u is the one-loop spectral function)."""
    t = sp.symbols("t", positive=True)
    u = sp.Rational(1, 3) * sp.sqrt(1 - 4 / t) * (1 + 2 / t)
    out = []
    for n in range(1, nmax + 1):
        val = sp.integrate(u / t ** (n + 1), (t, 4, sp.oo))
        out.append(sp.nsimplify(sp.simplify(val)))
    return out


# ------------------------------------------------------------------------------------------------
# 2. Dirac algebra

I2 = sp.eye(2)
SIG = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
Z2 = sp.zeros(2)


def block(a, b, c, d):
    return sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))


GAMMA0 = block(I2, Z2, Z2, -I2)
GAMMA = [block(Z2, s, -s, Z2) for s in SIG]   # Dirac representation
ETA = sp.symbols("eta", positive=True)        # bookkeeping: every momentum carries one eta


def sdot(p):
    return sum((p[k] * SIG[k] for k in range(3)), Z2)


def spinor_matrix(p, order):
    """4x2 matrix whose columns are u(p, s) for s = up, down; normalized u^dagger u = 1; m = 1.

    p is a 3-list of real symbols; every component is scaled by ETA and the result is expanded to
    ETA^order.
    """
    pe = [ETA * c for c in p]
    p2 = sum(c ** 2 for c in pe)
    E = sp.sqrt(1 + p2)
    N = sp.sqrt((E + 1) / (2 * E))
    upper = N * I2
    lower = N * sdot(pe) / (E + 1)
    M = sp.Matrix(sp.BlockMatrix([[upper], [lower]]))
    return M.applyfunc(lambda x: sp.series(x, ETA, 0, order + 1).removeO())


def vertex(pf, pi, order):
    """2x2 spin matrices Gamma^mu = u(pf)^dagger gamma^0 gamma^mu u(pi), mu = 0..3, to ETA^order."""
    Uf = spinor_matrix(pf, order)
    Ui = spinor_matrix(pi, order)
    out = []
    for mu in range(4):
        g = GAMMA0 if mu == 0 else GAMMA[mu - 1]
        M = Uf.H * GAMMA0 * g * Ui
        M = M.applyfunc(lambda x: sp.expand(sp.series(sp.expand(x), ETA, 0, order + 1).removeO()))
        out.append(M)
    return out


def kron(A, B):
    return sp.Matrix(sp.kronecker_product(A, B))


def triplet_projector():
    s1s2 = sum((kron(SIG[k], SIG[k]) for k in range(3)), sp.zeros(4))
    return (3 * sp.eye(4) + s1s2) / 4, s1s2


# ------------------------------------------------------------------------------------------------
# 3. Kernels


def vec(name):
    return list(sp.symbols(f"{name}x {name}y {name}z", real=True))


def ee_kernel(m1, m2):
    """Electron-electron Uehling kernel delta V(p1, p2 -> p1', p2'), a 4x4 spin matrix, / alpha^2.

    delta V = e^2 (omega(t)/t) [J1^0 J2^0 - J1.J2], omega(t)/t = (alpha/pi)(m1 + m2 t), static
    t -> -|q|^2 (q0 of order alpha^2 is dropped), e^2 = 4 pi alpha; so delta V / alpha^2 =
    4 (m1 - m2 q^2) [J1^0 J2^0 - J1.J2], expanded to second order in the momenta.
    """
    p1, p2, p1f = vec("p1"), vec("p2"), vec("p1f")
    p2f = [p1[k] + p2[k] - p1f[k] for k in range(3)]   # momentum conservation
    q = [p1f[k] - p1[k] for k in range(3)]
    q2 = sum(c ** 2 for c in q)
    G1 = vertex(p1f, p1, 2)
    G2 = vertex(p2f, p2, 2)
    current = kron(G1[0], G2[0]) - sum((kron(G1[k], G2[k]) for k in (1, 2, 3)), sp.zeros(4))
    K = 4 * m1 * current - 4 * m2 * (ETA ** 2 * q2) * current
    K = K.applyfunc(lambda x: sp.expand(sp.series(sp.expand(x), ETA, 0, 3).removeO()))
    return K, (p1, p2, p1f, p2f, q)


def en_kernel(m1, m2, Z=sp.Symbol("Z", positive=True)):
    """Electron-nucleus Uehling kernel (static point nucleus of charge Z), a 2x2 spin matrix, / alpha^2.

    delta V = -Z e^2 (omega(t)/t) J^0 with t -> -|q|^2: delta V / alpha^2 = -4 Z (m1 - m2 q^2) J^0.
    """
    p, pf = vec("p"), vec("pf")
    q = [pf[k] - p[k] for k in range(3)]
    q2 = sum(c ** 2 for c in q)
    G = vertex(pf, p, 2)
    K = -4 * Z * m1 * G[0] + 4 * Z * m2 * (ETA ** 2 * q2) * G[0]
    K = K.applyfunc(lambda x: sp.expand(sp.series(sp.expand(x), ETA, 0, 3).removeO()))
    return K, (p, pf, q)


# ------------------------------------------------------------------------------------------------
# 4. Reductions


def to_relative(expr, p1, p2, p1f):
    """Rewrite in P, p, p' (P = p1 + p2, p = (p1 - p2)/2, p' = (p1' - p2')/2)."""
    P, pr, prf = vec("P"), vec("pr"), vec("prf")
    sub = {}
    for k in range(3):
        sub[p1[k]] = P[k] / 2 + pr[k]
        sub[p2[k]] = P[k] / 2 - pr[k]
        sub[p1f[k]] = P[k] / 2 + prf[k]
    return sp.expand(expr.subs(sub, simultaneous=True)), (P, pr, prf)


def triplet_centroid_pdp(scalar_kernel, P, pr, prf):
    """Coefficient c of <p delta^3(r) p> that a scalar quadratic kernel gives on a triplet centroid.

    Only the bilinears prf^i pr^j survive; isotropy gives (1/3) sum_i coeff(prf^i pr^i). Returns
    (c, dropped) where dropped is the part of the quadratic kernel that gives zero.
    """
    poly = sp.Poly(scalar_kernel, *(P + pr + prf))
    c = sp.Integer(0)
    kept = sp.Integer(0)
    for i in range(3):
        for j in range(3):
            cij = poly.coeff_monomial(prf[i] * pr[j])
            kept += cij * prf[i] * pr[j]
            if i == j:
                c += cij
    dropped = sp.expand(scalar_kernel - kept)
    return sp.nsimplify(c / 3), dropped


def check_dropped_vanish(dropped, P, pr, prf):
    """Every monomial left must be of a kind that vanishes on triplet states (see module docstring)."""
    poly = sp.Poly(dropped, *(P + pr + prf))
    bad = []
    for monom, coeff in poly.terms():
        deg_P = sum(monom[0:3])
        deg_p = sum(monom[3:6])
        deg_pf = sum(monom[6:9])
        # vanishing kinds: no p' at all, or no p at all (with or without P); a p'p bilinear is kept.
        if deg_p >= 1 and deg_pf >= 1:
            bad.append((monom, coeff))
        if deg_P + deg_p + deg_pf > 2:
            bad.append((monom, coeff))
    return bad


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    out("W5 stage D8, part 1: low-energy alpha^7 m vacuum-polarization operators (derived; no printed helium coefficient used)")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    out("")

    m1, m2, m3 = uehling_moments(3)
    out("1. Uehling moments m_n = int_4^oo dt u(t)/t^(n+1):")
    out(f"   m1 = {m1}, m2 = {m2}, m3 = {m3}")
    out("   so omega(t)/t = (alpha/pi)(m1 + m2 t + m3 t^2 + ...).")
    out("")

    # Leading-order kernels (eta^0)
    Kee, (p1, p2, p1f, p2f, q) = ee_kernel(m1, m2)
    PT, s1s2 = triplet_projector()
    tr = lambda X: sp.simplify((PT * X).trace() / 3)

    lead_ee = Kee.applyfunc(lambda x: x.coeff(ETA, 0))
    lead_ee_tr = tr(lead_ee)
    out("2. Electron-electron, leading order (eta^0), triplet spin average, / alpha^2:")
    out(f"   kernel = {lead_ee_tr}  (a constant kernel c is c delta^3(r) in coordinate space)")
    out(f"   expected from the moment alone, once: e^2 alpha m1/pi / alpha^2 = 4 m1 = {4 * m1}")
    assert sp.simplify(lead_ee_tr - 4 * m1) == 0
    out("   check passed: the leading term is (4/15) alpha^2 delta^3(r), counted once.")
    out("")

    # Order eta^1 must vanish after the triplet spin average? (single-sigma terms average out)
    o1 = Kee.applyfunc(lambda x: x.coeff(ETA, 1))
    out(f"   order eta^1 (triplet average): {sp.simplify(tr(o1))}")

    # Second order: split into spin-independent and spin-dependent parts first (for the record)
    o2 = Kee.applyfunc(lambda x: x.coeff(ETA, 2))
    o2_tr = sp.expand(tr(o2))
    spin_indep = sp.expand((o2.trace()) / 4)
    rel, (P, pr, prf) = to_relative(o2_tr, p1, p2, p1f)
    c_total, dropped = triplet_centroid_pdp(rel, P, pr, prf)
    bad = check_dropped_vanish(dropped, P, pr, prf)
    assert not bad, bad

    # split by origin: m1 part (Breit-type reduction of the leading moment) and m2 part (q^4 moment)
    Kee_m1, _ = ee_kernel(m1, 0)
    Kee_m2, _ = ee_kernel(0, m2)
    parts = {}
    for name, K in (("m1 (Darwin, current-current, spin-spin of the leading moment)", Kee_m1),
                    ("m2 (the q^4 moment, -|q|^2 term)", Kee_m2)):
        o2p = K.applyfunc(lambda x: x.coeff(ETA, 2))
        relp, _ = to_relative(sp.expand(tr(o2p)), p1, p2, p1f)
        cp, dp = triplet_centroid_pdp(relp, P, pr, prf)
        assert not check_dropped_vanish(dp, P, pr, prf)
        parts[name] = cp
    out("3. Electron-electron, second order in the momenta, triplet centroid:")
    for k, v in parts.items():
        out(f"   from {k}: {v} <p delta^3(r) p>")
    out(f"   total: H_VP^ee = {c_total} alpha^2 <p delta^3(r) p>   [= {sp.nsimplify(c_total)} = {float(c_total):.12f}]")
    assert sp.simplify(sum(parts.values()) - c_total) == 0
    out("")

    # Cross-check of the reduction against PYP21r's stated rules, applied to the same kernel:
    # write the spin-independent part and the sigma1.sigma2 part, then use q^2 -> -2 p.p',
    # P^2 delta -> 0, s1.s2 -> 1 (3-vector notation) on triplets.
    out("4. Cross-check of the triplet reduction (a second route on the same kernel):")
    # Decompose the 4x4 second-order matrix: X = A*1 + (B.s1) + (C.s2) + D^{ij} s1^i s2^j
    A = sp.expand(o2.trace() / 4)
    Dij = [[sp.expand((o2 * kron(SIG[i], SIG[j])).trace() / 4) for j in range(3)] for i in range(3)]
    Dscalar = sp.expand(sum(Dij[k][k] for k in range(3)) / 3)   # (1/3) D^kk multiplies s1.s2 -> 1
    route2 = sp.expand(A + Dscalar)
    rel2, _ = to_relative(route2, p1, p2, p1f)
    # Apply the rules on bilinear forms: keep prf^i pr^j terms only (q^2 = p'^2 + p^2 - 2 p.p' gives -2 p.p').
    c_route2, _ = triplet_centroid_pdp(rel2, P, pr, prf)
    out(f"   spin-independent part + (1/3) trace of the spin-spin part, then the bilinear rule: {c_route2}")
    assert sp.simplify(c_route2 - c_total) == 0
    # Third route: express via q, P1.P2, (P1.q)(P2.q)/q^2-free polynomial and PYP21r's substitution
    # explicitly: the kernel A + Dscalar written with q2 and P1.P2; verify it equals
    # 4 m1 [1 - q^2/4 - P1.P2 - s1.s2 q^2/6] - 4 m2 q^2 at second order (s1.s2 -> 1).
    P1 = [(p1[k] + p1f[k]) / 2 for k in range(3)]
    P2 = [(p2[k] + p2f[k]) / 2 for k in range(3)]
    q2 = sum(c ** 2 for c in q)
    P1P2 = sum(P1[k] * P2[k] for k in range(3))
    model = sp.expand(4 * m1 * (-q2 / 4 - P1P2 - q2 / 6) - 4 * m2 * q2)
    out(f"   the kernel equals 4 m1 (-q^2/4 - P1.P2 - (1/6) s1.s2 q^2) - 4 m2 q^2 with s1.s2 -> 1: "
        f"{sp.simplify(route2 - model) == 0}")
    assert sp.simplify(route2 - model) == 0
    # and PYP21r's rules on that form: P1.P2 = (P^2 - q^2 - 4 p.p')/4, q^2 -> -2 p.p', P^2 -> 0
    pp = sp.Symbol("pdotpprime")
    rule_value = sp.expand((4 * m1 * (-sp.Rational(1, 4) * (-2 * pp)
                                      - sp.Rational(1, 4) * (0 - (-2 * pp) - 4 * pp)
                                      - sp.Rational(1, 6) * (-2 * pp))
                            - 4 * m2 * (-2 * pp)) / pp)
    out(f"   with PYP21r's substitutions on that form: {rule_value} <p delta p>; equal: {sp.simplify(rule_value - c_total) == 0}")
    assert sp.simplify(rule_value - c_total) == 0
    out("")

    # Electron-nucleus check
    Ken, (p, pf, qen) = en_kernel(m1, m2)
    Zs = sp.Symbol("Z", positive=True)
    lead_en = sp.simplify(Ken.applyfunc(lambda x: x.coeff(ETA, 0)).trace() / 2)
    o2en = sp.expand(Ken.applyfunc(lambda x: x.coeff(ETA, 2)).trace() / 2)
    qq = sum(c ** 2 for c in qen)
    coeff_q2 = sp.simplify(o2en / qq) if sp.simplify(o2en - sp.simplify(o2en / qq) * qq) == 0 else None
    out("5. Electron-nucleus (static point nucleus), spin-averaged, / alpha^2 (check of the method):")
    out(f"   leading kernel: {lead_en}   (= -4 Z m1: delta V^(1) = -(4/15) Z alpha^2 delta^3(r_a))")
    assert sp.simplify(lead_en + 4 * Zs * m1) == 0
    out(f"   second-order kernel: {o2en}")
    out(f"   = ({coeff_q2}) |q|^2, i.e. the operator -({coeff_q2}) alpha^2 nabla^2 delta^3(r_a)"
        f" (since |q|^2 <-> -nabla^2 on a local kernel)")
    darwin = sp.Rational(1, 8) * (4 * Zs * m1)   # J^0 = 1 - q^2/8: -4 Z m1 * (-q^2/8)
    out(f"   split: Darwin term of the leading moment +{darwin} |q|^2, q^4 moment +{4 * Zs * m2} |q|^2")
    assert coeff_q2 is not None and sp.simplify(coeff_q2 - darwin - 4 * Zs * m2) == 0
    out("   (the spin-orbit term of J^0 averages to zero over spin and is not kept)")
    out("")

    res = {
        "uehling_moments": [str(m1), str(m2), str(m3)],
        "ee_leading_delta_coefficient_alpha2": str(lead_ee_tr),
        "ee_pdp_coefficient_alpha2_total": str(c_total),
        "ee_pdp_coefficient_parts": {k: str(v) for k, v in parts.items()},
        "en_leading_kernel_alpha2": str(lead_en),
        "en_q2_kernel_coefficient_alpha2": str(coeff_q2),
        "en_operator": f"-({coeff_q2}) alpha^2 nabla^2 delta^3(r_a), per electron",
        "notes": "Exact. Triplet centroid; d = 3 (these terms carry no 1/epsilon). Units: alpha^2 times the operator, m = 1.",
    }
    (HERE / "d8_vp_lowenergy.json").write_text(json.dumps(res, indent=2) + "\n")
    out(f"runtime {time.time() - t0:.1f} s")
    (HERE / "d8_vp_lowenergy_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
