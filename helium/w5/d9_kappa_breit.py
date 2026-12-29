"""W5 stage D9, part 2a: the kappa-dependence of the spin-dependent Breit operator, derived.

Task W5, plan helium/w5/NOTES.md (stage D9; M3). d9_spin_traces.py took the operators
H_B, H_C, H_D of PYP21 (arXiv:2103.01037v2, lines 340-352) as printed, with their factors
(1 + 2 kappa) (electron-nucleus spin-orbit), (1 + 4 kappa/3) (electron-electron part of H_B),
1 (electron-electron part of H_C) and (1 + kappa)^2 (H_D). Here they are derived from the
one-photon exchange with the vertex gamma^mu + (i kappa/2) sigma^{mu nu} q_nu (m = 1), expanded
with free Dirac spinors (u^dagger u = 1) to second order in the momenta, Coulomb gauge, static
photon (q0 is of order alpha^2 and enters only at higher order).

Sign of kappa: fixed by the magnetic moment. The spatial current must be J = P + (i/2)(1 + kappa)
sigma x q (Gordon decomposition with g = 2(1 + kappa)); the script checks this first and picks
the sign of the Pauli term that gives it. Everything after that is derived.

What is read off (momentum space, q = p1' - p1, P_a = (p_a + p_a')/2):
  * electron-nucleus: the spin-orbit term of the Coulomb interaction with J^0, coefficient of
    i sigma.(q x P) relative to its kappa = 0 value;
  * electron-electron: the coefficients of i sigma_1.(q x P_1) (own orbit) and i sigma_1.(q x P_2)
    (other orbit) in the instantaneous Coulomb plus transverse exchange, each as a polynomial in kappa;
  * the spin-spin term (sigma_1 x q).(sigma_2 x q)/q^2 coefficient, as a polynomial in kappa.
Then the combinations of H_B (sigma_1 + sigma_2, r x (p1 - p2)) and H_C (sigma_1 - sigma_2,
r x (p1 + p2)) follow by linear algebra, independent of Fourier conventions (each structure's
kappa^0 and kappa^1 parts have the same momentum dependence).

Output: d9_kappa_breit_output.txt, d9_kappa_breit.json. No printed coefficient is compared here;
compare_d9.py's second part does that after the push.
Run: python helium/w5/d9_kappa_breit.py   (about a minute)
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d8_vp_lowenergy as d8  # noqa: E402  (spinors, gamma matrices, Pauli matrices)

KAPPA = sp.Symbol("kappa")
ETA = d8.ETA
SIG = d8.SIG


def sigma_munu(mu, nu):
    g = [d8.GAMMA0] + d8.GAMMA
    return sp.I / 2 * (g[mu] * g[nu] - g[nu] * g[mu])


METRIC = [1, -1, -1, -1]


def vertex_kappa(pf, pi, sign, order=2):
    """2x2 spin matrices u(pf)^dag gamma^0 Gamma^mu u(pi), Gamma^mu = gamma^mu + sign (i kappa/2) sigma^{mu nu} q_nu.

    q = pf - pi (four-vector with q0 = 0 at this order; q_nu = g_{nu nu} q^nu).
    """
    Uf = d8.spinor_matrix(pf, order)
    Ui = d8.spinor_matrix(pi, order)
    q = [0] + [ETA * (pf[k] - pi[k]) for k in range(3)]
    g = [d8.GAMMA0] + d8.GAMMA
    out = []
    for mu in range(4):
        Gam = g[mu] + sign * sp.I * KAPPA / 2 * sum((sigma_munu(mu, nu) * METRIC[nu] * q[nu] for nu in range(4)), sp.zeros(4))
        M = Uf.H * d8.GAMMA0 * Gam * Ui
        M = M.applyfunc(lambda x: sp.expand(sp.series(sp.expand(x), ETA, 0, order + 1).removeO()))
        out.append(M)
    return out


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    out("W5 stage D9, part 2a: kappa-dependence of the spin-dependent Breit operator (derived)")
    p, pf = d8.vec("p"), d8.vec("pf")
    q = [pf[k] - p[k] for k in range(3)]
    P = [(p[k] + pf[k]) / 2 for k in range(3)]

    # 1. fix the sign of the Pauli term by the magnetic moment: J = P + (i/2)(1 + kappa) sigma x q
    chosen = None
    for sign in (1, -1):
        G = vertex_kappa(pf, p, sign)
        ok = True
        for i in range(3):
            first = G[i + 1].applyfunc(lambda x: sp.expand(x).coeff(ETA, 1))
            sxq = SIG[(i + 1) % 3] * q[(i + 2) % 3] - SIG[(i + 2) % 3] * q[(i + 1) % 3]
            want = sp.eye(2) * P[i] + sp.I / 2 * (1 + KAPPA) * sxq
            if (first - want).applyfunc(sp.expand) != sp.zeros(2):
                ok = False
        if ok:
            chosen = sign
            break
    assert chosen is not None, "no sign of the Pauli term gives g = 2(1 + kappa)"
    out(f"1. Pauli-term sign chosen so that J = P + (i/2)(1 + kappa) sigma x q (g = 2 + 2 kappa): sign = {chosen}")
    G = vertex_kappa(pf, p, chosen)
    G0 = G[0].applyfunc(lambda x: sp.expand(x).coeff(ETA, 2))
    # spin-orbit part of J^0: coefficient c of (i/4) sigma.(pf x p)
    pxp = cross(pf, p)
    so_basis = sp.I / 4 * sum((pxp[k] * SIG[k] for k in range(3)), sp.zeros(2))
    q2 = sum(c ** 2 for c in q)
    # J^0 at order 2 = a q^2 + c (i/4) sigma.(pf x p); solve for a, c
    a, c = sp.symbols("a c")
    eqs = (G0 - (a * q2 * sp.eye(2) + c * so_basis)).applyfunc(sp.expand)
    sol = sp.solve([cf for e in eqs if e != 0 for cf in sp.Poly(e, *(p + pf)).coeffs()], [a, c], dict=True)
    assert len(sol) == 1
    a_val, c_val = sp.factor(sol[0][a]), sp.factor(sol[0][c])
    out(f"   J^0 = 1 + ({a_val}) q^2 + ({c_val}) (i/4) sigma.(p' x p) + O(p^3)")
    out(f"   -> electron-nucleus spin-orbit (Coulomb x J^0): factor {c_val} relative to kappa = 0 (Thomas + magnetic: g - 1)")
    res = {"pauli_sign": chosen, "J0_darwin": str(a_val), "en_spin_orbit_factor": str(c_val)}

    # 2. electron-electron: Coulomb gauge, static: V = 4 pi [J1^0 J2^0 - J1^i J2^j (delta_ij - q_i q_j / q^2)] / q^2
    p1, p2, p1f = d8.vec("p1"), d8.vec("p2"), d8.vec("p1f")
    p2f = [p1[k] + p2[k] - p1f[k] for k in range(3)]
    qq = [p1f[k] - p1[k] for k in range(3)]
    G1 = vertex_kappa(p1f, p1, chosen)
    G2 = vertex_kappa(p2f, p2, chosen)
    Q2 = sp.Symbol("Q2", positive=True)   # stands for q^2 in denominators
    # numerator N = q^2 [J1^0 J2^0 - J1.J2] + (J1.q)(J2.q); V = 4 pi N / q^4 (spin parts only)
    J10, J20 = G1[0], G2[0]
    num = d8.kron(J10, J20) * Q2 - sum((d8.kron(G1[k + 1], G2[k + 1]) for k in range(3)), sp.zeros(4)) * Q2
    J1q = sum((G1[k + 1] * qq[k] for k in range(3)), sp.zeros(2))
    J2q = sum((G2[k + 1] * qq[k] for k in range(3)), sp.zeros(2))
    num = num + d8.kron(J1q, J2q)
    num = num.applyfunc(lambda x: sp.expand(sp.series(sp.expand(x), ETA, 0, 3).removeO()).coeff(ETA, 2))
    # project the sigma_1-linear part: Tr over spin 2 / 2 of (sigma_1^k x 1) component
    s1 = [d8.kron(SIG[k], sp.eye(2)) for k in range(3)]
    s2 = [d8.kron(sp.eye(2), SIG[k]) for k in range(3)]
    comp1 = [sp.expand((num * s1[k]).trace() / 4) for k in range(3)]   # coefficient vector of sigma_1
    P1 = [(p1[k] + p1f[k]) / 2 for k in range(3)]
    P2 = [(p2[k] + p2f[k]) / 2 for k in range(3)]
    qxP1, qxP2 = cross(qq, P1), cross(qq, P2)
    x, y = sp.symbols("x y")
    resid = [sp.expand(comp1[k] - sp.I * Q2 * (x * qxP1[k] + y * qxP2[k])) for k in range(3)]
    eqs2 = [cf for r in resid if r != 0 for cf in sp.Poly(r, *(p1 + p2 + p1f)).coeffs()]
    sol2 = sp.solve(eqs2, [x, y], dict=True)
    assert len(sol2) == 1, sol2
    own, other = sp.factor(sol2[0][x]), sp.factor(sol2[0][y])
    out("2. Electron-electron exchange (Coulomb gauge, static), sigma_1-linear part = 4 pi i [own sigma_1.(q x P1) + other sigma_1.(q x P2)] / q^2:")
    out(f"   own orbit: {own};  other orbit: {other}")
    # combinations: sigma_1 coefficient own*(q x P1) + other*(q x P2). With electron 2 by symmetry
    # (q -> -q, P1 <-> P2): sigma_2 . [own (-q x P2) + other (-q x P1)].
    # In terms of S = (s1 + s2)/2 and A = (s1 - s2)/2: s1 = S + A, s2 = S - A.
    # S-part: own q x (P1 - P2) + other q x (P2 - P1) = (own - other) q x (P1 - P2)
    # A-part: own q x (P1 + P2) + other q x (P2 + P1) = (own + other) q x (P1 + P2)
    B_ee = sp.factor(own - other)
    C_ee = sp.factor(own + other)
    out(f"   H_B's electron-electron structure (S . q x (P1 - P2)): {B_ee} = {sp.factor(B_ee.subs(KAPPA, 0))} x ({sp.factor(B_ee / B_ee.subs(KAPPA, 0))})")
    out(f"   H_C's electron-electron structure (A . q x (P1 + P2)): {C_ee} = {sp.factor(C_ee.subs(KAPPA, 0))} x ({sp.factor(C_ee / C_ee.subs(KAPPA, 0))})")
    res.update({"ee_own_orbit": str(own), "ee_other_orbit": str(other), "B_ee": str(B_ee), "C_ee": str(C_ee)})

    # 3. spin-spin: the sigma_1 sigma_2 part of num, coefficient of (sigma1 x q).(sigma2 x q)
    D = [[sp.expand((num * s1[i] * s2[j]).trace() / 4) for j in range(3)] for i in range(3)]
    w = sp.Symbol("w")
    # (s1 x q).(s2 x q) = s1.s2 q^2 - (s1.q)(s2.q): tensor delta_ij q^2 - q_i q_j
    q2s = sum(c ** 2 for c in qq)
    target = [[(q2s if i == j else 0) - qq[i] * qq[j] for j in range(3)] for i in range(3)]
    eqs3 = []
    for i in range(3):
        for j in range(3):
            r = sp.expand(D[i][j] - w * Q2 * target[i][j])
            if r != 0:
                eqs3 += sp.Poly(r, *(p1 + p2 + p1f)).coeffs()
    sol3 = sp.solve(eqs3, [w], dict=True)
    assert len(sol3) == 1, sol3
    ss = sp.factor(sol3[0][w])
    out(f"3. Spin-spin: coefficient of (sigma_1 x q).(sigma_2 x q)/q^2: {ss} = {sp.factor(ss.subs(KAPPA, 0))} x ({sp.factor(ss / ss.subs(KAPPA, 0))})")
    res["spin_spin"] = str(ss)

    # summary: factors relative to kappa = 0, to first order in kappa
    fac = lambda e: sp.expand(sp.series(e / e.subs(KAPPA, 0), KAPPA, 0, 2).removeO())
    res["factors_first_order"] = {
        "electron-nucleus spin-orbit": str(fac(c_val)),
        "H_B electron-electron": str(fac(B_ee)),
        "H_C electron-electron": str(fac(C_ee)) if C_ee.subs(KAPPA, 0) != 0 else "n/a",
        "H_D": str(fac(ss)),
    }
    res["Qprime_over_Q"] = {
        "electron-nucleus (H_B and H_C)": str(sp.expand(fac(c_val)).coeff(KAPPA, 1)),
        "H_B electron-electron": str(sp.expand(fac(B_ee)).coeff(KAPPA, 1)),
        "H_C electron-electron": str(sp.expand(fac(C_ee)).coeff(KAPPA, 1)),
        "H_D": str(sp.expand(fac(ss)).coeff(KAPPA, 1)),
    }
    out("")
    out("Factors relative to kappa = 0, to first order in kappa (so Q'/Q is the kappa coefficient):")
    for k, v in res["factors_first_order"].items():
        out(f"   {k}: {v}")
    out(f"runtime {time.time() - t0:.1f} s")
    (HERE / "d9_kappa_breit.json").write_text(json.dumps(res, indent=2) + "\n")
    (HERE / "d9_kappa_breit_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
