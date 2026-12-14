"""H2 run 5: T3 of the second-order term of eq. E7log: the two-body part of H_fs^(4) at leading order (exploratory, D-003).

T3 = <chi_B | H_fs^(4),2-body | psi0> / N with chi_B = R0 [delta^3(r1) + delta^3(r2)] psi0 = A[w_delta(1) 2p(2)]
(fs_log_d1.py; closed form) and psi0 = A[1s(1) 2p(2)], same unnormalized orbitals (u = e^-r, v = r e^-r/2).
Two-body part of H_fs^(4) (arXiv:0905.3046 eq. (1) at a_e = 0; fs_log_terms.py docstring), in Z-scaled units it is
one order down (lambda^1), so it enters S_D,1 at leading order only:
  spin-other-orbit  1/(4 r^3) [(sigma2 + 2 sigma1) . r x p2 - (sigma1 + 2 sigma2) . r x p1],
  spin-spin         (1/4) [sigma1.sigma2 / r^3 - 3 sigma1.r sigma2.r / r^5].
Both states are pure triplets, so only the triplet block of the spin operators enters (checked in code below):
  SOO -> S . Y with Y = -(3/(4 r^3)) r x (p1 - p2);   SS -> -(3/2) sum_ij (1/2){S^i, S^j} Q^ij / r^5,
  Q^ij = r^i r^j - delta^ij r^2/3.
Spatial reduction (Wigner-Eckart in the L = 1 multiplets of chi_B and psi0, Cartesian p basis a = x, y, z, with
(L_i)_ab = -i eps_iab):
  <chi_B,a| Y_i |psi0,b> = kappa_SOO (L_i)_ab,  so kappa_SOO = (1/6) sum_a <chi_B,a| Y.L |psi0,a> / N;
  <chi_B,a| Q^ij/r^5 |psi0,b> = tau (T^ij)_ab, T^ij = (L_i L_j + L_j L_i)/2 - delta_ij L^2/3,
  so tau = sum_a <chi_B,a| sum_ij (Q^ij/r^5) (T^ij psi0)_a > / (N sum_ij Tr T^ij T^ij).
The sums over a make the integrands rotationally invariant; as in oo_t3_3p.py (run 4) they are evaluated at
r1 = (R1, 0, 0), r2 = (R2 c, R2 s, 0) and integrated over (r1, r2, r12) with graded composite Gauss-Legendre panels.
The singular 1/r^3 kernels are integrable here: both functions vanish linearly at r1 = r2 (antisymmetric), so the
integrand behaves like 1/r12, cancelled by the r12 of the volume element. Floating point: an ESTIMATE, error judged
from two node counts. Pipeline check: <psi0|psi0> against the exact 64 pi^2 (M-summed / 3).
J dependence: <3P_J| S.Y |3P_J> = kappa_SOO <L.S>_J and <3P_J| H_SS |3P_J> = -(3/2) tau <sum_ij T^ij {S^i,S^j}/2>_J,
the latter from explicit 9 x 9 matrices and Clebsch-Gordan coefficients (code).
"""

import argparse
import pathlib
import sys
import time

import numpy as np
import sympy as sp
from sympy.physics.quantum.cg import CG

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fs_log_d1 as d1  # noqa: E402
import s_hr_dl as dl  # noqa: E402
from oo_t3_3p import EDGES, integrate  # noqa: E402

x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
R1s, R2s, c, sn = sp.symbols("R1s R2s c sn", positive=True)
V1, V2 = (x1, y1, z1), (x2, y2, z2)
N1 = sp.sqrt(x1**2 + y1**2 + z1**2)
N2 = sp.sqrt(x2**2 + y2**2 + z2**2)
EPS = [[[int(sp.LeviCivita(i, j, k)) for k in range(3)] for j in range(3)] for i in range(3)]


def radial(f, N):
    return sum(sp.sympify(cf) * N**n * sp.log(N) ** k * sp.exp(-g * N) for (n, k, g), cf in f.items())


def lmat():
    """Cartesian l = 1 matrices (L_i)_ab = -i eps_iab."""
    return [sp.Matrix(3, 3, lambda a, b: -sp.I * EPS[i][a][b]) for i in range(3)]


def tmat():
    L = lmat()
    L2 = sum((Li * Li for Li in L), sp.zeros(3, 3))
    return [[(L[i] * L[j] + L[j] * L[i]) / 2 - (sp.Rational(1, 3) if i == j else 0) * L2 for j in range(3)]
            for i in range(3)]


def functions():
    wd, _ = d1.w_delta()
    u = lambda N: radial(dl.ORB["1s"][0], N)  # noqa: E731
    p = lambda N: radial(dl.ORB["2p"][0], N)  # noqa: E731
    w = lambda N: radial(wd, N)  # noqa: E731
    psi, chi = [], []
    for a in range(3):
        a1, a2 = V1[a] / N1, V2[a] / N2
        psi.append(u(N1) * p(N2) * a2 - p(N1) * a1 * u(N2))
        chi.append(w(N1) * p(N2) * a2 - p(N1) * a1 * w(N2))
    return psi, chi


def build_integrands():
    psi, chi = functions()
    rv = [V1[i] - V2[i] for i in range(3)]
    rr2 = sum(t * t for t in rv)
    rn = sp.sqrt(rr2)
    # SOO: (Y.L psi0)_a = (3/4)(1/r^3) sum_{i,b} eps_iba [r x (grad1 - grad2) psi0_b]_i
    soo = 0
    for a in range(3):
        acc = 0
        for b in range(3):
            g = [sp.diff(psi[b], V1[k]) - sp.diff(psi[b], V2[k]) for k in range(3)]
            cr = [rv[(i + 1) % 3] * g[(i + 2) % 3] - rv[(i + 2) % 3] * g[(i + 1) % 3] for i in range(3)]
            for i in range(3):
                if EPS[i][b][a]:
                    acc += EPS[i][b][a] * cr[i]
        soo += chi[a] * sp.Rational(3, 4) * acc / rn**3
    # SS: sum_a chi_a sum_ij (Q^ij/r^5) sum_b (T^ij)_ba psi_b
    T = tmat()
    ss = 0
    for a in range(3):
        acc = 0
        for i in range(3):
            for j in range(3):
                q = rv[i] * rv[j] - (rr2 / 3 if i == j else 0)
                acc += q / rn**5 * sum(T[i][j][b, a] * psi[b] for b in range(3))
        ss += chi[a] * acc
    norm = sum(t * t for t in psi)
    sub = {x1: R1s, y1: 0, z1: 0, x2: R2s * c, y2: R2s * sn, z2: 0}
    out = {}
    for name, e in (("norm", norm), ("soo", soo), ("ss", ss)):
        e = e.subs(sub)
        out[name] = sp.lambdify((R1s, R2s, c, sn), sp.N(e, 30), "numpy")
    trTT = sum((T[i][j] * T[i][j]).trace() for i in range(3) for j in range(3))
    return out, sp.nsimplify(trTT)


def spin_checks_and_jfactors():
    """Triplet projection of the spin operators (numerical check) and the J factors <L.S>_J, <sum T^ij {S^i,S^j}/2>_J."""
    sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
    I2 = np.eye(2)
    s1 = [np.kron(s, I2) for s in sig]
    s2 = [np.kron(I2, s) for s in sig]
    S = [(a + b) / 2 for a, b in zip(s1, s2)]
    trip = np.array([[1, 0, 0, 0], [0, 1 / np.sqrt(2), 1 / np.sqrt(2), 0], [0, 0, 0, 1]]).T  # columns M_S = 1, 0, -1
    P = trip @ trip.conj().T
    rng = np.random.default_rng(1)
    worst = 0.0
    for _ in range(5):
        n = rng.normal(size=3)
        n /= np.linalg.norm(n)
        sd1 = sum(n[i] * s1[i] for i in range(3))
        sd2 = sum(n[i] * s2[i] for i in range(3))
        lhs = P @ (sum(s1[i] @ s2[i] for i in range(3)) - 3 * sd1 @ sd2) @ P
        Sn = sum(n[i] * S[i] for i in range(3))
        rhs = P @ (4 * np.eye(4) - 6 * Sn @ Sn) @ P
        worst = max(worst, np.abs(lhs - rhs).max())
        for a in range(3):  # sigma_a -> S within the triplet
            worst = max(worst, np.abs(P @ s1[a] @ P - P @ S[a] @ P).max(), np.abs(P @ s2[a] @ P - P @ S[a] @ P).max())
    # J factors with spherical-basis matrices for L = 1 and S = 1
    def spin1():
        sp_ = np.zeros((3, 3), complex)  # basis m = 1, 0, -1
        sp_[0, 1] = sp_[1, 2] = np.sqrt(2)
        sm = sp_.T.copy()
        sz = np.diag([1, 0, -1]).astype(complex)
        return [(sp_ + sm) / 2, (sp_ - sm) / (2j), sz]
    Lm = spin1()
    Sm = spin1()
    I3 = np.eye(3)
    LL = [np.kron(Lm[i], I3) for i in range(3)]
    SS = [np.kron(I3, Sm[i]) for i in range(3)]
    L2 = sum(m @ m for m in LL)
    LS = sum(LL[i] @ SS[i] for i in range(3))
    TS = sum(((LL[i] @ LL[j] + LL[j] @ LL[i]) / 2 - (1 / 3 if i == j else 0) * L2) @ ((SS[i] @ SS[j] + SS[j] @ SS[i]) / 2)
             for i in range(3) for j in range(3))
    ms = [1, 0, -1]
    fac = {}
    for J in (0, 1, 2):
        vec = np.zeros(9, complex)
        for iL, mL in enumerate(ms):
            for iS, mS in enumerate(ms):
                if mL + mS == J:
                    vec[3 * iL + iS] = float(CG(1, mL, 1, mS, J, J).doit())
        fac[J] = ((vec.conj() @ LS @ vec).real, (vec.conj() @ TS @ vec).real)
    return worst, fac


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nodes", type=int, nargs="+", default=[16, 24])
    args = ap.parse_args()
    print("H2 run 5: T3 of E7log's second-order term (two-body H_fs^(4) at leading order) by quadrature. ESTIMATE; D-003.")
    worst, fac = spin_checks_and_jfactors()
    print(f"  spin algebra in the triplet (SS identity, sigma_a -> S): largest deviation {worst:.1e}")
    for J in (0, 1, 2):
        print(f"  J = {J}: <L.S> = {fac[J][0]:+.6f}, <sum_ij T^ij {{S^i,S^j}}/2> = {fac[J][1]:+.6f}")
    t0 = time.time()
    F, trTT = build_integrands()
    print(f"  integrands built [{time.time() - t0:.0f} s]; sum_ij Tr(T^ij T^ij) = {trTT}")
    res = []
    for n in args.nodes:
        t0 = time.time()
        nrm = integrate(F["norm"], n, EDGES)
        soo = integrate(F["soo"], n, EDGES)
        ss = integrate(F["ss"], n, EDGES)
        k_soo = soo / nrm / 6 * 3  # nrm is the M-sum (3 N); kappa = (1/6) sum_a <..>/N
        tau = ss / nrm * 3 / float(trTT)
        res.append((n, nrm, k_soo, tau))
        print(f"  nodes {n}: sum_a <psi0,a|psi0,a> = {nrm:.10f} (exact 3 x 64 pi^2 = {3 * 64 * np.pi**2:.10f});"
              f" kappa_SOO = {k_soo:.10f}; tau = {tau:.10f}  [{time.time() - t0:.0f} s]")
        sys.stdout.flush()
    (n, nrm, k, t), prev = res[-1], res[-2] if len(res) > 1 else res[-1]
    uk, ut = abs(k - prev[2]), abs(t - prev[3])
    print(f"  kappa_SOO = {k:.9f} (u = {uk:.1e}); tau = {t:.9f} (u = {ut:.1e}); ESTIMATES (difference of node counts)")
    for J in (0, 1, 2):
        t3 = k * fac[J][0] - 1.5 * t * fac[J][1]
        print(f"  T3(P_{J}) = kappa_SOO <L.S> - (3/2) tau <T.SS> = {t3:+.9f}")
    print(f"  RESULT kappa_SOO {k:.12f} {uk:.3e} tau {t:.12f} {ut:.3e}")


if __name__ == "__main__":
    main()
