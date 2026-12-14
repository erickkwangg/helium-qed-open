"""H2 run 4: code checks of the two derivations behind s_hr_first_order.py (exploratory, D-003).

1. The first-order formula. For S(lambda) = <A phi| R |B(lambda) phi> with H(lambda) = H0 + lambda V, phi the
   normalized eigenvector of a non-degenerate level E(lambda), R = (E - H)'^-1 on the complement of phi, A a
   NON-symmetric matrix (like h'), and B(lambda) = B0 + lambda B1 (like h_R), the derivative at 0 must be
     S1 = <A psi1|R0|B0 psi0> + <A psi0|R0|B0 psi1> + <A psi0|R0|B1 psi0> + <A psi0|R0 (V - E1) R0|B0 psi0>
          - <A psi0|psi0><psi1|R0|B0 psi0> - <A psi0|R0|psi1><psi0|B0 psi0>,
   psi1 = R0 V psi0 (so <psi0|psi1> = 0), E1 = <psi0|V|psi0>. Checked against a central finite difference of S computed
   by exact diagonalization of random real symmetric H0, V (several sizes and seeds; Richardson-extrapolated central
   differences); a deliberately wrong formula
   (one projector term dropped) must fail.
2. The two-electron equation for chi' and chi_R. (E0 - h(1) - h(2)) chi = O psi0 - <O> psi0 is evaluated on the
   term dicts of s_hr_first_order.py (radial h_l for each electron, like terms combined) and the residual must vanish
   to working precision; with <psi0|chi> = 0 this shows chi = R0 O psi0 directly, without the one-body argument.
"""

import pathlib
import sys

import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s_hr_first_order as sf  # noqa: E402


# ------------------------------------------------------------------ 1. random-matrix check
def _level(H, k):
    w, U = np.linalg.eigh(H)
    return w[k], U[:, k], w, U


def S_exact(H0, V, A, B0, B1, lam, k, ref):
    E, phi, w, U = _level(H0 + lam * V, k)
    if phi @ ref < 0:
        phi = -phi
    R = sum(np.outer(U[:, j], U[:, j]) / (E - w[j]) for j in range(len(w)) if j != k)
    return (A @ phi) @ R @ ((B0 + lam * B1) @ phi)


def S1_formula(H0, V, A, B0, B1, k, drop=None):
    E0, p0, w, U = _level(H0, k)
    R0 = sum(np.outer(U[:, j], U[:, j]) / (E0 - w[j]) for j in range(len(w)) if j != k)
    E1 = p0 @ V @ p0
    p1 = R0 @ V @ p0
    t = [(A @ p1) @ R0 @ (B0 @ p0), (A @ p0) @ R0 @ (B0 @ p1), (A @ p0) @ R0 @ (B1 @ p0),
         (A @ p0) @ R0 @ (V - E1 * np.eye(len(w))) @ R0 @ (B0 @ p0),
         -((A @ p0) @ p0) * (p1 @ R0 @ (B0 @ p0)), -((A @ p0) @ R0 @ p1) * (p0 @ B0 @ p0)]
    if drop is not None:
        t[drop] = 0.0
    return sum(t), p0


def matrix_check(seeds=(1, 2, 3), sizes=(6, 9, 14), h=2e-3):
    worst, worst_wrong = 0.0, np.inf
    rng = np.random.default_rng(0)
    for s in seeds:
        for n in sizes:
            rng = np.random.default_rng(1000 * s + n)
            X = rng.normal(size=(n, n))
            H0 = X + X.T
            Y = rng.normal(size=(n, n))
            V = (Y + Y.T) / 2
            A = rng.normal(size=(n, n))  # not symmetric
            B0 = rng.normal(size=(n, n))
            B1 = rng.normal(size=(n, n))
            k = n // 3
            s1, p0 = S1_formula(H0, V, A, B0, B1, k)
            def cd(hh):
                return (S_exact(H0, V, A, B0, B1, hh, k, p0) - S_exact(H0, V, A, B0, B1, -hh, k, p0)) / (2 * hh)
            fd = (4 * cd(h / 2) - cd(h)) / 3  # Richardson: error O(h^4)
            scale = max(1.0, abs(fd))
            worst = max(worst, abs(s1 - fd) / scale)
            wrong, _ = S1_formula(H0, V, A, B0, B1, k, drop=4)
            worst_wrong = min(worst_wrong, abs(wrong - fd) / scale)
    return worst, worst_wrong


# ------------------------------------------------------------------ 2. the two-electron equation on term dicts
def h_rad(f, l):
    d1 = sf.d_dr(f)
    d2 = sf.d_dr(d1)
    return sf.addd(sf.shift(d2, 0, -mp.mpf(1) / 2), sf.shift(d1, -1, -1), sf.shift(f, -2, mp.mpf(l * (l + 1)) / 2),
                   sf.shift(f, -1, -1))


def residual(state, which):
    psi0, chip, chir = sf.build(state)
    l2 = sf.l2_of(state)
    chi = chip if which == "hp" else chir
    Opsi = sf.op_hp(psi0, state) if which == "hp" else sf.op_hR0(psi0, state)
    N0 = sf.ovl(psi0, psi0)
    mean = sf.ovl(psi0, Opsi) / N0
    E0 = sf.mpq(sf.E0)
    H = sf.add2(sf.apply1(chi, lambda f: h_rad(f, 0), 0), sf.apply1(chi, lambda f: h_rad(f, l2), 1))
    res = sf.add2({k_: E0 * c for k_, c in chi.items()}, {k_: -c for k_, c in H.items()},
                  {k_: -c for k_, c in Opsi.items()}, {k_: mean * c for k_, c in psi0.items()})
    big = max([abs(c) for c in res.values()] + [mp.mpf(0)])
    scale = max(abs(c) for c in Opsi.values())
    return big / scale, len(res), sf.ovl(psi0, chi) / N0


def main():
    print("H2 run 4: code checks of the S_HR,1 formula and of chi = R0 O psi0. Exploratory (D-003).")
    w, ww = matrix_check()
    print(f"1. random matrices (3 seeds x sizes 6, 9, 14; Richardson-extrapolated central differences, h = 2e-3 and 1e-3): worst relative difference of the"
          f" formula from the finite difference {w:.1e}; with the T4b projector term dropped the smallest difference is"
          f" {ww:.1e} (must be large)")
    mp.mp.dps = 40
    for state in ("3S", "3P"):
        for which in ("hp", "hr"):
            r, n, o = residual(state, which)
            print(f"2. {state} chi_{which}: max |(E0 - H0) chi - (O - <O>) psi0| / max |O psi0| = {mp.nstr(r, 3)}"
                  f" over {n} combined terms; <psi0|chi>/N0 = {mp.nstr(o, 3)}")


if __name__ == "__main__":
    main()
