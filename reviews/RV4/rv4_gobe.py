#!/usr/bin/env python3
"""RV4 item 1: numerical steady state of the density-matrix equations of a moving two-level atom
with quantized momentum in two counter-propagating beams (all orders in the light intensity).

This is a library plus a self-check.  The equations are those of rv4_perturbative.py (same model,
REPORT.md section 1), solved without expanding in the fields:

    states |a, n>, |b, n>, momentum n hbar k (one momentum family; the sum over n is the velocity
    integral, because every feature is many recoil steps wide);
    kinetic energy n^2 delta; beam 1 couples |a,n> <-> |b,n+1> (g1), beam 2 |a,n> <-> |b,n-1> (g2);
    decay of a at Ga, of b at Gb, of optical coherences at gab; a fraction beta of the radiative
    decays of b (rate gbr; beta_gbr = beta * gbr) returns to a with momentum change u hbar k,
    u in {-1, 0, +1} with weights {1/5, 3/5, 1/5} (the mean and variance of the dipole pattern
    (3/8)(1 + u^2) of a linear dipole at right angles to the beams);
    a uniform source of unit strength feeds every a(n).

Two independent constructions of the same steady state:
  * `Gobe`      production solver: element equations written out, elements rho(alpha n, beta n+m)
                kept for |m| <= M; block-tridiagonal in n, solved by block elimination (NumPy only).
  * `generic_fluorescence`  check: Hamiltonian and relaxation as matrices, Liouvillian built from
                Kronecker products for the full density matrix of a small system (no truncation in m).

Signal: F = sum_n rho(b n, b n), and the intermodulated part S = F(g1,g2) - F(g1,0) - F(0,g2).

Units: any consistent angular-frequency unit.  All numbers are estimates (floating point).

Usage:  python reviews/RV4/rv4_gobe.py      (runs the self-check, writes rv4_gobe_output.txt)
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import pathlib  # noqa: E402

import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
U_WEIGHTS = {-1: 0.2, 0: 0.6, 1: 0.2}

# couplings of the element equations: kind -> (beam, coefficient, kind2, dn, dm), meaning
#   d/dt rho_kind(n, m) contains  coefficient * g_beam * rho_kind2(n + dn, m + dm)
CPL = {
    "aa": [(1, -1j, "ba", +1, -1), (2, -1j, "ba", -1, +1), (1, +1j, "ab", 0, +1), (2, +1j, "ab", 0, -1)],
    "bb": [(1, -1j, "ab", -1, +1), (2, -1j, "ab", +1, -1), (1, +1j, "ba", 0, -1), (2, +1j, "ba", 0, +1)],
    "ab": [(1, -1j, "bb", +1, -1), (2, -1j, "bb", -1, +1), (1, +1j, "aa", 0, -1), (2, +1j, "aa", 0, +1)],
    "ba": [(1, -1j, "aa", -1, +1), (2, -1j, "aa", +1, -1), (1, +1j, "bb", 0, +1), (2, +1j, "bb", 0, -1)],
}


class Gobe:
    """Steady state for fixed (N, M, delta, rates); solve for many (D, g1, g2)."""

    def __init__(self, N, M, delta, Ga, Gb, gab, beta_gbr, u_weights=None):
        self.N, self.M, self.delta = N, M, delta
        uw = U_WEIGHTS if u_weights is None else u_weights
        slots = []
        for m in range(-M, M + 1):
            slots += [("aa", m), ("bb", m)] if m % 2 == 0 else [("ab", m), ("ba", m)]
        self.slots = slots
        self.K = K = len(slots)
        sidx = {s: i for i, s in enumerate(slots)}
        nn = np.arange(-N, N + 1)
        self.nn = nn
        Nn = len(nn)
        ms = np.array([m for _, m in slots])
        rate = np.array([{"aa": Ga, "bb": Gb, "ab": gab, "ba": gab}[k] for k, _ in slots])
        self.sigma = np.array([{"aa": 0.0, "bb": 0.0, "ab": 1.0, "ba": -1.0}[k] for k, _ in slots])
        # valid[i, s]: element (n_i, slot s) refers to two states inside the momentum range
        self.valid = (nn[:, None] + ms[None, :] >= -N) & (nn[:, None] + ms[None, :] <= N)
        # diagonal of the diagonal blocks without the detuning: -(rate) + i m (2n + m) delta
        self.diag0 = -rate[None, :] + 1j * ms[None, :] * (2 * nn[:, None] + ms[None, :]) * delta
        # n-independent coupling patterns: C[beam][dn] (K x K), feeding F[dn] (K x K)
        self.C = {1: {d: np.zeros((K, K), complex) for d in (-1, 0, 1)},
                  2: {d: np.zeros((K, K), complex) for d in (-1, 0, 1)}}
        self.F = {d: np.zeros((K, K), complex) for d in (-1, 0, 1)}
        for (kind, m) in slots:
            r = sidx[(kind, m)]
            for (beam, coef, kind2, dn, dm) in CPL[kind]:
                if abs(m + dm) <= M:
                    self.C[beam][dn][r, sidx[(kind2, m + dm)]] += coef
            if kind == "aa" and beta_gbr:
                for uu, w in uw.items():
                    self.F[uu][r, sidx[("bb", m)]] += beta_gbr * w
        self.rhs = np.zeros((Nn, K), complex)
        self.rhs[:, sidx[("aa", 0)]] = -1.0
        self.i_bb0 = sidx[("bb", 0)]
        self.i_aa0 = sidx[("aa", 0)]

    def blocks(self, D, g1, g2):
        K, Nn, v = self.K, len(self.nn), self.valid
        off = {d: g1 * self.C[1][d] + g2 * self.C[2][d] + self.F[d] for d in (-1, 0, 1)}
        Dg = np.broadcast_to(off[0], (Nn, K, K)).copy()
        idx = np.arange(K)
        Dg[:, idx, idx] += self.diag0 - 1j * self.sigma[None, :] * D
        Dg *= v[:, :, None] * v[:, None, :]
        Dg[:, idx, idx] += (~v).astype(float)                       # identity rows for invalid elements
        Up = np.broadcast_to(off[1], (Nn - 1, K, K)) * (v[:-1, :, None] * v[1:, None, :])
        Lo = np.broadcast_to(off[-1], (Nn - 1, K, K)) * (v[1:, :, None] * v[:-1, None, :])
        return Dg, Up, Lo

    def solve(self, D, g1, g2):
        """Block elimination for the block-tridiagonal system; returns x[n_index, slot]."""
        Dg, Up, Lo = self.blocks(D, g1, g2)
        Nn, K = len(self.nn), self.K
        XU = np.empty((Nn - 1, K, K), complex)
        Xb = np.empty((Nn, K), complex)
        Dp = Dg[0]
        bp = self.rhs[0]
        for i in range(Nn - 1):
            X = np.linalg.solve(Dp, np.concatenate([Up[i], bp[:, None]], axis=1))
            XU[i] = X[:, :K]
            Xb[i] = X[:, K]
            Dp = Dg[i + 1] - Lo[i] @ XU[i]
            bp = self.rhs[i + 1] - Lo[i] @ Xb[i]
        x = np.empty((Nn, K), complex)
        x[-1] = np.linalg.solve(Dp, bp)
        for i in range(Nn - 2, -1, -1):
            x[i] = Xb[i] - XU[i] @ x[i + 1]
        return x

    def fluorescence(self, D, g1, g2):
        return float(self.solve(D, g1, g2)[:, self.i_bb0].real.sum())

    def cross(self, D, g1, g2):
        """Intermodulated signal: the part of the fluorescence that needs both beams.
        F(0, g; D) = F(g, 0; D) exactly (mirror symmetry n -> -n of the grid), used when g1 == g2."""
        f12 = self.fluorescence(D, g1, g2)
        f1 = self.fluorescence(D, g1, 0.0)
        f2 = f1 if g1 == g2 else self.fluorescence(D, 0.0, g2)
        return f12 - f1 - f2


def generic_fluorescence(N, delta, Ga, Gb, gab, beta_gbr, D, g1, g2, u_weights=None):
    """Independent construction for a small system: full density matrix, Liouvillian from
    Kronecker products of the Hamiltonian and explicit relaxation terms (dense)."""
    uw = U_WEIGHTS if u_weights is None else u_weights
    nn = np.arange(-N, N + 1)
    dim = 2 * len(nn)
    lev = np.tile([0, 1], len(nn))                    # 0 = a, 1 = b
    nst = np.repeat(nn, 2)
    H = np.zeros((dim, dim), dtype=complex)
    for i in range(dim):
        H[i, i] = nst[i] ** 2 * delta - (D if lev[i] == 1 else 0.0)
    pos = {(int(l), int(n)): i for i, (l, n) in enumerate(zip(lev, nst))}
    for n in nn:
        n = int(n)
        if (1, n + 1) in pos:
            H[pos[(1, n + 1)], pos[(0, n)]] = g1; H[pos[(0, n)], pos[(1, n + 1)]] = g1
        if (1, n - 1) in pos:
            H[pos[(1, n - 1)], pos[(0, n)]] = g2; H[pos[(0, n)], pos[(1, n - 1)]] = g2
    Id = np.eye(dim)
    L = -1j * (np.kron(H, Id) - np.kron(Id, H.T))               # vec index = i * dim + j
    li = np.repeat(lev, dim); lj = np.tile(lev, dim)
    rates = np.where((li == 0) & (lj == 0), Ga, np.where((li == 1) & (lj == 1), Gb, gab))
    L[np.arange(dim * dim), np.arange(dim * dim)] -= rates
    for (l1, n1), i in pos.items():
        if l1 != 0:
            continue
        for (l2, n2), j in pos.items():
            if l2 != 0:
                continue
            for uu, w in uw.items():
                if (1, n1 + uu) in pos and (1, n2 + uu) in pos:
                    L[i * dim + j, pos[(1, n1 + uu)] * dim + pos[(1, n2 + uu)]] += beta_gbr * w
    rhs = np.zeros(dim * dim, dtype=complex)
    for (l, n), i in pos.items():
        if l == 0:
            rhs[i * dim + i] = -1.0
    rho = np.linalg.solve(L, rhs).reshape(dim, dim)
    return float(sum(rho[i, i].real for (l, n), i in pos.items() if l == 1)), rho


def lorentz_fit(D, S, weights=None):
    """Least-squares fit of one Lorentzian plus a constant (Levenberg-Marquardt, NumPy only).
    Returns (centre, fwhm, amplitude, offset)."""
    D = np.asarray(D, float); S = np.asarray(S, float)
    wts = np.ones_like(D) if weights is None else np.asarray(weights, float)
    base = 0.5 * (S[0] + S[-1])
    i0 = int(np.argmax(np.abs(S - base)))
    amp = S[i0] - base
    half = np.abs(S - base) > 0.5 * abs(amp)
    w = max(D[half].max() - D[half].min(), 2 * (D[1] - D[0]))
    p = np.array([D[i0], w, amp, base])

    def model_jac(p):
        c, w, a, o = p
        h = w / 2
        den = (D - c) ** 2 + h * h
        f = a * h * h / den + o
        J = np.stack([a * h * h * 2 * (D - c) / den**2,
                      a * (h / den - h**3 / den**2),          # d/dw = (1/2) d/dh [a h^2/den]
                      h * h / den,
                      np.ones_like(D)], axis=1)
        return f, J

    lam = 1e-3
    f, J = model_jac(p)
    chi = float(np.sum(wts * (f - S) ** 2))
    for _ in range(200):
        A = J.T @ (wts[:, None] * J)
        g = J.T @ (wts * (S - f))
        step = np.linalg.solve(A + lam * np.diag(np.diag(A)), g)
        pn = p + step
        fn, Jn = model_jac(pn)
        chin = float(np.sum(wts * (fn - S) ** 2))
        if chin <= chi:
            done = np.all(np.abs(step) <= 1e-13 * (np.abs(p) + 1e-300) + 1e-15 * abs(w))
            p, f, J, chi = pn, fn, Jn, chin
            lam = max(lam / 10, 1e-12)
            if done:
                break
        else:
            lam *= 10
            if lam > 1e12:
                break
    return tuple(p)


def three_lorentzians(D, delta, Ga, Gb, gab, beta_gbr, u_weights=None):
    """The exact fourth-order result of rv4_perturbative.py per unit g1^2 g2^2, for a unit source into
    every a(n) (N_a = 1/Ga per state), summed over states: (1/(2 delta)) times the y-integral."""
    uw = U_WEIGHTS if u_weights is None else u_weights
    L = lambda z: gab / (gab**2 + z**2)                                       # noqa: E731
    ret = sum(w * 0.5 * (L(D + uu * delta) + L(D - uu * delta)) for uu, w in uw.items())
    s3 = -(4 * np.pi * (1 / Ga) / Gb) * (L(D - delta) / Ga + L(D + delta) / Gb - beta_gbr / (Ga * Gb) * ret)
    return s3 / (2 * delta)


def main():
    import time
    lines = []

    def out(s=""):
        lines.append(s); print(s, flush=True)

    out("RV4: self-check of the numerical density-matrix solver (estimates, double precision)")
    out("=" * 92)
    # units: gab = 1
    Ga, Gb, gab, bg = 0.25, 1.75, 1.0, 0.5556 * 1.75
    delta = 0.05

    # 1. production solver against the generic full-density-matrix construction (small system)
    N = 7
    out("1. Element equations against the generic Liouvillian (full density matrix of "
        f"{2 * (2 * N + 1)} states, N = {N}, no truncation of coherences)")
    worst = 0.0
    for (D, g1, g2) in [(0.3, 0.2, 0.2), (-0.4, 0.7, 0.5), (0.1, 1.2, 1.2), (0.0, 0.5, 0.0), (0.2, 0.0, 0.9)]:
        Fg, _ = generic_fluorescence(N, delta, Ga, Gb, gab, bg, D, g1, g2)
        Fp = Gobe(N, 2 * N, delta, Ga, Gb, gab, bg).fluorescence(D, g1, g2)
        worst = max(worst, abs(Fg - Fp) / abs(Fg))
        out(f"   D = {D:+.1f}, g1 = {g1}, g2 = {g2}:  generic {Fg:.12f}   element-wise {Fp:.12f}")
    out(f"   largest relative difference: {worst:.1e}")
    assert worst < 1e-10

    # 2. weak-field limit against the exact fourth-order formula
    out("")
    out("2. Weak fields: intermodulated signal / (g1^2 g2^2) against the exact three-Lorentzian formula")
    N, M = 600, 4
    t0 = time.time()
    G = Gobe(N, M, delta, Ga, Gb, gab, bg)
    g = 0.01
    worst = 0.0
    for D in (-1.5, -0.5, 0.0, 0.4, 1.2):
        num = G.cross(D, g, g) / g**4
        ex = three_lorentzians(D, delta, Ga, Gb, gab, bg)
        worst = max(worst, abs(num / ex - 1))
        out(f"   D = {D:+.1f}:  numerical {num:.6f}   formula {ex:.6f}   ratio - 1 = {num / ex - 1:+.2e}")
    out(f"   (N = {N}, M = {M}, {time.time() - t0:.1f} s; the residual is the next order in g^2 and the finite velocity range)")
    assert worst < 3e-3

    # 3. fitted centre in the weak-field limit against the centre of gravity
    Dg = np.linspace(-3, 3, 25)
    S = np.array([G.cross(D, g, g) for D in Dg])
    c, w, a, o = lorentz_fit(Dg, S)
    cog = delta * (Gb - Ga) / (Ga + Gb - bg)
    out("")
    out("3. One Lorentzian fitted to the weak-field signal (25 points over +-3 gamma_ab)")
    out(f"   fitted centre {c / delta:+.4f} delta, fitted FWHM {w:.4f} gamma_ab;  centre of gravity {cog / delta:+.4f} delta")
    assert abs(c - cog) < 0.01 * delta

    # 4. limits: no recoil; hole alone; symmetric doublet
    out("")
    out("4. Limits (fitted centre of the weak-field signal, in units of delta)")
    G0 = Gobe(300, 4, 0.0, Ga, Gb, gab, bg)
    S0 = np.array([G0.cross(D, 0.05, 0.05) for D in Dg])
    asym = float(np.max(np.abs(S0 - S0[::-1])) / np.max(np.abs(S0)))
    out(f"   no recoil (delta = 0, grid step kept): the signal is symmetric in D to {asym:.1e} of its size")
    Gh = Gobe(N, M, delta, Ga, 400.0, 1.0, 0.0)
    ch = lorentz_fit(Dg, np.array([Gh.cross(D, g, g) for D in Dg]))[0]
    out(f"   lower-level hole alone (Gamma_b = 400 gamma_ab, no return): {ch / delta:+.4f}   (formula: "
        f"{(400.0 - Ga) / (400.0 + Ga):+.4f}; +1 in the limit)")
    Gs = Gobe(N, M, delta, 1.0, 1.0, 1.0, 0.0)
    cs = lorentz_fit(Dg, np.array([Gs.cross(D, g, g) for D in Dg]))[0]
    out(f"   symmetric doublet (Gamma_a = Gamma_b, no return):           {cs / delta:+.5f}   (expected 0)")
    assert abs(cs) < 2e-3 * delta and abs(ch / delta - (400.0 - Ga) / (400.0 + Ga)) < 5e-3

    (HERE / "rv4_gobe_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
