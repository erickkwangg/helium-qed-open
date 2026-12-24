"""W3c (blind checker), run 35: the pole prescription of pole_prescription.py tested in the matrix setting that 2³P
will use, on a one-electron model with one intermediate state below the reference state. No helium number.

Model (a test of the algebra, not of physics). Reference state phi: the lowest l = 1 state (z times a radial
function) of H_p = p^2/2 - Zp/r on an even-tempered ladder z exp(-zeta_i r); E its energy. Intermediate channel:
the l = 0 states of H_s = p^2/2 - Zs/r on a ladder exp(-xi_j r). With Zp/2 < Zs < Zp exactly one s state (the lowest,
"1s") lies below E, as 2³S lies below 2³P: with Zp = 1, Zs = 0.6, w = E - E_1s = 0.055 against 2³P's 0.042, and
2s is above E. The operator is P = d/dz (the z component of the momentum up to i), so

    P0(k) = <phi| d/dz (E - H_s - k)^-1 d/dz |phi> = b^T G(k) b,   G(k) = ((E - k) S - H)^-1 (the s channel),

with b_j = <xi_j | d/dz | phi>. A perturbation lambda V with V = -1/r in both channels (Zp, Zs -> Zp + l, Zs + l)
plays the part of H4: its first-order term is the analog of P_L1,

    P1(k) = 2 db^T G b + b^T G H'' G b,   H'' = V_s - E' S_s,  E' = <phi|V|phi>,  db = D dphi,
    dphi = (E - H_p)'^-1 (V_p - E' S_p) phi   (reduced resolvent, phi^T S dphi = 0).

The quantities tested, for a fixed K (no large-k subtraction is needed for a test of the pole):

    B(l)   = PV int_0^K k P0(k; l) dk,        dB/dl at l = 0 = int_0^K k P1(k) dk  with the FP for the double pole.

Two code paths:
  (A) pseudostates: the generalized eigenproblem of (H_s, S_s); B = sum_n |p_n|^2 F(w_n), F(w) = PV int_0^K k/(w-k) dk
      = -K - w ln|(K - w)/w| (pole_prescription.py (d)); dB/dl by Richardson differences of B at l = +-h, +-2h on the
      same basis, which is "the principal value first, then the first order";
  (B) deflated linear solves at Gauss-Legendre nodes, no eigenvalues except the lowest s pair (s, E_s), by inverse
      iteration: c = s^T b, b_perp = b - S s c, y(k) = G b_perp from the matrix with the s level moved away
      (M + mu S s s^T S; the same y, since s^T b_perp = 0), so y has no pole at w. Then
        P0 = c^2/(w - k) + b_perp^T y,
        P1 = alpha/(w - k) + beta/(w - k)^2 + R(k),
        alpha = 2 c s^T db + 2 c s^T H'' y(w),  beta = c^2 s^T H'' s,
        R(k)  = 2 db^T y + y^T H'' y + 2 c [s^T H'' y(k) - s^T H'' y(w)]/(w - k)   (smooth at w),
      the pole parts integrated with pole_prescription.py's closed forms (PV and FP), R by Gauss-Legendre.
      That is "the first order first, then PV for the simple and FP for the double pole".
(A) and (B) must agree to the quadrature's error, for B(0) (the simple pole) and for dB/dl (both poles).

Run:  python helium/checks/w3c/hyd_pole.py      (prints both paths and their differences; writes nothing)
"""
import sys

import mpmath as mp


def ladder(n, z0, g):
    return [mp.mpf(z0) * mp.mpf(g) ** i for i in range(n)]


def s_matrices(xis):
    """l = 0 functions exp(-xi r) (4 pi dropped): S = 2/s^3, T = xi xi'/s^3, U = <1/r> = 1/s^2."""
    n = len(xis)
    S, T, U = mp.matrix(n, n), mp.matrix(n, n), mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            s = xis[i] + xis[j]
            S[i, j] = 2 / s ** 3
            T[i, j] = xis[i] * xis[j] / s ** 3
            U[i, j] = 1 / s ** 2
    return S, T, U


def p_matrices(zetas):
    """l = 1 functions z exp(-zeta r) (4 pi dropped): S = 8/s^5, T = 4 zeta zeta'/s^5, U = <1/r> = 2/s^4."""
    n = len(zetas)
    S, T, U = mp.matrix(n, n), mp.matrix(n, n), mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            s = zetas[i] + zetas[j]
            S[i, j] = 8 / s ** 5
            T[i, j] = 4 * zetas[i] * zetas[j] / s ** 5
            U[i, j] = 2 / s ** 4
    return S, T, U


def cross(xis, zetas):
    """D_ji = <exp(-xi_j r) | d/dz | z exp(-zeta_i r)> = 2/s^3 - 2 zeta_i/s^4 (4 pi dropped)."""
    D = mp.matrix(len(xis), len(zetas))
    for j, x in enumerate(xis):
        for i, z in enumerate(zetas):
            s = x + z
            D[j, i] = 2 / s ** 3 - 2 * z / s ** 4
    return D


def geneig(H, S):
    """All generalized eigenpairs, vectors S-normalized, ascending."""
    L = mp.cholesky(S)
    Li = mp.inverse(L)
    A = Li * H * Li.T
    A = (A + A.T) / 2
    ev, U = mp.eigsy(A)
    V = Li.T * U
    return [ev[i] for i in range(len(ev))], V


def lowest(H, S, guess=None):
    """The lowest generalized eigenpair by inverse iteration with Rayleigh quotients (no full eigensolve)."""
    ev, V = geneig(H, S) if guess is None else guess
    e = ev[0]
    x = V.column(0)
    for _ in range(6):
        x = mp.lu_solve(H - (e - mp.mpf(10) ** (-mp.mp.dps // 3)) * S, S * x)
        x = x / mp.sqrt((x.T * S * x)[0])
        e = (x.T * H * x)[0]
    if x[0] < 0:
        x = -x
    return e, x


class Model:
    def __init__(self, Zp=1, Zs="0.6", lam=0, ns=24, npp=16, s_lad=("0.05", "1.4"), p_lad=("0.1", "1.4")):
        self.Zp, self.Zs, self.lam = mp.mpf(Zp), mp.mpf(Zs), mp.mpf(lam)
        self.xis = ladder(ns, *s_lad)
        self.zetas = ladder(npp, *p_lad)
        self.Ss, Ts, self.Us = s_matrices(self.xis)
        self.Sp, Tp, self.Up = p_matrices(self.zetas)
        self.Hs = Ts - (self.Zs + self.lam) * self.Us
        self.Hp = Tp - (self.Zp + self.lam) * self.Up
        self.D = cross(self.xis, self.zetas)
        self.E, self.phi = lowest(self.Hp, self.Sp)
        self.b = self.D * self.phi


def F_pv(w, K):
    """PV int_0^K k/(w - k) dk (any real w not 0 or K)."""
    return -K - w * mp.log(abs((K - w) / w))


def F_fp(w, K):
    """FP int_0^K k/(w - k)^2 dk for 0 < w < K."""
    return mp.log((K - w) / w) - K / (K - w)


def path_a(m, K):
    """B by the pseudostates; also returns w_n of the lowest few and |p_n|^2."""
    ev, V = geneig(m.Hs, m.Ss)
    total = 0
    for n in range(len(ev)):
        pn2 = (V.column(n).T * m.b)[0] ** 2
        total += pn2 * F_pv(m.E - ev[n], K)
    return total, [m.E - e for e in ev[:3]]


def gl(n):
    x, w = mp.gauss_quadrature(n, "legendre") if hasattr(mp, "gauss_quadrature") else (None, None)
    if x is not None:
        return x, w
    xs, ws = [], []
    for i in range(1, n + 1):
        r = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(200):
            p0, p1 = mp.mpf(1), r
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * r * p1 - (j - 1) * p0) / j
            dp = n * (r * p1 - p0) / (r * r - 1)
            dr = p1 / dp
            r -= dr
            if abs(dr) < mp.mpf(10) ** (-mp.mp.dps + 5):
                break
        xs.append(r)
        ws.append(2 / ((1 - r * r) * dp * dp))
    return xs, ws


def nodes(K, edges, n):
    """Gauss-Legendre with n nodes on each [edges[i], edges[i+1]] (edges from 0 to K)."""
    xs, ws = gl(n)
    ks, wk = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        a, b = mp.mpf(a), mp.mpf(b)
        for x, w in zip(xs, ws):
            ks.append((a + b) / 2 + (b - a) / 2 * x)
            wk.append((b - a) / 2 * w)
    return ks, wk


def path_b(m, K, edges, n, mu=1):
    """B and dB/dl by the deflated solves (module docstring)."""
    Es, s = lowest(m.Hs, m.Ss)
    w = m.E - Es
    Ss_s = m.Ss * s
    c = (s.T * m.b)[0]
    bperp = m.b - Ss_s * c
    Vs, Vp = -m.Us, -m.Up
    Ep = (m.phi.T * Vp * m.phi)[0]
    Hpp = Vs - Ep * m.Ss
    # dphi: (E S - H) dphi = (V - E' S) phi, phi's own level moved away (its rhs has no phi component)
    Sp_phi = m.Sp * m.phi
    Mp = m.E * m.Sp - m.Hp + mu * Sp_phi * Sp_phi.T
    dphi = mp.lu_solve(Mp, (Vp - Ep * m.Sp) * m.phi)
    db = m.D * dphi
    defl = mu * Ss_s * Ss_s.T

    def y_of(k):
        return mp.lu_solve((m.E - k) * m.Ss - m.Hs + defl, bperp)

    yw = y_of(w)
    sHyw = (s.T * Hpp * yw)[0]
    alpha = 2 * c * (s.T * db)[0] + 2 * c * sHyw
    beta = c ** 2 * (s.T * Hpp * s)[0]
    ks, wk = nodes(K, edges, n)
    I0 = 0
    I1 = 0
    for k, wt in zip(ks, wk):
        y = y_of(k)
        I0 += wt * k * (bperp.T * y)[0]
        sHy = (s.T * Hpp * y)[0]
        R = 2 * (db.T * y)[0] + (y.T * Hpp * y)[0] + 2 * c * (sHy - sHyw) / (w - k)
        I1 += wt * k * R
    B = c ** 2 * F_pv(w, K) + I0
    dB = alpha * F_pv(w, K) + beta * F_fp(w, K) + I1

    def p1_full(k):
        """P1(k) from undeflated solves (no knowledge of s): a guard on alpha and beta near the pole."""
        A = (m.E - k) * m.Ss - m.Hs
        gb = mp.lu_solve(A, m.b)
        return 2 * (db.T * gb)[0] + (gb.T * Hpp * gb)[0]

    # (w - k)^2 P1(k) = beta + alpha (w - k) + R (w - k)^2: from k = w -+ delta, beta and alpha to O(delta^2)
    delta = mp.mpf(10) ** (-(mp.mp.dps // 4))
    f_lo, f_hi = delta ** 2 * p1_full(w - delta), delta ** 2 * p1_full(w + delta)
    beta_rows = (f_lo + f_hi) / 2
    alpha_rows = (f_lo - f_hi) / (2 * delta)
    info = dict(w=w, Es=Es, c2=c ** 2, alpha=alpha, beta=beta, Ep=Ep, phi_dot_dphi=(m.phi.T * m.Sp * dphi)[0],
                ws1=(s.T * Vs * s)[0], alpha_rows=alpha_rows, beta_rows=beta_rows, delta=delta)
    return B, dB, info


def run(K=2, dps=50, h="1e-6", n=40, edges=(0, "0.02", "0.05", "0.1", "0.3", 1, 2), quiet=False, check_h=True,
        **model):
    mp.mp.dps = dps
    K = mp.mpf(K)
    h = mp.mpf(h)
    m0 = Model(**model)
    Ba0, wlow = path_a(m0, K)
    Bl = {}
    for j in (-2, -1, 1, 2):
        Bl[j] = path_a(Model(lam=j * h, **model), K)[0]
    dBa = (8 * (Bl[1] - Bl[-1]) - (Bl[2] - Bl[-2])) / (12 * h)
    dBa10 = None
    if check_h:  # the same Richardson formula with 10 h: its error must grow as h^4 if (A) - (B) is the step's error
        B10 = {j: path_a(Model(lam=j * 10 * h, **model), K)[0] for j in (-2, -1, 1, 2)}
        dBa10 = (8 * (B10[1] - B10[-1]) - (B10[2] - B10[-2])) / (120 * h)
    Bb, dBb, info = path_b(m0, K, list(edges), n)
    Bb2, dBb2, _ = path_b(m0, K, list(edges), n + n // 2)
    out = dict(E=m0.E, wlow=wlow, Ba=Ba0, Bb=Bb, Bb2=Bb2, dBa=dBa, dBa10=dBa10, dBb=dBb, dBb2=dBb2, K=K, **info)
    if not quiet:
        print(f"model Zp = {m0.Zp}, Zs = {m0.Zs}, K = {K}, {len(m0.xis)} s and {len(m0.zetas)} p functions, "
              f"{dps} digits, h = {h}, GL {n} and {n + n // 2} nodes on each of {list(edges)}")
        print(f"E = {mp.nstr(m0.E, 20)}  (exact for the complete basis: {mp.nstr(-m0.Zp ** 2 / 8, 20)})")
        print(f"w_n = E - E_n of the three lowest s pseudostates: {[mp.nstr(x, 12) for x in wlow]}")
        print(f"w (inverse iteration) = {mp.nstr(info['w'], 20)};  c^2 = |<s|P|phi>|^2 = {mp.nstr(info['c2'], 15)}")
        print(f"E' = <phi|V|phi> = {mp.nstr(info['Ep'], 15)}, <s|V|s> = {mp.nstr(info['ws1'], 15)}, "
              f"phi^T S dphi = {mp.nstr(info['phi_dot_dphi'], 3)}")
        print(f"alpha = {mp.nstr(info['alpha'], 15)}, beta = c^2 (<s|V|s> - E') = {mp.nstr(info['beta'], 15)}")
        print(f"guard: alpha, beta from undeflated solves at k = w -+ {mp.nstr(info['delta'], 3)}: differences "
              f"{mp.nstr(info['alpha_rows'] - info['alpha'], 3)}, {mp.nstr(info['beta_rows'] - info['beta'], 3)}")
        print(f"B(0):   (A) pseudostates {mp.nstr(Ba0, 25)}")
        print(f"        (B) deflated     {mp.nstr(Bb, 25)}   (A) - (B) = {mp.nstr(Ba0 - Bb, 3)};"
              f" nodes n -> 1.5 n: {mp.nstr(Bb2 - Bb, 3)}")
        print(f"dB/dl:  (A) Richardson   {mp.nstr(dBa, 25)}")
        print(f"        (B) PV + FP      {mp.nstr(dBb, 25)}   (A) - (B) = {mp.nstr(dBa - dBb, 3)};"
              f" nodes n -> 1.5 n: {mp.nstr(dBb2 - dBb, 3)}")
        if dBa10 is not None:
            print(f"        (A) with 10 h    {mp.nstr(dBa10, 25)}   (A, 10 h) - (B) = {mp.nstr(dBa10 - dBb, 3)}"
                  f" (ratio {mp.nstr((dBa10 - dBb) / (dBa - dBb), 4)}; h^4 gives 1e4)")
        alt = dBb - info["beta"] * F_fp(info["w"], K)
        print(f"        without the FP term (beta dropped): {mp.nstr(alt, 15)}, off by {mp.nstr(dBa - alt, 6)}"
              f" ({mp.nstr(100 * (dBa - alt) / dBa, 3)} % of dB/dl)")
    return out


if __name__ == "__main__":
    run()
