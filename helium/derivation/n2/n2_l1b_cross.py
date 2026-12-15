"""N2, run 7: E_L1's one-body Breit cross term at first order in the e-e interaction, for 2^3S (pseudo-state sums,
as a derivative with respect to a one-body perturbation of the one-electron Hamiltonian).

Exploratory (DEVIATIONS.md D-007). ESTIMATE (finite pseudo-state bases; u from basis changes). This is the last piece
of T_L,cross listed in NOTES.md section 8.6. It is not T_N by itself.

Definition (RBL22 = arXiv:2207.04722v1, bethelog_helike3.tex, eq:12, eq:16):
    P_L1(k) = 2 <H_B G' P G P> + <P G (H_B - <H_B>) G P>,   G = (E - H - k)^-1, G' = reduced (E - H)^-1, P = p1 + p2.
This is exactly d/dlambda of P(k) = <P G P> under H -> H + lambda H_B (psi -> psi + lambda G' H_B psi, E -> E + lambda
<H_B>, G -> G + lambda G (H_B - <H_B>) G). Here H_B is the ONE-BODY part b_1 + b_2, b = -p^4/8 + (pi Z/2) delta^3(r)
(Z = 1 in Z-scaled units; spin-orbit drops out of the scalar dipole sum for an S state). The e-e Breit part is run 4's
E_L1,ee (n2_l1ee_cross.py).

Method. b is one-body, so H_0 + lambda B = sum_a (h_a + lambda b_a): the one-electron Hamiltonian is h + lambda b in
every channel. The cross part at first order in V = 1/r12 is then run 6's alpha^5 analogue (check iii of
n2_l2a_cross.py: X = Y = p, l = 1, weight +2, vertex + pwf_L + pwf_R), evaluated with the lambda-dependent one-electron
data, and
    E_L1,1b,cross = (2/(3 pi)) dI/dlambda at lambda = 0,
where I(lambda) is the method-(I) finite part (pole sums with their own A and D; D_cross = 0 for a triplet at every
lambda, because [p1, [H, p2]] = -grad1.grad2 (1/r12) is a delta(r12) term and b is one-body). The lambda-dependent data:
  - s channel: eps_s(lambda) = eps_s + lambda <s|b|s>, R_s(lambda) = R_s + lambda dR_s, dR_s = sum_sigma sigma
    <sigma|b|s>/(eps_s - e_sigma) over s-channel pseudo-states (Slater basis e^(-zeta r) plus r e^(-r/2); 1s and 2s are
    in the span). b's s-channel matrix is the TRUE one: <phi|p^4|phi'> = int (p^2 phi)(p^2 phi') r^2 dr is finite for
    these functions, plus (1/8) R(0) R'(0) for (pi/2) delta^3.
  - p channel: the pseudo-states of h + lambda b_reg, b_reg = -(1/2)(h_Gal + 1/r)^2, i.e. the basis matrix
    -(1/2)[H S^-1 H + H S^-1 W + W S^-1 H + W2] with W = <1/r>, W2 = <1/r^2> (true). Reason: the p basis contains
    e^(-zeta r) (so that R' is in the span), and on those functions <p^4> diverges. For the true intermediate states
    (regular p waves) p^4/4 = (h + 1/r)^2 and delta^3 gives 0; h_Gal u_N -> h u in L^2 for Galerkin resolvent images,
    and 1/r u_N -> u/r by Hardy's inequality, so this Galerkin form converges to the true matrix elements (judgment;
    tested by basis changes).
  - V matrices <m_p s_b|V|s_a n_p> (dipole kernel r_</r_>^2, angular factor 1/3) to first order in dR_s.
dI/dlambda is a central difference with lambda = 1e-15 at 50 digits (truncation O(lambda^2); the lambda^2 terms of
the data are dropped, which only changes I at O(lambda^2)). For lambda != 0 the 2s-2p degeneracy is lifted at
O(lambda); every term with that pole carries the velocity weight <2p|p|2s> = O(lambda), so its pole is treated as 0
below |a| < 1e-12 (error O(lambda ln lambda) in the derivative).

Checks:
  (i)   lambda = 0 reproduces run 1's alpha^5 l1_cross = 1.711 041 519 4e-4 (I = -(9/4) l1_cross);
  (ii)  <s|b|s> = -1/8 (1s) and -5/128 (2s) (Dirac, no spin-orbit for s), <2p|b_reg|2p> = -7/384;
  (iii) Z-scaling: with b = 1/r the one-electron Hamiltonian is p^2/2 - (1 - lambda)/r, and the first-order cross
        integral scales as Z'^3 (Z'^4 from the k-integral in Z-scaled units, 1/Z' from V; D_cross = 0, so no log), so
        dI/dlambda = -3 I(0). This tests the whole lambda machinery (dR_s, eps shifts, p-state perturbation, V
        matrices) except b_reg's (h_Gal + 1/r)^2 form;
  (iv)  the pseudo-state D(lambda) stays 0 (dD/dlambda = 0);
  (v)   convergence of dI/dlambda and dA/dlambda over the bases, and k R(k) = k [k P_L1 - A_L1] at fixed k (it must
        vanish at large k: D_L1,cross = 0, and no k^(-1/2) or ln k/k term is expected in a cross part, NOTES.md 6.5);
  (vi)  a second discretisation of p^4 in the p channel, -(1/2)(H + W) S^-1 (H + W) (1/r^2 through the basis); same
        limit;
  (vii) the s channel done differently. The true first-order orbital has a singular part: with q = -1/(4r),
        b R = b'R + (h - eps)(q R) on an eigenstate, b' = -(1/2)(eps + 1/r)^2 - (1/4)(r/r^3).grad (RBL22 eq:r:1-r:2
        for one electron: the delta^3 term and the singular part of p^4 cancel against (h - eps)(qR)). So
        dR = g' b R = g' b' R - (q - <q>) R, since g' (h - eps) = -(1 - |s><s|). The +R/(4r) part is then exact
        (a term list with r^-1) and only g' b' R goes through the s basis. The identity is checked on every s basis
        function (both sides as exact integrals). The main method instead represents +R/(4r) through the even-tempered
        s basis (an exponential-sum approximation of 1/r down to r ~ 1/zeta_max); the two must agree as the basis grows.
Radial double integrals: run 4's kfun with a finite-sum (Frullani for r^-1) form of its tri at 110 digits instead of
the 2F1, about 40 times faster; tested against the 2F1 form.

Run: python helium/derivation/n2/n2_l1b_cross.py [--quick]
"""

import argparse
import pathlib
import sys
import time

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "c1-coefficient"))
sys.path.insert(0, str(HERE))
import bethe_log_ps as bl  # noqa: E402  (H2 run 7: Slater-basis pseudo-states, exact one-centre integrals)
import n2_l1ee_cross as l1  # noqa: E402  (run 4: radial double integrals of Slater primitives)
import n2_l2a_cross as l2a  # noqa: E402  (run 6: term-list algebra, p^2 of an s wave)
import n2_l3first_cross as l3f  # noqa: E402  (run 5: bases, orbitals, pair list)

mp.mp.dps = 50
HALF = mp.mpf(1) / 2
EPS, RS, DRS, PAIRS = l3f.EPS, l3f.RS, l3f.DRS, l3f.PAIRS
ZP = mp.mpf(10) ** -12      # poles below this are treated as 0 (see docstring)
LAM = mp.mpf(10) ** -15
MONO = [(1, mp.mpf(1))]     # dipole kernel r_<^1 / r_>^2


# ---------------------------------------------------------------- 1. one-electron matrices
def gal_inv(S):
    return mp.inverse(S)


def p_channel_mats(bp, which):
    """S, H and the perturbation matrix B in the p basis. which = 'breit' (b_reg), 'breit_g' (b_reg with the Galerkin
    1/r^2) or 'coul' (1/r)."""
    S, H = bl.matrices(bp, 1)
    nb = len(bp)
    W = mp.matrix(nb, nb)
    W2 = mp.matrix(nb, nb)
    for i, (n1, z1) in enumerate(bp):
        for j, (n2, z2) in enumerate(bp):
            W[i, j] = bl.I(n1 + n2 + 1, z1 + z2)
            W2[i, j] = bl.I(n1 + n2, z1 + z2)
    if which == "coul":
        return S, H, W
    Si = gal_inv(S)
    if which == "breit_r":
        which = "breit"
    if which == "breit_g":   # second discretisation: 1/r^2 also through the basis, -(1/2)(H + W) S^-1 (H + W)
        B = -HALF * (H + W) * Si * (H + W)
    else:
        B = -HALF * (H * Si * H + H * Si * W + W * Si * H + W2)
    return S, H, (B + B.T) / 2


def s_channel_mats(bs, which):
    """S, H and the TRUE perturbation matrix of b = -p^4/8 + (pi/2) delta^3 (or 1/r) in the s basis."""
    S, H = bl.matrices(bs, 0)
    nb = len(bs)
    B = mp.matrix(nb, nb)
    if which == "coul":
        for i, (n1, z1) in enumerate(bs):
            for j, (n2, z2) in enumerate(bs):
                B[i, j] = bl.I(n1 + n2 + 1, z1 + z2)
        return S, H, B
    P2 = [l2a.p2_radial([(mp.mpf(1), n, z)]) for (n, z) in bs]
    for i in range(nb):
        for j in range(nb):
            v = mp.fsum(c1 * c2 * bl.I(j1 + j2 + 2, a1 + a2) for (c1, j1, a1) in P2[i] for (c2, j2, a2) in P2[j])
            d = (1 if bs[i][0] == 0 else 0) * (1 if bs[j][0] == 0 else 0)
            B[i, j] = -v / 8 + mp.mpf(d) / 8
    return S, H, B


def eig(S, H):
    L = mp.cholesky(S)
    Li = mp.inverse(L)
    A = Li * H * Li.T
    A = (A + A.T) / 2
    E, Q = mp.eigsy(A)
    return [E[i] for i in range(S.rows)], Li.T * Q


def bprime_R(s):
    """b'R = -(1/2)(eps + 1/r)^2 R - (1/4) R'/r^2 (one-electron form of RBL22 eq:r:2), as a term list."""
    R, dR, e = RS[s], DRS[s], EPS[s]
    t = (l2a.scale(R, -HALF * e * e) + l2a.scale(l2a.times_rpow(R, -1), -e) + l2a.scale(l2a.times_rpow(R, -2), -HALF)
         + l2a.scale(l2a.times_rpow(dR, -2), -mp.mpf(1) / 4))
    return l2a.merge(t)


def h_minus_eps(phi, eps):
    """(h - eps) phi for an s-wave term list: -(1/2)(phi'' + 2 phi'/r) - phi/r - eps phi."""
    d1 = l2a.deriv(phi)
    t = (l2a.scale(l2a.deriv(d1), -HALF) + l2a.scale(l2a.times_rpow(d1, -1), -1) + l2a.scale(l2a.times_rpow(phi, -1), -1)
         + l2a.scale(phi, -eps))
    return l2a.merge(t)


def s_perturbation(bs, which):
    """eps shifts <s|b|s> and the first-order orbital corrections dR_s (coefficients in the s basis, plus an explicit
    term list for which = 'breit_r').

    'breit_r' (check vii): RBL22's regularisation for one electron, b R = b' R + (h - eps)(q R) with q = -1/(4r)
    (derived in the module docstring of this run's NOTES section 9; verified here on every basis function), so
    dR = g' b R = g' b' R - (q - <q>) R (g' = (eps - h)^-1 reduced, so g'(h - eps) = -(1 - |s><s|)): the singular
    +R/(4r) part is exact and only g' b' R uses the basis."""
    S, H, B = s_channel_mats(bs, "breit" if which == "breit_r" else which)
    E, C = eig(S, H)
    nb = len(bs)
    # identify 1s and 2s among the pseudo-states, and fix their signs to match RS (positive at r = 0)
    idx = {}
    for s in ("1s", "2s"):
        m = min(range(nb), key=lambda q: abs(E[q] - EPS[s]))
        assert abs(E[m] - EPS[s]) < mp.mpf(10) ** -25, (s, E[m])
        idx[s] = m
    col = {}
    for s, m in idx.items():
        v = [C[i, m] for i in range(nb)]
        val0 = mp.fsum(v[i] for i in range(nb) if bs[i][0] == 0)
        sgn = 1 if val0 > 0 else -1
        col[s] = [sgn * x for x in v]
    shift, dcoef, extra = {}, {}, {}
    Bc = {s: [mp.fsum(B[i, j] * col[s][j] for j in range(nb)) for i in range(nb)] for s in col}
    ident = mp.mpf(0)
    if which == "breit_r":
        for s in col:
            bp_ov = bl.overlaps(bs, bprime_R(s))
            qR = l2a.scale(l2a.times_rpow(RS[s], -1), -mp.mpf(1) / 4)
            for i, (n, z) in enumerate(bs):
                hphi = h_minus_eps([(mp.mpf(1), n, z)], EPS[s])
                comm = mp.fsum(c1 * c2 * bl.I(j1 + j2 + 2, a1 + a2) for (c1, j1, a1) in hphi for (c2, j2, a2) in qR)
                ident = max(ident, abs(Bc[s][i] - bp_ov[i] - comm))
            Bc[s] = bp_ov
            qavg = mp.fsum(c1 * c2 * bl.I(j1 + j2 + 2, a1 + a2) for (c1, j1, a1) in RS[s] for (c2, j2, a2) in qR)
            extra[s] = l2a.merge(l2a.scale(qR, -1) + l2a.scale(RS[s], qavg))   # -(q - <q>) R: g'(h - eps) = -(1 - |s><s|)
    for s in col:
        shift[s] = mp.fsum(col[s][i] * Bc[s][i] for i in range(nb))
        d = [mp.mpf(0)] * nb
        for m in range(nb):
            if m == idx[s]:
                continue
            bm = mp.fsum(C[i, m] * Bc[s][i] for i in range(nb))
            f = bm / (EPS[s] - E[m])
            for i in range(nb):
                d[i] += C[i, m] * f
        dcoef[s] = d
    # check that col[s] reproduces RS[s] (value and first moment)
    err = mp.mpf(0)
    for s in col:
        for r in (mp.mpf("0.3"), mp.mpf(2)):
            a = mp.fsum(col[s][i] * r ** bs[i][0] * mp.exp(-bs[i][1] * r) for i in range(nb))
            err = max(err, abs(a - l2a.evalt(RS[s], r)))
    return shift, dcoef, err, extra, ident


# ---------------------------------------------------------------- 2. lambda-dependent data
_TRI = {}


def tri_closed(P, lam, Q, mu):
    """int_0^inf dr2 r2^Q e^(-mu r2) int_0^r2 r1^P e^(-lam r1) dr1 for integers P >= 0, Q >= -1, as the finite sum
    P!/lam^(P+1) [Q!/mu^(Q+1) - sum_{m=0}^{P} lam^m/m! (Q+m)!/(lam+mu)^(Q+m+1)], evaluated at 110 digits (the bracket
    cancels like (lam/mu)^(P+1) when lam << mu); for Q = -1 the m = 0 term is a Frullani integral. Same value as run
    4's hypergeometric tri (tested)."""
    key = (P, Q, mp.nstr(lam, 40), mp.nstr(mu, 40))
    if key in _TRI:
        return _TRI[key]
    with mp.workdps(110):
        la, m_ = mp.mpf(lam), mp.mpf(mu)
        if Q == -1:   # Frullani: int r^-1 (e^(-mu r) - e^(-(lam+mu) r)) dr = ln((lam+mu)/mu)
            br = mp.log((la + m_) / m_) - mp.fsum(la**m / (m * (la + m_) ** m) for m in range(1, P + 1))
        else:
            br = mp.factorial(Q) / m_ ** (Q + 1) - mp.fsum(la**m / mp.factorial(m) * mp.factorial(Q + m) / (la + m_) ** (Q + m + 1)
                                                          for m in range(P + 1))
        v = mp.factorial(P) / la ** (P + 1) * br
    v = +v
    _TRI[key] = v
    return v


def kfun_fast(A1, A2):
    """run 4's kfun with the dipole kernel (mono = [(1, 1)]), using tri_closed (all powers are integers >= 0 here)."""
    tot = mp.mpf(0)
    for (c1, j1, a1) in A1:
        for (c2, j2, a2) in A2:
            tot += c1 * c2 * (tri_closed(j1 + 3, a1, j2, a2) + tri_closed(j2 + 3, a2, j1, a1))
    return tot


def K3_tensor(bp, bs):
    """K3[(i, al, j, s)] = K[chi_i phi_al, chi_j R_s] (dipole kernel), i, j p basis, al s basis."""
    T = {}
    for s in ("1s", "2s"):
        Ab = [l3f.plain([(mp.mpf(1), n0, z)], RS[s]) for (n0, z) in bp]
        for i, (ni, zi) in enumerate(bp):
            for al, (na, za) in enumerate(bs):
                A1 = [(mp.mpf(1), ni + na, zi + za)]
                for j in range(len(bp)):
                    T[(i, al, j, s)] = kfun_fast(A1, Ab[j])
    return T


def base_data(kmin, kmax, sub, which):
    bp = l3f.basis("p", kmin, kmax, sub)
    bs = bl.channel_basis(0, kmin, kmax, sub)
    Sp, Hp, Bp = p_channel_mats(bp, which)
    shift, dcoef, serr, extra, ident = s_perturbation(bs, which)
    nbp = len(bp)
    F = [[(mp.mpf(1), n0, z)] for (n0, z) in bp]
    Mx0 = {}
    for sa in ("1s", "2s"):
        for sb in ("1s", "2s"):
            M = mp.matrix(nbp, nbp)
            Aa = [l3f.plain(F[i], RS[sa]) for i in range(nbp)]
            Ab = [l3f.plain(F[i], RS[sb]) for i in range(nbp)]
            for i in range(nbp):
                for j in range(nbp):
                    M[i, j] = kfun_fast(Aa[i], Ab[j])
            Mx0[(sa, sb)] = M
    T = K3_tensor(bp, bs)
    Mx1 = {}
    for sa in ("1s", "2s"):
        for sb in ("1s", "2s"):
            M = mp.matrix(nbp, nbp)
            for i in range(nbp):
                for j in range(nbp):
                    M[i, j] = (mp.fsum(dcoef[sa][al] * T[(i, al, j, sb)] for al in range(len(bs)))
                               + mp.fsum(dcoef[sb][be] * T[(j, be, i, sa)] for be in range(len(bs))))
            Mx1[(sa, sb)] = M
    if extra:   # the explicit part of dR_s (check vii)
        for sa in ("1s", "2s"):
            for sb in ("1s", "2s"):
                Xa = [l3f.plain(F[i], extra[sa]) for i in range(nbp)]
                Xb = [l3f.plain(F[i], extra[sb]) for i in range(nbp)]
                Ra = [l3f.plain(F[i], RS[sa]) for i in range(nbp)]
                Rb = [l3f.plain(F[i], RS[sb]) for i in range(nbp)]
                for i in range(nbp):
                    for j in range(nbp):
                        Mx1[(sa, sb)][i, j] += kfun_fast(Xa[i], Rb[j]) + kfun_fast(Xb[j], Ra[i])
    # overlaps of the p basis with R_s' and with d/dr of dR_s
    ov0 = {s: bl.overlaps(bp, DRS[s]) for s in DRS}
    ov1 = {}
    for s in DRS:
        dterms = l2a.merge([t for al, (na, za) in enumerate(bs)
                            for t in l2a.deriv([(dcoef[s][al], na, za)])] + (l2a.deriv(extra[s]) if extra else []))
        ov1[s] = bl.overlaps(bp, dterms)
    return dict(bp=bp, bs=bs, Sp=Sp, Hp=Hp, Bp=Bp, shift=shift, serr=serr, Mx0=Mx0, Mx1=Mx1, ov0=ov0, ov1=ov1,
                ident=ident)


def data_at(base, lam):
    nb = len(base["bp"])
    E, C = eig(base["Sp"], base["Hp"] + lam * base["Bp"])
    eps = {s: EPS[s] + lam * base["shift"][s] for s in EPS}
    w = {s: [mp.fsum(C[i, m] * (base["ov0"][s][i] + lam * base["ov1"][s][i]) for i in range(nb)) for m in range(nb)]
         for s in EPS}
    Cm = {key: C.T * (base["Mx0"][key] + lam * base["Mx1"][key]) * C for key in base["Mx0"]}
    return dict(E=E, nb=nb, w=w, C=Cm, eps=eps, E0=eps["1s"] + eps["2s"], C_p=C)


# ---------------------------------------------------------------- 3. pole sums (run 6's poles1 with lambda-dependent eps)
def xlogx(a):
    return mp.mpf(0) if abs(a) < ZP else a * mp.log(a)


def Lv1(a, b):
    if abs(a) < ZP and abs(b) < ZP:
        return mp.mpf(0)
    if abs(a - b) < mp.mpf(10) ** -25:
        return -(mp.log(a) + 1)
    return (xlogx(a) - xlogx(b)) / (b - a)


def poles(d, a_l, weight):
    E, nb, C, eps, E0 = d["E"], d["nb"], d["C"], d["eps"], d["E0"]
    x = y = d["w"]
    dl = {s: [E[m] - eps[s] for m in range(nb)] for s in eps}
    V, P = [], []
    for (s1p, s2p, sgp) in PAIRS:
        for (s1, s2, sg) in PAIRS:
            CV = C[(s1, s2p)]
            CP = C[(s1p, s2p)]
            for n in range(nb):
                for m in range(nb):
                    V.append((weight * HALF * sgp * sg * a_l * x[s1p][n] * y[s2][m] * CV[n, m], dl[s1p][n], dl[s2][m]))
                    cpw = -weight * HALF * sgp * sg * a_l * CP[n, m] * x[s1][n] * y[s2][m] / (E[n] + E[m] - E0)
                    P.append((cpw, dl[s2][m], "L"))
                    P.append((cpw, dl[s1][n], "R"))
    return V, P


def moments(V, P):
    out = {k: mp.mpf(0) for k in ("A", "D", "Iv", "Il", "Ir")}
    for (c, a, b) in V:
        out["D"] += c
        out["Iv"] += c * Lv1(a, b)
    for (c, a, side) in P:
        out["A"] += c
        out["D"] += -c * a
        out["I" + ("l" if side == "L" else "r")] += c * xlogx(a)
    out["I"] = out["Iv"] + out["Il"] + out["Ir"]
    return out


KGRID = [mp.mpf(2) ** j for j in range(0, 15)]  # k = 1 .. 16384 (Z-scaled)


def Rk(V, P, k):
    """R(k) = k P - A for the pole lists (no logarithms, so poles near 0 need no special treatment)."""
    s = mp.mpf(0)
    for (c, a, b) in V:
        s += c * k / ((k + a) * (k + b))
    for (c, a, _) in P:
        s += -c * a / (k + a)
    return s


def evaluate(base, lam):
    d = data_at(base, lam)
    V, P = poles(d, mp.mpf(1) / 3, mp.mpf(2))
    mo = moments(V, P)
    mo["kR"] = [k * Rk(V, P, k) for k in KGRID]
    return mo, d


def p_expect_2p(base):
    """<2p|B|2p> for the p-channel perturbation matrix (2p = r e^(-r/2)/(2 sqrt 6) is in the span)."""
    bp = base["bp"]
    k = bp.index((1, HALF))
    nb = len(bp)
    c = [mp.mpf(0)] * nb
    c[k] = 1 / (2 * mp.sqrt(6))
    return mp.fsum(c[i] * base["Bp"][i, j] * c[j] for i in range(nb) for j in range(nb))


def run(kmin, kmax, sub, which):
    t0 = time.time()
    base = base_data(kmin, kmax, sub, which)
    m0, d0 = evaluate(base, mp.mpf(0))
    mp_, _ = evaluate(base, LAM)
    mm, _ = evaluate(base, -LAM)
    der = {k: (mp_[k] - mm[k]) / (2 * LAM) for k in ("I", "Iv", "Il", "Ir", "A", "D")}
    der["kR"] = [(a - b) / (2 * LAM) for a, b in zip(mp_["kR"], mm["kR"])]
    return dict(nbp=len(base["bp"]), nbs=len(base["bs"]), base=base, m0=m0, der=der, secs=time.time() - t0,
                e2p=p_expect_2p(base))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    out = []

    def w(s):
        out.append(s)
        print(s, flush=True)
    w("N2 run 7: E_L1's one-body Breit cross term at first order in the e-e interaction, 2^3S. Exploratory (D-007);")
    w("ESTIMATE. Units: m alpha^2 (Z alpha)^5 (Z^5 coefficient), RBL22's beta_L convention (Z-scaled k, theta(k - 1)).")
    w(f"E_L1,1b,cross = (2/(3 pi)) dI/dlambda, central difference, lambda = {mp.nstr(LAM, 2)}, {mp.mp.dps} digits.")
    grid = [(-2, 8, 2), (-2, 8, 3)] if args.quick else [(-2, 8, 2), (-2, 8, 3), (-2, 10, 3), (-2, 12, 3), (-2, 8, 4),
                                                       (-2, 10, 4), (-2, 12, 4), (-3, 12, 4)]
    l1ref = mp.mpf("1.7110415194e-4")
    grid_g = [(-2, 8, 3), (-2, 12, 3), (-2, 10, 4)] if not args.quick else [(-2, 8, 3)]
    grid_r = [(-2, 8, 2), (-2, 8, 3), (-2, 12, 3), (-2, 8, 4), (-2, 12, 4)] if not args.quick else [(-2, 8, 2), (-2, 8, 3)]
    grids = {"coul": grid, "breit": grid, "breit_g": grid_g, "breit_r": grid_r}
    summary = {}
    for which in ("coul", "breit", "breit_g", "breit_r"):
        w("")
        w({"coul": "A. Check (iii), b = 1/r (Z-scaling: dI/dlambda must equal -3 I(0)):",
           "breit": "B. b = -p^4/8 + (pi/2) delta^3 (s channel, true matrix elements); p channel -(1/2)(h_Gal + 1/r)^2 with"
                    " the true <1/r^2>:",
           "breit_g": "E. Check (vi), second discretisation of p^4 in the p channel, -(1/2)(H + W) S^-1 (H + W) (1/r^2 through"
                      " the basis; same limit):",
           "breit_r": "H. Check (vii), the s channel with the singular part exact: dR_s = g' b' R_s - (q - <q>) R_s, q = -1/(4r)"
                      " (RBL22 eq:r:1-r:2 for one electron); b R = b' R + (h - eps)(q R) is verified on every s basis function"
                      " ('identity'):"}[which])
        res = []
        for (kmin, kmax, sub) in grids[which]:
            r = run(kmin, kmax, sub, which)
            res.append(r)
            m0, der = r["m0"], r["der"]
            w(f"basis zeta = 2^(k/{sub}), k/{sub} in [{kmin}, {kmax}] (p: {r['nbp']}, s: {r['nbs']} functions;"
              f" {r['secs']:.0f} s):")
            w(f"   (i) lambda = 0: I = {mp.nstr(m0['I'], 14)}, l1_cross = -I/(9/4) = {mp.nstr(-m0['I'] / (mp.mpf(9) / 4), 12)}"
              f" (run 1: {mp.nstr(l1ref, 11)}); A = {mp.nstr(m0['A'], 12)}, D = {mp.nstr(m0['D'], 3)}")
            sh = r["base"]["shift"]
            w(f"   (ii) <1s|b|1s> = {mp.nstr(sh['1s'], 15)}, <2s|b|2s> = {mp.nstr(sh['2s'], 15)},"
              f" <2p|B_p|2p> = {mp.nstr(r['e2p'], 15)}; s-orbital identification error {mp.nstr(r['base']['serr'], 3)}"
              + (f"; identity b R = b'R + (h - eps)(qR) on the basis: max error {mp.nstr(r['base']['ident'], 3)}"
                 if which == "breit_r" else ""))
            w(f"   dI/dlambda = {mp.nstr(der['I'], 14)} (vertex {mp.nstr(der['Iv'], 10)}, pwf_L {mp.nstr(der['Il'], 10)},"
              f" pwf_R {mp.nstr(der['Ir'], 10)}); dA/dlambda = {mp.nstr(der['A'], 12)}; dD/dlambda = {mp.nstr(der['D'], 3)}")
            if which == "coul":
                w(f"   -3 I(0) = {mp.nstr(-3 * m0['I'], 14)}; dI/dlambda + 3 I(0) = {mp.nstr(der['I'] + 3 * m0['I'], 3)};"
                  f" dA/dlambda + A(0) = {mp.nstr(der['A'] + m0['A'], 3)} (A = -2<p1.p2> at first order scales as Z')")
            else:
                w(f"   E_L1,1b,cross = (2/(3 pi)) dI/dlambda = {mp.nstr(2 / (3 * mp.pi) * der['I'], 12)}")
        summary[which] = [(g, 2 / (3 * mp.pi) * r["der"]["I"]) for g, r in zip(grids[which], res)]
        if which == "breit":
            vals = [2 / (3 * mp.pi) * r["der"]["I"] for r in res]
            w("")
            w("C. E_L1,1b,cross over the bases: " + ", ".join(mp.nstr(v, 10) for v in vals))
            w("")
            w("D. Large-k behaviour: k R_L1(k) = k [k P_L1(k) - A_L1] at fixed k (D_L1,cross = 0, so it must vanish as k grows):")
            w("   k      " + "".join(f"{str(g):>20}" for g in grid))
            for i, k in enumerate(KGRID):
                w(f"   {int(k):5d} " + "".join(f"{mp.nstr(r['der']['kR'][i], 10):>20}" for r in res))
    b = dict(summary["breit"])
    w("")
    w("F. The two discretisations side by side: " + "; ".join(
        f"{g}: {mp.nstr(b[g], 8)} vs {mp.nstr(v, 8)} (diff {mp.nstr(v - b[g], 2)})" for (g, v) in summary["breit_g"]))
    cen = b[grid[-1]]
    if args.quick:
        changes = [abs(b[grid[-1]] - b[grid[-2]])]
        what = "twice the change between the two bases"
    else:
        changes = [abs(b[(-3, 12, 4)] - b[(-2, 12, 4)]), abs(b[(-2, 12, 4)] - b[(-2, 10, 4)]),
                   abs(b[(-2, 12, 4)] - b[(-2, 12, 3)])]
        what = ("twice the largest change among the largest bases (kmin -3 vs -2 at (12, 4); kmax 12 vs 10 at sub 4;"
                " spacing sub 4 vs 3 at kmax 12)")
    w("   The two s-channel treatments side by side: " + "; ".join(
        f"{g}: {mp.nstr(b[g], 8)} vs {mp.nstr(v, 8)} (diff {mp.nstr(v - b[g], 2)})" for (g, v) in summary["breit_r"]))
    disc = max(abs(v - b[g]) for (g, v) in summary["breit_g"])
    rr = dict(summary["breit_r"])
    rl = grid_r[-1]
    disc_r = abs(rr[rl] - cen)
    u = max(2 * max(changes), disc, disc_r)
    w("")
    w(f"G. Result (ESTIMATE): E_L1,1b,cross = {mp.nstr(cen, 6)} (u {mp.nstr(u, 2)}), basis {grid[-1]}; u = max({what}"
      f" = {mp.nstr(2 * max(changes), 2)}, spread between the two p^4 discretisations = {mp.nstr(disc, 2)}, difference from"
      f" the regularised s channel in its largest basis {rl} = {mp.nstr(disc_r, 2)}).")
    text = "\n".join(out) + "\n"
    if not args.quick:
        (HERE / "n2_l1b_cross_output.txt").write_text(text)


if __name__ == "__main__":
    main()
