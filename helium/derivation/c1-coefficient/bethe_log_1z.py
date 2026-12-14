"""H2 run 7: 1/Z coefficient l1 of the nonrelativistic Bethe logarithm for 2^3S, by first-order perturbation theory
on one-electron pseudo-states (spectral method). Exploratory (D-003); a test of the machinery beta_L,1 will need.

Quantity: ln(k0/Z^2) = N(lambda)/D(lambda) in Z-scaled units, H = h1 + h2 + lambda/r12, lambda = 1/Z, with
N = <v|F(H - E)|v>, F(x) = x ln(2x), D = <v|(H - E)|v> = 2 pi <delta(r1) + delta(r2)>, v = (grad1 + grad2) psi
(RBL22 = arXiv:2207.04722v1 eq:5). Then l0 = N0/D0 and l1 = (N1 - l0 D1)/D0. Target: YP10 = arXiv:1001.0406v2 Table
`tab:bethelog`, row c_1, 2^3S column: 0.027 759 43 (from fits; see bethe_log_ps.py).

First-order formula (checked numerically on random matrices by bethe_log_dk_check.py): with A = H - E = A0 + lambda A1,
A0 diagonal in the eigenbasis of H0 (pseudo-states), A1 = V - E1, v = v0 + lambda v1,
   N1 = 2 sum_n v1_n F(x_n) v0_n + sum_{n,n'} v0_n v0_n' F[x_n, x_n'] (A1)_{nn'},
where F[x, y] = (F(x) - F(y))/(x - y) (F'(x) at x = y) is the divided difference (Daleckii-Krein). Only states n in the
support of v0 enter both sums.

2^3S (a = 1s, b = 2s, psi0 = A[phi_a phi_b], E0 = -5/8, E1 = 137/729). With p-wave pseudo-states P_m (energies e_m)
and the antisymmetrised products Phi_{m,c} = A[P_m Y_1 (x) phi_c] (radial-coefficient form; angular factors below):
   v0 = sum_m [c^a_m Phi_{m,b} - c^b_m Phi_{m,a}],  c^c_m = <P_m|R_c'>,  x(Phi_{m,b}) = e_m - eps_a, x(Phi_{m,a}) =
   e_m - eps_b.
   A1 block: <Phi_{m,c}|V|Phi_{m',c'}> = R0[P_m P_m'; R_c R_c'] - (1/3) R1[P_m R_c'; R_c P_m'] - E1 delta, where
   R^L[rho1; rho2] = int int rho1(r1) rho2(r2) r<^L/r>^(L+1) r1^2 r2^2 dr1 dr2 (exact closed forms, function K below).
   v1 (pairs with v0's coefficients): v1_(m,c) = -<div Phi_{m,c}|psi1>/sqrt3, with psi1 = R0'(V - E1) psi0 and
     div Phi_{m,c} = A[f_m Y00 (x) phi_c] + A[P_m (x) R_c' (1,1)_0],  f_m = sqrt3 (P_m' + 2 P_m/r);
     <div Phi_{m,c}|psi1> = (0,0) part + (1,1) part:
       (0,0): R0[(g'_c~ f_m) R_a; R_c R_b] - R0[(g'_c~ f_m) R_b; R_c R_a], with g'_c~ = (eps_c~ - h_s)'^-1 the s-wave
              reduced Green function at the energy of the OTHER orbital c~ (excluding phi_c~);
       (1,1): (1/sqrt3) sum_m'' c^c_m'' / (E0 - e_m - e_m'') * {R1[P_m R_a; P_m'' R_b] - R1[P_m R_b; P_m'' R_a]}.
   The angular factors (1/3 for the exchange dipole of a p_i s -> s p_i pair; 1/sqrt3 for <(1,1)_0|P_1(cos)|(0,0)_0>;
   div of P(r) Y_1i summed over i = sqrt3 (P' + 2P/r) Y00; the (1,1)_0 coefficient 1) are derived in NOTES.md 4g and
   checked by the identity <div Phi_{m,b}|psi0> = -sqrt3 c^a_m (printed) and by D1 = 2 delta1 (run 1).
Checks printed: D0 = 9/4 exactly; D1 against 2 delta_1 = 2 x (-0.211 483 630 3) from first_order_delta_output.txt
(run 1; Drake's -0.211484); E1 = 137/729 from the same Slater-integral code; l0 against bethe_log_ps.py.

Usage: python bethe_log_1z.py --subs 1 2 3 4 --range-check. Output: bethe_log_1z_output.txt (about 8
minutes on one core).
"""

import argparse
import time

import mpmath as mp

import bethe_log_ps as bl

mp.mp.dps = 50
HALF = mp.mpf(1) / 2
S2 = mp.sqrt(2)
SQ3 = mp.sqrt(3)

# Hydrogenic radial functions as term lists (c, j, a) = c r^j e^(-a r).
R1S = [(mp.mpf(2), 0, mp.mpf(1))]
R2S = [(1 / S2, 0, HALF), (-1 / (2 * S2), 1, HALF)]
DELTA1_RUN1 = mp.mpf("-0.2114836303")  # first_order_delta_output.txt, 2^3S (u = 7.6e-10)
YP10_C1_3S = mp.mpf("0.02775943")


def K(p1, al, p2, be, L):
    """int int r1^(p1+2) e^(-al r1) r2^(p2+2) e^(-be r2) r<^L / r>^(L+1) dr1 dr2 (exact finite sums)."""
    k1, q = p2 + 2 + L, p1 + 1 - L
    k2, q2 = p2 + 1 - L, p1 + 2 + L
    assert q >= 0 and k2 >= 0 and k1 >= 0, (p1, p2, L)
    s = al + be
    A = mp.factorial(k1) / be ** (k1 + 1) * (mp.factorial(q) / al ** (q + 1)
                                              - mp.fsum(be ** j / mp.factorial(j) * mp.factorial(q + j) / s ** (q + j + 1)
                                                        for j in range(k1 + 1)))
    B = mp.factorial(k2) / be ** (k2 + 1) * mp.fsum(be ** j / mp.factorial(j) * mp.factorial(q2 + j) / s ** (q2 + j + 1)
                                                    for j in range(k2 + 1))
    return A + B


def prod(f, g):
    return [(c1 * c2, j1 + j2, a1 + a2) for (c1, j1, a1) in f for (c2, j2, a2) in g]


def RL(rho1, rho2, L):
    return mp.fsum(c1 * c2 * K(p1, a1, p2, a2, L) for (c1, p1, a1) in rho1 for (c2, p2, a2) in rho2)


def basis_fn(bf):
    n, z = bf
    return [(mp.mpf(1), n, z)]


def deriv(f):
    out = []
    for (c, j, a) in f:
        if j:
            out.append((c * j, j - 1, a))
        out.append((-c * a, j, a))
    return out


def run(kmin, kmax, sub, verbose=True):
    t0 = time.time()
    eps = {"a": -HALF, "b": -HALF / 4}
    R = {"a": R1S, "b": R2S}
    E0 = eps["a"] + eps["b"]
    E1 = RL(prod(R1S, R1S), prod(R2S, R2S), 0) - RL(prod(R1S, R2S), prod(R2S, R1S), 0)
    # p channel (basis contains R_a' and R_b' exactly) and s channel (contains 1s and 2s exactly).
    bp = bl.channel_basis(1, kmin, kmax, sub)
    bs = bl.channel_basis(0, kmin, kmax, sub)
    ep, Cp = bl.pseudo_states(bp, 1)
    es, Cs = bl.pseudo_states(bs, 0)
    Np, Ns = len(bp), len(bs)
    Rd = {c: deriv(R[c]) for c in "ab"}
    # c^c_m = <P_m|R_c'>
    ovd = {c: mp.matrix(bl.overlaps(bp, Rd[c])) for c in "ab"}
    cc = {c: Cp.T * ovd[c] for c in "ab"}
    # Basis-level Slater tensors.
    chi = [basis_fn(b) for b in bp]
    R0pp = {}
    for (c, d) in (("a", "a"), ("b", "b"), ("a", "b")):
        M = mp.matrix(Np, Np)
        rho2 = prod(R[c], R[d])
        for i in range(Np):
            for j in range(i, Np):
                M[i, j] = M[j, i] = RL(prod(chi[i], chi[j]), rho2, 0)
        R0pp[(c, d)] = Cp.T * M * Cp
    T1 = {}
    for (c, d) in (("a", "a"), ("b", "b"), ("a", "b")):
        M = mp.matrix(Np, Np)
        for i in range(Np):
            ri = prod(chi[i], R[c])
            for j in range(Np):
                M[i, j] = RL(ri, prod(chi[j], R[d]), 1)
        T1[(c, d)] = Cp.T * M * Cp  # T1[(c,d)][m,m'] = R1[P_m R_c; P_m' R_d]
    T1[("b", "a")] = T1[("a", "b")].T
    # A1 block. Index n = (m, c): v0 coefficient c^a_m for c = b, -c^b_m for c = a.
    states = [(m, "b") for m in range(Np)] + [(m, "a") for m in range(Np)]
    other = {"a": "b", "b": "a"}
    v0 = [cc["a"][m] if c == "b" else -cc["b"][m] for (m, c) in states]
    x = [ep[m] - eps[other[c]] for (m, c) in states]

    def W(n1, n2):
        (m, c), (m2, c2) = n1, n2
        key = (c, c2) if (c, c2) in R0pp else (c2, c)
        direct = R0pp[key][m, m2]
        exch = T1[(c2, c)][m, m2]  # R1[P_m R_c'; R_c P_m'] = T1[(c', c)][m, m'] (electron-2 density R_c P_m')
        return direct - exch / 3 - (E1 if (m == m2 and c == c2) else 0)

    # psi1 term. (0,0) part: s-wave reduced Green functions g'_c~ applied to f_m = sqrt3 (P_m' + 2P_m/r).
    # <S_s|f_m> = -sqrt3 <S_s'|P_m> (integration by parts).
    Bsp = mp.matrix(Ns, Np)
    for k, (n, z) in enumerate(bs):
        dk = deriv(basis_fn((n, z)))
        for i, (n2, z2) in enumerate(bp):
            Bsp[k, i] = mp.fsum(c * bl.I(j + n2 + 2, a + z2) for (c, j, a) in dk)
    Sf = -SQ3 * (Cs.T * Bsp * Cp)  # Sf[s, m] = <S_s|f_m>
    # s-basis Slater vectors: R0[S_s R_x; R_y R_z]
    chis = [basis_fn(b) for b in bs]

    def svec(xk, yk, zk):
        v = mp.matrix(Ns, 1)
        rho2 = prod(R[yk], R[zk])
        for k in range(Ns):
            v[k] = RL(prod(chis[k], R[xk]), rho2, 0)
        return Cs.T * v
    sv = {key: svec(*key) for key in (("a", "b", "b"), ("b", "b", "a"), ("a", "a", "b"), ("b", "a", "a"))}
    v1 = []
    for (m, c) in states:
        ct = other[c]  # reduced Green function at eps_ct, excluding phi_ct
        p00 = 0
        for s in range(Ns):
            if abs(es[s] - eps[ct]) < mp.mpf(10) ** -30:
                continue
            gs = Sf[s, m] / (eps[ct] - es[s])
            if c == "b":   # R0[(g f) R_a; R_b R_b] - R0[(g f) R_b; R_b R_a]
                p00 += gs * (sv[("a", "b", "b")][s] - sv[("b", "b", "a")][s])
            else:          # R0[(g f) R_a; R_a R_b] - R0[(g f) R_b; R_a R_a]
                p00 += gs * (sv[("a", "a", "b")][s] - sv[("b", "a", "a")][s])
        p11 = mp.fsum(cc[c][m2] / (E0 - ep[m] - ep[m2]) * (T1[("a", "b")][m, m2] - T1[("b", "a")][m, m2])
                      for m2 in range(Np)) / SQ3
        v1.append(-(p00 + p11) / SQ3)
    # Identity check: <div Phi_{m,b}|psi0> = <f_m|R_a> must equal -sqrt3 c^a_m.
    fa = Cp.T * mp.matrix([mp.fsum(c * bl.I(j + n + 2 - 1, a + z) * (n + 2) - c * z * bl.I(j + n + 2, a + z)
                                   for (c, j, a) in R1S) for (n, z) in bp])
    idchk = max(abs(SQ3 * fa[m] + SQ3 * cc["a"][m]) for m in range(Np))

    def F(t):
        return t * mp.log(2 * t)

    def Fd(t1, t2):
        if abs(t1 - t2) < mp.mpf(10) ** -25 * (abs(t1) + abs(t2)):
            return mp.log(2 * t1) + 1
        return (F(t1) - F(t2)) / (t1 - t2)
    keep = [i for i in range(len(states)) if abs(v0[i]) > mp.mpf(10) ** -40]
    N0 = mp.fsum(v0[i] ** 2 * F(x[i]) for i in keep)
    D0 = mp.fsum(v0[i] ** 2 * x[i] for i in keep)
    p2_0 = mp.fsum(v0[i] ** 2 for i in keep)
    Wm = {(i, j): W(states[i], states[j]) for i in keep for j in keep}
    vert_N = mp.fsum(v0[i] * v0[j] * Fd(x[i], x[j]) * Wm[(i, j)] for i in keep for j in keep)
    vert_D = mp.fsum(v0[i] * v0[j] * Wm[(i, j)] for i in keep for j in keep)
    psi_N = 2 * mp.fsum(v1[i] * F(x[i]) * v0[i] for i in keep)
    psi_D = 2 * mp.fsum(v1[i] * x[i] * v0[i] for i in keep)
    psi_p2 = 2 * mp.fsum(v1[i] * v0[i] for i in keep)
    N1, D1 = psi_N + vert_N, psi_D + vert_D
    l0 = N0 / D0
    l1 = (N1 - l0 * D1) / D0
    res = dict(E1=E1, D0=D0, p2_0=p2_0, N0=N0, l0=l0, D1=D1, psi_D=psi_D, vert_D=vert_D, N1=N1, psi_N=psi_N,
               vert_N=vert_N, l1=l1, p2_1=psi_p2, idchk=idchk, Np=Np, Ns=Ns, secs=time.time() - t0)
    if verbose:
        print(f"\nkmin={kmin} kmax={kmax} sub={sub}: p basis {Np}, s basis {Ns} ({res['secs']:.0f} s)")
        print(f"  E1 = {mp.nstr(E1, 20)} (137/729 = {mp.nstr(mp.mpf(137) / 729, 20)}); identity check {mp.nstr(idchk, 3)}")
        print(f"  D0 = {mp.nstr(D0, 20)} (exact 9/4); <P^2>_0 = {mp.nstr(p2_0, 20)}; l0 = {mp.nstr(l0, 12)}")
        print(f"  D1 = {mp.nstr(D1, 12)} (psi1 part {mp.nstr(psi_D, 12)}, vertex {mp.nstr(vert_D, 12)}); "
              f"2 delta_1 (run 1) = {mp.nstr(2 * DELTA1_RUN1, 12)}; difference {mp.nstr(D1 - 2 * DELTA1_RUN1, 3)}")
        print(f"  N1 = {mp.nstr(N1, 12)} (psi1 part {mp.nstr(psi_N, 12)}, vertex {mp.nstr(vert_N, 12)}); "
              f"d<P^2>/dlambda = {mp.nstr(psi_p2, 12)}")
        print(f"  l1 = {mp.nstr(l1, 12)};  YP10 c_1 = {YP10_C1_3S}; difference {mp.nstr(l1 - YP10_C1_3S, 3)}")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--subs", type=int, nargs="+", default=[1, 2])
    ap.add_argument("--kmin", type=int, default=-5)
    ap.add_argument("--kmax", type=int, default=16)
    ap.add_argument("--range-check", action="store_true", help="also run sub = 3 with k/sub in [-6, 22]")
    args = ap.parse_args()
    print("H2 run 7: l1 of the nonrelativistic Bethe logarithm, 2^3S, pseudo-states (exploratory, D-003)")
    out = [run(args.kmin, args.kmax, s) for s in args.subs]
    if len(out) > 1:
        print("\nsub sequence: l1 =", [mp.nstr(r["l1"], 10) for r in out], "; D1 =", [mp.nstr(r["D1"], 10) for r in out])
        print("last change of l1:", mp.nstr(out[-1]["l1"] - out[-2]["l1"], 3))
    if args.range_check:
        wide = run(-6, 22, 3)
        same = [r for r, s in zip(out, args.subs) if s == 3]
        if same:
            print("range check at sub = 3, [-6, 22] minus [-5, 16]: l1", mp.nstr(wide["l1"] - same[0]["l1"], 3),
                  "; D1", mp.nstr(wide["D1"] - same[0]["D1"], 3))


if __name__ == "__main__":
    main()
