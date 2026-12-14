"""N2, step 3: the cross part (electron 1's current x electron 2's current) of l1, the 1/Z coefficient of the
nonrelativistic Bethe logarithm of 2^3S. A test of the group assignment at alpha^5 (NOTES.md section 3, item 2).

Exploratory (DEVIATIONS.md D-007). ESTIMATES (finite pseudo-state bases; u from the basis sequence, as in H2 run 7).

Split. With v1 = grad1 psi, v2 = grad2 psi, psi spatially antisymmetric (triplet) and P the exchange of the electrons,
P v1 = -v2 and F(H - E) commutes with P. So, for v = v1 + v2 = (grad1 + grad2) psi and w = (grad1 - grad2) psi,
   N = <v|F|v>,   N_direct = <v1|F|v1> + <v2|F|v2> = (<v|F|v> + <w|F|w>)/2,
   N_cross  = <v1|F|v2> + <v2|F|v1> = (<v|F|v> - <w|F|w>)/2,
with w spatially symmetric. The same split of D = <v|(H - E)|v> gives D_cross = 2 <v1|(H - E)|v2> = 4 pi <delta(r12)>
(integration by parts; V = -Z/r1 - Z/r2 + lambda/r12), which is 0 for a triplet at every order in lambda = 1/Z. So
<w|(H - E)|w> = <v|(H - E)|v> order by order: a built-in check of the symmetric-space code. The algebra of the split
is checked in check_split() on random matrices.

Code. H2 run 7's bethe_log_1z.run (helium/derivation/c1-coefficient/, tested: l1 = 0.027 758 3 against YP10's
0.027 759 43 from fits) works in the antisymmetrised basis Phi_{m,c} = A[P_m Y_1 (x) phi_c]. For w the basis is
S[P_m Y_1 (x) phi_c] (same orthonormality, same zeroth-order energies, same v0 coefficients, since
w0 = S[grad phi_a (x) phi_b] - S[grad phi_b (x) phi_a] as v0 = A[...] - A[...]). Two signs change (sigma = +1 for w):
  - the e-e matrix element: direct - exchange/3 -> direct + exchange/3;
  - the first-order vector: (grad1 - grad2).S[P (x) phi_c] = A[div P (x) phi_c] - A[P . grad phi_c], so the (1,1) part
    of <div Phi|psi1> changes sign, the (0,0) part does not.
Everything else is run 7's code, called with the same basis parameters. l1_cross = N1_cross / D0 (N0_cross = 0 for
1s2s: printed). Run: python helium/derivation/n2/n2_bethe_cross.py [--subs 1 2]   (about a minute per basis)
"""

import argparse
import pathlib
import sys
import time

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "c1-coefficient"))
import bethe_log_1z as b1z  # noqa: E402
import bethe_log_ps as bl  # noqa: E402

mp.mp.dps = 50
SQ3 = b1z.SQ3
HALF = b1z.HALF


def check_split(n=7, seed=1):
    """Random-matrix check of the split: F symmetric and commuting with an involution P, v2 = -P v1."""
    rng = mp.mpf
    import random
    random.seed(seed)
    # P = permutation matrix swapping basis halves (an involution); F = P-symmetric random symmetric matrix
    N = 2 * n
    P = mp.matrix(N, N)
    for i in range(n):
        P[i, n + i] = P[n + i, i] = 1
    M = mp.matrix(N, N)
    for i in range(N):
        for j in range(i, N):
            M[i, j] = M[j, i] = rng(random.uniform(-1, 1))
    F = M + P * M * P
    v1 = mp.matrix([rng(random.uniform(-1, 1)) for _ in range(N)])
    v2 = -(P * v1)
    v, w = v1 + v2, v1 - v2
    q = lambda a, b: (a.T * F * b)[0]
    cross = q(v1, v2) + q(v2, v1)
    direct = q(v1, v1) + q(v2, v2)
    return max(abs(cross - (q(v, v) - q(w, w)) / 2), abs(direct - (q(v, v) + q(w, w)) / 2))


def run(kmin, kmax, sub):
    """N0, D0, N1, D1 for v (sigma = -1) and w (sigma = +1), sharing all integrals. Mirrors bethe_log_1z.run."""
    t0 = time.time()
    RL, prod, deriv, basis_fn = b1z.RL, b1z.prod, b1z.deriv, b1z.basis_fn
    R1S, R2S = b1z.R1S, b1z.R2S
    eps = {"a": -HALF, "b": -HALF / 4}
    R = {"a": R1S, "b": R2S}
    E0 = eps["a"] + eps["b"]
    E1 = RL(prod(R1S, R1S), prod(R2S, R2S), 0) - RL(prod(R1S, R2S), prod(R2S, R1S), 0)
    bp = bl.channel_basis(1, kmin, kmax, sub)
    bs = bl.channel_basis(0, kmin, kmax, sub)
    ep, Cp = bl.pseudo_states(bp, 1)
    es, Cs = bl.pseudo_states(bs, 0)
    Np, Ns = len(bp), len(bs)
    Rd = {c: deriv(R[c]) for c in "ab"}
    ovd = {c: mp.matrix(bl.overlaps(bp, Rd[c])) for c in "ab"}
    cc = {c: Cp.T * ovd[c] for c in "ab"}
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
        T1[(c, d)] = Cp.T * M * Cp
    T1[("b", "a")] = T1[("a", "b")].T
    states = [(m, "b") for m in range(Np)] + [(m, "a") for m in range(Np)]
    other = {"a": "b", "b": "a"}
    v0 = [cc["a"][m] if c == "b" else -cc["b"][m] for (m, c) in states]
    x = [ep[m] - eps[other[c]] for (m, c) in states]

    def W(n1, n2, sigma):
        (m, c), (m2, c2) = n1, n2
        key = (c, c2) if (c, c2) in R0pp else (c2, c)
        direct = R0pp[key][m, m2]
        exch = T1[(c2, c)][m, m2]
        return direct + sigma * exch / 3 - (E1 if (m == m2 and c == c2) else 0)

    Bsp = mp.matrix(Ns, Np)
    for k, (n, z) in enumerate(bs):
        dk = deriv(basis_fn((n, z)))
        for i, (n2, z2) in enumerate(bp):
            Bsp[k, i] = mp.fsum(c * bl.I(j + n2 + 2, a + z2) for (c, j, a) in dk)
    Sf = -SQ3 * (Cs.T * Bsp * Cp)
    chis = [basis_fn(b) for b in bs]

    def svec(xk, yk, zk):
        v = mp.matrix(Ns, 1)
        rho2 = prod(R[yk], R[zk])
        for k in range(Ns):
            v[k] = RL(prod(chis[k], R[xk]), rho2, 0)
        return Cs.T * v
    sv = {key: svec(*key) for key in (("a", "b", "b"), ("b", "b", "a"), ("a", "a", "b"), ("b", "a", "a"))}
    p00s, p11s = [], []
    for (m, c) in states:
        ct = other[c]
        p00 = 0
        for s in range(Ns):
            if abs(es[s] - eps[ct]) < mp.mpf(10) ** -30:
                continue
            gs = Sf[s, m] / (eps[ct] - es[s])
            if c == "b":
                p00 += gs * (sv[("a", "b", "b")][s] - sv[("b", "b", "a")][s])
            else:
                p00 += gs * (sv[("a", "a", "b")][s] - sv[("b", "a", "a")][s])
        p11 = mp.fsum(cc[c][m2] / (E0 - ep[m] - ep[m2]) * (T1[("a", "b")][m, m2] - T1[("b", "a")][m, m2])
                      for m2 in range(Np)) / SQ3
        p00s.append(p00)
        p11s.append(p11)

    def F(t):
        return t * mp.log(2 * t)

    def Fd(t1, t2):
        if abs(t1 - t2) < mp.mpf(10) ** -25 * (abs(t1) + abs(t2)):
            return mp.log(2 * t1) + 1
        return (F(t1) - F(t2)) / (t1 - t2)
    keep = [i for i in range(len(states)) if abs(v0[i]) > mp.mpf(10) ** -40]
    out = {}
    for sigma, name in ((-1, "v"), (+1, "w")):
        v1 = [-(p00s[i] - sigma * p11s[i]) / SQ3 for i in range(len(states))]  # sigma = -1: run 7's -(p00 + p11)
        N0 = mp.fsum(v0[i] ** 2 * F(x[i]) for i in keep)
        D0 = mp.fsum(v0[i] ** 2 * x[i] for i in keep)
        Wm = {(i, j): W(states[i], states[j], sigma) for i in keep for j in keep}
        vert_N = mp.fsum(v0[i] * v0[j] * Fd(x[i], x[j]) * Wm[(i, j)] for i in keep for j in keep)
        vert_D = mp.fsum(v0[i] * v0[j] * Wm[(i, j)] for i in keep for j in keep)
        psi_N = 2 * mp.fsum(v1[i] * F(x[i]) * v0[i] for i in keep)
        psi_D = 2 * mp.fsum(v1[i] * x[i] * v0[i] for i in keep)
        out[name] = dict(N0=N0, D0=D0, N1=psi_N + vert_N, D1=psi_D + vert_D, psi_N=psi_N, vert_N=vert_N,
                         psi_D=psi_D, vert_D=vert_D)
    v, w = out["v"], out["w"]
    l0 = v["N0"] / v["D0"]
    l1 = (v["N1"] - l0 * v["D1"]) / v["D0"]
    res = dict(Np=Np, Ns=Ns, E1=E1, l0=l0, l1=l1, D0=v["D0"],
               N0_cross=(v["N0"] - w["N0"]) / 2, D1_cross=(v["D1"] - w["D1"]) / 2,
               N1_cross=(v["N1"] - w["N1"]) / 2, N1_dir=(v["N1"] + w["N1"]) / 2,
               psiN_cross=(v["psi_N"] - w["psi_N"]) / 2, vertN_cross=(v["vert_N"] - w["vert_N"]) / 2,
               secs=time.time() - t0)
    res["l1_cross"] = res["N1_cross"] / v["D0"]
    res["l1_direct"] = l1 - res["l1_cross"]
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--subs", type=int, nargs="+", default=[1, 2])
    ap.add_argument("--kmin", type=int, default=-5)
    ap.add_argument("--kmax", type=int, default=16)
    args = ap.parse_args()
    print("N2 step 3: cross part of l1 (nonrelativistic Bethe log, 2^3S); exploratory (D-007); ESTIMATES")
    print(f"split identity on random matrices (direct and cross): max error {mp.nstr(check_split(), 3)}")
    rows = []
    for sub in args.subs:
        r = run(args.kmin, args.kmax, sub)
        rows.append(r)
        print(f"\nkmin={args.kmin} kmax={args.kmax} sub={sub}: p basis {r['Np']}, s basis {r['Ns']} ({r['secs']:.0f} s)")
        print(f"  l0 = {mp.nstr(r['l0'], 12)}; l1 = {mp.nstr(r['l1'], 12)} (run 7's total; YP10 fit 0.02775943)")
        print(f"  checks: N0_cross = {mp.nstr(r['N0_cross'], 3)} (1s2s: 0); D1_cross = {mp.nstr(r['D1_cross'], 3)}"
              " (4 pi <delta(r12)> = 0 for a triplet)")
        print(f"  N1_cross = {mp.nstr(r['N1_cross'], 12)} (psi1 part {mp.nstr(r['psiN_cross'], 10)}, vertex"
              f" {mp.nstr(r['vertN_cross'], 10)})")
        print(f"  l1_cross = {mp.nstr(r['l1_cross'], 12)};  l1_direct = {mp.nstr(r['l1_direct'], 12)}")
        print(f"  RESULT sub {sub} l1 {mp.nstr(r['l1'], 15)} l1_cross {mp.nstr(r['l1_cross'], 15)}"
              f" D1_cross {mp.nstr(r['D1_cross'], 3)}")
    if len(rows) > 1:
        d = rows[-1]["l1_cross"] - rows[-2]["l1_cross"]
        print(f"\nlast change of l1_cross with the basis: {mp.nstr(d, 3)}; u (estimate) = 2 x |change| ="
              f" {mp.nstr(2 * abs(d), 3)}")
        sens = 4 / (3 * mp.pi) * mp.mpf(9) / 8
        print(f"shift of a50(N) if l1_cross moves from SE to N: -(4/(3 pi)) delta_0 l1_cross ="
              f" {mp.nstr(-sens * rows[-1]['l1_cross'], 6)} (H1's 2^3S D5(N) = +0.0001, U = 0.002)")


if __name__ == "__main__":
    main()
