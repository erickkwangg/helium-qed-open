#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P), run 12 addendum: YPP18's two angular identities for a 3P^o reference state,
checked in SymPy as printed. No number of helium is formed here.

Source: YPP18 = arXiv:1808.00806v3, bethe_rel_v4.tex (SHA-256 of the e-print 970ec38b...14e76d, the file of
NOTES.md section 1, fetched again in run 12).

1. Lines 441-458, vector operators (P_L1, P_L2, the <W G P> term of P_L3). For vectors j and phi,
       j^i phi^k = (1/3) delta^ik j.phi + (1/2) eps_ikl (j x phi)_l + (1/2) Psi_2^ik,
       Psi_2^ik = j^i phi^k + j^k phi^i - (2/3) delta^ik j.phi,
   and P(k) = (1/3) <Psi_0|G_3S|Psi_0> + (1/2) <Psi_1^i|G_3Pe|Psi_1^i> + (1/4) <Psi_2^ik|G_3De|Psi_2^ik>
   with Psi_0 = j.phi, Psi_1 = j x phi. `vector_identity` checks the identity and that the squared norms of
   its three terms are (1/3) Psi_0^2, (1/2) |Psi_1|^2 and (1/4) Psi_2^ik Psi_2^ik: the three parts and
   factors of pfam.py (whose symmetric traceless part is Psi_2/2, hence its factor 1 for the paper's 1/4).

2. Lines 461-486 (label `30`), the symmetric part of P_L3. With X^ijk = (1/2) sum_a (r_a^i p_a^j + r_a^j p_a^i) phi^k,
       X^ijk = T^ijk + eps^ikl T^lj + eps^jkl T^li + delta^ik T^j + delta^jk T^i + delta^ij T'^k,
       T^ijk = the symmetric traceless part of rank 3 (3F^o),
       T^ij  = (1/12) sum_a [eps^jlm (r^i p^l + r^l p^i) phi^m + eps^ilm (r^j p^l + r^l p^j) phi^m]      (3D^o),
       T^i   = (1/20) sum_a [3 (r^i p^l + r^l p^i) phi^l - 2 r^l p^l phi^i]                              (3P^o),
       T'^i  = (1/10) sum_a [4 r^l p^l phi^i - r^i p^l phi^l - r^l p^i phi^l]                             (3P^o).
   `rank3_identity` checks it for a generic tensor X symmetric in its first two indices (18 symbols), with
   T^ijk built as the fully symmetrized X minus its traces. So the <T G T> term of E_L3 of 2^3P needs
   intermediate states of the symmetries 3P^o, 3D^o and 3F^o (the paper's lines 487-496 give their factors,
   (3 k^2/2) times 4/3, 6/5, 1/5; `rank3_norms`, added later in the same run, checks them. This sentence
   first said that the factors are not checked here). The paper's appendix (lines
   1124-1160) writes the 3D^o functions as (n^i r1^j + n^j r1^i) F with n = r1 x r2, and the 3F^o
   functions with the rank-3 traceless tensors of (r1, r1, r1) and (r1, r1, r2).

    python helium/w3/el3_p_identity.py
"""
import itertools

import sympy as sp


def vector_identity():
    """Residuals of identity 1 (9 entries) and of the three norm statements. All must be 0."""
    j = sp.Matrix(sp.symbols("j1:4", real=True))
    f = sp.Matrix(sp.symbols("f1:4", real=True))
    dot, cross = j.dot(f), j.cross(f)
    psi2 = j * f.T + f * j.T - sp.Rational(2, 3) * sp.eye(3) * dot
    parts = [sp.eye(3) * dot / 3,
             sp.Matrix(3, 3, lambda i, k: sum(sp.LeviCivita(i, k, n) * cross[n] for n in range(3)) / 2),
             psi2 / 2]
    out = list(sp.expand(j * f.T - sum(parts, sp.zeros(3, 3))))
    sq = [sum(sp.expand(p[i, k] ** 2) for i in range(3) for k in range(3)) for p in parts]
    out += [sp.expand(sq[0] - dot**2 / 3), sp.expand(sq[1] - cross.dot(cross) / 2),
            sp.expand(sq[2] - sum(psi2[i, k] ** 2 for i in range(3) for k in range(3)) / 4)]
    # the three parts are orthogonal, so the norms add up to |j|^2 |phi|^2
    out.append(sp.expand(sum(sq) - j.dot(j) * f.dot(f)))
    return out


def rank3_identity():
    """Residuals of identity 2 for a generic X^ijk symmetric in (i, j): 27 entries, each must be 0. Also
    returned: the residuals of 'T^ijk is symmetric and traceless' and 'T^ij is symmetric and traceless'."""
    R = range(3)
    sym = {}
    for i, jj, k in itertools.product(R, R, R):
        a, b = sorted((i, jj))
        sym[(i, jj, k)] = sp.Symbol(f"X{a}{b}{k}", real=True)
    X = lambda i, jj, k: sym[(i, jj, k)]                                       # noqa: E731
    eps = sp.LeviCivita
    d = sp.KroneckerDelta
    # (r^i p^l + r^l p^i) phi^m summed over a is 2 X^ilm
    T2 = {(i, jj): sp.Rational(1, 12) * sum(eps(jj, l, m) * 2 * X(i, l, m) + eps(i, l, m) * 2 * X(jj, l, m)
                                            for l in R for m in R) for i in R for jj in R}
    T1 = {i: sp.Rational(1, 20) * (3 * sum(2 * X(i, l, l) for l in R) - 2 * sum(X(l, l, i) for l in R)) for i in R}
    T1p = {i: sp.Rational(1, 10) * (4 * sum(X(l, l, i) for l in R) - 2 * sum(X(i, l, l) for l in R)) for i in R}
    S = {(i, jj, k): (X(i, jj, k) + X(i, k, jj) + X(jj, k, i)) / 3 for i, jj, k in itertools.product(R, R, R)}
    V = {k: sum(S[(l, l, k)] for l in R) for k in R}
    T3 = {(i, jj, k): S[(i, jj, k)] - (d(i, jj) * V[k] + d(i, k) * V[jj] + d(jj, k) * V[i]) / 5
          for i, jj, k in itertools.product(R, R, R)}
    resid = []
    for i, jj, k in itertools.product(R, R, R):
        rhs = (T3[(i, jj, k)] + sum(eps(i, k, l) * T2[(l, jj)] + eps(jj, k, l) * T2[(l, i)] for l in R)
               + d(i, k) * T1[jj] + d(jj, k) * T1[i] + d(i, jj) * T1p[k])
        resid.append(sp.expand(X(i, jj, k) - rhs))
    props = [sp.expand(sum(T3[(l, l, k)] for l in R)) for k in R]
    props += [sp.expand(T3[(0, 1, 2)] - T3[(2, 0, 1)]), sp.expand(T3[(0, 0, 1)] - T3[(0, 1, 0)])]
    props += [sp.expand(sum(T2[(l, l)] for l in R))] + [sp.expand(T2[(i, jj)] - T2[(jj, i)]) for i in R for jj in R]
    return resid, props


def rank3_norms():
    """The factors of the three parts (added after the first addendum of run 12). For a generic X^ijk that is
    symmetric and TRACELESS in (i, j) (the operator of P_L3 is the traceless part of sum_a p_a^i r_a^j), with
    T^i, T^ij, T^ijk of identity 2 built from it:
        sum_ijk (X^ijk)^2 = (20/3) sum_i (T^i)^2 + 6 sum_ij (T^ij)^2 + sum_ijk (T^ijk)^2 .
    Times the 3 k^2/10 of P_L3 = (k^2/10) [3 <T G T> - ...] this is (3 k^2/2) times 4/3, 6/5, 1/5: the paper's
    factors of the 3P^o, 3D^o and 3F^o parts (lines 493-495), if its <T|G|T> are summed over all Cartesian
    indices and its reference state is normalized as sum_k <phi^k|phi^k> = 1. Returns the residual of the
    displayed equation, the residual of T'^k = -(2/3) T^k (which holds for a traceless X), and the three
    factors found."""
    R = range(3)
    base = {}
    for i, jj, k in itertools.product(R, R, R):
        a, b = sorted((i, jj))
        base[(i, jj, k)] = sp.Symbol(f"X{a}{b}{k}", real=True)
    trace = {k: sum(base[(l, l, k)] for l in R) for k in R}
    d = sp.KroneckerDelta
    eps = sp.LeviCivita
    X = {key: base[key] - d(key[0], key[1]) * trace[key[2]] / 3 for key in base}        # traceless in (i, j)
    T2 = {(i, jj): sp.Rational(1, 6) * sum(eps(jj, l, m) * X[(i, l, m)] + eps(i, l, m) * X[(jj, l, m)]
                                           for l in R for m in R) for i in R for jj in R}
    T1 = {i: sp.Rational(1, 10) * (3 * sum(X[(i, l, l)] for l in R) - sum(X[(l, l, i)] for l in R)) for i in R}
    T1p = {i: sp.Rational(1, 10) * (4 * sum(X[(l, l, i)] for l in R) - 2 * sum(X[(i, l, l)] for l in R)) for i in R}
    S = {(i, jj, k): (X[(i, jj, k)] + X[(i, k, jj)] + X[(jj, k, i)]) / 3 for i, jj, k in itertools.product(R, R, R)}
    V = {k: sum(S[(l, l, k)] for l in R) for k in R}
    T3 = {(i, jj, k): S[(i, jj, k)] - (d(i, jj) * V[k] + d(i, k) * V[jj] + d(jj, k) * V[i]) / 5
          for i, jj, k in itertools.product(R, R, R)}
    n0 = sp.expand(sum(v**2 for v in X.values()))
    n1 = sp.expand(sum(v**2 for v in T1.values()))
    n2 = sp.expand(sum(v**2 for v in T2.values()))
    n3 = sp.expand(sum(v**2 for v in T3.values()))
    c1, c2, c3 = sp.Rational(20, 3), sp.Integer(6), sp.Integer(1)
    resid = sp.expand(n0 - c1 * n1 - c2 * n2 - c3 * n3)
    prime = [sp.expand(T1p[i] + sp.Rational(2, 3) * T1[i]) for i in R]
    factors = [sp.Rational(3, 10) * c / sp.Rational(3, 2) for c in (c1, c2, c3)]
    return resid, prime, factors


if __name__ == "__main__":
    print("identity 1 (vector operators), residuals:", set(vector_identity()))
    r, p = rank3_identity()
    print("identity 2 (label 30), residuals of the 27 entries:", set(r))
    print("T^ijk and T^ij symmetric and traceless, residuals:", set(p))
    resid, prime, factors = rank3_norms()
    print("norms of the three parts of a traceless X: residual", resid, "; T' + (2/3) T:", set(prime),
          "; factors of (3 k^2/2):", factors)
