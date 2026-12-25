"""W3c (blind checker), run 53: which integrals the subtracted form of P_L3 for 2³P would need in its odd channels ³Fᵒ
and ³Dᵒ (NOTES.md section 66). An inventory only: no integral is evaluated, no helium number, no rule.

Why the subtracted form (section 66): the direct form's rows carry their basis's error (G3_N - G3) k^2 from k = 1e3 up,
far too much for an integral over k; P_L3 = G3 k + F3 + R(k)/10 with R(k) = [3 <AX|G|AX> - 2 <AY|G|Av>]/N, A = E - H, has
no G3 or F3 left in it (section 27 did this for 2³S). Its T+ sources are

    sigma_n = <F_n|(E - H)|X_f> = E b_n - <H F_n|X_f>,   X_f = T+ Phi_f (he_2p_odd.tplus_source, velocity form),

with H acting on the regular basis function, H(P[t_b] g) = sum_c P[t_c] K_bc g (he_2p_odd.couplings, identity (1) of
derive_odd_channels). As in he_2p_odd.source_matrix (the source is antisymmetric like F_n, so only F_n's first half is
needed, times 2):

    <H F_n|X_f> = 2 sum_{c, c'} Int C_(c, c') (K_{kn, c} phi_n) s_c',

a sum of monomials r1^i r2^j r^k times exp(-(alpha_n + alpha_f) r1 - (beta_n + beta_f) r2), integrated over both electrons.
integrals.IntegralTable (shared, helium/wavefunctions) takes i, j, k >= -1 only. This module adds up the coefficient of
each monomial for each pair (F_n, f), keeps the nonzero ones, and counts those with an index below -1, by pattern. It
uses only he_2p_odd's existing tables (couplings, contractions, tplus_source); nothing is integrated.

Run:  python helium/checks/w3c/he_2p_sub_inventory.py [P_OMEGA [KAPPA ...]]
      (default 2 10: the odd bases of he_2p_t0.t_chan at p_omega 2 with the steep rung 10, against the P state's
      primitives at omega 2, he_2p_channels.p_basis_of)
"""
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_2p_channels as hc  # noqa: E402
import he_2p_odd as odd  # noqa: E402
import he_2p_t0 as t0  # noqa: E402
from pe import mul  # noqa: E402


def _pattern(idx):
    return tuple("ok" if x >= -1 else str(x) for x in idx)


def h_source_terms(channel, basis, p_basis, Z=2, form="vel"):
    """{(n, j, alpha, beta, (i, j, k)): coefficient} of <H F_n|X_f> / 2 before integration, summed over kinds and items;
    only the nonzero coefficients. (n, j): basis and P-state primitive indices."""
    C = odd.contractions(channel)
    out = {}
    srcs = [odd.tplus_source(channel, f, form) for f in p_basis]
    for n, (kn, phi) in enumerate(basis):
        K = odd.couplings(channel, phi, Z)
        bra = {c: mon for (b, c), mon in K.items() if b == kn}
        for j, src in enumerate(srcs):
            acc = defaultdict(lambda: 0)
            for c, bmon in bra.items():
                for c2, items in src.items():
                    w = mul(C[(c, c2)], bmon)
                    for monos, ket in items:
                        key = (phi.alpha + ket.alpha, phi.beta + ket.beta)
                        for idx, v in mul(w, monos).items():
                            acc[(key, idx)] += v
            for (key, idx), v in acc.items():
                if v != 0:
                    out[(n, j, key[0], key[1], idx)] = v
    return out


def inventory(channel, p_omega=2, steep=("10",), Z=2):
    from states import STATE_SETUPS
    sets = STATE_SETUPS["2^3P"]["sets"]
    basis = t0.t_chan(p_omega, sets, steep=steep)[channel]
    p_basis = hc.p_basis_of(p_omega, sets)
    terms = h_source_terms(channel, basis, p_basis, Z)
    pats = Counter(_pattern(k[4]) for k in terms)
    low = Counter(k[4] for k in terms if min(k[4]) < -1)
    steep_low = Counter(_pattern(k[4]) for k in terms if min(k[4]) < -1 and str(basis[k[0]][1].alpha) in steep)
    return dict(n_basis=len(basis), n_p=len(p_basis), n_terms=len(terms), patterns=pats, low=low, steep_low=steep_low)


def main(argv):
    p_omega = int(argv[0]) if argv else 2
    steep = tuple(argv[1:]) if len(argv) > 1 else ("10",)
    for ch in ("Fo", "Do"):
        r = inventory(ch, p_omega, steep)
        print(f"{ch}: {r['n_basis']} basis functions (steep {', '.join(steep)}) against {r['n_p']} P-state primitives "
              f"(omega {p_omega}): {r['n_terms']} nonzero monomials in <H F_n|X_f>")
        for pat, cnt in sorted(r["patterns"].items()):
            print(f"  indices (r1, r2, r) {pat}: {cnt}" + (f" (of them on steep F_n: {r['steep_low'][pat]})"
                                                          if pat in r["steep_low"] else ""))
        lows = sorted(r["low"].items())
        print("  index triples below -1: " + ", ".join(f"{idx}: {cnt}" for idx, cnt in lows[:40])
              + (" ..." if len(lows) > 40 else ""))


if __name__ == "__main__":
    main(sys.argv[1:])
