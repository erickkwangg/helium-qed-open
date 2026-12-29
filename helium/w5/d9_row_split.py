#!/usr/bin/env python3
"""W5 stage D9, part 2b (derived, exact): how the traced spin sums split into the rows of PYP21's Tables 2-3.

    python helium/w5/d9_row_split.py      (writes d9_row_split.json and d9_row_split_output.txt here)

Part 1 (d9_spin_traces.py) gave, for a triplet centroid,
    E_sec^spin = (1/pi) { f_B <Q'_B^j G' Q_B^j> + f_C <Q'_C^j G' Q_C^j> + f_D <Q'_D^{jk} G' Q_D^{jk}> },
    f_B = 2/3, f_C = 1/3, f_D = 1/3,
summed over the Cartesian indices of the operators and, for 2^3P, over the components of the state,
normalized as sum_i <P^i|P^i> = 1.  Each row of Tables 2-3 is one intermediate multiplet with its own
Cartesian contraction (the row's label, PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex lines 478-590).
This script derives the factor c_X such that, multiplet by multiplet,

    f_term x (traced sum restricted to multiplet X) = c_X x (the row's contraction, without its prefactor),

with the components of each multiplet normalized as the caption of Table 3 says
(<P^i|P^i> = <D^{ij}|D^{ij}> = <F^{ijk}|F^{ijk}> = 1, summed over the indices).  The printed prefactors
are NOT used here; they are compared afterwards (compare_d9b.py), after this script is pushed.

Model (exact, Wigner-Eckart in Cartesian form).  A multiplet of orbital angular momentum L is realized
as symmetric traceless rank-L tensors; its components are |X^I> = N_L P_L e_I with P_L the projector
onto symmetric traceless tensors and N_L^2 = 1/(2L + 1), which gives the normalization above.  The Gram
matrix is N_L^2 P_L, so the projector onto the multiplet is sum |X^I> (2L + 1) P_L[I, I'] <X^I'|.  The
matrix element of a rank-r (symmetric traceless) Cartesian operator between the reference multiplet
(L = 0 or 1) and multiplet X is lambda tau[I, J, i], with tau the rotation-invariant tensor with those
symmetries; the script checks that tau is unique up to a factor (so c_X does not depend on the choice)
and that it is not zero.  Both the traced sum and the row are bilinear, conj(lambda') lambda, so their
ratio does not depend on the reduced amplitudes; the row is used in its Hermitian form conj(a') a (the
explicit factors i in some labels have modulus 1).
"""

import itertools
import json
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
R3 = range(3)


def idx(n):
    return list(itertools.product(R3, repeat=n))


def sym_traceless_projector(L):
    """Orthogonal projector (dict of dicts over index tuples) onto symmetric traceless rank-L tensors."""
    I = idx(L)
    if L == 0:
        return {(): {(): sp.Integer(1)}}
    pos = {t: k for k, t in enumerate(I)}
    n = len(I)
    rows = []
    # symmetric: T[t] - T[perm(t)] = 0
    for t in I:
        for perm in itertools.permutations(range(L)):
            u = tuple(t[p] for p in perm)
            if u != t:
                r = [0] * n
                r[pos[t]] += 1
                r[pos[u]] -= 1
                rows.append(r)
    # traceless in the first two indices (enough for symmetric tensors)
    if L >= 2:
        for rest in idx(L - 2):
            r = [0] * n
            for a in R3:
                r[pos[(a, a) + rest]] += 1
            rows.append(r)
    A = sp.Matrix(rows) if rows else sp.zeros(1, n)
    B = sp.Matrix.hstack(*A.nullspace())
    assert B.shape[1] == 2 * L + 1, (L, B.shape)
    P = B * (B.T * B).inv() * B.T
    return {t: {u: P[pos[t], pos[u]] for u in I} for t in I}


def eps(a, b, c):
    return sp.LeviCivita(a, b, c)


def pairings(items):
    if not items:
        yield []
        return
    a = items[0]
    for k in range(1, len(items)):
        rest = items[1:k] + items[k + 1:]
        for p in pairings(rest):
            yield [(a, items[k])] + p


def invariant_seeds(n):
    """All products of deltas (n even) or one epsilon times deltas (n odd) on n index slots."""
    slots = list(range(n))
    seeds = []
    if n % 2 == 0:
        for p in pairings(slots):
            seeds.append(("delta", p))
    else:
        for trip in itertools.combinations(slots, 3):
            rest = [s for s in slots if s not in trip]
            for p in pairings(rest):
                seeds.append(("eps", trip, p))
    out = []
    for s in seeds:
        T = {}
        for t in idx(n):
            if s[0] == "delta":
                v = 1 if all(t[a] == t[b] for a, b in s[1]) else 0
            else:
                v = eps(*(t[k] for k in s[1])) if all(t[a] == t[b] for a, b in s[2]) else 0
            if v:
                T[t] = sp.Integer(v)
        out.append(T)
    return out


def project(T, blocks):
    """Apply symmetric-traceless projectors block by block; blocks = list of (length, projector or None)."""
    out = T
    start = 0
    for length, P in blocks:
        if P is not None and length > 0:
            new = {}
            for t, v in out.items():
                head, mid, tail = t[:start], t[start:start + length], t[start + length:]
                for u, w in P[mid].items():
                    if w != 0:
                        key = head + u + tail
                        new[key] = new.get(key, 0) + w * v
            out = {k: sp.nsimplify(v) for k, v in new.items() if v != 0}
        start += length
    return out


def unique_invariant(Lx, r, Lref):
    """The invariant tensor tau[I (Lx), J (r), i (Lref)], checked unique up to a factor."""
    n = Lx + r + Lref
    blocks = [(Lx, PROJ[Lx]), (r, PROJ[r]), (Lref, None)]
    cands = [project(T, blocks) for T in invariant_seeds(n)]
    keys = idx(n)
    M = sp.Matrix([[c.get(k, 0) for k in keys] for c in cands])
    rank = M.rank()
    assert rank == 1, f"invariant not unique (rank {rank}) for L_X={Lx}, r={r}, L_ref={Lref}"
    tau = next(c for c in cands if c)
    return tau, len(cands)


PROJ = {L: sym_traceless_projector(L) for L in range(4)}

# Rows: (state, label, term, L_X, operator rank r, contraction C[I, J, i] as a function of the indices)
#   2^3S rows (Table 2): reference L = 0;  2^3P rows (Table 3): reference L = 1.
ROWS = [
    ("2^3S", "3P^e (Q_B)", "B", 1, 1, 0, lambda I, J, i: 1 if I == J else 0),          # <nP^j|Q^j|S>
    ("2^3S", "1P^e (Q_C)", "C", 1, 1, 0, lambda I, J, i: 1 if I == J else 0),
    ("2^3S", "3D^e (Q_D)", "D", 2, 2, 0, lambda I, J, i: 1 if I == J else 0),          # <nD^{ij}|Q^{ij}|S>
    ("2^3P", "3P^o (Q_B)", "B", 1, 1, 1, lambda I, J, i: sp.I * eps(I[0], J[0], i[0])),  # <nP^l|i eps^{lmn} Q^m|P^n>
    ("2^3P", "3D^o (Q_B)", "B", 2, 1, 1, lambda I, J, i: 1 if (J[0] == I[0] and i[0] == I[1]) else 0),  # <nD^{lm}|Q^l|P^m>
    ("2^3P", "1P^o (Q_C)", "C", 1, 1, 1, lambda I, J, i: sp.I * eps(I[0], J[0], i[0])),
    ("2^3P", "1D^o (Q_C)", "C", 2, 1, 1, lambda I, J, i: 1 if (J[0] == I[0] and i[0] == I[1]) else 0),
    ("2^3P", "3P^o (Q_D)", "D", 1, 2, 1, lambda I, J, i: 1 if (J == (I[0], i[0])) else 0),  # <nP^i|Q^{ik}|P^k>
    ("2^3P", "3D^o (Q_D)", "D", 2, 2, 1,                                                   # <nD^{ij}|i eps^{ikl} Q^{jk}|P^l>
     lambda I, J, i: sp.I * eps(I[0], J[1], i[0]) if J[0] == I[1] else 0),
    ("2^3P", "3F^o (Q_D)", "D", 3, 2, 1, lambda I, J, i: 1 if (J == (I[0], I[1]) and i[0] == I[2]) else 0),  # <nF^{ijk}|Q^{ij}|P^k>
]
F_TERM = {"B": sp.Rational(2, 3), "C": sp.Rational(1, 3), "D": sp.Rational(1, 3)}


def row_ratio(Lx, r, Lref, C):
    tau, nseeds = unique_invariant(Lx, r, Lref)
    traced = (2 * Lx + 1) * sum(v * sp.conjugate(v) for v in tau.values())
    a = sum(C(t[:Lx], t[Lx:Lx + r], t[Lx + r:]) * v for t, v in tau.items())
    row = sp.expand(a * sp.conjugate(a))
    return sp.nsimplify(row / traced), nseeds


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    out("W5 stage D9, part 2b: the split of the traced spin sums into the rows of Tables 2-3 (derived, exact)")
    out("Each row's contraction is taken from its label; its printed prefactor is not used.")
    out("ratio = (row's contraction) / (traced sum restricted to the row's multiplet); derived prefactor")
    out("c_X = f_term / ratio, in units of 1/pi (f_B = 2/3, f_C = 1/3, f_D = 1/3 from part 1).")
    out("")
    res = {"rows": []}
    for state, label, term, Lx, r, Lref, C in ROWS:
        ratio, nseeds = row_ratio(Lx, r, Lref, C)
        assert ratio != 0
        c = F_TERM[term] / ratio
        note = " (labelled Q_D x Q_D, so it enters twice: Q'_D = 2 Q_D)" if term == "D" else ""
        out(f"   {state} {label:<12} invariant unique among {nseeds:>3} seeds; ratio {str(ratio):>5};"
            f" derived prefactor {c}/pi{note}")
        res["rows"].append({"state": state, "row": label, "term": term, "ratio": str(ratio),
                            "derived_prefactor_over_1_over_pi": str(c)})
    # check: the rows of one term exhaust the traced sum (no other multiplet is reachable)
    out("")
    out("Completeness: the multiplets L_X <= 3 that each operator can reach from the reference state by")
    out("rotations (the others have no invariant tensor):")
    for Lref, r in ((0, 1), (0, 2), (1, 1), (1, 2)):
        reach = []
        for Lx in range(0, 4):
            n = Lx + r + Lref
            blocks = [(Lx, PROJ[Lx]), (r, PROJ[r]), (Lref, None)]
            cands = [project(T, blocks) for T in invariant_seeds(n)]
            keys = idx(n)
            M = sp.Matrix([[c.get(k, 0) for k in keys] for c in cands])
            if M.rank() > 0:
                reach.append(Lx)
        out(f"   reference L = {Lref}, operator rank {r}: L_X in {reach}")
        res.setdefault("reachable", {})[f"Lref={Lref},r={r}"] = reach
    out("   For 2^3P and Q_B, Q_C (rank 1), L_X = 0 is allowed by rotations but not by parity (a reading, not")
    out("   computed): Q_B, Q_C are even, 2^3P is odd, and a two-electron state with L = 0 has l1 = l2, so")
    out("   even parity. So the two rows per term in Table 3 are all the multiplets there are.")
    out(f"runtime {time.time() - t0:.1f} s")
    (HERE / "d9_row_split.json").write_text(json.dumps(res, indent=2) + "\n")
    (HERE / "d9_row_split_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
