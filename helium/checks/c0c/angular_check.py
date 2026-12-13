"""Task C0c, side check: are the printed prefactors of the spin-dependent rows of PYP21
Tables 2 and 3 the same as the corresponding parts of the formulas on lines 369-382?

    python helium/checks/c0c/angular_check.py

Method. By rotational symmetry, every matrix element between a Cartesian multiplet of the
reference state and one of the intermediate states is a reduced constant times an isotropic
tensor. With the paper's normalizations (sum_i <P^i|P^i> = 1, sum <D^ij|D^ij> = 1,
sum <F^ijk|F^ijk> = 1, so that the projector on an intermediate multiplet of angular momentum L
is (2L+1) sum |X><X| over its Cartesian components), both a table row and the matching part of
the formula are the same bilinear in the reduced constants times a pure number. The script
computes the ratio row / formula-part for each row with numpy; it is independent of the radial
functions and of the energies. Q'_B and Q_B have the same tensor structure (and Q'_C, Q_C), and
Q'_D = 2 Q_D (line 353).

Rows whose label is a product <..|..|n><n|..|..> are taken as printed, including the factors i;
rows printed as a square, <..>^2, are taken as |<..>|^2.
"""
from __future__ import annotations

import itertools

import numpy as np

d = np.eye(3)
eps = np.zeros((3, 3, 3))
for a, b, c in itertools.permutations(range(3)):
    eps[a, b, c] = np.linalg.det(np.eye(3)[[a, b, c]])

# symmetric traceless projector, rank 2: Pi2[a,b,c,e]
Pi2 = (np.einsum("ac,be->abce", d, d) + np.einsum("ae,bc->abce", d, d)) / 2 - np.einsum("ab,ce->abce", d, d) / 3


def pi3() -> np.ndarray:
    """Projector onto symmetric traceless rank-3 tensors, as a (3,3,3,3,3,3) array."""
    n = 27
    S = np.zeros((n, n))
    for idx in itertools.product(range(3), repeat=3):
        i = np.ravel_multi_index(idx, (3, 3, 3))
        for p in itertools.permutations(idx):
            S[np.ravel_multi_index(p, (3, 3, 3)), i] += 1 / 6
    # basis of symmetric tensors, then impose tracelessness
    w, v = np.linalg.eigh(S)
    sym = v[:, w > 0.5]
    tr = np.zeros((3, n))
    for c in range(3):
        for a in range(3):
            tr[c, np.ravel_multi_index((a, a, c), (3, 3, 3))] = 1
    A = tr @ sym
    _, s, vt = np.linalg.svd(A)
    null = vt[len(s[s > 1e-12]):].T
    B = sym @ null
    B, _ = np.linalg.qr(B)
    assert B.shape[1] == 7
    return (B @ B.T).reshape((3,) * 6)


Pi3 = pi3()

# Isotropic matrix-element tensors M[out..., op..., ref...] (reduced constant set to 1).
# 2^3S (reference scalar):
M_S_vec_P = d.copy()                          # <nP^k|V^j|S> ~ delta_kj
M_S_ten_D = Pi2.copy()                        # <nD^ab|T^jk|S> ~ Pi2[ab,jk]
# 2^3P (reference P^i):
M_P_vec_P = eps.copy()                        # <nP^k|V^j|P^i> ~ eps[k,j,i]
M_P_vec_D = Pi2.copy()                        # <nD^ab|V^j|P^i> ~ Pi2[ab,ji]
M_P_ten_P = np.einsum("jkal->ajkl", Pi2)      # <nP^a|T^jk|P^l> ~ Pi2[jk,al]
_t = (np.einsum("alj,bk->abjkl", eps, d) + np.einsum("blj,ak->abjkl", eps, d)
      + np.einsum("alk,bj->abjkl", eps, d) + np.einsum("blk,aj->abjkl", eps, d)) / 4
M_P_ten_D = np.einsum("abcd,cdjkl->abjkl", Pi2, np.einsum("jkmn,abmnl->abjkl", Pi2, _t))
M_P_ten_F = Pi3.copy()                        # <nF^abc|T^jk|P^l> ~ Pi3[abc,jkl]


def formula_part(M: np.ndarray, L: int, pref: float) -> float:
    """pref * (2L+1) * sum over all components of <ref|O|n..><n..|O|ref> (real tensors)."""
    return pref * (2 * L + 1) * float(np.sum(M * M))


def rows() -> list[tuple[str, float]]:
    out = []
    pi = np.pi
    # ---- 2^3S, formula lines 369-374: (1/pi){(2/3)<Q'_B Q_B> + (1/3)<Q'_C Q_C> + (1/3)<Q'_D Q_D>}
    s1 = np.einsum("ii->", M_S_vec_P)        # sum_i <S|Q'^i|nP^i>  (real)
    r = (2 / (3 * pi)) * s1 * s1
    out.append(("2^3S row B, 3P^e, 2/(3pi) <S|Q'^i_B|nP^i><nP^j|Q^j_B|S>", r / formula_part(M_S_vec_P, 1, 2 / (3 * pi))))
    r = (1 / (3 * pi)) * s1 * s1
    out.append(("2^3S row C, 1P^e, 1/(3pi) <S|Q'^i_C|nP^i><nP^j|Q^j_C|S>", r / formula_part(M_S_vec_P, 1, 1 / (3 * pi))))
    sD = np.einsum("ijij->", M_S_ten_D)
    r = (1 / (3 * pi)) * sD ** 2
    out.append(("2^3S row D, 3D^e, 1/(3pi) <nD^ij|Q^ij_D|S>^2", r / formula_part(M_S_ten_D, 2, 2 / (3 * pi))))
    # ---- 2^3P centroid, formula lines 377-381, same prefactors
    # (c) 1/(3pi) <P^i| i eps_ijk Q'^j |nP^k> <nP^l| i eps_lmn Q^m |P^n>
    sp = np.einsum("ijk,kji->", eps, M_P_vec_P)   # <P^i|Q^j|nP^k> = M[k,j,i]
    s = np.einsum("lmn,lmn->", eps, M_P_vec_P)
    r = (1 / (3 * pi)) * (1j * sp) * (1j * s)
    out.append(("2^3P row B, 3P^o, 1/(3pi) <P|i eps Q'_B|nP><nP|i eps Q_B|P>", (r / formula_part(M_P_vec_P, 1, 2 / (3 * pi))).real))
    # (d) 2/(3pi) <P^i|Q'^j|nD^ij> <nD^lm|Q^l|P^m>
    sp = np.einsum("ijji->", M_P_vec_D)
    s = np.einsum("lmlm->", M_P_vec_D)
    r = (2 / (3 * pi)) * sp * s
    out.append(("2^3P row B, 3D^o, 2/(3pi) <P^i|Q'^j_B|nD^ij><nD^lm|Q^l_B|P^m>", r / formula_part(M_P_vec_D, 2, 2 / (3 * pi))))
    # (e) 1/(6pi), C, intermediate 1P^o, same structure as (c)
    sp = np.einsum("ijk,kji->", eps, M_P_vec_P)
    s = np.einsum("lmn,lmn->", eps, M_P_vec_P)
    r = (1 / (6 * pi)) * (1j * sp) * (1j * s)
    out.append(("2^3P row C, 1P^o, 1/(6pi) <P|i eps Q'_C|nP><nP|i eps Q_C|P>", (r / formula_part(M_P_vec_P, 1, 1 / (3 * pi))).real))
    # (f) 1/(3pi), C, intermediate 1D^o, same structure as (d)
    sp = np.einsum("ijji->", M_P_vec_D)
    s = np.einsum("lmlm->", M_P_vec_D)
    r = (1 / (3 * pi)) * sp * s
    out.append(("2^3P row C, 1D^o, 1/(3pi) <P^i|Q'^j_C|nD^ij><nD^lm|Q^l_C|P^m>", r / formula_part(M_P_vec_D, 2, 1 / (3 * pi))))
    # (g) 1/(5pi) sum' <nP^i|Q^ik_D|P^k>^2 ; formula part uses Q'_D = 2 Q_D
    s = np.einsum("iikk->", M_P_ten_P.reshape(3, 3, 3, 3))  # M[a=i, j=i, k=k, l=k]
    r = (1 / (5 * pi)) * s ** 2
    out.append(("2^3P row D, 3P^o, 1/(5pi) <nP^i|Q^ik_D|P^k>^2", r / formula_part(M_P_ten_P, 1, 2 / (3 * pi))))
    # (h) 2/(9pi) <nD^ij| i eps_ikl Q^jk_D |P^l>^2
    s = np.einsum("ikl,ijjkl->", eps, M_P_ten_D)
    r = (2 / (9 * pi)) * abs(1j * s) ** 2
    out.append(("2^3P row D, 3D^o, 2/(9pi) <nD^ij|i eps_ikl Q^jk_D|P^l>^2", r / formula_part(M_P_ten_D, 2, 2 / (3 * pi))))
    # (i) 1/(3pi) <nF^ijk|Q^ij_D|P^k>^2
    s = np.einsum("ijkijk->", M_P_ten_F)
    r = (1 / (3 * pi)) * s ** 2
    out.append(("2^3P row D, 3F^o, 1/(3pi) <nF^ijk|Q^ij_D|P^k>^2", r / formula_part(M_P_ten_F, 3, 2 / (3 * pi))))
    return out


def main() -> int:
    # sanity: the tensors have the symmetries they should
    assert np.allclose(M_P_ten_D, np.swapaxes(M_P_ten_D, 0, 1)) and np.allclose(np.einsum("aajkl->jkl", M_P_ten_D), 0)
    assert np.allclose(M_P_ten_D, np.swapaxes(M_P_ten_D, 2, 3)) and np.allclose(np.einsum("abjjl->abl", M_P_ten_D), 0)
    assert np.sum(M_P_ten_D ** 2) > 1e-6
    print("Ratio (printed row) / (matching part of PYP21 lines 369-381, with Q'_D = 2 Q_D):")
    for name, ratio in rows():
        print(f"  {name:66s} {ratio:.12f}")
    print("A ratio of 1 means the row, as printed, is that part of the formula; 1/2 means the row is")
    print("half of it (the formula has Q'_D = 2 Q_D where the row squares Q_D).")
    sizes()
    return 0


def sizes() -> None:
    """What is at stake: the B + C rows and all rows, in alpha^7 m and kHz (from c0c_results.json)."""
    import json
    from pathlib import Path
    res = json.loads((Path(__file__).resolve().parent / "c0c_results.json").read_text())
    khz = 0.13615439886 * 1000      # kHz per alpha^7 m with the PYP21 Table 6 constants (c0c_reassemble.py)
    print("\nSize of the spin-dependent rows as printed (sum over the rows of each kind):")
    tot = {}
    for st in ("2^3S", "2^3P"):
        d = res["detail"][st]
        bc, dd = d["SB"] + d["SC"], d["SD"]
        tot[st] = (bc, dd)
        print(f"  {st}: B + C rows = {bc:.6f} alpha^7 m = {bc * khz:.3f} kHz;  Q_D rows = {dd:.6f} alpha^7 m = {dd * khz:.3f} kHz")
    print("Formulas with the row labels as printed (B + C once, Q_D twice) minus Table 5's reading (all twice) = -(B + C):")
    for st in ("2^3S", "2^3P"):
        print(f"  {st}: {-tot[st][0] * khz:+.3f} kHz on the level")
    tr = (-tot["2^3P"][0] + tot["2^3S"][0]) * khz
    print(f"  2^3S-2^3P transition (E(2^3P) - E(2^3S)): {tr:+.3f} kHz")


if __name__ == "__main__":
    raise SystemExit(main())
