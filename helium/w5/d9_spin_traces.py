"""W5 stage D9, part 1: spin traces of the spin-dependent second-order self-energy (M3, formula side).

Task W5 (helium/TASKS.md), plan helium/w5/NOTES.md (section 3, stage D9; section 7, M3).

What is derived. The spin-dependent second-order term of E_SE is, by second-order perturbation
theory, E = <H4 G' H5> + <H5 G' H4> = 2 <H5 G' H4> (real symmetric operators, time-reversal
invariant states), with H4 = H''^(4) and H5 = H''^(5)_SE the alpha^4 and alpha^5 parts of the
spin-dependent Breit Hamiltonian with anomalous magnetic moment kappa = alpha/(2 pi). Write both in
the operator basis of PYP21 (arXiv:2103.01037v2, lines 340-352; transcribed here, not derived):

    H_B = (Q_B + kappa Q'_B) . S,          S = (sigma_1 + sigma_2)/2
    H_C = (Q_C + kappa Q'_C) . A,          A = (sigma_1 - sigma_2)/2
    H_D = (Q_D + kappa Q'_D)^{ij} T^{ij},  T^{ij} = sigma_1^i sigma_2^j / 2, Q_D symmetric traceless

so H4 = sum_X Q_X . s_X and H5 = kappa sum_X Q'_X . s_X. G' = 1/(E0 - H0)' acts on space only.
For the energy of a fine-structure centroid (2^3S_1: the average over M_S; 2^3P: the average over
all 9 (M_L, M_S) states, which is the (2J+1)-weighted centroid) the spin and space averages
factorize:

    E = 2 kappa sum_{X,Y} sum_{a,b} [ (1/3) Tr_T( s_X^a s_Y^b ) ] [ orbital average of <Q'^a_X G' Q^b_Y> ]

with Tr_T the trace over the three triplet spin states (the intermediate spin states are summed
over; G' carries no spin). This script computes every spin factor (1/3) Tr_T(s_X^a s_Y^b) exactly
with explicit Pauli matrices, shows that the cross terms X != Y vanish, and reduces each diagonal
factor to a multiple of the scalar contraction. With 2 kappa = alpha/pi the prefactor of each
spatial second-order sum follows (alpha^7 m units: 1/pi times the factor).

It also records what H_D's printed (1 + kappa)^2 implies for Q'_D (= 2 Q_D), which decides how the
Q_D rows of PYP21 Tables 2-3 (labelled with Q_D twice, not Q'_D Q_D) enter.

Output: helium/w5/d9_spin_traces_output.txt and d9_spin_traces.json. No printed second-order value
is used; compare_d9.py does the comparison with PYP21's traced formula and rows, after the push.
Run: python helium/w5/d9_spin_traces.py  (a few seconds)
"""

import json
import itertools
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

SIG = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
I2 = sp.eye(2)


def kron(A, B):
    return sp.Matrix(sp.kronecker_product(A, B))


s1 = [kron(SIG[k], I2) for k in range(3)]
s2 = [kron(I2, SIG[k]) for k in range(3)]
S = [(s1[k] + s2[k]) / 2 for k in range(3)]
A = [(s1[k] - s2[k]) / 2 for k in range(3)]
T = [[s1[i] * s2[j] / 2 for j in range(3)] for i in range(3)]
s1s2 = sum((s1[k] * s2[k] for k in range(3)), sp.zeros(4))
PT = (3 * sp.eye(4) + s1s2) / 4   # triplet projector
PS = (sp.eye(4) - s1s2) / 4       # singlet projector


def symmetric_traceless_basis():
    """An orthonormal basis (Frobenius) of real symmetric traceless 3x3 matrices (5 of them)."""
    E = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        M = sp.zeros(3)
        M[i, j] = M[j, i] = 1 / sp.sqrt(2)
        E.append(M)
    M = sp.zeros(3)
    M[0, 0], M[1, 1] = 1 / sp.sqrt(2), -1 / sp.sqrt(2)
    E.append(M)
    M = sp.zeros(3)
    M[0, 0], M[1, 1], M[2, 2] = 1 / sp.sqrt(6), 1 / sp.sqrt(6), -2 / sp.sqrt(6)
    E.append(M)
    return E


def spin_factor(X, Y):
    """(1/3) Tr_T(X Y): triplet-averaged spin factor, intermediate spin states summed."""
    return sp.nsimplify(sp.simplify((PT * X * Y * PT).trace() / 3))


def main():
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    out("W5 stage D9, part 1: spin traces of 2 <H''(5) G' H''(4)> for a triplet fine-structure centroid")
    out("(derived; operators in PYP21's basis H_B, H_C, H_D as printed; no second-order value used)")
    out("")
    res = {}

    # B: S^a S^b
    fB = sp.Matrix(3, 3, lambda a, b: spin_factor(S[a], S[b]))
    out(f"(1/3) Tr_T(S^a S^b) = {fB.tolist()}  -> f_B = {fB[0, 0]} delta^ab")
    assert fB == fB[0, 0] * sp.eye(3)
    res["f_B"] = str(fB[0, 0])

    # C: A^a A^b (intermediate: singlet only, since A maps triplet to singlet)
    fC = sp.Matrix(3, 3, lambda a, b: spin_factor(A[a], A[b]))
    fC_singlet = sp.Matrix(3, 3, lambda a, b: sp.nsimplify(sp.simplify((PT * A[a] * PS * A[b] * PT).trace() / 3)))
    out(f"(1/3) Tr_T(A^a A^b) = {fC.tolist()}  -> f_C = {fC[0, 0]} delta^ab")
    out(f"   the same with the intermediate spin projected on the singlet: equal = {fC == fC_singlet}")
    assert fC == fC[0, 0] * sp.eye(3) and fC == fC_singlet
    res["f_C"] = str(fC[0, 0])

    # D: (X'.T)(X.T) for symmetric traceless X', X: (1/3) Tr_T = f_D X'^{ab} X^{ab}
    E = symmetric_traceless_basis()
    gram = sp.zeros(5)
    for m, n in itertools.product(range(5), range(5)):
        XT_m = sum((E[m][a, b] * T[a][b] for a in range(3) for b in range(3)), sp.zeros(4))
        XT_n = sum((E[n][a, b] * T[a][b] for a in range(3) for b in range(3)), sp.zeros(4))
        gram[m, n] = spin_factor(XT_m, XT_n)
    out(f"(1/3) Tr_T((E_m.T)(E_n.T)) over an orthonormal symmetric-traceless basis E_m: {gram.tolist()}")
    assert gram == gram[0, 0] * sp.eye(5)
    res["f_D"] = str(gram[0, 0])
    out(f"   -> f_D = {gram[0, 0]}: (1/3) Tr_T((X'.T)(X.T)) = f_D X'^ab X^ab for symmetric traceless X', X")
    # check: the intermediate spin states of H_D on a triplet are triplets only
    XT0 = sum((E[0][a, b] * T[a][b] for a in range(3) for b in range(3)), sp.zeros(4))
    assert sp.simplify(PS * XT0 * PT) == sp.zeros(4)
    out("   (H_D's symmetric traceless part maps triplets to triplets only: P_S (X.T) P_T = 0)")

    # Cross terms vanish
    cross = {}
    for (nx, X), (ny, Y) in itertools.permutations((("B", S), ("C", A)), 2):
        cross[nx + ny] = all(spin_factor(X[a], Y[b]) == 0 for a in range(3) for b in range(3))
    for nx, X in (("B", S), ("C", A)):
        ok = True
        for m in range(5):
            XT = sum((E[m][a, b] * T[a][b] for a in range(3) for b in range(3)), sp.zeros(4))
            ok &= all(spin_factor(X[a], XT) == 0 and spin_factor(XT, X[a]) == 0 for a in range(3))
        cross[nx + "D"] = ok
    out(f"cross terms vanish: {cross}")
    assert all(cross.values())
    res["cross_terms_vanish"] = True
    out("")

    # Assemble
    kappa = sp.Symbol("alpha") / (2 * sp.pi)
    pref = sp.simplify(2 * kappa / sp.Symbol("alpha"))
    out("So, for a triplet centroid (orbital average written <...>, i.e. <P^i|...|P^i> with <P^i|P^i> = 1 for 2^3P):")
    out(f"  E_sec^spin = 2 kappa [f_B <Q'_B^a G' Q_B^a> + f_C <Q'_C^a G' Q_C^a> + f_D <Q'_D^ab G' Q_D^ab>]")
    out(f"             = alpha * ({pref}) [ {res['f_B']} <Q'_B G' Q_B> + {res['f_C']} <Q'_C G' Q_C> + {res['f_D']} <Q'_D G' Q_D> ]")
    out("  i.e. in alpha^7 m units: (1/pi){(2/3)<Q'_B G' Q_B> + (1/3)<Q'_C G' Q_C> + (1/3)<Q'_D G' Q_D>}.")
    out("  The 2 of second-order perturbation theory is inside 2 kappa = alpha/pi; nothing else doubles.")
    out("")
    out("Q'_D: H_D = (1/4)(sigma1.sigma2/r^3 - 3 sigma1.r sigma2.r/r^5)(1 + kappa)^2 (PYP21, as printed), so")
    kap = sp.Symbol("kappa")
    expansion = sp.expand((1 + kap) ** 2)
    out(f"  (1 + kappa)^2 = {expansion}: Q'_D = {expansion.coeff(kap, 1)} Q_D, and (1/3)<Q'_D G' Q_D> = (2/3)<Q_D G' Q_D>.")
    res["Qprime_D_over_Q_D"] = str(expansion.coeff(kap, 1))
    res["prefactor_alpha7_units"] = {"B": "2/(3 pi)", "C": "1/(3 pi)", "D_in_QprimeD_QD": "1/(3 pi)", "D_in_QD_QD": "2/(3 pi)"}
    res["notes"] = ("Exact. Spin factors (1/3)Tr_T over the triplet; cross terms vanish for a centroid. "
                    "Operators H_B, H_C, H_D as printed in PYP21 lines 340-352 (transcribed); their kappa "
                    "dependence is not derived here.")
    (HERE / "d9_spin_traces.json").write_text(json.dumps(res, indent=2) + "\n")
    (HERE / "d9_spin_traces_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
