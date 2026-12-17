"""R3c (blind checker), run 10: SymPy check of the spin factors in P06's second-order terms for 2³S₁ (P06 =
arXiv:physics/0610122v3, the E(2³S₁)_sec equation after "The result for the 2³S₁ state is"), and of its H_D = Q_D^ij s^i s^j.

P06 writes H_B = Q_B . s, H_C = Q_C . (sigma_1 - sigma_2)/2, H_D = Q_D^ij s^i s^j (s = (sigma_1 + sigma_2)/2), with
H_D = (1/4)(sigma_1.sigma_2/r^3 - 3 sigma_1.r sigma_2.r/r^5), and gives E_B, E_C, E_D the weights 2/3, 1/3, 1/3 in front of
sum_j <Q^j R Q^j> (R = (E - H)^-1, spin-free). Checked here with explicit 4 x 4 spin matrices:
1. Q_D^ij = (1/2)(delta^ij/r^3 - 3 r^i r^j/r^5) gives H_D = Q_D^ij s^i s^j exactly, on all four spin states.
2. For an L = 0 spatial state psi, <psi|A^a R B^b|psi> = delta^ab (1/3) sum_c <A^c R B^c> for vector operators, and
   <psi|Q^kl R Q^ij|psi> = (1/5) Pi^{kl,ij} sum_mn <Q^mn R Q^mn> for symmetric traceless ones, Pi the projector on symmetric
   traceless tensors (rotational invariance; this is the one input not derived here). With that, the weight of each term is
   a spin trace: w_B = sum_a <chi|s^a s^a|chi>/3, w_C = sum_a <chi|d^a d^a|chi>/3 (d = (sigma_1 - sigma_2)/2),
   w_D = sum <chi|s^k s^l s^i s^j|chi> Pi^{kl,ij}/5, for each triplet state chi (M = 1, 0, -1).
3. The cross terms vanish: <chi|s^a d^b|chi> = 0 (H_B with H_C: the triplet goes to the singlet under d) for every a, b.
Run from the repository root:  python helium/checks/r3c/derive_weights.py
"""
import itertools

import sympy as sp


def spin_ops():
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    e = sp.eye(2)
    s1 = [sp.kronecker_product(m, e) for m in (sx, sy, sz)]
    s2 = [sp.kronecker_product(e, m) for m in (sx, sy, sz)]
    return s1, s2


def triplets():
    """|up up>, (|up down> + |down up>)/sqrt 2, |down down> in the kronecker order (index 2 i1 + i2, 0 = up)."""
    return [sp.Matrix([1, 0, 0, 0]), sp.Matrix([0, 1, 1, 0]) / sp.sqrt(2), sp.Matrix([0, 0, 0, 1])]


def pi_tensor(k, l, i, j):
    """Projector on symmetric traceless rank-2 tensors."""
    d = lambda a, b: 1 if a == b else 0      # noqa: E731
    return sp.Rational(1, 2) * (d(k, i) * d(l, j) + d(k, j) * d(l, i)) - sp.Rational(1, 3) * d(k, l) * d(i, j)


def check_hd(factor=sp.Rational(1, 2)):
    """H_D - Q_D^ij s^i s^j as a 4 x 4 matrix with symbolic r = (x, y, z), Q_D^ij = factor (delta^ij/r^3 - 3 r^i r^j/r^5);
    returns the simplified difference (zero for P06's factor 1/2)."""
    x, y, z = sp.symbols("x y z", real=True)
    rv = [x, y, z]
    r = sp.sqrt(x ** 2 + y ** 2 + z ** 2)
    s1, s2 = spin_ops()
    s = [(a + b) / 2 for a, b in zip(s1, s2)]
    s1s2 = sum((s1[a] * s2[a] for a in range(3)), sp.zeros(4))
    s1r = sum((s1[a] * rv[a] for a in range(3)), sp.zeros(4))
    s2r = sum((s2[a] * rv[a] for a in range(3)), sp.zeros(4))
    hd = sp.Rational(1, 4) * (s1s2 / r ** 3 - 3 * s1r * s2r / r ** 5)
    qd = lambda i, j: factor * ((1 if i == j else 0) / r ** 3 - 3 * rv[i] * rv[j] / r ** 5)   # noqa: E731
    rhs = sum((qd(i, j) * s[i] * s[j] for i in range(3) for j in range(3)), sp.zeros(4))
    return sp.simplify(hd - rhs)


def weights():
    """Per triplet state: (w_B, w_C, w_D, largest |<chi|s^a d^b|chi>|)."""
    s1, s2 = spin_ops()
    s = [(a + b) / 2 for a, b in zip(s1, s2)]
    d = [(a - b) / 2 for a, b in zip(s1, s2)]
    out = []
    for chi in triplets():
        ev = lambda M: sp.simplify((chi.H * M * chi)[0, 0])     # noqa: E731
        wB = sp.nsimplify(sum(ev(s[a] * s[a]) for a in range(3)) / 3)
        wC = sp.nsimplify(sum(ev(d[a] * d[a]) for a in range(3)) / 3)
        wD = sp.nsimplify(sum(ev(s[k] * s[l] * s[i] * s[j]) * pi_tensor(k, l, i, j)
                              for k, l, i, j in itertools.product(range(3), repeat=4)) / 5)
        cross = max(abs(ev(s[a] * d[b])) for a in range(3) for b in range(3))
        out.append((wB, wC, wD, cross))
    return out


def main():
    print("H_D - Q_D^ij s^i s^j =", check_hd())
    for M, w in zip((1, 0, -1), weights()):
        print(f"M = {M}: w_B = {w[0]}, w_C = {w[1]}, w_D = {w[2]}, largest cross <s^a d^b> = {w[3]}")


if __name__ == "__main__":
    main()
