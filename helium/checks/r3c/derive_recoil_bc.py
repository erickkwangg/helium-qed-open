"""R3c (blind checker), run 16: the recoil terms of H_B and H_C (PYP16 eq. labels `49`, `50`), and of H_A (`48`), derived
from the paper's general Breit-Pauli Hamiltonian with a moving nucleus (eq. label `07`), signs included (NOTES.md 7b). SymPy.

PYP16 = arXiv:1610.04060v1 (`herecoil.tex`). Eq. label `07`, recoil part (units m alpha^4 below, so Z alpha/(2 m M) -> (Z/2)(m/M)):
    H_rec = -(Z/2)(m/M) sum_a [ (r_a/r_a^3 x P_I) . sigma_a  -  p_a^i (delta^ij/r_a + r_a^i r_a^j/r_a^3) P_I^j ],
with P_I = -sum_a p_a = -P in the centre-of-mass frame (stated after eq. label `07`'s first display).
Printed recoil parts (as transcribed from the source):
    `48`: -(Z/2)(m/M) [p_1^i (delta^ij/r_1 + r_1^i r_1^j/r_1^3) + (1 <-> 2)] P^j
    `49`: +(Z/2)(m/M) (r_1/r_1^3 + r_2/r_2^3) x P . (sigma_1 + sigma_2)/2
    `50`: +(Z/2)(m/M) (r_1/r_1^3 - r_2/r_2^3) x P . (sigma_1 - sigma_2)/2
Checks: (1) the ordering of r_a/r_a^3 and P inside the cross product does not matter (eps^kij d_j (r_a^i/r_a^3) = 0 with
d = grad_1 + grad_2, on a generic test function); (2) the spin part of H_rec equals `49` + `50` as 4 x 4 matrices in the two-
electron spin space, for every component; the wrong sign of P_I is rejected (a control); (3) the spinless part equals `48`'s
term; (4) the one-electron limit is (Z/4)(1 + 2 m/M) sigma . (r x p)/r^3.

Run:  python helium/checks/r3c/derive_recoil_bc.py
"""
import sympy as sp

x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
R1 = sp.Matrix([x1, y1, z1])
R2 = sp.Matrix([x2, y2, z2])
Z, mM = sp.symbols("Z mM", positive=True)
Px, Py, Pz = sp.symbols("Px Py Pz")        # components of P = p1 + p2 (commuting symbols once (1) holds)
P = sp.Matrix([Px, Py, Pz])
p1 = sp.Matrix(sp.symbols("p1x p1y p1z"))
p2 = sp.Matrix(sp.symbols("p2x p2y p2z"))


def A(R):
    r = sp.sqrt(R.dot(R))
    return R / r ** 3


def check_ordering():
    """eps^kij d_j (A^i) with d = d/dR1 + d/dR2: zero for A = r_a/r_a^3 (curl of a gradient)."""
    out = []
    for R in (R1, R2):
        a = A(R)
        for k in range(3):
            s = 0
            for i in range(3):
                for j in range(3):
                    e = sp.LeviCivita(k, i, j)
                    if e:
                        s += e * (sp.diff(a[i], R1[j]) + sp.diff(a[i], R2[j]))
            out.append(sp.simplify(s))
    return all(v == 0 for v in out)


sx = sp.Matrix([[0, 1], [1, 0]])
sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
sz = sp.Matrix([[1, 0], [0, -1]])
I2 = sp.eye(2)


def kron(a, b):
    return sp.kronecker_product(a, b)


SIG1 = [kron(s, I2) for s in (sx, sy, sz)]
SIG2 = [kron(I2, s) for s in (sx, sy, sz)]


def dot_sigma(v, sig):
    return sum((v[k] * sig[k] for k in range(3)), sp.zeros(4, 4))


def spin_part(PI):
    """-(Z/2)(m/M) sum_a (A_a x P_I) . sigma_a, A_a as generic commuting symbols."""
    a1 = sp.Matrix(sp.symbols("a1x a1y a1z"))
    a2 = sp.Matrix(sp.symbols("a2x a2y a2z"))
    H = -Z / 2 * mM * (dot_sigma(a1.cross(PI), SIG1) + dot_sigma(a2.cross(PI), SIG2))
    return H, a1, a2


def printed_bc(a1, a2):
    sp_ = [SIG1[k] + SIG2[k] for k in range(3)]
    sm_ = [SIG1[k] - SIG2[k] for k in range(3)]
    HB = Z / 2 * mM * dot_sigma((a1 + a2).cross(P), [s / 2 for s in sp_])
    HC = Z / 2 * mM * dot_sigma((a1 - a2).cross(P), [s / 2 for s in sm_])
    return HB, HC


def check_spin(sign=-1):
    """sign = -1: P_I = -P (the paper's frame); sign = +1: the wrong sign (a control that must fail)."""
    H, a1, a2 = spin_part(sign * P)
    HB, HC = printed_bc(a1, a2)
    D = sp.simplify(H - HB - HC)
    return D == sp.zeros(4, 4)


def check_spinless(sign=-1):
    """-(Z/2)(m/M) sum_a [-p_a^i T_a^ij P_I^j] against `48`'s -(Z/2)(m/M) sum_a p_a^i T_a^ij P^j (T_a generic symmetric)."""
    T1 = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"t1_{min(i, j)}{max(i, j)}"))
    T2 = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"t2_{min(i, j)}{max(i, j)}"))
    PI = sign * P
    H = -Z / 2 * mM * (-(p1.T * T1 * PI)[0] - (p2.T * T2 * PI)[0])
    printed = -Z / 2 * mM * ((p1.T * T1 * P)[0] + (p2.T * T2 * P)[0])
    return sp.expand(H - printed) == 0


def hydrogen_limit():
    """One electron: (Z/4) sigma . (A x p) + recoil part with P_I = -p; the total coefficient of sigma . (A x p)."""
    a = sp.Matrix(sp.symbols("ax ay az"))
    s = [sp.Matrix([[0, 1], [1, 0]]), sy, sz]
    nonrec = Z / 4 * sum((a.cross(p1)[k] * s[k] for k in range(3)), sp.zeros(2, 2))
    rec = -Z / 2 * mM * sum((a.cross(-p1)[k] * s[k] for k in range(3)), sp.zeros(2, 2))
    ref = Z / 4 * (1 + 2 * mM) * sum((a.cross(p1)[k] * s[k] for k in range(3)), sp.zeros(2, 2))
    return sp.simplify(nonrec + rec - ref) == sp.zeros(2, 2)


def main():
    res = {"ordering": check_ordering(), "spin (P_I = -P)": check_spin(-1), "control: spin with P_I = +P": check_spin(+1),
           "spinless `48` (P_I = -P)": check_spinless(-1), "control: spinless with P_I = +P": check_spinless(+1),
           "one-electron limit (1 + 2 m/M)": hydrogen_limit()}
    for k, v in res.items():
        print(f"{k}: {v}")
    return res


if __name__ == "__main__":
    main()
