"""R3c (blind checker), run 24: SymPy groundwork for E_iv of PYP16 (arXiv:1610.04060v1, eq. label `Eiv`), E_iv = -5 E_D + D_D
(NOTES.md 8au): the p1.p2 part D_D needs p1.p2 = -grad1.grad2 on the 3D-even response space of E_D, the channels P[t_c] f_c of
derive_de.py (t_1 = r1 r1, t_2 = r2 r2, t_3 = r1 r2 + r2 r1, P the traceless part). Derived here for a generic f of the three
distances (derive_pe.py's chain rule; no hand algebra), with D f = grad1.grad2 f (derive_eii.py (6s)):

 (8) grad1.grad2 (t_1 f) = t_1 [D f - 2 f_r/r] + t_3 [f_2/r2 + f_r/r],
     grad1.grad2 (t_2 f) = t_2 [D f - 2 f_r/r] + t_3 [f_1/r1 + f_r/r],
     grad1.grad2 (t_3 f) = t_3 [D f - 2 f_r/r] + 2 t_1 [f_1/r1 + f_r/r] + 2 t_2 [f_2/r2 + f_r/r] + 2 delta f,
     so on the traceless parts (the operator acts on each component, so it commutes with taking the traceless part, which
     removes the delta term) p1.p2 (P[t_c] f) = -(the same with P[t_.]).
Controls (each must fail): t_1's coupling to t_3 with f_1 in place of f_2; t_3's delta term dropped.

Run:  python helium/checks/r3c/derive_eiv.py      (prints each identity and OK, or raises)
Nothing here forms a value of E_iv.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import derive_de as DE  # noqa: E402
import derive_eii as EII  # noqa: E402
import derive_pe as P  # noqa: E402

R1, R2, R = P.D


def rhs(c, i, j, t, control=None):
    f, f1, f2, fr = P.d(0, 0, 0), P.d(1, 0, 0), P.d(0, 1, 0), P.d(0, 0, 1)
    Df = EII.dot12(f)
    dl = 1 if i == j else 0
    if c == 1:
        g = f1 if control == "t1" else f2
        return t[1][i, j] * (Df - 2 * fr / R) + t[3][i, j] * (g / R2 + fr / R)
    if c == 2:
        return t[2][i, j] * (Df - 2 * fr / R) + t[3][i, j] * (f1 / R1 + fr / R)
    extra = 0 if control == "delta" else 2 * dl * f
    return (t[3][i, j] * (Df - 2 * fr / R) + 2 * t[1][i, j] * (f1 / R1 + fr / R) + 2 * t[2][i, j] * (f2 / R2 + fr / R)
            + extra)


def identities(control=None, components=DE.COMPONENTS, channels=(1, 2, 3)):
    t = DE.tensors()
    out = []
    for c in channels:
        for i, j in components:
            out.append((f"(8) grad1.grad2 (t_{c} f)[{i}{j}]", EII.dot12(t[c][i, j] * P.d(0, 0, 0)), rhs(c, i, j, t, control)))
    return out


def main():
    for name, lhs, r in identities():
        P.check(name, lhs, r)


if __name__ == "__main__":
    main()
