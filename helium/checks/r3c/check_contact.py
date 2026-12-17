"""R3c (blind checker), run 16: PYP16's contact operators H_8 to H_11 on a hydrogen-like 1s state, against the hydrogen
results they are taken from (the check R3c's "Do" asks for before these operators are used; NOTES.md 7a). SymPy, exact.

PYP16 = arXiv:1610.04060v1 (LaTeX `herecoil.tex`, eq. labels `55` to `58`), as printed, in units of m alpha^6:
    H_8  = Z^3 (m/M) (4 ln 2 - 7/2) [delta(r1) + delta(r2)]
    H_9  = Z^2 (m/M) (35/36 - 448/(27 pi^2) - 2 ln 2 + 6 zeta(3)/pi^2) [delta(r1) + delta(r2)]
    H_10 = pi Z^2 (139/32 - 2 ln 2 + 5/48) [delta(r1) + delta(r2)]
    H_11 = (Z/pi) (-4358/1296 - (10/27) pi^2 + (3/2) pi^2 ln 2 - (9/4) zeta(3)) [delta(r1) + delta(r2)]
On one electron in hydrogen-like 1s, <delta^3(r)> = Z^3/pi.

Hydrogen results, n = 1, S state, leading order in m/M, units m alpha^6, from CODATA 2006 = arXiv:0801.0028v1 (Mohr, Taylor,
Newell; LaTeX `main.tex`):
    recoil:            (m/M) Z^6 D_60,  D_60 = 4 ln 2 - 7/2 (eq. label `eq:errd60s`, in E_R of the preceding display)
    radiative recoil:  (m/M) Z^5 [6 zeta(3) - 2 pi^2 ln 2 + 35 pi^2/36 - 448/27] / pi^2 (eq. label `eq:radrec`)
    one loop:          Z^5 (A_50 + V_50)/pi, A_50 = (139/32 - 2 ln 2) pi (`eq:sepows`), V_50 = (5/48) pi (vacuum
                       polarization, the display after it), in (alpha/pi)(Z alpha)^4 F(Z alpha) with F containing A_50 Z alpha
    two loop:          Z^4 B_40/pi^2, B_40 = 3 pi^2 ln 2/2 - 10 pi^2/27 - 2179/648 - 9 zeta(3)/4 (S states; the display
                       "The leading term B_40 is well known"), in (alpha/pi)^2 (Z alpha)^4 F^(4)
Also: D_60 for S states and the radiative-recoil constant agree with Eides, Grotch, Shelyuto, arXiv:hep-ph/0002158 (`REVIEW.TEX`,
eq. label `tot`; its table of radiative-recoil corrections gives the parts in another form, not used here).

Run:  python helium/checks/r3c/check_contact.py   (prints each ratio printed/hydrogen)
"""
import sympy as sp

Z, mM = sp.symbols("Z mM", positive=True)
ln2 = sp.log(2)
z3 = sp.zeta(3)
pi = sp.pi
DELTA_1S = Z ** 3 / pi          # <delta^3(r)> of hydrogen-like 1s


def printed():
    """PYP16 v1, eq. labels 55 to 58, as printed: the coefficient c of [delta(r1) + delta(r2)]."""
    return {
        "H8": Z ** 3 * mM * (4 * ln2 - sp.Rational(7, 2)),
        "H9": Z ** 2 * mM * (sp.Rational(35, 36) - sp.Rational(448, 27) / pi ** 2 - 2 * ln2 + 6 * z3 / pi ** 2),
        "H10": pi * Z ** 2 * (sp.Rational(139, 32) - 2 * ln2 + sp.Rational(5, 48)),
        "H11": Z / pi * (-sp.Rational(4358, 1296) - sp.Rational(10, 27) * pi ** 2 + sp.Rational(3, 2) * pi ** 2 * ln2
                         - sp.Rational(9, 4) * z3),
    }


def hydrogen():
    """The hydrogen-like 1s energies (units m alpha^6) of CODATA 2006, as in the docstring."""
    D60 = 4 * ln2 - sp.Rational(7, 2)
    A50 = (sp.Rational(139, 32) - 2 * ln2) * pi
    V50 = sp.Rational(5, 48) * pi
    B40 = sp.Rational(3, 2) * pi ** 2 * ln2 - sp.Rational(10, 27) * pi ** 2 - sp.Rational(2179, 648) - sp.Rational(9, 4) * z3
    return {
        "H8": mM * Z ** 6 * D60,
        "H9": mM * Z ** 5 * (6 * z3 - 2 * pi ** 2 * ln2 + sp.Rational(35, 36) * pi ** 2 - sp.Rational(448, 27)) / pi ** 2,
        "H10": Z ** 5 * (A50 + V50) / pi,
        "H11": Z ** 4 * B40 / pi ** 2,
    }


def ratios():
    """printed operator on one 1s electron, divided by the hydrogen result; 1 means the operator reproduces it."""
    p, h = printed(), hydrogen()
    return {k: sp.simplify(p[k] * DELTA_1S / h[k]) for k in p}


def main():
    h = hydrogen()
    for k, r in ratios().items():
        print(f"{k}: printed/hydrogen = {r};  hydrogen value at Z = 1 (m/M = 1): {sp.N(h[k].subs({Z: 1, mM: 1}), 12)}")


if __name__ == "__main__":
    main()
