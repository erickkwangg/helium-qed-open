"""R3c (blind checker), run 19: the He⁺(1s) part of the m alpha^5 recoil row (m5r_row.ion, YP10's E_1 + E_2 for one electron,
NOTES.md 8l) against hydrogen-like formulas from a second source, EGS = M. I. Eides, H. Grotch, V. A. Shelyuto,
arXiv:hep-ph/0002158v1 (`REVIEW.TEX`):
  - the S-state alpha (Z alpha)^4 total, the delta E_{l=0} display of the subsection "Total Correction of Order alpha (Z alpha)^4"
    (after eq. label `pol3lamb`), one-loop part: [(4/3) ln(m (Z alpha)^-2 / m_r) - (4/3) ln k0(n, 0) + 38/45]
    alpha (Z alpha)^4 m / (pi n^3) (m_r/m)^3;
  - the recoil correction of order (Z alpha)^5 (m/M) m, eq. label `totrecza5lamb`, at l = 0:
    {(2/3) ln(Z alpha)^-1 + (14/3)(ln(2/n) + psi(n+1) - psi(1) + (2n-1)/(2n)) - 1/9 - 2 (M^2 ln(m/m_r) - m^2 ln(M/m_r))/(M^2 - m^2)
     - (8/3) ln k0(n, 0)} (m/M) (Z alpha)^5 m/(pi n^3) (m_r/m)^3.
Here ln k0(n, 0) is in units of Z^2 Ry (Z-independent), so YP10's ln k0 (eq. label `bethe`, atomic units) is it plus 2 ln Z.
With x = m/M, m_r/m = 1/(1 + x); the coefficient of x at n = 1, in units of m alpha^5, must equal A1 + B1 ln(alpha^-2) of m5r_row.ion.
check() returns (agree, controls); each control (no ln(m/m_r) in the leading log; no (m_r/m)^3 on the leading term) must differ.
Run from the repository root:  python helium/checks/r3c/derive_m5_ion.py
"""
import os
import sys

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m5r_row  # noqa: E402

x, Z, al, lkR = sp.symbols("x Z alpha lkR", positive=True)


def egs_first_order(n=1, with_mr_log=True, with_mr_cube=True):
    """Coefficient of x = m/M (units m alpha^5) of EGS's one-loop S-state term plus its (Z alpha)^5 recoil term, n = 1."""
    mr = 1 / (1 + x)                                       # m_r/m
    lead_log = (sp.log(1 / mr) if with_mr_log else 0) + sp.log((Z * al) ** -2)
    lead = (sp.Rational(4, 3) * lead_log - sp.Rational(4, 3) * lkR + sp.Rational(38, 45)) * Z ** 4 / (sp.pi * n ** 3) \
        * (mr ** 3 if with_mr_cube else 1)
    Mm = 1 / x                                             # M/m
    vhm = 2 * (Mm ** 2 * sp.log(1 / mr) - sp.log(Mm / mr)) / (Mm ** 2 - 1)   # with m = 1
    psi = sp.harmonic(n)                                   # psi(n + 1) - psi(1)
    rec = (sp.Rational(2, 3) * sp.log(1 / (Z * al)) + sp.Rational(14, 3) * (sp.log(sp.Rational(2, n)) + psi
                                                                            + sp.Rational(2 * n - 1, 2 * n))
           - sp.Rational(1, 9) - vhm - sp.Rational(8, 3) * lkR) * x * Z ** 5 / (sp.pi * n ** 3) * mr ** 3
    # coefficient of x: the derivative at x = 0 (the very-high-momentum term is O(x^2 ln x) there)
    tot = lead + rec
    return sp.limit(sp.diff(tot, x), x, 0, "+")


def check(points=((2, "0.0072973525693", "2.98412856"), (1, "0.0073", "3.1"), (3, "0.01", "2.5"))):
    c = egs_first_order()
    c_nolog = egs_first_order(with_mr_log=False)
    c_nocube = egs_first_order(with_mr_cube=False)
    agree, ctrl = True, {"no ln(m/m_r)": True, "no (m_r/m)^3 on the leading term": True}
    mp.mp.dps = 30
    for Zv, av, lv in points:
        A1, B1 = m5r_row.ion(Zv, mp.mpf(lv))
        yp = A1 + B1 * (-2 * mp.log(mp.mpf(av)))
        sub = {Z: Zv, al: sp.Float(av, 30), lkR: sp.Float(lv, 30)}
        ref = mp.mpf(str(sp.N(c.subs(sub), 25)))
        agree = agree and abs(ref - yp) < mp.mpf("1e-18") * max(1, abs(yp))
        ctrl["no ln(m/m_r)"] = ctrl["no ln(m/m_r)"] and abs(mp.mpf(str(sp.N(c_nolog.subs(sub), 25))) - yp) < 1e-12
        ctrl["no (m_r/m)^3 on the leading term"] = ctrl["no (m_r/m)^3 on the leading term"] and \
            abs(mp.mpf(str(sp.N(c_nocube.subs(sub), 25))) - yp) < 1e-12
    return agree, ctrl


if __name__ == "__main__":
    ok, ctrl = check()
    print({"He+ part of m5r_row equals EGS at first order in m/M": ok, "controls (must be False)": ctrl})
