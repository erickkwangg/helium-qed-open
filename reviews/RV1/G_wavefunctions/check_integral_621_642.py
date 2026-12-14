#!/usr/bin/env python3
"""RV1 area G: which side is wrong in H5's check of PYP21's printed integral formulas for
1/(r1^2 r2 r^2) (main.tex line 621) and (ln r + gamma)/(r1^2 r2 r^2) (line 642)?

H5's helium/checks/h5/check_pyp21_integrals_output.txt finds its own 3D quadrature differs from
the printed formulas by 1e-5 (line 621) and 8e-5 (line 642) and leaves open which side is wrong.

Third route, independent of both: the two integrals are the integrals over alpha of the
1/(r1 r2 r^2) integrals (lines 619 and 640), which H5's quadrature confirms to 1e-12 or better:
   I(alpha)  = int_alpha^inf  ln((a+d)/(b+d)) / ((a+b)(a-b)) da                 [from line 619]
   J(alpha)  = int_alpha^inf  [ln^2(b+d) - ln^2(a+d)] / (2 (a-b)(a+b)) da       [from line 640]
(both integrands are regular at a = b).  1D mpmath quadrature at 30 digits.
The printed formulas are evaluated from the reviewer's own transcription of lines 621 and 642-645.
"""
import mpmath as mp
mp.mp.dps = 30

def f619(a, b, d):
    if abs(a - b) < mp.mpf(10) ** -12:
        return 1 / ((a + b) * (b + d))
    return mp.log((a + d) / (b + d)) / ((a + b) * (a - b))

def f640(a, b, d):
    if abs(a - b) < mp.mpf(10) ** -12:
        return -mp.log(b + d) / ((b + d) * (a + b))
    return (mp.log(b + d) ** 2 - mp.log(a + d) ** 2) / (2 * (a - b) * (a + b))

def by_integration(f, a, b, d):
    pts = [a] + ([b] if b > a else []) + [max(a, b) + 5, max(a, b) + 100, mp.inf]
    return mp.quad(lambda x: f(x, b, d), pts)

def printed_621(a, b, d):
    return (mp.pi ** 2 / 6 + mp.log((a + b) / (b + d)) ** 2 / 2 + mp.polylog(2, 1 - (a + d) / (a + b))
            + mp.polylog(2, 1 - (a + d) / (b + d))) / (2 * b)

def printed_642(a, b, d):
    """valid as printed for alpha > beta; for alpha < beta the real part of the analytic continuation"""
    a, b, d = mp.mpc(a), mp.mpc(b), mp.mpc(d)
    z1 = (-b + d) / (a + d)
    z2 = (b + d) / (a + d)
    v = (mp.log((a - b) / (a + b)) * (mp.log(a + d) ** 2 - mp.log(b + d) ** 2) / 2
         + mp.log(a + d) * (mp.polylog(2, z1) - mp.polylog(2, z2)) + mp.polylog(3, z1) - mp.polylog(3, z2)) / (2 * b)
    return v

H5 = {  # (formula, numeric) printed by the project's check_pyp21_integrals_output.txt
    ("621", "1.7", "0.9", "0.6"): ("0.799899271343", "0.799892309328"),
    ("621", "0.9", "1.7", "0.6"): ("0.739823368150", "0.739816406134"),
    ("621", "2.5", "0.5", "1.3"): ("0.626358756570", "0.626351794576"),
    ("642", "1.7", "0.9", "0.6"): ("-1.077754018752", "-1.077665205236"),
    ("642", "0.9", "1.7", "0.6"): ("-1.089075690632", "-1.088986877115"),
    ("642", "2.5", "0.5", "1.3"): ("-1.013272076136", "-1.013183262856"),
}
for (line, a, b, d), (pf, pn) in H5.items():
    A, B, D = mp.mpf(a), mp.mpf(b), mp.mpf(d)
    if line == "621":
        mine = by_integration(f619, A, B, D)
        pr = printed_621(A, B, D)
        prs = mp.nstr(pr, 15)
    else:
        mine = by_integration(f640, A, B, D)
        pr = printed_642(A, B, D)
        prs = mp.nstr(pr.real, 15) + (" (imag %s)" % mp.nstr(pr.imag, 3) if abs(pr.imag) > 1e-20 else "")
        pr = pr.real
    print("line %s alpha=%s beta=%s delta=%s: by 1D integration %s | printed formula (my transcription) %s | H5 formula %s | H5 quadrature %s" %
          (line, a, b, d, mp.nstr(mine, 15), prs, pf, pn))
    print("      mine - printed = %s ; mine - H5 formula = %s ; mine - H5 quadrature = %s" %
          (mp.nstr(mine - pr, 3), mp.nstr(mine - mp.mpf(pf), 3), mp.nstr(mine - mp.mpf(pn), 3)))
