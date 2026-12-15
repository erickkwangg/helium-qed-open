"""N5: check the printed retarded electron-ion kernel against the printed limits.

Source of the formula: Babb, arXiv:1007.1440v1, eq. (ION-ALL) and the function I(x)
defined after eq. (CP-trig):
    V(r) = (e^2/pi) lambda_C lim_{mu->0} int_0^oo dk e^{-mu k} k^4 F(k) I(k r),
    I(x) = sin(2x) (x^-2 - 5 x^-4 + 3 x^-6) + cos(2x) (2 x^-3 - 6 x^-5).
Printed limits checked here:
  * far zone: with F(0) = alpha_d, V -> (11/(4 pi)) lambda_C e^2 alpha_d / r^5
    (eq. ION-LONG; Kelsey & Spruch, doi:10.1103/PhysRevA.18.15, abstract).
    This needs  M(5) = int_0^oo x^4 I(x) dx (Abel-regularised) = 11/4.
  * the Casimir-Polder neutral-neutral analogue uses the same I(x); its far-zone 23/(4 pi)
    is not checked here.
Also printed for the record: M(2), M(3), M(4), the Mellin moments that control the
small-r terms of the alpha expansion (alpha^6, alpha^5, alpha^4 orders). These are
exact (SymPy, rational and pi), computed with an e^{-mu x} regulator, mu -> 0.

Written by N5 without reading reviews/RV2/rv2_kernel_exact.py; RV2 REPORT section 2.2
states M(2)=pi/2, M(3)=7/6, M(4)=pi/2, M(5)=11/4. The comparison is at the end.

Run: python helium/approaches/n5_check_printed_kernel.py > helium/approaches/n5_check_printed_kernel_output.txt
"""
import sympy as sp

x, mu = sp.symbols("x mu", positive=True)
I = sp.sin(2 * x) * (x**-2 - 5 * x**-4 + 3 * x**-6) + sp.cos(2 * x) * (2 * x**-3 - 6 * x**-5)

# I(x) ~ (22/15)/x at small x (the residue behind the alpha^7 logarithm), so M(j)
# converges at x = 0 for j >= 2. Print the small-x series.
ser = sp.series(I, x, 0, 4).removeO()
print("I(x) small-x series:", sp.simplify(ser))


def moment(j):
    """Abel-regularised Mellin moment M(j) = lim_{mu->0} int_0^oo x^(j-1) e^{-mu x} I(x) dx.

    Done exactly: write sin, cos as exponentials. Each piece x^(j-1-m) e^{-(mu -+ 2i) x}
    alone diverges at x = 0 for some m, so use
    the identity int_0^oo x^(s-1) e^{-a x} dx = Gamma(s) a^(-s), analytically continued
    in s, summed over the pieces at s = j - m + eps, and take eps -> 0 (the poles of the
    single pieces cancel in the sum because x^(j-1) I(x) is integrable at 0 for j >= 2).
    """
    eps = sp.symbols("eps")
    terms = [  # (coefficient, power m of x^-m, kind)
        (1, 2, "sin"), (-5, 4, "sin"), (3, 6, "sin"),
        (2, 3, "cos"), (-6, 5, "cos"),
    ]
    total = 0
    for c, m, kind in terms:
        s = j - m + eps
        ap = mu - 2 * sp.I   # e^{+2ix} e^{-mu x}
        am = mu + 2 * sp.I   # e^{-2ix} e^{-mu x}
        gp = sp.gamma(s) * ap**(-s)
        gm = sp.gamma(s) * am**(-s)
        if kind == "sin":
            piece = (gp - gm) / (2 * sp.I)
        else:
            piece = (gp + gm) / 2
        total += c * piece
    # mu -> 0 first is safe for j <= 5 after the eps-poles cancel; take eps -> 0 then mu -> 0.
    val = sp.limit(sp.limit(total, eps, 0), mu, 0, "+")
    return sp.nsimplify(sp.simplify(sp.expand_complex(val)), [sp.pi])


printed = {2: sp.pi / 2, 3: sp.Rational(7, 6), 4: sp.pi / 2, 5: sp.Rational(11, 4)}
ok = True
for j in (2, 3, 4, 5):
    m = sp.simplify(moment(j))
    agree = sp.simplify(m - printed[j]) == 0
    ok &= agree
    print(f"M({j}) = {m}   (RV2 REPORT 2.2 states {printed[j]}): {'agree' if agree else 'DIFFER'}")

print("far-zone coefficient M(5)/pi =", sp.simplify(moment(5) / sp.pi),
      "-> Kelsey-Spruch 11/(4 pi):", "agree" if sp.simplify(moment(5) - sp.Rational(11, 4)) == 0 else "DIFFER")
print("ALL AGREE" if ok else "SOME DIFFER")


# ---------------------------------------------------------------------------
# Second check: the printed decomposition of F(k) in arXiv:1007.1440v1.
#   F(k)        = sum_u f_u / [E (E + E_k)]                     (after eq. ION-ALL)
#   F(k)        = alpha_d(k) - 2 (k/alpha) beta(k)              (after eq. KSBT-full)
#   beta(k)     = (1/2) sum_u f_u / [E (E^2 + E_k^2)]            (as printed)
#   alpha_d(w)  = sum_u f_u / (E^2 - w^2)                       (eq. after CP, real frequency)
# In atomic units E_k = hbar c k = k/alpha, so 2 (k/alpha) beta(k) = E_k sum f/(E(E^2 + E_k^2)).
# Test the identity for one transition (it is linear in f_u), with alpha_d(k) read either at
# real frequency w = E_k or at imaginary frequency w = i E_k, and with either sign in beta(k).
E, K = sp.symbols("E K", positive=True)   # K = E_k
F_print = 1 / (E * (E + K))
alpha_real = 1 / (E**2 - K**2)
alpha_imag = 1 / (E**2 + K**2)
beta_plus = sp.Rational(1, 2) / (E * (E**2 + K**2))    # as printed
beta_minus = sp.Rational(1, 2) / (E * (E**2 - K**2))   # alternative sign
print()
print("F(k) decomposition, arXiv:1007.1440v1 (F = alpha_d(k) - 2 (k/alpha) beta(k), E_k = k/alpha):")
for a_name, a in (("alpha_d at real E_k", alpha_real), ("alpha_d at imaginary i E_k", alpha_imag)):
    for b_name, b in (("beta(k) as printed (E^2 + E_k^2)", beta_plus), ("beta(k) with E^2 - E_k^2", beta_minus)):
        diff = sp.simplify(a - 2 * K * b - F_print)
        print(f"  {a_name:28s} {b_name:34s}: F - printed F = {diff}")
print("  static limit: beta(0) = (1/2) sum f/E^3 = S(-3)/2; for hydrogen 1s S(-3) = 43/4, so beta = 43/8,"
      " the value 43/(8 Z^6) quoted after eq. KSBT-short (sum rule not recomputed here).")
