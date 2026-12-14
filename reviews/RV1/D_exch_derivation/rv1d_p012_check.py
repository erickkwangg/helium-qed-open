"""RV1 area D, check 2 (exploratory, D-004). Reviewer's own code; imports nothing from the project.

Claim P-012: the exact double commutator of PYP20's eq. (E4) (arXiv:2004.12728v2, heliuma7v13.tex
lines 858-873) with H0 -> V contains, besides d^m d^n V, a term i k1^m d^n V that PYP20's E_4,3
(lines 954-961) does not show, and its loop integral is b3(H_4) = -32/15 + (8/5) ln 2.

This script checks three things:
 1. (SymPy, on a test function, 3 dimensions) the operator identity
      [[p^n e^{i k1.r}, V], p^m e^{i k2.r}] = (d^m d^n V + i k1^m d^n V) e^{i(k1+k2).r},  p = -i grad.
 2. (mpmath quadrature, an estimate) the loop integral of the extra term with PYP20's symmetric
    weight C_s of eq. (E4):  with q = k1 + k2, k1^m dperp^{im}(k2) = q^m dperp^{im}(k2), so
      Int d^3k1/(2pi)^3 [C_s/(2k1 2k2)] dperp^{ni}(k1) dperp^{im}(k2) k1^m = q^n j / q^2,
      j = Int d^3k1/(2pi)^3 [C_s/(4 k1 k2)] (qhat.dperp(k1).dperp(k2).qhat)        (|q| = 1),
    and E_4 = -(e^4/2) ... gives the coefficient of [p^n, V] q^n/q^2 = -i d^n V q^n/q^2 as
    (e^4/2) j = 8 pi^2 alpha^2 j, i.e. b3 = 8 pi^2 j in units alpha^3/m^3 (sign: up to the
    orientation convention of q; only the magnitude is compared).
 3. the size: |Delta E| = |b3| Z <Q18>/(2 pi) alpha^7 m with <Q18> from PYP21 Table 4
    (arXiv:2103.01037v2, main.tex line 771: 0.011331 (2^3S), 0.030284 (2^3P)).
"""
import sympy as sp
import mpmath as mp

# 1. operator identity on a test function
x, y, z = sp.symbols("x y z", real=True)
X = (x, y, z)
k1 = sp.symbols("k1x k1y k1z", real=True)
k2 = sp.symbols("k2x k2y k2z", real=True)
V = sp.Function("V")(x, y, z)
f = sp.Function("f")(x, y, z)
e1 = sp.exp(sp.I * sum(a * b for a, b in zip(k1, X)))
e2 = sp.exp(sp.I * sum(a * b for a, b in zip(k2, X)))
p = lambda i, g: -sp.I * sp.diff(g, X[i])
worst = 0
for n in range(3):
    for m in range(3):
        A = lambda g: p(n, e1 * g)                 # p^n e^{ik1.r}
        B = lambda g: p(m, e2 * g)                 # p^m e^{ik2.r}
        AV = lambda g: A(V * g) - V * A(g)         # [A, V]
        lhs = AV(B(f)) - B(AV(f))                  # [[A,V],B] f
        rhs = (sp.diff(V, X[m], X[n]) + sp.I * k1[m] * sp.diff(V, X[n])) * e1 * e2 * f
        d = sp.simplify(sp.expand(lhs - rhs))
        worst = d if d != 0 else worst
print("1. [[p^n e^{ik1.r}, V], p^m e^{ik2.r}] - (d^m d^n V + i k1^m d^n V) e^{i(k1+k2).r}, all 9 components:", worst)

# 2. loop integral, elliptic coordinates s = k1 + k2 >= 1, t = k1 - k2 in [-1, 1]; d^3k1 = 2 pi k1 k2 dk1 dk2
mp.mp.dps = 25


def integrand(s, t):
    a = (s + t) / 2          # k1
    b = (s - t) / 2          # k2
    qk1 = (1 + a * a - b * b) / 2
    qk2 = (1 - a * a + b * b) / 2
    k1k2 = (1 - a * a - b * b) / 2
    qq = 1 - qk1**2 / a**2 - qk2**2 / b**2 + qk1 * qk2 * k1k2 / (a * a * b * b)
    Cs = 1 / (a * a * b) + 1 / (a * b * b) + (1 / (a * a) + 1 / (b * b)) / (a + b)
    # measure: (1/(2pi)^3) 2 pi a b (ds dt / 2); weight Cs/(4ab)
    return Cs / (4 * a * b) * qq * 2 * mp.pi * a * b / 2 / (2 * mp.pi) ** 3


j = mp.quad(lambda s: mp.quad(lambda t: integrand(s, t), [-1, 0, 1]), [1, 1.5, 3, 10, mp.inf])
b3 = 8 * mp.pi**2 * j
x1 = -mp.mpf(32) / 15 + mp.mpf(8) / 5 * mp.log(2)
print("2. j =", mp.nstr(j, 15), " 8 pi^2 j =", mp.nstr(b3, 15))
print("   X1's b3(H_4) = -32/15 + (8/5) ln 2 =", mp.nstr(x1, 15), "  |mine| - |X1| =", mp.nstr(abs(b3) - abs(x1), 3))

# 3. size
alpha7_kHz = mp.mpf("136.1544")     # alpha^7 m c^2/h in kHz (project value, a2_piece_sizes_output.txt)
for name, q18 in (("2^3S", mp.mpf("0.011331")), ("2^3P", mp.mpf("0.030284"))):
    dE = abs(x1) * 2 * q18 / (2 * mp.pi)
    print("3. %s: |Delta E| = |b3| Z <Q18>/(2 pi) = %s alpha^7 m = %s kHz (estimate)" % (name, mp.nstr(dE, 4), mp.nstr(dE * alpha7_kHz, 3)))
print("   coefficient needed to move 2^3S by the 3.5 alpha^7 m anomaly: |b3| =", mp.nstr(mp.mpf("3.5") * 2 * mp.pi / (2 * mp.mpf("0.011331")), 4))

# 4. the electron-electron partner (claim P-024), by a coordinate-space argument: the dropped term
#    with V -> V_ee = 1/r is grad_1 V_ee . grad_1 G + grad_2 V_ee . grad_2 G with G = b3/(4 pi r)
#    (the Fourier transform of b3 q^j/q^2 contracted with the gradient), i.e. 2 (1/r^2)(b3/(4 pi r^2))
#    = b3/(2 pi r^4);  <1/r^4> = Q_10 (PYP21 Table 4: 0.026567 (2^3S), 0.043348 (2^3P), as listed in
#    helium/approaches/a2_piece_sizes_output.txt).  Magnitudes only; ESTIMATE.
for name, q18, q10 in (("2^3S", mp.mpf("0.011331"), mp.mpf("0.026567")), ("2^3P", mp.mpf("0.030284"), mp.mpf("0.043348"))):
    nuc = abs(x1) * 2 * q18 / (2 * mp.pi) * alpha7_kHz
    ee = abs(x1) * q10 / (2 * mp.pi) * alpha7_kHz
    print("4. %s: nuclear part %s kHz, e-e partner %s kHz, opposite signs (project: P-012 and P-024), net |%s| kHz"
          % (name, mp.nstr(nuc, 3), mp.nstr(ee, 3), mp.nstr(abs(nuc - ee), 2)))
