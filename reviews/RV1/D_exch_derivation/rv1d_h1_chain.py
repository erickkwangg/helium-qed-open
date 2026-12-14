"""RV1 area D, check 3 (exploratory, D-004). Reviewer's own code; imports nothing from the project.

WHAT IS TESTED
The second chain of the three-body contact term of E_exch: the triple retardation of one transverse
photon exchanged between the two electrons, H_1 (middle energy; PYP20 = arXiv:2004.12728v2,
heliuma7v13.tex lines 627-681) and E_L3 (low energy; lines 385-423).  In X1's sharp-cutoff scheme
(helium/derivation/a7-nonradiative/x1/cutoff_scheme_output.txt; NOTES.md section 5e) the contact
combination b1 + b2/3 of this chain is
     low energy  (Lambda < k < mu):   4 (2/15 - 8/45) ln(mu/Lambda) = -(8/45) ln(mu/Lambda)
     H_1         (k > mu):            -(8/45) ln(q/mu) + (4/225 - 196/675) = -(8/45) ln(q/mu) - 184/675.

HOW (same starting formula as PYP20 and X1, but own algebra and own integration, in d = 3)
Starting formula (standard second-order perturbation theory in -(e/m) p.A, resolvent expanded to
third order in (H-E)/k):
   E_1 = e^2 Int d^3k/((2pi)^3 2k^5) dperp^{ij}(k) <[[A,H],[H,[H,B]]]>,
   A = p1^i e^{ik.r1}, B = p2^j e^{-ik.r2}  (plus the mirror orientation; the two are averaged).
Every operator word (A, B and one each of T, V_N(r2), V_ee) is evaluated on plane waves with
EXPLICIT three-component vectors (no kernel engine): P(a,e) multiplies by e.p_a, e^{ik.r_a} shifts
p_a, T multiplies by (p1^2+p2^2)/2, V_N(r2) shifts p2 by s, V_ee shifts p1 by t and p2 by -t and
carries 1/t^2.  In and out momenta are -Delta/2 and +Delta/2 (the part independent of the mean
momenta P; terms linear in P vanish for real wave functions).  Then: polarization sum, average
over the direction of s (this picks the contact combination: <-(s.s) c1/q^2 - (s.q)^2 c2/q^4 +
(s.q) c3/q^2> = -(s^2/q^2)(c1 + c2/3)), average over the azimuth of k around q, |q| = 1.
Result: a rational function f(K, c), c = cos(k, q).  Contact coefficient of the chain (units
alpha^3/m^3; 16 pi^2 from e^2 = 4 pi alpha and V_ee = 4 pi alpha/t^2):
   16 pi^2 Int_{k>mu} d^3k/((2pi)^3 2 k^5) f = 2 Int_mu^oo dK K^-3 F(K),   F(K) = Int_-1^1 dc f(K,c).
With F = F0 + F1 K + F2 K^2 + ...:  A = 2 F2 (coefficient of ln(1/mu)), and
   B = 2 Int_0^1 dK (F - F0 - F1 K - F2 K^2)/K^3 + 2 Int_1^oo dK F/K^3 - F0 - 2 F1.
Expected from X1/PYP20: F1 = 0, A = -8/45, B = -184/675.
The K integral is by mpmath quadrature (an ESTIMATE; precision printed); F0, F1, F2 are exact.
Run: python3 rv1d_h1_chain.py > rv1d_h1_chain_output.txt   (about 1-2 minutes)
"""
import itertools
import sympy as sp
import mpmath as mp

K, c, phi = sp.symbols("K c phi", real=True)
s = sp.Matrix(sp.symbols("s1:4", real=True))
e1 = sp.Matrix(sp.symbols("a1:4", real=True))
e2 = sp.Matrix(sp.symbols("b1:4", real=True))
n = sp.Matrix(sp.symbols("n1:4", real=True))
Q = sp.Matrix([0, 0, 1])
kvec = K * n


def apply_word(word, p1, p2):
    """Apply the operator product (leftmost operator first in the list) to |p1,p2>; returns factor, p1, p2."""
    fac = sp.Integer(1)
    for op in reversed(word):
        if op[0] == "P":
            fac *= (op[2].T * (p1 if op[1] == 1 else p2))[0, 0]
        elif op[0] == "X":
            if op[1] == 1:
                p1 = p1 + op[2]
            else:
                p2 = p2 + op[2]
        elif op[0] == "T":
            fac *= ((p1.T * p1)[0, 0] + (p2.T * p2)[0, 0]) / 2
        elif op[0] == "VN":
            p2 = p2 + s
        elif op[0] == "Vee":
            p1 = p1 + op[1]
            p2 = p2 - op[1]
        else:
            raise ValueError(op)
    return fac, p1, p2


def kernel(orientation):
    """P-independent kernel of the (V_N, V_ee, T) words of [[A,H],[H,[H,B]]], Coulomb factor 1/t^2 left out."""
    if orientation == 1:
        A = [("P", 1, e1), ("X", 1, kvec)]
        B = [("P", 2, e2), ("X", 2, -kvec)]
        t = Q - kvec
    else:
        A = [("P", 2, e1), ("X", 2, kvec)]
        B = [("P", 1, e2), ("X", 1, -kvec)]
        t = Q + kvec
    p1_in = -Q / 2
    p2_in = -(s - Q) / 2
    # [[A,H],[H,[H,B]]] = (AH - HA)(HHB - 2HBH + BHH) - (HHB - 2HBH + BHH)(AH - HA)
    templates = [(1, "AHHHB"), (-2, "AHHBH"), (1, "AHBHH"), (-1, "HAHHB"), (2, "HAHBH"), (-1, "HABHH"),
                 (-1, "HHBAH"), (1, "HHBHA"), (2, "HBHAH"), (-2, "HBHHA"), (-1, "BHHAH"), (1, "BHHHA")]
    hs = [[("T",)], [("VN",)], [("Vee", t)]]
    total = sp.Integer(0)
    for sign, tpl in templates:
        for perm in itertools.permutations(range(3)):
            word = []
            it = iter(perm)
            for ch in tpl:
                if ch == "A":
                    word += A
                elif ch == "B":
                    word += B
                else:
                    word += hs[next(it)]
            fac, p1, p2 = apply_word(word, p1_in, p2_in)
            assert sp.simplify(p1 - Q / 2) == sp.zeros(3, 1) and sp.simplify(p2 - (s - Q) / 2) == sp.zeros(3, 1)
            total += sign * fac
    return sp.expand(total), t


def reduce(ker):
    """Polarization sum, average over the direction of s (contact combination), azimuth average."""
    pol = sp.Integer(0)
    for i in range(3):
        for j in range(3):
            d = (1 if i == j else 0) - n[i] * n[j]
            pol += d * sp.diff(ker, e1[i], e2[j])
    pol = sp.expand(pol)
    assert not (pol.free_symbols & (set(e1) | set(e2)))
    # <R>_shat = -(s^2/q^2)(c1 + c2/3)  =>  c1 + c2/3 = -(q^2/6) laplacian_s R   (R quadratic in s)
    assert sp.Poly(pol, *s).total_degree() <= 2
    contact = -sum(sp.diff(pol, si, 2) for si in s) / 6
    contact = sp.expand(contact)
    assert not (contact.free_symbols & set(s))
    S = sp.Symbol("S", positive=True)
    sub = contact.subs({n[0]: S * sp.cos(phi), n[1]: S * sp.sin(phi), n[2]: c})
    avg = sp.integrate(sp.expand(sub), (phi, 0, 2 * sp.pi)) / (2 * sp.pi)
    avg = sp.expand(avg)
    # S^2 = 1 - c^2 (only even powers survive the azimuth average)
    poly = sp.Poly(avg, S)
    out = sp.Integer(0)
    for (deg,), co in poly.terms():
        assert deg % 2 == 0
        out += co * (1 - c**2) ** (deg // 2)
    return sp.expand(out)


print("RV1 area D check 3: the H_1 + E_L3 chain of the contact term, own plane-wave algebra, d = 3")
N1, t1 = kernel(1)
N2, t2 = kernel(2)
n1 = reduce(N1)
n2 = reduce(N2)
print("numerator, orientation 1 (photon to electron 1), times 1/(1 - 2Kc + K^2):", sp.factor(n1))
print("numerator, orientation 2 (photon to electron 2), times 1/(1 + 2Kc + K^2):", sp.factor(n2))
f = (n1 / (1 - 2 * K * c + K**2) + n2 / (1 + 2 * K * c + K**2)) / 2

# small-K expansion and its c integral (exact)
ORDER = 14
ser = sp.series(f, K, 0, ORDER).removeO()
Fser = sp.expand(sp.integrate(sp.expand(ser), (c, -1, 1)))
F0, F1, F2 = (Fser.coeff(K, i) for i in range(3))
print("F0 =", F0, " F1 =", F1, " F2 =", F2)
print("low-energy kernel, contact combination c_L3 = F2/2 =", F2 / 2, " (X1/PYP20: 2/15 - 8/45 = -2/45)")
print("A = 2 F2 =", 2 * F2, " (X1/PYP20: -8/45)")
print("power term: 2 Int_mu K^-3 F0 = F0/mu^2 with F0 =", F0, " (X1: only b2 has one, (4/3)/mu^2, i.e. 4/9 in b1 + b2/3)")

# B by quadrature
mp.mp.dps = 30
f_num = sp.lambdify((K, c), f, "mpmath")
F0n, F1n, F2n = (mp.mpf(sp.Rational(v).p) / mp.mpf(sp.Rational(v).q) for v in (F0, F1, F2))
rest = sp.expand((Fser - F0 - F1 * K - F2 * K**2) / K**3)
K0 = sp.Rational(1, 20)
below = mp.mpf(sp.N(sp.integrate(rest, (K, 0, K0)), 40))


def Fnum(Kv):
    if abs(Kv - 1) < mp.mpf("1e-25"):
        Kv = Kv + mp.mpf("1e-20")
    return mp.quad(lambda cv: f_num(Kv, cv), [-1, 0, 0.9, 1])


mid = mp.quad(lambda Kv: (Fnum(Kv) - F0n - F1n * Kv - F2n * Kv**2) / Kv**3, [mp.mpf(1) / 20, 0.3, 0.7, 1])
tail = mp.quad(lambda Kv: Fnum(Kv) / Kv**3, [1, 1.5, 3, 10, mp.inf])
B = 2 * (below + mid) + 2 * tail - F0n - 2 * F1n
print("B (estimate) =", mp.nstr(B, 15), "  X1/PYP20: -184/675 =", mp.nstr(-mp.mpf(184) / 675, 15),
      "  difference", mp.nstr(B + mp.mpf(184) / 675, 3))
print("(series below K = 1/20 truncated at K^%d; its neglected remainder is of order (1/20)^%d)" % (ORDER - 1, ORDER - 3))
