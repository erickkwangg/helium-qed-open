"""Task X1, step 1: three-body (nucleus-dependent) terms of the low-energy part E_L^Lambda.

Derives, with the kernel algebra of kernels.py, the coefficients of the three-body operators

    b1 = [p2^i, [-Z/r2, p2^j]] delta^ij / q^2
    b2 = [p2^i, [-Z/r2, p2^j]] (q^i q^j / q^2) / q^2
    b3 = [p2^j, -Z/r2] q^j / q^2

(all times alpha^3 / m^3, plus the same with electrons 1 and 2 exchanged) in the two parts of
the low-energy contribution that contain the nucleus:

  E_L2  correction to the current, delta j_1 = i [H^(4), r_1], transverse (Breit) part only;
        E_L2 = e^2 int_{k>Lambda} d^dk/((2pi)^d 2k^3) delta_perp^ij(k) <[delta j_1^i, [V, p_2^j]]>
               + (1<->2)
  E_L3  retardation (quadrupole) correction;
        E_L3 = e^2 int_{k>Lambda} d^dk/((2pi)^d 2k^5) delta_perp^ij(k)
               delta_{k^2} <[[A, H], [H, [H, B]]]>,  A = p1^i e^{ik.r1}, B = p2^j e^{-ik.r2}

Starting points (standard NRQED, the same as PYP20, arXiv:2004.12728v2, lines 264-270, 351-366
and 385-397): the dipole photon-exchange energy E_L0, its large-k expansion
1/(E0 - H0 - k) = -1/k + (H0-E0)/k^2 - (H0-E0)^2/k^3 + (H0-E0)^3/k^4, and the eigenstate identities

    <A (H-E) B> + <B (H-E) A> = <[A, [H, B]]>
    <A (H-E)^3 B> + <B (H-E)^3 A> = <[[A, H], [H, [H, B]]]>

(proved in NOTES.md), which turn each matrix element into an explicit operator. Nothing below
uses PYP20's intermediate results; they are printed only for comparison at the end.

Run:  python3 low_energy.py   (writes low_energy_output.txt next to this file)
"""

import pathlib
import sys

import sympy as sp

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dimreg  # noqa: E402
import kernels as kn  # noqa: E402
from kernels import K, comm, op, vec  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent

e1, e2, n, Q, s = (vec(x) for x in ("e1", "e2", "n", "Q", "s"))
QQ, sQ, ss = kn.dot_symbol("Q", "Q"), kn.dot_symbol("s", "Q"), kn.dot_symbol("s", "s")

# PYP20's printed coefficients, for comparison only (arXiv:2004.12728v2):
#   H_L2, lines 374-376:  [p2^i,[-Z/r2,p2^j]] (-20/9 - 4/3 L) (delta^ij - q^i q^j/q^2) / q^2
#   H_L3, lines 410-416:  delta^ij (184/225 + 4/15 L), q^i q^j/q^2 (-436/225 - 16/15 L),
#                         [p2^j,-Z/r2] q^j/q^2 (-254/225 - 14/15 L)
L = dimreg.L
PYP20 = {
    "E_L2": {"b1": -sp.Rational(20, 9) - sp.Rational(4, 3) * L,
             "b2": sp.Rational(20, 9) + sp.Rational(4, 3) * L,
             "b3": sp.Integer(0)},
    "E_L3": {"b1": sp.Rational(184, 225) + sp.Rational(4, 15) * L,
             "b2": -sp.Rational(436, 225) - sp.Rational(16, 15) * L,
             "b3": -sp.Rational(254, 225) - sp.Rational(14, 15) * L},
}


def truncated_inverse_square(q, order=2):
    """1/(q.q) as a polynomial in K up to K**order (q may depend on K)."""
    qq = kn.dot(q, q)
    return sp.expand(sp.series(1 / qq, K, 0, order + 1).removeO())


def decompose(R):
    """Write R (a function of s.s, s.Q, Q.Q) as c1 b1 + c2 b2 + c3 b3 in units of V_N(s).

    Kernels: alpha [p2^i,[-Z/r2,p2^j]] -> -s^i s^j V_N(s) and alpha [p2^j,-Z/r2] -> s^j V_N(s),
    with V_N(s) = -4 pi Z alpha / s^2, so b1 -> -s.s/Q.Q, b2 -> -(s.Q)^2/Q.Q^2, b3 -> s.Q/Q.Q.
    Any other structure is returned in 'rest' (it must be zero for the PYP20 form to hold).
    """
    num = sp.expand(sp.cancel(R * QQ**2))
    poly = sp.Poly(num, ss, sQ, QQ)
    c1 = -poly.coeff_monomial(ss * QQ)
    c2 = -poly.coeff_monomial(sQ**2)
    c3 = poly.coeff_monomial(sQ * QQ)
    rest = sp.simplify(sp.expand(num + c1 * ss * QQ + c2 * sQ**2 - c3 * sQ * QQ))
    coeffs = {"b1": sp.factor(c1), "b2": sp.factor(c2), "b3": sp.factor(c3)}
    return coeffs, rest


def to_L(coeffs_in_d):
    """Multiply by 16 pi^2 I_k (e^2 = 4 pi alpha times the 4 pi alpha of the Coulomb or Breit
    kernel) and expand in eps; returns the coefficients with PYP20's ln Lambda_eps."""
    out = {}
    for key, c in coeffs_in_d.items():
        pole, fin = dimreg.times_radial(16 * sp.pi**2 * c)
        out[key] = sp.simplify(sp.expand(fin))
    return out


def e_l2():
    """Three-body part of E_L2 (coefficients of b1, b2, b3), and the raw kernel."""
    H = op((("T",),), (("VN2",),))  # the Coulomb e-e potential gives no three-body term here
    BT = op((("BT", e1, Q),))
    P2 = op((("P", 2, e2),))
    expr = comm(BT, comm(H, P2))
    ker = kn.kernel(expr, Q, s - Q, select=lambda w: kn.count(w, "VN2") == 1)
    ker = kn.polarization_sum(ker)
    ker = kn.angular_average(ker)
    ker = kn.drop_linear_P(ker)
    coeffs, rest = decompose(ker)
    assert rest == 0, rest
    return coeffs, ker


def e_l3_orientation(a_el, b_el, sign):
    """VN2 three-body part of delta_{k^2} <[[A,H],[H,[H,B]]]> for one orientation.

    A = p_{a_el} e^{i k.r_{a_el}}, B = p_{b_el} e^{-i k.r_{b_el}}; the photon moves momentum k
    from electron b_el to electron a_el. Q is the total momentum transferred to electron 1, so
    the Coulomb transfer is q = Q - k (orientation 1) or Q + k (orientation 2).
    """
    q = Q - n.scale(sign * K)
    A = op((("P", a_el, e1), ("X", a_el, n.scale(K))))
    B = op((("P", b_el, e2), ("X", b_el, n.scale(-K))))
    H = op((("T",),), (("VN2",),), (("Vee", q),))
    dc = comm(comm(A, H), comm(H, comm(H, B)))

    def sel(w):
        return kn.count(w, "VN2") == 1 and kn.count(w, "Vee") == 1 and kn.count(w, "T") == 1

    inv = truncated_inverse_square(q)
    total = sp.Integer(0)
    p1_in = vec("P1") - Q.scale(sp.Rational(1, 2))
    p2_in = vec("P2") - (s - Q).scale(sp.Rational(1, 2))
    for c, w in dc:
        if not sel(w):
            continue
        # evaluate with the Coulomb factor 1/q^2 replaced by its K expansion
        w_noinv = tuple(("VeeNoFactor", e[1]) if e[0] == "Vee" else e for e in w)
        f, p1, p2 = _kernel_noinv(w_noinv, p1_in, p2_in)
        total += c * f * inv
    k2 = sp.expand(total).coeff(K, 2)
    k2 = kn.polarization_sum(k2)
    k2 = kn.angular_average(k2)
    k2 = kn.drop_linear_P(k2)
    return k2


def _kernel_noinv(word, p1, p2):
    f, p1, p2 = kn.word_kernel(word, p1, p2)
    return sp.expand(f), p1, p2


def e_l3():
    r1 = e_l3_orientation(1, 2, +1)
    r2 = e_l3_orientation(2, 1, -1)
    ker = sp.expand((r1 + r2) / 2)
    coeffs, rest = decompose(ker)
    return coeffs, rest, ker


def main():
    lines = []
    out = lines.append
    out("Task X1, step 1: three-body terms of the low-energy part E_L^Lambda (exploratory, D-001)")
    out("Coefficients of b1 = [p2^i,[-Z/r2,p2^j]] delta^ij/q^2, b2 = [p2^i,[-Z/r2,p2^j]] q^i q^j/q^4,")
    out("b3 = [p2^j,-Z/r2] q^j/q^2, in units of alpha^3/m^3; L = ln Lambda_eps = 1/eps + 2 ln[alpha^-2]")
    out("- 2 ln(2 lambda). Derived here; PYP20's printed values shown for comparison.")
    out("")
    total = {"b1": 0, "b2": 0, "b3": 0}
    for name, fn in (("E_L2", e_l2), ("E_L3", e_l3)):
        res = fn()
        coeffs_d = res[0]
        if name == "E_L3":
            assert res[1] == 0, f"E_L3 has structures outside b1, b2, b3: {res[1]}"
        out(f"{name}: coefficients before the k integral (functions of d):")
        for key in ("b1", "b2", "b3"):
            out(f"  {key}: {sp.factor(coeffs_d[key])}")
        derived = to_L(coeffs_d)
        out(f"{name}: after the k integral, to O(eps^0):")
        for key in ("b1", "b2", "b3"):
            ref = PYP20[name][key]
            diff = sp.simplify(derived[key] - ref)
            out(f"  {key}: derived {derived[key]}   PYP20 {ref}   difference {diff}")
            total[key] += derived[key]
        out("")
    out("Sum E_L2 + E_L3 (= the three-body part of PYP20's H_L, lines 431-436):")
    pyp_hl = {"b1": -sp.Rational(316, 225) - sp.Rational(16, 15) * L,
              "b2": sp.Rational(64, 225) + sp.Rational(4, 15) * L,
              "b3": -sp.Rational(254, 225) - sp.Rational(14, 15) * L}
    for key in ("b1", "b2", "b3"):
        t = sp.simplify(total[key])
        out(f"  {key}: derived {t}   PYP20 H_L {pyp_hl[key]}   difference {sp.simplify(t - pyp_hl[key])}")
    # the contact combination: coefficient of Z delta(r2)/r is b1 + b2/3 (trace part in d = 3)
    contact = sp.simplify(total["b1"] + total["b2"] / 3)
    out("")
    out(f"Low-energy part of the Z delta^3(r2)/r combination (b1 + b2/3, d = 3): {contact}")
    out(f"  its L coefficient {sp.expand(contact).coeff(L, 1)}; the target's ln(2 lambda) coefficient")
    out("  is -2 times this, i.e. " + str(-2 * sp.expand(contact).coeff(L, 1)))
    text = "\n".join(lines) + "\n"
    (HERE / "low_energy_output.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
