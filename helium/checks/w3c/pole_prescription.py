"""W3c (blind checker), run 35: how the photon-energy integral passes the 2³S pole of 2³P, derived in code (SymPy).

Why there is a pole. For 2³P the ³S intermediate states include 2³S, which lies below 2³P. With w = E(2³P) - E(2³S)
> 0, the resolvent (E - H - k)^-1 on the ³S states holds the term |s><s|/(w - k), so P(k), P_L2(k) and P_L3's ³S part
have a simple pole at k = w, and the second term of P_L1, <P (E - H - k)^-1 [H4 - <H4>] (E - H - k)^-1 P>, a double
pole there, with coefficient |<s|P|phi>|^2 (<s|H4|s> - <H4>) (NOTES.md section 2, "2³P and the lower 2³S").

The prescription (the argument; each step that is mathematics is checked below):
  (a) The self-energy of a bound state carries the causal +i0 of the photon propagator: the resolvent is
      (E - H - k + i0)^-1. Its real part is the energy shift, its imaginary part -Gamma/2 (here the 2³P -> 2³S decay).
      The Bethe logarithm of a state with lower states is defined with ln|E_n - E| (the real part), as for 2³P.
  (b) The relativistic corrections E_L1, E_L2, E_L3 are the first-order terms in H4 (and in the current and
      retardation operators) of that same real part. Since the matrix elements are real, Re (w - k + i eta)^-1 and
      Re (w - k + i eta)^-2 are the only pole factors, and the order of "first order in lambda" and "eta -> 0" must not
      matter.
  (c) Checked here: for any smooth f on [0, K] with 0 < w < K,
        lim_{eta->0+} Re int_0^K f(k)/(w - k + i eta)   dk = PV int_0^K f(k)/(w - k) dk                        (c1)
        lim_{eta->0+} Re int_0^K f(k)/(w - k + i eta)^2 dk = FP int_0^K f(k)/(w - k)^2 dk
                                                           = -d/dw PV int_0^K f(k)/(w - k) dk                (c2)
        FP int_0^K f/(w - k)^2 dk = lim_{eps->0} [ int_{|k - w| > eps} f/(w - k)^2 dk - 2 f(w)/eps ]           (c3)
      (PV: Cauchy's principal value; FP: Hadamard's finite part; d/dw at fixed K), and the imaginary parts tend to
      -pi f(w) and +pi f'(w) (the decay width and its first-order change; not part of the energy). So the simple pole
      takes the principal value and the double pole the finite part, which is minus the derivative of the principal
      value with respect to the pole's position: expanding a perturbed pole r(l)/(w(l) - k) to first order in l and
      integrating gives the same as integrating first and differentiating (c5), so (b)'s two orders agree.
  (d) Closed forms with the weight k of the E_L integrands (0 < w < K):
        PV int_0^K k/(w - k)   dk = -K - w ln((K - w)/w)
        FP int_0^K k/(w - k)^2 dk =  ln((K - w)/w) - K/(K - w)
  (e) For the numerics (hyd_pole.py, and later 2³P): the s component of the source is removed exactly (deflation),
      the pole parts alpha/(w - k) + beta/(w - k)^2 are integrated with (d), and the remainder is smooth at k = w.

(c1) to (c3) are linear in f and are checked for f = 1, k, k^2, k^3, which covers every smooth f: f minus its Taylor
polynomial at w of degree 1 is O((k - w)^2), and its integrals against both kernels converge as ordinary integrals
(dominated convergence), on which PV, FP and the eta -> 0 limits all agree. SymPy integrates exactly, with
K = w + d (d > 0, so that it knows the pole is inside), and takes the eta -> 0 limit one power of u = k - w at a
time (its limit of the whole sum dropped log and atan terms on the first tries, run 35). (c5) by differentiation
of the closed forms (d).

Run:  python helium/checks/w3c/pole_prescription.py      (prints each identity's residual, which must be 0)
"""
import sympy as sp

k, u = sp.symbols("k u", real=True)
w, d, eta, eps = sp.symbols("w d eta epsilon", positive=True)
K = w + d  # the pole lies inside (0, K): SymPy must know K - w > 0 for its limits (atan, log of a square)
a0, a1, a2, a3 = sp.symbols("a0:4", real=True)
lam, r0, r1, w1 = sp.symbols("lambda r0 r1 w1", real=True)

F_POLY = a0 + a1 * k + a2 * k ** 2 + a3 * k ** 3
MONOMIALS = [sp.Integer(1), k, k ** 2, k ** 3]  # the identities are linear in f; checked per monomial, since
# SymPy's limit of the whole symbolic sum misfires (it returned 0 for the atan terms on the first try)


def _on_interval(expr_u, lo, hi):
    """int_lo^hi expr_u du for an expression in u, exactly."""
    return sp.integrate(sp.expand(expr_u), (u, lo, hi))


def _limit_eta(fu, kernel, lo, hi):
    """lim_{eta->0+} int_lo^hi fu(u) kernel(u, eta) du, fu a polynomial in u: one power of u at a time (SymPy's
    limit of the whole sum dropped log and atan terms on the first tries; single powers are reliable)."""
    poly = sp.Poly(sp.expand(fu), u)
    total = 0
    for (j,), c in poly.terms():
        total += c * sp.limit(_on_interval(u ** j * kernel, lo, hi), eta, 0, "+")
    return total


def pv_simple(f):
    """PV int_0^K f(k)/(w - k) dk for polynomial f (0 < w < K): subtract f(w), the rest is regular."""
    g = sp.cancel((f - f.subs(k, w)) / (w - k))
    return sp.integrate(g, (k, 0, K)) + f.subs(k, w) * sp.log(w / (K - w))  # PV int_0^K dk/(w - k) = ln(w/(K - w))


def fp_double(f):
    """FP int_0^K f(k)/(w - k)^2 dk for polynomial f: subtract f(w) + f'(w)(k - w); those two parts by Hadamard."""
    fw = f.subs(k, w)
    dfw = sp.diff(f, k).subs(k, w)
    g = sp.cancel((f - fw - dfw * (k - w)) / (w - k) ** 2)
    regular = sp.integrate(g, (k, 0, K))
    # FP int_0^K dk/(w - k)^2 = [1/(w - k)]... antiderivative of (w-k)^-2 is 1/(w - k); FP keeps the end values
    fp_inv2 = (1 / (w - K)) - (1 / w)
    # (k - w)/(w - k)^2 = -1/(w - k): its PV integral
    pv_inv = -sp.log((K - w) / w)  # PV int_0^K dk/(w - k) = -ln((K - w)/w)
    return regular + fw * fp_inv2 - dfw * pv_inv


def check_c1(f):
    """Re of the +i eta integral, as eta -> 0+, against PV. Substitution k = w + u."""
    fu = sp.expand(f.subs(k, w + u))
    lim_re = _limit_eta(fu, (-u) / (u ** 2 + eta ** 2), -w, K - w)
    lim_im = _limit_eta(fu, (-eta) / (u ** 2 + eta ** 2), -w, K - w)
    return sp.simplify(sp.expand_log(lim_re - pv_simple(f), force=True)), sp.simplify(lim_im + sp.pi * f.subs(k, w))


def check_c2(f):
    """Re of the squared +i eta pole, as eta -> 0+, against FP and against -d/dw PV."""
    fu = sp.expand(f.subs(k, w + u))
    # 1/(w - k + i eta)^2 = 1/(-u + i eta)^2 = (u^2 - eta^2 + 2 i u eta)/(u^2 + eta^2)^2
    lim_re = _limit_eta(fu, (u ** 2 - eta ** 2) / (u ** 2 + eta ** 2) ** 2, -w, K - w)
    lim_im = _limit_eta(fu, (2 * u * eta) / (u ** 2 + eta ** 2) ** 2, -w, K - w)
    d1 = sp.simplify(sp.expand_log(lim_re - fp_double(f), force=True))
    pv = pv_simple(f)
    d2 = sp.simplify(sp.expand_log(fp_double(f) + (sp.diff(pv, w) - sp.diff(pv, d)), force=True))  # d/dw at fixed K
    # the imaginary part: -d/dw of the simple pole's -pi f(w) is +pi f'(w)
    d3 = sp.simplify(lim_im - sp.pi * sp.diff(f, k).subs(k, w))
    return d1, d2, d3


def check_c3(f):
    """Hadamard's epsilon form: cut |k - w| < eps, drop the 2 f(w)/eps divergence, eps -> 0."""
    cut = sp.integrate(sp.expand(f / (w - k) ** 2), (k, 0, w - eps)) + sp.integrate(sp.expand(f / (w - k) ** 2),
                                                                                       (k, w + eps, K))
    lim = sp.limit(cut - 2 * f.subs(k, w) / eps, eps, 0, "+")
    return sp.simplify(sp.expand_log(lim - fp_double(f), force=True))


def closed_forms():
    """(d): the two integrals with weight k, from the general routines and in the printed form."""
    pv = pv_simple(k)
    fp = fp_double(k)
    want_pv = -K - w * sp.log((K - w) / w)
    want_fp = sp.log((K - w) / w) - K / (K - w)
    return (sp.simplify(sp.expand_log(pv - want_pv, force=True)),
            sp.simplify(sp.expand_log(fp - want_fp, force=True)), want_pv, want_fp)


def check_c5():
    """(c5): a pole r(l)/(w(l) - k), r = r0 + l r1, w = w0 + l w1, weight k. d/dl at l = 0 of the PV integral
    equals the first-order integrand r1/(w - k) - r0 w1/(w - k)^2 integrated with PV and FP."""
    wl = w + lam * w1
    rl = r0 + lam * r1
    pv_l = rl * (-K - wl * sp.log((K - wl) / wl))
    lhs = sp.diff(pv_l, lam).subs(lam, 0)
    _, _, want_pv, want_fp = closed_forms()
    rhs = r1 * want_pv - r0 * w1 * want_fp
    return sp.simplify(sp.expand_log(lhs - rhs, force=True))


def main():
    print("W3c run 35: the 2³S pole of 2³P, prescription checks (each residual must be 0)")
    res = []
    for f in MONOMIALS:
        c1 = check_c1(f)
        c2 = check_c2(f)
        c3 = check_c3(f)
        print(f"f = {str(f):4s} (c1) Re lim - PV: {c1[0]};  Im lim + pi f(w): {c1[1]}")
        print(f"         (c2) Re lim - FP: {c2[0]};  FP + d/dw|_K PV: {c2[1]};  Im lim - pi f'(w): {c2[2]}")
        print(f"         (c3) eps form - FP: {c3}")
        res += [c1[0], c1[1], c2[0], c2[1], c2[2], c3]
    d = closed_forms()
    print(f"(d)  PV int k/(w-k)       : residual {d[0]};  = {d[2]}")
    print(f"(d)  FP int k/(w-k)^2     : residual {d[1]};  = {d[3]}")
    c5 = check_c5()
    print(f"(c5) d/dl PV - (PV + FP)  : {c5}")
    ok = all(x == 0 for x in res + [d[0], d[1], c5])
    print("all residuals zero:", ok)
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
