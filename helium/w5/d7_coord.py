#!/usr/bin/env python3
"""W5 stage D7 part 6: E_SE^B (stage D7 part 3, momentum-space kernels) in coordinate space, for triplet states.

Inputs, ours: E_SE^B from d7_sum.json (E_2's coefficient h2 a symbol) and chi0 from d7_matching.json.

Steps.
 1. Kernels in the relative and total momenta: P = p1 + p2, p = (p1 - p2)/2, p' = p + q (electron 1 absorbs q), so
    P1 = P/2 + (p + p')/2, P2 = P/2 - (p + p')/2. The identities used are checked with explicit 3-vectors:
      (P1 - P2)^2 = q^2 + 4 p.p',  P1.P2 = (P^2 - q^2 - 4 p.p')/4,
      (P1.q)(P2.q)/q^2 = (P^i P^j/4 - p'^i p^j) T^ij/q^2 - q^2/4 + P^2/12 - p.p'/3,  T^ij = q^i q^j - delta^ij q^2/3.
    In a kernel <p'|O|p>, a factor p'^i stands left of the operator and p^j right of it.
 2. Triplet states (spatial wave function odd in r): s1s2 = sigma1^ij sigma2^ij = 2 at d = 3; P^2 delta^3(r),
    p^2 delta^3(r) and delta^3(r) p^2 (the kernels P^2, p'^2 and p^2) vanish, so a q-independent kernel
    q^2 = p^2 + p'^2 - 2 p.p' acts as -2 p.p', and the kernel p.p' is the operator p delta^3(r) p.
 3. Fourier transforms, int d^3q/(2pi)^3 e^{iq.r} (...), a kernel 1 being delta^3(r):
      T^ij/q^2 -> (delta^ij r^2 - 3 r^i r^j)/(4 pi r^5)   (checked: -d_i d_j (1/(4 pi r)) away from r = 0; traceless,
      so no delta^3(r) part);
      |q| and |q| ln|q| from PYP21r's subtracted distributions (app:Fourier, lines 2823-2848):
      int d^3r e^{iq.r}[r^-4 theta(r - a) - 4 pi delta^3(r)/a] -> -pi^2 q and
      int d^3r e^{iq.r}[ln r r^-4 theta(r - a) - 4 pi delta^3(r)(1 + ln a)/a] -> pi^2(-3/2 + gamma + ln q) q.
    Checked two ways: exactly, from the power formula int d^3r e^{iq.r} r^nu = c(nu) q^(-nu-3),
    c(nu) = pi^(3/2) 2^(nu+3) Gamma((nu+3)/2)/Gamma(-nu/2) (itself checked at nu = -1, -2: 4 pi/q^2 and 2 pi^2/q),
    whose value and nu-derivative at nu = -4 give the q and q ln q coefficients (two regularizations of r^-4 can differ
    only by delta^3(r) terms, constants in q); and numerically, the subtracted integrals at a = 1e-6 and 1e-8 (mpmath).
 4. The q block pi(A + B ln q)q, ln q in atomic units (d7_sum.json keeps ln alpha separately), becomes
    (1/pi)[-A - B(3/2 - gamma)]/r^4 + (B/pi) ln r/r^4.

Output in atomic units, alpha^7 m pulled out; L = 2 ln(alpha^-2) - 2 ln 2, ln(lambda) as in d7_sum.json.

  python helium/w5/d7_coord.py > helium/w5/d7_coord_output.txt    (writes d7_coord.json; about 2 s)
"""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent
L, LNLAM, LNA, H2, CHI0, GAMMA = sp.symbols("L lnlambda lnalpha h2 chi0 gamma_E")
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)})
    print(f"  [{'pass' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))


def vec(name):
    return sp.Matrix(sp.symbols(f"{name}x {name}y {name}z", real=True))


def kernel_identities():
    P, p, pp = vec("P"), vec("p"), vec("pp")         # pp = p'
    q = pp - p
    P1 = P / 2 + (p + pp) / 2
    P2 = P / 2 - (p + pp) / 2
    d = lambda a, b: (a.T * b)[0]  # noqa: E731
    q2 = d(q, q)
    ok1 = sp.expand(d(P1 - P2, P1 - P2) - (q2 + 4 * d(p, pp))) == 0
    ok2 = sp.expand(d(P1, P2) - (d(P, P) - q2 - 4 * d(p, pp)) / 4) == 0
    T = lambda i, j: q[i] * q[j] - (1 if i == j else 0) * q2 / 3  # noqa: E731
    rhs = sum((P[i] * P[j] / 4 - pp[i] * p[j]) * T(i, j) for i in range(3) for j in range(3)) / q2 \
        - q2 / 4 + d(P, P) / 12 - d(p, pp) / 3
    ok3 = sp.simplify(d(P1, q) * d(P2, q) / q2 - rhs) == 0
    # negative control: with P^2/4 in place of P^2/12 the identity fails
    bad = sum((P[i] * P[j] / 4 - pp[i] * p[j]) * T(i, j) for i in range(3) for j in range(3)) / q2 \
        - q2 / 4 + d(P, P) / 4 - d(p, pp) / 3
    ok3_neg = sp.simplify(d(P1, q) * d(P2, q) / q2 - bad) == 0
    return ok1, ok2, ok3, ok3_neg


def tensor_transform_check():
    x, y, z = sp.symbols("x y z", real=True)
    r = sp.sqrt(x ** 2 + y ** 2 + z ** 2)
    X = [x, y, z]
    ok = True
    for i in range(3):
        for j in range(3):
            lhs = -sp.diff(1 / (4 * sp.pi * r), X[i], X[j])
            rhs = ((1 if i == j else 0) * r ** 2 - 3 * X[i] * X[j]) / (4 * sp.pi * r ** 5)
            ok &= sp.simplify(lhs - rhs) == 0
    # the trace of the right side vanishes, so the traceless kernel has no delta^3(r) part
    return ok


def power_formula():
    """Exact: int d^3r e^{iq.r} r^nu = c(nu) q^(-nu-3) by analytic continuation in nu."""
    nu = sp.Symbol("nu")
    cf = sp.pi ** sp.Rational(3, 2) * 2 ** (nu + 3) * sp.gamma((nu + 3) / 2) / sp.gamma(-nu / 2)
    ok_coul = sp.simplify(cf.subs(nu, -1) - 4 * sp.pi) == 0
    ok_r2 = sp.simplify(cf.subs(nu, -2) - 2 * sp.pi ** 2) == 0
    c4 = sp.simplify(cf.subs(nu, -4))
    d4 = sp.simplify(sp.expand_func(sp.diff(cf, nu).subs(nu, -4)))
    # d/dnu [c(nu) q^(-nu-3)] = c'(nu) q^(-nu-3) - c(nu) q^(-nu-3) ln q: at nu = -4, (c'(-4) - c(-4) ln q) q
    ok_r4 = sp.simplify(c4 + sp.pi ** 2) == 0
    ok_lnr4 = sp.simplify(d4 - sp.pi ** 2 * (sp.EulerGamma - sp.Rational(3, 2))) == 0
    return ok_coul, ok_r2, ok_r4, ok_lnr4, c4, d4


def radial_limits(qv="1.7"):
    """The two subtracted radial integrals of app:Fourier, at finite a (numerical, mpmath, 30 digits)."""
    mp.mp.dps = 30
    qv = mp.mpf(qv)
    out = {}
    for a in (mp.mpf("1e-6"), mp.mpf("1e-8")):
        # int d^3r e^{iq.r} f(r) = (4 pi/q) int_a^oo f(r) r sin(q r) dr; [a, 1] split at powers of 10
        pts = [a * 10 ** k for k in range(int(mp.nint(-mp.log10(a))))] + [mp.mpf(1)]
        f1 = lambda r: mp.sin(qv * r) / r ** 3  # noqa: E731
        f2 = lambda r: mp.log(r) * mp.sin(qv * r) / r ** 3  # noqa: E731
        i1 = 4 * mp.pi / qv * (mp.quad(f1, pts) + mp.quadosc(f1, [1, mp.inf], omega=qv)) - 4 * mp.pi / a
        i2 = 4 * mp.pi / qv * (mp.quad(f2, pts) + mp.quadosc(f2, [1, mp.inf], omega=qv)) \
            - 4 * mp.pi * (1 + mp.log(a)) / a
        out[mp.nstr(a, 2)] = (i1, i2)
    t1 = -mp.pi ** 2 * qv
    t2 = mp.pi ** 2 * (-mp.mpf(3) / 2 + mp.euler + mp.log(qv)) * qv
    return {k: (abs(v[0] - t1), abs(v[1] - t2)) for k, v in out.items()}


def main():
    print("W5 stage D7 part 6: E_SE^B in coordinate space (triplet states)")
    ok1, ok2, ok3, ok3_neg = kernel_identities()
    check("(P1 - P2)^2 = q^2 + 4 p.p'", ok1)
    check("P1.P2 = (P^2 - q^2 - 4 p.p')/4", ok2)
    check("(P1.q)(P2.q)/q^2 = (P^i P^j/4 - p'^i p^j) T^ij/q^2 - q^2/4 + P^2/12 - p.p'/3", ok3)
    check("negative control: with P^2/4 in place of P^2/12 it fails", not ok3_neg)
    check("T^ij/q^2 -> (delta^ij r^2 - 3 r^i r^j)/(4 pi r^5): -d_i d_j (1/(4 pi r)) away from r = 0", tensor_transform_check())
    ok_coul, ok_r2, ok_r4, ok_lnr4, c4, d4 = power_formula()
    check("power formula c(nu) at nu = -1 gives 4 pi (1/r -> 4 pi/q^2) and at nu = -2 gives 2 pi^2 (1/r^2 -> 2 pi^2/q)",
          ok_coul and ok_r2)
    check("exact: 1/r^4 -> c(-4) q = -pi^2 q", ok_r4, c4)
    check("exact: ln r/r^4 -> (c'(-4) - c(-4) ln q) q = pi^2 (-3/2 + gamma + ln q) q", ok_lnr4, d4)
    errs = radial_limits()
    e6, e8 = errs["1.0e-6"], errs["1.0e-8"]
    check("numerical (estimate): app:Fourier's subtracted 1/r^4 integral at q = 1.7 -> -pi^2 q, error falls with a",
          e8[0] < mp.mpf("1e-6") and e8[0] < e6[0], {k: mp.nstr(v[0], 3) for k, v in errs.items()})
    check("numerical (estimate): app:Fourier's subtracted ln r/r^4 integral at q = 1.7 -> pi^2 (-3/2 + gamma + ln q) q, "
          "error falls with a", e8[1] < mp.mpf("1e-5") and e8[1] < e6[1], {k: mp.nstr(v[1], 3) for k, v in errs.items()})

    ours = json.loads((HERE / "d7_sum.json").read_text())["E_SE_B"]
    chi0 = sp.sympify(json.loads((HERE / "d7_matching.json").read_text())["chi0"])
    loc = {"chi0": CHI0, "h2": H2}

    def c(blk):
        v = ours[blk]
        return sp.expand((sp.sympify(v["constant"], locals=loc) + sp.sympify(v["L"]) * L
                          + sp.sympify(v["lnlambda"]) * LNLAM).subs(CHI0, chi0))

    s1s2 = 2
    cD, cq, cc, ct = c("(P1-P2)^2"), c("q^2"), c("P1.P2"), c("(P1.q)(P2.q)/q^2")
    sD, sc, sq = c("s1s2 (P1-P2)^2"), c("s1s2 P1.P2"), c("s1s2 q^2")
    # q-independent kernels in units of p.p' (P^2 -> 0, q^2 -> -2 p.p'); (P1.q)(P2.q)/q^2's local part -q^2/4 - p.p'/3
    local = {"(P1-P2)^2": (1, 4), "q^2": (1, 0), "P1.P2": (-sp.Rational(1, 4), -1), "(P1.q)(P2.q)/q^2": (-sp.Rational(1, 4), -sp.Rational(1, 3))}
    pdp = 0
    for coef, key in ((cD, "(P1-P2)^2"), (cq, "q^2"), (cc, "P1.P2"), (ct, "(P1.q)(P2.q)/q^2"),
                      (s1s2 * sD, "(P1-P2)^2"), (s1s2 * sc, "P1.P2"), (s1s2 * sq, "q^2")):
        a_q2, a_pp = local[key]
        pdp += coef * (a_q2 * (-2) + a_pp)
    pdp = sp.expand(pdp)
    # the traceless tensor kernels of (P1.q)(P2.q)/q^2 -> (1/(4 pi)) (delta r^2 - 3 r r)/r^5
    PP = sp.expand(ct / 4 / (4 * sp.pi))          # x P^i P^j (delta^ij r^2 - 3 r^i r^j)/r^5
    pp_ = sp.expand(-ct / (4 * sp.pi))            # x p^i (delta^ij r^2 - 3 r^i r^j)/r^5 p^j
    # the q block, pi (A + B ln q) q with ln q in atomic units
    vq, vs = ours["piq"], ours["s1s2 piq"]
    A = sp.expand(c("piq") + s1s2 * c("s1s2 piq") + sp.sympify(vq["lnalpha"]) * LNA)
    B = sp.expand(sp.sympify(vq["lnq"]) + s1s2 * sp.sympify(vs["lnq"]))
    r4 = sp.expand((-A - B * (sp.Rational(3, 2) - GAMMA)) / sp.pi)
    lnr4 = sp.expand(B / sp.pi)
    check("h2 (E_2) enters only the 1/r^4 coefficient, as -h2/pi",
          all(not x.has(H2) for x in (pdp, PP, pp_, lnr4)) and sp.expand(r4.coeff(H2) + 1 / sp.pi) == 0)
    check("chi0 enters only through the q block", all(not x.has(CHI0) for x in (pdp, PP, pp_, r4, lnr4)))
    check("ln(lambda) enters only through lnLambda_eps in every coordinate coefficient",
          all(sp.expand(x.coeff(LNLAM) + 2 * x.coeff(L)) == 0 for x in (pdp, PP, pp_, r4)))
    res_ops = {
        "p delta^3(r) p": str(pdp),
        "P^i P^j (delta^ij r^2 - 3 r^i r^j)/r^5": str(PP),
        "p^i (delta^ij r^2 - 3 r^i r^j)/r^5 p^j": str(pp_),
        "1/r^4": str(r4),
        "ln r/r^4": str(lnr4),
    }
    print("E_SE^B in coordinate space (atomic units, alpha^7 m pulled out; triplet states):")
    for k, v in res_ops.items():
        print(f"    {k}: {v}")
    ok = all(c_["pass"] for c_ in CHECKS)
    print(f"{sum(c_['pass'] for c_ in CHECKS)} of {len(CHECKS)} checks pass")
    res = {
        "stage": "W5 D7 part 6: E_SE^B in coordinate space (triplet states)",
        "units": "atomic units, alpha^7 m pulled out; r = r1 - r2, p = (p1 - p2)/2, P = p1 + p2; "
                 "L = 2 ln(alpha^-2) - 2 ln 2; lnalpha = ln(alpha); gamma_E = "
                 "Euler's constant; h2 = E_2's coefficient (H_2 = pi alpha^3 h2 q, not used); chi0 from d7_matching.json; "
                 "1/r^4 and ln r/r^4 as PYP21r's subtracted distributions (app:Fourier), valid on triplet states",
        "chi0_used": str(chi0),
        "operators": res_ops,
        "checks": CHECKS,
        "all_checks_pass": ok,
    }
    (HERE / "d7_coord.json").write_text(json.dumps(res, indent=1) + "\n")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
