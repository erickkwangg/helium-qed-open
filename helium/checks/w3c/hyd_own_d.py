"""W3c run 8: the large-k constant D of P_L2 for a one-electron TRIAL function, derived (NOTES.md section 16). No helium
number.

Model (run 6's hyd_cusp.py, run 7's hyd_cusp_d.py): psi = sum_i l_i exp(-c_i r) in H = p^2/2 + V, V = -Z/r, with
E = <psi|H|psi>/<psi|psi>; psi need not be an eigenstate. P_L2(k) = <a|(E - H - k)^-1|c> with c = -grad psi and
a = -(1/2) grad lap psi (delta_j for one electron), and k P_L2 = A + B/sqrt(k) + (C ln k + D)/k + O(k^-3/2 ln k).
Run 7 measured D on 12 such trial functions and found it far from appendix B's D2 evaluated on psi. The result here:

    D(psi) = { FP <a|(H - E)|c> + (gamma_E - (3/2) ln 2) 4 pi Z g^2 } / <psi|psi>,     g = -psi'(0) = sum_i l_i c_i,

    FP <a|(H - E)|c> = -(1/4) FP int |grad lap psi|^2 d^3r + FP int V a.c d^3r - E int a.c d^3r,

where FP takes the integral over r > eps and drops its 1/eps and ln eps terms (all integrals below are in closed form).

Derivation, in four steps (the code below does each; the steps marked "argued" are not code):
 1. Formal expansion: k (E - H - k)^-1 = -1 - (E - H)/k - ..., so A = -<a|c> and the 1/k coefficient would be
    <a|(H - E)|c>, which diverges at r -> 0: linearly in its kinetic part (a.c ~ -g^2/r^2, a.Tc ~ -g^2/r^4), which is
    the B/sqrt(k) term, and logarithmically in its potential part (V a.c ~ Z g^2/r^3), which is the C ln k/k term.
 2. The free resolvent part, exactly (free_part_check): with F(p) = p^6 psit(p)^2/(4 pi^2) (psit the Fourier transform),
    k P0(k) = int_0^inf F(p) k/(p^2/2 + k - E) dp. F = F2/p^2 + O(p^-4) with F2 = 16 g^2 and only even powers, so
    k P0 = A - F2 pi/(2 kappa) - [int_0^inf (p^2 F - F2) dp - 2 E A]/kappa^2 + O(kappa^-3), kappa^2 = 2(k - E): no
    constant beyond the finite part. This is checked here by the exact integral for one exponential, expanded in
    SymPy. The momentum-space finite part of <p^6> equals the coordinate one, FP int |grad lap psi|^2, for any sum of
    exponentials (momentum_fp_check; in this form, not after an integration by parts, which would add a finite boundary
    term at eps).
 3. One Coulomb potential (argued; power counting at r ~ k^-1/2, where V ~ Z sqrt(k), a ~ g k, c ~ g): its k P1 is
    (C ln k + D1)/k with D1 = FP int V a.c d^3r + gamma 4 pi Z g^2. The non-analytic part comes only from the region
    r ~ k^-1/2, where psi is a0 + a1 r + ... with a1 = -g, so the constant gamma is universal: it does not depend on psi
    beyond g. Two or more potentials give k^-3/2; the r^2 term of psi has no high-momentum tail (r^2 is smooth), and
    the r^3 term enters at k^-3/2.
 4. gamma is fixed once, by the exact 1s state, where D = Z^6 (9 - 10 ln 2 - 4 ln Z) (hyd_d2.py, appendix B read for one
    electron; run 1's rows agree to 8e-6): gamma = gamma_E - (3/2) ln 2 (SymPy, for all Z). Nothing else is fitted.

The test (table): D(psi) against the 12 trial functions of hyd_cusp_d_output.txt (6 one-exponential at Z = 1 and 2,
4 two-exponential, 2 of them with Kato's cusp exact), whose D run 7 fitted from the rows of the basis solve. An exact
eigenstate is not needed anywhere except for gamma. Estimates: the rows' D are fits (their precision about 1e-5 at Z = 1,
about 3e-3 at Z = 2, run 7); the formula's values are exact for the stated psi.

Run:  python helium/checks/w3c/hyd_own_d.py      (writes nothing; hyd_own_d_output.txt is its printout)
"""
import os
import re
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
r, eps, p = sp.symbols("r epsilon p", positive=True)
GAMMA_MATCH = sp.EulerGamma - sp.Rational(3, 2) * sp.log(2)


# ---------------------------------------------------------------------------------------------------------------------
# Step 0: the finite parts of int_eps^inf r^n exp(-s r) dr (n >= -2), as eps -> 0.

def fp_power(n, s):
    """(finite part, coefficient of 1/eps, coefficient of ln eps) of int_eps^inf r^n exp(-s r) dr."""
    if n >= 0:
        return sp.factorial(n) / s ** (n + 1), 0, 0
    if n == -1:
        return -sp.EulerGamma - sp.log(s), 0, -1
    if n == -2:
        return s * (sp.EulerGamma + sp.log(s) - 1), 1, s
    raise ValueError("r^n with n < -2 does not occur here")


def fp_rules_check():
    """The rules of fp_power against SymPy's own expansion of the exact integrals (E_1 and its integral by parts)."""
    s = sp.symbols("s", positive=True)
    out = []
    for n, exact in ((-1, sp.expint(1, s * eps)), (-2, sp.exp(-s * eps) / eps - s * sp.expint(1, s * eps))):
        fin, inv, lg = fp_power(n, s)
        rest = sp.simplify(exact - inv / eps - lg * sp.log(eps) - fin)
        out.append(sp.limit(rest, eps, 0))
    return out                                          # both must be 0


def laurent_fp(expr, s):
    """FP of int_eps^inf expr(r) exp(-s r) dr for a Laurent polynomial expr in r: (finite, 1/eps coef, ln eps coef)."""
    expr = sp.expand(expr)
    fin, inv, lg = 0, 0, 0
    for term in sp.Add.make_args(expr):
        coef, n = term.as_coeff_exponent(r)
        if coef.has(r):
            raise ValueError(f"not a Laurent monomial in r: {term}")
        f, i, l_ = fp_power(int(n), s)
        fin, inv, lg = fin + coef * f, inv + coef * i, lg + coef * l_
    return fin, inv, lg


# ---------------------------------------------------------------------------------------------------------------------
# Steps 1 and 4: the pieces of FP <a|(H - E)|c> for psi = sum_i l_i exp(-c_i r), exactly (SymPy).

def parts(ls, cs, Z):
    """Exact pieces for psi = sum l exp(-c r) (unnormalized; divide by N at the end). The radial functions, each
    without its exp(-c_i r): psi_i = l, psi'_i = -l c, lap psi_i = l (c^2 - 2c/r), (lap psi)'_i = l (2c/r^2 + 2c^2/r - c^3),
    a_r,i = -(1/2)(lap psi)'_i, c_r,i = -psi'_i (a = a_r rhat, c = c_r rhat)."""
    ls, cs, Z = [sp.sympify(x) for x in ls], [sp.sympify(x) for x in cs], sp.sympify(Z)
    comp = []
    for l_, c_ in zip(ls, cs):
        dlap = l_ * (2 * c_ / r ** 2 + 2 * c_ ** 2 / r - c_ ** 3)
        comp.append({"c": c_, "psi": l_, "dpsi": -l_ * c_, "lap": l_ * (c_ ** 2 - 2 * c_ / r), "dlap": dlap,
                     "a": -dlap / 2, "cr": l_ * c_})
    tot = {"N": 0, "T": 0, "V": 0, "p4": 0, "grad_lap2": [0, 0, 0], "aVc": [0, 0, 0], "ac": [0, 0, 0]}
    for ci in comp:
        for cj in comp:
            s = ci["c"] + cj["c"]
            w = 4 * sp.pi * r ** 2
            tot["N"] += laurent_fp(w * ci["psi"] * cj["psi"], s)[0]
            tot["T"] += laurent_fp(w * ci["dpsi"] * cj["dpsi"] / 2, s)[0]
            tot["V"] += laurent_fp(w * ci["psi"] * cj["psi"] * (-Z / r), s)[0]
            tot["p4"] += laurent_fp(w * ci["lap"] * cj["lap"], s)[0]
            for key, integrand in (("grad_lap2", w * ci["dlap"] * cj["dlap"]),
                                   ("aVc", w * ci["a"] * cj["cr"] * (-Z / r)),
                                   ("ac", w * ci["a"] * cj["cr"])):
                f, i, l_ = laurent_fp(integrand, s)
                tot[key] = [tot[key][0] + f, tot[key][1] + i, tot[key][2] + l_]
    g = sum(l_ * c_ for l_, c_ in zip(ls, cs))
    tot["g"] = g
    tot["E"] = (tot["T"] + tot["V"]) / tot["N"]
    # the divergences must be exactly the ones of step 1 (B's linear one in the kinetic part, C's log in V a.c)
    assert sp.simplify(tot["grad_lap2"][1] - 16 * sp.pi * g ** 2) == 0, "1/eps of |grad lap psi|^2"
    assert sp.simplify(tot["grad_lap2"][2]) == 0, "ln eps of |grad lap psi|^2"
    assert sp.simplify(tot["aVc"][1]) == 0, "1/eps of V a.c"
    assert sp.simplify(tot["aVc"][2] + 4 * sp.pi * Z * g ** 2) == 0, "ln eps of V a.c"
    assert sp.simplify(tot["ac"][1]) == 0 and sp.simplify(tot["ac"][2]) == 0, "a.c converges"
    tot["fp_aHc"] = -tot["grad_lap2"][0] / 4 + tot["aVc"][0] - tot["E"] * tot["ac"][0]
    return tot


def d_own(ls, cs, Z, gamma=GAMMA_MATCH):
    """psi's own D (exact SymPy expression): {FP <a|(H - E)|c> + gamma 4 pi Z g^2} / N."""
    t = parts(ls, cs, Z)
    return (t["fp_aHc"] + gamma * 4 * sp.pi * sp.sympify(Z) * t["g"] ** 2) / t["N"]


def gamma_from_exact_state():
    """Step 4: gamma from the exact 1s state, D = Z^6 (9 - 10 ln 2 - 4 ln Z), for symbolic Z."""
    Z, gam = sp.symbols("Z", positive=True), sp.symbols("gamma", real=True)
    lhs = d_own([1], [Z], Z, gamma=gam)
    sol = sp.solve(sp.Eq(lhs, Z ** 6 * (9 - 10 * sp.log(2) - 4 * sp.log(Z))), gam)
    assert len(sol) == 1
    return sp.simplify(sp.expand_log(sol[0], force=True))


def d_own_one_exponential():
    """D(psi) for psi = exp(-c r) in -Z/r, simplified: 10 c^6 - Z c^5 - 4 Z c^5 ln c - 10 Z c^5 ln 2."""
    c, Z = sp.symbols("c Z", positive=True)
    return sp.simplify(sp.expand_log(sp.expand(d_own([1], [c], Z)), force=True))


def d_f_one_exponential():
    """Appendix B's D2 read for one electron (hyd_d2.py), evaluated on psi = exp(-c r) with psi's own averages
    (hyd_cusp_d.d_formula, written in SymPy): -(E/2 - Z^2 (5 - 3 ln 2)/2) 4 Z c^3 + 2 Z^2 E c^2 - 4 Z^3 c^3 ln(2c) - Z^2 c^4."""
    c, Z = sp.symbols("c Z", positive=True)
    E = c ** 2 / 2 - Z * c
    return (-(E / 2 - Z ** 2 * (5 - 3 * sp.log(2)) / 2) * 4 * Z * c ** 3 + 2 * Z ** 2 * E * c ** 2
            - 4 * Z ** 3 * c ** 3 * sp.log(2 * c) - Z ** 2 * c ** 4)


def slope_at_exact_state():
    """d(D_own - D_f)/d rho at rho = 0 for psi = exp(-c r), rho = c^2/Z^2 - 1 (= B(psi)/B2 - 1): exact, as a function of Z."""
    c, Z = sp.symbols("c Z", positive=True)
    diff = d_own_one_exponential() - d_f_one_exponential()
    return sp.simplify(sp.expand_log((sp.diff(diff, c) / (2 * c / Z ** 2)).subs(c, Z), force=True))


def residual_split_check(ls=(1, sp.Rational(1, 2)), cs=(sp.Rational(6, 5), sp.Rational(3, 5)), Z=1):
    """The form planned for two electrons (NOTES.md section 16): since P commutes with the kinetic energy,
    (H - E) c = -grad R + (grad V) psi pointwise for r > 0, with R = (H - E) psi the trial's residual and
    grad V = Z rhat/r^2. So FP <a|(H - E)|c> = Z FP int (a.rhat) psi/r^2 d^3r - FP int a.grad R d^3r, term by term in the
    same r > eps scheme (no integration by parts). Returns (pointwise difference, simplified; FP difference): both 0."""
    ls, cs, Z = [sp.sympify(x) for x in ls], [sp.sympify(x) for x in cs], sp.sympify(Z)
    t = parts(ls, cs, Z)
    E = t["E"]
    psi = sum(l_ * sp.exp(-c_ * r) for l_, c_ in zip(ls, cs))
    cr = -sp.diff(psi, r)
    a_r = -sp.diff(sp.diff(psi, r, 2) + 2 * sp.diff(psi, r) / r, r) / 2
    hc = -(sp.diff(cr, r, 2) + 2 * sp.diff(cr, r) / r - 2 * cr / r ** 2) / 2 - Z * cr / r - E * cr   # l = 1 radial H
    R = -(sp.diff(psi, r, 2) + 2 * sp.diff(psi, r) / r) / 2 - Z * psi / r - E * psi
    pointwise = sp.simplify(hc - (Z * psi / r ** 2 - sp.diff(R, r)))
    # the two FP integrals, each as a sum over exponentials of Laurent polynomials
    total = 0
    for l1, c1 in zip(ls, cs):
        for l2, c2 in zip(ls, cs):
            s_ = c1 + c2
            a1 = (-sp.diff(sp.diff(sp.exp(-c1 * r), r, 2) + 2 * sp.diff(sp.exp(-c1 * r), r) / r, r) / 2) * l1
            p2 = l2 * sp.exp(-c2 * r)
            R2 = l2 * (-(c2 ** 2 - 2 * c2 / r) / 2 - Z / r - E) * sp.exp(-c2 * r)
            f1 = sp.expand(sp.simplify(4 * sp.pi * r ** 2 * a1 * (Z * p2 / r ** 2 - sp.diff(R2, r)) * sp.exp(s_ * r)))
            total += laurent_fp(f1, s_)[0]
    return pointwise, sp.simplify(total - t["fp_aHc"])


# ---------------------------------------------------------------------------------------------------------------------
# Step 2: the free part exactly, and the momentum-space finite part of <p^6>.

def free_part_check(c=sp.Rational(3, 2), E=sp.Rational(-2, 5)):
    """k P0(k) for psi = exp(-c r) with the free resolvent at some E: the exact p integral, expanded at large k
    (SymPy), against A - F2 pi/(2 kappa) - [FP int (p^2 F - F2) dp - 2 E A]/kappa^2 with kappa^2 = 2(k - E).
    Returns (A, B, D0) from the exact integral and the same from the formula; they must agree."""
    kap = sp.symbols("kappa", positive=True)
    F = 16 * c ** 2 * p ** 6 / (p ** 2 + c ** 2) ** 4                    # p^6 psit^2/(4 pi^2), psit = 8 pi c/(p^2+c^2)^2
    k = kap ** 2 / 2 + E
    kp0 = sp.integrate(sp.apart(F * 2 / (p ** 2 + kap ** 2), p), (p, 0, sp.oo)) * k
    x = sp.symbols("x", positive=True)                                    # x = 1/sqrt(k)
    ser = sp.series(sp.simplify(kp0.subs(kap, sp.sqrt(2 * (1 / x ** 2 - E)))), x, 0, 3).removeO()
    A_ex, B_ex, D_ex = [sp.nsimplify(sp.simplify(ser.coeff(x, n))) for n in (0, 1, 2)]
    A = sp.integrate(F, (p, 0, sp.oo))
    F2 = 16 * c ** 2
    fp = sp.integrate(sp.cancel(p ** 2 * F - F2), (p, 0, sp.oo))
    return (A_ex, B_ex, D_ex), (A, -F2 * sp.pi / (2 * sp.sqrt(2)), sp.simplify(-(fp - 2 * E * A) / 2))


def momentum_fp_check(ls, cs):
    """FP <p^6> in momentum space, int d^3p/(2 pi)^3 [p^6 psit^2 - 64 pi^2 g^2/p^2], against the coordinate FP of
    int |grad lap psi|^2 d^3r (parts). Exact (SymPy)."""
    ls, cs = [sp.sympify(x) for x in ls], [sp.sympify(x) for x in cs]
    psit = sum(8 * sp.pi * l_ * c_ / (p ** 2 + c_ ** 2) ** 2 for l_, c_ in zip(ls, cs))
    g = sum(l_ * c_ for l_, c_ in zip(ls, cs))
    integrand = sp.cancel((p ** 8 * psit ** 2 - 64 * sp.pi ** 2 * g ** 2) / (2 * sp.pi ** 2))
    mom = sp.integrate(sp.apart(integrand, p), (p, 0, sp.oo))
    coord = parts(ls, cs, 1)["grad_lap2"][0]
    return sp.nsimplify(sp.simplify(mom)), sp.simplify(coord)


# ---------------------------------------------------------------------------------------------------------------------
# The test: run 7's fitted D of 12 trial functions (hyd_cusp_d_output.txt, both tables).

def read_rows(path=os.path.join(HERE, "hyd_cusp_d_output.txt")):
    rows = []
    for line in open(path, encoding="utf-8"):
        m1 = re.match(r"c (\S+) Z (\S+)\s+rho \S+\s+D (\S+)\s+D72 (\S+)\s+D_f (\S+)", line)
        m2 = re.match(r"c \(([^)]*)\) l \(([^)]*)\) Z (\S+)\s+cusp \S+\s+E \S+\s+D (\S+)\s+D_f (\S+)", line)
        if m1:
            rows.append({"cs": [m1.group(1)], "ls": ["1"], "Z": m1.group(2), "D": m1.group(3), "D72": m1.group(4),
                         "Df": m1.group(5)})
        elif m2:
            cs = [x.strip().strip("'") for x in m2.group(1).split(",") if x.strip()]
            ls = [x.strip().strip("'") for x in m2.group(2).split(",") if x.strip()]
            rows.append({"cs": cs, "ls": ls, "Z": m2.group(3), "D": m2.group(4), "D72": None, "Df": m2.group(5)})
    return rows


def table(dps=30):
    with mp.workdps(dps):                                 # local precision: no global side effect on other code
        return _table(dps)


def _table(dps):
    out, seen = [], set()
    for row in read_rows():
        key = (tuple(row["cs"]), tuple(row["ls"]), row["Z"])
        if key in seen:                                   # the second table repeats two rows of the first
            continue
        seen.add(key)
        t = parts([sp.Rational(x) for x in row["ls"]], [sp.Rational(x) for x in row["cs"]], sp.Rational(row["Z"]))
        cusp = t["g"] / sum(sp.Rational(x) for x in row["ls"])
        dval = mp.mpf(sp.N(d_own([sp.Rational(x) for x in row["ls"]], [sp.Rational(x) for x in row["cs"]],
                                 sp.Rational(row["Z"])), dps))
        out.append({**row, "cusp": mp.mpf(sp.N(cusp, dps)), "Down": dval, "Drows": mp.mpf(row["D"]),
                    "Df_": mp.mpf(row["Df"])})
    return out


def main():
    print("W3c run 8: psi's own large-k constant D of P_L2 for one electron (hyd_own_d.py; formulas in its docstring).")
    print("No helium number. Exact unless marked; the 'rows' D are run 7's fits (hyd_cusp_d_output.txt).\n")
    print("FP rules of int_eps^inf r^n exp(-s r) dr against SymPy's expansion (n = -1, -2), remainders:", fp_rules_check())
    g = gamma_from_exact_state()
    print("gamma from the exact 1s state (all Z):", g, " = gamma_E - (3/2) ln 2:", sp.simplify(g - GAMMA_MATCH) == 0)
    print("D(psi) for psi = exp(-c r) in -Z/r:", d_own_one_exponential())
    ex, fo = free_part_check()
    print("free part, psi = exp(-3r/2), E = -2/5: (A, B, D0) from the exact integral:", ex)
    print("                                      from the formula of step 2:       ", fo)
    for ls, cs in (([1, sp.Rational(1, 2)], [sp.Rational(6, 5), sp.Rational(3, 5)]),
                   ([1, sp.Rational(5, 2)], [sp.Rational(3, 2), sp.Rational(4, 5)])):
        mom, coord = momentum_fp_check(ls, cs)
        print(f"FP <p^6>, psi = {ls} x exp(-{cs} r): momentum {mom}, coordinate {coord}, equal: "
              f"{sp.simplify(mom - coord) == 0}")
    pw, fp = residual_split_check()
    print("(H - E) c = -grad R + Z rhat psi/r^2 (two exponentials): pointwise difference", pw, "; FP difference", fp)
    sl = slope_at_exact_state()
    Zs = sp.symbols("Z", positive=True)
    print("d(D_own - D_f)/d rho at the exact state, psi = exp(-c r), rho = c^2/Z^2 - 1:", sl,
          "; at Z = 1:", sp.N(sl.subs(Zs, 1), 8), "; at Z = 2:", sp.N(sl.subs(Zs, 2), 8))
    print("\nThe test against run 7's rows (D from the basis solve, fitted on k = 1e3 to 1e7; D_f = appendix B on psi):")
    print("c's, l's, Z, cusp, D (rows), D (psi's own, this formula), rows - own, rows - D_f")
    for o in table():
        print(f"c {o['cs']} l {o['ls']} Z {o['Z']}  cusp {mp.nstr(o['cusp'], 8)}  D {o['D']}  D_own {mp.nstr(o['Down'], 10)}"
              f"  rows - own {mp.nstr(o['Drows'] - o['Down'], 3)}  rows - D_f {mp.nstr(o['Drows'] - o['Df_'], 6)}")


if __name__ == "__main__":
    main()
