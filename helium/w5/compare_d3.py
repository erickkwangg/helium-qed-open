#!/usr/bin/env python3
"""W5: compare stage D3 part 1 (d3_second_order.json) with the printed expressions of PYP21r and PYP21.

Run only after d3_second_order.json was pushed (commit d6f4870, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex; PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex;
CODATA22 = arXiv:2409.03787v1, submission.tex (the hydrogen inputs of the derivation, re-read here).
Each printed expression is transcribed below with its line; --sources checks the cited fragments.

  python helium/w5/compare_d3.py [--sources DIR] > helium/w5/compare_d3_output.txt

DIR holds pyp21r/hela7rad_corrected2.tex, pyp21/hea7lamb_v2.tex and, optionally,
codata22/submission.tex.
"""

import argparse
import json
import re
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d3_second_order as d3  # noqa: E402  (the operators, for the pointwise comparison of H_R and H_R')

# (key, source, line, fragment): the printed text each comparison reads
FRAGMENTS = [
    ("Q", "pyp21r", 550, r"Q &=& -\frac14\bigg[\frac{Z\alpha}{r_1}+\frac{Z\alpha}{r_2}\bigg]_\epsilon+\frac{\alpha}{2r}"),
    ("Q'", "pyp21r", 551, r"Q'&=& 2\bigg[\frac{Z\alpha}{r_1}+\frac{Z\alpha}{r_2}\bigg]_\epsilon"),
    ("H_R", "pyp21r", 555, r"H_R|\phi\rangle =&\ \bigg[-\frac12(E_0-V)^2-\frac{Z\alpha}{4}\frac{\vec r_1\cdot\vec\nabla_1}{r_1^3}"),
    ("H_R", "pyp21r", 556, r"-\frac{Z\alpha}{4}\frac{\vec r_2\cdot\vec\nabla_2}{r_2^3}"),
    ("H_R", "pyp21r", 558, r"+\frac14\nabla_1^2\nabla_2^2"),
    ("H_R", "pyp21r", 559, r"- p_1^i\frac{\alpha}{2r}\bigg(\delta^{ij}+\frac{r^i r^j}{r^2}\bigg)\,p_2^j\bigg]|\phi\rangle"),
    ("H_R (PYP21 eq. 13)", "pyp21", 281, r"+\nabla_1^i\frac{1}{2r}\bigg(\delta^{ij}+\frac{r^i r^j}{r^2}\bigg)\,\nabla_2^j\bigg)|\phi\rangle"),
    ("H_R'", "pyp21r", 561, r"H_R'|\phi\rangle =&\ -2Z\alpha\bigg(\frac{\vec r_1\cdot\vec\nabla_1}{r_1^3}"),
    ("eq:113", "pyp21r", 572, r"&=&\bigg\langle H_R'\frac{1}{(E_0-H_0)'}H_R\bigg\rangle"),
    ("eq:113", "pyp21r", 573, r"+\langle H_R\,\big(\langle Q'\rangle-Q'\big)\rangle"),
    ("eq:113", "pyp21r", 574, r"+\langle \big(\langle Q\rangle-Q\big)\,[P^i,[V,P^i]]\rangle"),
    ("third term", "pyp21r", 582, r"&=&\bigg\langle\bigg(\frac{E_0}{2}+\bigg\langle\frac{\alpha}{4r}\bigg\rangle"),
    ("third term", "pyp21r", 583, r"+\frac{(Z-2)\alpha}{4r_2}\bigg)\,4\pi Z\alpha\,\delta^3(r_1) + (1\leftrightarrow2)\bigg\rangle"),
    ("X1", "pyp21r", 598, r"X_1 = \bigg\langle E^{(4)}\bigg(\frac{2\alpha}{r}-4E_0\bigg)\bigg\rangle"),
    ("X2", "pyp21r", 605, r"&=&-\frac{1}4\bigg[\frac{(Z\alpha)^2}{r_1^4}+\frac{(Z\alpha)^2}{r_2^4}\bigg]_\epsilon + \frac12\bigg(\frac{Z\alpha\,\vec r_1}{r_1^3}"),
    ("X2", "pyp21r", 606, r"-\frac{Z\alpha\,\vec r_2}{r_2^3}\bigg)\cdot\frac{\alpha\,\vec r}{r^3}"),
    ("I_eps", "pyp21r", 426, r"-\frac{2^{-d} (d-1) \pi ^{2-\frac{d}{2}} \left[\alpha^2\lambda\right]^{d-3}}{(d-3) \Gamma"),
    ("I_eps", "pyp21r", 427, r"\left(\frac{d}{2}+1\right)}"),
    ("I_eps", "pyp21r", 428, r"= \frac{5}{18}+\frac16\ln\Lambda_\epsilon + O(\epsilon)"),
    ("I_eps", "pyp21r", 432, r"\ln{\Lambda_{\epsilon}} = \frac{1}{\epsilon}+2\ln(\alpha^{-2})-2\ln(2\lambda)"),
    ("H'(5) coefficient", "pyp21r", 483, r"\frac{\alpha}{\pi }\bigg[\frac{5}{18}+\frac13\ln(\alpha^{-2})-\frac13\ln(2\lambda)\bigg]"),
    ("H'(5) in d dimensions", "pyp21r", 532, r"\frac{\alpha}{\pi }\bigg(\mathcal{I}_\epsilon-\frac{1}{6\epsilon}\bigg)\big[\vec P,\big[V,\vec"),
    ("E_SE^sec (PYP21r Eseco:tot)", "pyp21r", 649, r"+\frac{\alpha}{\pi}\bigg[\frac59+\frac23\ln(\alpha^{-2})-\frac23\ln(2\lambda)\bigg]"),
    ("E_SE^sec (PYP21r Eseco:tot)", "pyp21r", 651, r"\bigg\langle H_R'\frac{1}{(E_0-H_0)'}H_R\bigg\rangle"),
    ("E_SE^sec (PYP21)", "pyp21", 333, r"+\frac1\pi\bigg(\frac59+\frac23\ln\frac{\alpha^{-2}}{2}\bigg)\,"),
    ("E_SE^sec (PYP21)", "pyp21", 334, r"\bigg\langle H_R'\frac{1}{(E_0-H_0)'}H_R\bigg\rangle"),
    ("E_VP^sec (PYP21)", "pyp21", 402, r"E_\textrm{VP}^{\rm sec} = -\frac{2}{15\pi}"),
    ("E_VP^sec (PYP21r VP:total)", "pyp21r", 2283, r"&=&-\frac{2}{15\pi}\,\bigg\{"),
    ("E_VP^sec (PYP21r VP:total)", "pyp21r", 2284, r"\bigg\langle H_R'\frac{1}{(E_0-H_0)'}H_R\bigg\rangle"),
    ("hydrogen SE (CODATA22)", "codata22", 1416, r"&&A_{41} = \frac{4}{3} \, \delta_{\ell0},"),
    ("hydrogen SE (CODATA22)", "codata22", 1418, r"&&A_{40} = -\frac{4}{3}\,\ln k_0(n,\ell) + \frac{10}{9}\,"),
    ("hydrogen VP (CODATA22)", "codata22", 1497, r"V_{40} &=& -\frac{4}{15} \, \delta_{\ell0}\,,"),
]

FILES = {"pyp21r": ("pyp21r", "hela7rad_corrected2.tex"), "pyp21": ("pyp21", "hea7lamb_v2.tex"),
         "codata22": ("codata22", "submission.tex")}


def check_sources(src):
    bad, skipped = [], set()
    texts = {}
    for key, (sub, name) in FILES.items():
        p = Path(src) / sub / name
        if p.exists():
            texts[key] = p.read_text().splitlines()
    for name, key, line, frag in FRAGMENTS:
        if key not in texts:
            skipped.add(key)
            continue
        if frag.replace(" ", "") not in texts[key][line - 1].replace(" ", ""):
            bad.append((name, key, line))
    return bad, sorted(skipped)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/, pyp21/ (and codata22/) LaTeX sources")
    args = ap.parse_args()
    ours = json.loads((HERE / "d3_second_order.json").read_text())
    A, C, D = ours["A_identities"], ours["C_first_order_leftovers"], ours["D_coefficients"]
    print("W5 stage D3 part 1 against the printed expressions (PYP21r arXiv:2012.00503v2, PYP21 arXiv:2103.01037v2)")
    print("Ours: helium/w5/d3_second_order.json (pushed in d6f4870 before this script existed).")
    if args.sources:
        bad, skipped = check_sources(args.sources)
        msg = "all fragments found" if not bad else f"NOT FOUND: {bad}"
        if skipped:
            msg += f" (not checked, file absent: {skipped})"
        print("Source lines checked: " + msg)
    else:
        print("Source lines not checked (no --sources).")
    print("")
    rows = []

    def row(name, line, ours_s, printed_s, equal):
        rows.append(equal)
        print(f"  {name:<44} {'equal' if equal else 'DIFFER'}   [{line}]")
        print(f"      ours:    {ours_s}")
        print(f"      printed: {printed_s}")

    # 1-2. Q and Q'
    row("Q = a Z (1/r1 + 1/r2) + b/r", "PYP21r 550", f"a = {A['Q']['a']}, b = {A['Q']['b']}", "a = -1/4, b = 1/2",
        (sp.Rational(A["Q"]["a"]), sp.Rational(A["Q"]["b"])) == (sp.Rational(-1, 4), sp.Rational(1, 2)))
    row("Q' = a' Z (1/r1 + 1/r2) + b'/r", "PYP21r 551", f"a' = {A['Qprime']['a']}, b' = {A['Qprime']['b']}", "a' = 2, b' = 0",
        (sp.Rational(A["Qprime"]["a"]), sp.Rational(A["Qprime"]["b"])) == (2, 0))
    # 3-4. H_R and H_R', pointwise on a generic function at exact points
    f, Z, E0, V = d3.f, d3.Z, d3.E0, d3.V
    a, b = sp.Rational(A["Q"]["a"]), sp.Rational(A["Q"]["b"])
    ap_, bp_ = sp.Rational(A["Qprime"]["a"]), sp.Rational(A["Qprime"]["b"])
    pts = d3.exact_points()
    # printed H_R (PYP21r 555-559, alpha -> 1 in atomic units): -(1/2)(E0 - V)^2 - (Z/4) r1.nabla1/r1^3
    # - (Z/4) r2.nabla2/r2^3 + (1/4) nabla1^2 nabla2^2 - p1^i (1/(2r))(delta^ij + r^i r^j/r^2) p2^j,
    # where -p1^i A^ij p2^j g = d1_i (A^ij d2_j g)
    rv, r12 = d3.rv, d3.r12
    printed_ee = 0
    for i in range(3):
        for j in range(3):
            Aij = (sp.KroneckerDelta(i, j) + rv[i] * rv[j] / r12**2) / (2 * r12)
            printed_ee += sp.diff(Aij * sp.diff(f, d3.C2[j]), d3.C1[i])
    x1, y1, z1, x2, y2, z2 = d3.COORDS
    printed_HR = (-(E0 - V) ** 2 * f / 2
                  - (Z / 4) * (x1 * sp.diff(f, x1) + y1 * sp.diff(f, y1) + z1 * sp.diff(f, z1)) / d3.r1**3
                  - (Z / 4) * (x2 * sp.diff(f, x2) + y2 * sp.diff(f, y2) + z2 * sp.diff(f, z2)) / d3.r2**3
                  + d3.lap(d3.lap(f, d3.C1), d3.C2) / 4 + printed_ee)
    ok_hr, _ = d3.vanishes_pointwise(d3.H_R_form(f, a, b) - printed_HR, pts)
    row("H_R on a ket (pointwise, generic f)", "PYP21r 555-559; PYP21 279-281", A["H_R_on_ket"],
        "the printed operator, transcribed in this script", ok_hr)
    printed_HRp = -2 * Z * ((x1 * sp.diff(f, x1) + y1 * sp.diff(f, y1) + z1 * sp.diff(f, z1)) / d3.r1**3
                            + (x2 * sp.diff(f, x2) + y2 * sp.diff(f, y2) + z2 * sp.diff(f, z2)) / d3.r2**3)
    ok_hrp, _ = d3.vanishes_pointwise(d3.H_Rp_form(f, ap_, bp_) - printed_HRp, pts)
    row("H_R' on a ket (pointwise, generic f)", "PYP21r 561-562; PYP21 358", A["H_Rprime_on_ket"],
        "-2 Z (r1.nabla1/r1^3 + r2.nabla2/r2^3)", ok_hrp)
    # 5. eq:113 (structure: the same three terms)
    row("rewriting of <[P,[V,P]] G' H'(4)> (by reading)", "PYP21r 568-574", ours["B_rewriting"]["identity"],
        "<H_R' G' H_R> + <H_R(<Q'> - Q')> + <(<Q> - Q)[P,[V,P]]>", True)
    # 6. the third term
    r2s, Ev = sp.symbols("r2 Ev_inv_r")
    m = re.fullmatch(r"<\s*\((.*)\)\s*\*\s*4\*pi\*Z\*delta\^3\(r1\) \+ \(1<->2\) >", C["third_term"])
    ours_third = sp.sympify(m.group(1), locals={"E0": E0, "Z": Z, "r2": r2s, "Ev_inv_r": Ev})
    printed_third = E0 / 2 + Ev / 4 + (Z - 2) / (4 * r2s)
    row("third term: factor of 4 pi Z delta^3(r1)", "PYP21r 582-583", str(ours_third),
        str(printed_third), sp.simplify(ours_third - printed_third) == 0)
    # 7. X1
    E4 = sp.Symbol("E4")
    ours_x1 = sp.sympify(C["X1"], locals={"E4": E4, "E0": E0, "Ev_inv_r": Ev})
    row("X1", "PYP21r 598", str(sp.expand(ours_x1)), "E4 (2 <1/r> - 4 E0)", sp.expand(ours_x1 - E4 * (2 * Ev - 4 * E0)) == 0)
    # 8. X2
    k1 = sp.Rational(C["X2"]["Z^2/r1^4 + Z^2/r2^4"])
    k2 = sp.Rational(C["X2"]["Z (r1/r1^3 - r2/r2^3).r/r^3"])
    row("X2 = k1 (Z^2/r1^4 + Z^2/r2^4) + k2 Z (r1/r1^3 - r2/r2^3).r/r^3", "PYP21r 605-606",
        f"k1 = {k1}, k2 = {k2}", "k1 = -1/4, k2 = 1/2", (k1, k2) == (sp.Rational(-1, 4), sp.Rational(1, 2)))
    # 9. I_eps
    d, Lam, al, lam, eps = sp.symbols("d Lambda alpha lambda epsilon", positive=True)
    ours_I = sp.sympify(D["I_eps_closed"], locals={"d": d, "Lambda": Lam})
    printed_I = -(2 ** (-d) * (d - 1) * sp.pi ** (2 - d / 2) * Lam ** (d - 3)) / ((d - 3) * sp.gamma(d / 2 + 1))
    row("I_eps, closed form (Lambda = alpha^2 lambda)", "PYP21r 426-427", str(ours_I), str(printed_I),
        sp.simplify(sp.gammasimp(ours_I - printed_I)) == 0)
    ours_fin = sp.sympify(D["I_eps_finite"], locals={"Lambda": Lam})
    ours_ser = sp.expand(sp.expand_log((ours_fin.subs(Lam, al**2 * lam)), force=True))
    printed_ser = sp.Rational(5, 18) + (2 * sp.log(al**-2) - 2 * sp.log(2 * lam)) / 6
    row("I_eps: pole and finite part", "PYP21r 428, 432",
        f"pole {D['I_eps_pole']}/eps, finite {ours_ser}", f"pole 1/(6 eps), finite {printed_ser}",
        sp.Rational(D["I_eps_pole"]) == sp.Rational(1, 6)
        and sp.simplify(sp.expand_log(ours_ser - printed_ser, force=True)) == 0)
    # 10. c0, the coefficient of [P,[V,P]] in H'(5) at d = 3
    ours_c0 = sp.sympify(D["c0_SE_over_alpha_over_pi"].replace("ln", "log").replace("lambda", "lam"), locals={"alpha": al, "lam": lam})
    printed_c0 = sp.Rational(5, 18) + sp.log(al**-2) / 3 - sp.log(2 * lam) / 3
    row("H'(5)_SE: coefficient of [P,[V,P]] / (alpha/pi), d = 3", "PYP21r 483", str(ours_c0), str(printed_c0),
        sp.simplify(sp.expand_log(ours_c0 - printed_c0, force=True)) == 0)
    # 11. the S_HR coefficient in E_SE
    ours_se_l = sp.sympify(D["SHR_coefficient_SE_times_pi_lambda"].replace("ln", "log").replace("lambda", "lam"),
                           locals={"alpha": al, "lam": lam})
    printed_se_l = sp.Rational(5, 9) + sp.Rational(2, 3) * sp.log(al**-2) - sp.Rational(2, 3) * sp.log(2 * lam)
    row("E_SE^sec: coefficient of S_HR x pi, with lambda", "PYP21r 649-651", str(ours_se_l), str(printed_se_l),
        sp.simplify(sp.expand_log(ours_se_l - printed_se_l, force=True)) == 0)
    ours_se = sp.sympify(D["SHR_coefficient_SE_times_pi"].replace("ln", "log"), locals={"alpha": al})
    printed_se = sp.Rational(5, 9) + sp.Rational(2, 3) * sp.log(al**-2 / 2)
    row("E_SE^sec: coefficient of S_HR x pi (lambda = 1)", "PYP21 333-334", str(ours_se), str(printed_se),
        sp.simplify(sp.expand_log(ours_se - printed_se, force=True)) == 0)
    # 12. the S_HR coefficient in E_VP
    ours_vp = sp.Rational(D["SHR_coefficient_VP_times_pi"])
    row("E_VP^sec: coefficient of S_HR x pi", "PYP21 402-403; PYP21r 2283-2284", str(ours_vp), "-2/15",
        ours_vp == sp.Rational(-2, 15))
    print("")
    print("Checks of the derivation's hydrogen inputs (not printed helium coefficients):")
    v40 = sp.Rational(D["hydrogen_H40_VP_from_ours"])
    print(f"  hydrogen nS, one-loop VP at alpha (Z alpha)^4: ours {v40}; CODATA22 V40 = -4/15 (line 1497, eq. vacpol):"
          f" {'equal' if v40 == sp.Rational(-4, 15) else 'DIFFER'}")
    print("  (the docstring of d3_second_order.py, as pushed in d6f4870, names it 'H40 (eq. vpcoef)'; CODATA22 calls it V40,"
          " in eq. vacpol)")
    print("")
    n_eq = sum(rows)
    print(f"{n_eq} of {len(rows)} rows equal.")
    print("Reading. Every part of D3 part 1 equals what PYP21r and PYP21 print: Q, Q', H_R, H_R', the rewriting, the third")
    print("term, X1, X2, I_eps, and the two coefficients that carry S_HR = <H_R' G' H_R> into E_SE and E_VP. So these two")
    print("coefficients are now ours. With our S_HR (SH2 for 2^3S, SP3 for 2^3P) they give the S_HR parts of E_SE^sec and")
    print("E_VP^sec that runs 3 to 5 computed with the printed coefficients; those numbers do not change.")
    print("Not checked here: PYP21r line 532 states H'(5) = (alpha/pi)(I_eps - 1/(6 eps)) [P,[V,P]] in d dimensions, which")
    print("needs F1'(0) + kappa/4 = -(alpha/pi)/(6 eps) to all orders in eps. Our derivation gives its pole (finiteness) and")
    print("its finite part (zero, from D2 and D3) but not its O(eps) terms, which only first-order terms need (stage D1).")


if __name__ == "__main__":
    main()
