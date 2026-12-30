#!/usr/bin/env python3
"""W5 stage D7 part 5: the coefficient delta of E_SE's electron-nucleus delta terms, by matching our hydrogenic
1S limit (stage D7 part 4) to the hydrogenic high-energy function F_H; and chi's finite part chi0, from the
condition that delta does not depend on Z.

Inputs:
  - our (pi/Z^6) E_SE^A(1S) without delta (d7_hydrogen_diff.json), with chi0 a symbol, L = 2 ln(alpha^-2) - 2 ln 2
    and ln(lambda);
  - F_H = (pi/Z^6) x the one-loop self-energy of He+(1S) with the cutoff Lambda, as task C8 transcribed it
    (helium/checks/c8/c8_hydrogenic.py, HEP_SE: PYP21 = arXiv:2103.01037v2 lines 679-684; it is Pachucki 1993's
    eq. 5.116 as PYP21r prints it). C8 checked it, with the low-energy part HEP_L, against A62, A61 and A60(1S)
    of CODATA 2022, YPP19 and JCP05. Imported, not retyped.

Steps. The cutoff is Lambda = alpha^2 lambda, so ln(lambda) = ln(Lambda) - 2 ln(alpha), and with the 1/eps gone
our L - 2 ln(lambda) is PYP21r's L' = -2 ln(Lambda) - 2 ln 2. The matching condition is
    F_H(ln(Z alpha), ln Lambda) = (pi/Z^6) E_SE^A(1S) + delta.
delta multiplies Z^3 <delta(r1) + delta(r2)> with a coefficient that depends on no state and on no Z, so the
ln Z terms of the two sides must agree. In our 1S value ln Z comes only from <Z^2/r^4> = 8 Z^6 (ln 2Z - 1) (the
cutoff definition), so this fixes chi0. The ln(Lambda) ln Z and ln 2 ln Z terms must then agree with no free
parameter: a check of [Z^2/r^4]'s L coefficient.

Not derived here: the paper's next step, ln(Lambda) -> ln(alpha^2) after combining delta with the
Bethe-logarithm part (PYP21r Appendix app:hydr2). It is recorded as a substitution for the comparison only.

  python helium/w5/d7_matching.py > helium/w5/d7_matching_output.txt   (writes d7_matching.json; under 2 s)
"""

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c8"))
import c8_hydrogenic as c8  # noqa: E402

Z = sp.Symbol("Z", positive=True)
L, LNLAM, CHI0 = sp.symbols("L lnlambda chi0")
LNA, LNBIG = sp.symbols("lnalpha lnLambda")      # ln(alpha), ln(Lambda)
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)})
    print(f"  [{'pass' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))


def logs_expanded(x):
    return sp.expand(sp.expand_log(sp.expand(x), force=True))


def main():
    print("W5 stage D7 part 5: delta by matching the 1S limit to F_H (C8's transcription), and chi0 from delta's Z-independence")
    ours = json.loads((HERE / "d7_hydrogen_diff.json").read_text())
    assert ours["all_checks_pass"]
    e1s = sp.sympify(ours["per_state_without_delta_over_Z6_times_pi"]["1s"],
                     locals={"Z": Z, "L": L, "lnlambda": LNLAM, "chi0": CHI0})
    e1s = logs_expanded(e1s)
    # to the cutoff Lambda = alpha^2 lambda: L = -4 ln(alpha) - 2 ln 2, ln(lambda) = ln(Lambda) - 2 ln(alpha)
    e1s_cut = logs_expanded(e1s.subs({L: -4 * LNA - 2 * sp.log(2), LNLAM: LNBIG - 2 * LNA}))
    check("our 1S value has no ln(alpha) once written with the cutoff Lambda (L' = -2 ln Lambda - 2 ln 2)",
          sp.expand(e1s_cut).coeff(LNA) == 0, sp.expand(e1s_cut).coeff(LNA))
    fh = logs_expanded((c8.HEP_SE * sp.pi / c8.Zs ** 6).subs({c8.Zs: Z}).subs(
        {c8.lnZa: sp.log(Z) + LNA, c8.lnLam: LNBIG}))
    check("F_H as imported depends only on ln(Z alpha) and ln(Lambda)", fh.free_symbols <= {Z, LNA, LNBIG},
          sorted(str(s) for s in fh.free_symbols))
    delta = logs_expanded(fh - e1s_cut)
    lnz = sp.log(Z)
    dz = sp.expand(delta.coeff(lnz))
    check("ln(Z) appears only linearly in delta", sp.expand(delta - dz * lnz).coeff(lnz) == 0
          and not sp.expand(delta - dz * lnz).has(Z))
    dz_lam = sp.expand(dz.coeff(LNBIG))
    dz_ln2 = sp.expand(sp.expand(dz - dz_lam * LNBIG).coeff(sp.log(2)))
    check("the ln(Lambda) ln Z term cancels with no free parameter", dz_lam == 0, dz_lam)
    check("the ln 2 ln Z term cancels with no free parameter", dz_ln2 == 0, dz_ln2)
    sol = sp.solve(sp.Eq(dz, 0), CHI0)
    check("delta independent of Z fixes chi0 uniquely", len(sol) == 1, sol)
    chi0 = sol[0]
    print(f"  chi0 = {chi0}")
    delta_fixed = logs_expanded(delta.subs(CHI0, chi0))
    check("with that chi0, delta has no ln Z and no Z", not delta_fixed.has(Z), delta_fixed)
    print(f"  delta = {delta_fixed}")
    # the 1S value with chi0 fixed, in the cutoff form (as PYP21r writes its eq. 1S, before delta)
    e1s_fixed = logs_expanded(e1s_cut.subs(CHI0, chi0))
    print(f"  (pi/Z^6) E_SE^A(1S) without delta, cutoff form: {e1s_fixed}")
    # recorded for the comparison only: the paper's substitution ln(Lambda) -> ln(alpha^2) (app:hydr2, not derived)
    delta_sub = logs_expanded(delta_fixed.subs(LNBIG, 2 * LNA))
    ok = all(c["pass"] for c in CHECKS)
    print(f"{sum(c['pass'] for c in CHECKS)} of {len(CHECKS)} checks pass")
    res = {
        "stage": "W5 D7 part 5: delta by matching to F_H; chi0 from delta's Z-independence",
        "units": "(pi/Z^6) x energy in alpha^7 m, atomic units; lnalpha = ln(alpha), lnLambda = ln(Lambda), "
                 "Lambda = alpha^2 lambda (PYP21r's cutoff)",
        "input_F_H": "C8's HEP_SE x pi/Z^6 (PYP21 lines 679-684), imported from helium/checks/c8/c8_hydrogenic.py",
        "F_H": str(fh),
        "E1S_without_delta_cutoff_form_chi0_symbol": str(e1s_cut),
        "chi0": str(chi0),
        "E1S_without_delta_cutoff_form": str(e1s_fixed),
        "delta": str(delta_fixed),
        "delta_after_the_papers_substitution_lnLambda_to_2_lnalpha (not derived)": str(delta_sub),
        "checks": CHECKS,
        "all_checks_pass": ok,
    }
    (HERE / "d7_matching.json").write_text(json.dumps(res, indent=1) + "\n")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
