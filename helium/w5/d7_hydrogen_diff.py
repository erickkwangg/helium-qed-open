#!/usr/bin/env python3
"""W5 stage D7 part 4: the one-electron limit of our E_SE^A (stage D7 part 3) for nS, n = 1 to 5, and the
normalized difference n^3 E(nS) - E(1S), which does not depend on the coefficient delta.

Inputs, all ours: E_SE^A's coefficients (d7_sum.json, with chi's finite part chi0 a symbol), the hydrogenic
S_HR(nS) (d7_hydrogen_shr.json, D7 part 1) and the hydrogenic expectation values of the first-order
operators in PYP21r's cutoff definitions of 1/r^3 and 1/r^4 (d7_hydrogen_ops.json, D7 part 2a), with
<p pi Z delta^d(r) p> = 0 in dimensional regularization (D7 part 2a).

One electron: electron 2 and the electron-electron terms are dropped. Then u1 = E0, Y1 = E0 Z^2/r^2 -
(1/2) p (Z^2/r^2) p, E4 (2<1/r> - 4 E0) = -4 E0 E4, and pi Z delta(r1)(...) keeps only its E0 term. The script
checks this reduction against D3 part 2b's separate one-electron pass (d3_x3.json, "one_electron").

Why the difference: every pure electron-nucleus delta(r) term with a state-independent coefficient, i.e.
delta Z^3 delta(r), the delta parts hidden in the d-dimensional [(Z alpha)^2/r^4]_eps and the conversion to
the cutoff definitions, is proportional to <delta(r)>_nS = Z^3/(pi n^3), so it drops out of
n^3 E(nS) - E(1S). In units of Z^6/pi (PYP21r's normalization), with the Bethe-logarithm part not included.

  python helium/w5/d7_hydrogen_diff.py > helium/w5/d7_hydrogen_diff_output.txt   (writes d7_hydrogen_diff.json)
"""

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
Z = sp.Symbol("Z", positive=True)
L, LNLAM, CHI0 = sp.symbols("L lnlambda chi0")
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)})
    print(f"  [{'pass' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))


def coef(block):
    """E_SE^A coefficient of one block: constant + L * (L part) + ln(lambda) * (its part)."""
    return sp.expand(sp.sympify(block["constant"], locals={"chi0": CHI0}) + sp.sympify(block["L"]) * L
                     + sp.sympify(block["lnlambda"]) * LNLAM)


def main():
    print("W5 stage D7 part 4: one-electron limit of E_SE^A and the normalized difference n^3 E(nS) - E(1S)")
    A = json.loads((HERE / "d7_sum.json").read_text())["E_SE_A"]
    shr = json.loads((HERE / "d7_hydrogen_shr.json").read_text())["states"]
    ops = json.loads((HERE / "d7_hydrogen_ops.json").read_text())
    check("<p pi Z delta^d(r) p> = 0 for nS (D7 part 2a)", ops["p pi Z delta^d(r) p"].startswith("0 "))
    # the one-electron operators of each helium block (per electron; the (1<->2) gives nothing more)
    E0s, Zr, Zr2, pZp, Zr4, dl, shr_s, e4s = sp.symbols("E0 Z_r Z2_r2 pZ2p Z2_r4 piZdelta S_HR E4")
    reduce_map = {
        "u1^2 Z/r1": E0s ** 2 * Zr,
        "u1 Z^2/r1^2": E0s * Zr2,
        "Y1": E0s * Zr2 - sp.Rational(1, 2) * pZp,
        "p1^2 (Z/r1) p2^2": 0,
        "p1^i (Z/r1) X^ij p2^j": 0,
        "pi Z delta(r1) E0": E0s * dl,
        "pi Z delta(r1) <1/r>": 0,
        "pi Z delta(r1)/r2": 0,
        "pi Z delta(r1) Z/r2": 0,
        "pi Z delta(r1) p2^2": 0,
        "Z^2/r1^4": Zr4,
        "N1.F": 0,
        "s1s2 N1.F": 0,
        "p1 pi Z delta(r1) p1": 0,          # <p pi Z delta^d p> = 0 for nS
        "S_HR = <H_R' G' H_R> (total)": shr_s,
        "E4 (2<1/r> - 4 E0) (total)": -4 * E0s * e4s,
    }
    check("every block of E_SE^A has a one-electron form", set(reduce_map) == set(A), set(A) ^ set(reduce_map))
    # cross-check of the leftover's reduction against D3 part 2b's separate one-electron pass
    one = json.loads((HERE / "d3_x3.json").read_text())["one_electron"]
    lo = one["leftover_d_dim"]
    theirs = (sp.sympify(lo["pi Z delta(r)"], locals={"E0": E0s}) * dl + sp.sympify(lo["[Z^2/r^4]"]) * Zr4
              + sp.sympify(lo["E0^2 Z/r"]) * E0s ** 2 * Zr + sp.sympify(lo["E0 Z^2/r^2"]) * E0s * Zr2
              + sp.sympify(lo["p Z^2/r^2 p"]) * pZp + sp.sympify(one["X1"], locals={"E0": E0s, "E4": e4s}))
    ours_left = (2 * E0s * dl - sp.Rational(1, 4) * Zr4 + reduce_map["u1^2 Z/r1"] + 2 * reduce_map["u1 Z^2/r1^2"]
                 - reduce_map["Y1"] + reduce_map["E4 (2<1/r> - 4 E0) (total)"])
    check("the helium leftover reduced to one electron = D3 part 2b's one-electron pass",
          sp.expand(theirs - ours_left) == 0, sp.expand(theirs - ours_left))
    total_op = sp.expand(sum(coef(A[k]) * v for k, v in reduce_map.items()))
    print(f"  pi E_SE^A(one electron) = {total_op}   (+ delta terms)")
    rows = {}
    for n in range(1, 6):
        st = ops["states"][f"{n}s"]
        val = {E0s: sp.sympify(st["E0"], locals={"Z": Z}), Zr2: sp.sympify(st["Z^2/r^2"], locals={"Z": Z}),
               pZp: sp.sympify(st["p Z^2/r^2 p"], locals={"Z": Z}), Zr4: sp.sympify(st["Z^2/r^4"], locals={"Z": Z}),
               dl: sp.sympify(st["pi Z delta^3(r)"], locals={"Z": Z}), e4s: sp.sympify(st["E4"], locals={"Z": Z}),
               shr_s: sp.sympify(shr[f"{n}s"]["S_HR"], locals={"Z": Z})}
        val[Zr] = -2 * val[E0s]                                        # virial theorem, <Z/r> = -2 E0
        check(f"{n}s: E0 and E4 of D7 parts 1 and 2a agree",
              sp.simplify(val[E0s] - sp.sympify(shr[f"{n}s"]["E0"], locals={"Z": Z})) == 0
              and sp.simplify(val[e4s] - sp.sympify(shr[f"{n}s"]["E4"], locals={"Z": Z})) == 0)
        rows[n] = sp.expand(sp.expand_log(total_op.subs(val) / Z ** 6, force=True))
    diff = {}
    for n in range(2, 6):
        d = sp.expand(sp.expand_log(n ** 3 * rows[n] - rows[1], force=True))
        check(f"n = {n}: ln Z cancels in the normalized difference", d.coeff(sp.log(Z)) == 0
              and not d.has(Z), d)
        diff[n] = d
    out = {}
    for n in range(2, 6):
        d = diff[n]
        lpart = sp.expand(d.coeff(L))
        lam = sp.expand(d.coeff(LNLAM))
        chi = sp.expand(d.coeff(CHI0))
        const = sp.expand(d - lpart * L - lam * LNLAM - chi * CHI0)
        check(f"n = {n}: ln(lambda) enters only through lnLambda_eps", sp.expand(lam + 2 * lpart) == 0)
        out[f"{n}s"] = {"constant": str(const), "chi0": str(chi), "L": str(lpart), "lnlambda": str(lam)}
        print(f"  n = {n}: (pi/Z^6)[n^3 E(nS) - E(1S)] = {const} + chi0 ({chi}) + L ({lpart}) + ln(lambda) ({lam})")
    ok = all(c["pass"] for c in CHECKS)
    print(f"{sum(c['pass'] for c in CHECKS)} of {len(CHECKS)} checks pass")
    res = {
        "stage": "W5 D7 part 4: one-electron limit of E_SE^A and the normalized difference n^3 E(nS) - E(1S)",
        "units": "(pi/Z^6) x energy in alpha^7 m (atomic units); L = 2 ln(alpha^-2) - 2 ln 2; the Bethe-logarithm "
                 "part and delta are not included (delta drops out of the difference)",
        "one_electron_operator_times_pi": str(total_op),
        "per_state_without_delta_over_Z6_times_pi": {f"{n}s": str(rows[n]) for n in rows},
        "normalized_difference": out,
        "checks": CHECKS,
        "all_checks_pass": ok,
    }
    (HERE / "d7_hydrogen_diff.json").write_text(json.dumps(res, indent=1) + "\n")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
