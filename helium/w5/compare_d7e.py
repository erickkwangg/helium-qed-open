#!/usr/bin/env python3
"""W5: the ln(alpha) part of stage D7 part 4's normalized difference (d7_hydrogen_diff.json, pushed in 02f3d96)
against the one-loop self-energy coefficient A61 of hydrogen nS, from sources other than PYP21r.

References, as transcribed and cross-checked by task C8 (helium/checks/c8/c8_hydrogenic.py; the expressions
are imported from that script, not retyped here):
  CODATA22 = arXiv:2409.03787v1, lines 1425-1431: A61(nS) = 4 H_n + (28/3) ln 2 - 4 ln n - 601/180 - 77/(45 n^2);
  YPP19, Table tab:se (lines 312-316), the same in digamma form.

Why they must agree. In alpha^7 m, atomic units, the one-loop self-energy of hydrogen nS is
(Z^6/(pi n^3))[A61 ln((Z alpha)^-2) + ...]. PYP21r rescales its Bethe-logarithm part by alpha^2, so after the
ln(lambda) terms cancel (lambda -> 1) that part has no ln(alpha); at Z = 1 every ln(alpha^-2) of the one-loop
self-energy is in E_SE^A's L = 2 ln(alpha^-2) - 2 ln 2 terms (PYP21r lines 1889-1894 set Z = 1 for the same
reason). delta drops out of the normalized difference. So, at Z = 1,
    2 x [L coefficient of (pi/Z^6)(n^3 E(nS) - E(1S))] = A61(nS) - A61(1S).
This tests the L coefficients of E_SE^A that survive in hydrogen (S_HR's, the leftover's, [Z^2/r^4]'s and the
E0 delta term's), with our own hydrogenic values; it does not use chi, whose L coefficient is zero. Only
the ln(alpha) part is tested: the constant part of A60(nS) contains the relativistic Bethe logarithm, which
this part of E_SE does not.

  python helium/w5/compare_d7e.py > helium/w5/compare_d7e_output.txt
"""

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c8"))
import c8_hydrogenic as c8  # noqa: E402


def main():
    print("W5 stage D7 part 4: the ln(alpha) part of n^3 E(nS) - E(1S) against A61 (CODATA22, YPP19; C8's transcriptions, imported)")
    ours = json.loads((HERE / "d7_hydrogen_diff.json").read_text())
    assert ours["all_checks_pass"]
    rows = []
    for n in range(2, 6):
        d = ours["normalized_difference"][f"{n}s"]
        o = sp.expand(sp.expand_log(2 * sp.sympify(d["L"]), force=True))
        check_chi = sp.sympify(d["chi0"])   # chi enters the constant only; the L part has no chi
        for name, a61 in (("CODATA22 lines 1425-1431", c8.A61_CODATA22), ("YPP19 lines 312-316", c8.A61_YPP19)):
            ref = sp.expand(sp.expand_log(sp.expand_func(a61.subs(c8.n, n) - a61.subs(c8.n, 1)), force=True))
            ok = sp.simplify(o - ref) == 0
            rows.append({"row": f"n = {n}: 2 x L part vs A61(nS) - A61(1S), {name}", "ours": str(o), "reference": str(ref),
                         "result": "equal" if ok else "DIFFERENT"})
            print(f"  {'equal    ' if ok else 'DIFFERENT'} n = {n}, {name}: ours {o}; reference {ref}")
        assert not sp.sympify(d["L"]).has(sp.Symbol("chi0")) and check_chi is not None
    n_eq = sum(r["result"] == "equal" for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal")
    res = {"rows": rows, "n_equal": n_eq, "n_rows": len(rows),
           "references": "C8's transcriptions of CODATA22 (arXiv:2409.03787v1) and YPP19, imported from "
                         "helium/checks/c8/c8_hydrogenic.py"}
    (HERE / "compare_d7e.json").write_text(json.dumps(res, indent=1) + "\n")
    if n_eq != len(rows):
        sys.exit(1)


if __name__ == "__main__":
    main()
