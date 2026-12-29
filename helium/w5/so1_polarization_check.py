#!/usr/bin/env python3
"""W5 run 2: a check of rule SO1's bilinear sums by R3's own code (estimates; a check, not a value).

    python helium/w5/so1_polarization_check.py > helium/w5/so1_polarization_check_output.txt

so1_spin_rows.py builds <X G Y> from the 2 x 2 matrix T of two unit operators per family. Check 1 of
rule SO1 tests one combination of T's three entries per family (x = Q, against R3's stored E_B and
E_C). This script tests the other two independently: R3's unmodified code
(helium/w2/spin_second_order.py: derive_scalar_terms and second_order, for one operator at a time)
is run on the operators Q' and Q + Q' of each family, with its own SymPy terms for them, and the
diagonal forms are compared with x'^T T x' and (x + x')^T T (x + x') from so1_spin_rows.py, on the
same small state and bases (Omega_S = 4, Omega_P = 2 and 3, quadrature order 6). With x = Q from
check 1, three linearly independent combinations determine T, so T(Q', Q) is then tested too:
T(Q', Q) = [T(Q + Q') - T(Q) - T(Q')]/2.
"""

import pathlib
import sys
import time

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import so1_spin_rows as so1  # noqa: E402
import spin_second_order as sso  # noqa: E402
from states import solve_state  # noqa: E402

OMEGA_S, OMEGA_PS, ORDER = 4, (2, 3), 6


def r3_spec(family, coeffs):
    fam = so1.FAMILIES[family]
    return {"nuclear": sp.nsimplify(coeffs[0]), "sign2": fam["sign2"], "ee": sp.nsimplify(coeffs[1]),
            "sigma": fam["sigma"], "weight": sp.Integer(1), "ee_transform": fam["ee_transform"]}


def main():
    t0 = time.time()
    ops = so1.operator_vectors()
    state = solve_state("2^3S", OMEGA_S)
    mine_rows = so1.rows_for(state, list(OMEGA_PS), ORDER, log=lambda m: None)
    worst = 0.0
    print("W5 run 2: rule SO1's bilinear forms against R3's own code on Q' and Q + Q' (estimates; a check)")
    print(f"State 2^3S at Omega_S = {OMEGA_S}; P^e bases Omega_P = {OMEGA_PS}; quadrature log_rule, order {ORDER}.")
    print("")
    for family, (q, qp) in (("3Pe", ("Q_B", "Q'_B")), ("1Pe", ("Q_C", "Q'_C"))):
        x = [sp.nsimplify(v) for v in ops[q][1]]
        xp = [sp.nsimplify(v) for v in ops[qp][1]]
        cases = {qp: xp, f"{q} + {qp}": [a + b for a, b in zip(x, xp)], q: x}
        # R3's code, one operator at a time, with its own derivation of the terms
        sso.scalar_terms.cache_clear()
        r3 = {}
        for label, coeffs in cases.items():
            name = f"W5check_{family}_{len(r3)}"
            sso.OPERATORS[name] = r3_spec(family, coeffs)
            terms = sso.derive_scalar_terms(name)
            original = sso.scalar_terms
            sso.scalar_terms = lambda n, _t=terms, _name=name, _orig=original: _t if n == _name else _orig(n)
            try:
                for op in OMEGA_PS:
                    r3[(label, op)] = float(sso.second_order(state, op, n=ORDER, names=(name,), log=lambda m: None)[name]["transformed"])
            finally:
                sso.scalar_terms = original
                del sso.OPERATORS[name]
        print(f"{family}: x({q}) = {tuple(map(str, x))}, x({qp}) = {tuple(map(str, xp))}")
        for op in OMEGA_PS:
            rows = {r["row"]: r for r in mine_rows if r["omega_P"] == op}
            wq = float([w for n, f, a, b, w in so1.ROWS if a == q and b == q][0])
            t_qq = rows["E_B check" if family == "3Pe" else "E_C check"]["transformed"] / wq
            t_pp = rows[f"{qp} diagonal"]["transformed"]
            wrow = float([w for n, f, a, b, w in so1.ROWS if n.endswith("row") and f == family][0])
            t_pq = rows[f"{family} row"]["transformed"] / wrow
            mine = {qp: t_pp, f"{q} + {qp}": t_qq + 2 * t_pq + t_pp, q: t_qq}
            for label in cases:
                d = mine[label] - r3[(label, op)]
                worst = max(worst, abs(d) / abs(r3[(label, op)]))
                print(f"   Omega_P = {op}: T({label}) so1 {mine[label]:+.14f}, R3's code {r3[(label, op)]:+.14f}, "
                      f"difference {d:+.1e}")
            pol = (r3[(f"{q} + {qp}", op)] - r3[(q, op)] - r3[(qp, op)]) / 2
            print(f"   Omega_P = {op}: T({qp}, {q}) so1 {t_pq:+.14f}; by polarization of R3's three runs {pol:+.14f}; "
                  f"difference {t_pq - pol:+.1e}")
        print("")
    print(f"Largest relative difference: {worst:.1e} ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
