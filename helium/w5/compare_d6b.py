#!/usr/bin/env python3
"""W5: compare stage D6 part 1b (d6_e14.json) with PYP21r's E_14.

Run only after d6_e14.json was pushed (commit 6e45c5c, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex, section sec:EH, subsection E_14. Transcribed by hand (m = 1):
  lines 1652-1653  the vertices -(e/8)(div E + sigma^ij {E^i, p^j}) and -(e/4) kappa (div E + sigma^ij {E^i, p^j})
  lines 1656-1660  E_14 = (e^2/32) kappa int d^dk/((2 pi)^d k^2) <(k^2 - 2 i sigma1^ij k^i p1^j) e^{i k.r}
                         (k^2 + 2 i sigma2^kl k^k p2^l)> + (1 <-> 2)
  lines 1664-1665  H_14 = alpha^2 [ q^2/8 + sigma1.sigma2 ( P1.P2/12 - (P1.q)(P2.q)/(12 q^2) ) ]

  python helium/w5/compare_d6b.py [--sources DIR] > helium/w5/compare_d6b_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d6_e14 as e14  # noqa: E402
import d6_e9_e11 as d6  # noqa: E402

R = sp.Rational
EPS = d6.EPS

FRAGMENTS = [
    ("tree vertex", 1652, r"$-\frac{e}{8}\, \big(\vec\nabla\cdot\vec E+\sigma^{ij}\,\{E_\parallel^i,p^j\}\big)$ and"),
    ("kappa vertex", 1653, r"$-\frac{e}{4}\,\kappa\, \big(\vec\nabla\cdot\vec E+\sigma^{ij}\,\{E_\parallel^i,p^j\}\big)$."),
    ("E_14 a", 1656, r"E_{14} =& \ \frac{e^2}{32}\kappa\,\int\frac{d^dk}{(2\pi)^d\,k^2}\langle\phi|\big(k^2-2{\rm i}\sigma_1^{ij}k^i p_1^j\big)"),
    ("E_14 b", 1659, r"\big(k^2+2{\rm i}\sigma_2^{kl}k^k p_2^l\big)|\phi\rangle"),
    ("E_14 c", 1660, r"+(1\leftrightarrow2)\,."),
    ("H_14 a", 1664, r"H_{14} = \alpha^2\bigg[\frac18q^2+\sigma_1\cdot\sigma_2\bigg(\frac{1}{12}\vec P_1\cdot\vec P_2"),
    ("H_14 b", 1665, r"-\frac{1}{12}\frac{(\vec P_1\cdot\vec q)(\vec P_2\cdot\vec q)}{q^2}\bigg)\bigg]\,."),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def printed_numerator_equal():
    """Our numerator (U_14 |q|^2 / e^2, a 4 x 4 spin matrix) against the printed integrand of lines 1656-1660 with
    k = q (electron 1 absorbs q): (kappa/32)(q^2 - 2 i sigma1^ij q^i p1'^j)(q^2 + 2 i sigma2^kl q^k p2^l) + (1 <-> 2);
    p1' = p1 + q stands left of e^{i k.r}, p2 right of it; the (1 <-> 2) term has electron 2 absorb -q."""
    num, (P1, P2, q) = e14.kernel_e14_d3()
    S = d6.clifford(3)
    s2 = lambda i, j: d6.sig2(S, i, j)  # noqa: E731
    p1 = [P1[k] - q[k] / 2 for k in range(3)]
    p1f = [P1[k] + q[k] / 2 for k in range(3)]
    p2 = [P2[k] + q[k] / 2 for k in range(3)]
    p2f = [P2[k] - q[k] / 2 for k in range(3)]
    q2 = sum(c ** 2 for c in q)
    I2 = sp.eye(2)

    def fac(sign, k_, p_):
        return q2 * I2 + sign * 2 * sp.I * sum((s2(i, j) * k_[i] * p_[j] for i in range(3) for j in range(3)), sp.zeros(2))

    kap = d6.KAP
    mq = [-c for c in q]
    # term as printed: electron 1 (left of e^{ikr}, final momentum), electron 2 (right, initial momentum)
    A = (kap / 32) * d6.kron(fac(-1, q, p1f), fac(+1, q, p2))
    # (1 <-> 2): electron 2 carries the first factor with its momentum transfer -q (final momentum p2'),
    # electron 1 the second with -(-q) = q ... written out: labels swapped and k -> -q for the swapped roles
    B = (kap / 32) * d6.kron(fac(+1, mq, p1), fac(-1, mq, p2f))
    diff = (num - A - B).applyfunc(sp.expand)
    return diff == sp.zeros(4)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d6_e14.json").read_text())
    print("W5 stage D6 part 1b: E_14, ours against PYP21r (arXiv:2012.00503v2, section sec:EH)")
    print(f"Ours: helium/w5/d6_e14.json (pushed in 6e45c5c before this script existed); its checks pass: {ours['all_checks_pass']}.")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("")
    rows = []

    def row(name, o, p, equal):
        rows.append({"row": name, "ours": str(o), "printed": str(p), "equal": bool(equal)})
        print(f"  {name:<62} ours {str(o):<14} printed {str(p):<14} {'equal' if equal else 'DIFFERENT'}")

    eq = printed_numerator_equal()
    row("integrand (lines 1656-1660) as a 4x4 spin matrix, k = q", "computed", "as printed", eq)
    printed = {
        ("spin_independent", "(q.q)(q.q)"): R(1, 8),
        ("sigma1.sigma2", "(q.q)(P1.P2)"): R(1, 12),
        ("sigma1.sigma2", "(q.P1)(q.P2)"): -R(1, 12),
    }
    h = ours["H14_over_q2_eps0"]
    for (part, inv), pv in printed.items():
        o = sp.sympify(h[part].get(inv, "0"))
        row(f"H_14 ({part}): coefficient of {inv}/q^2, eps -> 0", o, pv, sp.simplify(o - pv) == 0)
    extra = [(p, k) for p in h for k in h[p] if (p, k) not in printed]
    print(f"  terms of ours not in the printed H_14: {extra if extra else 'none'}")
    print("")
    n_eq = sum(r["equal"] for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal.")
    print("Not compared: our O(eps) terms of kappa (H_14 has no pole, so they drop out at d = 3).")
    (HERE / "compare_d6b.json").write_text(json.dumps({"rows": rows, "n_equal": int(n_eq), "n_rows": len(rows),
                                                       "extra_terms": [list(x) for x in extra]}, indent=1) + "\n")


if __name__ == "__main__":
    main()
