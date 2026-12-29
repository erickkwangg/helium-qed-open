#!/usr/bin/env python3
"""W5: compare stage D7 part 2a (d7_hydrogen_ops.json) with PYP21r's Appendices app:singular and app:hydr.

Run only after d7_hydrogen_ops.json was pushed (commit d0f7d70, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex: the cutoff definitions of <1/r^3> (line 2755) and
<1/r^4> (line 2760) with f(r) (line 2770); the hydrogenic nS values of Z^2/r^4 (2781), Z^3/r^3 (2783),
Z^2/r^2 (2784), p Z^2/r^2 p (2785), p pi Z delta^d p (2786) and pi Z delta^d (2787), with Psi(n) the
digamma function (2789). Each printed closed form is evaluated at n = 1 to 5 and compared exactly with
our value for that state. Each printed form has at most four free constants of its own shape, so five
states test the shape too (as in compare_d7.py's 5s row).

  python helium/w5/compare_d7b.py [--sources DIR] > helium/w5/compare_d7b_output.txt
"""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

FRAGMENTS = [
    ("<1/r^3>", 2755, r"=& \lim_{a\rightarrow0}\int_a^\infty d r \, \frac{f(r)}{r} + f(0)\,(\gamma+\ln a)"),
    ("<1/r^4>", 2760, r"\equiv& \lim_{a\rightarrow0}\int_a^\infty d r \, \frac{f(r)}{r^2} -\frac{f(0)}{a}+ f'(0)\,(\gamma+\ln a)"),
    ("f(r)", 2770, r"f(r) = \int d\Omega\, \phi^*(\vec r)\,\psi(\vec r)"),
    ("Z^2/r^4", 2781, r"&\frac{Z^2}{r^4} =\frac{8Z^6}{n^3} \bigg(-\frac53+ \frac{1}{2n}+\frac{1}{6n^2}+\gamma+\Psi(n)-\ln \frac{n}{2Z}\bigg)"),
    ("Z^3/r^3", 2783, r"&\frac{Z^3}{r^3} =\frac{4Z^6}{n^3} \bigg(\frac12- \frac{1}{2n}-\gamma-\Psi(n)+\ln \frac{n}{2Z}\bigg)"),
    ("Z^2/r^2", 2784, r"&\frac{Z^2}{r^2} =\frac{2Z^4}{n^3}"),
    ("p Z^2/r^2 p", 2785, r"&\vec p\,\frac{Z^2}{r^2}\,\vec p =Z^6\bigg(-\frac{2}{3n^5} + \frac{8}{3n^3}\bigg)"),
    ("p pi Z delta p", 2786, r"&\vec p\,\pi Z\delta^d(r)\,\vec p =0"),
    ("pi Z delta", 2787, r"&\pi Z\delta^d(r_1) =\frac{Z^4}{n^3}"),
    ("Psi", 2789, r"where $\Psi(n) = \Gamma'(n)/\Gamma(n)$"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    return [(name, line) for name, line, frag in FRAGMENTS if frag.replace(" ", "") not in text[line - 1].replace(" ", "")]


def printed(n):
    Z = sp.Symbol("Z", positive=True)
    g = sp.EulerGamma
    psi = sp.polygamma(0, n)
    lg = sp.log(sp.Integer(n) / (2 * Z))
    return {
        "Z^2/r^4": 8 * Z**6 / n**3 * (-sp.Rational(5, 3) + sp.Rational(1, 2) / n + sp.Rational(1, 6) / n**2 + g + psi - lg),
        "Z^3/r^3": 4 * Z**6 / n**3 * (sp.Rational(1, 2) - sp.Rational(1, 2) / n - g - psi + lg),
        "Z^2/r^2": 2 * Z**4 / sp.Integer(n)**3,
        "p Z^2/r^2 p": Z**6 * (-sp.Rational(2, 3) / n**5 + sp.Rational(8, 3) / n**3),
        "pi Z delta^3(r)": Z**4 / sp.Integer(n)**3,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d7_hydrogen_ops.json").read_text())
    print("W5 stage D7 part 2a: hydrogenic nS expectation values, ours against PYP21r app:singular and app:hydr (arXiv:2012.00503v2)")
    print("Ours: helium/w5/d7_hydrogen_ops.json (pushed in d0f7d70 before this script existed).")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("")
    Z = sp.Symbol("Z", positive=True)
    loc = {"Z": Z, "log": sp.log, "pi": sp.pi}
    n_eq = n_all = 0
    # definitions, by reading: ours are the printed ones (the strings in the JSON)
    d3 = ours["definitions"]["1/r^3"].startswith("lim_{a->0} [int_a^oo dr f/r + f(0)(gamma + ln a)]")
    d4 = ours["definitions"]["1/r^4"].startswith("lim_{a->0} [int_a^oo dr f/r^2 - f(0)/a + f'(0)(gamma + ln a)]")
    print(f"  cutoff definition of <1/r^3> (line 2755), by reading: {'equal' if d3 else 'DIFFER'}")
    print(f"  cutoff definition of <1/r^4> (line 2760), by reading: {'equal' if d4 else 'DIFFER'}")
    n_eq += d3 + d4
    n_all += 2
    pdp = ours["p pi Z delta^d(r) p"].startswith("0")
    print(f"  <p pi Z delta^d(r) p> = 0 (line 2786): {'equal' if pdp else 'DIFFER'}")
    n_eq += pdp
    n_all += 1
    print("")
    print("  state  operator (line)          ours - printed   result")
    lines = {"Z^2/r^4": 2781, "Z^3/r^3": 2783, "Z^2/r^2": 2784, "p Z^2/r^2 p": 2785, "pi Z delta^3(r)": 2787}
    for st in sorted(ours["states"], key=lambda k: int(k[:-1])):
        n = int(st[:-1])
        pr = printed(n)
        for key, line in lines.items():
            val = sp.sympify(ours["states"][st][key], locals=loc)
            diff = sp.simplify(sp.expand(sp.expand_log(val - pr[key], force=True)))
            eq = diff == 0
            n_eq += eq
            n_all += 1
            print(f"  {st:<5}  {key + ' (' + str(line) + ')':<24} {str(diff):<16} {'equal' if eq else 'DIFFER'}")
    print("")
    print(f"{n_eq} of {n_all} rows equal.")


if __name__ == "__main__":
    main()
