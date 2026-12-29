#!/usr/bin/env python3
"""W5: two blocks of PYP21r's total high-energy part, eq. (eq:EH), against the sum of our derived rows.

Run after all the rows it sums were pushed: H_9, H_10, H_11 (d6_e9_e11.json, commit ae75ce4), H_14
(d6_e14.json, 6e45c5c), H_1, H_3, H_4, H_7 + H_8, H_15, H_16 (d6_e1_e16.json, feefed4).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex, eq:EH (lines 1736-1757). Transcribed by hand:
  the alpha^2 block (lines 1750-1756):
     alpha^2 { -P1.P2/2 - (13/40) q^2 + (1/eps)(-(4/3) P1.P2 - (8/15) q^2)
               + s1s2 [ (P1 - P2)^2/24 + P1.P2/6 + (-13/216 - 1/(9 eps)) q^2 - [(P1 - P2).q]^2/(24 q^2) ] }
  the delta block (lines 1741, 1745-1748), inside (alpha/pi){ ... + (1<->2) }:
     -(13/40) p1 pi Z alpha delta^d(r1) p1 + (1/eps)(-(11/30)) p1 pi Z alpha delta^d(r1) p1
     + pi Z alpha delta^d(r1) [ (3/20)(E0 - V - p2^2/2) + (11/(15 eps))(E0 - V - p2^2/2) ]
The rows that make up each block follow from the paper's own rows (Table tab:Ei1 and section sec:EH):
the alpha^2 block from E_1, E_4, E_7 + E_8, E_9, E_14, E_15, E_16 (E_3 vanishes on triplets), the delta
block from E_10 and E_11. Not compared here (not derived yet): the [Z^2/r1^4]_eps and
[Z alpha r1/r1^3]_eps . [alpha r/r^3]_eps terms and the pi alpha^3 q block, which need E_2, E_5 + E_6
and E_12 + E_13 (chi).

  python helium/w5/compare_d6d.py [--sources DIR] > helium/w5/compare_d6d_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_d6c  # noqa: E402
import d6_e1_e16 as d62  # noqa: E402
import d6_e9_e11 as d6  # noqa: E402

R = sp.Rational
EPS = d6.EPS

FRAGMENTS = [
    ("eq:EH label", 1736, r"\begin{eqnarray}\label{eq:EH}"),
    ("delta block a", 1741, r"-\frac{13}{40}\vec p_1\,\pi Z\alpha\,\delta^d(r_1)\,\vec p_1"),
    ("delta block b", 1745, r"-\frac{11}{30}\vec p_1\,\pi Z\alpha\,\delta^d(r_1)\,\vec p_1\bigg)"),
    ("delta block c", 1746, r"+\pi Z\alpha\,\delta^d(r_1)\bigg[\frac{3}{20} \bigg(E_0-V-\frac{p_2^2}{2}\bigg)"),
    ("delta block d", 1747, r"+\frac{11}{15\epsilon}\bigg(E_0-V-\frac{p_2^2}{2}\bigg)\bigg]\nonumber\\"),
    ("delta block e", 1748, r"&&+(1\leftrightarrow2)\bigg\}"),
    ("alpha^2 block a", 1750, r"+\alpha^2\bigg\{- \frac12\vec P_1\cdot\vec P_2 - \frac{13}{40}q^2"),
    ("alpha^2 block b", 1751, r"+\frac1\epsilon\bigg(-\frac43\vec P_1\cdot\vec P_2-\frac{8}{15}q^2\bigg)"),
    ("alpha^2 block c", 1753, r"&&+\sigma_1\cdot\sigma_2\bigg[\frac{1}{24}(\vec P_1-\vec P_2)^2"),
    ("alpha^2 block d", 1754, r"+\frac16\vec P_1\cdot\vec P_2+"),
    ("alpha^2 block e", 1755, r"\bigg(-\frac{13}{216}-\frac{1}{9\epsilon}\bigg) q^2"),
    ("alpha^2 block f", 1756, r"-\frac{1}{24}\frac{[(\vec P_1-\vec P_2)\cdot\vec q]^2}{q^2}\bigg]\bigg\}"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def laurent_parts(c):
    """(coefficient of 1/eps, eps^0 part) of a scalar coefficient c(eps). Each coefficient is expanded on its
    own, before it multiplies its invariant (SymPy's series of the whole kernel sum dropped a 1/eps term
    in a first version of this script; see NOTES 21)."""
    ser = sp.expand(sp.series(sp.cancel(c), EPS, 0, 1).removeO())
    return sp.expand(ser.coeff(EPS, -1)), sp.expand(ser.coeff(EPS, 0))


def our_alpha2_block():
    """Our sum, as (pole, finite) kernels for the spin-independent and the sigma1.sigma2 parts."""
    P1, P2, q = d62.kin(3)[:3]
    dot = d62.dot
    q2 = dot(q, q)
    vecs = {"q": q, "P1": P1, "P2": P2}
    acc = {"si": [0, 0], "ss": [0, 0]}

    def add(part, coef, inv):
        cp, cf = laurent_parts(sp.sympify(coef, locals={"epsilon": EPS}))
        acc[part][0] += cp * inv
        acc[part][1] += cf * inv

    def inv_of(key):
        val = 1
        for fac in key.strip("()").split(")("):
            a, b = fac.split(".")
            val *= dot(vecs[a], vecs[b])
        return val

    # H_9 (alpha^2 units, exact in eps)
    h9 = json.loads((HERE / "d6_e9_e11.json").read_text())["H9_exact"]
    add("si", h9["q^2"], q2)
    add("si", h9["P1.P2"], dot(P1, P2))
    add("ss", h9["sigma1.sigma2 q^2"], q2)
    rows = ["H_9"]
    # H_14 (alpha^2 units, exact in eps; each invariant divided by q^2)
    h14 = json.loads((HERE / "d6_e14.json").read_text())["H14_over_q2"]
    for part, tab in h14.items():
        for key, v in tab.items():
            add("si" if part == "spin_independent" else "ss", v, inv_of(key) / q2)
    rows.append("H_14")
    # H_1, H_4, H_7 + H_8, H_15, H_16 (exact in eps); H_3 vanishes on triplets and is left out
    new = json.loads((HERE / "d6_e1_e16.json").read_text())["H_alpha2"]
    for name in ("E1", "E4", "E7+E8", "E15", "E16"):
        for key, v in new[name].items():
            part, rest = key.split(": ")
            inv, qpow = rest.split(" / (q.q)^")
            add("si" if part == "spin_independent" else "ss", v["exact"], inv_of(inv) / q2 ** int(qpow))
        rows.append({"E7+E8": "H_7 + H_8"}.get(name, "H_" + name[1:]))
    return acc, rows, (P1, P2, q)


def printed_alpha2_block(P1, P2, q):
    dot = d62.dot
    q2 = dot(q, q)
    D = [P1[k] - P2[k] for k in range(3)]
    si_pole = -R(4, 3) * dot(P1, P2) - R(8, 15) * q2
    si_fin = -R(1, 2) * dot(P1, P2) - R(13, 40) * q2
    ss_pole = -R(1, 9) * q2
    ss_fin = R(1, 24) * dot(D, D) + R(1, 6) * dot(P1, P2) - R(13, 216) * q2 - R(1, 24) * dot(D, q) ** 2 / q2
    return (si_pole, si_fin), (ss_pole, ss_fin)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    print("W5 stage D6: two blocks of PYP21r's eq:EH against the sum of our derived rows")
    results = []
    acc, rows, (P1, P2, q) = our_alpha2_block()
    (psp, psf), (pssp, pssf) = printed_alpha2_block(P1, P2, q)
    osp, osf = acc["si"]
    ossp, ossf = acc["ss"]
    for label, o, p in (("alpha^2 block, spin-independent, 1/eps", osp, psp),
                        ("alpha^2 block, spin-independent, eps^0", osf, psf),
                        ("alpha^2 block, sigma1.sigma2, 1/eps", ossp, pssp),
                        ("alpha^2 block, sigma1.sigma2, eps^0", ossf, pssf)):
        eq = sp.simplify(sp.cancel(o - p)) == 0
        results.append((f"{label} (sum of {', '.join(rows)})", "equal" if eq else "DIFFERENT"))
    # the delta block: H_10 and H_11 in alpha^2 units; eq:EH has (alpha/pi) pi Z alpha = alpha^2 Z
    d1 = json.loads((HERE / "d6_e9_e11.json").read_text())
    c10 = sp.sympify(d1["H10"]["coefficient_exact"], locals={"epsilon": EPS})
    c11 = sp.sympify(d1["H11"]["coefficient_exact"], locals={"epsilon": EPS})
    # H_10 = c10 {-2 (E0 - V - p2^2/2) Z delta(r1) + p1 Z delta(r1) p1}, H_11 = c11 (E0 - V - p2^2/2) Z delta(r1)
    p_pole, p_fin = laurent_parts(c10)
    u_pole, u_fin = laurent_parts(-2 * c10 + c11)
    for label, o, p in (("delta block, p1 Z delta p1, 1/eps", p_pole, -R(11, 30)),
                        ("delta block, p1 Z delta p1, eps^0", p_fin, -R(13, 40)),
                        ("delta block, (E0 - V - p2^2/2) Z delta, 1/eps", u_pole, R(11, 15)),
                        ("delta block, (E0 - V - p2^2/2) Z delta, eps^0", u_fin, R(3, 20))):
        eq = sp.simplify(o - p) == 0
        results.append((f"{label} (H_10 + H_11): ours {o}, printed {p}", "equal" if eq else "DIFFERENT"))
    for r_ in results:
        print(f"  {r_[1]:9s}  {r_[0]}")
    n_eq = sum(1 for r_ in results if r_[1] == "equal")
    print(f"{n_eq} of {len(results)} rows equal")
    print("not compared (rows not derived): the [Z^2/r1^4]_eps and cross terms, the pi alpha^3 q block (E_2, E_5 + E_6, E_12 + E_13)")
    src = None
    if args.sources:
        bad = check_sources(args.sources)
        src = "all cited fragments found" if not bad else f"NOT FOUND: {bad}"
        print(f"source lines: {src}")
    res = {"rows": [{"what": a, "result": b} for a, b in results], "n_equal": n_eq, "n_rows": len(results),
           "source_check": src}
    (HERE / "compare_d6d.json").write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
