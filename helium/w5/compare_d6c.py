#!/usr/bin/env python3
"""W5: compare stage D6 part 2 (d6_e1_e16.json) with PYP21r's E_1, E_3, E_4, E_7 + E_8, E_15, E_16.

Run only after d6_e1_e16.json was pushed (commit feefed4, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex. Transcribed by hand (m = 1; the momentum
representation has electron 1 absorb k = q, p1' = p1 + q, p2' = p2 - q; P1 = p1 + q/2, P2 = p2 - q/2):
  the vertices used as input by d6_e1_e16.py (eq. trafo3): lines 289, 291-292, 295-296, 303-304
  E_1    integrand  lines 1300, 1302: -(e^2/4) kappa (s1s2/d) int 1/k^2 <[p2^2/2, [e^{ikr}, p1^2/2]]> + (1<->2)
         result     line 1311:  H_1 = -(alpha^2/3) s1s2 (P1.q)(P2.q)/q^2
  E_3    integrand  lines 1371-1373: (e^2/32) kappa (s1s2/d) int <{p2^2, e^{ikr}}> + h.c. + (1<->2)
         statement  lines 1376-1377: proportional to {p2^2, delta^d(r)}, so E_3 = 0 on triplets
  E_4    integrand  lines 1401-1405: (e^2/16) kappa (s1s2/d) int 1/k^2 <(1/4){p2,{p2, k^2 e^{ikr}}}
                        - delta_perp^ij/(d-1) p2^i k^2 e^{ikr} p2^j - p2^k k^k k^m e^{ikr} p2^m> + h.c. + (1<->2)
         result     lines 1409-1411: H_4 = alpha^2 s1s2 [ (P1-P2)^2/24 + P1.P2/12 - [(P1-P2).q]^2/(24 q^2)
                        + q^2/24 - (P1.q)(P2.q)/(12 q^2) ]
  E_7+8  integrand  lines 1458-1461: -(3e^2/32) kappa (s1s2/d) int 1/k^2 <[p2^2/2, [{e^{ikr}, p1^i}, p2^i]]>
                        + h.c. + (1<->2)
         result     line 1465:  H_7 + H_8 = alpha^2 (s1s2/2) (P1.q)(P2.q)/q^2
  E_15   integrand  lines 1691-1693: (e^2/32) kappa int delta_perp^ij <{p1^i, e^{ikr}} p2^j> + h.c. + (1<->2)
         result     line 1694:  alpha^2 [ P1.P2/2 - (P1.q)(P2.q)/(2 q^2) ]
  E_16   integrand  lines 1723-1725: -(e^2/32) kappa int 1/k^2 <[p2^2, {p1^i, [p1^i, e^{ikr}]}]> + (1<->2)
         result     line 1726:  (alpha^2/2) (P1.q)(P2.q)/q^2
  kappa             line 1306: kappa = (alpha/pi)[1/2 + 2 eps]
Rules for a kernel: an operator X between plane waves; e^{ikr} = e^{ik(r1 - r2)}; [A, B] and {A, B} as
products of kernels; h.c. adds K(P1, P2, -q)^*; (1 <-> 2) adds K(P2, P1, -q).

  python helium/w5/compare_d6c.py [--sources DIR] > helium/w5/compare_d6c_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d6_e1_e16 as d62  # noqa: E402
import d6_e9_e11 as d6  # noqa: E402

R = sp.Rational
KAP = d6.KAP
DSYM = d62.DSYM

FRAGMENTS = [
    ("vertex: magnetic", 289, r"\frac{e}{4\,m}\,(1+\kappa)\,\sigma^{ij}\,B^{ij}"),
    ("vertex: spin-orbit a", 291, r"-\frac{e}{8\,m^2}\,(1+2\,\kappa)\,"),
    ("vertex: spin-orbit b", 292, r"\left[\vec\nabla\cdot\vec E+\sigma^{ij}\,\{E^i,\pi^j\}\right]"),
    ("vertex: p^2 magnetic a", 295, r"& +\frac{e}{16\,m^3}\left[\left(1+\frac\kappa2\right)\,\{p^2\,,\,\sigma^{ij}\,B^{ij}\}+"),
    ("vertex: p^2 magnetic b", 296, r"4\,\kappa\,p^k\,\sigma^{ki}\,B^{ij}\,p^j + \kappa\,\vec p\,\,\sigma\cdot B\,\vec p\right]"),
    ("vertex: time derivative a", 303, r"- \frac{e\,\kappa}{16 m^3} \,"),
    ("vertex: time derivative b", 304, r"\{\pi^k, \partial_{t}E^k + \nabla^i\,B^{ik}\} + \ldots,\\"),
    ("E_1 a", 1300, r"E_1 =&\  -\frac{e^2}{4}\kappa\, \frac{\sigma_1\cdot\sigma_2}{d}\int \frac{d^dk}{(2\pi)^d k^2}"),
    ("E_1 b", 1302, r"\langle\phi|\bigg[\frac{p_2^2}{2}\bigg[e^{{\rm i}\vec{k}\cdot\vec{r}},\frac{p_1^2}{2}\bigg]\bigg]|\phi\rangle + (1\leftrightarrow2)\,."),
    ("kappa", 1306, r"\kappa = \frac{\alpha}{\pi}\bigg[\frac12+2\epsilon\bigg]\,,"),
    ("H_1", 1311, r"H_1 = -\frac{\alpha^2}{3}\sigma_1\cdot\sigma_2\,\frac{(\vec P_1\cdot \vec q)(\vec P_2\cdot \vec q)}{q^2}\,."),
    ("E_3 a", 1371, r"&=& \frac{e^2}{32}\kappa\frac{\sigma_1\cdot\sigma_2}{d}\int\frac{d^dk}{(2\pi)^d}"),
    ("E_3 b", 1372, r"\langle\phi|\bigl\{p_2^2,e^{{\rm i}\vec{k}\cdot\vec{r}}\bigr\}\,|\phi\rangle"),
    ("E_3 c", 1373, r"+\textrm{h.c.} + (1\leftrightarrow2)"),
    ("E_3 statement a", 1376, r"This expression is proportional to $\{p_2^2,\delta^d(r)\}$, which vanishes for"),
    ("E_3 statement b", 1377, r"triplet states. Therefore, $E_3 = 0\,$."),
    ("E_4 a", 1401, r"\frac{e^2}{16}\kappa\frac{\sigma_1\cdot\sigma_2}{d}\int\frac{d^dk}{(2\pi)^d \,k^2}"),
    ("E_4 b", 1402, r"\langle\phi|\frac14\{\vec p_2,\{\vec p_2,k^2\,e^{{\rm i}\vec{k}\cdot\vec{r}}\}\}"),
    ("E_4 c", 1403, r"-\frac{\delta_\perp^{ij}(k)}{(d-1)}\,p_2^i\,k^2\,e^{{\rm i}\vec{k}\cdot\vec{r}}\,p_2^j"),
    ("E_4 d", 1404, r"-p_2^k\,k^k k^m  \,e^{{\rm i}\vec{k}\cdot\vec{r}}\,p_2^m\,|\phi\rangle"),
    ("E_4 e", 1405, r"+\textrm{h.c.} + (1\leftrightarrow2)\,.\nonumber\\"),
    ("H_4 a", 1409, r"H_4 = \alpha^2\sigma_1\cdot\sigma_2\bigg(\frac{1}{24}(\vec P_1-\vec P_2)^2+\frac{1}{12}\vec P_1\cdot\vec P_2"),
    ("H_4 b", 1410, r"-\frac{1}{24}\frac{[(\vec P_1-\vec P_2)\cdot\vec q]^2}{q^2}+\frac{1}{24}q^2"),
    ("H_4 c", 1411, r"-\frac{1}{12}\frac{(\vec P_1\cdot \vec q)(\vec P_2\cdot \vec q)}{q^2}\bigg)\,."),
    ("E_7+8 a", 1458, r"&=& -\frac{3e^2}{32}\kappa\,\frac{\sigma_1\cdot\sigma_2}{d}\int\frac{d^dk}{(2\pi)^d \,k^2}"),
    ("E_7+8 b", 1459, r"\langle\phi|\,\bigg[\frac{p_2^2}{2},\,"),
    ("E_7+8 c", 1460, r"\bigg[\{e^{{\rm i}\vec{k}\cdot\vec{r}},p_1^i\},p_2^i\bigg]\bigg]\,|\phi\rangle"),
    ("E_7+8 d", 1461, r"+\textrm{h.c.}+ (1\leftrightarrow2)\,."),
    ("H_7+H_8", 1465, r"H_7+H_{8}  = \alpha^2\frac{\sigma_1\cdot\sigma_2}{2}\frac{(\vec P_1\cdot\vec q)(\vec P_2\cdot\vec q)}{q^2}"),
    ("E_15 a", 1691, r"&=& \frac{e^2}{32}\kappa\int\frac{d^dk}{(2\pi)^d }\delta_\perp^{ij}(k)"),
    ("E_15 b", 1692, r"\langle\phi|\big\{ p_1^i, e^{{\rm i}\vec k\cdot\vec r} \big\}"),
    ("E_15 c", 1693, r"p_2^j\,|\phi\rangle +\textrm{h.c.}+ (1\leftrightarrow2)"),
    ("H_15", 1694, r" = \alpha^2\bigg\langle\frac12\vec P_1\cdot\vec P_2 -\frac12\frac{(\vec P_1\cdot \vec q)(\vec P_2\cdot \vec q)}{q^2}\bigg\rangle\,."),
    ("E_16 a", 1723, r"&=&-\frac{e^2}{32}\kappa \int\frac{d^dk}{(2\pi)^d k^2}\langle\phi|"),
    ("E_16 b", 1724, r"\big[p_2^2,\{p^i_1, [p_1,e^{{\rm i}\vec k\cdot\vec r}]\}\big]|\phi\rangle"),
    ("E_16 c", 1725, r"+(1\leftrightarrow2)"),
    ("H_16", 1726, r"= \frac{\alpha^2}{2}\bigg\langle\frac{(\vec P_1\cdot \vec q)(\vec P_2\cdot \vec q)}{q^2}\bigg\rangle\,."),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


# ------------------------------------------------------------------------------------------------
# the printed integrands as kernels (U/e^2), in explicit dimension d


def printed_kernels(d):
    P1, P2, q, p1, p1f, p2, p2f = d62.kin(d)
    dot = d62.dot
    q2 = dot(q, q)
    T = lambda v: dot(v, v) / 2  # noqa: E731
    perp = lambda i, j: (1 if i == j else 0) - q[i] * q[j] / q2  # noqa: E731

    def hc(K):
        Kr = K.subs(KAP, sp.Symbol("kr", real=True))
        flipped = Kr.subs({x: -x for x in q}, simultaneous=True)
        return sp.conjugate(flipped).subs(sp.Symbol("kr", real=True), KAP)

    def swap12(K):
        sub = {}
        for k in range(d):
            sub[P1[k]] = P2[k]
            sub[P2[k]] = P1[k]
            sub[q[k]] = -q[k]
        return K.subs(sub, simultaneous=True)

    out = {}
    # E_1: [p2^2/2, [e^{ikr}, p1^2/2]] -> (T(p2') - T(p2)) (T(p1) - T(p1'))
    k1 = -(KAP / 4) / d * (T(p2f) - T(p2)) * (T(p1) - T(p1f)) / q2
    out["E1"] = (0, sp.cancel(k1 + swap12(k1)))
    # E_3: (kappa/32)(1/d){p2^2, e^{ikr}} + h.c. + (1<->2)
    k3 = (KAP / 32) / d * (dot(p2f, p2f) + dot(p2, p2))
    k3 = k3 + hc(k3)
    out["E3"] = (0, sp.cancel(k3 + swap12(k3)))
    # E_4
    sP = [p2f[k] + p2[k] for k in range(d)]
    term1 = R(1, 4) * dot(sP, sP) * q2
    term2 = -sum(perp(i, j) * p2f[i] * p2[j] for i in range(d) for j in range(d)) * q2 / (d - 1)
    term3 = -dot(p2f, q) * dot(q, p2)
    k4 = (KAP / 16) / d * (term1 + term2 + term3) / q2
    k4 = k4 + hc(k4)
    out["E4"] = (0, sp.cancel(k4 + swap12(k4)))
    # E_7 + E_8: [p2^2/2, [{e^{ikr}, p1^i}, p2^i]] -> (T(p2') - T(p2)) sum_i (p1'^i + p1^i)(p2^i - p2'^i)
    inner = sum((p1f[i] + p1[i]) * (p2[i] - p2f[i]) for i in range(d))
    k78 = -(3 * KAP / 32) / d * (T(p2f) - T(p2)) * inner / q2
    k78 = k78 + hc(k78)
    out["E7+E8"] = (0, sp.cancel(k78 + swap12(k78)))
    # E_15: (kappa/32) delta_perp^ij {p1^i, e^{ikr}} p2^j + h.c. + (1<->2)
    k15 = (KAP / 32) * sum(perp(i, j) * (p1f[i] + p1[i]) * p2[j] for i in range(d) for j in range(d))
    k15 = k15 + hc(k15)
    out["E15"] = (sp.cancel(k15 + swap12(k15)), 0)
    # E_16: -(kappa/32)(1/k^2) [p2^2, {p1^i, [p1^i, e^{ikr}]}] + (1<->2)
    inner16 = sum((p1f[i] + p1[i]) * (p1f[i] - p1[i]) for i in range(d))
    k16 = -(KAP / 32) * (dot(p2f, p2f) - dot(p2, p2)) * inner16 / q2
    out["E16"] = (sp.cancel(k16 + swap12(k16)), 0)
    return out


def printed_H(d=3):
    """The printed results (alpha^2 units, eps -> 0) as kernels in d = 3."""
    P1, P2, q = d62.kin(d)[:3]
    dot = d62.dot
    q2 = dot(q, q)
    D = [P1[k] - P2[k] for k in range(d)]
    pq = dot(P1, q) * dot(P2, q) / q2
    return {
        "E1": (0, -R(1, 3) * pq),
        "E3": None,   # stated: proportional to {p^2, delta^d(r)}, zero on triplets
        "E4": (0, R(1, 24) * dot(D, D) + R(1, 12) * dot(P1, P2) - R(1, 24) * dot(D, q) ** 2 / q2 + R(1, 24) * q2 - R(1, 12) * pq),
        "E7+E8": (0, R(1, 2) * pq),
        "E15": (R(1, 2) * dot(P1, P2) - R(1, 2) * pq, 0),
        "E16": (R(1, 2) * pq, 0),
    }


def ours_kernel(rows, d, sub_d=True):
    """Rebuild our kernel (U/e^2 with kappa, or H) from the JSON's invariant table."""
    P1, P2, q = d62.kin(d)[:3]
    dot = d62.dot
    vecs = {"q": q, "P1": P1, "P2": P2}
    si, ss = 0, 0
    for key, coef in rows.items():
        part, rest = key.split(": ")
        inv, qpow = rest.split(" / (q.q)^")
        val = 1
        for fac in inv.strip("()").split(")("):
            a, b = fac.split(".")
            val *= dot(vecs[a], vecs[b])
        c = sp.sympify(coef, locals={"d": DSYM, "epsilon": d6.EPS})
        if sub_d:
            c = c.subs(DSYM, d)
        term = c * val / dot(q, q) ** int(qpow)
        if part == "spin_independent":
            si += term
        else:
            ss += term
    return si, ss


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d6_e1_e16.json").read_text())
    print("W5 stage D6 part 2: E_1, E_3, E_4, E_7 + E_8, E_15, E_16, ours against PYP21r (arXiv:2012.00503v2)")
    print(f"our derivation's checks all pass: {ours['all_checks_pass']}")
    rows = []
    # (a) integrands, exactly, in d = 3, 4, 5, 6 (the printed ones keep an explicit d)
    for d in (3, 4, 5, 6):
        pk = printed_kernels(d)
        for name, (psi, pss) in pk.items():
            osi, oss = ours_kernel({k: v for k, v in ours["per_row_over_e2_kappa_in_d"][name].items()}, d)
            # our table lists coefficients of kappa
            osi, oss = KAP * osi, KAP * oss
            eq = sp.simplify(sp.cancel(osi - psi)) == 0 and sp.simplify(sp.cancel(oss - pss)) == 0
            rows.append((f"{name} integrand (U/e^2) in d = {d}", "equal" if eq else "DIFFERENT"))
    # (b) the printed results at eps -> 0 (alpha^2 units, d = 3)
    ph = printed_H(3)
    P1, P2, q = d62.kin(3)[:3]
    for name, pv in ph.items():
        tab = {k: v["eps0"] for k, v in ours["H_alpha2"][name].items()}
        osi, oss = ours_kernel(tab, 3)
        if pv is None:
            # E_3: ours must be c * sigma1.sigma2 * sum_a {p_a^2, delta^d(r)} (zero on triplets)
            _, _, _, p1, p1f, p2, p2f = d62.kin(3)
            form = d62.dot(p1, p1) + d62.dot(p1f, p1f) + d62.dot(p2, p2) + d62.dot(p2f, p2f)
            ratio = sp.cancel(oss / form)
            eq = osi == 0 and ratio.free_symbols == set()
            rows.append((f"{name}: proportional to sum_a {{p_a^2, delta^d(r)}} (printed: E_3 = 0 on triplets); ours c = {ratio}",
                         "equal" if eq else "DIFFERENT"))
            continue
        psi, pss = pv
        eq = sp.simplify(sp.cancel(osi - psi)) == 0 and sp.simplify(sp.cancel(oss - pss)) == 0
        label = {"E7+E8": "H_7 + H_8"}.get(name, "H_" + name[1:])
        rows.append((f"{label} at eps -> 0 (alpha^2 units)", "equal" if eq else "DIFFERENT"))
    # (c) kappa against line 1306
    kap = d6.form_factors()[KAP]
    kser = d6.laurent(kap, 1)
    rows.append((f"kappa to O(eps): ours {kser} (alpha/pi) against 1/2 + 2 eps",
                 "equal" if sp.simplify(kser - (R(1, 2) + 2 * d6.EPS)) == 0 else "DIFFERENT"))
    for r_ in rows:
        print(f"  {r_[1]:9s}  {r_[0]}")
    n_eq = sum(1 for r_ in rows if r_[1] == "equal")
    print(f"{n_eq} of {len(rows)} rows equal")
    src = None
    if args.sources:
        bad = check_sources(args.sources)
        src = "all cited fragments found" if not bad else f"NOT FOUND: {bad}"
        print(f"source lines: {src}")
    res = {"rows": [{"what": a, "result": b} for a, b in rows], "n_equal": n_eq, "n_rows": len(rows),
           "source_check": src}
    (HERE / "compare_d6c.json").write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
