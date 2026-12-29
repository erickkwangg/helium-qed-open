#!/usr/bin/env python3
"""W5: the one-photon vertices of PYP21r's delta H_1 on the energy shell against our Dirac amplitude
(d2_onshell_photon.json, stage D2 part 3).

Run only after d2_onshell_photon.json was pushed (before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex, eq. trafo3 (lines 287-304). Transcribed by hand
(m = 1; pi = p - e A; sigma.B = sigma^{ij} B^{ij}): the terms linear in a transverse A through 1/m^3,
    pi^2/2                      line 287
    -(e/4)(1 + kappa) sigma^{ij} B^{ij}                                   line 289
    -pi^4/8                     line 290
    -(e/8)(1 + 2 kappa)[div E + sigma^{ij} {E^i, pi^j}]                    lines 291-292
    (e/16)[(1 + kappa/2){p^2, sigma.B} + 4 kappa p^k sigma^{ki} B^{ij} p^j + kappa p sigma.B p]   lines 295-296
    -(e kappa/16) {pi^k, d_t E^k + d^i B^{ik}}                            lines 303-304
(the 1/m^4 terms of lines 300-302 start at eta^5 for a transverse field). For A = eps e^{i q.x - i omega t},
eps.q = 0, absorbed by p -> p' = p + q: B^{ij} -> i(q^i eps^j - q^j eps^i), E = -d_t A -> i omega eps,
div E = 0, d_t E^k + d^i B^{ik} -> (omega^2 - q^2) eps^k; a p on the left of the field is p', on the right
p. omega = E(p') - E(p) on the energy shell; through eta^3 only its leading (p'^2 - p^2)/2 enters.

Reading of one term. As printed, 4 kappa p^k sigma^{ki} B^{ij} p^j (line 296) has a p on each side in a
fixed order, and that operator is not Hermitian (tested below). The script compares two readings: the
literal one, with p' on the left and p on the right, and its Hermitian part, (1/2)[p'^k sigma^{ki} B^{ij} p^j +
p'^j sigma^{ki} B^{ij} p^k] in the absorption matrix element. It also checks, with D6 part 2's engine, that
E_4 (the only row that uses this vertex) is the same with either reading.

  python helium/w5/compare_d2c.py [--sources DIR] > helium/w5/compare_d2c_output.txt
"""

import argparse
import itertools
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d6_e9_e11 as d6  # noqa: E402

KAP = d6.KAP
I = sp.I
R = sp.Rational

FRAGMENTS = [
    ("pi^2/2", 287, r"\delta H_1 = &\ \frac{\vec \pi^{2}}{2\,m}  +"),
    ("magnetic", 289, r"\frac{e}{4\,m}\,(1+\kappa)\,\sigma^{ij}\,B^{ij}"),
    ("pi^4", 290, r"-\frac{\vec \pi^{\;4}}{8\,m^3}"),
    ("spin-orbit a", 291, r"-\frac{e}{8\,m^2}\,(1+2\,\kappa)\,"),
    ("spin-orbit b", 292, r"\left[\vec\nabla\cdot\vec E+\sigma^{ij}\,\{E^i,\pi^j\}\right]"),
    ("p^2 magnetic a", 295, r"& +\frac{e}{16\,m^3}\left[\left(1+\frac\kappa2\right)\,\{p^2\,,\,\sigma^{ij}\,B^{ij}\}+"),
    ("p^2 magnetic b", 296, r"4\,\kappa\,p^k\,\sigma^{ki}\,B^{ij}\,p^j + \kappa\,\vec p\,\,\sigma\cdot B\,\vec p\right]"),
    ("1/m^4 a", 300, r"+\frac{3+4\,\kappa}{64\,m^4}e\,"),
    ("1/m^4 b", 302, r"+ \frac{5\,{\rm i}\,e}{128 m^4}\,[p^2, \{\vec{p}\,,\,\vec{E}\}  ]"),
    ("time derivative a", 303, r"- \frac{e\,\kappa}{16 m^3} \,"),
    ("time derivative b", 304, r"\{\pi^k, \partial_{t}E^k + \nabla^i\,B^{ik}\} + \ldots,\\"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def printed_amplitude(d):
    """M/e from delta H_1's one-photon terms, as a spin matrix, per order: {1: M1, 3: M3}."""
    gens = d6.clifford(d)
    n = gens[0].shape[0]
    p = d6.vec("p", d)
    q = d6.vec("q", d)
    eps = d6.vec("e", d)
    pf = [p[k] + q[k] for k in range(d)]
    dot = lambda a, b: sum(x * y for x, y in zip(a, b))  # noqa: E731
    one = sp.eye(n)
    sig = {(i, j): d6.sig2(gens, i, j) for i in range(d) for j in range(d)}
    B = lambda i, j: I * (q[i] * eps[j] - q[j] * eps[i])  # noqa: E731
    sB = sum((sig[i, j] * B(i, j) for i in range(d) for j in range(d)), sp.zeros(n))
    w = (dot(pf, pf) - dot(p, p)) / 2
    sp_ = [p[k] + pf[k] for k in range(d)]
    M1 = -dot(sp_, eps) / 2 * one - (1 + KAP) / 4 * sB
    M3 = R(1, 8) * (dot(pf, pf) + dot(p, p)) * dot(sp_, eps) * one
    M3 += -(1 + 2 * KAP) / 8 * sum((sig[i, j] * I * w * eps[i] * sp_[j] for i in range(d) for j in range(d)), sp.zeros(n))
    pB = sum((sig[k, i] * pf[k] * B(i, j) * p[j] for i in range(d) for j in range(d) for k in range(d)), sp.zeros(n))
    pBh = sum((sig[k, i] * B(i, j) * (pf[k] * p[j] + pf[j] * p[k]) / 2 for i in range(d) for j in range(d)
               for k in range(d)), sp.zeros(n))
    M3 += R(1, 16) * ((1 + KAP / 2) * (dot(pf, pf) + dot(p, p)) * sB + KAP * dot(pf, p) * sB)
    M3 += -(KAP / 16) * dot(sp_, eps) * (-dot(q, q)) * one       # (omega^2 - q^2) -> -q^2 through eta^3
    lit = M3 + R(1, 16) * 4 * KAP * pB
    herm = M3 + R(1, 16) * 4 * KAP * pBh
    return gens, p, q, eps, {1: M1, 3: lit, "3h": herm, "pB": pB, "pBh": pBh}


def e4_same_with_either_reading(d):
    """E_4 by D6 part 2's engine, with the vertex 4 kappa p sigma B p literal and as its Hermitian part."""
    import d6_e1_e16 as d62
    orig = d62.vertex

    def vertex(kind, c, p_in, p_out, k, tau, dd):
        if kind != "e4h":
            return orig(kind, c, p_in, p_out, k, tau, dd)
        S0, S = orig("e4", c, p_in, p_out, k, tau, dd)
        S = dict(S)
        kp, kpo = d62.dot(k, p_in), d62.dot(k, p_out)

        def add(key, val):
            S[key] = S.get(key, 0) + val
        for i in range(dd):
            for kk in range(dd):
                for l_ in range(dd):
                    add((i, kk, l_), -c * 4 * I * p_out[kk] * k[l_] * p_in[i] / 32 + c * 4 * I * p_in[kk] * k[l_] * p_out[i] / 32)
                add((i, kk, i), c * 4 * I * p_out[kk] * kp / 32 - c * 4 * I * p_in[kk] * kpo / 32)
        return S0, S

    d62.vertex = vertex
    d62.N_TAU["e4h"], d62.POSITION_ONLY["e4h"] = 0, False
    try:
        kin = d62.kin(d)
        a = d62.both("mag", 1, "e4", KAP, 0, d, kin)
        b = d62.both("mag", 1, "e4h", KAP, 0, d, kin)
        same = sp.simplify(a[0] - b[0]) == 0 and sp.simplify(a[1] - b[1]) == 0
        P1, P2, q, p1, p1f, p2, p2f = kin
        mq = [-x for x in q]
        v1, v2 = orig("e4", KAP, p2, p2f, mq, 1, d)[1], vertex("e4h", KAP, p2, p2f, mq, 1, d)[1]
        differ = any(sp.simplify(v1.get(k_, 0) - v2.get(k_, 0)) != 0 for k_ in set(v1) | set(v2))
    finally:
        d62.vertex = orig
    return same, differ


def ours_matrix(gens, coeffs, syms):
    n = gens[0].shape[0]
    d = len(gens)
    M = sp.sympify(coeffs.get("1", "0"), locals=syms) * sp.eye(n)
    for i, j in itertools.combinations(range(d), 2):
        M += sp.sympify(coeffs.get(f"s{i}{j}", "0"), locals=syms) * d6.sig2(gens, i, j)
    return M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    ours = json.loads((HERE / "d2_onshell_photon.json").read_text())
    print("W5: delta H_1's one-photon vertices (PYP21r arXiv:2012.00503v2, trafo3) on the energy shell")
    bad = None
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)} fragments found on their lines"
              + (f"; missing: {bad}" if bad else ""))
    rows, info = [], []
    for d_str in sorted(ours["coefficients"]):
        d = int(d_str)
        gens, p, q, eps, printed = printed_amplitude(d)
        syms = {str(s): s for s in p + q + eps + [KAP]}
        sub = {eps[d - 1]: -sum(eps[k] * q[k] for k in range(d - 1)) / q[d - 1]}
        herm_test = all(sp.simplify(sp.together(x)) == 0 for x in (printed["pB"] - printed["pBh"]).subs(sub))
        info.append({"row": f"d = {d}: p'^k sigma^ki B^ij p^j (literal) equals its Hermitian part", "result": str(herm_test)})
        print(f"  info      d = {d}: the literal term equals its Hermitian part: {herm_test}")
        for order, key, label in ((1, 1, "both readings"), (3, "3h", "Hermitian reading"), (3, 3, "literal reading")):
            om = ours_matrix(gens, ours["coefficients"][d_str].get(str(order), {}), syms)
            diff = (om - printed[key]).subs(sub)
            ok = all(sp.simplify(sp.together(x)) == 0 for x in diff)
            dk = diff.applyfunc(lambda x: sp.expand(sp.together(x) * q[d - 1]).coeff(KAP, 1))
            okk = all(sp.simplify(x) == 0 for x in dk)
            d0 = diff.applyfunc(lambda x: sp.expand(sp.together(x) * q[d - 1]).coeff(KAP, 0))
            ok0 = all(sp.simplify(x) == 0 for x in d0)
            for name, val in ((f"d = {d}, eta^{order}, {label}, tree part", ok0),
                              (f"d = {d}, eta^{order}, {label}, kappa-linear part", okk),
                              (f"d = {d}, eta^{order}, {label}, whole amplitude", ok)):
                target = info if label == "literal reading" else rows
                target.append({"row": name, "result": "equal" if val else "DIFFERENT"})
                print(f"  {'equal    ' if val else 'DIFFERENT'} {name}" + ("   (info)" if target is info else ""))
        same, differ = e4_same_with_either_reading(d)
        rows.append({"row": f"d = {d}: E_4 (D6 part 2's engine) the same with either reading", "result": "equal" if same else "DIFFERENT"})
        rows.append({"row": f"d = {d}: negative control, the two vertex readings differ", "result": "equal" if differ else "DIFFERENT"})
        print(f"  {'equal    ' if same else 'DIFFERENT'} d = {d}: E_4 is the same with either reading (the vertices differ: {differ})")
    n_eq = sum(r["result"] == "equal" for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal (Hermitian reading; the literal reading's rows are listed as info)")
    res = {"rows": rows, "n_equal": n_eq, "n_rows": len(rows), "info": info,
           "source_check_missing": None if bad is None else [list(b) for b in bad],
           "source": "PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex, trafo3"}
    (HERE / "compare_d2c.json").write_text(json.dumps(res, indent=1) + "\n")
    if n_eq != len(rows) or (bad is not None and bad):
        sys.exit(1)


if __name__ == "__main__":
    main()
