#!/usr/bin/env python3
"""Task W3, step 2: E_L1, E_L2, E_L3 of a hydrogen-like 1s state under rule H (helium/w3/NOTES.md section 4).

All numbers are **estimates**. This docstring fixes the details of rule H before any row is computed
(the rule itself was pushed in 011f65f; what is added here was written before the first run of this script,
after the response functions of hydrogen_el.py had been looked at for five values of k).

Rows. For Z in {1, 2}: k P_Li(k) (i = 1, 2, 3; hydrogen_el.responses) at the nodes of Gauss-Legendre rules on the
panels
    low:   0, 1/2, 1, 2, 5, 10
    high:  10, 20, 50, 100, 200, 500, ..., 10^6              (K_TOP = 10^6)
Settings: (order 40, 256 bits) is the finest; (order 32, 256 bits) and (order 40, 128 bits) are its two steps.

Finite part, YPP18's K form (labels eqL1, eqL2, eqL3), c_1 = c_3 = 2/(3 pi), c_2 = 4/(3 pi):
    E_Li = c_i { int_0^K k P_Li dk + int_K^K_TOP w_i dk + int_K_TOP^oo w_i dk
                 - [G K^3/3 + F K^2/2 + A K + 2 B sqrt(K) + (C/2) ln^2 K + D ln K] },
    w_i = k P_Li - (G k^2 + F k + A + B/sqrt(k) + C ln k/k + D/k),
with the constants of hydrogen_el.constants(Z): exact, A, F, G from our own large-k expansion and B, C, D from
YPP18's formulas in the one-electron limit.

Tail beyond K_TOP: w_i is fitted on the nodes of the finest setting in the panels from k = 2000 up, by least
squares in x = k^(-1/2), L = ln k, with the forms of YPP18 lines 526-530:
    i = 1:     w = sum_{j=3}^{J} x^j sum_{p=0}^{j-2} a_jp L^p,          J = 8   (27 terms)
    i = 2, 3:  w = sum_{j=3}^{J} x^j (a_j0 + [j even] a_j1 L),          J = 12  (15 terms)
and each term is integrated in closed form. "The tail fit loses its last term" means J -> J - 1.

Check C5 (free fit): the same points and forms with G, F (i = 3 only), A, B, C, D free. A constant is
"reproduced" if |fit - exact| <= max(10 |fit(J) - fit(J-1)|, 1e-10 max(1, |exact|)). If any constant of a part
is not reproduced, that part has no value under this rule.

Value and u (rule H): the value is K = 10 at the finest setting with the full fit; u is the sum of the absolute
changes when (i) K -> 100, (ii) the order goes to 32, (iii) J -> J - 1, (iv) the precision goes to 128 bits; never
below 1e-12. E_L = E_L1 + E_L2 + E_L3 with u added linearly (rule R2).

Run:  python helium/w3/hydrogen_el_rule.py --Z 1 --jobs 4     (about 5 minutes on four cores; Z = 2 is faster)
Output: helium/w3/hydrogen_el_Z<Z>.json and .txt. Rows are cached in --cache (not in the repository).
"""
import argparse
import json
import math
import pathlib
import sys
import time
from multiprocessing import Pool

import mpmath as mp
from flint import arb, ctx

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hydrogen_el as hel  # noqa: E402

LOW_EDGES = ["0", "0.5", "1", "2", "5", "10"]
HIGH_EDGES = ["10"] + [str(m * 10**e) for e in range(1, 6) for m in (2, 5, 10)]
K_TOP = 10**6
FIT_FROM = 2000
SETTINGS = {"finest": (40, 256), "order": (32, 256), "prec": (40, 128)}
K_VALUES = (10, 100)
J_MAX = {1: 8, 2: 12, 3: 12}
DIGITS = 80


def _nodes(order, prec):
    ctx.prec = prec
    return [arb.legendre_p_root(order, j, weight=True) for j in range(order)]


def _point(task):
    Z, kstr, prec = task
    ctx.prec = prec
    k = arb(kstr)
    r = hel.responses(Z, k)
    return [(k * r["P_L%d" % i]).str(DIGITS, radius=False) for i in (1, 2, 3)] + [
        max(float((k * r["P_L%d" % i]).rad()) for i in (1, 2, 3))
    ]


def rows(Z, order, prec, jobs, cache):
    """k P_Li at every node; cached as JSON. Returns list of panels: (a, b, [(k, weight, [kP1, kP2, kP3])])."""
    path = pathlib.Path(cache) / ("rows_Z%d_n%d_p%d.json" % (Z, order, prec))
    if path.exists():
        return json.loads(path.read_text())
    nodes = _nodes(order, prec)
    ctx.prec = prec
    panels, tasks = [], []
    edges = [(LOW_EDGES[i], LOW_EDGES[i + 1]) for i in range(len(LOW_EDGES) - 1)]
    edges += [(HIGH_EDGES[i], HIGH_EDGES[i + 1]) for i in range(len(HIGH_EDGES) - 1)]
    for a, b in edges:
        A, B = arb(a), arb(b)
        pts = []
        for x, w in nodes:
            k = (A + B) / 2 + (B - A) / 2 * x
            pts.append([k.str(DIGITS, radius=False), ((B - A) / 2 * w).str(DIGITS, radius=False)])
            tasks.append((Z, pts[-1][0], prec))
        panels.append([a, b, pts])
    hel.derive()
    with Pool(jobs) as pool:
        res = pool.map(_point, tasks, chunksize=1)
    it = iter(res)
    worst = 0.0
    for _, _, pts in panels:
        for p in pts:
            v = next(it)
            p.append(v[:3])
            worst = max(worst, v[3])
    out = {"Z": Z, "order": order, "prec": prec, "worst_radius": worst, "panels": panels}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out))
    return out


def _consts(Z):
    c = hel.constants(Z)
    return {i: {n: mp.mpf(str(hel.sp.N(v, DIGITS))) for n, v in c[i].items()} for i in c}


def _asym(c, k):
    return c["G"] * k * k + c["F"] * k + c["A"] + c["B"] / mp.sqrt(k) + (c["C"] * mp.log(k) + c["D"]) / k


def _bracket(c, K):
    K = mp.mpf(K)
    return (c["G"] * K**3 / 3 + c["F"] * K**2 / 2 + c["A"] * K + 2 * c["B"] * mp.sqrt(K)
            + c["C"] / 2 * mp.log(K) ** 2 + c["D"] * mp.log(K))


def _tail_terms(i, J):
    """(j, p) of the fit form: x^j L^p."""
    if i == 1:
        return [(j, p) for j in range(3, J + 1) for p in range(j - 2, -1, -1)]
    return [(j, p) for j in range(3, J + 1) for p in ((1, 0) if j % 2 == 0 else (0,))]


def _tail_integral(j, p, T):
    """int_T^oo k^(-j/2) ln(k)^p dk, j >= 3."""
    s = mp.mpf(j) / 2 - 1
    val = mp.mpf(0)
    fac = mp.mpf(1)
    for q in range(p, -1, -1):  # sum_q p!/q! ln^q T / s^(p-q+1)
        val += fac * mp.log(T) ** q / s ** (p - q + 1)
        fac *= q
    return T ** (-s) * val


def _lsq(cols, rhs):
    """Least squares with column scaling. cols: list of lists (one per unknown)."""
    n, m = len(cols), len(rhs)
    scale = [max(abs(v) for v in col) for col in cols]
    M = mp.matrix(m, n)
    for a in range(n):
        for b in range(m):
            M[b, a] = cols[a][b] / scale[a]
    sol, res = mp.qr_solve(M, mp.matrix(rhs))
    return [sol[a] / scale[a] for a in range(n)], res


def fits(data, Z, i, J):
    """Tail fit (constants fixed) and free fit (constants free) of part i on the points k >= FIT_FROM."""
    c = _consts(Z)[i]
    pts = [(mp.mpf(k), mp.mpf(v[i - 1])) for a, b, ps in data["panels"] if mp.mpf(a) >= FIT_FROM for k, w, v in ps]
    terms = _tail_terms(i, J)
    hi = [[k ** (-mp.mpf(j) / 2) * mp.log(k) ** p for k, _ in pts] for j, p in terms]
    # tail fit of w, weighted by k^(3/2)
    wt = [k ** mp.mpf("1.5") for k, _ in pts]
    cols = [[col[b] * wt[b] for b in range(len(pts))] for col in hi]
    rhs = [(v - _asym(c, k)) * wt[b] for b, (k, v) in enumerate(pts)]
    a_tail, res_tail = _lsq(cols, rhs)
    tail = sum(a * _tail_integral(j, p, mp.mpf(K_TOP)) for a, (j, p) in zip(a_tail, terms))
    # free fit of k P
    names = (["G", "F"] if i == 3 else []) + ["A", "B", "C", "D"]
    lead = {"G": [k * k for k, _ in pts], "F": [k for k, _ in pts], "A": [mp.mpf(1) for _ in pts],
            "B": [1 / mp.sqrt(k) for k, _ in pts], "C": [mp.log(k) / k for k, _ in pts], "D": [1 / k for k, _ in pts]}
    a_free, res_free = _lsq([lead[n] for n in names] + hi, [v for _, v in pts])
    return {"tail": tail, "tail_coeffs": dict(zip(["x^%d L^%d" % t for t in terms], a_tail)),
            "tail_residual": res_tail, "free": dict(zip(names, a_free[: len(names)])), "free_residual": res_free,
            "npoints": len(pts)}


def integrals(data, Z):
    """Per part: int_0^K k P dk and int_K^K_TOP w dk for K in K_VALUES."""
    mp.mp.prec = data["prec"] if data["prec"] >= 256 else 256
    cs = _consts(Z)
    out = {}
    for i in (1, 2, 3):
        c = cs[i]
        for K in K_VALUES:
            low = mid = mp.mpf(0)
            for a, b, ps in data["panels"]:
                if mp.mpf(b) <= K:
                    low += sum(mp.mpf(w) * mp.mpf(v[i - 1]) for k, w, v in ps)
                else:
                    mid += sum(mp.mpf(w) * (mp.mpf(v[i - 1]) - _asym(c, mp.mpf(k))) for k, w, v in ps)
            out[(i, K)] = (low, mid)
    return out


def assemble(Z, jobs, cache, log=print):
    mp.mp.prec = 256
    cs = _consts(Z)
    pref = {1: 2 / (3 * mp.pi), 2: 4 / (3 * mp.pi), 3: 2 / (3 * mp.pi)}
    data, ints = {}, {}
    for name, (order, prec) in SETTINGS.items():
        t0 = time.time()
        data[name] = rows(Z, order, prec, jobs, cache)
        ints[name] = integrals(data[name], Z)
        log("rows %-7s order %d, %d bits: %.0f s, worst radius %.1e" % (name, order, prec, time.time() - t0,
                                                                        data[name]["worst_radius"]))
    mp.mp.prec = 256
    result = {"Z": Z, "rule": "H (helium/w3/NOTES.md section 4; details in this script's docstring)",
              "label": "estimates", "K_TOP": K_TOP, "settings": SETTINGS, "parts": {}}
    for i in (1, 2, 3):
        c = cs[i]
        J = J_MAX[i]
        f_full, f_less = fits(data["finest"], Z, i, J), fits(data["finest"], Z, i, J - 1)

        def E(name, K, tail):
            low, mid = ints[name][(i, K)]
            return pref[i] * (low + mid + tail - _bracket(c, K))

        value = E("finest", 10, f_full["tail"])
        steps = {
            "K_to_100": abs(E("finest", 100, f_full["tail"]) - value),
            "order_to_32": abs(E("order", 10, f_full["tail"]) - value),
            "fit_J_minus_1": abs(pref[i] * (f_less["tail"] - f_full["tail"])),
            "prec_to_128": abs(E("prec", 10, f_full["tail"]) - value),
        }
        u = max(sum(steps.values()), mp.mpf("1e-12"))
        c5, ok = {}, True
        for n, fit in f_full["free"].items():
            tol = max(10 * abs(fit - f_less["free"][n]), mp.mpf("1e-10") * max(1, abs(c[n])))
            good = abs(fit - c[n]) <= tol
            ok = ok and good
            c5[n] = {"exact": mp.nstr(c[n], 25), "fit": mp.nstr(fit, 25), "fit_minus_exact": mp.nstr(fit - c[n], 5),
                     "fit_J_step": mp.nstr(fit - f_less["free"][n], 5), "tolerance": mp.nstr(tol, 5),
                     "reproduced": bool(good)}
        low, mid = ints["finest"][(i, 10)]
        result["parts"]["E_L%d" % i] = {
            "value": mp.nstr(value, 20) if ok else None, "u": mp.nstr(u, 3) if ok else None,
            "steps": {k_: mp.nstr(v, 3) for k_, v in steps.items()},
            "pieces_K10": {"low": mp.nstr(low, 25), "mid": mp.nstr(mid, 25), "tail": mp.nstr(f_full["tail"], 25),
                           "bracket": mp.nstr(_bracket(c, 10), 25), "prefactor": mp.nstr(pref[i], 25)},
            "tail_fit": {"J": J, "points": f_full["npoints"], "residual": mp.nstr(f_full["tail_residual"], 3),
                         "leading": {k_: mp.nstr(v, 15) for k_, v in list(f_full["tail_coeffs"].items())[:3]}},
            "check_C5": c5, "free_fit_residual": mp.nstr(f_full["free_residual"], 3),
            "constants": {n: mp.nstr(v, 25) for n, v in c.items()},
        }
        result["_num"] = result.get("_num", {})
        result["_num"][i] = (value, u, ok)
    num = result.pop("_num")
    if all(num[i][2] for i in num):
        result["E_L"] = {"value": mp.nstr(sum(num[i][0] for i in num), 20), "u": mp.nstr(sum(num[i][1] for i in num), 3)}
    else:
        result["E_L"] = {"value": None, "u": None}
    return result


def report(result):
    Z = result["Z"]
    lines = ["W3 step 2: relativistic Bethe logarithm of the hydrogen-like 1s state, Z = %d (estimates; rule H)" % Z,
             "atomic units, alpha^7 m dropped; cut at k = 1 a.u. (YPP18's convention)", ""]
    for name, p in result["parts"].items():
        lines.append("%s = %s   u = %s" % (name, p["value"], p["u"]))
        lines.append("   steps: " + ", ".join("%s %s" % kv for kv in p["steps"].items()))
        lines.append("   pieces (K = 10): " + ", ".join("%s %s" % (k_, v[:22]) for k_, v in p["pieces_K10"].items()))
        lines.append("   tail fit: J = %d, %d points, residual %s; free-fit residual %s"
                     % (p["tail_fit"]["J"], p["tail_fit"]["points"], p["tail_fit"]["residual"], p["free_fit_residual"]))
        for n, c in p["check_C5"].items():
            lines.append("   C5 %s: exact %s, fit - exact %s (tolerance %s) %s"
                         % (n, c["exact"][:22], c["fit_minus_exact"], c["tolerance"],
                            "reproduced" if c["reproduced"] else "NOT reproduced"))
    lines.append("")
    lines.append("E_L = E_L1 + E_L2 + E_L3 = %s   u = %s" % (result["E_L"]["value"], result["E_L"]["u"]))
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--Z", type=int, default=1)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--cache", default="/tmp/w3_hydrogen_rows")
    args = ap.parse_args()
    result = assemble(args.Z, args.jobs, args.cache)
    (HERE / ("hydrogen_el_Z%d.json" % args.Z)).write_text(json.dumps(result, indent=1) + "\n")
    text = report(result)
    (HERE / ("hydrogen_el_Z%d.txt" % args.Z)).write_text(text)
    print(text)


if __name__ == "__main__":
    main()
