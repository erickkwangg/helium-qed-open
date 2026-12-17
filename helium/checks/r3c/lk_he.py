"""R3c (blind checker), run 15: the Bethe logarithm of helium 2³S by the integral over the photon energy k
(method and hydrogen validation: lk_hyd.py; basis: po.py). A trial driver: every number it prints is a
diagnostic or an estimate under a rule written in NOTES.md before its points.

    ln k0 = ln 2 + [D ln K0 - int_0^K0 f(k) dk + int_K0^inf (D/k - f) dk] / D,
    f(k) = <p^2>_N - k J_N(k),   J_N(k) = b^T (H - (E - k) S)^-1 b / <psi|psi>,

D = 2 pi Z <delta(r1) + delta(r2)> exact for the variational psi (a one-dimensional integral of psi at
r1 = 0, in rationals), <p^2> = <(grad1 + grad2) psi|(grad1 + grad2) psi> exact (for comparison with
<p^2>_N = b^T S^-1 b / <psi|psi>, which must lie below it). Solves in arb (flint) at PREC bits.
The tail models are lk_hyd's (the k^-3/2 term exact, c2 = -2 Z^2 D, the rest fitted below K0).

Run:  python helium/checks/r3c/lk_he.py build OMEGA_PSI OMEGA [label]   (exact matrices, stored)
      python helium/checks/r3c/lk_he.py solve OMEGA_PSI OMEGA [label]   (the k integral)
      ... solve OMEGA_PSI OMEGA LABEL PREC NODES K0S part I N, then ... combine N   (the same, split over N processes)
"""
import json
import math
import os
import sys
import time
from fractions import Fraction

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import po  # noqa: E402
from integrals import IntegralTable  # noqa: E402
from solver import Primitive  # noqa: E402

Q = flint.fmpq
PREC = 320
STEEP = ["10", "40", "160", "640", "2560"]
STEEP_DENSE = ["10", "20", "40", "80", "160", "320", "640", "1280", "2560", "5120"]   # run 15, trial T2 (6f)
STEEP_EXT = STEEP_DENSE + ["10240"]                                                    # run 15, trial T3 (6h)
# run 16, rule LK-1's density check (NOTES.md 6l): the dense ladder plus the midpoints 15 * 2^j, so neighbouring
# exponents differ by the factors 3/2 and 4/3 (about sqrt 2), over the same range 10 to 5120
STEEP_MID = ["15", "30", "60", "120", "240", "480", "960", "1920", "3840"]
STEEP_HALF = sorted(STEEP_DENSE + STEEP_MID, key=Fraction)
# run 16, trial LK-T5 (NOTES.md 6o): four exponents per octave, 10, 12, 14, 17 times 2^j (neighbouring ratios 1.17 to 1.21,
# about 2^(1/4)), from 10 to 5120
STEEP_QUARTER = sorted(STEEP_DENSE + [str(c * 2 ** j) for c in (12, 14, 17) for j in range(9)], key=Fraction)


def fq(s):
    fr = Fraction(s)
    return Q(fr.numerator, fr.denominator)


def load_psi(omega, kind="single"):
    path = os.path.join(HERE, "cache", f"2S3_{kind}_{omega}.json")
    with open(path) as fh:
        d = json.load(fh)
    prims = [Primitive(a, b, c, fq(al), fq(be)) for a, b, c, al, be in d["primitives"]]
    x = [fq(v) for v in d["x"]]
    return prims, x, fq(d["energy"]), d


def basis_lk(omega, label="T1"):
    """The trial basis: psi's pair in both orders, full to omega; steep pairs (kappa, 4/5) and (kappa, 5/2)
    with a <= 1, c <= 1, total degree <= omega - 1 (the 'P' pruning of the E'_A work).
    Run 20 (NOTES.md 8v): a label ending in 'x' is the label without it plus the steep pairs in the other order,
    (4/5, kappa) and (5/2, kappa) with b <= 1, c <= 1 (the vector on the outer electron, the steep one in an s-like
    state: the channel p1.p2 opens from the steep p-wave), kappa over the dense ladder."""
    if label.endswith("xw"):     # run 20, rule LK-M1 (NOTES.md 8x): T1dx with the steep powers to 2 (a, c; b, c)
        fs = po.po_set(omega, "5/2", "4/5") + po.po_set(omega, "4/5", "5/2")
        for kap in STEEP_DENSE:
            for other in ("4/5", "5/2"):
                fs += po.po_set(omega - 1, kap, other, max_a=2, max_c=2)
                fs += [f for f in po.po_set(omega - 1, other, kap, max_c=2) if f.b <= 2]
        return fs
    if label.endswith("x"):
        fs = basis_lk(omega, label[:-1])
        for kap in STEEP_DENSE:
            for other in ("4/5", "5/2"):
                fs += [f for f in po.po_set(omega - 1, other, kap, max_c=1) if f.b <= 1]
        return fs
    fs = po.po_set(omega, "5/2", "4/5") + po.po_set(omega, "4/5", "5/2")
    steep = (STEEP_DENSE if label.endswith("d") else STEEP_EXT if label.endswith("e")
             else STEEP_HALF if label.endswith("h") else STEEP_QUARTER if label.endswith("q") else STEEP)
    for kap in steep:
        for other in ("4/5", "5/2"):
            fs += po.po_set(omega - 1, kap, other, max_a=1, max_c=1)
    return fs


def _mono_int(m1, e1, m2, e2, tables, top):
    """Int (m1 times exp e1)(m2 times exp e2) / pi^2 for monomial dicts m1, m2 and exponent pairs e1, e2."""
    key = (e1[0] + e2[0], e1[1] + e2[1])
    if key not in tables:
        tables[key] = IntegralTable(key[0], key[1], top)
    I = tables[key].value
    tot = Q(0)
    for (p, q, s), v in m1.items():
        for (p2, q2, s2), v2 in m2.items():
            tot += v * v2 * I(p + p2, q + q2, s + s2)
    return tot


def exact_psi_terms(prims, x):
    """<psi|psi>/pi^2, D (exact rational), <p^2> (exact rational), for psi = sum x_m (chi_m - chi~_m)."""
    # norm: <psi|psi> = 2 sum x_i x_j <chi_i| chi_j - chi~_j>
    top = 2 * max(g.a + g.b + g.c for g in prims) + 12
    tables = {}
    terms = []          # (coefficient with the antisymmetry sign, primitive)
    for xm, g in zip(x, prims):
        for sgn, h in ((1, g), (-1, g.swapped())):
            terms.append((xm * sgn, h))
    norm = Q(0)
    for c1, h1 in terms:
        for c2, h2 in terms:
            norm += c1 * c2 * _mono_int({(h1.a, h1.b, h1.c): Q(1)}, (h1.alpha, h1.beta),
                                        {(h2.a, h2.b, h2.c): Q(1)}, (h2.alpha, h2.beta), tables, top)
    # D = 2 pi Z <delta(r1) + delta(r2)> = 4 pi Z <delta(r1)>; psi(0, rho, rho) = sum over terms with a = 0
    # of c rho^(b + c) exp(-beta rho); Int d^3 r2 psi(0)^2 = 4 pi Int rho^2 psi(0)^2 d rho.
    g0 = {}
    for c1, h in terms:
        if h.a == 0:
            key = (h.b + h.c, h.beta)
            g0[key] = g0.get(key, Q(0)) + c1
    rad = Q(0)
    for (n1, b1), c1 in g0.items():
        for (n2, b2), c2 in g0.items():
            n = n1 + n2 + 2
            rad += c1 * c2 * Q(math.factorial(n)) / (b1 + b2) ** (n + 1)
    # <delta(r1)> = 4 pi rad / (pi^2 norm) -> D = 4 pi Z <delta(r1)> = 16 Z rad / norm  (Z = 2)
    Z = 2
    D = 16 * Z * rad / norm
    # <p^2> = <pg|pg>, pg = x1 A + x2 B, A = psi_1/r1, B = psi_2/r2: Int (r1^2 A^2 + 2 d A B + r2^2 B^2)
    def comp(h, which):
        f = po.mono(h.a, h.b, h.c)
        if which == 1:
            return po.mul(po.d1(f, h.alpha), po.mono(-1, 0, 0))
        return po.mul(po.d2(f, h.beta), po.mono(0, -1, 0))
    p2 = Q(0)
    for c1, h1 in terms:
        A1, B1 = comp(h1, 1), comp(h1, 2)
        e1 = (h1.alpha, h1.beta)
        for c2, h2 in terms:
            A2, B2 = comp(h2, 1), comp(h2, 2)
            e2 = (h2.alpha, h2.beta)
            p2 += c1 * c2 * (_mono_int(po.mul(po.R1SQ, A1), e1, A2, e2, tables, top)
                             + _mono_int(po.mul(po.DOT, A1), e1, B2, e2, tables, top)
                             + _mono_int(po.mul(po.DOT, B1), e1, A2, e2, tables, top)
                             + _mono_int(po.mul({(0, 2, 0): Q(1)}, B1), e1, B2, e2, tables, top))
    return norm, D, p2 / norm


def _store_path(omega_psi, omega, label):
    return os.path.join(HERE, "cache", f"lk_{label}_psi{omega_psi}_om{omega}.json")


def build(omega_psi, omega, label="T1"):
    t0 = time.time()
    prims, x, E, d = load_psi(omega_psi)
    basis = basis_lk(omega, label)
    H, S = po.build_matrices(basis, 2, sign=-1, lam=1, upper_only=True)
    t1 = time.time()
    b = po.b_vector(basis, prims, x)
    t2 = time.time()
    norm, D, p2 = exact_psi_terms(prims, x)
    t3 = time.time()
    n = len(basis)
    out = {"omega_psi": omega_psi, "omega": omega, "label": label, "N": n, "E": d["energy"],
           "basis": [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis],
           "H": [[str(H[i, j]) for j in range(n)] for i in range(n)],
           "S": [[str(S[i, j]) for j in range(n)] for i in range(n)],
           "b": [str(v) for v in b], "norm": str(norm), "D": str(D), "p2": str(p2),
           "seconds": [round(t1 - t0, 1), round(t2 - t1, 1), round(t3 - t2, 1)]}
    with open(_store_path(omega_psi, omega, label), "w") as fh:
        json.dump(out, fh)
    print(f"build psi {omega_psi} omega {omega} N {n} seconds {out['seconds']} "
          f"D {float(D):.12f} p2 {float(p2):.12f}")


def load_store(omega_psi, omega, label="T1"):
    with open(_store_path(omega_psi, omega, label)) as fh:
        d = json.load(fh)
    n = d["N"]
    H = flint.fmpq_mat(n, n)
    S = flint.fmpq_mat(n, n)
    for i in range(n):
        for j in range(n):
            H[i, j] = fq(d["H"][i][j])
            S[i, j] = fq(d["S"][i][j])
    b = flint.fmpq_mat(n, 1)
    for i in range(n):
        b[i, 0] = fq(d["b"][i])
    return d, H, S, b


class Solver:
    """f(k) = <p^2>_N - k J_N(k) in arb at a given precision (bits)."""

    def __init__(self, d, H, S, b, prec=PREC):
        flint.ctx.prec = prec
        self.prec = prec
        self.E = flint.arb(fq(d["E"]))      # 40 digits of the S8 energy (its error is far below anything here)
        self.norm2 = flint.arb(fq(d["norm"]))   # <psi|psi>/pi^2 (exact_psi_terms sums the full antisymmetric psi)
        self.Ha = flint.arb_mat(H)
        self.Sa = flint.arb_mat(S)
        self.ba = flint.arb_mat(b)
        self.p2N = (self.ba.transpose() * self.Sa.solve(self.ba))[0, 0] / self.norm2

    def J(self, k):
        k = flint.arb(k)
        M = self.Ha - (self.E - k) * self.Sa
        return (self.ba.transpose() * M.solve(self.ba))[0, 0] / self.norm2

    def f(self, k):
        k = flint.arb(k)
        return self.p2N - k * self.J(k)


def _gl(n):
    mp.mp.dps = 40
    xs, ws = [], []
    for i in range(1, n + 1):
        x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf(10) ** -35:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


def _loops(D, K0s, nodes, window, npts, with_m1, fval, lk_hyd):
    """solve()'s k integral and tail fits for every K0, with f(k) from fval(r, k)."""
    r = {"Z": 2, "D": D}
    xs, ws = _gl(nodes)
    res_all = {}
    for K0 in K0s:
        smax = mp.log(1 + mp.mpf(K0))
        low = mp.mpf(0)
        for x, w in zip(xs, ws):
            s = smax * (x + 1) / 2
            k = mp.expm1(s)
            low += w * smax / 2 * (1 + k) * fval(r, k)
        res = {"low": mp.nstr(low, 20)}
        # M1 (the ln k / k^2 coefficient free) only from run 16, as a diagnostic of the fixed -2 Z^2 D of M2 to M4
        for model in (("M1", "M2", "M3", "M4") if with_m1 else ("M2", "M3", "M4")):
            t, c = lk_hyd.tail(r, K0, model, window=window, npts=npts, fval=fval)
            v = mp.log(2) + (D * mp.log(mp.mpf(K0)) - low + t) / D
            res[model] = {"lnk0": mp.nstr(v, 15), "coef": [mp.nstr(z, 8) for z in c]}
        res_all[f"K{K0}"] = res
    return res_all


def _part_path(omega_psi, omega, label, prec, nodes, K0s, i, n):
    tagK = "_K" + "-".join(str(k) for k in K0s)
    return os.path.join(HERE, "cache", f"lkpart_{label}_psi{omega_psi}_om{omega}_p{prec}_n{nodes}{tagK}_{i}of{n}.json")


def solve(omega_psi, omega, label="T1", K0s=(100, 1000), nodes=48, window=100, npts=9, prec=PREC, with_m1=True,
          part=None, combine=None, outdir=None):
    """The k integral. part = (i, n), run 17's split (added in run 16): compute f only at every n-th k from the i-th (in the
    order the integral asks for them) and store it in cache/; combine = n: put the n parts together (no solve of f) and
    finish exactly as an unsplit run would, so the result is the same to the last printed digit (tested)."""
    sys.path.insert(0, HERE)
    import lk_hyd
    d, H, S, b = load_store(omega_psi, omega, label)
    t0 = time.time()
    mp.mp.dps = 30
    D = mp.mpf(int(fq(d["D"]).p)) / mp.mpf(int(fq(d["D"]).q))
    p2 = mp.mpf(int(fq(d["p2"]).p)) / mp.mpf(int(fq(d["p2"]).q))
    rads = [0.0]          # run 16: the largest arb radius of f(k) over every k (a rigorous bound on its rounding)
    fcache = {}
    if part is not None:
        keys = []

        def rec(r, k):
            key = mp.nstr(k, 25)
            if key not in keys:
                keys.append(key)
            return mp.mpf(0)
        _loops(D, K0s, nodes, window, npts, with_m1, rec, lk_hyd)
        i, n = part
        sol = Solver(d, H, S, b, prec)
        vals = {}
        for key in keys[i::n]:
            v = sol.f(flint.arb(key))
            vals[key] = [v.str(30, radius=False), float(v.rad())]
        with open(_part_path(omega_psi, omega, label, prec, nodes, K0s, i, n), "w") as fh:
            json.dump({"keys": len(keys), "p2N": sol.p2N.str(20, radius=False), "f": vals,
                       "seconds": round(time.time() - t0, 1)}, fh)
        print(f"part {i} of {n}: {len(vals)} of {len(keys)} values, {round(time.time() - t0, 1)} s")
        return
    if combine is not None:
        parts = []
        for i in range(combine):
            with open(_part_path(omega_psi, omega, label, prec, nodes, K0s, i, combine)) as fh:
                parts.append(json.load(fh))
        given = {}
        for pt in parts:
            given.update(pt["f"])
        p2N_str = parts[0]["p2N"]
        assert all(pt["p2N"] == p2N_str for pt in parts)

        def fval(r, k):
            key = mp.nstr(k, 25)
            if key not in fcache:
                vs, rad = given[key]                 # a KeyError here means a missing part
                rads[0] = max(rads[0], rad)
                fcache[key] = mp.mpf(vs)
            return fcache[key]
    else:
        sol = Solver(d, H, S, b, prec)
        p2N_str = sol.p2N.str(20, radius=False)

        def fval(r, k):
            key = mp.nstr(k, 25)
            if key not in fcache:
                v = sol.f(flint.arb(key))
                rads[0] = max(rads[0], float(v.rad()))
                fcache[key] = mp.mpf(v.str(30, radius=False))
            return fcache[key]
    out = {"omega_psi": omega_psi, "omega": omega, "label": label, "N": d["N"], "prec": prec, "nodes": nodes,
           "D": mp.nstr(D, 20), "p2_exact": mp.nstr(p2, 20), "p2N": p2N_str}
    out.update(_loops(D, K0s, nodes, window, npts, with_m1, fval, lk_hyd))
    out["max_rad_f"] = rads[0]
    # a generous bound on what that rounding can do to ln k0: K0^2 (the tail fit weights h by k^2) times 1e3
    out["noise_bound"] = {f"K{K0}": float(mp.mpf(K0) ** 2 * 1000 * rads[0] / D) for K0 in K0s}
    out["seconds"] = round(time.time() - t0, 1) if combine is None else [pt["seconds"] for pt in parts]
    out["f_samples"] = {k: mp.nstr(v, 20) for k, v in list(fcache.items())[:: max(1, len(fcache) // 12)]}
    tagK = "" if tuple(K0s) == (100, 1000) else "_K" + "-".join(str(k) for k in K0s)
    path = os.path.join(outdir or os.path.join(HERE, "out"), f"lk_{label}_psi{omega_psi}_om{omega}_p{prec}_n{nodes}{tagK}.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "f_samples"}))


if __name__ == "__main__":
    cmd = sys.argv[1]
    op, om = int(sys.argv[2]), int(sys.argv[3])
    lab = sys.argv[4] if len(sys.argv) > 4 else "T1"
    if cmd == "build":
        build(op, om, lab)
    else:
        # solve OMEGA_PSI OMEGA LABEL PREC NODES K0S [part I N | combine N]   (run 16: the split, for run 17 on)
        K0s = tuple(int(v) for v in sys.argv[7].split(",")) if len(sys.argv) > 7 else (100, 1000)
        extra = {}
        if len(sys.argv) > 8 and sys.argv[8] == "part":
            extra["part"] = (int(sys.argv[9]), int(sys.argv[10]))
        elif len(sys.argv) > 8 and sys.argv[8] == "combine":
            extra["combine"] = int(sys.argv[9])
        solve(op, om, lab, prec=int(sys.argv[5]) if len(sys.argv) > 5 else PREC,
              nodes=int(sys.argv[6]) if len(sys.argv) > 6 else 48, K0s=K0s, **extra)
