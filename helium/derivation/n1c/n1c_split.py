#!/usr/bin/env python3
"""Task N1c (checker, blind): the 2^3S and 2^3P remainders beyond alpha^7 split by region of r2.

Run from the repository root (about 2 minutes):

    python helium/derivation/n1c/n1c_split.py [CACHE_DIR] > helium/derivation/n1c/n1c_split_output.txt

Same T(s), Phi_7 and weights as n1c_numerics.py (imported from it), Omega = 10 bases. Gauss-Legendre
on r2 in [0, 2] (variable t = sqrt(r2), because the remainder goes as sqrt(s)), [2, 4], [4, 12],
[12, 30], [30, 70]; two node counts (n and n + 20) give the quadrature spread. Below s = 1e-6
(r2 < 3.4e-5 a.u.) the remainder is replaced by a sqrt(s) with the fitted a (contributes < 1e-12).
Estimates. Exploratory (D-007).
"""

import importlib.util
import json
import pathlib
import sys

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
spec = importlib.util.spec_from_file_location("n1c_numerics", HERE / "n1c_numerics.py")
N = importlib.util.module_from_spec(spec)
spec.loader.exec_module(N)
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
from states import load_cached_state  # noqa: E402

mp.mp.dps = 50
ALPHA, Z = N.ALPHA, N.Z


def main():
    cache = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path("/tmp/n1c_cache")
    resp = N.Response()
    TF = N.TFunction(resp)
    lnk0 = resp.bethe_log_ry()
    a_fit = mp.mpf("-28.9")   # only used below s = 1e-6

    cacheF = {}

    def F_rem(r):
        s = Z**2 * ALPHA * r
        if s < mp.mpf("1e-6"):
            return a_fit * mp.sqrt(s)
        key = mp.nstr(r, 45)
        if key not in cacheF:
            cacheF[key] = TF.total(s) - N.phi7_tot(s, lnk0)
        return cacheF[key]

    pref = 2 * mp.mpf(Z) / (3 * mp.pi**2)
    out = {}
    print("# N1c: remainder beyond alpha^7 by region of r2 (Omega = 10), alpha^7 m. Estimates.")
    for name, fname in [("2^3S", "23S"), ("2^3P", "23P")]:
        st = load_cached_state(cache / f"{fname}_10.json")
        g = st._delta_r1_function()
        terms = [(mp.mpf(c.mid().str(60, radius=False)), n, mp.mpf(int(lam.p)) / int(lam.q))
                 for (n, lam), c in g.terms.items()]
        s_norm = mp.mpf(st.s.mid().str(60, radius=False))

        def D(r):
            gv = mp.fsum(c * r**n * mp.exp(-lam * r) for c, n, lam in terms)
            return gv * gv if st.sym == "S" else r * r * gv * gv / 3

        def piece(a, b, n, sqrt_var=False):
            xs, ws = gauss_legendre(n)
            tot = mp.mpf(0)
            for x, w in zip(xs, ws):
                if sqrt_var:            # r = t^2, t in [sqrt a, sqrt b]
                    ta, tb = mp.sqrt(a), mp.sqrt(b)
                    t = (tb - ta) / 2 * x + (tb + ta) / 2
                    r = t * t
                    jac = (tb - ta) / 2 * 2 * t
                else:
                    r = (b - a) / 2 * x + (b + a) / 2
                    jac = (b - a) / 2
                tot += w * jac * r * D(r) * F_rem(r)
            return pref * 8 * tot / s_norm

        res = {}
        for n in [40, 60]:
            p02 = piece(0, 2, n, sqrt_var=True)
            p24 = piece(2, 4, n)
            p4 = piece(4, 12, n) + piece(12, 30, n) + piece(30, 70, n)
            res[n] = (p02, p24, p4)
        (a1, b1, c1), (a2, b2, c2) = res[40], res[60]
        tot = a2 + b2 + c2
        out[name] = {"r2<2": mp.nstr(a2, 10), "2-4": mp.nstr(b2, 10), ">4": mp.nstr(c2, 10),
                     "total": mp.nstr(tot, 10), "share_r2<4": mp.nstr((a2 + b2) / tot, 6),
                     "spread_n40_n60": mp.nstr(max(abs(a1 - a2), abs(b1 - b2), abs(c1 - c2)), 2)}
        print(f"{name}: r2 < 2: {out[name]['r2<2']}, 2-4: {out[name]['2-4']}, > 4: {out[name]['>4']};"
              f" total {out[name]['total']} (share r2 < 4: {out[name]['share_r2<4']});"
              f" spread n = 40 vs 60: {out[name]['spread_n40_n60']}")
    (HERE / "n1c_split.json").write_text(json.dumps(out, indent=1))


def gauss_legendre(n):
    xs, ws = [], []
    for k in range(1, n + 1):
        x = mp.cos(mp.pi * (k - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf(10) ** (-mp.mp.dps + 5):
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


if __name__ == "__main__":
    main()
