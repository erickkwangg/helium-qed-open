"""W3c run 26: the H_B and Q_B matrices of P_ver for helium 2³S on rule HE-E2's ³Pᵒ bases, made fast enough to build
(NOTES.md section 37). Blind to the lead. No integral over k and no value of E_L1.

Run 25 (he_pl1_ver.py, NOTES.md section 36) wrote H_B and Q_B between ³Pᵒ functions and timed them on rule HE-E2's
`half` basis: 0.5 to 1 s per element among the steep functions, about a day for N 848. A profile in run 26 (six steep x
steep elements, first pass, 4.3 s in all) put 51 % of the time in building R3c's exact integral table
(`integrals.IntegralTable` at size 80, he_pl2._table) once for each new exponent pair, 41 % in one series of the closed
form for r2^-2 (he_pl3_sub._t2's T2(p, -1), summed by mpmath.nsum at 200 digits), and the rest in the elements' own
algebra: 8 ms per element once every integral is cached. This file removes the first two costs and changes no formula:

  * The exact table is built at the size its requested indices need (max(i, j) + k + 3, at least 24) and rebuilt larger
    if a later index needs more. Its entries are exact rationals and do not depend on the size, and an index outside a
    table raises an error, so a table that is too small cannot give a wrong value.
  * T2(p, -1) = p!/A^(p+1) sum_{m > p} y^m / m with y = A/(A + B) < 1/2 is summed term by term to the working
    precision (each term is at most y < 1/2 times the one before). The other branch (y >= 1/2) and T2(p, q >= 0) are
    he_pl3_sub's own code. All of T2 is cached per (p, q, A, B, precision).

`install()` puts both into he_pl2 and he_pl3_sub (he_pl1_ver's `integ` calls he_pl2.integral). The matrices are then
built in parallel by groups (`build`): two elements whose functions have the same two exponent classes need the same
integrals, so each group (split into chunks of at most CHUNK elements) goes to one worker, whose caches serve it.

Checks (`check`): T2(p, -1) against he_pl3_sub's nsum route at 200 digits, for p = 0 to 30 on ten exponent pairs, steep
ones included; and whole H_B and Q_B elements of the `half` basis (steep x steep, psi's pair x steep, psi's pair x psi's
pair), each computed by run 25's route first and then with the fast integrals in the same process (caches cleared).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_hb.py check
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_hb.py timing             (cost per element, by kind, on `half`)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_hb.py basis OMEGA_PSI LADDER OMEGA WORKERS
          (H_B and Q_B on he_pl2_ladder.basis(OMEGA, LADDER, 4, 1, 1), then he_pl1_ver.on_basis's P_ver,N(k) at its KS
          and, at k = 0, the guard P_pwf,N(0) + P_ver,N(0) = P_L1(0) with P_pwf,N(0) on the same basis and psi from
          he_pl1_a_output.txt, run 24)
Every number this file prints is an estimate on a finite basis, except the checks, which compare two routes to the same
exact quantity.
"""
import math
import multiprocessing as mpc
import os
import re
import sys
import time
from fractions import Fraction
from functools import lru_cache

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_pl1_ver as hv  # noqa: E402

ea, hp, po = hv.ea, hv.hp, hv.po
hs = ea.hs
from integrals import IntegralTable  # noqa: E402

Q = flint.fmpq
CHUNK = 1500
_ORIG_INTEGRAL = hp.integral          # he_pl2.integral (lru-cached); its body is reused below for the non-table cases
_ORIG_T2 = hs._t2
_TABLES = {}
_T2C = {}


def _fmpq(s):
    f = Fraction(s)
    return Q(f.numerator, f.denominator)


def table_for(A, B, need):
    """R3c's exact table for exponents (A, B) (strings 'p/q'), at least `need` in size."""
    t = _TABLES.get((A, B))
    if t is None or t.max_index < need:
        size = max(need, 24, 2 * t.max_index if t is not None else 0)
        t = IntegralTable(_fmpq(A), _fmpq(B), size)
        _TABLES[(A, B)] = t
    return t


@lru_cache(maxsize=None)
def integral_fast(i, j, k, e, A, B):
    """he_pl2.integral with the exact table sized to the indices."""
    if e == 0 and i >= -1 and j >= -1 and k >= -1:
        return hp._mpf(table_for(A, B, max(i, j) + k + 3).value(i, j, k))
    return _ORIG_INTEGRAL.__wrapped__(i, j, k, e, A, B)


def t2_fast(p, q, A, B):
    """he_pl3_sub._t2 with T2(p, -1) for y < 1/2 summed directly instead of by mpmath.nsum; cached."""
    key = (p, q, A, B, mp.mp.prec)
    v = _T2C.get(key)
    if v is not None:
        return v
    if q >= 0:
        v = _ORIG_T2(p, q, A, B)
    else:
        y = A / (A + B)
        if y < mp.mpf(1) / 2:
            eps = mp.ldexp(1, -mp.mp.prec - 8)
            term, m, s = y ** (p + 1), p + 1, mp.mpf(0)
            while True:
                t = term / m
                s += t
                if t <= eps * s:
                    break
                term *= y
                m += 1
            br = s
        else:
            br = mp.log(1 + A / B) - mp.fsum(y ** m / m for m in range(1, p + 1))
        v = mp.mpf(math.factorial(p)) / A ** (p + 1) * br
    _T2C[key] = v
    return v


def clear_caches():
    for f in (hp.integral, hs.quad_exact_first, hp.contracted):
        if hasattr(f, "cache_clear"):
            f.cache_clear()
    _ORIG_INTEGRAL.cache_clear()
    integral_fast.cache_clear()
    hp._tables.clear()
    _TABLES.clear()
    _T2C.clear()


def install():
    hs._t2 = t2_fast
    hp.integral = integral_fast
    clear_caches()


def uninstall():
    hs._t2 = _ORIG_T2
    hp.integral = _ORIG_INTEGRAL
    clear_caches()


# ---------------------------------------------------------------------------------------------------------------
# matrices by groups of exponent classes

_G = {}


def exp_class(f):
    return tuple(sorted([(str(f.alpha), str(f.beta)), (str(f.beta), str(f.alpha))]))


def tasks(fb, chunk=CHUNK):
    cls = [exp_class(f) for f in fb]
    n = len(fb)
    groups = {}
    for i in range(n):
        for j in range(i, n):
            groups.setdefault(tuple(sorted((cls[i], cls[j]))), []).append((i, j))
    out = []
    for _, prs in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        for s in range(0, len(prs), chunk):
            out.append(prs[s:s + chunk])
    return out, len(groups)


def _group_worker(pairs):
    mp.mp.dps = ea.DPS
    vecs, E, QB = _G["vecs"], _G["E"], _G["QB"]
    return [(i, j, mp.nstr(hv.hb_form(vecs[i], vecs[j], E), ea.DPS + 5), mp.nstr(hv.mult(vecs[i], vecs[j], QB), ea.DPS + 5))
            for i, j in pairs]


def build(fb, vecs, E, QB, workers=4, verbose=True):
    """H_B and Q_B on fb (mp matrices, /pi^2 as in he_pl1_ver), built in parallel by groups."""
    install()
    _G.update({"vecs": vecs, "E": E, "QB": QB})
    n = len(fb)
    HB, QBm = mp.matrix(n, n), mp.matrix(n, n)
    tl, ngroups = tasks(fb)
    total, done, t0, mark = n * (n + 1) // 2, 0, time.time(), 0.1
    if verbose:
        print(f"  build: N {n}, {total} elements in {ngroups} groups, {len(tl)} tasks, {workers} workers", flush=True)
    with mpc.get_context("fork").Pool(workers) as pool:
        for part in pool.imap_unordered(_group_worker, tl):
            for i, j, h, qv in part:
                HB[i, j] = HB[j, i] = mp.mpf(h)
                QBm[i, j] = QBm[j, i] = mp.mpf(qv)
            done += len(part)
            if verbose and done >= mark * total:
                print(f"    {done} of {total} elements, {time.time() - t0:.0f} s", flush=True)
                mark += 0.1
    return HB, QBm


# ---------------------------------------------------------------------------------------------------------------

def check(seed=26, n_el=4):
    """T2(p, -1) against he_pl3_sub's nsum route; whole elements on `half` by run 25's route and with the fast integrals."""
    import random
    import he_pl2_ladder as hl
    mp.mp.dps = ea.DPS
    t0 = time.time()
    worst = mp.mpf(0)
    pairs = [("5", "8/5"), ("8/5", "5"), ("33/10", "33/10"), ("20", "13/5"), ("13/5", "20"), ("10245", "33/10"),
             ("33/10", "10245"), ("7685/2", "5"), ("40/3", "10241/2"), ("1/3", "3")]
    ws, wn = mp.mpf(0), mp.mpf(0)
    for A, B in pairs:
        for p in range(0, 31):
            with mp.workdps(400):
                Am, Bm = mp.mpf(Fraction(A).numerator) / Fraction(A).denominator, mp.mpf(Fraction(B).numerator) / Fraction(B).denominator
                ref = t2_fast(p, -1, Am, Bm)
            with mp.workdps(200):
                Am, Bm = mp.mpf(Fraction(A).numerator) / Fraction(A).denominator, mp.mpf(Fraction(B).numerator) / Fraction(B).denominator
                a, b = _ORIG_T2(p, -1, Am, Bm), t2_fast(p, -1, Am, Bm)
                worst = max(worst, abs(a - b) / abs(a))
                wn, ws = max(wn, abs(a - ref) / abs(ref)), max(ws, abs(b - ref) / abs(ref))
    print(f"check: T2(p, -1), p = 0 to 30 on {len(pairs)} exponent pairs, fast series against he_pl3_sub's nsum at 200 digits:"
          f" max relative difference {mp.nstr(worst, 3)}; against the series at 400 digits: series {mp.nstr(ws, 3)},"
          f" nsum {mp.nstr(wn, 3)}  ({time.time() - t0:.0f} s)")
    ps = ea.PsiSide(7)
    E = hv.fq(ps.E)
    _, QB = hv.mults(E)
    fb = hl.basis(7, "half", 4, 1, 1)
    npair = len(po.po_set(7, "5/2", "4/5")) * 2
    random.seed(seed)
    kinds = (("steep x steep", lambda: (random.randrange(npair, len(fb)), random.randrange(npair, len(fb)))),
             ("psi's pair x steep", lambda: (random.randrange(npair), random.randrange(npair, len(fb)))),
             ("psi's pair x psi's pair", lambda: (random.randrange(npair), random.randrange(npair))))
    sel = [(label, [pick() for _ in range(n_el)]) for label, pick in kinds]
    res = {}
    for mode in ("run 25's route", "fast integrals"):
        (uninstall if mode == "run 25's route" else install)()
        for label, prs in sel:
            t = time.time()
            vals = []
            for i, j in prs:
                V, W = hv.basis_vec(fb[i]), hv.basis_vec(fb[j])
                parts = hv.hb_form(V, W, E, parts=True)
                vals.append((parts, hv.mult(V, W, QB)))
            res[(mode, label)] = vals
            print(f"  {mode:16s} {label:24s} {1000 * (time.time() - t) / len(prs):7.0f} ms per element (first pass)", flush=True)
    for label, prs in sel:
        dmax, vmax = mp.mpf(0), mp.mpf(0)
        for (pa, qa), (pb, qb) in zip(res[("run 25's route", label)], res[("fast integrals", label)]):
            for key in pa:
                dmax = max(dmax, abs(pa[key] - pb[key]))
                vmax = max(vmax, abs(pa[key]))
            dmax = max(dmax, abs(qa - qb))
            vmax = max(vmax, abs(qa))
        print(f"  {label:24s} {len(prs)} elements (4 H_B parts and Q_B each): max |difference| {mp.nstr(dmax, 3)},"
              f" largest part {mp.nstr(vmax, 3)}")
    print(f"  total {time.time() - t0:.0f} s")


def timing(seed=27, n=40):
    """Cost per element with the fast integrals, on rule HE-E2's `half` basis at omega 7 (first pass and new pairs)."""
    import random
    import he_pl2_ladder as hl
    mp.mp.dps = ea.DPS
    install()
    ps = ea.PsiSide(7)
    E = hv.fq(ps.E)
    _, QB = hv.mults(E)
    fb = hl.basis(7, "half", 4, 1, 1)
    npair = len(po.po_set(7, "5/2", "4/5")) * 2
    print(f"timing: psi S(7); ³Pᵒ half at omega 7, N {len(fb)} ({npair} on psi's pair); fast integrals")
    random.seed(seed)
    vecs = {}

    def vec(i):
        if i not in vecs:
            vecs[i] = hv.basis_vec(fb[i])
        return vecs[i]
    kinds = (("psi's pair x psi's pair", lambda: (random.randrange(npair), random.randrange(npair))),
             ("steep x steep", lambda: (random.randrange(npair, len(fb)), random.randrange(npair, len(fb)))),
             ("psi's pair x steep", lambda: (random.randrange(npair), random.randrange(npair, len(fb)))))
    for label, pick in kinds:
        for rep in ("first pass", "same pairs again"):
            if rep == "first pass":
                prs = [pick() for _ in range(n)]
            t = time.time()
            for i, j in prs:
                hv.hb_form(vec(i), vec(j), E)
                hv.mult(vec(i), vec(j), QB)
            print(f"  {label:26s} {rep:18s} {1000 * (time.time() - t) / n:6.0f} ms per element", flush=True)


def stored_pwf0(omega_psi, ladder, path=os.path.join(HERE, "he_pl1_a_output.txt")):
    """P_pwf,N(0) of run 24 on the same basis and psi (he_pl1_a.py rows OMEGA_PSI 10 LADDER 5 q, the first such block)."""
    text = open(path, encoding="utf-8").read()
    head = f"he_pl1_a.py rows {omega_psi} 10 {ladder} 5 q"
    block = text.split(head)[1].split("\n## ")[0]
    return mp.mpf(re.search(r"P_pwf,N\(0\) = T_A,N\(0\) \+ T_Q,N\(0\) = (\S+)", block).group(1))


def basis_run(omega_psi, ladder, omega, workers=4):
    import he_pl2_ladder as hl
    mp.mp.dps = ea.DPS
    fb = hl.basis(omega, ladder, 4, 1, 1)
    out = hv.on_basis(omega_psi, fb, f"basis: rule HE-E2's {ladder} ladder at omega {omega} (fast integrals, by groups)",
                      workers=workers, pwf=False, matrices=build)
    pwf0 = stored_pwf0(omega_psi, ladder)
    ps = ea.PsiSide(omega_psi)
    VPOT = {(-1, 0, 0): Q(-hv.Z), (0, -1, 0): Q(-hv.Z), (0, 0, -1): Q(1)}
    N = ps.norm
    PL1 = -mp.mpf(5) / 2 * (ps.E - hv.integ(ps.psi, ps.psi, VPOT) / N) - 2 * hv.integ(ps.psi, ps.psi, hv.RM1) / N
    v0 = mp.mpf(out["rows"]["0"].str(30, radius=False))
    print(f"  P_pwf,N(0) on the same basis and psi (run 24, he_pl1_a_output.txt) = {mp.nstr(pwf0, 16)}")
    print(f"  P_pwf,N(0) + P_ver,N(0) = {mp.nstr(pwf0 + v0, 13)}   P_L1(0) = {mp.nstr(PL1, 13)}"
          f"   difference {mp.nstr(pwf0 + v0 - PL1, 4)}", flush=True)
    return out


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check()
    elif sys.argv[1] == "timing":
        timing()
    elif sys.argv[1] == "basis":
        basis_run(int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 4)
