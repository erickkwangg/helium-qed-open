"""W3c run 98: run 97's "gap x K" rule for P_ver tested on the one-electron model He+(1s), where the rows are known
(helium/checks/w3c/NOTES.md section 114). One electron only: section 0's record of run 98 rules out helium numbers
this run. No value of E_L1, no QED number.

Why. Run 97 (section 113) found that every slow basis step of P_ver's 3Pe part of 2³P moves I1 below 1e4 by
K x (the step's change of the source gap), with K = 1.21 to 1.39e6 on eight steps, and proposed for rule HE2P-E1 to
take the 3Pe part's basis term in u as K_max x gap. The missing piece it found is the 1s electron's r^0 p wave (the
gradient of a 1s orbital). He+(1s) has exactly that source, grad phi = -Z (x/r) e^(-Z r), in its l = 1 channel, and its
rows are known on a dense pure-exponent ladder. So the model can test, where the truth is known: (1) whether
Delta I1 = K Delta g with one K for steps that fill the same piece; (2) how K depends on where (in exponent) the
piece sits; (3) whether K_max x g bounds what a basis truly misses.

The model. P_ver in YPP18's regularized form for one electron (hyd_pl1_ver.Ver, run 22, which has n = 0 only):
    P_ver(k) = <chi|H_B - 2 k Q_B - k^2/2 - <H_B>|chi> - <[2 P Q_B + k P] G P> - <P^2>/2,   chi = G P phi,
    H_B = -(1/2) E (E + Z/r) - (Z/4) p (1/r) p,   Q_B = -E/2 - Z/(4 r),   <H_B> = -Z^4/8,   E = -Z^2/2,
on channel functions x r^n e^(-zeta r), n >= 0: a core at zeta = Z with n < core_n (the analogue of Phi's powers on
the 1s electron; one more power is the analogue of helium's `extra`), steep functions on helium's ladders
(hyd_pl1_ladder.LADDERS, copied from he_2p_pwf) with n < 2, and chosen sets. With f = r^m e^(-zeta r), m = n + 1,
M = m_i + m_j, s = zeta_i + zeta_j, I(p) = p!/s^(p+1) and the factor 4 pi/3 dropped (C = 4 Z^5 restores it):
    S = I(M + 2),   R1 = <1/r> = I(M + 1),   H = G2/2 - Z I(M + 1),
    G2  = int r^2 [f_i' f_j' + 2 f_i f_j/r^2] = (m_i m_j + 2) I(M) - (m_i zeta_j + m_j zeta_i) I(M + 1) + zeta_i zeta_j I(M + 2),
    PRP = int r   [f_i' f_j' + 2 f_i f_j/r^2] = (m_i m_j + 2) I(M - 1) - (m_i zeta_j + m_j zeta_i) I(M) + zeta_i zeta_j I(M + 1),
    v_i = <f_i|e^(-Z r)> = I(n_i + 3, zeta_i + Z),   w_i = <f_i|e^(-Z r)/r> = I(n_i + 2, zeta_i + Z),
and with x = (H + (k - E) S)^-1 v and M_k = -(Z/4) PRP + (Z/2)(k - E) R1 - ((E - k)^2/2 + <H_B>) S,
    P_ver(k) = C x^T M_k x + 2 C x.(-(E/2) v - (Z/4) w) + k C v.x - Z^2/2     (hyd_pl1_ver.Ver.ver's signs).
The source gap (section 113's c_L(Phi) - c_L(basis)): g = Z^2/2 - (C/2) v^T S^-1 v > 0. On a basis P_ver(k) -> -g as
k -> oo, so Y(k) = k [P_ver(k) + g] is section 113's Y_Pe (P_ver with the basis's own <P^2>). I1 = int_0^1e4 Y dk by
hyd_pl1_ladder.nodes (Gauss-Legendre, 12 nodes on [0, 1] and 12 per decade in ln k). The reference is the same code
on hyd_2p_pl1_tail's L240 (240 pure exponents 0.004 to 3.2e7, n = 0), checked by L200.

Checks (`check`; tests/test_w3c_hyd_ver_gap.py): (1) at n = 0 the code equals hyd_pl1_ver.Ver (mpmath, an independent
implementation of the same formula) on hyd_pl1's 48-exponent ladder at five k; (2) the n >= 1 matrices are exact on
span{x r^n e^(-Z r/3), n = 0, 1}, which holds 3p: H's lower eigenvalue is -Z^2/18 and 3p's <1/r> and
<p (1/r) p> equal SymPy's integrals; (3) P_ver(k) + g -> 0 at large k (k (P_ver + g) stays finite).

Run:  python helium/checks/w3c/hyd_ver_gap.py check
      OMP_NUM_THREADS=1 python helium/checks/w3c/hyd_ver_gap.py [WORKERS]   (the tables; stored rows are read)
      OMP_NUM_THREADS=1 python helium/checks/w3c/hyd_ver_gap.py tail        (the steps through W3c's tail estimator)
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import hyd_2p_tail as h2  # noqa: E402
import hyd_pl1_ladder as hl  # noqa: E402

PREC = 400
Z_DEF = 2
CORE_N = 6
STEEP_N = 2
KMAX = 10000
REF, REF_CHECK = "L240", "L200"
ROWS = os.path.join(HERE, "hyd_ver_gap_rows.json")
# helium's 16 k nodes of P_ver's rows (he_2p_ver_lnk.KS, copied; the test checks the copy): section 113's Delta I1 is
# the trapezoid of Delta Y over its nodes up to 1e4, so `i1_trap` gives the model's K in helium's own estimator
HE_KS = ("0", "1", "10", "100", "200", "300", "500", "1000", "2000", "3000", "5000", "10000", "20000", "30000", "50000",
         "100000")
PTS = HE_KS[1:] + ("1000000",)


def _i(p, s):
    assert p > -1, p
    return flint.arb(p + 1).gamma() / s ** (p + 1)


def basis(lad="r2xa", core_n=CORE_N, sets=(), steep_n=STEEP_N, Z=Z_DEF, drop=()):
    """[(n, zeta string)]: the core (zeta = Z, n < core_n), the steep functions of a helium ladder (n < steep_n; the
    exponents in `drop` left out) and the sets (zeta string, n_max): n < n_max at that zeta. lad = None: no ladder.
    A pure-exponent reference ladder (L96, L200, L240) has n = 0 only and ignores the rest."""
    if lad in hl.t.LADDERS:
        return hl.funcs_of(lad, Z)
    out = [(n, str(Z)) for n in range(core_n)]
    if lad is not None:
        out += [(n, kap) for kap in hl.LADDERS[lad] if kap not in drop for n in range(steep_n)]
    for z, nmax in sets:
        out += [(n, z) for n in range(nmax)]
    return out


class VRows:
    """The regularized P_ver(k) of hydrogen-like 1s on channel functions x r^n e^(-zeta r); funcs = [(n, zeta)]."""

    def __init__(self, funcs, Z=Z_DEF, prec=PREC):
        self.Z, self.prec, self.funcs = Z, prec, list(funcs)
        with h2._prec(prec):
            self._build()

    def _build(self):
        Z = flint.arb(self.Z)
        ns = [n for n, _ in self.funcs]
        zs = [z if isinstance(z, flint.arb) else flint.arb(z) for _, z in self.funcs]
        m = len(ns)
        self.n = m
        S, H, R1, PRP = (flint.arb_mat(m, m) for _ in range(4))
        for i in range(m):
            for j in range(m):
                s = zs[i] + zs[j]
                mi, mj = ns[i] + 1, ns[j] + 1
                M = mi + mj
                cross = mi * zs[j] + mj * zs[i]
                S[i, j] = _i(M + 2, s)
                R1[i, j] = _i(M + 1, s)
                g2 = (mi * mj + 2) * _i(M, s) - cross * _i(M + 1, s) + zs[i] * zs[j] * _i(M + 2, s)
                H[i, j] = g2 / 2 - Z * _i(M + 1, s)
                PRP[i, j] = (mi * mj + 2) * _i(M - 1, s) - cross * _i(M, s) + zs[i] * zs[j] * _i(M + 1, s)
        v, w = flint.arb_mat(m, 1), flint.arb_mat(m, 1)
        for i in range(m):
            s = zs[i] + Z
            v[i, 0] = _i(ns[i] + 3, s)
            w[i, 0] = _i(ns[i] + 2, s)
        self.S, self.H, self.R1, self.PRP, self.v, self.w = S, H, R1, PRP, v, w
        self.C = 4 * Z ** 5
        self.E = -Z ** 2 / 2
        self.HB = -Z ** 4 / 8
        y = S.solve(v)
        self.gap = Z ** 2 / 2 - self.C / 2 * sum((v[i, 0] * y[i, 0] for i in range(m)), flint.arb(0))

    def pver(self, k):
        """P_ver(k) as an arb."""
        with h2._prec(self.prec):
            Z, E, C = flint.arb(self.Z), self.E, self.C
            k = flint.arb(k)
            x = (self.H + (k - E) * self.S).solve(self.v)
            Mk = (-Z / 4) * self.PRP + (Z / 2) * (k - E) * self.R1 - ((E - k) ** 2 / 2 + self.HB) * self.S
            Mx = Mk * x
            m = self.n
            quad = sum((x[i, 0] * Mx[i, 0] for i in range(m)), flint.arb(0))
            qb = sum((x[i, 0] * (-E / 2 * self.v[i, 0] - Z / 4 * self.w[i, 0]) for i in range(m)), flint.arb(0))
            vx = sum((self.v[i, 0] * x[i, 0] for i in range(m)), flint.arb(0))
            return C * quad + 2 * C * qb + k * C * vx - Z ** 2 / 2

    def y(self, k):
        """Y(k) = k [P_ver(k) + g]."""
        with h2._prec(self.prec):
            return flint.arb(k) * (self.pver(k) + self.gap)


_JOB = None


def _job(k):
    yv = _JOB.y(k)
    return [yv.mid().str(50, radius=False), float(yv.rad())]


def key_of(lad="r2xa", core_n=CORE_N, sets=(), drop=(), Z=Z_DEF):
    if lad in hl.t.LADDERS:
        return f"1s Z{Z} {lad}"
    k = f"1s Z{Z} {lad} core{core_n}"
    if sets:
        k += " +" + "+".join(f"{z}@{n}" for z, n in sets)
    if drop:
        k += " -" + ",".join(drop)
    return k


def rows(lad="r2xa", core_n=CORE_N, sets=(), drop=(), Z=Z_DEF, workers=2):
    """{"functions", "gap", "rows": {k: [Y, radius]}} at the integral's nodes and PTS; stored in ROWS."""
    import multiprocessing as mpc
    global _JOB
    key = key_of(lad, core_n, sets, drop, Z)
    store = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
    if key in store:
        return store[key]
    _JOB = VRows(basis(lad, core_n, sets, Z=Z, drop=drop), Z)
    ks = [k for k, _ in hl.nodes()] + list(PTS)
    with mpc.get_context("fork").Pool(workers) as pool:
        vals = pool.map(_job, ks, chunksize=1)
    rec = {"functions": _JOB.n, "gap": _JOB.gap.mid().str(50, radius=False), "rows": dict(zip(ks, vals))}
    store = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
    store[key] = rec
    with open(ROWS, "w") as fh:
        json.dump(store, fh, indent=0)
    return rec


def i1(rec):
    """int_0^KMAX Y dk from a record's rows (mpf)."""
    return mp.fsum(w * mp.mpf(rec["rows"][k][0]) for k, w in hl.nodes())


def i1_trap(rec, lo=0, hi=KMAX):
    """The same integral by the trapezoid on helium's nodes in [lo, hi] (section 113's estimator; Y(0) = 0)."""
    pts = [(mp.mpf(0), mp.mpf(0))] + [(mp.mpf(k), mp.mpf(rec["rows"][k][0])) for k in HE_KS[1:]]
    pts = [(k, y) for k, y in pts if lo <= k <= hi]
    return mp.fsum((k1 - k0) * (y0 + y1) / 2 for (k0, y0), (k1, y1) in zip(pts, pts[1:]))


def check(Z=Z_DEF):
    """The three checks of the docstring; returns a dict of the largest differences (mpf). mpmath's precision is
    restored afterwards."""
    with mp.workdps(60):
        return _check(Z)


def _check(Z):
    import hyd_pl1
    import hyd_pl1_ver
    import sympy as sp
    out = {}
    lad = hyd_pl1.LADDERS[0]
    with mp.workdps(hyd_pl1.DPS):
        ver = hyd_pl1_ver.Ver(Z, lad)
        zs = [mp.nstr(z, 55) for z in ver.rows.zetas]
    mine = VRows([(0, z) for z in zs], Z)
    d = mp.mpf(0)
    for ks in ("0.01", "1", "37", "1000", "100000"):
        with mp.workdps(hyd_pl1.DPS):
            a = ver.ver(mp.mpf(ks))
        b = mp.mpf(mine.pver(ks).mid().str(55, radius=False))
        d = max(d, abs(a - b))
    out["vs Ver (n = 0)"] = d
    # 3p in span{x r^n e^(-Z r/3), n = 0, 1}
    th = mp.mpf(Z) / 3
    sp3 = VRows([(0, str(sp.Rational(Z, 3).evalf(60))), (1, str(sp.Rational(Z, 3).evalf(60)))], Z)
    with h2._prec(PREC):
        Hm = mp.matrix([[mp.mpf(sp3.H[i, j].mid().str(60, radius=False)) for j in range(2)] for i in range(2)])
        Sm = mp.matrix([[mp.mpf(sp3.S[i, j].mid().str(60, radius=False)) for j in range(2)] for i in range(2)])
        R1 = mp.matrix([[mp.mpf(sp3.R1[i, j].mid().str(60, radius=False)) for j in range(2)] for i in range(2)])
        PRP = mp.matrix([[mp.mpf(sp3.PRP[i, j].mid().str(60, radius=False)) for j in range(2)] for i in range(2)])
    with mp.workdps(50):
        c = mp.matrix([1, -th / 2])               # r (1 - Z r/6) e^(-Z r/3) = f_0 - (Z/6) f_1
        nrm = (c.T * Sm * c)[0]
        lam = (c.T * Hm * c)[0] / nrm
        res = Hm * c - lam * (Sm * c)
        out["3p eigenvalue"] = abs(lam + mp.mpf(Z) ** 2 / 18)
        out["3p residual"] = max(abs(res[0]), abs(res[1]))
        r, Zs = sp.symbols("r Z", positive=True)
        f = r * (1 - Zs * r / 6) * sp.exp(-Zs * r / 3)
        ex_r1 = sp.integrate(r * f ** 2, (r, 0, sp.oo)) / sp.integrate(r ** 2 * f ** 2, (r, 0, sp.oo))
        ex_prp = sp.integrate(r * (sp.diff(f, r) ** 2 + 2 * f ** 2 / r ** 2), (r, 0, sp.oo)) / \
            sp.integrate(r ** 2 * f ** 2, (r, 0, sp.oo))
        out["3p <1/r>"] = abs((c.T * R1 * c)[0] / nrm - mp.mpf(str(sp.N(ex_r1.subs(Zs, Z), 50))))
        out["3p <p (1/r) p>"] = abs((c.T * PRP * c)[0] / nrm - mp.mpf(str(sp.N(ex_prp.subs(Zs, Z), 50))))
    # large k: k (P_ver + g) stays finite (P_ver -> -g as 1/k)
    small = VRows(basis("r2x", 3), Z)
    out["large k: |P_ver + g| at 1e13"] = abs(mp.mpf((small.pver("1e13") + small.gap).mid().str(30, radius=False)))
    out["large k: g"] = mp.mpf(small.gap.mid().str(30, radius=False))
    return out


# ---------------------------------------------------------------------------------------------------------------
# the study (section 114)

LADS = ("r2x", "r2xa", "r2xq", "r2xxa", "r2xq5", "r2xql")
PROBES = ("0.7", "1", "1.5", "2.5", "3.5", "5", "7", "12", "25", "50", "100", "200", "400", "800", "1600", "3200", "8000", "30000",
          "120000", "500000", "2000000")


def table(workers=2):
    """Section 114's tables: printed and returned."""
    mp.mp.dps = 40
    ref = rows(REF, workers=workers)
    chk = rows(REF_CHECK, workers=workers)
    I_ref = i1(ref)
    out = {"ref": (I_ref, mp.mpf(ref["gap"])), "ref - check": I_ref - i1(chk)}
    print(f"reference {REF}: I1 below 1e4 = {mp.nstr(I_ref, 15)}, gap {mp.nstr(mp.mpf(ref['gap']), 3)}; "
          f"{REF} - {REF_CHECK}: {mp.nstr(out['ref - check'], 3)}")

    T_ref = i1_trap(ref)

    def line(name, rec):
        g = mp.mpf(rec["gap"])
        miss = I_ref - i1(rec)
        mt = T_ref - i1_trap(rec)
        print(f"  {name:34s} {rec['functions']:4d}  gap {mp.nstr(g, 4):>11s}  missed I1 {mp.nstr(miss, 6):>13s}"
              f"  missed/gap {mp.nstr(miss / g, 4):>11s}  (helium's trapezoid {mp.nstr(mt / g, 4):>11s})")
        return g, miss

    print("bases (core n < 6 at zeta = Z unless noted; steep n < 2): functions, gap, what the basis misses in I1 below "
          "1e4 (reference minus basis), and that over the gap")
    recs, raw = {}, {}
    for lad in LADS:
        raw[lad] = rows(lad, workers=workers)
    for cn in (7, 8, 9):
        raw[f"r2xa core{cn}"] = rows("r2xa", cn, workers=workers)
    for st in ((("5", 5),), (("5", 5), ("2.5", 5)), (("5", 6),), (("3.5", 5),)):
        raw["r2xa +" + "+".join(f"{z}@{n}" for z, n in st)] = rows("r2xa", CORE_N, st, workers=workers)
    for cn in (7, 8):
        raw[f"r2xa core{cn} +5@5"] = rows("r2xa", cn, (("5", 5),), workers=workers)
    for nm, rec in raw.items():
        recs[nm] = line(nm, rec)
    out["bases"] = recs

    print("steps: Delta I1 below 1e4 over Delta gap (K)")
    steps = [("r2x", "r2xa"), ("r2xa", "r2xq"), ("r2xa", "r2xxa"), ("r2xa", "r2xa core7"), ("r2xa core7", "r2xa core8"),
             ("r2xa core8", "r2xa core9"), ("r2xa", "r2xa +5@5"), ("r2xa +5@5", "r2xa core7 +5@5"),
             ("r2xa core7 +5@5", "r2xa core8 +5@5"), ("r2xq", "r2xq5"), ("r2xq", "r2xql"), ("r2xa", "r2xa +3.5@5")]
    ks = {}
    for a, b in steps:
        (ga, ma), (gb, mb) = recs[a], recs[b]
        dI, dg = ma - mb, ga - gb
        dT = i1_trap(raw[b]) - i1_trap(raw[a])
        dU = i1_trap(raw[b], KMAX, 100000) - i1_trap(raw[a], KMAX, 100000)
        ks[(a, b)] = (dI, dg, dI / dg, dT / dg, dU / dg)
        print(f"  {a:18s} -> {b:20s}  Delta I1 {mp.nstr(dI, 6):>13s}  Delta gap {mp.nstr(dg, 4):>11s}  K "
              f"{mp.nstr(dI / dg, 4):>11s}  K (helium's trapezoid) {mp.nstr(dT / dg, 4):>11s}  on [1e4, 1e5] "
              f"{mp.nstr(dU / dg, 4):>11s}")
    out["steps"] = ks

    print("probes: one pair (n = 0, 1) at kappa added to r2xa core6; K = Delta I1 / Delta gap")
    base = rows("r2xa", workers=workers)
    gb, mb = mp.mpf(base["gap"]), I_ref - i1(base)
    pk = {}
    for kap in PROBES:
        rec = rows("r2xa", CORE_N, ((kap, 2),), workers=workers)
        g, m = mp.mpf(rec["gap"]), I_ref - i1(rec)
        dT = i1_trap(rec) - i1_trap(base)
        pk[kap] = (mb - m, gb - g, (mb - m) / (gb - g), dT / (gb - g))
        print(f"  kappa {kap:>8s}  Delta I1 {mp.nstr(mb - m, 6):>13s}  Delta gap {mp.nstr(gb - g, 4):>11s}  K "
              f"{mp.nstr((mb - m) / (gb - g), 4):>11s}  K (helium's trapezoid) {mp.nstr(dT / (gb - g), 4):>11s}")
    out["probes"] = pk

    print("shape: Delta Y(k) of a step (or reference minus basis), over Delta gap, at helium's nodes and 1e6")
    shapes = [("r2xa", "r2xa +5@5"), ("r2xa", "r2xa core7"), ("r2x", "r2xa"), ("r2xa", REF), ("r2xa +5@5", REF),
              ("r2xa", "r2xxa")]
    sh = {}
    for a, b in shapes:
        ra = raw.get(a) or rows(a, workers=workers)
        rb = ref if b == REF else raw.get(b) or rows(b, workers=workers)
        dg = mp.mpf(ra["gap"]) - mp.mpf(rb["gap"])
        pts = [(k, (mp.mpf(rb["rows"][k][0]) - mp.mpf(ra["rows"][k][0])) / dg) for k in PTS]
        sh[(a, b)] = pts
        print(f"  {a} -> {b}: " + "  ".join(f"{k} {mp.nstr(v, 4)}" for k, v in pts))
    out["shapes"] = sh
    return out


def p2_nodes(lo=300):
    """The P2 nodes of W3c's grid G(12) (he_kgrid) with k >= lo: rule HE-E1's tail window (300, 1e4), 8 nodes."""
    import he_kgrid as kg
    with mp.workdps(40):
        return [mp.nstr(k, 40) for k, _ in kg.nodes(kg.PANELS[2], 12) if k >= lo]


def tail_table(forms=("EFGHI", "EGHI", "EFGH"), windows=((300, 10000), (700, 10000), (300, 8100))):
    """Section 114's tail table: each step's Delta Y on the window's nodes pushed through W3c's tail estimator
    (hep_el1_tail.fit and t_beyond: y = k^1.5 R fitted on the window, its integral beyond K = 1e4). The estimator is
    linear in the rows and a step leaves the large-k constants alone, so a step's change of the fitted tail is the fit of
    k^1.5 Delta Y. Printed: Delta T / Delta g and (Delta I1 below 1e4 + Delta T) / Delta g per form."""
    import hep_el1_tail as ht
    mp.mp.dps = 40
    ks = p2_nodes()
    specs = {"r2x": ("r2x",), "r2xa": ("r2xa",), "r2xa core7": ("r2xa", 7), "r2xa +5@5": ("r2xa", 6, (("5", 5),)),
             REF: (REF,)}
    ys, gaps, i1s = {}, {}, {}
    for nm, sp_ in specs.items():
        R = VRows(basis(*sp_))
        ys[nm] = [mp.mpf(R.y(k).mid().str(40, radius=False)) for k in ks]
        gaps[nm] = mp.mpf(R.gap.mid().str(40, radius=False))
        i1s[nm] = i1(rows(*sp_))
    print(f"tail: W3c's tail estimator on the {len(ks)} P2 nodes of G(12) with k >= 300 (k = "
          + ", ".join(mp.nstr(mp.mpf(k), 5) for k in ks) + "); per step Delta T/Delta g and the total's K per form")
    out = {}
    for win in windows:
        print(f" window ({win[0]}, {win[1]}):")
        for a, b in (("r2x", "r2xa"), ("r2xa", "r2xa core7"), ("r2xa", "r2xa +5@5"), ("r2xa", REF), ("r2xa +5@5", REF)):
            dg = gaps[a] - gaps[b]
            dI = i1s[b] - i1s[a]
            pts = [(mp.mpf(k), mp.mpf(k) ** mp.mpf("1.5") * (yb - ya)) for k, ya, yb in zip(ks, ys[a], ys[b])
                   if win[0] <= mp.mpf(k) <= win[1]]
            line = f"  {a:10s} -> {b:11s}  K below 1e4 {mp.nstr(dI / dg, 4):>10s}"
            for form in forms:
                sol, rms = ht.fit(pts, form)
                dT = ht.t_beyond(form, sol, ht.K)
                out[(win, a, b, form)] = (dI / dg, dT / dg, (dI + dT) / dg)
                line += f"  {form}: tail {mp.nstr(dT / dg, 4):>10s} total {mp.nstr((dI + dT) / dg, 4):>10s}"
            print(line)
    return out


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "tail":
        tail_table()
        return
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        for k, v in check().items():
            print(f"{k:28s} {v if isinstance(v, tuple) else mp.nstr(v, 3)}")
        return
    table(int(sys.argv[1]) if len(sys.argv) > 1 else 2)


if __name__ == "__main__":
    main()
