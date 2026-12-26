"""W3c run 86: P_L1's channel ladders in the shape of helium's, on the one-electron model He⁺(1s), where the rows are
known to many digits (helium/checks/w3c/NOTES.md section 102). One electron only: section 0's record of run 86 rules
out helium numbers this run. No value of E_L1, no QED number.

Why. Runs 82 to 85 (sections 98 to 101) found that helium's channel ladders for P_L1 of 2³P need extra steep exponents
at their bottom (15, 30, 60, then 12 to 70), and run 85 proposed, for rule HE2P-E1, to take u_ladder from the second
bottom step (r2xa -> r2xq) plus a top step. Whether a second bottom step bounds what is left can be measured only where
the complete-basis rows are known. Here they are: hyd_2p_pl1_tail's radial code on its dense pure-exponent ladder L240
(section 90; the same code on 1s equals hyd_pl1.py's rows to 1.6e-57).

The model. One electron, hydrogen-like 1s (Z = 2, He⁺): grad phi and grad dphi lie in the p channel (l = 1), and
hyd_pl1's dphi = g phi, g = Z/(4r) - (Z^2/2) ln r + c0, carries the 1/r_a singularity that helium's delta psi has at a
nucleus. The integrand is N P_L1 = 2<grad dphi|G|grad phi> + <G grad phi|H4 - E4|G grad phi> (hyd_2p_pl1_tail.Rows):
the "dphi part" (the analogue of helium's P_pwf, whose large-k limit is A1) and the "vertex part" (the analogue of
P_ver). The channel functions are S_1(x) r^n e^(-zeta r), as helium's channel functions are (he_2p_channels.chan_for):
  core  : zeta = Z, n = 0 .. CORE_N - 1 (the analogue of Phi's own functions on the 1s electron);
  steep : zeta = kappa on one of helium's ladders (he_2p_pwf.LADDERS, he_2p_pwf_gap.EXTRA), n = 0 .. STEEP_N - 1, with
          STEEP_N = 2 as chan_for's steep electron (its power a <= 1).
grad phi's p part is r^-1 e^(-Z r) times S_1, outside every such span (the channel functions are regular at r = 0), so
these bases have a structural gap at large k, as helium's do (section 84's <P^2> gap). What the model leaves out:
the second electron, exchange, correlation, the 2³S pole, the Q part as a separate piece.

Matrices for h = r^n e^(-a r) in channel l (exact formulas; FLINT balls at PREC bits), with I(p, s) = p!/s^(p+1):
  S_ij  = I(2l + 2 + n_i + n_j, s),  s = a_i + a_j
  H_ij  = -(1/2) sum_q c_q^j I(2l + n_i + n_j + q, s) - Z I(2l + 1 + n_i + n_j, s)
  P4_ij = sum_pq c_p^i c_q^j I(2l - 2 + n_i + n_j + p + q, s)
with lap(r^n e^(-a r)) = [c_0 r^(n-2) + c_1 r^(n-1) + c_2 r^n] e^(-a r), c_0 = n(n + 2l + 1), c_1 = -2a(n + l + 1),
c_2 = a^2 (hyd_2p_pl1_tail.lap). At n = 0 these are hyd_2p_pl1_tail.Rows' matrices (`check`, test 1).

Checks (`check`): (1) on L96 (n = 0 only) the two parts' sum equals hyd_2p_pl1_tail.Rows.kp, an independent code, at
five k; (2) the n >= 1 formulas: span{e^(-Zr/2), r e^(-Zr/2)} in channel 0 holds 2s, so it has the eigenvalue -Z^2/8
and <p^4> = 13 Z^4/16 on the 2s vector exactly; span{r^n e^(-Zr/3), n = 0, 1} in channel 1 holds 3p (-Z^2/18) and
<p^4>(3p) = (Z/3)^4 (8 * 3/3 - 3) = 5 Z^4/81; H is symmetric to the balls' radii (its derivative sits on one side);
(3) the n >= 1 sources: on 2p's l = 0 channel (h = (1 - Zr/6) e^(-Zr/2) exactly in span{r^n e^(-Zr/2), n = 0, 1})
the basis's <p^2> share equals the exact share.

Run:  python helium/checks/w3c/hyd_pl1_ladder.py check
      python helium/checks/w3c/hyd_pl1_ladder.py [WORKERS]      (section 102's tables; stored rows are read)
      python helium/checks/w3c/hyd_pl1_ladder.py core2 [WORKERS] (the diffuse 2p with a second core exponent)
      python helium/checks/w3c/hyd_pl1_ladder.py scan [WORKERS]  (the diffuse 2p against the core's powers)
"""
import functools
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

import hyd_2p_pl1_tail as t  # noqa: E402
import hyd_2p_tail as h2  # noqa: E402

PREC = 400
ZDEF = 2
CORE_N = 6
STEEP_N = 2
K = 10000
# helium's channel ladders (he_2p_pwf.LADDERS and he_2p_pwf_gap.EXTRA, copied; tests/test_w3c_hyd_pl1_ladder.py
# checks the copy)
_R2 = ("10", "20", "40", "80", "160", "320", "640", "1280", "2560")
_R2X = _R2 + ("5120", "10240", "20480", "40960")
_TOP = ("81920", "163840", "327680", "655360")
LADDERS = {
    "r2": _R2,
    "half": ("10", "15", "20", "30", "40", "60", "80", "120", "160", "240", "320", "480", "640", "960", "1280", "1920",
             "2560"),
    "r2a": tuple(sorted(set(_R2) | {"15", "30", "60"}, key=int)),
    "r2x": _R2X,
    "r2xa": tuple(sorted(set(_R2X) | {"15", "30", "60"}, key=int)),
    "r2xq": tuple(sorted(set(_R2X) | {"12", "15", "18", "25", "30", "35", "50", "60", "70"}, key=int)),
    "r2xxa": tuple(sorted(set(_R2X) | {"15", "30", "60"} | set(_TOP), key=int)),
}
# run 86: exponents below 10, where the 2p electron's own exponent (Z/2) is far from the ladders' bottom
LADDERS["r2xql"] = tuple(sorted(set(LADDERS["r2xq"]) | {"1.25", "2.5", "5"}, key=float))
LADDERS["r2xqll"] = tuple(sorted(set(LADDERS["r2xql"]) | {"0.9", "1.8", "3.5", "7"}, key=float))
LADDERS["r2xq5"] = tuple(sorted(set(LADDERS["r2xq"]) | {"5"}, key=float))
REF = "L240"
REF_CHECK = "L200"


def _i(p, s):
    assert p > -1, p
    return flint.arb(p + 1).gamma() / s ** (p + 1)


def _lapc(n, a, l):
    return (flint.arb(n * (n + 2 * l + 1)), -2 * a * (n + l + 1), a * a)


class GRows:
    """hyd_2p_pl1_tail.Rows with channel functions S_l(x) r^n e^(-zeta r): funcs is a list of (n, zeta), zeta a decimal
    string (or an arb) in absolute units (not times Z). The parts of k P_L1(k) are returned apart (`parts`)."""

    def __init__(self, name, Z, funcs, prec=PREC):
        self.prec, self.name, self.Z = prec, name, Z
        self.funcs = list(funcs)
        with h2._prec(prec):
            self._build()

    def _build(self):
        st = t.state(self.name, self.Z)
        Z = flint.arb(int(st["Z"]))
        self.E, self.E4, self.N = t.arb_of(st["E"]), t.arb_of(st["E4"]), t.arb_of(st["N"])
        beta = t.arb_of(st["beta"])
        ns = [n for n, _ in self.funcs]
        zs = [z if isinstance(z, flint.arb) else flint.arb(z) for _, z in self.funcs]
        m = len(ns)
        self.n = m
        self.ch = {}
        for l, (w, df, dd, _) in st["ch"].items():
            S, H, P4 = flint.arb_mat(m, m), flint.arb_mat(m, m), flint.arb_mat(m, m)
            cs = [_lapc(ns[i], zs[i], l) for i in range(m)]
            for i in range(m):
                for j in range(m):
                    s = zs[i] + zs[j]
                    nn = ns[i] + ns[j]
                    S[i, j] = _i(2 * l + 2 + nn, s)
                    kin = sum((cs[j][q] * _i(2 * l + nn + q, s) for q in range(3) if not (q == 0 and ns[j] == 0)),
                              flint.arb(0))
                    H[i, j] = -kin / 2 - Z * _i(2 * l + 1 + nn, s)
                    P4[i, j] = sum((cs[i][p] * cs[j][q] * _i(2 * l - 2 + nn + p + q, s)
                                    for p in range(3) for q in range(3)
                                    if not ((p == 0 and ns[i] == 0) or (q == 0 and ns[j] == 0))), flint.arb(0))
            V = -P4 / 8 - self.E4 * S
            if l == 0:
                for i in range(m):
                    for j in range(m):
                        if ns[i] == 0 and ns[j] == 0:
                            V[i, j] += Z / 8
            self.ch[l] = {"S": S, "H": H, "V": V, "P4": P4, "w": t.arb_of(w), "cf": self._vec(df, l, beta, ns, zs),
                          "cd": self._vec(dd, l, beta, ns, zs)}

    @staticmethod
    def _vec(dat, l, beta, ns, zs):
        v = flint.arb_mat(len(ns), 1)
        terms = [(p + 2 * l + 2, j, t.arb_of(q)) for (p, j), q in dat.items()]
        for i in range(len(ns)):
            s = zs[i] + beta
            tot = flint.arb(0)
            for m0, j, q in terms:
                m = m0 + ns[i]
                assert m > -1
                base = flint.arb(m + 1).gamma() / s ** (m + 1)
                tot += q * base * (1 if j == 0 else flint.arb(m + 1).digamma() - s.log())
            v[i, 0] = tot
        return v

    def parts(self, k):
        """(dphi part, vertex part) of k P_L1(k), as arbs: k sum_l W_l (-2 cd.x)/N and k sum_l W_l x.Vx/N,
        x = (H + (k - E) S)^-1 cf."""
        with h2._prec(self.prec):
            k = flint.arb(k)
            d = flint.arb(0)
            v = flint.arb(0)
            for l, e in self.ch.items():
                x = (e["H"] + (k - self.E) * e["S"]).solve(e["cf"])
                Vx = e["V"] * x
                d += e["w"] * sum((-2 * e["cd"][i, 0] * x[i, 0] for i in range(self.n)), flint.arb(0))
                v += e["w"] * sum((x[i, 0] * Vx[i, 0] for i in range(self.n)), flint.arb(0))
            return k * d / self.N, k * v / self.N

    def limits(self):
        """The basis's k -> infinity limits: lim k (dphi part) = -2 sum_l W_l cd^T S^-1 cf / N (A1 for a complete
        basis) and <p^2> on the basis, sum_l W_l cf^T S^-1 cf / N."""
        with h2._prec(self.prec):
            a = flint.arb(0)
            p2 = flint.arb(0)
            for l, e in self.ch.items():
                x = e["S"].solve(e["cf"])
                a += e["w"] * sum((-2 * e["cd"][i, 0] * x[i, 0] for i in range(self.n)), flint.arb(0))
                p2 += e["w"] * sum((e["cf"][i, 0] * x[i, 0] for i in range(self.n)), flint.arb(0))
            return a / self.N, p2 / self.N


def funcs_of(lab, Z=ZDEF, core_n=CORE_N, steep_n=STEEP_N, name="1s", extra_core=()):
    """The channel functions of a ladder: L96, L200, L240 (hyd_2p_pl1_tail's pure-exponent ladders, n = 0) or a
    helium ladder of LADDERS: the core (zeta = the state's exponent beta, Z for 1s and Z/2 for 2p, n < core_n) plus
    the steep functions (n < steep_n); extra_core: more core exponents (n < core_n each), as helium's second set."""
    if lab in t.LADDERS:
        n, z0, gr = t.LADDERS[lab]
        zs = [flint.arb(z0) * Z * flint.arb(gr) ** i for i in range(n)]
        return [(0, z.str(130, radius=False)) for z in zs]
    beta = str(sp.N(t.state(name, Z)["beta"], 50))
    out = [(n, beta) for n in range(core_n)]
    out += [(n, z) for z in extra_core for n in range(core_n)]
    out += [(n, kap) for kap in LADDERS[lab] for n in range(steep_n)]
    return out


# ---------------------------------------------------------------------------------------------------------------
# the k integral below K: Gauss-Legendre in k on [0, 1] and in ln k on [1, K], NT nodes per decade

NT0 = 12
NT = 12


@functools.lru_cache(maxsize=None)
def nodes(nt0=NT0, nt=NT, kmax=K, dmin=0):
    """[(k string, weight in dk)]: the rows' part of I1 (whose integrand is k P, NOTES.md section 45),
    int_0^K (k P) dk = sum w (kP)(k) (dmin = 0), or over [10^dmin, K] (dmin >= 1; for 2p, whose rows have the poles
    of 1s and 2s at k <= 3Z^2/8)."""
    out = []
    with mp.workdps(60):
        if dmin == 0:
            for x, w in zip(*_gl(nt0)):
                k = (x + 1) / 2
                out.append((mp.nstr(k, 50), w / 2))               # (kP) dk
        dec = int(mp.log10(kmax))
        for d in range(max(dmin, 0), dec):
            for x, w in zip(*_gl(nt)):
                u = (x + 1) / 2 + d                          # log10 k
                k = mp.mpf(10) ** u
                out.append((mp.nstr(k, 50), w / 2 * mp.log(10) * k))   # (kP) dk = (kP) k d ln k
    return tuple(out)


def _gl(n):
    xs, ws = [], []
    with mp.workdps(60):
        for x, w in mp.calculus.quadrature.GaussLegendre(mp.mp).calc_nodes(_deg(n), mp.mp.prec):
            xs.append(x)
            ws.append(w)
    assert len(xs) == n, len(xs)
    return xs, ws


def _deg(n):
    # mpmath's Gauss-Legendre of degree m has 3 * 2^(m - 1) nodes
    m = {3: 1, 6: 2, 12: 3, 24: 4, 48: 5}
    return m[n]


PTS = ("10", "100", "1000", "10000", "100000")
_JOB = None


def _job(k):
    d, v = _JOB.parts(k)
    return [d.mid().str(60, radius=False), v.mid().str(60, radius=False), max(float(d.rad()), float(v.rad()))]


ROWS = os.path.join(HERE, "hyd_pl1_ladder_rows.json")


def rows(lab, name="1s", Z=ZDEF, steep_n=STEEP_N, core_n=CORE_N, workers=4, dmin=0, extra_core=()):
    """{k: (dphi part, vertex part, radius)} at the integral's nodes and PTS, and the limits; stored in ROWS."""
    import multiprocessing as mpc
    global _JOB
    key = f"{name} Z{Z} {lab} core{core_n} steep{steep_n}" if lab in LADDERS else f"{name} Z{Z} {lab}"
    if extra_core:
        key += " core+" + "+".join(extra_core)
    store = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
    if key in store:
        return store[key]
    _JOB = GRows(name, Z, funcs_of(lab, Z, core_n, steep_n, name, extra_core))
    ks = [k for k, _ in nodes(dmin=dmin)] + list(PTS)
    with mpc.get_context("fork").Pool(workers) as pool:
        vals = pool.map(_job, ks, chunksize=1)
    a, p2 = _JOB.limits()
    rec = {"functions": _JOB.n, "dmin": dmin, "rows": dict(zip(ks, vals)), "lim_d": a.mid().str(60, radius=False),
           "p2": p2.mid().str(60, radius=False)}
    store = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
    store[key] = rec
    with open(ROWS, "w") as fh:
        json.dump(store, fh, indent=0)
    return rec


def integral(rec, dmin=0):
    """(dphi part, vertex part) of int k P_L1 dk over [0, K] (or [10^dmin, K]) from a record's rows (mpf)."""
    d = v = mp.mpf(0)
    for k, w in nodes(dmin=dmin):
        a, b, _ = rec["rows"][k]
        d += w * mp.mpf(a)
        v += w * mp.mpf(b)
    return d, v


# ---------------------------------------------------------------------------------------------------------------

def check(Z=ZDEF):
    """The three checks of the docstring; returns the largest residual of each."""
    out = {}
    with h2._prec(PREC):
        ref = t.Rows("1s", Z, t.LADDERS["L96"])
        g = GRows("1s", Z, funcs_of("L96", Z))
        out["L96 parts sum - Rows.kp"] = max(abs(float((sum(g.parts(k)) - ref.kp(k)).mid())) for k in
                                             ("0.5", "3", "100", "10000", "1000000"))
        # channel 0 with 2s in the span: generalized eigenvalue -Z^2/8 and <p^4> = 13 Z^4/16
        z2 = flint.arb(Z) / 2
        g0 = GRows("2p", Z, [(0, z2), (1, z2)])
        e0 = g0.ch[0]
        c = flint.arb_mat([[1], [-flint.arb(Z) / 2]])
        Sc, Hc, Pc = e0["S"] * c, e0["H"] * c, e0["P4"] * c
        cs = sum((c[i, 0] * Sc[i, 0] for i in range(2)), flint.arb(0))
        out["2s energy"] = abs(float(((sum((c[i, 0] * Hc[i, 0] for i in range(2)), flint.arb(0)) / cs)
                                      + flint.arb(Z) ** 2 / 8).mid()))
        out["2s p4"] = abs(float(((sum((c[i, 0] * Pc[i, 0] for i in range(2)), flint.arb(0)) / cs)
                                  - 13 * flint.arb(Z) ** 4 / 16).mid()))
        # 2s is an eigenvector: H c = E S c
        out["2s eigvec"] = max(abs(float((Hc[i, 0] + flint.arb(Z) ** 2 / 8 * Sc[i, 0]).mid())) for i in range(2))
        # channel 1 with 3p in the span (1s's channel): 3p = S_1 (1 - Z r/6) e^(-Z r/3)
        z3 = flint.arb(Z) / 3
        g1 = GRows("1s", Z, [(0, z3), (1, z3)])
        e1 = g1.ch[1]
        c = flint.arb_mat([[1], [-flint.arb(Z) / 6]])
        Sc, Hc, Pc = e1["S"] * c, e1["H"] * c, e1["P4"] * c
        out["3p eigvec"] = max(abs(float((Hc[i, 0] + flint.arb(Z) ** 2 / 18 * Sc[i, 0]).mid())) for i in range(2))
        cs = sum((c[i, 0] * Sc[i, 0] for i in range(2)), flint.arb(0))
        out["3p p4"] = abs(float(((sum((c[i, 0] * Pc[i, 0] for i in range(2)), flint.arb(0)) / cs)
                                  - 5 * flint.arb(Z) ** 4 / 81).mid()))
        # H's symmetry on a steep mixed basis
        g2 = GRows("1s", Z, funcs_of("r2a", Z))
        H = g2.ch[1]["H"]
        out["H symmetry"] = max(abs(float((H[i, j] - H[j, i]).mid())) for i in range(g2.n) for j in range(g2.n))
        # 2p's l = 0 share of <p^2> on span{r^n e^(-Zr/2), n = 0, 1}: exact
        st = t.state("2p", Z)
        w, df, _, _ = st["ch"][0]
        exact0 = w * t.pair(df, df, 0, 2 * st["beta"]) / st["N"]
        e = g0.ch[0]
        x = e["S"].solve(e["cf"])
        share = e["w"] * sum((e["cf"][i, 0] * x[i, 0] for i in range(2)), flint.arb(0)) / g0.N
        out["2p l=0 p2 share"] = abs(float((share - t.arb_of(sp.nsimplify(exact0))).mid()))
    return out


STEPS = (("r2x", "r2xa"), ("r2xa", "r2xq"), ("r2", "r2a"), ("r2", "half"), ("r2xa", "r2xxa"), ("r2xq", "r2xql"),
         ("r2xql", "r2xqll"), ("r2xq", "r2xq deg3"), ("r2xa", "r2xa deg3"), ("r2x", "r2x deg3"))


def table(name="1s", Z=ZDEF, workers=4, dmin=0):
    mp.mp.dps = 60
    ex = t.exact_constants(name, Z)
    A1, p2x = mp.mpf(sp.N(ex["A1"], 60)), mp.mpf(sp.N(ex["p2"], 60))
    lo = 0 if dmin == 0 else 10 ** dmin
    print(f"\n## {name}, Z = {Z}: exact A1 = {mp.nstr(A1, 15)}, <p^2> = {mp.nstr(p2x, 15)}; core: n < {CORE_N} at "
          f"zeta = beta; steep: n < {STEEP_N} (deg3: n < 3); I1 over [{lo}, {K}] by "
          f"{'%d + ' % NT0 if dmin == 0 else ''}{NT} Gauss-Legendre nodes per decade")
    labs = [REF, REF_CHECK, "r2", "half", "r2a", "r2x", "r2xa", "r2xq", "r2xxa", "r2xql", "r2xqll"]
    recs = {lab: rows(lab, name, Z, workers=workers, dmin=dmin) for lab in labs}
    for lab in ("r2xq", "r2xa", "r2x"):
        recs[lab + " deg3"] = rows(lab, name, Z, steep_n=3, workers=workers, dmin=dmin)
    I = {lab: integral(r, dmin) for lab, r in recs.items()}
    rd, rv = I[REF]
    print(f"reference {REF}: int k P dk: dphi part {mp.nstr(rd, 15)}, vertex part {mp.nstr(rv, 15)}; "
          f"{REF_CHECK} - {REF}: {mp.nstr(I[REF_CHECK][0] - rd, 3)}, {mp.nstr(I[REF_CHECK][1] - rv, 3)}")
    print("\n| ladder | functions | dphi gap (lim - A1) | <p^2> gap | dphi part: I1 - ref | vertex part: I1 - ref |")
    print("|---|---|---|---|---|---|")
    for lab, r in recs.items():
        d, v = I[lab]
        print(f"| {lab} | {r['functions']} | {mp.nstr(mp.mpf(r['lim_d']) - A1, 4)} | "
              f"{mp.nstr(mp.mpf(r['p2']) - p2x, 4)} | {mp.nstr(d - rd, 4)} | {mp.nstr(v - rv, 4)} |")
    print(f"\nPointwise (ladder - ref) in k P_L1's parts at k = {', '.join(PTS)}:")
    for lab in recs:
        if lab == REF:
            continue
        dd = [mp.mpf(recs[lab]["rows"][k][0]) - mp.mpf(recs[REF]["rows"][k][0]) for k in PTS]
        vv = [mp.mpf(recs[lab]["rows"][k][1]) - mp.mpf(recs[REF]["rows"][k][1]) for k in PTS]
        print(f"  {lab:11s} dphi " + " ".join(mp.nstr(x, 3) for x in dd) + " | vertex " +
              " ".join(mp.nstr(x, 3) for x in vv))
    print("\nSteps and what is left (I1; 'left' = the finer ladder minus the reference):")
    for a, b in STEPS:
        for part, idx in (("dphi", 0), ("vertex", 1)):
            step = I[b][idx] - I[a][idx]
            left = I[b][idx] - I[REF][idx]
            print(f"  {part:6s} {a} -> {b}: step {mp.nstr(step, 4)}, left {mp.nstr(left, 4)}, "
                  f"left/step {mp.nstr(left / step, 4) if step != 0 else 'inf'}")
    return recs, I


def core2(workers=4):
    """The diffuse 2p (Z = 1) with a second core exponent 2.5 (n < CORE_N), as helium's (5/2, 5/2) set, and with
    one low steep exponent (5): how much of the gap below the ladders' bottom each takes."""
    mp.mp.dps = 60
    name, Z, dmin = "2p", 1, 1
    A1 = mp.mpf(sp.N(t.exact_constants(name, Z)["A1"], 60))
    ref = integral(rows(REF, name, Z, workers=workers, dmin=dmin), dmin)
    print(f"\n## {name}, Z = {Z}, I1 over [10, {K}]: a second core exponent and one low steep exponent")
    print("| ladder | core | functions | dphi gap (lim - A1) | dphi part: I1 - ref | vertex part: I1 - ref |")
    print("|---|---|---|---|---|---|")
    for lab, ec in (("r2xq", ()), ("r2xq", ("2.5",)), ("r2xq5", ()), ("r2xq5", ("2.5",)), ("r2xql", ()),
                    ("r2xa", ("2.5",)), ("r2xxa", ("2.5",))):
        rec = rows(lab, name, Z, workers=workers, dmin=dmin, extra_core=ec)
        d, v = integral(rec, dmin)
        print(f"| {lab} | {'beta' + (' + ' + '+'.join(ec) if ec else '')} | {rec['functions']} | "
              f"{mp.nstr(mp.mpf(rec['lim_d']) - A1, 4)} | {mp.nstr(d - ref[0], 4)} | {mp.nstr(v - ref[1], 4)} |")


def core_scan(workers=4):
    """The diffuse 2p (Z = 1): the delta phi gap against the core's number of powers (Phi's omega analogue)."""
    mp.mp.dps = 60
    name, Z, dmin = "2p", 1, 1
    A1 = mp.mpf(sp.N(t.exact_constants(name, Z)["A1"], 60))
    ref = integral(rows(REF, name, Z, workers=workers, dmin=dmin), dmin)
    print(f"\n## {name}, Z = {Z}, I1 over [10, {K}]: the core's powers (n < CORE_N)")
    print("| ladder | core powers | functions | dphi gap (lim - A1) | dphi part: I1 - ref | vertex part: I1 - ref |")
    print("|---|---|---|---|---|---|")
    for lab in ("r2", "r2xq"):
        for cn in (4, 5, 6, 7, 8):
            rec = rows(lab, name, Z, core_n=cn, workers=workers, dmin=dmin)
            d, v = integral(rec, dmin)
            print(f"| {lab} | n < {cn} | {rec['functions']} | {mp.nstr(mp.mpf(rec['lim_d']) - A1, 4)} | "
                  f"{mp.nstr(d - ref[0], 4)} | {mp.nstr(v - ref[1], 4)} |")


def main(workers=4):
    print("W3c run 86: P_L1's channel ladders in helium's shape on one-electron states (one electron only; estimates on "
          f"finite bases against the reference {REF}; no helium number)")
    table("1s", 2, workers)
    table("2p", 1, workers, dmin=1)
    table("2p", 2, workers, dmin=1)
    core2(workers)
    core_scan(workers)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "scan":
        core_scan(int(sys.argv[2]) if len(sys.argv) > 2 else 4)
    elif len(sys.argv) > 1 and sys.argv[1] == "core2":
        core2(int(sys.argv[2]) if len(sys.argv) > 2 else 4)
    elif len(sys.argv) > 1 and sys.argv[1] == "check":
        for key, val in check().items():
            print(f"{key}: {val:.3e}")
    else:
        main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
