"""R3c (blind checker), run 28: rule DD-2 for D_D (NOTES.md 8bk), the p1.p2 part of PYP16's E_iv (arXiv:1610.04060v1, eq. label
`Eiv`; E_iv = -5 E_D + D_D, NOTES.md 8au), on the plain 3D-even basis de.de_set(Omega, 5/2, 4/5) plus the coalescence families
K_m[psi] and K_m[phi1] (dd_sing.py), every coefficient free. Written and pushed before any of its points was formed; `apply`
applies it as written and reads no published or lead value.

F(p; Omega; m) = D = w [2 b1e^T ce + ce^T Kde ce] on the bordered system Ae ce = be (w = 1/3), psi = S(p), with, on the plain
block (de.build_matrices, de.build_mp, exact, 320-bit arb): A = (E S - H) pi^2 and Kd = (K - k S) pi^2; b, b1 of the plain
functions and the border of the 4m family functions from dd_sing_store.py: -a and -alpha in A, m and mu in Kd, beta[0] in b,
beta[1] in b1. Solved by the Schur complement on the plain block (one factorization per subset; every probe set and every
border column as extra right-hand sides): u = A^-1 b, V = A^-1 a, d = -(alpha + a^T V)^-1 (beta0 + a^T u), c = u + V d.
Any subset J of the border can be solved from the same u, V: K_m[psi] + K_m[phi1] ('m<m>'), K_8[psi] alone (rule ED-2's space,
for the reproduction guard), or none (rule DD-1's plain space).

Run from the repository root, after the stores of NOTES.md 8bk exist:
    python helium/checks/r3c/dd_rule2.py points       # -> out/dd_rule2_points.json
    python helium/checks/r3c/dd_rule2.py apply        # -> out/dd_rule2.json
Every number is an estimate, in units of m alpha^6 per unit m/M, for the atom's level.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
BV = os.path.join(OUT, "b_vectors")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import dd_sing_store as dss  # noqa: E402

W = 1.0 / 3.0
JMAX = 8                       # dampings d = 1..8 in each family (rule ED-2's base m)
OMEGAS = (4, 5, 6, 7, 8, 9, 10)
O_STAR, O_CHECK = 10, 11
M_SERIES = (5, 6, 7, 8)        # the m direction at Omega = O_STAR
O_PSI = 8                      # the psi direction at (O_PSI, JMAX): S(10), S(12), S(14)
O_Q = 6                        # the quadrature point: S(10) at (O_Q, JMAX), ladder4q40 against ladder4q30
DEG_FACTOR = 10.0              # u_deg = DEG_FACTOR * max(|t_9|, |t_10|)
M_FACTOR = 2.0                 # u_m = M_FACTOR * max(|mu_7|, |mu_8|)
CHECK_GROWTH = 1.5             # G2': |t_11| <= CHECK_GROWTH * max(|t_9|, |t_10|)
M_GROWTH = 1.5                 # G8: |mu_8| <= M_GROWTH * max(|mu_6|, |mu_7|)
NOISE_FRAC = 0.1               # G1
DQ_FRAC = 0.1                  # G4
SMALL = 0.1                    # the psi direction is small if s_max <= SMALL * u_deg
R_MAX = 0.9
B_REL = 1e-13                  # G5: b, b1 against the dd stores (norm-relative)
EL_REL = 1e-12                 # G5: K[psi]'s a, alpha, beta against rule ED-2's stores (relative, max norm)
REPRO_ABS = 1e-12              # G7: reproductions, absolute, plus the two points' probe noise
R30, R40 = "ladder4q30", "ladder4q40"


def family_cols(m, which=("psi", "phi1")):
    """Border indices of K_m[psi] (0 .. 2m-1) and K_m[phi1] (2 JMAX .. 2 JMAX + 2m - 1) in the stores' order."""
    out = []
    if "psi" in which:
        out += list(range(2 * m))
    if "phi1" in which:
        out += list(range(2 * JMAX, 2 * JMAX + 2 * m))
    return out


SUBSETS = {"m8": family_cols(8), "psi8": family_cols(8, ("psi",)), "plain": []}
SUBSETS.update({f"m{m}": family_cols(m) for m in M_SERIES})


class ExtDerivD:
    """Exact S, H, K on a 3D-even basis (built once), and the bordered derivative on any subset of the plain functions and of
    the border."""

    def __init__(self, basis, prec=320, mats=None):
        import de
        import flint
        if mats is None:
            H, S = de.build_matrices(basis, 2)
            K = de.build_mp(basis)
        else:
            H, S, K = mats
        flint.ctx.prec = prec
        self.prec = prec
        self.H, self.S, self.K = flint.arb_mat(H), flint.arb_mat(S), flint.arb_mat(K)

    def solve(self, E_str, k_str, idx, sets, subsets):
        """sets: dicts with 'b', 'b1' (n,), 'a', 'm' (nf, n), 'alpha', 'mu' (nf, nf), 'beta' (2, nf), the plain arrays in the
        order of idx. Returns, for each set, {name: (D, E_D)} for each border subset J (subsets: name -> list of border
        indices): D = w [2 b1e^T ce + ce^T Kde ce] and E_D = w be^T ce on the plain functions idx plus the border J."""
        import flint
        flint.ctx.prec = self.prec
        pi2 = flint.arb.pi() ** 2
        E, kk = flint.arb(E_str), flint.arb(k_str)
        n = len(idx)
        nf = sets[0]["a"].shape[0]
        M = flint.arb_mat(n, n)
        Kd = flint.arb_mat(n, n)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                s = self.S[i, j]
                M[p, q] = (s * E - self.H[i, j]) * pi2
                Kd[p, q] = (self.K[i, j] - kk * s) * pi2
        A = lambda x: flint.arb(repr(float(x)))  # noqa: E731
        rhs = flint.arb_mat(n, (1 + nf) * len(sets))
        for t, el in enumerate(sets):
            o = (1 + nf) * t
            for p in range(n):
                rhs[p, o] = A(el["b"][p])
                for c in range(nf):
                    rhs[p, o + 1 + c] = A(el["a"][c][p])
        X = M.solve(rhs, nonstop=True)
        KX = Kd * X
        out = []
        for t, el in enumerate(sets):
            o = (1 + nf) * t
            # u and V's columns, and Kd times them; every small product through two matrix products
            Xs = flint.arb_mat([[X[p, o + c] for c in range(1 + nf)] for p in range(n)])
            KXs = flint.arb_mat([[KX[p, o + c] for c in range(1 + nf)] for p in range(n)])
            L = flint.arb_mat([[A(el["b"][p]), A(el["b1"][p])] + [A(el["a"][c][p]) for c in range(nf)] +
                               [A(el["m"][c][p]) for c in range(nf)] for p in range(n)])
            R = L.transpose() * Xs                     # rows b, b1, a_c, m_c; columns u, V_c
            Qm = Xs.transpose() * KXs                  # Q[c][e] = X_c^T Kd X_e
            Rb = [R[0, c] for c in range(1 + nf)]
            Rb1 = [R[1, c] for c in range(1 + nf)]
            Ra = [[R[2 + j, c] for c in range(1 + nf)] for j in range(nf)]
            Rm = [[R[2 + nf + j, c] for c in range(1 + nf)] for j in range(nf)]
            Q = [[Qm[c, e] for e in range(1 + nf)] for c in range(1 + nf)]
            al, mu, be = el["alpha"], el["mu"], el["beta"]
            res = {}
            for name, J in subsets.items():
                k = len(J)
                if k == 0:
                    d = []
                else:
                    Sm = flint.arb_mat(k, k)
                    r = flint.arb_mat(k, 1)
                    for x, jx in enumerate(J):
                        r[x, 0] = A(be[0][jx]) + Ra[jx][0]
                        for y, jy in enumerate(J):
                            Sm[x, y] = A(al[jx][jy]) + Ra[jx][1 + jy]
                    sol = Sm.solve(r, nonstop=True)
                    d = [-sol[x, 0] for x in range(k)]
                # c = u + V_J d; every product below through the precomputed R and Q
                b1c = Rb1[0] + sum((Rb1[1 + jx] * d[x] for x, jx in enumerate(J)), flint.arb(0))
                bc = Rb[0] + sum((Rb[1 + jx] * d[x] for x, jx in enumerate(J)), flint.arb(0))
                cKc = Q[0][0]
                for x, jx in enumerate(J):
                    cKc += 2 * Q[0][1 + jx] * d[x]
                    for y, jy in enumerate(J):
                        cKc += d[x] * Q[1 + jx][1 + jy] * d[y]
                tot = 2 * (b1c + sum((A(be[1][jx]) * d[x] for x, jx in enumerate(J)), flint.arb(0))) + cKc
                for x, jx in enumerate(J):
                    mc = Rm[jx][0] + sum((Rm[jx][1 + jy] * d[y] for y, jy in enumerate(J)), flint.arb(0))
                    tot += 2 * mc * d[x]
                    for y, jy in enumerate(J):
                        tot += d[x] * A(mu[jx][jy]) * d[y]
                e_val = bc + sum((A(be[0][jx]) * d[x] for x, jx in enumerate(J)), flint.arb(0))
                res[name] = (W * float(tot.mid()), W * float(e_val.mid()))
            out.append(res)
        return out


def probe_sets(el, seed=3, count=2):
    """[el, then `count` probes: relative 1e-13 on every input element (alpha and mu kept symmetric)]."""
    rng = np.random.default_rng(seed)
    out = [el]
    for _ in range(count):
        p = {}
        for key in ("a", "m", "b", "b1", "beta"):
            p[key] = el[key] * (1 + 1e-13 * rng.standard_normal(el[key].shape))
        for key in ("alpha", "mu"):
            R = rng.standard_normal(el[key].shape)
            p[key] = el[key] * (1 + 1e-13 * (R + R.T) / 2)
        out.append(p)
    return out


# ------------------------------------------------------------------------------------------------------------------
# inputs


def load_inputs(m, quad, omax, lo, hi):
    zc = np.load(dss.path(m, quad, "cross", JMAX, omax, lo, hi))
    zf = np.load(dss.path(m, quad, "family", JMAX))
    el = {"keys": [tuple(k) for k in json.loads(str(zc["keys"]))], "b": np.asarray(zc["b"][0]),
          "b1": np.asarray(zc["b"][1]), "a": np.asarray(zc["a"]), "m": np.asarray(zc["m"])}
    for key in ("alpha", "mu", "sigma", "beta"):
        el[key] = np.asarray(zf[key])
    meta = {key: str(zc[key]) for key in ("energy", "k", "family", "quad")}
    meta_f = {key: str(zf[key]) for key in ("energy", "k", "family", "quad")}
    return el, meta, meta_f


def restrict(el, pos):
    """The plain arrays of el at the store positions pos (in that order)."""
    out = dict(el)
    out["b"], out["b1"] = el["b"][pos], el["b1"][pos]
    out["a"], out["m"] = el["a"][:, pos], el["m"][:, pos]
    return out


def _rel(x, y):
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    return float(np.max(np.abs(x - y)) / max(float(np.max(np.abs(y))), 1e-300))


def consistency(m, quad, el, meta, meta_f):
    """G5 for one psi and rule: energy and k strings; b, b1 against the dd stores (shared functions); K[psi]'s a, beta against
    rule ED-2's stores (ed_rule2.assemble over the stores that exist for this psi and rule, j <= 8 or 7) and alpha's leading
    block against ED-2's alpha store."""
    import ed_rule2
    import ed_store
    c = {}
    energy = ed_store._energy(m)
    c["energy strings"] = meta["energy"] == meta_f["energy"] == energy
    c["k strings (cross, family)"] = meta["k"] == meta_f["k"]
    c["family strings"] = meta["family"] == meta_f["family"] == json.dumps(ed_store.family(JMAX))
    # b, b1 against the dd stores
    dd = {(14, R30): "dd_single_14_de11_ladder4q30", (10, R30): "dd_single_10_de10_ladder4q30",
          (12, R30): "dd_single_12_de10_ladder4q30"}.get((m, quad))
    if dd is not None:
        z = np.load(os.path.join(BV, dd + ".npz"))
        dk = [tuple(k) for k in json.loads(str(z["keys"]))]
        dpos = {k: i for i, k in enumerate(dk)}
        shared = [i for i, k in enumerate(el["keys"]) if k in dpos]
        o = [dpos[el["keys"][i]] for i in shared]
        nb = np.linalg.norm(z["b"][o])
        c["b vs dd store (norm-relative)"] = float(np.linalg.norm(el["b"][shared] - z["b"][o]) / nb)
        c["b1 vs dd store (norm-relative)"] = float(np.linalg.norm(el["b1"][shared] - z["b1"][o]) / np.linalg.norm(z["b1"][o]))
        c["b, b1 shared functions"] = len(shared)
        c["k string vs dd store"] = meta["k"] == str(z["p_mean"])
        c["energy vs dd store"] = str(z["energy"]) == energy
        c["b ok"] = c["b vs dd store (norm-relative)"] <= B_REL and c["b1 vs dd store (norm-relative)"] <= B_REL
    # K[psi]'s elements against rule ED-2's stores
    specs = {(14, R30): ([(0, 8, 1, 6), (0, 8, 7, 8), (9, 9, 1, 6), (9, 9, 7, 8)], 8, "alpha_j9", 2),
             (10, R30): ([(0, 8, 1, 7)], 7, "alpha_j7", None), (12, R30): ([(0, 8, 1, 5), (0, 8, 6, 7)], 7, "alpha_j7", None),
             (10, R40): ([(0, 8, 1, 7)], 7, "alpha_j7", None)}
    sp = specs.get((m, quad))
    if sp is not None:
        ab, jm, aname, nparts = sp
        stores = [np.load(ed_store.path(m, quad, "ab", lo, hi, jx, j0=j0)) for lo, hi, j0, jx in ab]
        if (m, quad) == (14, R30):
            stores.append(np.load(ed_store.path(m, quad, "ab", 10, 10, 9)))
        target = []
        for z in stores:
            target += [tuple(k) for k in json.loads(str(z["keys"])) if tuple(k) not in set(target)]
        tpos = {k: i for i, k in enumerate(target)}
        (eb, ecols, ebeta), chk = ed_rule2.assemble([list(k) for k in target], stores, jm)
        shared = [i for i, k in enumerate(el["keys"]) if k in tpos]
        o = [tpos[el["keys"][i]] for i in shared]
        c["ED-2 stores complete"] = bool(chk["complete"])
        c["a of K[psi] vs ED-2 (relative)"] = _rel(el["a"][:2 * jm][:, shared], ecols[:, o])
        c["beta of K[psi] vs ED-2 (relative)"] = _rel(el["beta"][0][:2 * jm], ebeta)
        c["b vs ED-2 (norm-relative)"] = float(np.linalg.norm(el["b"][shared] - eb[o]) / np.linalg.norm(eb[o]))
        c["ED-2 shared functions"] = len(shared)
        if nparts:
            al, _ = ed_rule2.alpha_sum([ed_store.path(m, quad, "alpha", jmax=9, i=i, n=2) for i in range(2)])
        else:
            al = np.load(ed_store.path(m, quad, "alpha", jmax=jm))["alpha"]
        k2 = 2 * jm
        c["alpha of K[psi] vs ED-2 (relative)"] = float(np.max(np.abs(el["alpha"][:k2, :k2] - al[:k2, :k2]) /
                                                              np.abs(al[:k2, :k2])))
        c["elements ok"] = (c["ED-2 stores complete"] and c["a of K[psi] vs ED-2 (relative)"] <= EL_REL and
                            c["beta of K[psi] vs ED-2 (relative)"] <= EL_REL and
                            c["alpha of K[psi] vs ED-2 (relative)"] <= EL_REL and c["b vs ED-2 (norm-relative)"] <= B_REL)
    return {k: (bool(v) if isinstance(v, (bool, np.bool_)) else v) for k, v in c.items()}


# ------------------------------------------------------------------------------------------------------------------
# points


def _wait(paths, poll=20):
    while not all(os.path.exists(p) for p in paths):
        time.sleep(poll)


def _row(vals, name):
    d0 = vals[0][name][0]
    e0 = vals[0][name][1]
    return [d0, max(abs(v[name][0] - d0) for v in vals[1:]), e0, max(abs(v[name][1] - e0) for v in vals[1:])]


def points():
    import de
    import ed_store
    t0 = time.time()
    basis = de.de_set(O_CHECK, *dss.PAIR)
    keys = [tuple(k) for k in dss.keys(basis)]
    pos = {k: i for i, k in enumerate(keys)}
    der = ExtDerivD(basis)
    print(json.dumps({"built": len(basis), "seconds": round(time.time() - t0, 1)}), flush=True)
    res = {"rule": "DD-2 (NOTES.md 8bk)", "points": {}, "consistent": {}}
    jobs = [(14, R30, O_CHECK, 0, O_CHECK, list(OMEGAS) + [O_CHECK]), (10, R30, O_PSI, 0, O_PSI, [O_Q, O_PSI]),
            (12, R30, O_PSI, 0, O_PSI, [O_PSI]), (10, R40, O_Q, 0, O_Q, [O_Q])]
    for m, quad, omax, lo, hi, omegas in jobs:
        _wait([dss.path(m, quad, "cross", JMAX, omax, lo, hi), dss.path(m, quad, "family", JMAX)])
        el, meta, meta_f = load_inputs(m, quad, omax, lo, hi)
        res["consistent"][f"{m} {quad}"] = consistency(m, quad, el, meta, meta_f)
        energy = ed_store._energy(m)
        for om in omegas:
            sel = [i for i, k in enumerate(el["keys"]) if k[1] + k[2] + k[3] <= om]
            idx = [pos[el["keys"][i]] for i in sel]
            subsets = {"m8": SUBSETS["m8"], "psi8": SUBSETS["psi8"], "plain": []}
            if (m, quad, om) == (14, R30, O_STAR):
                subsets.update({f"m{j}": SUBSETS[f"m{j}"] for j in M_SERIES})
            vals = der.solve(energy, meta["k"], idx, probe_sets(restrict(el, sel)), subsets)
            tag = "Fq" if quad == R40 else "F"
            for name in subsets:
                res["points"][f"{tag}{m}_O{om}_{name}"] = _row(vals, name)
            print(json.dumps({"point": f"{tag}{m}_O{om}", "N": len(idx), "seconds": round(time.time() - t0, 1)}), flush=True)
    res["seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(OUT, "dd_rule2_points.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


# ------------------------------------------------------------------------------------------------------------------
# the rule


def apply(P, cons, ed2, dd1):
    """Rule DD-2. P: name -> [D, noise of D, E_D, noise of E_D]; cons: G5's dicts; ed2, dd1: rule ED-2's and DD-1's stored
    points (for G7)."""
    v = {k: P[k][0] for k in P}
    nz = {k: P[k][1] for k in P}
    F = lambda om, m=8: f"F14_O{om}_m{m}"  # noqa: E731
    out = {"guards": {}}
    g = out["guards"]
    t = {om: v[F(om)] - v[F(om - 1)] for om in OMEGAS[1:]}
    t[O_CHECK] = v[F(O_CHECK)] - v[F(O_STAR)]
    out["degree steps"] = {str(k): t[k] for k in t}
    tmax = max(abs(t[O_STAR - 1]), abs(t[O_STAR]))
    u_deg = DEG_FACTOR * tmax
    mu = {m: v[f"F14_O{O_STAR}_m{m}"] - v[f"F14_O{O_STAR}_m{m - 1}"] for m in M_SERIES[1:]}
    out["m steps"] = {str(k): mu[k] for k in mu}
    u_m = M_FACTOR * max(abs(mu[7]), abs(mu[8]))
    s1 = v[f"F12_O{O_PSI}_m8"] - v[f"F10_O{O_PSI}_m8"]
    s2 = v[f"F14_O{O_PSI}_m8"] - v[f"F12_O{O_PSI}_m8"]
    smax = max(abs(s1), abs(s2))
    out["psi steps"] = [s1, s2]
    if smax <= SMALL * u_deg:
        T_psi, u_psi, g["G3 psi"] = 0.0, 2 * smax, True
    else:
        r = s2 / s1 if s1 != 0 else float("inf")
        ok = s1 * s2 > 0 and r < R_MAX
        g["G3 psi"] = bool(ok)
        T_psi = s2 * r / (1 - r) if ok else 0.0
        u_psi = 2 * abs(s2) + abs(T_psi)
    dq = v[f"Fq10_O{O_Q}_m8"] - v[f"F10_O{O_Q}_m8"]
    used = [F(om) for om in (O_STAR - 2, O_STAR - 1, O_STAR)] + [f"F14_O{O_STAR}_m{m}" for m in (6, 7, 8)] + \
        [f"F{p}_O{O_PSI}_m8" for p in (10, 12, 14)] + [f"Fq10_O{O_Q}_m8", f"F10_O{O_Q}_m8"]
    noise = max(nz[k] for k in used)
    V = v[F(O_STAR)] + T_psi
    u = u_deg + u_m + u_psi + abs(dq) + noise
    out.update({"V": V, "u": u, "parts": {"degree": u_deg, "m": u_m, "psi": u_psi, "dq": dq, "noise": noise,
                                          "T_psi": T_psi}})
    g["G1 noise"] = noise <= NOISE_FRAC * u
    g["G2' check step"] = abs(t[O_CHECK]) <= CHECK_GROWTH * tmax
    g["G4 quadrature"] = abs(dq) <= DQ_FRAC * u
    g["G5 stores"] = all(c.get("b ok", True) and c.get("elements ok", True) and c["energy strings"] and
                         c["k strings (cross, family)"] and c["family strings"] and c.get("k string vs dd store", True) and
                         c.get("energy vs dd store", True) for c in cons.values())
    g["G6 check point"] = abs(v[F(O_CHECK)] - V) <= u
    g["G8 m steps"] = abs(mu[8]) <= M_GROWTH * max(abs(mu[6]), abs(mu[7]))
    # G7: reproductions of rule ED-2's points (K_8[psi] alone) and of rule DD-1's (no border)
    rep = {}
    for om in OMEGAS:
        key = f"F14_O{om}_m8"
        e2 = ed2[key]
        rep[f"E_D ED-2 O{om}"] = abs(P[f"F14_O{om}_psi8"][2] - e2[0]) - (REPRO_ABS + e2[1] + P[f"F14_O{om}_psi8"][3])
    for om in list(OMEGAS) + [O_CHECK]:
        d1 = dd1[f"F14_O{om}"]
        p = P[f"F14_O{om}_plain"]
        rep[f"D_D DD-1 O{om}"] = abs(p[0] - d1[0]) - (REPRO_ABS + d1[1] + p[1])
        rep[f"E_D DD-1 O{om}"] = abs(p[2] - d1[2]) - (REPRO_ABS + d1[3] + p[3])
    out["reproduction margins (negative = within)"] = rep
    g["G7 reproductions"] = all(x <= 0 for x in rep.values())
    out["check point"] = {"C11": v[F(O_CHECK)], "t11": t[O_CHECK], "C11 - V": v[F(O_CHECK)] - V, "noise C11": nz[F(O_CHECK)]}
    g = {k: bool(x) for k, x in g.items()}
    out["guards"] = g
    out["outcome"] = "value" if all(g.values()) else "no value: " + ", ".join(k for k, x in g.items() if not x)
    if not all(g.values()):
        out["rejected V"], out["rejected u"] = out.pop("V"), out.pop("u")
    return out


def main():
    if sys.argv[1] == "points":
        points()
        return
    with open(os.path.join(OUT, "dd_rule2_points.json")) as fh:
        pts = json.load(fh)
    with open(os.path.join(OUT, "ed_rule2_points_14.json")) as fh:
        ed2 = json.load(fh)["points"]
    with open(os.path.join(OUT, "dd_rule1_points_14.json")) as fh:
        dd1 = json.load(fh)["points"]
    res = apply(pts["points"], pts["consistent"], ed2, dd1)
    res["rule"] = "DD-2 (NOTES.md 8bk)"
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "dd_rule2.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
