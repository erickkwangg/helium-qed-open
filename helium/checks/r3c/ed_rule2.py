"""R3c (blind checker), run 14: rule ED-2 for E_D (NOTES.md 5ai). The rule was fixed and pushed before any solve on its new
stores and before any of its new points; `apply` applies it as written and reads no published or lead value.

F(p; Omega; m) = E_D with psi = S(p) on the response space spanned by de.de_set(Omega, 5/2, 4/5) (kinds 1 and 3) and the family
K_m of NOTES.md 5aa (g_j chi_y, g_j chi_z, j = 1..m, g_j = (1 + r/2)^-j), every coefficient free; weight 1/3. As rule ED-1
(ed_rule1.py): A = (E S - H) pi^2 exact (de.py) on the subset, E psi's energy, F = (1/3)(b^T u - g^T C^-1 g) by
ed_trial4.bordered_general in 320-bit arb, one factorization per subset; noise = the larger shift under two probes of relative
1e-13 on every input (seed 3). A point is [value, noise, sum of the chi_y coefficients, sum of the chi_z coefficients].

Inputs are put together from several stores by function key (`assemble`): every (function, j) entry must be covered, and
where two stores hold the same quantity (b, or beta of one j) they must agree. psi = S(14) is solved on
B14 = subset(0, 8) + subset(9, 9) + subset(10, 10) of de_set(10) (572 functions; the first 330 and 440 are ED-1's subsets
in ED-1's order), with j = 1..9; S(10), S(12), S(16) on subset(0, 8) with j = 1..7; S(10) also on ladder4q40.

Run from the repository root, after the stores of NOTES.md 5ai exist:
    python helium/checks/r3c/ed_rule2.py points P        # P = 14, 10, 12, 16 -> out/ed_rule2_points_<P>.json
    python helium/checks/r3c/ed_rule2.py apply           # -> out/ed_rule2.json
Every number is an estimate (double-precision quadrature on variational wave functions, solved in 320-bit arb).
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ec_rule1 as r1  # noqa: E402
import ed_rule1  # noqa: E402
import ed_store  # noqa: E402

R30, R40 = "ladder4q30", "ladder4q40"
O_STAR, M_STAR = 9, 8          # the base point F(14; 9; 8)
OMEGAS = (4, 5, 6, 7, 8, 9)    # the degree series at m = 8
O_PSI, M_PSI = 8, 7            # the psi direction and the quadrature point: the largest (Omega, m) stored for every psi
G1_MAX = 1e-8                  # largest allowed noise of a point used, absolute
G3_TOL = 1e-12                 # a step of nested responses may rise by at most this much
G4_RATIO = 0.5                 # |mu_8| <= G4_RATIO * max(|mu_6|, |mu_7|) at Omega 9
G6_MAX = 1e-8                  # largest allowed quadrature change dq
COEF_TOL = 0.1                 # G7
SMALL = 0.1                    # the psi direction is small if s_max <= SMALL * U_deg
CHECK_NOISE = 0.1              # the noise of the degree and m check points must be at most CHECK_NOISE * u
REPRO_MAX = 1e-12              # G2: reproductions of earlier points, absolute
STORE_REL = 1e-14              # G2: the same quantity in two stores (b norm-relative, beta and a relative)
ALPHA_REL = 1e-13              # G2: alpha's leading block against the earlier alpha stores, elementwise relative
TRIAL6 = os.path.join(OUT, "ed_trial6_run13.json")


def b14_basis():
    return ed_store.subset(0, 8) + ed_store.subset(9, 9) + ed_store.subset(10, 10, omega_max=10)


def assemble(target_keys, stores, jmax):
    """(b, cols (2 jmax, N) ordered [(y, 1), (z, 1), (y, 2), ...], beta (2 jmax,)) on the functions target_keys, from 'ab'
    stores (mappings with keys, family, b, a_y, a_z, beta), and a dict of checks: 'complete' (every entry covered, no store
    holds a function outside the target), and the largest disagreement where two stores hold the same entry (b: norm-relative;
    a: norm-relative per column; beta: relative)."""
    pos = {tuple(k): i for i, k in enumerate(target_keys)}
    n = len(target_keys)
    b = np.full(n, np.nan)
    cols = np.full((2 * jmax, n), np.nan)
    beta = np.full(2 * jmax, np.nan)
    dev = {"b": 0.0, "a": 0.0, "beta": 0.0}
    outside = False
    for z in stores:
        raw = [tuple(k) for k in json.loads(str(z["keys"]))]
        sel = [i for i, k in enumerate(raw) if k in pos]
        outside |= len(sel) < len(raw)
        idx = np.array([pos[raw[i]] for i in sel], dtype=int)
        zb = np.asarray(z["b"])[sel]
        have = ~np.isnan(b[idx])
        if have.any():
            dev["b"] = max(dev["b"], float(np.max(np.abs(zb[have] - b[idx][have]))))
        b[idx[~have]] = zb[~have]
        js = [int(d[1]) for d in json.loads(str(z["family"]))]
        for r, j in enumerate(js):
            if j > jmax:
                continue
            for c, name in ((2 * (j - 1), "a_y"), (2 * (j - 1) + 1, "a_z")):
                za = np.asarray(z[name])[r][sel]
                h = ~np.isnan(cols[c][idx])
                if h.any():
                    scale = max(float(np.max(np.abs(za))), 1e-300)
                    dev["a"] = max(dev["a"], float(np.max(np.abs(za[h] - cols[c][idx][h]))) / scale)
                cols[c][idx[~h]] = za[~h]
                zbeta = float(np.asarray(z["beta"])[r][c - 2 * (j - 1)])
                if np.isnan(beta[c]):
                    beta[c] = zbeta
                else:
                    dev["beta"] = max(dev["beta"], abs(zbeta - beta[c]) / max(abs(beta[c]), 1e-300))
    complete = not outside and not np.isnan(b).any() and not np.isnan(cols).any() and not np.isnan(beta).any()
    dev["b"] = dev["b"] / max(float(np.nanmax(np.abs(b))), 1e-300) if complete else float("inf")
    checks = {"complete": bool(complete), "b disagreement (norm-relative)": dev["b"],
              "a disagreement (norm-relative)": dev["a"], "beta disagreement (relative)": dev["beta"]}
    return (b, cols, beta), checks


def alpha_sum(paths):
    """alpha_family from the parts of a store (summed over the parts of the rule's points), symmetrized."""
    zs = [np.load(p) for p in paths]
    al = sum(np.asarray(z["alpha"]) for z in zs)
    return (al + al.T) / 2, zs


def block_rel(big, small):
    k = small.shape[0]
    return float(np.max(np.abs(big[:k, :k] - small) / np.abs(small)))


def _family_ok(z, j0, jmax):
    return json.loads(str(z["family"])) == [list(d) for d in ed_store.family(jmax, j0)]


def inputs_14(rule=R30):
    """S(14) on B14 with j = 1..9: the stores of rule ED-1 (j <= 6, degree <= 9), of trial 6 and run 13 (j = 7, 8, degree <= 9)
    and of run 14 (j = 9 on degree <= 9; degree 10 with j <= 9; alpha for j <= 9 in two parts)."""
    p = 14
    energy = ed_store._energy(p)
    specs = [(0, 8, 1, 6, None), (0, 8, 7, 8, None), (9, 9, 1, 6, None), (9, 9, 7, 8, None), (0, 9, 9, 9, None),
             (10, 10, 1, 9, 10)]
    stores, fam_ok, keys_ok = [], True, True
    for lo, hi, j0, jmax, omax in specs:
        z = np.load(ed_store.path(p, rule, "ab", lo, hi, jmax, j0=j0))
        stores.append(z)
        fam_ok &= _family_ok(z, j0, jmax)
        want = ed_store.subset(lo, hi, omega_max=omax or ed_store.OMEGA_MAX)
        keys_ok &= json.loads(str(z["keys"])) == ed_store.keys(want)
    basis = b14_basis()
    inp, checks = assemble(ed_store.keys(basis), stores, 9)
    alpha, zas = alpha_sum([ed_store.path(p, rule, "alpha", jmax=9, i=i, n=2) for i in range(2)])
    fam_ok &= all(_family_ok(z, 1, 9) for z in zas)
    al6 = np.load(ed_store.path(p, rule, "alpha", jmax=6))["alpha"]
    halves8 = [np.load(ed_store.path(p, rule, "alpha", jmax=8, i=i, n=2))["alpha"] for i in range(2)]
    al8 = halves8[0] + halves8[1]
    al8 = (al8 + al8.T) / 2
    energies = [str(z["energy"]) for z in stores + zas]
    checks.update({"energies": all(e == energy for e in energies), "families": bool(fam_ok), "keys": bool(keys_ok),
                   "alpha 16 x 16 vs trial 6 (relative)": block_rel(alpha, al8),
                   "alpha 12 x 12 vs ED-1 (relative)": block_rel(alpha, al6)})
    return (*inp, alpha), energy, basis, checks


def inputs_8(p, rule=R30):
    """S(p) on subset(0, 8) with j = 1..7: S(10) from one store (run 13; ladder4q30 or, run 14, ladder4q40), S(12) and S(16)
    from ED-1's j <= 5 store and run 13's j = 6, 7 store; alpha for j <= 7 (run 13 or 14)."""
    energy = ed_store._energy(p)
    specs = [(1, 7)] if p == 10 else [(1, 5), (6, 7)]
    stores, fam_ok = [], True
    for j0, jmax in specs:
        z = np.load(ed_store.path(p, rule, "ab", 0, 8, jmax, j0=j0))
        stores.append(z)
        fam_ok &= _family_ok(z, j0, jmax)
    basis = ed_store.subset(0, 8)
    keys_ok = all(json.loads(str(z["keys"])) == ed_store.keys(basis) for z in stores)
    inp, checks = assemble(ed_store.keys(basis), stores, 7)
    za = np.load(ed_store.path(p, rule, "alpha", jmax=7))
    alpha = np.asarray(za["alpha"])
    fam_ok &= _family_ok(za, 1, 7)
    energies = [str(z["energy"]) for z in stores + [za]]
    checks.update({"energies": all(e == energy for e in energies), "families": bool(fam_ok), "keys": bool(keys_ok)})
    if p in (12, 16):
        checks["alpha 10 x 10 vs ED-1 (relative)"] = block_rel(alpha, np.load(ed_store.path(p, rule, "alpha", jmax=5))["alpha"])
    return (*inp, alpha), energy, basis, checks


def consistent(checks):
    ok = checks["complete"] and checks["energies"] and checks["families"] and checks["keys"]
    ok &= all(checks[k] <= STORE_REL for k in ("b disagreement (norm-relative)", "a disagreement (norm-relative)",
                                               "beta disagreement (relative)"))
    ok &= all(v <= ALPHA_REL for k, v in checks.items() if k.startswith("alpha"))
    return bool(ok)


def points(which):
    t0 = time.time()
    rows, info = {}, {}
    if which == "14":
        inp, energy, basis, checks = inputs_14()
        A = ed_rule1.amatrix(basis, energy)
        want = {f"F14_O{o}_m{m}": (o, m, None) for o in range(4, 11) for m in range(1, 10)}
        rows.update(ed_rule1.solve_named(A, basis, inp, want))
        info["14"] = checks
        rows["consistent_14"] = [1.0 if consistent(checks) else 0.0, 0.0, None, None]
    elif which in ("10", "12", "16"):
        p = int(which)
        inp, energy, basis, checks = inputs_8(p)
        A = ed_rule1.amatrix(basis, energy)
        rows.update(ed_rule1.solve_named(A, basis, inp, {f"F{p}_O8_m{m}": (8, m, None) for m in range(1, 8)}))
        info[which] = checks
        ok = consistent(checks)
        if p == 10:
            inq, energy_q, _, checks_q = inputs_8(10, R40)
            ok_q = consistent(checks_q) and energy_q == energy
            info["10 ladder4q40"] = checks_q
            rows.update(ed_rule1.solve_named(A, basis, inq, {f"Q10_O8_m{m}": (8, m, None) for m in range(1, 8)}))
            rows["consistent_10q40"] = [1.0 if ok_q else 0.0, 0.0, None, None]
        rows[f"consistent_{p}"] = [1.0 if ok else 0.0, 0.0, None, None]
    res = {"rule": "ED-2 (NOTES.md 5ai)", "points": rows, "store checks": info, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, f"ed_rule2_points_{which}.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def earlier():
    """The earlier points this rule reproduces: trial 6's grid F(14; Omega <= 8; m <= 8) and rule ED-1's F(10; 8; 5),
    F(12; 8; 5), C16 = F(16; 8; 5), C9 = F(14; 9; 5)."""
    with open(TRIAL6) as fh:
        grid = json.load(fh)["grid"]
    P = {}
    for w in ("10", "12", "14c9", "16"):
        with open(os.path.join(OUT, f"ed_rule1_points_{w}.json")) as fh:
            P.update(json.load(fh)["points"])
    return {"trial6": {k: v[0] for k, v in grid.items()},
            "ED-1": {"F10_O8_m5": P["F10_O8_m5"][0], "F12_O8_m5": P["F12_O8_m5"][0], "F16_O8_m5": P["C16"][0],
                     "F14_O9_m5": P["C9"][0]}}


def _fail(out, g):
    out["guards"] = g
    out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
    return out


def apply(P, E):
    """Rule ED-2. P: name -> [value, noise, y sum, z sum] (this rule's points); E: earlier() (the points it reproduces)."""
    deg = [f"F14_O{o}_m{M_STAR}" for o in OMEGAS]
    ms = [f"F14_O{O_STAR}_m{m}" for m in (5, 6, 7, 8)]
    psi = [f"F{p}_O{O_PSI}_m{M_PSI}" for p in (10, 12, 14)]
    q = f"Q10_O{O_PSI}_m{M_PSI}"
    checks = [f"F16_O{O_PSI}_m{M_PSI}", f"F14_O10_m{M_STAR}", f"F14_O{O_STAR}_m9"]
    repro = [f"F14_{k}" for k in E["trial6"]] + list(E["ED-1"])
    flags = [f"consistent_{k}" for k in ("14", "10", "10q40", "12", "16")]
    need = sorted(set(deg + ms + psi + [q] + checks + repro + flags))
    out = {"missing": [k for k in need if k not in P]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {k: P[k][0] for k in P}
    nz = {k: P[k][1] for k in P}
    used = sorted(set(deg + ms + psi + [q]))
    g = {"G1 rounding": all(nz[k] <= G1_MAX for k in used)}
    rep = {"trial 6 grid (largest)": max(abs(v[f"F14_{k}"] - x) for k, x in E["trial6"].items())}
    rep.update({k: v[k] - x for k, x in E["ED-1"].items()})
    g["G2 reproduction"] = all(abs(x) <= REPRO_MAX for x in rep.values()) and all(v[f] == 1.0 for f in flags)
    t = {o: v[f"F14_O{o}_m{M_STAR}"] - v[f"F14_O{o - 1}_m{M_STAR}"] for o in OMEGAS[1:]}
    mu = {m: v[f"F14_O{O_STAR}_m{m}"] - v[f"F14_O{O_STAR}_m{m - 1}"] for m in (6, 7, 8)}
    g["G3 monotone"] = all(x <= G3_TOL for x in list(t.values()) + list(mu.values()))
    small_m = all(abs(x) < r1.FLOOR for x in mu.values())
    g["G4 m direction"] = small_m or abs(mu[8]) <= G4_RATIO * max(abs(mu[6]), abs(mu[7]))
    m_prev = max(abs(mu[7]), abs(mu[8]))          # U_m = 2 m_prev; G11 bounds the step to m = 9 by m_prev
    T_deg, i_deg, ok_deg = r1.tail(t, O_STAR, "degree")
    g["G5 degree"] = ok_deg
    dq = v[q] - v[f"F10_O{O_PSI}_m{M_PSI}"]
    g["G6 quadrature"] = abs(dq) <= G6_MAX and nz[q] <= G1_MAX
    base = f"F14_O{O_STAR}_m{M_STAR}"
    ysum, zsum = P[base][2], P[base][3]
    g["G7 coefficient sums"] = abs(ysum - 1) <= COEF_TOL and abs(zsum - 1) <= COEF_TOL
    s = {1: v[psi[1]] - v[psi[0]], 2: v[psi[2]] - v[psi[1]]}
    out.update({"degree steps": t, "degree": i_deg, "m steps": mu, "psi steps": s, "dq": dq,
                "coefficient sums": [ysum, zsum], "reproductions": rep})
    if not ok_deg:
        return _fail(out, g)
    U_deg = 2 * abs(t[O_STAR]) + abs(T_deg)
    U_m = 2 * m_prev
    s_max = max(abs(s[1]), abs(s[2]))
    if s_max <= SMALL * U_deg:
        T_psi, U_psi, ok_psi = 0.0, 2 * s_max, True
        i_psi = {"small": True, "s_max": s_max, "U_deg": U_deg}
    elif abs(s[1]) < r1.FLOOR and abs(s[2]) < r1.FLOOR:
        T_psi, U_psi, ok_psi = 0.0, 2 * s_max, True
        i_psi = {"small": False, "converged": True}
    else:
        r_psi = s[2] / s[1] if s[1] != 0 else float("inf")
        ok_psi = s[1] * s[2] > 0 and r_psi < r1.R_MAX
        T_psi = s[2] * r_psi / (1 - r_psi) if ok_psi else None
        U_psi = 2 * abs(s[2]) + abs(T_psi) if ok_psi else None
        i_psi = {"small": False, "r_psi": r_psi}
    g["G8 psi"] = ok_psi
    out["psi"] = i_psi
    if not ok_psi:
        return _fail(out, g)
    d_noise = max(nz[k] for k in used)
    V = v[base] + T_deg + T_psi
    parts = {"degree: 2|t_9| + |T_deg|": U_deg, "m: 2 max(|mu_7|, |mu_8|)": U_m,
             "psi: " + ("2 s_max" if i_psi.get("small") or i_psi.get("converged") else "2|s2| + |T_psi|"): U_psi,
             "quadrature |dq|": abs(dq), "d_noise": d_noise}
    u = sum(parts.values())
    s3 = v[checks[0]] - v[psi[2]]
    t10 = v[checks[1]] - v[base]
    mu9 = v[checks[2]] - v[base]
    g["G9 psi check"] = abs(s3) <= U_psi and nz[checks[0]] <= G1_MAX
    g["G10 degree check"] = (-abs(t[O_STAR]) <= t10 <= G3_TOL and v[checks[1]] >= V - u
                             and nz[checks[1]] <= CHECK_NOISE * u)
    g["G11 m check"] = -m_prev <= mu9 <= G3_TOL and v[checks[2]] >= V - u and nz[checks[2]] <= CHECK_NOISE * u
    out.update({"T_deg": T_deg, "T_m": 0.0, "T_psi": T_psi, f"base F(14; {O_STAR}; {M_STAR})": v[base], "V": V, "u": u,
                "u parts": parts, "checks": {"s3": s3, "U_psi": U_psi, "noise C16": nz[checks[0]], "t_10": t10,
                                             "noise C10": nz[checks[1]], "mu_9": mu9, "noise Cm9": nz[checks[2]],
                                             "V - u": V - u},
                "guards": g})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        for k in ("V", "u"):
            out["rejected " + k] = out.pop(k)
        return out
    out["outcome"] = "value"
    return out


def main():
    if sys.argv[1] == "points":
        points(sys.argv[2])
        return
    P = {}
    for w in ("14", "10", "12", "16"):
        with open(os.path.join(OUT, f"ed_rule2_points_{w}.json")) as fh:
            P.update(json.load(fh)["points"])
    res = apply(P, earlier())
    for key in ("degree steps", "m steps", "psi steps"):
        if key in res:
            res[key] = {str(k): x for k, x in res[key].items()}
    res = {"rule": "ED-2 (NOTES.md 5ai)", "points": P, **res}
    print(json.dumps({k: res[k] for k in res if k != "points"}, indent=1))
    with open(os.path.join(OUT, "ed_rule2.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
