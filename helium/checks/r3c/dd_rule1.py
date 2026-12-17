"""R3c (blind checker), run 25: rule DD-1 (NOTES.md 8ba) for D_D, the p1.p2 part of PYP16's E_iv (arXiv:1610.04060v1, eq. label
`Eiv`; E_iv = -5 E_D + D_D, NOTES.md 8au): the derivative of the infinite-mass E_D under H -> H + lambda p1.p2, with E, psi and
the resolvent moving,

    D_D = w [ 2 b1^T c + c^T (K - k S) pi^2 c ],   c = A^-1 b,   A = (E S - H) pi^2,   w = 1/3,

on the plain 3D-even basis de.de_set(Omega, 5/2, 4/5) (kinds 1 and 3; no coalescence functions), S and H exact
(de.build_matrices), K = p1.p2 exact (de.build_mp, derive_eiv.py (8)), b and b1 from dd_store.py, E and k = <p1.p2> of
psi = S(m); solved in 320-bit arb. The plain E_D = w b^T c of each point is kept too (for the reproduction guard).
The rule was fixed and pushed before any of its points; `apply` applies it as written and reads no published or lead value.

Run from the repository root (after the stores of NOTES.md 8ba exist):
    python helium/checks/r3c/dd_rule1.py points 14     # -> out/dd_rule1_points_14.json
    python helium/checks/r3c/dd_rule1.py points psi    # -> out/dd_rule1_points_psi.json
    python helium/checks/r3c/dd_rule1.py apply         # -> out/dd_rule1.json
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

import dd_store  # noqa: E402

W = 1.0 / 3.0
PAIR = dd_store.PAIR
OMEGAS = (4, 5, 6, 7, 8, 9, 10)    # the degree series at psi = S(14)
O_STAR = 10                         # the base point F(14; 10)
O_CHECK = 11                        # the degree check point C11 = F(14; 11)
PSI_PROBE_SEEDS = (3, 11)           # two probes per seed, relative 1e-13 on every element of b and b1
NOISE_FRAC = 0.1                    # G1: noise of every point used (and of the check points) at most this times u
DQ_FRAC = 0.1                       # G4: |dq| at most this times u
SMALL = 0.1                         # the psi direction is small if s_max <= SMALL * U_deg
R_MAX = 0.9                         # psi ratio limit when the psi direction is not small
REPRO_MAX = 1e-12                   # G6: plain E_D of S(10) against trial 5u, absolute
STORE_REL = 1e-14                   # G6: b against rule ED-2's stores, norm-relative
TRIAL_5U = os.path.join(OUT, "ed_trial_run10.json")


class DerivD:
    """S, H, K exact on a 3D-even basis (built once); for a subset idx, E and k: c = A^-1 b and, for each (b, b1) pair,
    (w b^T c, w [2 b1^T c + c^T (K - k S) pi^2 c]), in one factorization."""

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

    def solve(self, E_str, k_str, idx, pairs):
        import flint
        flint.ctx.prec = self.prec
        pi2 = flint.arb.pi() ** 2
        E, kk = flint.arb(E_str), flint.arb(k_str)
        n = len(idx)
        M = flint.arb_mat(n, n)
        Kd = flint.arb_mat(n, n)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                s = self.S[i, j]
                M[p, q] = (s * E - self.H[i, j]) * pi2
                Kd[p, q] = (self.K[i, j] - kk * s) * pi2
        rhs = flint.arb_mat(n, len(pairs))
        for t, (b, _) in enumerate(pairs):
            for p, i in enumerate(idx):
                rhs[p, t] = flint.arb(repr(float(b[i])))
        C = M.solve(rhs, nonstop=True)
        KC = Kd * C
        out = []
        for t, (_, b1) in enumerate(pairs):
            e = flint.arb(0)
            d = flint.arb(0)
            for p, i in enumerate(idx):
                e += rhs[p, t] * C[p, t]
                d += 2 * flint.arb(repr(float(b1[i]))) * C[p, t] + C[p, t] * KC[p, t]
            out.append((W * float(e.mid()), W * float(d.mid())))
        return out


def with_probes(b, b1, extra=()):
    out = [(b, b1)]
    for seed in PSI_PROBE_SEEDS:
        rng = np.random.default_rng(seed)
        for _ in range(2):
            out.append((b * (1 + 1e-13 * rng.standard_normal(len(b))), b1 * (1 + 1e-13 * rng.standard_normal(len(b1)))))
    return out + list(extra)


def row(vals):
    """[D, noise of D, plain E_D, noise of E_D] from the base and the four probes (the first five results)."""
    e0, d0 = vals[0]
    return [d0, max(abs(v[1] - d0) for v in vals[1:5]), e0, max(abs(v[0] - e0) for v in vals[1:5])]


def _energy(m):
    with open(os.path.join(HERE, "cache", f"2S3_single_{m}.json")) as fh:
        return json.load(fh)["energy"]


def load(m, omega, qname):
    z = np.load(dd_store.path(m, omega, qname))
    return {"b": np.asarray(z["b"]), "b1": np.asarray(z["b1"]), "keys": json.loads(str(z["keys"])),
            "energy": str(z["energy"]), "k": str(z["p_mean"])}


def ed2_b(m):
    """{key: b} from rule ED-2's stores of psi = S(m) (the functions of degree <= 10 for S(14), <= 8 otherwise)."""
    import ed_store
    names = ([("ab", 0, 8, 6, 1), ("ab", 9, 9, 6, 1), ("ab", 10, 10, 9, 1)] if m == 14 else
             [("ab", 0, 8, 7, 1)] if m == 10 else [("ab", 0, 8, 5, 1)])
    out = {}
    for part, lo, hi, jmax, j0 in names:
        z = np.load(ed_store.path(m, "ladder4q30", part, lo, hi, jmax, j0=j0))
        for k, v in zip(json.loads(str(z["keys"])), np.asarray(z["b"])):
            out[tuple(k)] = float(v)
    return out


def b_agreement(st, m):
    """Largest |b - b_ED2| over the shared functions, relative to the largest |b_ED2| (norm-relative), and their number."""
    ref = ed2_b(m)
    pos = {tuple(k): i for i, k in enumerate(st["keys"])}
    shared = [k for k in ref if k in pos]
    dev = max(abs(st["b"][pos[k]] - ref[k]) for k in shared)
    return dev / max(abs(v) for v in ref.values()), len(shared)


def points(which):
    import de
    t0 = time.time()
    rows, cons = {}, {}
    if which == "14":
        basis = de.de_set(O_CHECK, *PAIR)
        der = DerivD(basis)                 # built first: the exact matrices need no store
        print(json.dumps({"built": len(basis), "seconds": round(time.time() - t0, 1)}), flush=True)
        st = load(14, O_CHECK, "ladder4q30")
        sq = load(14, O_STAR, "ladder4q40")
        cons["keys de11 q30"] = st["keys"] == dd_store.keys(basis)
        cons["keys de10 q40"] = sq["keys"] == dd_store.keys(de.de_set(O_STAR, *PAIR))
        cons["energies"] = st["energy"] == sq["energy"] == _energy(14)
        cons["k strings"] = st["k"] == sq["k"]
        dev, n_sh = b_agreement(st, 14)
        cons["b vs ED-2 (norm-relative)"] = dev
        cons["b vs ED-2 shared functions"] = n_sh
        pos = {tuple(k): i for i, k in enumerate(st["keys"])}
        bq, b1q = np.zeros(len(basis)), np.zeros(len(basis))
        for k, v, v1 in zip(sq["keys"], sq["b"], sq["b1"]):
            bq[pos[tuple(k)]], b1q[pos[tuple(k)]] = v, v1
        for om in OMEGAS + (O_CHECK,):
            idx = [i for i, (_, f) in enumerate(basis) if f.a + f.b + f.c <= om]
            extra = [(bq, b1q)] if om == O_STAR else []
            vals = der.solve(st["energy"], st["k"], idx, with_probes(st["b"], st["b1"], extra))
            rows[f"F14_O{om}"] = row(vals)
            if om == O_STAR:
                rows[f"Fq14_O{om}"] = [vals[5][1], 0.0, vals[5][0], 0.0]
            print(json.dumps({"point": f"F14_O{om}", "N": len(idx), "seconds": round(time.time() - t0, 1)}), flush=True)
        cons["k"] = st["k"]
    elif which == "psi":
        basis = de.de_set(O_STAR, *PAIR)
        der = DerivD(basis)
        print(json.dumps({"built": len(basis), "seconds": round(time.time() - t0, 1)}), flush=True)
        for m in (10, 12, 16):
            st = load(m, O_STAR, "ladder4q30")
            cons[f"S{m} keys"] = st["keys"] == dd_store.keys(basis)
            cons[f"S{m} energy"] = st["energy"] == _energy(m)
            dev, n_sh = b_agreement(st, m)
            cons[f"S{m} b vs ED-2 (norm-relative)"] = dev
            cons[f"S{m} b vs ED-2 shared functions"] = n_sh
            rows[f"F{m}_O{O_STAR}"] = row(der.solve(st["energy"], st["k"], list(range(len(basis))),
                                                    with_probes(st["b"], st["b1"])))
            print(json.dumps({"point": f"F{m}_O{O_STAR}", "seconds": round(time.time() - t0, 1)}), flush=True)
            if m == 10:
                for om in (4, 5, 6, 7, 8):
                    idx = [i for i, (_, f) in enumerate(basis) if f.a + f.b + f.c <= om]
                    rows[f"F10_O{om}"] = row(der.solve(st["energy"], st["k"], idx, with_probes(st["b"], st["b1"])))
    res = {"rule": "DD-1 (NOTES.md 8ba)", "points": rows, "consistent": cons, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, f"dd_rule1_points_{which}.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def trial_5u():
    with open(TRIAL_5U) as fh:
        rows = json.load(fh)["rows"]
    return {int(k[1:]): v["value"] for k, v in rows.items()}


def apply(P, cons, E5u):
    """Rule DD-1 as written in NOTES.md 8ba. P: name -> [D, noise, plain E_D, its noise]; cons: the store checks of both
    point files; E5u: Omega -> trial 5u's plain E_D of S(10)."""
    import ec_rule1
    need = [f"F14_O{o}" for o in OMEGAS + (O_CHECK,)] + [f"Fq14_O{O_STAR}", f"F10_O{O_STAR}", f"F12_O{O_STAR}",
                                                          f"F16_O{O_STAR}"] + [f"F10_O{o}" for o in E5u]
    out = {"missing": [k for k in need if k not in P]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {k: x[0] for k, x in P.items()}
    nz = {k: x[1] for k, x in P.items()}
    g = {}
    t = {o: v[f"F14_O{o}"] - v[f"F14_O{o - 1}"] for o in OMEGAS[1:]}
    T_deg, i_deg, ok_deg = ec_rule1.tail(t, O_STAR, "degree")
    g["G2 degree"] = ok_deg
    base = v[f"F14_O{O_STAR}"]
    s = {1: v[f"F12_O{O_STAR}"] - v[f"F10_O{O_STAR}"], 2: base - v[f"F12_O{O_STAR}"]}
    dq = v[f"Fq14_O{O_STAR}"] - base
    out.update({"degree steps": {str(k): x for k, x in t.items()}, "degree": i_deg, "psi steps": s, "dq": dq})
    if not ok_deg:
        g["G1 noise"] = g["G3 psi"] = g["G4 quadrature"] = g["G5 checks"] = None
    else:
        U_deg = 2 * abs(t[O_STAR]) + abs(T_deg)
        s_max = max(abs(s[1]), abs(s[2]))
        if s_max <= SMALL * U_deg:
            T_psi, U_psi, ok_psi, i_psi = 0.0, 2 * s_max, True, {"small": True}
        else:
            r_psi = s[2] / s[1] if s[1] != 0 else float("inf")
            ok_psi = s[1] * s[2] > 0 and r_psi < R_MAX
            T_psi = s[2] * r_psi / (1 - r_psi) if ok_psi else None
            U_psi = 2 * abs(s[2]) + abs(T_psi) if ok_psi else None
            i_psi = {"small": False, "r_psi": r_psi}
        g["G3 psi"] = ok_psi
        out["psi"] = i_psi
        if ok_psi:
            used = [f"F14_O{o}" for o in OMEGAS] + [f"F10_O{O_STAR}", f"F12_O{O_STAR}"]
            noise = max(nz[k] for k in used)
            V = base + T_deg + T_psi
            parts = {"degree: 2|t_10| + |T_deg|": U_deg, "psi": U_psi, "quadrature |dq|": abs(dq), "noise": noise}
            u = sum(parts.values())
            g["G1 noise"] = noise <= NOISE_FRAC * u
            g["G4 quadrature"] = abs(dq) <= DQ_FRAC * u
            c11, c16 = v[f"F14_O{O_CHECK}"], v[f"F16_O{O_STAR}"]
            t11, s3 = c11 - base, c16 - base
            g["G5 checks"] = (abs(t11) <= abs(t[O_STAR]) and abs(c11 - V) <= u and nz[f"F14_O{O_CHECK}"] <= NOISE_FRAC * u
                              and abs(s3) <= U_psi and nz[f"F16_O{O_STAR}"] <= NOISE_FRAC * u)
            out.update({"T_deg": T_deg, "T_psi": T_psi, "base F(14; 10)": base, "V": V, "u": u, "u parts": parts,
                        "checks": {"t_11 = C11 - F(14; 10)": t11, "C11 - V": c11 - V, "s3 = C16 - F(14; 10)": s3,
                                   "noise C11": nz[f"F14_O{O_CHECK}"], "noise C16": nz[f"F16_O{O_STAR}"]}})
        else:
            g["G1 noise"] = g["G4 quadrature"] = g["G5 checks"] = None
    rep = {o: P[f"F10_O{o}"][2] - x for o, x in E5u.items()}
    out["reproduction of trial 5u (plain E_D, S(10))"] = {str(k): x for k, x in rep.items()}
    flags = [x for k, x in cons.items() if isinstance(x, bool)]
    devs = [x for k, x in cons.items() if "norm-relative" in k]
    shared_ok = all(x > 0 for k, x in cons.items() if k.endswith("shared functions"))
    g["G6 consistent"] = (all(abs(x) <= REPRO_MAX for x in rep.values()) and all(flags) and shared_ok
                          and all(x <= STORE_REL for x in devs))
    out["guards"] = g
    if all(x is True for x in g.values()):
        out["outcome"] = "value"
        out["value"], out["u_value"] = out["V"], out["u"]
    else:
        out["outcome"] = "no value: " + ", ".join(k for k, x in g.items() if x is not True) + " failed or not reached"
        out["value"] = None
    return out


def main():
    if sys.argv[1] == "points":
        points(sys.argv[2])
        return
    P, cons = {}, {}
    for w in ("14", "psi"):
        with open(os.path.join(OUT, f"dd_rule1_points_{w}.json")) as fh:
            z = json.load(fh)
        P.update(z["points"])
        cons.update({f"{w}: {k}": x for k, x in z["consistent"].items()})
    res = apply(P, cons, trial_5u())
    res = {"rule": "DD-1 (NOTES.md 8ba)", "term": "D_D", **res, "points": P, "consistent": cons}
    print(json.dumps({k: res[k] for k in res if k != "points"}, indent=1))
    with open(os.path.join(OUT, "dd_rule1.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
