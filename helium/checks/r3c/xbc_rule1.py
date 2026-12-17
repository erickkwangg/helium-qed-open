"""R3c (blind checker), run 24: rule XBC-1 (NOTES.md 8au) for the recoil cross terms of PYP16's E_ii and E_iii
(arXiv:1610.04060v1, the third terms of eq. labels `Eii` and `Eiii`):

    X_B = 2 <H_B (E - H)^-1 d_M H_B>,   X_C = 2 <H_C (E - H)^-1 d_M H_C>,

d_M H_B, d_M H_C the m/M terms of eq. labels `49`, `50` (checked from `07` in run 16, NOTES.md 7b). They share the spin factor
of H_B and H_C, so for 2³S₁ X_B = 2 (2/3) b_B^T A^-1 b_RB and X_C = 2 (1/3) b_C^T A^-1 b_RC, with b_X the stored source of E_B
(rule EB-2's store, eb_store.py) or E_C (rule EC-2's, ebc_store_b.py), b_R the recoil source (xbc_store.py, derive_eii.py (4),
(5)), A = (E S - H) pi^2 exact on the P-even ladder (pe.py; sign +1 for B, -1 for C), solved in 320-bit arb. No chi_s'.
The rule was fixed and pushed before any solve with b_R; `apply` applies it as written and reads no published or lead value.

Run from the repository root (the stores of NOTES.md 8au must exist):
    python helium/checks/r3c/xbc_rule1.py points B     # -> out/xbc_rule1_points_B.json
    python helium/checks/r3c/xbc_rule1.py points C     # -> out/xbc_rule1_points_C.json
    python helium/checks/r3c/xbc_rule1.py apply        # -> out/xbc_rule1.json
Every number is an estimate (double-precision quadrature on variational wave functions, solved in 320-bit arb), in units of
m alpha^6 per unit m/M, for the atom's level (no He+ part: PYP16's hydrogen limit of E_i + ... + E_vi is zero, NOTES.md 8aq).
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

DEEP = (10240, 40960, 163840, 655360)
DTAG = "_deep10240_40960_163840_655360"
NS = (6, 7, 8, 9, 10)
G1_MAX = 1e-8          # largest allowed noise shift of a point used (relative 1e-13 on both b), absolute
R_MAX = 0.9            # degree and depth ratios must lie below this
FLOOR = 1e-10          # two last steps of a direction both below this: converged, no ratio needed
G4_MAX = 1e-8          # largest allowed quadrature change
TERMS = {"B": {"sign": +1, "w": 2.0 / 3.0, "src": "RB"}, "C": {"sign": -1, "w": 1.0 / 3.0, "src": "RC"}}


def x_path(term, m, quad="ladder4", extra=False):
    """The stored source of E_B or E_C (b_X)."""
    if term == "B":
        qs = {"ladder4": "ladder4q30", "ladder5": "ladder4q40"}[quad]
        n, tail = (11, "_sum_extra_n10") if extra else (10, "_sum")
        return os.path.join(BV, f"eb_single_{m}_P_{n}{DTAG}_{quad}_{qs}{tail}.npz")
    if quad == "ladder5":
        return os.path.join(BV, f"xbc_C_single_{m}_P_10{DTAG}_ladder5_b.npz")
    return os.path.join(BV, f"ebc_C_single_{m}_P_10{DTAG}_ladder4{'_extra_n11' if extra else ''}_b.npz")


def r_path(term, m, quad="ladder4", extra=False):
    src = TERMS[term]["src"]
    n = 11 if extra else 10
    return os.path.join(BV, f"xbc_{src}_single_{m}_P_{n}{DTAG}_{quad}{'_extra_n10' if extra else ''}_b.npz")


def load_pair(term, m, quad="ladder4", extra=False):
    """(prims, b_X, b_R, energy string, consistent?) with the prims and energies of the two stores compared."""
    zx, zr = np.load(x_path(term, m, quad, extra)), np.load(r_path(term, m, quad, extra))
    px, pr = json.loads(str(zx["prims"])), json.loads(str(zr["prims"]))
    ok = px == pr and str(zx["energy"]) == str(zr["energy"])
    return px, zx["b"], zr["b"], str(zx["energy"]), ok


def keyed(fs):
    return [(f.a, f.b, f.c, str(f.alpha), str(f.beta)) for f in fs]


class Bilinear:
    """S and H (exact, pe.py) on a P-even basis, built once; subset solves of (E S - H) pi^2 y = b_R for any E, and the
    value 2 w b_X^T y for each (b_X, b_R) pair, in one factorization."""

    def __init__(self, prims, sign, w, prec=320):
        import flint
        import pe
        from solver import Primitive
        from integrals import to_fmpq
        basis = [Primitive(a, bb, c, to_fmpq(al), to_fmpq(be)) for a, bb, c, al, be in prims]
        H, S = pe.build_matrices(basis, 2, sign)
        flint.ctx.prec = prec
        self.prec, self.w = prec, w
        self.H, self.S = flint.arb_mat(H), flint.arb_mat(S)

    def solve(self, E_str, idx, pairs):
        import flint
        flint.ctx.prec = self.prec
        pi2 = flint.arb.pi() ** 2
        E = flint.arb(E_str)
        K = len(idx)
        M = flint.arb_mat(K, K)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                M[p, q] = (self.S[i, j] * E - self.H[i, j]) * pi2
        rhs = flint.arb_mat(K, len(pairs))
        for k, (_, br) in enumerate(pairs):
            for p, i in enumerate(idx):
                rhs[p, k] = flint.arb(repr(float(br[i])))
        sol = M.solve(rhs, nonstop=True)
        vals = []
        for k, (bx, _) in enumerate(pairs):
            tot = flint.arb(0)
            for p, i in enumerate(idx):
                tot += flint.arb(repr(float(bx[i]))) * sol[p, k]
            vals.append(2 * self.w * float(tot.mid()))
        return vals


def with_probes(bx, br, extra_pairs=()):
    """[(b_X, b_R), two probes (relative 1e-13 on every element of both, seed 3), then extra_pairs]."""
    rng = np.random.default_rng(3)
    out = [(bx, br)]
    for _ in range(2):
        out.append((bx * (1 + 1e-13 * rng.standard_normal(len(bx))), br * (1 + 1e-13 * rng.standard_normal(len(br)))))
    return out + list(extra_pairs)


def value_noise(vals):
    return [vals[0], max(abs(v - vals[0]) for v in vals[1:3])]


def points(term):
    import run_ebc
    t0 = time.time()
    T = TERMS[term]
    sign = T["sign"]
    rows, consistent = {}, {}
    px14, bx14, br14, e14, ok = load_pair(term, 14)
    consistent["S14 n10 ladder4"] = ok
    qx, qbx, qbr, qe, ok = load_pair(term, 14, "ladder5")
    consistent["S14 n10 ladder5"] = ok and qx == px14 and qe == e14
    ex, ebx, ebr, ee, ok = load_pair(term, 14, extra=True)
    consistent["S14 n11 extra"] = ok and ee == e14
    allp = px14 + ex
    consistent["n11 = ladder_basis(11)"] = sorted(map(tuple, allp)) == sorted(keyed(run_ebc.ladder_basis(11, sign, DEEP)))
    consistent["n10 = ladder_basis(10), in order"] = [tuple(p) for p in px14] == keyed(run_ebc.ladder_basis(10, sign, DEEP))
    with open(os.path.join(HERE, "cache", "2S3_single_14.json")) as fh:
        consistent["S14 energy = cache"] = json.load(fh)["energy"] == e14
    bil = Bilinear(allp, sign, T["w"])
    where = {tuple(p): i for i, p in enumerate(allp)}

    def idx(n, deep):
        return sorted(where[k] for k in keyed(run_ebc.ladder_basis(n, sign, deep)))
    full_x, full_r = np.concatenate([bx14, ebx]), np.concatenate([br14, ebr])
    for n in NS:
        extra = [(np.concatenate([qbx, ebx]), np.concatenate([qbr, ebr]))] if n == 10 else []
        vals = bil.solve(e14, idx(n, DEEP), with_probes(full_x, full_r, extra))
        rows[f"F14_n{n}"] = value_noise(vals)
        if n == 10:
            rows["Fq14_n10"] = [vals[3], 0.0]
        print(json.dumps({"term": term, "point": f"F14_n{n}"}), flush=True)    # values are read only after the run
    for k in range(4):
        rows[f"F14_n10_D{k}"] = value_noise(bil.solve(e14, idx(10, DEEP[:k]), with_probes(full_x, full_r)))
        print(json.dumps({"term": term, "point": f"F14_n10_D{k}"}), flush=True)
    rows["C11"] = value_noise(bil.solve(e14, idx(11, DEEP), with_probes(full_x, full_r)))
    print(json.dumps({"term": term, "point": "C11"}), flush=True)
    for m in (10, 12, 16):
        pm, bxm, brm, em, ok = load_pair(term, m)
        consistent[f"S{m} n10 ladder4"] = ok and pm == px14
        with open(os.path.join(HERE, "cache", f"2S3_single_{m}.json")) as fh:
            consistent[f"S{m} energy = cache"] = json.load(fh)["energy"] == em
        n10 = list(range(len(px14)))
        pad_x, pad_r = np.concatenate([bxm, np.zeros(len(ex))]), np.concatenate([brm, np.zeros(len(ex))])
        name = f"C{m}" if m == 16 else f"F{m}_n10"
        rows[name] = value_noise(bil.solve(em, n10, with_probes(pad_x, pad_r)))
        print(json.dumps({"term": term, "point": name}), flush=True)
    res = {"rule": "XBC-1 (NOTES.md 8au)", "term": "X_" + term, "points": rows, "consistent": consistent,
           "N": {"n10": len(px14), "n11 extra": len(ex)}, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, f"xbc_rule1_points_{term}.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def _part(steps, label):
    """2|last| + geometric tail |last| r/(1 - r), r = |last/previous|; converged if both below FLOOR."""
    last, prev = steps[-1], steps[-2]
    if abs(last) < FLOOR and abs(prev) < FLOOR:
        return 2 * abs(last), None, True, f"{label} converged"
    r = abs(last / prev) if prev != 0 else float("inf")
    ok = r < R_MAX
    tail = abs(last) * r / (1 - r) if r < 1 else float("inf")
    return 2 * abs(last) + tail, r, ok, f"{label} ratio {r:.3g}"


def apply_term(P, consistent):
    """Rule XBC-1 for one term, as written in NOTES.md 8au. P: name -> (value, noise)."""
    g = {}
    F = {n: P[f"F14_n{n}"][0] for n in NS}
    t = {n: F[n] - F[n - 1] for n in NS[1:]}
    u_deg, r, ok_r, _ = _part([t[8], t[9], t[10]][1:], "degree")
    conv = abs(t[10]) < FLOOR and abs(t[9]) < FLOOR
    g["G2 degree"] = conv or (abs(t[10]) < abs(t[9]) < abs(t[8]) and ok_r)
    D = [P[f"F14_n10_D{k}"][0] for k in range(4)] + [F[10]]
    d = [D[k] - D[k - 1] for k in range(1, 5)]
    u_dep, r_d, ok_d, _ = _part(d, "depth")
    g["G3 depth"] = ok_d
    s1 = P["F12_n10"][0] - P["F10_n10"][0]
    s2 = F[10] - P["F12_n10"][0]
    u_psi = 2 * max(abs(s1), abs(s2))
    dq = P["Fq14_n10"][0] - F[10]
    g["G4 quadrature"] = abs(dq) <= G4_MAX
    used = [f"F14_n{n}" for n in NS] + [f"F14_n10_D{k}" for k in range(4)] + ["F10_n10", "F12_n10"]
    noise = max(P[k][1] for k in used)
    g["G1 noise"] = noise <= G1_MAX
    g["G5 consistent"] = all(consistent.values())
    V = F[10]
    u = u_deg + u_dep + u_psi + abs(dq) + noise
    g["G6 check C11"] = abs(P["C11"][0] - V) <= u
    g["G6 check C16"] = abs(P["C16"][0] - V) <= u
    ok = all(g.values())
    return {"value": V if ok else None, "u": u if ok else None, "rejected V, u": None if ok else [V, u],
            "guards": g, "parts of u": {"degree": u_deg, "depth": u_dep, "psi": u_psi, "quadrature": abs(dq),
                                         "noise": noise},
            "degree steps": t, "degree ratio": r, "depth steps": d, "depth ratio": r_d, "psi steps": [s1, s2], "dq": dq,
            "check offsets": {"C11 - V": P["C11"][0] - V, "C16 - V": P["C16"][0] - V}}


def main():
    if sys.argv[1] == "points":
        points(sys.argv[2])
        return
    res = {"rule": "XBC-1 (NOTES.md 8au)"}
    for term in ("B", "C"):
        with open(os.path.join(OUT, f"xbc_rule1_points_{term}.json")) as fh:
            z = json.load(fh)
        P = {k: tuple(x) for k, x in z["points"].items()}
        r = apply_term(P, z["consistent"])
        r["degree steps"] = {str(k): x for k, x in r["degree steps"].items()}
        res["X_" + term] = r
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "xbc_rule1.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
