"""R3c (blind checker), run 21: rule LK-M2 for YP10's ln(k0)_M of helium 2³S (NOTES.md 8ac), applied as written.

It computes nothing itself: it reads the central-difference points of runs 19 and 20 (out/lk_*_lam*.json) and the
derivative-path points (out/lkmd_*.json), forms the steps and the guards of 8ac, and writes out/lkm_rule2.json. lkM is per
unit m/M (H0 -> H0 + lam p1.p2). It reads no published or lead value. Every number is an estimate.

Run from the repository root (after the points of 8ac are in out/):  python helium/checks/r3c/lkm_rule2.py
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

from lkm_rule1 import load_cd  # noqa: E402

mp.mp.dps = 30
MODELS = ("M2", "M3", "M4")

# name -> (kind, label, omega_psi, omega, extra): kind 'cd' = central difference (lam), 'd' = derivative path (K0)
SEEN = {
    "F3": ("cd", "T1d", 8, 3, "1e-4"), "F3_2e-4": ("cd", "T1d", 8, 3, "2e-4"), "F4": ("cd", "T1d", 8, 4, "1e-4"),
    "F5": ("cd", "T1d", 8, 5, "1e-4"), "F6": ("cd", "T1d", 8, 6, "1e-4"),
    "X3": ("cd", "T1dx", 8, 3, "1e-4"), "X4": ("cd", "T1dx", 8, 4, "1e-4"),
    "A3": ("d", "T1d", 8, 3, 10000), "A4": ("d", "T1d", 8, 4, 10000),
    "X5": ("d", "T1dx", 8, 5, 10000), "X6": ("d", "T1dx", 8, 6, 10000), "W4": ("d", "T1dxw", 8, 4, 10000),
    "H4": ("d", "T1h", 8, 4, 10000), "H5": ("d", "T1h", 8, 5, 10000), "P10": ("d", "T1d", 10, 5, 10000),
    "K5": ("d", "T1d", 8, 5, 3000), "F4K": ("d", "T1d", 8, 4, 3000), "F6K": ("d", "T1d", 8, 6, 3000),
}
NEW = {"X7": ("d", "T1dx", 8, 7, 10000), "H6": ("d", "T1h", 8, 6, 10000)}
R_TAIL = mp.mpf(5) / 6
G5_MAX = 1e-12
G6_TOL = mp.mpf("1e-12")
PSI_FLOOR = mp.mpf("1e-8")


def load_d(label, omega_psi, omega, K0):
    path = os.path.join(OUT, f"lkmd_{label}_psi{omega_psi}_om{omega}_p320_n48_K{K0}.json")
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        d = json.load(fh)
    key = f"K{K0}"
    P = {m: mp.mpf(d[key]["lkM"][m]) for m in MODELS}
    P["gap"] = mp.mpf(d["p2_exact"]) - mp.mpf(d["p2N"])
    P["noise"] = d["noise_bound"][key]
    P["dDdl"] = mp.mpf(d["dD/dlam"])
    return P


def load():
    P = {}
    for name, (kind, label, op, om, extra) in {**SEEN, **NEW}.items():
        v = load_cd(label, op, om, extra) if kind == "cd" else load_d(label, op, om, extra)
        if v is not None:
            P[name] = v
    return P


def apply(P):
    out = {"missing": [k for k in list(SEEN) + list(NEW) if k not in P]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    f = lambda n, m="M4": P[n][m]  # noqa: E731
    g = {}
    # omega on T1dx, base omega 7
    s6, s7 = f("X6") - f("X5"), f("X7") - f("X6")
    r7 = s7 / s6
    T = s7 * r7 / (1 - r7) if 0 < r7 < R_TAIL else mp.mpf(0)
    g["G1"] = bool(abs(s7) <= abs(s6) and (r7 <= 0 or r7 < R_TAIL))
    U_om = 2 * max(abs(s6), abs(s7)) + abs(T)
    # density: original steep part measured, swapped pairs not
    d5, d6 = f("H5") - f("F5"), f("H6") - f("F6")
    x6 = f("X6") - f("F6")
    U_lad = 2 * abs(d6)
    U_xlad = 2 * max(abs(d6), abs(x6))
    g["G3"] = bool(abs(d6) < abs(d5))
    # pruning (seen)
    w4 = f("W4") - f("X4")
    U_pr = 2 * abs(w4)
    # psi (seen)
    s_psi = {m: P["P10"][m] - P["F5"][m] for m in ("M3", "M4")}
    U_psi = max(2 * max(abs(v) for v in s_psi.values()), PSI_FLOOR)
    # K0 and tail model
    spread7 = abs(f("X7", "M3") - f("X7"))
    spread4 = abs(f("X4", "M3") - f("X4"))
    k6 = f("F6K") - f("F6")
    u_K = max(spread7, 2 * abs(k6))
    g["G2"] = bool(spread7 <= spread4)
    # lambda and path (seen)
    rep = max(abs(P["A4"][m] - P["F4"][m]) for m in MODELS)
    U_lam = abs(f("F3_2e-4") - f("F3")) + rep
    # rounding
    noise = max(P[n]["noise"] for n in NEW)
    g["G5"] = bool(noise <= G5_MAX)
    noise = mp.mpf(noise)
    # basis
    gaps = {n: P[n]["gap"] for n in ("X5", "X6", "X7", "H5", "H6")}
    g["G4"] = bool(all(gaps[n] > 0 for n in NEW) and gaps["X7"] < gaps["X6"] and gaps["H6"] < gaps["H5"])
    # plumbing: dD/dlam depends on psi and x'_P only
    ref = P["X6"]["dDdl"]
    g["G6"] = bool(all(abs(P[n]["dDdl"] - ref) <= G6_TOL * abs(ref) for n in NEW))
    V = f("X7") + T
    u = U_om + U_lad + U_xlad + U_pr + U_psi + u_K + U_lam + noise
    passed = all(g.values())
    nf = lambda x: mp.nstr(x, 10)  # noqa: E731
    out.update({
        "guards": {k: g[k] for k in sorted(g)},
        "outcome": "value" if passed else "no value: " + ", ".join(k for k in sorted(g) if not g[k]) + " failed",
        "V": nf(V) if passed else None, "u": nf(u) if passed else None,
        "V_if_passed": nf(V), "u_if_passed": nf(u),
        "omega": {"s6": nf(s6), "s7": nf(s7), "r7": nf(r7), "T": nf(T), "U": nf(U_om)},
        "ladder": {"d5": nf(d5), "d6": nf(d6), "X6-F6": nf(x6), "U_lad": nf(U_lad), "U_xlad": nf(U_xlad)},
        "pruning": {"w4": nf(w4), "U": nf(U_pr)},
        "psi": {k: nf(v) for k, v in s_psi.items()} | {"U": nf(U_psi)},
        "tail_model": {"M3-M4_X7": nf(spread7), "M3-M4_X4": nf(spread4), "K3000-K1e4_F6": nf(k6), "u_K": nf(u_K)},
        "lam": {"U": nf(U_lam), "max|A4-F4|": nf(rep)},
        "noise": nf(noise),
        "p2_gaps": {n: nf(v) for n, v in gaps.items()},
        "dD/dlam": {n: nf(P[n]["dDdl"]) for n in ("X6",) + tuple(NEW)},
        "values_M4": {n: nf(P[n]["M4"]) for n in P},
        "values_M3": {n: nf(P[n]["M3"]) for n in P},
        "units": "lkM per unit m/M (H0 -> H0 + lam p1.p2), YP10 = arXiv:1001.0406v2 appendix `be4`; an estimate",
    })
    return out


def main():
    out = apply(load())
    with open(os.path.join(OUT, "lkm_rule2.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: out[k] for k in out if k in ("missing", "outcome", "V", "u", "guards")}, indent=1))
    return out


if __name__ == "__main__":
    main()
