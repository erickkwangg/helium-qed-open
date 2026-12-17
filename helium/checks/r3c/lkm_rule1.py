"""R3c (blind checker), run 20: rule LK-M1 for YP10's ln(k0)_M of helium 2³S (NOTES.md 8x), applied as written.

It computes nothing itself: it reads the central-difference points of runs 19 and 20 (out/lk_*_lam*.json, lkM by
[ln k0(+lam) - ln k0(-lam)] / (2 lam)) and the derivative-path points of 8w (out/lkmd_*.json), forms the steps and the guards
of 8x, and writes out/lkm_rule1.json. lkM is per unit m/M (H0 -> H0 + lam p1.p2). It reads no published or lead value.
Every number is an estimate.

Run from the repository root (after the points of 8x are in out/):  python helium/checks/r3c/lkm_rule1.py
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

from ec_rule1 import tail  # noqa: E402

mp.mp.dps = 30
MODELS = ("M2", "M3", "M4")

# name -> (kind, label, omega_psi, omega, extra): kind 'cd' = central difference (lam), 'd' = derivative path (K0)
SEEN = {
    "F3": ("cd", "T1d", 8, 3, "1e-4"), "F3_2e-4": ("cd", "T1d", 8, 3, "2e-4"), "F4": ("cd", "T1d", 8, 4, "1e-4"),
    "F5": ("cd", "T1d", 8, 5, "1e-4"), "F6": ("cd", "T1d", 8, 6, "1e-4"),
    "X3": ("cd", "T1dx", 8, 3, "1e-4"), "X4": ("cd", "T1dx", 8, 4, "1e-4"),
    "A3": ("d", "T1d", 8, 3, 10000),
}
NEW = {
    "X5": ("d", "T1dx", 8, 5, 10000), "X6": ("d", "T1dx", 8, 6, 10000), "W4": ("d", "T1dxw", 8, 4, 10000),
    "H4": ("d", "T1h", 8, 4, 10000), "H5": ("d", "T1h", 8, 5, 10000), "P10": ("d", "T1d", 10, 5, 10000),
    "K5": ("d", "T1d", 8, 5, 3000), "A4": ("d", "T1d", 8, 4, 10000),
}
G5_TOL = mp.mpf("1e-8")
G6_MAX = 1e-12
PSI_FLOOR = mp.mpf("1e-8")


def load_cd(label, omega_psi, omega, lam):
    pts = []
    for s in ("", "-"):
        path = os.path.join(OUT, f"lk_{label}_lam{s}{lam}_psi{omega_psi}_om{omega}_p320_n48_K10000.json")
        if not os.path.exists(path):
            return None
        with open(path) as fh:
            pts.append(json.load(fh))
    a, b = pts
    lamf = mp.mpf(lam)
    P = {m: (mp.mpf(a["K10000"][m]["lnk0"]) - mp.mpf(b["K10000"][m]["lnk0"])) / (2 * lamf) for m in MODELS}
    P["gap"] = sum(mp.mpf(d["p2_exact"]) - mp.mpf(d["p2N"]) for d in pts) / 2
    P["noise"] = max(d["noise_bound"]["K10000"] for d in pts) / (2 * float(lamf))
    return P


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
    # omega on T1dx, base omega 6
    s = {4: f("X4") - f("X3"), 5: f("X5") - f("X4"), 6: f("X6") - f("X5")}
    T, info, ok = tail({k: float(v) for k, v in s.items()}, 6, "degree")   # 0 < s6/s5 < 5/6 and 0 < s5/s4 < 1
    g["G1"] = bool(s[5] < 0 and s[6] < 0 and abs(s[5]) < abs(s[4]) and ok and T is not None)
    T = mp.mpf(T if (ok and T is not None) else 0)
    U_om = 2 * abs(s[6]) + abs(T)
    # pruning of the steep powers
    w4 = f("W4") - f("X4")
    x4 = f("X4") - f("F4")
    U_pr = 2 * abs(w4)
    g["G4"] = bool(abs(w4) <= abs(x4) / 2)
    # density (original part)
    d4, d5 = f("H4") - f("F4"), f("H5") - f("F5")
    U_lad = 2 * abs(d5)
    g["G3"] = bool(abs(d5) < abs(d4))
    # psi
    s_psi = {m: P["P10"][m] - P["F5"][m] for m in ("M3", "M4")}
    U_psi = max(2 * max(abs(v) for v in s_psi.values()), PSI_FLOOR)
    # K0 and tail model
    spread6 = abs(f("X6", "M3") - f("X6"))
    spread4 = abs(f("X4", "M3") - f("X4"))
    kdiff5 = abs(f("K5") - f("F5"))
    u_K = max(spread6, kdiff5)
    g["G2"] = bool(spread6 <= spread4)
    # lambda and path
    U_lam = abs(f("F3_2e-4") - f("F3"))
    rep = {m: P["A4"][m] - P["F4"][m] for m in MODELS}
    g["G5"] = bool(all(abs(v) <= G5_TOL for v in rep.values()))
    # rounding
    noise = max(P[n]["noise"] for n in NEW)
    g["G6"] = bool(noise <= G6_MAX)
    noise = mp.mpf(noise)
    # basis
    gaps = {n: P[n]["gap"] for n in NEW}
    g["G7"] = bool(all(v > 0 for v in gaps.values()) and P["X4"]["gap"] > P["X5"]["gap"] > P["X6"]["gap"])
    V = f("X6") + T
    u = U_om + U_pr + U_lad + U_psi + u_K + U_lam + noise
    passed = all(g.values())
    nf = lambda x: mp.nstr(x, 10)  # noqa: E731
    out.update({
        "guards": {k: g[k] for k in sorted(g)},
        "outcome": "value" if passed else "no value: " + ", ".join(k for k in sorted(g) if not g[k]) + " failed",
        "V": nf(V) if passed else None, "u": nf(u) if passed else None,
        "V_if_passed": nf(V), "u_if_passed": nf(u),
        "omega": {**{f"s{k}": nf(v) for k, v in s.items()}, "r5": nf(s[5] / s[4]), "r6": nf(s[6] / s[5]), "T": nf(T),
                  "tail_info": {k: (float(v) if isinstance(v, (int, float)) else v) for k, v in info.items()},
                  "U": nf(U_om)},
        "pruning": {"w4": nf(w4), "x4": nf(x4), "U": nf(U_pr)},
        "ladder": {"d4": nf(d4), "d5": nf(d5), "U": nf(U_lad)},
        "psi": {k: nf(v) for k, v in s_psi.items()} | {"U": nf(U_psi)},
        "tail_model": {"M3-M4_X6": nf(spread6), "M3-M4_X4": nf(spread4), "K3000-K1e4_F5": nf(kdiff5), "u_K": nf(u_K)},
        "lam": {"U": nf(U_lam), "A4-F4": {k: nf(v) for k, v in rep.items()}, "A3-F3_M4": nf(f("A3") - f("F3"))},
        "noise": nf(noise),
        "p2_gaps": {n: nf(v) for n, v in gaps.items()} | {"X4": nf(P["X4"]["gap"])},
        "values_M4": {n: nf(P[n]["M4"]) for n in P},
        "values_M3": {n: nf(P[n]["M3"]) for n in P},
        "units": "lkM per unit m/M (H0 -> H0 + lam p1.p2), YP10 = arXiv:1001.0406v2 appendix `be4`; an estimate",
    })
    return out


def main():
    out = apply(load())
    with open(os.path.join(OUT, "lkm_rule1.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: out[k] for k in out if k in ("missing", "outcome", "V", "u", "guards")}, indent=1))
    return out


if __name__ == "__main__":
    main()
