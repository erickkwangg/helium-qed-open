"""R3c (blind checker), run 17: rule LK-2 for ln k0 of helium 2³S (NOTES.md 6r), applied as written.

It computes nothing itself: it reads the points of lk_he.solve (out/lk_*.json), forms the steps and the guards of 6r, and
writes out/lk_rule2.json. It reads no published or lead value. Every number is an estimate.

Run from the repository root (after the points of 6r are in out/):
    python helium/checks/r3c/lk_rule2.py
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

# name -> (file in out/, K0 key); every point but H6 and A3 was seen before this rule was written
FILES = {
    "F4": ("lk_T1d_psi8_om4_p320_n48_K3000-10000.json", "K10000"),
    "F5": ("lk_T1d_psi8_om5_p320_n48_K1000-3000-10000.json", "K10000"),
    "F6": ("lk_T1d_psi8_om6_p320_n48_K3000-10000.json", "K10000"),
    "F6_3000": ("lk_T1d_psi8_om6_p320_n48_K3000-10000.json", "K3000"),
    "F7": ("lk_T1d_psi8_om7_p320_n48_K10000.json", "K10000"),
    "F7_3000": ("lk_T1d_psi8_om7_p320_n48_K3000.json", "K3000"),
    "C8": ("lk_T1d_psi8_om8_p320_n48_K10000.json", "K10000"),
    "H4": ("lk_T1h_psi8_om4_p320_n48_K10000.json", "K10000"),
    "H5": ("lk_T1h_psi8_om5_p320_n48_K10000.json", "K10000"),
    "P10": ("lk_T1d_psi10_om5_p320_n48_K3000-10000.json", "K10000"),
    "P12": ("lk_T1d_psi12_om5_p320_n48_K10000.json", "K10000"),
    "Q4": ("lk_T1d_psi8_om4_p320_n64_K10000.json", "K10000"),
    "R3": ("lk_T1d_psi8_om3_p320_n48_K10000.json", "K10000"),
    # new: the density check point, and the seen point R3 again by this run's code split over four processes
    "H6": ("lk_T1h_psi8_om6_p320_n48_K10000.json", "K10000"),
    "A3": ("lk_T1d_psi8_om3_p320_n48_K10000_split4.json", "K10000"),
}
NOISE_POINTS = ("F7", "F7_3000", "C8", "H4", "H5", "H6", "P12", "Q4")
T1D_OMEGA = {4: "F4", 5: "F5", 6: "F6", 7: "F7", 8: "C8"}
T1H_OMEGA = {4: "H4", 5: "H5", 6: "H6"}

RHO_MAX = mp.mpf(1) / 2
G5_MAX = 1e-8
G6_TOL = 1e-12
G7_MAX = 1e-12
PSI_FLOOR = 1e-7


def load(names=None):
    """P[name] = {'M2', 'M3', 'M4' (mpf), 'p2', 'p2N' (mpf), 'noise' (float or None)}."""
    P = {}
    for name, (fn, key) in FILES.items():
        if names is not None and name not in names:
            continue
        path = os.path.join(OUT, fn)
        if not os.path.exists(path):
            continue
        with open(path) as fh:
            d = json.load(fh)
        r = d[key]
        P[name] = {m: mp.mpf(r[m]["lnk0"]) for m in ("M2", "M3", "M4")}
        P[name]["p2"] = mp.mpf(d["p2_exact"])
        P[name]["p2N"] = mp.mpf(d["p2N"])
        P[name]["noise"] = d.get("noise_bound", {}).get(key)
        if "M1" in r:
            P[name]["M1_coef"] = r["M1"]["coef"]
    return P


def apply(P):
    out = {"missing": [k for k in FILES if k not in P]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    f = lambda n, m="M4": P[n][m]  # noqa: E731
    g = {}
    # omega direction on T1d, base omega 8
    s = {om: f(T1D_OMEGA[om]) - f(T1D_OMEGA[om - 1]) for om in (5, 6, 7, 8)}
    ratios = {om: s[om] / s[om - 1] for om in (6, 7, 8)}
    g["G1"] = bool(all(s[om] > 0 for om in s) and all(0 < ratios[om] < 1 for om in (6, 7)))
    T, info, ok = tail({6: float(s[6]), 7: float(s[7]), 8: float(s[8])}, 8, "degree")   # needs 0 < s8/s7 < 7/8
    if not ok or T is None:
        g["G1"] = False
        T = 0.0
    T = mp.mpf(T)
    U_om = 2 * abs(s[8]) + abs(T)
    # tail model
    spread8 = abs(f("C8", "M3") - f("C8"))
    kdiff7 = abs(f("F7_3000") - f("F7"))
    spread6 = abs(f("F6", "M3") - f("F6"))
    kdiff6 = abs(f("F6_3000") - f("F6"))
    u_K = max(spread8, kdiff7)
    g["G2"] = bool(spread8 <= spread6 and kdiff7 <= kdiff6)
    # ladder density: the steps T1h - T1d at omega 4, 5, 6; U_lad extrapolates the omega-6 step one omega step
    d = {om: f(T1H_OMEGA[om]) - f(T1D_OMEGA[om]) for om in (4, 5, 6)}
    rho6 = d[6] / d[5] if d[5] != 0 else mp.mpf("inf")
    g["G3"] = bool(all(d[om] > 0 for om in d) and 0 < rho6 <= RHO_MAX)
    U_lad = 2 * abs(d[6]) * min(abs(rho6), RHO_MAX) if g["G3"] else 2 * abs(d[6])
    # psi
    s_psi = {m: P["P10"][m] - P["F5"][m] for m in ("M3", "M4")}
    U_psi = max(2 * max(abs(s_psi["M3"]), abs(s_psi["M4"])), mp.mpf(PSI_FLOOR))
    s_psi2 = f("P12") - f("P10")
    g["G4"] = bool(abs(s_psi2) <= U_psi)
    # quadrature
    dq = f("Q4") - f("F4")
    U_q = 2 * abs(dq)
    g["G5"] = bool(abs(dq) <= G5_MAX)
    # reproduction by the split path
    rep = {m: P["A3"][m] - P["R3"][m] for m in ("M2", "M3", "M4")}
    g["G6"] = bool(all(abs(v) <= G6_TOL for v in rep.values()))
    # rounding
    noises = [P[n]["noise"] for n in NOISE_POINTS]
    noise = max(noises) if all(v is not None for v in noises) else None
    g["G7"] = bool(noise is not None and noise <= G7_MAX)
    noise = mp.mpf(noise) if noise is not None else mp.mpf(0)
    # basis: <p^2>_N below <p^2>; on T1h the gap falls with omega; at omega 6, T1h (which contains T1d) has the smaller gap
    gap = lambda n: P[n]["p2"] - P[n]["p2N"]  # noqa: E731
    gd = {om: gap(n) for om, n in T1D_OMEGA.items()}
    gh = {om: gap(n) for om, n in T1H_OMEGA.items()}
    g["G8"] = bool(all(v > 0 for v in list(gd.values()) + list(gh.values()))
                   and gh[5] < gh[4] and gh[6] < gh[5] and gh[6] < gd[6])
    # value
    V = f("C8") + T
    u = U_om + u_K + U_lad + U_psi + U_q + noise
    # the check point
    g["G9"] = bool(abs(f("H6") - V) <= u)
    passed = all(g.values())
    nf = lambda x: mp.nstr(x, 10)  # noqa: E731
    out.update({
        "guards": g,
        "outcome": "value" if passed else "no value: " + ", ".join(k for k, v in g.items() if not v) + " failed",
        "V": nf(V) if passed else None, "u": nf(u) if passed else None,
        "V_if_passed": nf(V), "u_if_passed": nf(u),
        "omega": {**{f"s{om}": nf(v) for om, v in s.items()}, **{f"r{om}": nf(v) for om, v in ratios.items()},
                  "T": nf(T), "tail_info": {k: (float(v) if isinstance(v, (int, float)) else v) for k, v in info.items()},
                  "U": nf(U_om)},
        "tail_model": {"M3-M4_at_8": nf(spread8), "K3000-K1e4_at_7": nf(kdiff7), "M3-M4_at_6": nf(spread6),
                       "K3000-K1e4_at_6": nf(kdiff6), "u_K": nf(u_K)},
        "ladder": {**{f"d{om}": nf(v) for om, v in d.items()}, "rho5": nf(d[5] / d[4]), "rho6": nf(rho6), "U": nf(U_lad),
                   "H6-V": nf(f("H6") - V), "H6-V_M3": nf(f("H6", "M3") - V)},
        "psi": {"s_psi_M3": nf(s_psi["M3"]), "s_psi_M4": nf(s_psi["M4"]), "S12-S10": nf(s_psi2), "U": nf(U_psi)},
        "quadrature": {"dq": nf(dq), "U": nf(U_q)},
        "reproduction": {k: nf(v) for k, v in rep.items()},
        "noise": nf(noise),
        "p2_gaps_T1d": {str(k): nf(v) for k, v in gd.items()},
        "p2_gaps_T1h": {str(k): nf(v) for k, v in gh.items()},
        "values_M4": {n: nf(P[n]["M4"]) for n in FILES},
        "values_M3": {n: nf(P[n]["M3"]) for n in FILES},
        "M1_coef": {n: P[n].get("M1_coef") for n in ("C8", "H6")},
    })
    return out


def main():
    P = load()
    out = apply(P)
    with open(os.path.join(OUT, "lk_rule2.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: out[k] for k in out if k in ("missing", "outcome", "V", "u", "guards")}, indent=1))


if __name__ == "__main__":
    main()
