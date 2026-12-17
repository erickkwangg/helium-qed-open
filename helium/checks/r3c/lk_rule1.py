"""R3c (blind checker), run 16: rule LK-1 for ln k0 of helium 2³S (NOTES.md 6l), applied as written.

It computes nothing itself: it reads the points of lk_he.solve (out/lk_*.json), forms the steps and the guards of 6l, and
writes out/lk_rule1.json. It reads no published or lead value. Every number is an estimate.

Run from the repository root (after the points of 6l are in out/):
    python helium/checks/r3c/lk_rule1.py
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

# name -> (file in out/, K0 key); 'seen' points are run 15's, the others are rule LK-1's new points
FILES = {
    "F4": ("lk_T1d_psi8_om4_p320_n48_K3000-10000.json", "K10000"),
    "F5": ("lk_T1d_psi8_om5_p320_n48_K1000-3000-10000.json", "K10000"),
    "F6": ("lk_T1d_psi8_om6_p320_n48_K3000-10000.json", "K10000"),
    "F6_3000": ("lk_T1d_psi8_om6_p320_n48_K3000-10000.json", "K3000"),
    "P10": ("lk_T1d_psi10_om5_p320_n48_K3000-10000.json", "K10000"),
    "R4": ("lk_T1_psi8_om4_p320_n48_K3000-10000.json", "K10000"),
    # new
    "F7": ("lk_T1d_psi8_om7_p320_n48_K10000.json", "K10000"),
    "F7_3000": ("lk_T1d_psi8_om7_p320_n48_K3000.json", "K3000"),
    "C8": ("lk_T1d_psi8_om8_p320_n48_K10000.json", "K10000"),
    "H4": ("lk_T1h_psi8_om4_p320_n48_K10000.json", "K10000"),
    "P12": ("lk_T1d_psi12_om5_p320_n48_K10000.json", "K10000"),
    "Q4": ("lk_T1d_psi8_om4_p320_n64_K10000.json", "K10000"),
    "A4": ("lk_T1d_psi8_om4_p320_n48_K10000.json", "K10000"),
}
NEW = ("F7", "F7_3000", "C8", "H4", "P12", "Q4", "A4")
OMEGA_POINTS = {4: "F4", 5: "F5", 6: "F6", 7: "F7", 8: "C8"}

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
    need = list(FILES)
    out = {"missing": [k for k in need if k not in P]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    f = lambda n, m="M4": P[n][m]  # noqa: E731
    g = {}
    # omega direction
    s5, s6, s7 = f("F5") - f("F4"), f("F6") - f("F5"), f("F7") - f("F6")
    r1, r2 = s6 / s5, s7 / s6
    g["G1"] = bool(s5 > 0 and s6 > 0 and s7 > 0 and 0 < r1 < 1 and 0 < r2 < mp.mpf(6) / 7)
    T, info, ok = tail({5: float(s5), 6: float(s6), 7: float(s7)}, 7, "degree")
    if not ok or T is None:
        g["G1"] = False
        T = 0.0
    T = mp.mpf(T)
    U_om = 2 * abs(s7) + abs(T)
    # tail model
    spread7 = abs(f("F7", "M3") - f("F7"))
    kdiff7 = abs(f("F7_3000") - f("F7"))
    spread6 = abs(f("F6", "M3") - f("F6"))
    kdiff6 = abs(f("F6_3000") - f("F6"))
    u_K = max(spread7, kdiff7)
    g["G2"] = bool(spread7 <= spread6 and kdiff7 <= kdiff6)
    # ladder density
    d_lad = f("H4") - f("F4")
    e_lad = f("F4") - f("R4")
    U_lad = 2 * abs(d_lad)
    g["G3"] = bool(abs(d_lad) <= abs(e_lad) / 10)
    # psi
    s_psi = {m: P["P10"][m] - P["F5"][m] for m in ("M3", "M4")}
    U_psi = max(2 * max(abs(s_psi["M3"]), abs(s_psi["M4"])), mp.mpf(PSI_FLOOR))
    s_psi2 = f("P12") - f("P10")
    g["G4"] = bool(abs(s_psi2) <= U_psi)
    # quadrature
    dq = f("Q4") - f("F4")
    U_q = 2 * abs(dq)
    g["G5"] = bool(abs(dq) <= G5_MAX)
    # reproduction
    rep = {m: P["A4"][m] - P["F4"][m] for m in ("M2", "M3", "M4")}
    g["G6"] = bool(all(abs(v) <= G6_TOL for v in rep.values()))
    # rounding
    noises = [P[n]["noise"] for n in NEW]
    noise = max(noises) if all(v is not None for v in noises) else None
    g["G7"] = bool(noise is not None and noise <= G7_MAX)
    noise = mp.mpf(noise) if noise is not None else mp.mpf(0)
    # basis: <p^2>_N below <p^2>, the gap falling with omega
    gaps = {om: P[n]["p2"] - P[n]["p2N"] for om, n in OMEGA_POINTS.items()}
    g["G8"] = bool(all(v > 0 for v in gaps.values()) and all(gaps[om + 1] < gaps[om] for om in (4, 5, 6, 7)))
    # value
    V = f("F7") + T
    u = U_om + u_K + U_lad + U_psi + U_q + noise
    # omega check
    s8 = f("C8") - f("F7")
    g["G9"] = bool(0 < s8 <= s7 and abs(f("C8") - V) <= u)
    passed = all(g.values())
    nf = lambda x: mp.nstr(x, 10)  # noqa: E731
    out.update({
        "guards": g,
        "outcome": "value" if passed else "no value: " + ", ".join(k for k, v in g.items() if not v) + " failed",
        "V": nf(V) if passed else None, "u": nf(u) if passed else None,
        "V_if_passed": nf(V), "u_if_passed": nf(u),
        "omega": {"s5": nf(s5), "s6": nf(s6), "s7": nf(s7), "s8": nf(s8), "r6": nf(r1), "r7": nf(r2),
                  "T": nf(T), "tail_info": {k: (float(v) if isinstance(v, (int, float)) else v)
                                            for k, v in info.items()}, "U": nf(U_om)},
        "tail_model": {"M3-M4_at_7": nf(spread7), "K3000-K1e4_at_7": nf(kdiff7), "M3-M4_at_6": nf(spread6),
                       "K3000-K1e4_at_6": nf(kdiff6), "u_K": nf(u_K)},
        "ladder": {"d_lad": nf(d_lad), "ratio4_to_2_at_4": nf(e_lad), "U": nf(U_lad)},
        "psi": {"s_psi_M3": nf(s_psi["M3"]), "s_psi_M4": nf(s_psi["M4"]), "S12-S10": nf(s_psi2), "U": nf(U_psi)},
        "quadrature": {"dq": nf(dq), "U": nf(U_q)},
        "reproduction": {k: nf(v) for k, v in rep.items()},
        "noise": nf(noise),
        "p2_gaps": {str(k): nf(v) for k, v in gaps.items()},
        "values_M4": {n: nf(P[n]["M4"]) for n in FILES},
        "values_M3": {n: nf(P[n]["M3"]) for n in FILES},
        "M1_coef": {n: P[n].get("M1_coef") for n in NEW},
    })
    return out


def main():
    P = load()
    out = apply(P)
    with open(os.path.join(OUT, "lk_rule1.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: out[k] for k in out if k in ("missing", "outcome", "V", "u", "guards")}, indent=1))


if __name__ == "__main__":
    main()
