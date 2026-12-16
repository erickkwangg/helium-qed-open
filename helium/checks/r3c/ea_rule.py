"""R3c (blind checker): apply rule EA-1 (NOTES.md section 4b) to the E'_A points of run 2.

The rule was fixed and pushed (commit 07e006c, 2026-12-16 18:05:40 UTC) before any of its points was
started (18:06:27 UTC). This script only implements it; it reads no published or lead value.

Run from the repository root:  python helium/checks/r3c/ea_rule.py
Reads helium/checks/r3c/out/ea_<basis>_ladder2_ld.json (and ea_L_6_ladder2fine_ld.json), prints the
points, the guards and the outcome, and writes helium/checks/r3c/results_ea.json.
Every number is an estimate (double and long-double quadrature on variational wave functions).
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
E4 = -2.16447799            # E^(4) of 2³S in m alpha^4, NOTES.md section 3 (run 1)
G1_MAX = 1e-3               # largest allowed noise shift (relative noise 1e-17 on b)
G2_MAX = 1e-5               # largest allowed |<H'_A> - E^(4)|
R_MAX = 0.9                 # no value if a step ratio is this large or larger
POINTS = ["L_6", "L_7", "L_8", "L_9", "L3_9", "L5_8", "L5_9"]
NEEDED = ["L5_9", "L5_8", "L_9", "L_8", "L_7", "L3_9"]


def load(name, quad="ladder2_ld"):
    path = os.path.join(OUT, f"ea_{name}_{quad}.json")
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return json.load(fh)


def check(d):
    """Guard results and the largest noise shift of one point."""
    shift = max(abs(v - d["E'_A"]) for v in d["E'_A with b * (1 + noise), two draws"])
    g1 = shift <= G1_MAX
    g2 = abs(d["<H'_A> (first order)"] - E4) <= G2_MAX
    return g1, g2, shift


def tail(step, ratio):
    return abs(step) * max(1.0, ratio / (1.0 - ratio))


def apply_rule(pts, fine):
    """pts: name -> run_ea output (or None); fine: L(6) with ladder2fine (or None)."""
    report = {"points": {}, "value": None, "u": None, "reasons": []}
    for name in POINTS:
        d = pts.get(name)
        if d is None:
            report["points"][name] = None
            continue
        g1, g2, shift = check(d)
        report["points"][name] = {"N": d["N"], "E'_A": d["E'_A"], "noise shift": shift,
                                  "<H'_A>": d["<H'_A> (first order)"], "G1": g1, "G2": g2}
    for name in NEEDED:
        p = report["points"][name]
        if p is None:
            report["reasons"].append(f"{name} missing")
        elif not (p["G1"] and p["G2"]):
            report["reasons"].append(f"{name} fails a guard (G1 {p['G1']}, G2 {p['G2']})")
    if fine is None or pts.get("L_6") is None:
        report["reasons"].append("quadrature check L(6) missing")
    else:
        # "a point that fails a guard is not used": then the quadrature check cannot be formed
        g1f, g2f, shift_f = check(fine)
        report["points"]["L_6 fine"] = {"N": fine["N"], "E'_A": fine["E'_A"], "noise shift": shift_f,
                                        "<H'_A>": fine["<H'_A> (first order)"], "G1": g1f, "G2": g2f}
        for name in ("L_6", "L_6 fine"):
            p = report["points"][name]
            if not (p["G1"] and p["G2"]):
                report["reasons"].append(f"{name} fails a guard (G1 {p['G1']}, G2 {p['G2']}): no quadrature check")
    if report["reasons"]:
        return report
    E = {k: report["points"][k]["E'_A"] for k in NEEDED}
    dn = E["L5_9"] - E["L5_8"]
    r_n = abs(E["L_9"] - E["L_8"]) / abs(E["L_8"] - E["L_7"])
    dd = E["L5_9"] - E["L_9"]
    r_d = abs(dd) / abs(E["L_9"] - E["L3_9"])
    dq = fine["E'_A"] - pts["L_6"]["E'_A"]
    d_noise = max(report["points"][k]["noise shift"] for k in NEEDED + ["L_6", "L_6 fine"])  # all points used
    report.update({"dn": dn, "r_n": r_n, "dd": dd, "r_d": r_d, "dq": dq, "d_noise": d_noise})
    if r_n >= R_MAX or r_d >= R_MAX:
        report["reasons"].append(f"step ratio too large (r_n {r_n:.3f}, r_d {r_d:.3f})")
        return report
    T_n, T_d = tail(dn, r_n), tail(dd, r_d)
    report.update({"T_n": T_n, "T_d": T_d})
    report["value"] = E["L5_9"]
    report["u"] = 2 * (T_n + T_d) + abs(dq) + d_noise
    return report


def main():
    pts = {name: load(name) for name in POINTS}
    fine = load("L_6", "ladder2fine_ld")
    rep = apply_rule(pts, fine)
    rep["rule"] = "EA-1, helium/checks/r3c/NOTES.md section 4b (fixed in commit 07e006c)"
    rep["how"] = ("estimate: value of the richest basis L5(9); u = 2 (T_n + T_d) + |dq| + d_noise, "
                  "geometric tails of the degree and depth directions, quadrature check, rounding probe")
    for name, p in rep["points"].items():
        if p is None:
            print(f"{name:8s} missing")
        else:
            print(f"{name:8s} N {p['N']:4d}  E'_A {p['E\'_A']:.9f}  noise {p['noise shift']:.1e}  "
                  f"<H'_A> {p['<H\'_A>']:.9f}  G1 {p['G1']}  G2 {p['G2']}")
    if rep["value"] is None:
        print("rule EA-1 gives no value:", "; ".join(rep["reasons"]))
    else:
        for k in ("dn", "r_n", "T_n", "dd", "r_d", "T_d", "dq", "d_noise"):
            print(f"{k:8s} {rep[k]: .3e}")
        print(f"E'_A = {rep['value']:.9f}  u = {rep['u']:.2e}")
    if "--write" in sys.argv:
        with open(os.path.join(HERE, "results_ea.json"), "w") as fh:
            json.dump(rep, fh, indent=1)


if __name__ == "__main__":
    main()
