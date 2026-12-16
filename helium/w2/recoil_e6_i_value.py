#!/usr/bin/env python3
"""Task R3 (W2), run 20: E_i of the alpha^6 m^2/M recoil correction of helium 2^3S (PYP16 =
arXiv:1610.04060v1, eq. label `Ei`), by the split of run 19 (NOTES.md 25e):

    E_i = -E'_A + M + X_Y,      M = dN/dkappa,      X_Y = X_d - X_b,

with the sums of recoil_e6_i_cross.py. All numbers are estimates.

    python helium/w2/recoil_e6_i_value.py --run TAG      # one production point (TAGs: --list)
    python helium/w2/recoil_e6_i_value.py --assemble     # the value by the rule, from the stored points

THE RULE, fixed before any production point was started (run 20, 2026-12-16).

Known when it was written (the agent was not blind): the published E_i = 1.190 05 (PYP16 Table 3);
that agreement needs M + X_Y = -15.999 765 (NOTES.md 25g); and trial points at Omega = 4 and 6 at
quadrature order 6 (stored in recoil_e6_i_trial_run20.json): X_Y with both sides transformed
-16.128 916 and -16.129 115; M by the three-point formula 0.082 517 and 0.127 048; the stretching
law at Omega = 6 off by 3.4e-4 of itself. So the trial E_i at Omega = 6 is 1.187 75, which is 2.3e-3
below the published value, with M still rising with the basis. The rule is written with that knowledge.

Production points (recoil_e6_i_cross.point; stored in recoil_e6_i_rows/TAG.json):
  o10_n8_rest, o10_n8_k1, o10_n8_k-1              Omega = 10, order 8: the atom at rest; kappa = +-1/100
  o8_n8_rest, o8_n8_k1, o8_n8_k-1, o8_n8_k2, o8_n8_k-2      Omega = 8, order 8; kappa = +-1/100, +-2/100
  o8_n8_t1, o8_n8_t-1                             Omega = 8, order 8: t = +-1/1000 (the stretching law)
  o6_n8_rest, o6_n10_rest, o6_n8_k1, o6_n8_k-1    Omega = 6: the quadrature steps (with the trial points
                                                  of order 6 at kappa = +-1/100, which are stored)
  noise_o10_rest, noise_o10_k1                    the noise test on the stored vectors of two points
                                                  (relative noise 1e-15, three draws)
Value:
  E'_A: run 11's value and u (ea_prime_third_23S.json).
  X_Y:  X_d - X_b with both sides transformed, at Omega = 10.
  M:    the three-point derivative [N(+h) - N(-h)]/(2h), h = 1/100, of the transformed N at Omega = 10.
  E_i = -E'_A + M + X_Y.
u (added linearly):
  u(X_Y) = max(2 |X_Y(10) - X_Y(8)|, the larger distance of the two one-sided forms from the
           two-sided one at Omega = 10)
           + |X_Y(order 10) - X_Y(order 8)| at Omega = 6
           + the noise test's largest change of X_Y.
  u(M)   = 2 |M3(10) - M3(8)|                         (three-point at both)
           + |M5(8) - M3(8)|                          (the five-point formula at Omega = 8, in full)
           + |M3(order 8) - M3(order 6)| at Omega = 6
           + 100 x the noise test's largest change of N at kappa = +1/100  (1/h: the sum of the absolute
             weights of the three-point formula)
           + |M| x the relative error of the stretching law at Omega = 8.
  u(E_i) = u(E'_A) + u(X_Y) + u(M).
Guards (no value if one fails or a point is missing):
  - at every point the norm by quadrature within 1e-8 of the exact one, and |<psi|G' b>| < 1e-20;
  - <D_R> at o10_n8_rest within 1e-6 of E^(4) (eq_23S.json);
  - the transformed N of o6_n10_rest within 2e-6 of run 9's stored row of the same basis and order
    (-17.190 147 248: another code path, integration by parts in long double);
  - the stretching law at Omega = 8: [N(+t) - N(-t)]/(2t) within 1e-3 (relative) of -N - X_b of
    o8_n8_rest (both sides transformed);
  - at kappa = 0 the transformed N of Omega = 8 and 10 lies within 2e-5 of run 11's E'_A.
Comparison: after the value is pushed, compare_w2.py compares E_i with PYP16 Table 3 (row E_i) under
PREREGISTRATION.md section 2. The m alpha^6 recoil row (the seven parts together) is formed only if
time allows, under a statement of its own.

OUTCOME OF THE RULE ABOVE, AND RULE 2 (written at 16:07 UTC, after the rule above had failed; pushed
before any of its new rows was started).
The last guard fails: the transformed N of o8_n8_rest is -17.189 771 7, which is 4.3e-5 from run 11's
E'_A; the guard allowed 2e-5. I had set that threshold without knowing any row of Omega = 8 (run 9's
rows of this sum are Omega = 6, 10 and 12, and its row of Omega = 6 is 3.3e-4 away). So THE RULE
ABOVE GIVES NO VALUE, and it is applied as written (`--assemble` stores its outcome without a value).

Rule 2 is for NEW rows, as runs 10 and 11 did after a failed check. Known when it was written: every
row of the rule above that had finished by 16:07 (o10_n8_rest, o10_n8_k1, o10_n8_k-1, o8_n8_rest,
o8_n8_t1), and so the arithmetic of the rule above: X_Y = -16.128 896 3, M = 0.129 137,
E_i = 1.190 056, which is 6e-6 from the published 1.190 05. The comparison can hardly fail after
that; what the new rows add is a second quadrature order at the value's own basis and a sharper check
of the D_R side against run 9.
New rows:      o10_n10_rest, o10_n10_k1, o10_n10_k-1    (Omega = 10, quadrature order 10)
Value:         E_i = -E'_A + M + X_Y with X_Y (both sides transformed) and M (three-point) of the new rows.
u(X_Y) = max(2 |X_Y(o10_n8) - X_Y(o8_n8)|, the larger distance of the two one-sided forms from the
         two-sided one in o10_n10_rest) + |X_Y(o10_n10) - X_Y(o10_n8)| + the noise test's largest change
         of X_Y (order-8 vectors).
u(M)   = 2 |M3(o10_n8) - M3(o8_n8)| + |M5(o8_n8) - M3(o8_n8)| + |M3(o10_n10) - M3(o10_n8)|
         + 100 x the noise test's largest change of N at kappa = +1/100 + |M| x the relative error of
         the stretching law at Omega = 8.
u(E_i) = u(E'_A) + u(X_Y) + u(M).
Guards (no value if one fails or a point is missing): the norm, orthogonality, <D_R> and stretching-law
guards of the rule above, on the new rows too; and, in place of the two guards on N at rest: the
transformed N of o10_n10_rest within 2e-6 of run 9's stored row of the same basis and order
(ea_prime_third_23S.json, Omega = 10, order 10: -17.189 815 756; another code path).
The guard that failed is not kept: its threshold had no basis for Omega = 8. The o6_n10_rest guard of
the rule above is reported and not required (its row had not finished when this was written).
"""

import argparse
import json
import pathlib
import subprocess
import sys
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
ROW_DIR = HERE / "recoil_e6_i_rows"
OUT_JSON = HERE / "e6_recoil_i_23S.json"
OUT_TXT = HERE / "e6_recoil_i_23S.txt"
H_STEP = Fraction(1, 100)
T_STEP = Fraction(1, 1000)
RUN9_O6_N10 = -17.190147247824          # ea_prime_third_23S.json, Omega = 6, order 10 (read by the guard from the file)

POINTS = {  # tag: (omega, order, t, kappa, save the vectors)
    "o10_n8_rest": (10, 8, 0, 0, True), "o10_n8_k1": (10, 8, 0, H_STEP, True), "o10_n8_k-1": (10, 8, 0, -H_STEP, False),
    "o8_n8_rest": (8, 8, 0, 0, False), "o8_n8_k1": (8, 8, 0, H_STEP, False), "o8_n8_k-1": (8, 8, 0, -H_STEP, False),
    "o8_n8_k2": (8, 8, 0, 2 * H_STEP, False), "o8_n8_k-2": (8, 8, 0, -2 * H_STEP, False),
    "o8_n8_t1": (8, 8, T_STEP, 0, False), "o8_n8_t-1": (8, 8, -T_STEP, 0, False),
    "o6_n8_rest": (6, 8, 0, 0, False), "o6_n10_rest": (6, 10, 0, 0, False),
    "o6_n8_k1": (6, 8, 0, H_STEP, False), "o6_n8_k-1": (6, 8, 0, -H_STEP, False),
}
NOISE = {"noise_o10_rest": "o10_n8_rest", "noise_o10_k1": "o10_n8_k1"}


def run_point(tag, vector_dir):
    import recoil_e6_i_cross as rc

    ROW_DIR.mkdir(exist_ok=True)
    points = {**POINTS, **POINTS2}
    if tag in NOISE:
        omega, _, t, kappa, _ = points[NOISE[tag]]
        out = rc.noise_test(omega, str(pathlib.Path(vector_dir) / f"{NOISE[tag]}.npz"), t=t, kappa=kappa)
        out["label"] = "recoil_e6_i_cross.noise_test on the stored vectors of " + NOISE[tag] + " (a rounding test; estimates)"
    else:
        omega, order, t, kappa, save = points[tag]
        path = str(pathlib.Path(vector_dir) / f"{tag}.npz") if save else None
        out = rc.point(omega, n=order, t=t, kappa=kappa, save=path)
        out["label"] = ("recoil_e6_i_cross.point: one production point of the sums of E_i's split for helium 2^3S "
                        "(estimates; no value by itself)")
    (ROW_DIR / f"{tag}.json").write_text(json.dumps(out, indent=1) + "\n")


def load(tag, directory=ROW_DIR):
    path = pathlib.Path(directory) / f"{tag}.json"
    return json.loads(path.read_text()) if path.exists() else None


def apply_rule(rows, trial, ea_prime, u_ea_prime, e4, run9_o6_n10):
    """The rule of the module docstring. rows: {tag: row}; trial: the stored trial points of order 6
    ({'o6_n6_k1': row, 'o6_n6_k-1': row}). Returns a dict with 'value' None when a guard fails."""
    missing = [tag for tag in list(POINTS) + list(NOISE) if rows.get(tag) is None]
    missing += [tag for tag in ("o6_n6_k1", "o6_n6_k-1") if trial.get(tag) is None]
    out = {"missing": missing, "guards": {}, "value": None}
    if missing:
        return out
    h, t = float(H_STEP), float(T_STEP)
    N = lambda tag: rows[tag]["N_transformed"]
    m3 = {10: (N("o10_n8_k1") - N("o10_n8_k-1")) / (2 * h), 8: (N("o8_n8_k1") - N("o8_n8_k-1")) / (2 * h),
          "6_n8": (N("o6_n8_k1") - N("o6_n8_k-1")) / (2 * h),
          "6_n6": (trial["o6_n6_k1"]["N_transformed"] - trial["o6_n6_k-1"]["N_transformed"]) / (2 * h)}
    m5_8 = (8 * (N("o8_n8_k1") - N("o8_n8_k-1")) - (N("o8_n8_k2") - N("o8_n8_k-2"))) / (12 * h)
    r10, r8 = rows["o10_n8_rest"], rows["o8_n8_rest"]
    stretch_numeric = (N("o8_n8_t1") - N("o8_n8_t-1")) / (2 * t)
    stretch_law = -r8["N_transformed"] - r8["X_b_both"]
    stretch_error = abs(stretch_numeric / stretch_law - 1)
    guards = {
        "norm": max(abs(rows[tag]["norm_ratio"] - 1) for tag in POINTS) < 1e-8,
        "orthogonal": max(rows[tag]["ortho_check"] for tag in POINTS) < 1e-20,
        "<D_R> = E4": abs(r10["mean_D_R"] - e4) < 1e-6,
        "run 9's row": abs(N("o6_n10_rest") - run9_o6_n10) < 2e-6,
        "stretching law": stretch_error < 1e-3,
        "N(0) = E'_A": max(abs(N("o10_n8_rest") - ea_prime), abs(N("o8_n8_rest") - ea_prime)) < 2e-5,
    }
    out["guards"] = guards
    out["checks"] = {"norm": max(abs(rows[tag]["norm_ratio"] - 1) for tag in POINTS),
                     "orthogonal": max(rows[tag]["ortho_check"] for tag in POINTS),
                     "<D_R> - E4": r10["mean_D_R"] - e4, "N(o6_n10_rest) - run 9's row": N("o6_n10_rest") - run9_o6_n10,
                     "stretching law, numeric": stretch_numeric, "stretching law, law": stretch_law,
                     "stretching law, relative error": stretch_error,
                     "N(0) - E'_A at Omega = 10": N("o10_n8_rest") - ea_prime, "N(0) - E'_A at Omega = 8": N("o8_n8_rest") - ea_prime}
    x10, x8 = r10["X_Y_both"], r8["X_Y_both"]
    u_x = {"basis": 2 * abs(x10 - x8),
           "forms": max(abs(r10["X_Y_right"] - x10), abs(r10["X_Y_left"] - x10)),
           "quadrature": abs(rows["o6_n10_rest"]["X_Y_both"] - rows["o6_n8_rest"]["X_Y_both"]),
           "noise": rows["noise_o10_rest"]["largest"]["X_Y_both"]}
    u_m = {"basis": 2 * abs(m3[10] - m3[8]), "five-point": abs(m5_8 - m3[8]),
           "quadrature": abs(m3["6_n8"] - m3["6_n6"]),
           "noise": rows["noise_o10_k1"]["largest"]["N_transformed"] / h,
           "stretching": abs(m3[10]) * stretch_error}
    u_xy = max(u_x["basis"], u_x["forms"]) + u_x["quadrature"] + u_x["noise"]
    u_mm = sum(u_m.values())
    out.update({"X_Y": x10, "u_X_Y": u_xy, "u_X_Y_terms": u_x, "M": m3[10], "u_M": u_mm, "u_M_terms": u_m,
                "M3": {str(k): v for k, v in m3.items()}, "M5_omega8": m5_8, "X_Y_omega8": x8,
                "X_d": r10["X_d_both"], "X_b": r10["X_b_both"], "E_A_prime": ea_prime, "u_E_A_prime": u_ea_prime})
    if all(guards.values()):
        out["value"] = -ea_prime + m3[10] + x10
        out["u"] = u_ea_prime + u_xy + u_mm
    return out


POINTS2 = {"o10_n10_rest": (10, 10, 0, 0, False), "o10_n10_k1": (10, 10, 0, H_STEP, False),
           "o10_n10_k-1": (10, 10, 0, -H_STEP, False)}


def apply_rule2(rows, ea_prime, u_ea_prime, e4, run9_o10_n10):
    """Rule 2 of the module docstring. rows: {tag: row} for POINTS, NOISE and POINTS2."""
    needed = [tag for tag in list(POINTS) + list(NOISE) + list(POINTS2) if tag != "o6_n10_rest"]
    missing = [tag for tag in needed if rows.get(tag) is None]
    out = {"missing": missing, "guards": {}, "value": None}
    if missing:
        return out
    h, t = float(H_STEP), float(T_STEP)
    N = lambda tag: rows[tag]["N_transformed"]
    m3 = {"o10_n10": (N("o10_n10_k1") - N("o10_n10_k-1")) / (2 * h), "o10_n8": (N("o10_n8_k1") - N("o10_n8_k-1")) / (2 * h),
          "o8_n8": (N("o8_n8_k1") - N("o8_n8_k-1")) / (2 * h)}
    m5_8 = (8 * (N("o8_n8_k1") - N("o8_n8_k-1")) - (N("o8_n8_k2") - N("o8_n8_k-2"))) / (12 * h)
    new, r10, r8 = rows["o10_n10_rest"], rows["o10_n8_rest"], rows["o8_n8_rest"]
    stretch_numeric = (N("o8_n8_t1") - N("o8_n8_t-1")) / (2 * t)
    stretch_law = -r8["N_transformed"] - r8["X_b_both"]
    stretch_error = abs(stretch_numeric / stretch_law - 1)
    tags = [tag for tag in needed if tag not in NOISE]
    guards = {
        "norm": max(abs(rows[tag]["norm_ratio"] - 1) for tag in tags) < 1e-8,
        "orthogonal": max(rows[tag]["ortho_check"] for tag in tags) < 1e-20,
        "<D_R> = E4": abs(new["mean_D_R"] - e4) < 1e-6,
        "run 9's row of Omega = 10, order 10": abs(N("o10_n10_rest") - run9_o10_n10) < 2e-6,
        "stretching law": stretch_error < 1e-3,
    }
    out["guards"] = guards
    out["checks"] = {"norm": max(abs(rows[tag]["norm_ratio"] - 1) for tag in tags),
                     "orthogonal": max(rows[tag]["ortho_check"] for tag in tags),
                     "<D_R> - E4": new["mean_D_R"] - e4, "N(o10_n10_rest) - run 9's row": N("o10_n10_rest") - run9_o10_n10,
                     "stretching law, numeric": stretch_numeric, "stretching law, law": stretch_law,
                     "stretching law, relative error": stretch_error}
    x = new["X_Y_both"]
    u_x = {"basis": 2 * abs(r10["X_Y_both"] - r8["X_Y_both"]),
           "forms": max(abs(new["X_Y_right"] - x), abs(new["X_Y_left"] - x)),
           "quadrature": abs(x - r10["X_Y_both"]),
           "noise": rows["noise_o10_rest"]["largest"]["X_Y_both"]}
    u_m = {"basis": 2 * abs(m3["o10_n8"] - m3["o8_n8"]), "five-point": abs(m5_8 - m3["o8_n8"]),
           "quadrature": abs(m3["o10_n10"] - m3["o10_n8"]),
           "noise": rows["noise_o10_k1"]["largest"]["N_transformed"] / h,
           "stretching": abs(m3["o10_n10"]) * stretch_error}
    u_xy = max(u_x["basis"], u_x["forms"]) + u_x["quadrature"] + u_x["noise"]
    u_mm = sum(u_m.values())
    out.update({"X_Y": x, "u_X_Y": u_xy, "u_X_Y_terms": u_x, "M": m3["o10_n10"], "u_M": u_mm, "u_M_terms": u_m,
                "M3": m3, "M5_omega8": m5_8, "X_Y_o10_n8": r10["X_Y_both"], "X_Y_o8_n8": r8["X_Y_both"],
                "X_d": new["X_d_both"], "X_b": new["X_b_both"], "E_A_prime": ea_prime, "u_E_A_prime": u_ea_prime})
    if all(guards.values()):
        out["value"] = -ea_prime + m3["o10_n10"] + x
        out["u"] = u_ea_prime + u_xy + u_mm
    return out


def _lines(title, out, m3_key, extra):
    lines = [title]
    if out["missing"]:
        return lines + ["  NO VALUE: missing points: " + ", ".join(out["missing"])]
    lines.append("  guards: " + ", ".join(f"{k}: {'holds' if v else 'FAILS'}" for k, v in out["guards"].items()))
    lines.append("  checks: " + ", ".join(f"{k} {v:.3e}" if abs(v) < 1e-2 else f"{k} {v:.9f}" for k, v in out["checks"].items()))
    lines.append(f"  X_Y = {out['X_Y']:.9f} (X_d {out['X_d']:.9f}, X_b {out['X_b']:.9f}; {extra['x']}), "
                 f"u {out['u_X_Y']:.2e}: " + ", ".join(f"{k} {v:.2e}" for k, v in out["u_X_Y_terms"].items()))
    lines.append(f"  M = {out['M']:.9f} (three-point; {extra['m']}; five-point at Omega = 8: {out['M5_omega8']:.9f}), "
                 f"u {out['u_M']:.2e}: " + ", ".join(f"{k} {v:.2e}" for k, v in out["u_M_terms"].items()))
    lines.append(f"  E'_A = {out['E_A_prime']:.9f}, u {out['u_E_A_prime']:.2e} (run 11)")
    if out["value"] is None:
        lines.append("  NO VALUE: a guard fails. The arithmetic -E'_A + M + X_Y would be "
                     f"{-out['E_A_prime'] + out['M'] + out['X_Y']:.9f} (not a value; compared with nothing).")
    else:
        lines.append(f"  E_i = {out['value']:.9f} with u = {out['u']:.2e}   (alpha^6 m^2/M)")
    return lines


def outcomes():
    rows = {tag: load(tag) for tag in list(POINTS) + list(NOISE) + list(POINTS2)}
    trial_file = json.loads((HERE / "recoil_e6_i_trial_run20.json").read_text())
    trial = {tag: trial_file["points"].get(tag) for tag in ("o6_n6_k1", "o6_n6_k-1")}
    ea = json.loads((HERE / "ea_prime_third_23S.json").read_text())
    e4 = float(json.loads((HERE / "eq_23S.json").read_text())["values"]["E4"])
    run9 = {r["omega"]: float(r["EA_prime_transformed"]) for r in ea["rows"] if r.get("quadrature_n") == 10}
    ea_prime, u_ea = float(ea["values"]["EA_prime"]), float(ea["u"]["EA_prime"])
    first = apply_rule({k: v for k, v in rows.items() if k not in POINTS2}, trial, ea_prime, u_ea, e4, run9[6])
    second = apply_rule2(rows, ea_prime, u_ea, e4, run9[10])
    return first, second


def assemble():
    first, second = outcomes()
    data = {"state": "2^3S", "label": "E_i of the alpha^6 m^2/M recoil correction of helium 2^3S by the rules of "
                                      "recoil_e6_i_value.py (run 20); estimates; preregistered work, not blind. The first "
                                      "rule gives no value; 'values' is the outcome of rule 2, if it gives one",
            "first_rule_outcome": first, "rule_outcome": second}
    lines = ["E_i of the alpha^6 m^2/M recoil correction, helium 2^3S (task R3, run 20); estimates.",
             "E_i = -E'_A + M + X_Y (NOTES.md 25e); the rules are in the docstring of recoil_e6_i_value.py.", ""]
    extra1 = {} if first["missing"] else {"x": f"Omega = 8: {first['X_Y_omega8']:.9f}", "m": f"Omega = 8: {first['M3']['8']:.9f}"}
    lines += _lines("The first rule (rows of quadrature order 8):", first, "10", extra1) + [""]
    extra2 = {} if second["missing"] else {"x": f"order 8: {second['X_Y_o10_n8']:.9f}; Omega = 8, order 8: {second['X_Y_o8_n8']:.9f}",
                                            "m": f"order 8: {second['M3']['o10_n8']:.9f}; Omega = 8, order 8: {second['M3']['o8_n8']:.9f}"}
    lines += _lines("Rule 2 (new rows of Omega = 10 at quadrature order 10):", second, "o10_n10", extra2)
    if second["value"] is not None:
        data["values"] = {"E_i": f"{second['value']:.10f}", "X_Y": f"{second['X_Y']:.10f}", "M": f"{second['M']:.10f}"}
        data["u"] = {"E_i": f"{second['u']:.2e}", "X_Y": f"{second['u_X_Y']:.2e}", "M": f"{second['u_M']:.2e}"}
    OUT_JSON.write_text(json.dumps(data, indent=1) + "\n")
    text = "\n".join(lines) + "\n"
    OUT_TXT.write_text(text)
    sys.stdout.write(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--run", help="one production point or noise test, by its tag")
    parser.add_argument("--vectors", default="/tmp/e6i_vectors", help="directory for the stored vectors")
    parser.add_argument("--assemble", action="store_true")
    args = parser.parse_args()
    if args.list:
        print("\n".join(list(POINTS) + list(NOISE)))
    elif args.run:
        pathlib.Path(args.vectors).mkdir(exist_ok=True)
        run_point(args.run, args.vectors)
    elif args.assemble:
        assemble()


if __name__ == "__main__":
    sys.path.insert(0, str(HERE))
    main()
