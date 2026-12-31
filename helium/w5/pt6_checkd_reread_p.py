#!/usr/bin/env python3
"""Task W5, run 70: rule PT6, rule PT5's committed numbers read again with PT5's check (5) replaced (a measurement;
every number from it is an **estimate**; no value, no new quadrature, no new form).

    OMP_NUM_THREADS=2 python helium/w5/pt6_checkd_reread_p.py run       # rule PT6, applied once

Why. Rule PT5 (pt5_checkd_split_p.py, applied once in this run) split PT4's failed check D at (Omega, order) = (12, 10)
into its sources from PT4's committed sums, and formed no reading: its check (5) failed for 3P^o. That check compared
two maxima, max |sy - sy*| / max |sy*| with sy* PT5's 512-bit exact vector 3 (H - E S) y, against PT4's committed
checkD_sg_dev, which PT1's code forms with its own double-precision version of the same vector
(pt_transformed_p.assemble_variant: 3 (H y - E S y) from the matrices rounded to double). The two agreed to 2.7e-6
relative (3P^o) and 6e-7 (1P^o), against the limit 1e-6; in units of max |sy*| that is about 1e-13, the size of the
rounding of that double-precision product, which the limit did not allow for (my mistake in PT5). PT5's other checks
passed, (3) among them: PT1's code path on the merged sums reproduces PT4's check D numbers and rows exactly.

RULE PT6 (written and pushed before it is run; PREREGISTRATION.md section 2):
  - Inputs, fixed now: PT5's committed output pt5_checkd_split.json (its numbers are not recomputed); PT4's four
    committed parts, merged once by pt_split_p.merge_sums (for check D's y); the state and exact matrices of PT1's
    code at Omega = 12 (sp1.solve_p; singlet_p.build_components_p_sigma(basis, +1); 512 bits).
  - Checks; if any fails, PT6 forms no reading:
    (1) the file is PT5's: rule 'PT5', (Omega, order, N) = (12, 10, 910), its energy string PT4's, and its checks
        (1) to (4) passed;
    (2) PT4's parts pass PT5's check (1) (pt5_checkd_split_p.check_parts), and the state's N and energy string are
        PT4's;
    (5') in place of PT5's (5), per family: PT5's 512-bit sy* (pt5_checkd_split_p.Family.exact_gy) and PT1's own
        double-precision vector (assemble_variant's formula, 3 (to_float(H) y - float(E) (to_float(S) y))) agree
        component by component: max |sy* - e| / max |sy*| <= 1e-10, at least 500 times below check D's s_g part at
        (12, 10) (5.2e-8), so sy* is the vector PT1's code calls exact, to the accuracy that matters;
    (6) PT5's readings follow from PT5's own numbers by PT5's functions: R1 by reading_r1 on V0a, V2, V3; R2 by V4
        against 1e-3; eps* by eps_star on the median gaps of V5 to V8.
  - Readings: if every check passes, PT5's readings R1, R2 and R3, with their numbers, as PT5 recorded them.
  - Use: as PT5's. PT6 changes no value, u, total, table or rule; PT4's result (no value) and PT1's rows in use stand.

Not blind, and its outcome known in advance: PT5's whole output was known when this rule was written, every gap and
reading among them, and so was the size of the difference that failed PT5's check (5) (about 1e-13 of max |sy*|,
inferred from the two maxima). What PT6 adds is check (5') on the vectors themselves; its forecast (not part of the
rule) is that (5') passes with max |sy* - e| / max |sy*| between 1e-14 and 1e-12 for both families, and that PT6
forms PT5's readings unchanged; under 10 minutes.
"""

import argparse
import json
import pathlib
import resource
import sys
import time

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pt5_checkd_split_p as P5  # noqa: E402  (PT5's code, unchanged)

pt = P5.pt
PT5_JSON = HERE / "pt5_checkd_split.json"
OUT_JSON = HERE / "pt6_checkd_reread.json"
OUT_TXT = HERE / "pt6_checkd_reread_output.txt"
VEC_TOL = 1e-10
PT5_KEPT = ("(1) PT4's parts", "(2) state", "(3) V0 reproduces PT4", "(4) V1 exact")


def check_pt5_file(r5, pt4):
    ok = (r5.get("rule") == "PT5" and (r5.get("omega"), r5.get("quadrature_n"), r5.get("N")) == (12, 10, 910)
          and r5.get("E") == pt4["E"] and set(PT5_KEPT) <= set(r5.get("checks", {}))
          and all(r5["checks"][k]["passed"] for k in PT5_KEPT) and set(r5.get("families", {})) == {"3Po", "1Po"})
    return ok, "PT5's file, its checks (1) to (4) passed" if ok else "not PT5's file, or its checks (1) to (4) failed"


def check_readings(r5):
    """Check (6): PT5's readings from PT5's numbers by PT5's functions."""
    worst = []
    for lab, d in r5["families"].items():
        g = d["gaps"]
        r1 = P5.reading_r1(g["V0a"]["rel"], g["V2"]["rel"], g["V3"]["rel"])
        r2 = ("one rounding of the exact vector fails check D" if g["V4"]["rel"] > P5.LIMIT_D
              else "one rounding passes")
        es = P5.eps_star(P5.EPS_SY, [d["eps_gaps"][f"V{5 + k}"]["median"] for k in range(len(P5.EPS_SY))],
                         g["V0a"]["rel"])
        same_es = es == d["eps_star"] if isinstance(es, str) else abs(es / d["eps_star"] - 1) <= 1e-12
        worst.append(r1 == d["R1"] and r2 == d["R2"] and same_es)
    return all(worst), "R1, R2 and eps* follow from PT5's numbers" if all(worst) else "they do not"


def run(log=print):
    t0 = time.time()
    host = P5.ps3.host_record()
    r5 = json.loads(PT5_JSON.read_text())
    pt4 = json.loads(P5.PT4_ROW.read_text())
    checks = {}
    checks["(1) PT5's file"] = check_pt5_file(r5, pt4)
    ok2, acc, detail = P5.check_parts(P5.load_parts())
    if not ok2:
        checks["(2) parts and state"] = (False, detail)
        return {"rule": "PT6", "checks": {k: {"passed": bool(v[0]), "detail": v[1]} for k, v in checks.items()},
                "readings_formed": False}
    st, S, H = pt.sp1.solve_p(P5.OMEGA, prec=P5.PREC)
    ok2 = len(st.basis) == pt4["N"] and st.energy.str(22, radius=False) == pt4["E"]
    checks["(2) parts and state"] = (ok2, f"{detail}; N {len(st.basis)}, E {st.energy.str(22, radius=False)}")
    Ss, Ts, Vs, Ws = pt.singlet_p.build_components_p_sigma(st.basis, 1)
    mats = {"B": (S, H), "C": (Ss, Ts - 2 * Vs + Ws)}
    y = acc["y"]
    vec = {}
    old = flint.ctx.prec
    flint.ctx.prec = P5.PREC
    try:
        for fam, lab in P5.FAM_LABEL.items():
            Sm, Hm = mats[fam]
            e = 3 * (pt.to_float(Hm) @ y - float(st.energy.mid()) * (pt.to_float(Sm) @ y))   # PT1's formula
            fo = P5.Family(fam, st, Sm, Hm)
            sy_x = fo.exact_gy(P5.arb_col(y))
            sx = np.array([float(sy_x[i, 0].mid()) for i in range(sy_x.nrows())])
            sq = acc[(fam, "s_gy")]
            vec[lab] = {"max_dev": float(np.max(np.abs(sx - e)) / np.max(np.abs(sx))),
                        "sg_dev_512": float(np.max(np.abs(sq - sx)) / np.max(np.abs(sx))),
                        "sg_dev_double": float(np.max(np.abs(sq - e)) / np.max(np.abs(e))),
                        "sg_dev_pt4": pt4["forms"]["nuclear"][lab]["checkD_sg_dev"],
                        "sg_dev_pt5": r5["families"][lab]["sg_dev"]}
            log(f"{lab}: max |sy* - e| / max |sy*| = {vec[lab]['max_dev']:.3e}")
    finally:
        flint.ctx.prec = old
    checks["(5') sy* against PT1's double vector"] = (
        all(v["max_dev"] <= VEC_TOL for v in vec.values()),
        ", ".join(f"{lab} {v['max_dev']:.2e}" for lab, v in vec.items()))
    checks["(6) PT5's readings from its numbers"] = check_readings(r5)
    passed = all(v[0] for v in checks.values())
    readings = None
    if passed:
        readings = {lab: {"R1": d["R1"], "R2": d["R2"], "R2_ratio": d["R2_ratio"], "eps_star": d["eps_star"],
                          "slopes": d["slopes"],
                          "gaps": {k: d["gaps"][k]["rel"] for k in ("V0a", "V1", "V2", "V3", "V4")},
                          "eps_medians": {k: v["median"] for k, v in d["eps_gaps"].items()},
                          "V2_quadratic_part": d["V2_quadratic_part"],
                          "production": d["production"]}
                    for lab, d in r5["families"].items()}
    return {"rule": "PT6", "omega": P5.OMEGA, "quadrature_n": P5.ORDER, "N": len(st.basis),
            "E": st.energy.str(22, radius=False),
            "checks": {k: {"passed": bool(v[0]), "detail": v[1]} for k, v in checks.items()},
            "vectors": vec, "readings_formed": passed, "readings": readings,
            "seconds": round(time.time() - t0), "host": host,
            "peak_rss_kB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def report(res):
    lines = ["W5 run 70: rule PT6, rule PT5's committed numbers read again with PT5's check (5) replaced by (5') "
             "(estimates; a measurement, no value)"]
    for k, v in res["checks"].items():
        lines.append(f"check {k}: {'pass' if v['passed'] else 'FAIL'} ({v['detail']})")
    for lab, v in res.get("vectors", {}).items():
        lines.append(f"{lab}: check D's s_g part, max |sy - sy*| / max |sy*| with the 512-bit sy*: {v['sg_dev_512']:.6e}; "
                     f"with PT1's double vector: {v['sg_dev_double']:.6e} (PT4 committed {v['sg_dev_pt4']:.6e})")
    if not res["readings_formed"]:
        lines.append("A check failed: PT6 forms no reading.")
        return lines
    for lab, d in res["readings"].items():
        es = d["eps_star"]
        lines.append(f"{lab}: R1 {d['R1']}; R2 {d['R2']} (gap(V4) / gap(V0a) = {d['R2_ratio']:.2e}); "
                     f"R3 eps* {es if isinstance(es, str) else f'{es:.2e}'}, slopes "
                     + ", ".join(f"{s:.2f}" for s in d["slopes"]))
        g = d["gaps"]
        lines.append(f"  gaps: V0a {g['V0a']:.3e}, V2 {g['V2']:.3e}, V3 {g['V3']:.3e}, V4 {g['V4']:.3e}; medians "
                     + ", ".join(f"{k} {v:.3e}" for k, v in d["eps_medians"].items())
                     + f"; V2's quadratic part {d['V2_quadratic_part']:.3e}")
        pr = d["production"]
        lines.append(f"  the row in use ('{pr['variant']}'): relative change "
                     + "; ".join(f"eps {e}: {c['row_rel']:.2e}" for e, c in pr["changes"].items())
                     + f" (committed noise term {pr['noise_term_rel']:.2e})")
    lines.append(f"time {res['seconds']} s; peak {res['peak_rss_kB'] / 1e6:.2f} GB; {res['host']['cpu']}")
    lines.append("Every number here is an estimate. PT6 changes no value, u, total, table or rule.")
    return lines


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("run")
    ap.parse_args(argv)
    if OUT_JSON.exists() or OUT_TXT.exists():
        raise SystemExit("rule PT6 has been applied; it is not rerun")
    res = run()
    OUT_JSON.write_text(json.dumps(res, indent=1, default=float) + "\n")
    lines = report(res)
    OUT_TXT.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
