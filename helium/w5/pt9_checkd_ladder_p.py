#!/usr/bin/env python3
"""Task W5, run 75: rule PT9, rule PT8 again with error ladders that reach below saturation (a measurement; every
number from it is an **estimate**; no value, no new row, no quadrature).

    OMP_NUM_THREADS=2 python helium/w5/pt9_checkd_ladder_p.py run     # rule PT9, applied once

Why. Rule PT8 (pt8_checkd_weights_p.py, run 74) measured check D's rounding gap at (Omega, order) = (12, 10) for five
test vectors y under two rounding models of sy, M1 (PT5's relative error per component) and M2 (the first-order bound
of forming sy from y's components), at eps = 1e-15 and 1e-14 only. It formed no reading: its check (6) failed,
because under M2 the gaps of Y0, Y2 and Y3 were already at their ceiling of 1 at eps = 1e-15 (M2's errors are 3e2 to
5e9 times M1's), so their slopes could not be measured (NOTES 83c, 83f). NOTES 83h item 3 asks for PT8 again with
ladders that reach below saturation, the slopes and eps_lim taken only from levels whose median gap is well below 1.
This rule is that. Its question is PT8's: is any test vector a candidate for check D's y on a new (12, 10) row, in
particular Y1 (PT1's y with each component divided by sqrt(S_mm)), which under M1 cut the gap about 15-fold?

RULE PT9 (written and pushed before it is run; PREREGISTRATION.md section 2):
  - Inputs, code and vectors: PT8's, unchanged: PT4's four committed parts merged once by pt_split_p.merge_sums (the
    source vectors sa_c and PT1's y); the state and exact matrices of PT1's code at Omega = 12 in 512-bit arithmetic;
    PT5's Family and gap; PT8's build_vectors, exact_scalars, abs_bound, scaled_gap, label and reading_rf; the
    vectors Y0u, Y0, Y1, Y2, Y3 and their scaling lam, as in PT8's docstring. Also PT5's committed output (check (3a),
    the reference levels) and PT8's committed output (check (3b)). No quadrature is run.
  - Ladders: M1 at eps = 1e-17, 1e-16, 1e-15, 1e-14; M2 at eps = 1e-26, 1e-25, ..., 1e-15, 1e-14 (13 levels, factors
    of 10). PT8's four draws xi (numpy default_rng(20261233), drawn afresh per family), the same four draws at every
    level, model and vector, so the draws at PT8's two levels repeat PT8's.
  - Per (family, vector, model): the median gap of the four draws at each level. The fit levels are the two largest
    levels whose median lies in (0, G_MAX], G_MAX = 1e-2 (there the gap's ceiling of 1 changes it by about 1 %).
    Through them: the slope p = log10(m_hi / m_lo) / log10(e_hi / e_lo), and eps_lim = e_hi (1e-3 / m_hi)^(1/p),
    the error size at which the power law through the two fit levels reaches check D's limit 1e-3.
  - Reference levels (the error size that reproduces the committed gap of PT1's y): M1, PT5's eps* (the larger of
    its two families, 4.99e-15, as PT8); M2, eps_ref2 = the larger over the families of e_hi (g0 / m_hi)^(1/p) on
    Y0u's M2 fit levels, with g0 PT5's committed V0a gap of that family.
  - Checks; if any fails, PT9 forms no reading:
    (1) the parts are PT4's (PT5's check_parts) and merge_sums accepts them;
    (2) the state's N and energy string equal PT4's committed row's;
    (3a) Y0u under M1 at 1e-15 and 1e-14 gives PT5's committed V6 and V7 draws, each within 1e-9 relative;
    (3b) every draw at PT8's levels (both models, eps 1e-15 and 1e-14, all five vectors) equals PT8's committed
         draw within 1e-9 relative, and every lam equals PT8's within 1e-12 relative;
    (4) with every input exact, the gap of each vector is at most 1e-20;
    (5) the Rayleigh quotients fall: R(Y3) < R(Y2) < R(Y1), per family;
    (6) every (family, vector, model) has two fit levels, and every slope lies in [0.9, 2.1].
  - Readings, fixed now (PT8's, at the fit levels), per family and model:
    RW (weights): r = med_Y1(e_c) / med_Y0(e_c), with e_c the largest level at which both medians lie in (0, G_MAX];
        'unchanged' if 0.5 <= r <= 2; 'changed' if r < 0.1 or r > 10; otherwise 'modest' (PT8's labels);
        'not formed' if there is no such level;
    RL (low energy): the same for Y2 and Y3 against Y0;
    RF (fits double precision), per family and vector Y0 to Y3: 'fits' if eps_lim >= 10 x the reference level under
        both models; 'does not fit' if eps_lim is below the reference level under either model; otherwise
        'marginal' (PT8's).
  - Use: PT9 changes no value, u, total, table or rule. PT1's rows stay in use; PT4's and PT7's results (no value)
    stand. A vector whose RF is 'fits' or 'marginal' for both families is a candidate for check D's y in a later rule
    (a new (12, 10) row in parts, pushed before its parts; NOTES 83h); a vector that does not fit is not.
  - Forecast, written now and not part of the rule: every check passes. M1: PT8's numbers again at 1e-15 and 1e-14
    (RW 'changed' for both families). M2: Y0u's fit levels near 1e-19 and 1e-18 and eps_ref2 between 1e-19 and 1e-17;
    Y1's fit levels near 1e-17 and 1e-16; Y2's and Y3's near 1e-25 and 1e-24; under M2 RW 'changed' (lower) and RL
    'changed' (higher). RF: Y0 'does not fit'; Y1 'marginal' for both families (M1 limits it, as PT8's numbers show:
    eps_lim 4.1 and 3.3 times eps*); Y2 and Y3 'does not fit'. Slopes between 1.5 and 2.0. The run under 20 minutes
    (it shares the machine with the fast test set).

Not blind. Known when this rule was written: PT1's to PT8's rows, values, u, check numbers and outputs, among them
every PT8 draw at eps = 1e-15 and 1e-14. So PT9's numbers at those two levels, and with them most of M1's fits and
M1's RW and RL, were known in advance as arithmetic on committed numbers. No gap at any other level, and no M2 gap
below saturation at Omega = 12, had been formed before this rule was pushed. Before the push the rule's code ran end to
end only on a small test basis (Omega = 3, order 4, two parts; tests/test_w5_pt9.py), which says nothing about
Omega = 12.
"""

import argparse
import json
import math
import pathlib
import resource
import sys
import time

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ps3_fo_rows_p as ps3  # noqa: E402  (the host record)
import pt5_checkd_split_p as pt5  # noqa: E402  (Family, gap, check_parts, arb_col, dot: unchanged)
import pt8_checkd_weights_p as pt8  # noqa: E402  (vectors, scalars, bound, scaled gap, labels: unchanged)
import pt_transformed_p as pt  # noqa: E402  (PT1's code, unchanged)

PT4_PARTS = pt5.PT4_PARTS
PT4_ROW = pt5.PT4_ROW
PT5_JSON = pt8.PT5_JSON
PT8_JSON = pt8.OUT_JSON
OUT_JSON = HERE / "pt9_checkd_ladder.json"
OUT_TXT = HERE / "pt9_checkd_ladder_output.txt"
OMEGA, ORDER, PARTS = 12, 10, 4
PREC = 512
LADDER = {"M1": tuple(float(f"1e-{k}") for k in range(17, 13, -1)),
          "M2": tuple(float(f"1e-{k}") for k in range(26, 13, -1))}
PT8_LEVELS = (1e-15, 1e-14)
DRAWS = pt8.DRAWS
SEED = pt8.SEED
G_MAX = 1e-2
LIMIT_D = pt8.LIMIT_D
REPRO_TOL = 1e-9
LAM_TOL = 1e-12
EXACT_TOL = pt8.EXACT_TOL
SLOPE_RANGE = pt8.SLOPE_RANGE
FAM_LABEL = pt5.FAM_LABEL
VECTORS = pt8.VECTORS
SCALED = pt8.SCALED
MODELS = pt8.MODELS


def key(e):
    return f"{e:.0e}"


def fit(levels, meds, target=LIMIT_D, g_max=G_MAX):
    """The two largest levels whose median lies in (0, g_max], the slope through them and the eps at which the power
    law through them reaches target; None if fewer than two levels qualify."""
    ok = sorted((e, m) for e, m in zip(levels, meds) if 0 < m <= g_max)
    if len(ok) < 2:
        return None
    (e_lo, m_lo), (e_hi, m_hi) = ok[-2], ok[-1]
    p = math.log10(m_hi / m_lo) / math.log10(e_hi / e_lo)
    lim = e_hi * (target / m_hi) ** (1.0 / p) if p > 0 else float("nan")
    return {"e_lo": e_lo, "e_hi": e_hi, "m_lo": m_lo, "m_hi": m_hi, "slope": p, "eps_lim": lim}


def label(r):
    """PT8's RW / RL label; 'not formed' when no common level exists (r is nan)."""
    return "not formed" if math.isnan(r) else pt8.label(r)


def level_at(fitted, target):
    """The eps at which the power law through the fit levels reaches target."""
    p = fitted["slope"]
    return fitted["e_hi"] * (target / fitted["m_hi"]) ** (1.0 / p) if p > 0 else float("nan")


def common_ratio(levels, meds_k, meds_0, g_max=G_MAX):
    """(e_c, med_k(e_c) / med_0(e_c)) at the largest level where both medians lie in (0, g_max]; (None, nan) if none."""
    for e, mk, m0 in sorted(zip(levels, meds_k, meds_0), reverse=True):
        if 0 < mk <= g_max and 0 < m0 <= g_max:
            return e, mk / m0
    return None, float("nan")


def perturbed(sy_x, m, e, xi, a):
    """PT8's perturbed copy of sy* under model m at error size e (the same arithmetic as PT8's family_run)."""
    n = sy_x.nrows()
    if m == "M1":
        return flint.arb_mat([[sy_x[i, 0] * (1 + flint.arb(e) * flint.arb(float(xi[i])))] for i in range(n)])
    return flint.arb_mat([[sy_x[i, 0] + flint.arb(e) * flint.arb(float(xi[i])) * flint.arb(float(a[i]))]
                          for i in range(n)])


def family_run(fam, st, mats, acc, xis, log=print):
    """PT8's family_run with PT9's ladders: all columns of one family, one forms() call, then every gap."""
    fo = pt5.Family(fam, st, *mats[fam])
    sa = [pt5.arb_col(acc[(fam, "s_a", c)]) for c in pt.UNITS]
    y0 = pt5.arb_col(acc["y"])
    t0 = time.time()
    vecs = pt8.build_vectors(fo, y0)
    t_vec = time.time() - t0
    Hf, Sf = pt.to_float(fo.Ha), pt.to_float(fo.Sa)
    Ef = float(fo.E.mid())
    n = y0.nrows()
    cols, where, info, sys_x, scal = list(sa), {}, {}, {}, {}
    for k in VECTORS:
        if k == "Y0":                # the same unscaled vector as Y0u: its columns are reused, lam differs
            sys_x[k], scal[k], info[k] = sys_x["Y0u"], scal["Y0u"], dict(info["Y0u"])
            where.update({("Y0",) + w[1:]: i for w, i in list(where.items()) if w[0] == "Y0u"})
            continue
        y = vecs[k]
        sy_x = fo.exact_gy(y)
        sys_x[k] = sy_x
        scal[k] = pt8.exact_scalars(fo, y, sa, sy_x)
        where[(k, "exact")] = len(cols)
        cols.append(sy_x)
        a = pt8.abs_bound(Hf, Sf, Ef, y)
        sy_max = max(abs(float(sy_x[i, 0].mid())) for i in range(n))
        info[k] = {"max_abs_y": max(abs(float(y[i, 0].mid())) for i in range(n)), "max_abs_sy": sy_max,
                   "cancellation_ratio": float(np.max(a)) / sy_max,
                   "rayleigh": float((pt5.dot(y, fo.Ha * y) / pt5.dot(y, fo.Sa * y)).mid())}
        if fo.reduced:
            yy = pt5.dot(y, fo.Sa * y)
            info[k]["state_overlap"] = float((abs((fo.Sx.transpose() * y)[0, 0]) / (fo.s * yy).sqrt()).mid())
        for m in MODELS:
            for e in LADDER[m]:
                for d, xi in enumerate(xis):
                    where[(k, m, e, d)] = len(cols)
                    cols.append(perturbed(sy_x, m, e, xi, a))
    t1 = time.time()
    Fm = fo.forms(cols)
    t_forms = time.time() - t1
    tmax = max(abs(Fm[i][j]) for i in range(2) for j in range(2))
    res = {}
    for k in VECTORS:
        lam = flint.arb(1) if k == "Y0u" else (tmax / abs(scal[k]["gyy"] * 2 / (3 * fo.s))).sqrt()
        g_exact = pt8.scaled_gap(Fm, (0, 1), where[(k, "exact")], lam, scal[k], fo, sys_x[k])
        models = {}
        for m in MODELS:
            per_eps = {}
            for e in LADDER[m]:
                draws = []
                for d in range(len(xis)):
                    i = where[(k, m, e, d)]
                    draws.append(pt8.scaled_gap(Fm, (0, 1), i, lam, scal[k], fo, cols[i])[2])
                per_eps[key(e)] = {"draws": draws, "median": float(np.median(draws))}
            f = fit(LADDER[m], [per_eps[key(e)]["median"] for e in LADDER[m]])
            models[m] = {"eps": per_eps, "fit": f}
        res[k] = dict(info[k], lam=float(lam.mid()), exact_gap=g_exact[2], scale_after=g_exact[1], models=models)
    log(f"{FAM_LABEL[fam]}: vectors {round(t_vec)} s, forms {round(t_forms)} s ({len(cols)} columns)")
    return {"vectors": res, "T_plain_max": float(tmax.mid()), "seconds_vectors": round(t_vec),
            "seconds_forms": round(t_forms), "columns": len(cols)}


def readings(fams, pt5_res):
    """The reference levels and RW, RL, RF (fixed in the docstring)."""
    ref1 = max(pt8.eps_value(pt5_res["families"][lab]["eps_star"]) for lab in fams)
    ref2 = max(level_at(d["vectors"]["Y0u"]["models"]["M2"]["fit"], pt5_res["families"][lab]["gaps"]["V0a"]["rel"])
               for lab, d in fams.items())
    out = {"eps_ref_M1": ref1, "eps_ref_M2": ref2, "families": {}}
    for lab, d in fams.items():
        v = d["vectors"]
        r = {}
        for m in MODELS:
            lv = LADDER[m]
            base = [v["Y0"]["models"][m]["eps"][key(e)]["median"] for e in lv]
            ratio, at = {}, {}
            for k in ("Y1", "Y2", "Y3"):
                e_c, q = common_ratio(lv, [v[k]["models"][m]["eps"][key(e)]["median"] for e in lv], base)
                ratio[k], at[k] = q, e_c
            r[m] = {"ratios": ratio, "at": at, "RW": label(ratio["Y1"]),
                    "RL": {k: label(ratio[k]) for k in ("Y2", "Y3")}}
        r["RF"] = {k: pt8.reading_rf(v[k]["models"]["M1"]["fit"]["eps_lim"], v[k]["models"]["M2"]["fit"]["eps_lim"],
                                     ref1, ref2) for k in SCALED}
        out["families"][lab] = r
    return out


def check_pt8(fams, pt8_res):
    """Check (3b): the draws at PT8's levels and every lam equal PT8's committed ones."""
    worst_d, worst_l = 0.0, 0.0
    for lab, d in fams.items():
        theirs = pt8_res["families"][lab]["vectors"]
        for k in VECTORS:
            ours = d["vectors"][k]
            worst_l = max(worst_l, abs(ours["lam"] - theirs[k]["lam"]) / abs(theirs[k]["lam"]))
            for m in MODELS:
                for e in PT8_LEVELS:
                    a = ours["models"][m]["eps"][key(e)]["draws"]
                    b = theirs[k]["models"][m]["eps"][key(e)]["draws"]
                    worst_d = max(worst_d, max(abs(x - z) / abs(z) for x, z in zip(a, b)))
    return worst_d <= REPRO_TOL and worst_l <= LAM_TOL, f"max relative difference: draws {worst_d:.1e}, lam {worst_l:.1e}"


def run(parts=None, pt4_row=None, pt5_res=None, pt8_res=None, log=print):
    t0 = time.time()
    host = ps3.host_record()
    parts = pt5.load_parts(PT4_PARTS) if parts is None else parts
    pt4 = json.loads(PT4_ROW.read_text()) if pt4_row is None else pt4_row
    pt5_res = json.loads(PT5_JSON.read_text()) if pt5_res is None else pt5_res
    pt8_res = json.loads(PT8_JSON.read_text()) if pt8_res is None else pt8_res
    checks = {}
    ok1, acc, detail = pt5.check_parts(parts)
    checks["(1) PT4's parts"] = (ok1, detail)
    if not ok1:
        return {"rule": "PT9", "checks": {k: {"passed": bool(v[0]), "detail": v[1]} for k, v in checks.items()},
                "all_checks_pass": False, "readings_formed": False, "families": None}
    st, S, H = pt.sp1.solve_p(OMEGA, prec=PREC)
    t_state = time.time() - t0
    ok2 = len(st.basis) == pt4["N"] and st.energy.str(22, radius=False) == pt4["E"]
    checks["(2) state"] = (ok2, f"N {len(st.basis)}, E {st.energy.str(22, radius=False)}")
    Ss, Ts, Vs, Ws = pt.singlet_p.build_components_p_sigma(st.basis, 1)
    mats = {"B": (S, H), "C": (Ss, Ts - 2 * Vs + Ws)}
    old = flint.ctx.prec
    flint.ctx.prec = PREC
    fams = {}
    try:
        for fam, lab in FAM_LABEL.items():
            rng = np.random.default_rng(SEED)
            xis = [rng.standard_normal(len(st.basis)) for _ in range(DRAWS)]
            fams[lab] = family_run(fam, st, mats, acc, xis, log=log)
    finally:
        flint.ctx.prec = old
    worst = 0.0
    for lab, d in fams.items():
        for e, kk in ((1e-15, "V6"), (1e-14, "V7")):
            ours = d["vectors"]["Y0u"]["models"]["M1"]["eps"][key(e)]["draws"]
            theirs = pt5_res["families"][lab]["eps_gaps"][kk]["draws"]
            worst = max(worst, max(abs(a - b) / abs(b) for a, b in zip(ours, theirs)))
    checks["(3a) Y0u repeats PT5"] = (worst <= REPRO_TOL, f"max relative difference {worst:.1e}")
    checks["(3b) PT8's levels repeat PT8"] = check_pt8(fams, pt8_res)
    ex = max(d["vectors"][k]["exact_gap"] for d in fams.values() for k in VECTORS)
    checks["(4) every input exact"] = (ex <= EXACT_TOL, f"largest gap {ex:.1e}")
    ok5 = all(d["vectors"]["Y3"]["rayleigh"] < d["vectors"]["Y2"]["rayleigh"] < d["vectors"]["Y1"]["rayleigh"]
              for d in fams.values())
    checks["(5) Rayleigh quotients fall"] = (ok5, "; ".join(
        f"{lab} " + ", ".join(f"{k} {d['vectors'][k]['rayleigh']:.6g}" for k in ("Y1", "Y2", "Y3"))
        for lab, d in fams.items()))
    fits = [d["vectors"][k]["models"][m]["fit"] for d in fams.values() for k in VECTORS for m in MODELS]
    slopes = [f["slope"] for f in fits if f is not None]
    missing = sum(f is None for f in fits)
    ok6 = missing == 0 and all(SLOPE_RANGE[0] <= p <= SLOPE_RANGE[1] for p in slopes)
    checks["(6) fit levels and slopes"] = (ok6, f"{missing} without two fit levels; slopes from "
                                           f"{min(slopes):.3f} to {max(slopes):.3f}" if slopes else
                                           f"{missing} without two fit levels; no slope")
    passed = all(v[0] for v in checks.values())
    rd = readings(fams, pt5_res) if passed else None
    return {"rule": "PT9", "omega": OMEGA, "quadrature_n": ORDER, "N": len(st.basis),
            "E": st.energy.str(22, radius=False), "ladders": {m: [key(e) for e in LADDER[m]] for m in MODELS},
            "checks": {k: {"passed": bool(v[0]), "detail": v[1]} for k, v in checks.items()},
            "all_checks_pass": passed, "readings_formed": passed, "families": fams, "readings": rd,
            "seconds_state": round(t_state), "seconds": round(time.time() - t0), "host": host,
            "peak_rss_kB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def report(res):
    lines = ["W5 run 75: rule PT9, rule PT8 again with error ladders that reach below saturation: check D's rounding "
             "gap at (Omega, order) = (12, 10) for five test vectors y, from the exact matrices only (estimates; a "
             "measurement, no value)"]
    for k, v in res["checks"].items():
        lines.append(f"check {k}: {'pass' if v['passed'] else 'FAIL'} ({v['detail']})")
    if not res.get("families"):
        lines.append("PT9 forms no reading.")
        return lines
    lines.append("ladders: " + "; ".join(f"{m} {res['ladders'][m][0]} to {res['ladders'][m][-1]} "
                                         f"({len(res['ladders'][m])} levels)" for m in MODELS))
    for lab, d in res["families"].items():
        lines.append(f"{lab}: max |T_plain| {d['T_plain_max']:.6e}; {d['columns']} columns; vectors "
                     f"{d['seconds_vectors']} s, forms {d['seconds_forms']} s")
        for k, v in d["vectors"].items():
            extra = f", state overlap {v['state_overlap']:.1e}" if "state_overlap" in v else ""
            lines.append(f"  {k}: lam {v['lam']:.3e}, max|y| {v['max_abs_y']:.3e}, max|sy*| {v['max_abs_sy']:.3e}, "
                         f"M2/M1 size {v['cancellation_ratio']:.3e}, Rayleigh {v['rayleigh']:.6g}{extra}; "
                         f"exact gap {v['exact_gap']:.1e}, scale {v['scale_after']:.3e}")
            for m, mm in v["models"].items():
                meds = " ".join(f"{mm['eps'][e]['median']:.2e}" for e in res["ladders"][m])
                f = mm["fit"]
                ftxt = (f"fit levels {f['e_lo']:.0e}, {f['e_hi']:.0e}; slope {f['slope']:.3f}; eps_lim "
                        f"{f['eps_lim']:.3e}" if f else "fewer than two fit levels")
                lines.append(f"    {m}: medians {meds}; {ftxt}")
    rd = res.get("readings")
    if rd:
        lines.append(f"reference levels: M1 {rd['eps_ref_M1']:.3e} (PT5's eps*), M2 {rd['eps_ref_M2']:.3e} "
                     f"(Y0u's M2 fit calibrated to PT5's V0a)")
        for lab, r in rd["families"].items():
            for m in MODELS:
                rr = r[m]
                lines.append(f"  {lab} {m}: ratios to Y0 " + ", ".join(
                    f"{k} {v:.3e} (at {rr['at'][k]:.0e})" if rr["at"][k] else f"{k} not formed"
                    for k, v in rr["ratios"].items())
                    + f"; RW {rr['RW']}; RL Y2 {rr['RL']['Y2']}, Y3 {rr['RL']['Y3']}")
            lines.append(f"  {lab} RF: " + ", ".join(f"{k} {v}" for k, v in r["RF"].items()))
        cand = [k for k in SCALED if all(r["RF"][k] in ("fits", "marginal") for r in rd["families"].values())]
        lines.append("candidates for check D's y (RF 'fits' or 'marginal' for both families): "
                     + (", ".join(cand) if cand else "none"))
    else:
        lines.append("A check failed: PT9 forms no reading; the numbers above are not readings.")
    lines.append(f"time: state {res['seconds_state']} s, total {res['seconds']} s; peak "
                 f"{res['peak_rss_kB'] / 1e6:.2f} GB; {res['host']['cpu']}")
    lines.append("Every number here is an estimate. PT9 changes no value, u, total, table or rule.")
    return lines


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("run")
    ap.parse_args(argv)
    if OUT_JSON.exists() or OUT_TXT.exists():
        raise SystemExit("rule PT9 has been applied; it is not rerun")
    res = run()
    OUT_JSON.write_text(json.dumps(res, indent=1, default=float) + "\n")
    lines = report(res)
    OUT_TXT.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
