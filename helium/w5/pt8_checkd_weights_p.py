#!/usr/bin/env python3
"""Task W5, run 74: rule PT8, check D's rounding gap at (Omega, order) = (12, 10) for other test vectors y, from the
exact matrices only (a measurement; every number from it is an **estimate**; no value, no new row, no quadrature).

    OMP_NUM_THREADS=2 python helium/w5/pt8_checkd_weights_p.py run     # rule PT8, applied once

Why. PT1's check D (pt_transformed_p.py) tests the identity "transformed sum = plain sum" with u = B y, y standard
normal (seed 20261230). It blocked PT1's 3P^o and 1P^o rows at Omega = 12 three times (PT2, PT4, PT7). PT5 (run 70)
traced the whole gap to rounding of the vector sy (the projections of (H - E) B y), amplified twice by the nearly
singular (E S - H)^-1: a relative error of 2 to 5e-15 per component reproduces it (PT5's eps*, 1.78e-15 for 3P^o,
4.99e-15 for 1P^o), and the gap is quadratic in that error. PT7 (run 71) found that with this y the check's scale is
2.3e27 against rows of order 1e-2, so the check does not test the identity at the rows' scale. NOTES 81h and 82h ask,
before any new row, for a measurement in code, with the exact matrices only: does check D's gap under PT5's rounding
model change when y's weights change (unit, scaled by 1/sqrt(S_mm), or a low-energy combination)? This rule makes it.

What is computed. For each family (B: 3P^o, the reduced resolvent; C: 1P^o) PT5's code (pt5_checkd_split_p.Family,
gap, unchanged) evaluates check D's gap with the scalars exact (ay*, gyy*, py*, pa*, PT5's formulas) and sy replaced
by a perturbed copy of its exact value sy* = 3 (H - E S) y. The source vectors sa_c are PT4's committed quadrature
sums (the identity holds for any sa, PT5's V1). Two rounding models, with xi standard normal per component:
    M1 (PT5's):  sy = sy* (1 + eps xi), a relative error per component;
    M2 (the sum over basis functions):  sy = sy* + eps xi a,  a_m = 3 sum_n (|H_mn| + |E| |S_mn|) |y_n|,
        the first-order rounding bound of forming sy from y's components, which PT1's code does at every
        quadrature point when it forms u = B y (pt_transformed_p.combination). M2 >= M1 component by component;
        it is large where y's terms cancel.

RULE PT8 (written and pushed before it is run; PREREGISTRATION.md section 2):
  - Inputs, fixed now: PT4's four committed parts (pt4_rows/parts/pt4_O12_n10_part{0..3}of4.json), merged once by
    pt_split_p.merge_sums (unchanged), for the source vectors sa_c and PT1's y; the state and exact matrices of PT1's
    code at Omega = 12 (sp1.solve_p, singlet_p.build_components_p_sigma(basis, +1)), in 512-bit arithmetic as PT5;
    PT5's committed output (pt5_checkd_split.json) for check (3) and the two reference levels. No quadrature is run.
  - Test vectors, per family (x the state, s = x^T S x, P y = y - x (x^T S y)/s for B, P = 1 for C):
      Y0u  PT1's y, as in PT1's code (check (3) and M2's reference level only);
      Y0   PT1's y;
      Y1   PT1's y with each component divided by sqrt(S_mm) (the family's exact S): unit weight per basis function;
      Y2   P (H - E' S)^-1 S P Y1, E' = E - 1: one step of inverse iteration, which damps each generalized
           eigencomponent e_k by 1/(e_k - E'); for B the state is removed first (else it would dominate);
      Y3   P (H - E' S)^-1 S Y2: a second step.
    Y0 to Y3 are each scaled by one factor lam > 0 so that (2/(3 s)) |y . sy*| equals max_cd |T_plain_cd| (T_plain
    from the same forms): the check's corrections then have the rows' size. The gap is evaluated with the forms of
    the unscaled columns and lam applied exactly (forms are bilinear; both models are linear in y). Y0u is not scaled.
  - Perturbations: eps = 1e-15 and 1e-14; four draws xi from numpy's default_rng(20261233), drawn afresh per
    family as in PT5 (so Y0u under M1 repeats PT5's V6 and V7 exactly); the same four draws for every vector, model
    and eps. For each (family, vector, model): the median gap of the four draws at each eps; the slope
    p = log10(med(1e-14) / med(1e-15)); eps_lim = 1e-14 (1e-3 / med(1e-14))^(1/p), the error size at which the median
    gap reaches check D's limit 1e-3 on the power law through the two medians.
  - Reference levels (the error size that reproduces the committed gap with PT1's y): for M1, PT5's eps* (the larger
    of its two families, 4.99e-15; PT5's labels 'below 1e-16' and 'above 1e-13', which occur only on small test
    bases, count as 1e-16 and 1e-13); for M2, eps_ref2 = the larger over the families of 1e-14 (g0 / med_Y0u(1e-14))^(1/p)
    with g0 PT5's committed V0a gap of that family and p Y0u's M2 slope.
  - Information, per vector: lam, max |y|, max |sy*|, max a / max |sy*| (M2's cancellation ratio), the Rayleigh
    quotient y^T H y / y^T S y, and (B) the state's overlap |x^T S y| / sqrt(s y^T S y).
  - Checks; if any fails, PT8 forms no reading:
    (1) the parts are PT4's (PT5's check_parts) and merge_sums accepts them;
    (2) the state's N and energy string equal PT4's committed row's;
    (3) Y0u under M1 gives PT5's committed V6 and V7 draws, each within 1e-9 relative, per family;
    (4) with every input exact, the gap of each vector is at most 1e-20;
    (5) the Rayleigh quotients fall: R(Y3) < R(Y2) < R(Y1), per family;
    (6) every slope p (all vectors, both models) lies in [0.9, 2.1] (between linear and quadratic in eps).
  - Readings, fixed now, per family and model, with r = med_Yk(1e-14) / med_Y0(1e-14):
    RW (weights), k = Y1: 'unchanged' if 0.5 <= r <= 2; 'changed' if r < 0.1 or r > 10; otherwise 'modest';
    RL (low energy), k = Y2 and Y3: the same labels;
    RF (fits double precision), per family and vector Y0 to Y3: 'fits' if eps_lim >= 10 x the reference level under
        both models; 'does not fit' if eps_lim is below the reference level under either model; otherwise 'marginal'.
  - Use: PT8 changes no value, u, total, table or rule. PT4's and PT7's results (no value) and PT1's rows in use
    stand. Its readings may inform a later PT rule's test vector for check D on a new (12, 10) row in parts, pushed
    before its parts; a vector that 'fits' under both models is a candidate, one that does not is not.
  - Forecast, written now and not part of the rule: every check passes. RW 'unchanged' or 'modest' under M1 for both
    families (NOTES 81h's rough reading: M1 is covariant under diagonal scaling, so Y1 only reweights the same
    amplification). RL 'changed' (lower) under M1 for Y2 and Y3; under M2 Y2 and Y3 lose part of that gain, as their
    components cancel (cancellation ratio above 10). RF: Y0 'does not fit' for both families; at least one of Y2, Y3
    'fits' or 'marginal' for each family. Slopes near 2 for Y0 and Y1; nearer 1 for Y3. The run under 20 minutes.

Not blind. Known when this rule was written: PT1's to PT7's rows, values, u, check numbers and outputs, PT5's
committed draws and readings (V0a 2.98e-4 and 2.87e-3, eps* 1.78e-15 and 4.99e-15, slopes 2.00) and PT7's scales.
No gap at (12, 10) with any test vector other than PT1's y had been formed before this rule was pushed. Before the
push the rule's code ran end to end only on a small test basis (Omega = 3, order 4, two parts; tests/test_w5_pt8.py),
where every gap is linear in eps (PT5's small-basis test found the same) and says nothing about Omega = 12.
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
import pt_split_p as split  # noqa: E402  (merge_sums, unchanged)
import pt_transformed_p as pt  # noqa: E402  (PT1's code, unchanged)

PT4_PARTS = pt5.PT4_PARTS
PT4_ROW = pt5.PT4_ROW
PT5_JSON = HERE / "pt5_checkd_split.json"
OUT_JSON = HERE / "pt8_checkd_weights.json"
OUT_TXT = HERE / "pt8_checkd_weights_output.txt"
OMEGA, ORDER, PARTS = 12, 10, 4
PREC = 512
EPS = (1e-15, 1e-14)
DRAWS = 4
SEED = 20261233                      # PT5's SEED_SY
SHIFT = 1.0                          # E' = E - SHIFT
LIMIT_D = 1e-3
REPRO_TOL = 1e-9
EXACT_TOL = 1e-20
SLOPE_RANGE = (0.9, 2.1)
FAM_LABEL = pt5.FAM_LABEL
VECTORS = ("Y0u", "Y0", "Y1", "Y2", "Y3")
SCALED = ("Y0", "Y1", "Y2", "Y3")
MODELS = ("M1", "M2")


def label(r):
    """RW / RL label for a ratio r of median gaps."""
    if 0.5 <= r <= 2.0:
        return "unchanged"
    if r < 0.1 or r > 10.0:
        return "changed"
    return "modest"


def slope_and_lim(m15, m14, target=LIMIT_D):
    """The slope p through (1e-15, m15), (1e-14, m14) and the eps at which the power law reaches target."""
    p = math.log10(m14 / m15)
    lim = EPS[1] * (target / m14) ** (1.0 / p) if p > 0 else float("nan")
    return p, lim


def reading_rf(lim1, lim2, ref1, ref2):
    if lim1 >= 10 * ref1 and lim2 >= 10 * ref2:
        return "fits"
    if lim1 < ref1 or lim2 < ref2:
        return "does not fit"
    return "marginal"


def project(fo, y):
    """P y: the state removed (S-orthogonally) for the reduced family B; y itself for C."""
    if not fo.reduced:
        return y
    c = (fo.Sx.transpose() * y)[0, 0] / fo.s
    return y - fo.x * c


def build_vectors(fo, y0):
    """Y0u, Y0, Y1, Y2, Y3 (unscaled), as N x 1 arb_mat columns."""
    n = y0.nrows()
    y1 = flint.arb_mat([[y0[i, 0] / fo.Sa[i, i].sqrt()] for i in range(n)])
    A = fo.Ha - fo.Sa * (fo.E - SHIFT)
    y2 = project(fo, A.solve(fo.Sa * project(fo, y1)))
    y3 = project(fo, A.solve(fo.Sa * y2))
    return {"Y0u": y0, "Y0": y0, "Y1": y1, "Y2": y2, "Y3": y3}


def exact_scalars(fo, y, sa, sy_x):
    """PT5's exact scalars for the test vector y."""
    return {"ay": [pt5.dot(y, sa[c]) for c in range(2)], "gyy": pt5.dot(y, sy_x),
            "py": pt5.dot(fo.x, fo.Sa * y) * 3, "pa": [pt5.dot(fo.x, sa[c]) for c in range(2)]}


def abs_bound(Hf, Sf, E, y):
    """M2's a = 3 sum_n (|H_mn| + |E| |S_mn|) |y_n| in double precision (a magnitude)."""
    yf = np.abs(np.array([float(y[i, 0].mid()) for i in range(y.nrows())]))
    return 3.0 * ((np.abs(Hf) + abs(E) * np.abs(Sf)) @ yf)


def scaled_gap(Fm, isa, iy, lam, scal, fo, sy_col):
    """PT5's gap for the test vector lam y, from the forms of the unscaled columns (F bilinear, lam exact)."""
    idx = [isa[0], isa[1], iy]
    w = [flint.arb(1), flint.arb(1), lam]
    sub = [[Fm[idx[a]][idx[b]] * w[a] * w[b] for b in range(3)] for a in range(3)]
    sc = {"ay": [v * lam for v in scal["ay"]], "gyy": scal["gyy"] * lam * lam, "py": scal["py"] * lam,
          "pa": list(scal["pa"])}
    return pt5.gap(sub, (0, 1), 2, sc, fo, sy_col * lam)


def family_run(fam, st, mats, acc, xis, log=print):
    """All columns of one family, one forms() call, then every gap."""
    fo = pt5.Family(fam, st, *mats[fam])
    sa = [pt5.arb_col(acc[(fam, "s_a", c)]) for c in pt.UNITS]
    y0 = pt5.arb_col(acc["y"])
    t0 = time.time()
    vecs = build_vectors(fo, y0)
    t_vec = time.time() - t0
    Hf, Sf = pt.to_float(fo.Ha), pt.to_float(fo.Sa)
    Ef = float(fo.E.mid())
    n = y0.nrows()
    cols, where, info = list(sa), {}, {}
    sys_x, scal = {}, {}
    for k in VECTORS:
        if k == "Y0":                # the same unscaled vector as Y0u: its columns are reused, lam differs
            sys_x[k], scal[k], info[k] = sys_x["Y0u"], scal["Y0u"], dict(info["Y0u"])
            where.update({("Y0",) + key[1:]: i for key, i in list(where.items()) if key[0] == "Y0u"})
            continue
        y = vecs[k]
        sy_x = fo.exact_gy(y)
        sys_x[k] = sy_x
        scal[k] = exact_scalars(fo, y, sa, sy_x)
        where[(k, "exact")] = len(cols)
        cols.append(sy_x)
        a = abs_bound(Hf, Sf, Ef, y)
        sy_max = max(abs(float(sy_x[i, 0].mid())) for i in range(n))
        info[k] = {"max_abs_y": max(abs(float(y[i, 0].mid())) for i in range(n)), "max_abs_sy": sy_max,
                   "cancellation_ratio": float(np.max(a)) / sy_max,
                   "rayleigh": float((pt5.dot(y, fo.Ha * y) / pt5.dot(y, fo.Sa * y)).mid())}
        if fo.reduced:
            yy = pt5.dot(y, fo.Sa * y)
            info[k]["state_overlap"] = float((abs((fo.Sx.transpose() * y)[0, 0]) / (fo.s * yy).sqrt()).mid())
        for m in MODELS:
            for e in EPS:
                for d, xi in enumerate(xis):
                    if m == "M1":
                        col = flint.arb_mat([[sy_x[i, 0] * (1 + flint.arb(e) * flint.arb(float(xi[i])))]
                                             for i in range(n)])
                    else:
                        col = flint.arb_mat([[sy_x[i, 0] + flint.arb(e) * flint.arb(float(xi[i])) * flint.arb(float(a[i]))]
                                             for i in range(n)])
                    where[(k, m, e, d)] = len(cols)
                    cols.append(col)
    t1 = time.time()
    Fm = fo.forms(cols)
    t_forms = time.time() - t1
    tmax = max(abs(Fm[i][j]) for i in range(2) for j in range(2))
    res = {}
    for k in VECTORS:
        if k == "Y0u":
            lam = flint.arb(1)
        else:
            lam = (tmax / abs(scal[k]["gyy"] * 2 / (3 * fo.s))).sqrt()
        g_exact = scaled_gap(Fm, (0, 1), where[(k, "exact")], lam, scal[k], fo, sys_x[k])
        models = {}
        for m in MODELS:
            per_eps = {}
            for e in EPS:
                draws = []
                for d in range(len(xis)):
                    i = where[(k, m, e, d)]
                    draws.append(scaled_gap(Fm, (0, 1), i, lam, scal[k], fo, cols[i])[2])
                per_eps[f"{e:.0e}"] = {"draws": draws, "median": float(np.median(draws))}
            p, lim = slope_and_lim(per_eps["1e-15"]["median"], per_eps["1e-14"]["median"])
            models[m] = {"eps": per_eps, "slope": p, "eps_lim": lim}
        res[k] = dict(info[k], lam=float(lam.mid()), exact_gap=g_exact[2], scale_after=g_exact[1], models=models)
    log(f"{FAM_LABEL[fam]}: vectors {round(t_vec)} s, forms {round(t_forms)} s ({len(cols)} columns)")
    return {"vectors": res, "T_plain_max": float(tmax.mid()), "seconds_vectors": round(t_vec),
            "seconds_forms": round(t_forms), "columns": len(cols)}


def eps_value(v):
    """PT5's eps* as a number: its out-of-range labels at the ends of PT5's range (only on small test bases)."""
    return {"below 1e-16": 1e-16, "above 1e-13": 1e-13}[v] if isinstance(v, str) else float(v)


def readings(fams, pt5_res):
    """The reference levels and RW, RL, RF (fixed in the docstring)."""
    ref1 = max(eps_value(pt5_res["families"][lab]["eps_star"]) for lab in fams)
    ref2 = 0.0
    for lab, d in fams.items():
        g0 = pt5_res["families"][lab]["gaps"]["V0a"]["rel"]
        mm = d["vectors"]["Y0u"]["models"]["M2"]
        ref2 = max(ref2, EPS[1] * (g0 / mm["eps"]["1e-14"]["median"]) ** (1.0 / mm["slope"]))
    out = {"eps_ref_M1": ref1, "eps_ref_M2": ref2, "families": {}}
    for lab, d in fams.items():
        v = d["vectors"]
        r = {}
        for m in MODELS:
            base = v["Y0"]["models"][m]["eps"]["1e-14"]["median"]
            ratio = {k: v[k]["models"][m]["eps"]["1e-14"]["median"] / base for k in ("Y1", "Y2", "Y3")}
            r[m] = {"ratios": ratio, "RW": label(ratio["Y1"]), "RL": {k: label(ratio[k]) for k in ("Y2", "Y3")}}
        r["RF"] = {k: reading_rf(v[k]["models"]["M1"]["eps_lim"], v[k]["models"]["M2"]["eps_lim"], ref1, ref2)
                   for k in SCALED}
        out["families"][lab] = r
    return out


def run(parts=None, pt4_row=None, pt5_res=None, log=print):
    t0 = time.time()
    host = ps3.host_record()
    parts = pt5.load_parts(PT4_PARTS) if parts is None else parts
    pt4 = json.loads(PT4_ROW.read_text()) if pt4_row is None else pt4_row
    pt5_res = json.loads(PT5_JSON.read_text()) if pt5_res is None else pt5_res
    checks = {}
    ok1, acc, detail = pt5.check_parts(parts)
    checks["(1) PT4's parts"] = (ok1, detail)
    if not ok1:
        return {"rule": "PT8", "checks": {k: {"passed": bool(v[0]), "detail": v[1]} for k, v in checks.items()},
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
        for e, key in ((1e-15, "V6"), (1e-14, "V7")):
            ours = d["vectors"]["Y0u"]["models"]["M1"]["eps"][f"{e:.0e}"]["draws"]
            theirs = pt5_res["families"][lab]["eps_gaps"][key]["draws"]
            worst = max(worst, max(abs(a - b) / abs(b) for a, b in zip(ours, theirs)))
    checks["(3) Y0u repeats PT5"] = (worst <= REPRO_TOL, f"max relative difference {worst:.1e}")
    ex = max(d["vectors"][k]["exact_gap"] for d in fams.values() for k in VECTORS)
    checks["(4) every input exact"] = (ex <= EXACT_TOL, f"largest gap {ex:.1e}")
    ok5 = all(d["vectors"]["Y3"]["rayleigh"] < d["vectors"]["Y2"]["rayleigh"] < d["vectors"]["Y1"]["rayleigh"]
              for d in fams.values())
    checks["(5) Rayleigh quotients fall"] = (ok5, "; ".join(
        f"{lab} " + ", ".join(f"{k} {d['vectors'][k]['rayleigh']:.6g}" for k in ("Y1", "Y2", "Y3"))
        for lab, d in fams.items()))
    slopes = [d["vectors"][k]["models"][m]["slope"] for d in fams.values() for k in VECTORS for m in MODELS]
    ok6 = all(SLOPE_RANGE[0] <= p <= SLOPE_RANGE[1] for p in slopes)
    checks["(6) slopes"] = (ok6, f"from {min(slopes):.3f} to {max(slopes):.3f}")
    passed = all(v[0] for v in checks.values())
    rd = readings(fams, pt5_res) if passed else None
    return {"rule": "PT8", "omega": OMEGA, "quadrature_n": ORDER, "N": len(st.basis),
            "E": st.energy.str(22, radius=False),
            "checks": {k: {"passed": bool(v[0]), "detail": v[1]} for k, v in checks.items()},
            "all_checks_pass": passed, "readings_formed": passed, "families": fams, "readings": rd,
            "seconds_state": round(t_state), "seconds": round(time.time() - t0), "host": host,
            "peak_rss_kB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def report(res):
    lines = ["W5 run 74: rule PT8, check D's rounding gap at (Omega, order) = (12, 10) for other test vectors y, "
             "from the exact matrices only (estimates; a measurement, no value)"]
    for k, v in res["checks"].items():
        lines.append(f"check {k}: {'pass' if v['passed'] else 'FAIL'} ({v['detail']})")
    if not res.get("families"):
        lines.append("PT8 forms no reading.")
        return lines
    for lab, d in res["families"].items():
        lines.append(f"{lab}: max |T_plain| {d['T_plain_max']:.6e}; {d['columns']} columns; vectors "
                     f"{d['seconds_vectors']} s, forms {d['seconds_forms']} s")
        for k, v in d["vectors"].items():
            extra = f", state overlap {v['state_overlap']:.1e}" if "state_overlap" in v else ""
            lines.append(f"  {k}: lam {v['lam']:.3e}, max|y| {v['max_abs_y']:.3e}, max|sy*| {v['max_abs_sy']:.3e}, "
                         f"M2/M1 size {v['cancellation_ratio']:.3e}, Rayleigh {v['rayleigh']:.6g}{extra}; "
                         f"exact gap {v['exact_gap']:.1e}, scale {v['scale_after']:.3e}")
            for m, mm in v["models"].items():
                lines.append(f"    {m}: median gap {mm['eps']['1e-15']['median']:.3e} (eps 1e-15), "
                             f"{mm['eps']['1e-14']['median']:.3e} (eps 1e-14); slope {mm['slope']:.3f}; "
                             f"eps_lim {mm['eps_lim']:.3e}")
    rd = res.get("readings")
    if rd:
        lines.append(f"reference levels: M1 {rd['eps_ref_M1']:.3e} (PT5's eps*), M2 {rd['eps_ref_M2']:.3e} "
                     f"(Y0u calibrated to PT5's V0a)")
        for lab, r in rd["families"].items():
            for m in MODELS:
                rr = r[m]
                lines.append(f"  {lab} {m}: ratios to Y0 (eps 1e-14) " + ", ".join(
                    f"{k} {v:.3e}" for k, v in rr["ratios"].items())
                    + f"; RW {rr['RW']}; RL Y2 {rr['RL']['Y2']}, Y3 {rr['RL']['Y3']}")
            lines.append(f"  {lab} RF: " + ", ".join(f"{k} {v}" for k, v in r["RF"].items()))
    else:
        lines.append("A check failed: PT8 forms no reading; the numbers above are not readings.")
    lines.append(f"time: state {res['seconds_state']} s, total {res['seconds']} s; peak "
                 f"{res['peak_rss_kB'] / 1e6:.2f} GB; {res['host']['cpu']}")
    lines.append("Every number here is an estimate. PT8 changes no value, u, total, table or rule.")
    return lines


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("run")
    ap.parse_args(argv)
    if OUT_JSON.exists() or OUT_TXT.exists():
        raise SystemExit("rule PT8 has been applied; it is not rerun")
    res = run()
    OUT_JSON.write_text(json.dumps(res, indent=1, default=float) + "\n")
    lines = report(res)
    OUT_TXT.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
