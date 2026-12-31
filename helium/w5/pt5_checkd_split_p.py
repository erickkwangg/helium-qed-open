#!/usr/bin/env python3
"""Task W5, run 70: rule PT5, rule PT4's failed check D at (Omega, order) = (12, 10) split into its sources, from
PT4's committed quadrature sums (a measurement; every number from it is an **estimate**; no value, no new row).

    OMP_NUM_THREADS=2 python helium/w5/pt5_checkd_split_p.py run       # rule PT5, applied once

Why. Rule PT4 (pt4_spin_rows_omega12_n10_p.py, run 69) gave no value: PT1's check D failed at (12, 10), the 1P^o
transformed sum with u = B y (a random combination of the basis, y from seed 20261230) equal to the plain sum only to
2.87e-3 of the forms' scale (limit 1e-3), as at order 8 (PT2, 2.96e-3), while check D's own s_g part fell 217-fold.
NOTES 78d read the order-independent part as rounding of the double-precision sums, amplified by the larger basis,
and 78h proposed either long-double sums (costly, perhaps the DGX Spark) or a check D that does not rest on one random
combination of a nearly dependent basis. Both rest on a reading no rule has tested. PT4's four committed parts hold
every quadrature sum of the row (pt_split_p.py records them), so check D's gap can be taken apart without any new
quadrature: each of its quadrature inputs can be replaced by the value the exact matrices give it.

Check D in PT1's code (pt_transformed_p.assemble_variant). For each family (3P^o: B, the reduced resolvent of
sh1_shr.gram; 1P^o: C, ps_sources.plain_form), with F(a, b) the code's smooth form ((2/9)/s a^T (E S - H)^-1 b, with
the state removed for B) and the unit source vectors sa_c (c = N, E):
    T_y[c][d] = F(sa_c - sy, sa_d - sy) + (2/(3 s)) (- ay'_c - ay'_d + gyy'),     T_plain[c][d] = F(sa_c, sa_d),
    gap = max |T_y - T_plain| / max (|T_y| + |corr_y|),
with B's state terms ay'_c = ay_c - pa_c py/(3 s), gyy' = gyy - (x . sy) py/(3 s) (for C, ay' = ay, gyy' = gyy). Its
quadrature inputs are the vector sy (the projections of (H - E) B y, Laplacian route) and the scalars ay_c (<a_c|B y>),
gyy (<(H - E) B y|B y>, kinetic route), and, for B, py (<Psi|B y>) and pa_c (<Psi|a_c>). With exact quadrature the
identity makes gap = 0, and each input has an exact counterpart from the exact matrices and the committed sa:
    sy* = 3 (H - E S) y,  ay*_c = y . sa_c,  gyy* = y . sy*,  py* = 3 x^T S y,  pa*_c = x . sa_c
(x the state's coefficients, s = x^T S x; the factor 3 is the sum over the three components). This rule evaluates the
gap in 512-bit arithmetic for sy and the scalars taken from the committed sums or from their exact counterparts.

RULE PT5 (written and pushed before it is run; PREREGISTRATION.md section 2):
  - Inputs, fixed now: PT4's four committed parts pt4_rows/parts/pt4_O12_n10_part{0..3}of4.json, merged once by
    pt_split_p.merge_sums (unchanged); the state and exact matrices of PT1's code at Omega = 12 (sp1.solve_p,
    singlet_p.build_components_p_sigma(basis, +1), 512 bits). No quadrature is run. Nothing else counts.
  - Computed, per family (B and C):
      V0  PT1's code path itself: pt_transformed_p.assemble_variant(st, S, H, sums, ('N',)) on the merged sums;
      V0a the gap in 512-bit arithmetic with every input as committed (the same numbers as V0 without the code's
          double-precision steps: its c/3 and float conversions);
      V1  every input exact (sy*, ay*, gyy*, py*, pa*);
      V2  sy as committed, the scalars exact;
      V3  sy exact, the scalars as committed;
      V4  sy* rounded once to double precision (component by component), the scalars exact;
      V5 to V8  sy* x (1 + eps xi), the scalars exact, eps = 1e-16, 1e-15, 1e-14, 1e-13, for each of four draws
          xi (standard normal per component, seed 20261233; the same four draws at every eps); the median, the
          smallest and the largest gap of the four draws;
      for V2 also F(delta, delta) with delta = sy - sy* (the part of the gap quadratic in sy's error) and
          max |delta| / max |sy*| (check D's s_g part, information);
      the production rows' response to the same kind of perturbation: the columns of the row in use (B 'full',
          C 'nuclear'), p_c = sa_c - s_g,c, times (1 + eps xi'), xi' standard normal (seed 20261234), eps = 1e-16
          and 1e-13 (the same draw at both); |change of the row| / |row| (PT1's row formula, the corrections
          unchanged) and max |change of T| / max |T|.
  - Checks; if any fails, PT5 forms no reading:
    (1) the parts are PT4's: rule 'PT4', (Omega, order) = (12, 10), parts 0 to 3 of 4, and merge_sums accepts them;
    (2) the state's N and energy string equal PT4's committed row's (pt4_rows/pt4_O12_n10.json);
    (3) V0 reproduces PT4's committed row: per family checkD_T_rel and checkD_sg_dev, and the 'nuclear' rows
        (row, row_plain, row_noise), each within 1e-12 relative;
    (4) V1's gap is at most 1e-20 for each family (the identity and this file's assembly hold);
    (5) max |sy - sy*| / max |sy*| equals PT4's committed checkD_sg_dev within 1e-6 relative, per family.
  - Readings, fixed now, per family (gap numbers are V0a's arithmetic, so all are compared in 512 bits):
    R1, where the gap comes from: 'sy' if gap(V2) >= 0.5 gap(V0a) and gap(V3) <= 0.1 gap(V0a); 'scalars' if
        gap(V3) >= 0.5 gap(V0a) and gap(V2) <= 0.1 gap(V0a); otherwise 'mixed'.
    R2, one rounding: gap(V4) against check D's limit 1e-3: 'one rounding of the exact vector fails check D' if
        gap(V4) > 1e-3, otherwise 'one rounding passes'; and gap(V4) / gap(V0a).
    R3, sensitivity: the median gaps of V5 to V8, the local slopes d log gap / d log eps between neighbours (1 where
        the gap is linear in sy's error, 2 where its quadratic part dominates), and eps*, the eps at which the log-log
        interpolation of the median gaps equals gap(V0a) ('below 1e-16' or 'above 1e-13' outside); with the
        production rows' relative changes at eps = 1e-16 and 1e-13.
  - Use: PT5 changes no value, u, total, table or rule. PT4's result (no value) and PT1's rows in use stand. Its
    readings may inform a later rule: if R1 is 'sy' and R2 'one rounding fails', check D as built cannot pass at this
    basis in double precision whatever the quadrature, which points to a better-conditioned check D (78h, second
    entry) rather than long-double sums; otherwise to the sums' arithmetic (78h, first entry).
  - Forecast, written now and not part of the rule: every check passes; R1 'sy' for both families; R2 'one rounding
    passes' for both, with gap(V4) / gap(V0a) below 0.1; eps* for 1P^o between 1e-15 and 1e-13; the production rows'
    relative change at eps = 1e-13 within a factor 3 of their committed noise terms (1P^o 5.1e-6, 3P^o 'full'
    3.7e-5, both relative); the run under 15 minutes.

Not blind. Known when this rule was written: PT1's, PT2's, PT3's and PT4's rows, values, u, check numbers and
outputs (PT4's check D: 3P^o 2.96e-4, 1P^o 2.87e-3; its s_g part 5.2e-8), and the merged sums' existence and keys.
No gap of check D with any input replaced had been formed, and no part file had been opened beyond its keys and
record fields, before this rule was pushed.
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
import pt_split_p as split  # noqa: E402  (merge_sums, unchanged)
import pt_transformed_p as pt  # noqa: E402  (PT1's code, unchanged)

PT4_PARTS = [HERE / "pt4_rows" / "parts" / f"pt4_O12_n10_part{k}of4.json" for k in range(4)]
PT4_ROW = HERE / "pt4_rows" / "pt4_O12_n10.json"
OUT_JSON = HERE / "pt5_checkd_split.json"
OUT_TXT = HERE / "pt5_checkd_split_output.txt"
OMEGA, ORDER, PARTS = 12, 10, 4
PREC = 512
EPS_SY = (1e-16, 1e-15, 1e-14, 1e-13)
EPS_ROW = (1e-16, 1e-13)
DRAWS = 4
SEED_SY, SEED_ROW = 20261233, 20261234
LIMIT_D = 1e-3
REPRO_TOL = 1e-12
EXACT_TOL = 1e-20
SG_TOL = 1e-6
FAM_LABEL = {"B": "3Po", "C": "1Po"}
ROW_VARIANT = {"B": "full", "C": "nuclear"}       # the variant of each row with the smaller u (PT1's choice)


def load_parts(paths=PT4_PARTS):
    return [json.loads(pathlib.Path(p).read_text()) for p in paths]


def check_parts(parts):
    ok = (len(parts) == PARTS and all(p.get("rule") == "PT4" and p.get("omega") == OMEGA
                                      and p.get("quadrature_n") == ORDER and p.get("parts") == PARTS for p in parts)
          and sorted(p["index"] for p in parts) == list(range(PARTS)))
    try:
        acc = split.merge_sums(parts)
    except ValueError as e:
        return False, None, f"merge_sums refused: {e}"
    return ok, acc, "PT4's four parts, merged by pt_split_p.merge_sums" if ok else "not PT4's four parts"


def arb_col(v):
    """A column (N x 1 arb_mat) from doubles (exact) or arbs."""
    return flint.arb_mat([[x if isinstance(x, flint.arb) else flint.arb(float(x))] for x in v])


def dot(a, b):
    """a . b for two N x 1 arb_mat columns."""
    return (a.transpose() * b)[0, 0]


class Family:
    """The exact matrices of one family and its smooth form F (pt_transformed_p's normalization) on many columns."""

    def __init__(self, fam, st, S, H):
        self.fam, self.reduced = fam, fam == "B"
        self.Sa, self.Ha = flint.arb_mat(S), flint.arb_mat(H)
        self.E = st.energy
        self.x = flint.arb_mat([[v] for v in st.x])
        self.s = st.s
        self.Sx = self.Sa * self.x

    def exact_gy(self, y):
        return (self.Ha * y - self.Sa * y * self.E) * 3

    def forms(self, cols):
        """F(col_i, col_j) for all i, j: (2/9)/s col_i^T (E S - H)^-1 col_j (B: with the state removed, as gram)."""
        k = len(cols)
        Bm = flint.arb_mat([[cols[j][i, 0] for j in range(k)] for i in range(cols[0].nrows())])
        if self.reduced:
            xB = (self.x.transpose() * Bm) * (1 / self.s)
            C = (self.Sa * self.E - self.Ha + self.Sx * self.Sx.transpose()).solve(Bm - self.Sx * xB)
            G = (Bm.transpose() * C) * (1 / self.s)
            return [[G[i, j] * flint.arb(2) / 9 for j in range(k)] for i in range(k)]
        C = (self.Sa * self.E - self.Ha).solve(Bm)
        G = Bm.transpose() * C
        return [[G[i, j] * flint.arb(2) / 9 / self.s for j in range(k)] for i in range(k)]


def gap(Fm, ia, iy, scal, fam_obj, sy_col):
    """Check D's gap (dev, scale, rel) from the forms Fm (indices ia = (sa_N, sa_E), iy = sy) and the scalars."""
    s = fam_obj.s
    ay, gyy = list(scal["ay"]), scal["gyy"]
    if fam_obj.reduced:
        py = scal["py"]
        ay = [ay[c] - scal["pa"][c] * py / (3 * s) for c in range(2)]
        gyy = gyy - dot(fam_obj.x, sy_col) * py / (3 * s)
    dev, scale = flint.arb(0), flint.arb(0)
    for i in range(2):
        for j in range(2):
            Fy = Fm[ia[i]][ia[j]] - Fm[ia[i]][iy] - Fm[iy][ia[j]] + Fm[iy][iy]
            corr = (-ay[i] - ay[j] + gyy) * 2 / (3 * s)
            Ty = Fy + corr
            d = abs(Ty - Fm[ia[i]][ia[j]])
            dev = d if d > dev else dev
            sc = abs(Ty) + abs(corr)
            scale = sc if sc > scale else scale
    return float(dev.mid()), float(scale.mid()), float((dev / scale).mid())


def row_change(Fm, ip, ipp, fam, row):
    """The production row's change and T's relative change when its columns p (indices ip) are replaced by the
    perturbed ones (indices ipp), the corrections unchanged (PT1's row formula)."""
    q = pt.ps.operator_coefficients()
    f = pt.FAMILIES[fam][3]
    qp, qq = f"Q'_{fam}", f"Q_{fam}"
    dT = [[float((Fm[ipp[c]][ipp[d]] - Fm[ip[c]][ip[d]]).mid()) for d in range(2)] for c in range(2)]
    T = [[float(Fm[ip[c]][ip[d]].mid()) for d in range(2)] for c in range(2)]

    def form(M, left, right):
        return sum(q[left][c] * q[right][d] * M[c][d] for c in range(2) for d in range(2))

    d_row = f / math.pi * 0.5 * (form(dT, qp, qq) + form(dT, qq, qp))
    return {"row_rel": abs(d_row) / abs(row), "T_rel": max(abs(v) for r in dT for v in r) / max(abs(v) for r in T for v in r)}


def eps_star(eps, gaps, target):
    """The eps at which the log-log interpolation of gaps(eps) reaches target."""
    le, lg = [math.log10(e) for e in eps], [math.log10(g) for g in gaps]
    t = math.log10(target)
    if t < lg[0]:
        return "below 1e-16"
    if t > lg[-1]:
        return "above 1e-13"
    for k in range(len(le) - 1):
        if lg[k] <= t <= lg[k + 1]:
            return 10 ** (le[k] + (t - lg[k]) * (le[k + 1] - le[k]) / (lg[k + 1] - lg[k]))
    return "not monotonic"


def reading_r1(g0, g2, g3):
    if g2 >= 0.5 * g0 and g3 <= 0.1 * g0:
        return "sy"
    if g3 >= 0.5 * g0 and g2 <= 0.1 * g0:
        return "scalars"
    return "mixed"


def run(parts=None, pt4_row=None, log=print):
    t0 = time.time()
    host = ps3.host_record()
    parts = load_parts() if parts is None else parts
    pt4 = json.loads(PT4_ROW.read_text()) if pt4_row is None else pt4_row
    checks = {}
    ok1, acc, detail = check_parts(parts)
    checks["(1) PT4's parts"] = (ok1, detail)
    if not ok1:
        return {"checks": checks, "readings": None}
    st, S, H = pt.sp1.solve_p(OMEGA, prec=PREC)
    t_state = time.time() - t0
    ok2 = len(st.basis) == pt4["N"] and st.energy.str(22, radius=False) == pt4["E"]
    checks["(2) state"] = (ok2, f"N {len(st.basis)}, E {st.energy.str(22, radius=False)}")
    # V0: PT1's code path, unchanged
    forms0, rows0 = pt.assemble_variant(st, S, H, acc, ("N",), prec=PREC, noise_eps=1e-13)
    worst = 0.0
    for fam, lab in FAM_LABEL.items():
        for key in ("checkD_T_rel", "checkD_sg_dev"):
            a, b = forms0[lab][key], pt4["forms"]["nuclear"][lab][key]
            worst = max(worst, abs(a - b) / abs(b))
        for key in ("row", "row_plain", "row_noise"):
            a, b = rows0[lab][key], pt4["rows"]["nuclear"][lab][key]
            worst = max(worst, abs(a - b) / abs(b))
    checks["(3) V0 reproduces PT4"] = (ok2 and worst <= REPRO_TOL, f"max relative difference {worst:.1e}")
    t_v0 = time.time() - t0
    Ss, Ts, Vs, Ws = pt.singlet_p.build_components_p_sigma(st.basis, 1)
    mats = {"B": (S, H), "C": (Ss, Ts - 2 * Vs + Ws)}
    old = flint.ctx.prec
    flint.ctx.prec = PREC
    out = {}
    try:
        y = arb_col(acc["y"])
        for fam, lab in FAM_LABEL.items():
            fo = Family(fam, st, *mats[fam])
            sa = [arb_col(acc[(fam, "s_a", c)]) for c in pt.UNITS]
            sy_q = arb_col(acc[(fam, "s_gy")])
            sy_x = fo.exact_gy(y)
            sy_d = arb_col([float(sy_x[i, 0].mid()) for i in range(sy_x.nrows())])
            rng = np.random.default_rng(SEED_SY)
            xis = [rng.standard_normal(sy_x.nrows()) for _ in range(DRAWS)]
            sy_e = [[flint.arb_mat([[sy_x[i, 0] * (1 + flint.arb(e) * flint.arb(float(xi[i])))]
                                    for i in range(sy_x.nrows())]) for xi in xis] for e in EPS_SY]
            # production columns of the row in use: p_c = sa_c - s_g,c (only the units whose u enters)
            units = pt.VARIANTS[ROW_VARIANT[fam]]
            p = [arb_col(acc[(fam, "s_a", c)] - (acc[(fam, "s_g", c)] if c in units else 0.0)) for c in pt.UNITS]
            rng = np.random.default_rng(SEED_ROW)
            xip = [rng.standard_normal(p[c].nrows()) for c in range(2)]
            pp = [[flint.arb_mat([[p[c][i, 0] * (1 + flint.arb(e) * flint.arb(float(xip[c][i])))]
                                  for i in range(p[c].nrows())]) for c in range(2)] for e in EPS_ROW]
            cols = sa + [sy_q, sy_x, sy_d] + [v for row_e in sy_e for v in row_e] + p + [c for pair in pp for c in pair]
            t1 = time.time()
            Fm = fo.forms(cols)
            t_solve = time.time() - t1
            I_SA, I_Q, I_X, I_D = (0, 1), 2, 3, 4
            I_E = [[5 + DRAWS * k + d for d in range(DRAWS)] for k in range(len(EPS_SY))]
            n_e = DRAWS * len(EPS_SY)
            I_P = (5 + n_e, 6 + n_e)
            I_PP = [(I_P[1] + 1 + 2 * k, I_P[1] + 2 + 2 * k) for k in range(len(EPS_ROW))]
            committed = {"ay": [flint.arb(float(acc[(fam, "ay", c)])) for c in pt.UNITS],
                         "gyy": flint.arb(float(acc[(fam, "gyy")])),
                         "py": flint.arb(float(acc[(fam, "psi_y")])),
                         "pa": [flint.arb(float(acc[(fam, "psi_a", c)])) for c in pt.UNITS]}
            exact = {"ay": [dot(y, sa[c]) for c in range(2)], "gyy": dot(y, sy_x),
                     "py": dot(fo.x, fo.Sa * y) * 3, "pa": [dot(fo.x, sa[c]) for c in range(2)]}
            g = {}
            g["V0a"] = gap(Fm, I_SA, I_Q, committed, fo, sy_q)
            g["V1"] = gap(Fm, I_SA, I_X, exact, fo, sy_x)
            g["V2"] = gap(Fm, I_SA, I_Q, exact, fo, sy_q)
            g["V3"] = gap(Fm, I_SA, I_X, committed, fo, sy_x)
            g["V4"] = gap(Fm, I_SA, I_D, exact, fo, sy_d)
            draws = {}
            for k, e in enumerate(EPS_SY):
                draws[f"V{5 + k}"] = [gap(Fm, I_SA, I_E[k][d], exact, fo, sy_e[k][d])[2] for d in range(DRAWS)]
            # the part of V2's gap quadratic in delta = sy - sy*
            Fdd = Fm[I_Q][I_Q] - 2 * Fm[I_Q][I_X] + Fm[I_X][I_X]
            delta = sy_q - sy_x
            dmax = max(abs(float(delta[i, 0].mid())) for i in range(delta.nrows()))
            smax = max(abs(float(sy_x[i, 0].mid())) for i in range(sy_x.nrows()))
            row_used = pt4["rows"][ROW_VARIANT[fam]][lab]["row"]
            noise_used = abs(pt4["rows"][ROW_VARIANT[fam]][lab]["row_noise"] - row_used) / abs(row_used)
            prod = {f"{e:.0e}": row_change(Fm, I_P, I_PP[k], fam, row_used) for k, e in enumerate(EPS_ROW)}
            rel = {k: v[2] for k, v in g.items()}
            for k, v in draws.items():
                rel[k] = float(np.median(v))
            slopes = [math.log10(rel[f"V{6 + k}"] / rel[f"V{5 + k}"]) for k in range(len(EPS_SY) - 1)]
            out[lab] = {
                "gaps": {k: {"dev": v[0], "scale": v[1], "rel": v[2]} for k, v in g.items()},
                "eps_gaps": {k: {"eps": EPS_SY[int(k[1:]) - 5], "draws": v, "median": rel[k], "min": min(v),
                                 "max": max(v)} for k, v in draws.items()},
                "V0_code": forms0[lab]["checkD_T_rel"], "V0_pt4": pt4["forms"]["nuclear"][lab]["checkD_T_rel"],
                "V2_quadratic_part": abs(float(Fdd.mid())) / g["V2"][1],
                "sg_dev": dmax / smax, "sg_dev_pt4": pt4["forms"]["nuclear"][lab]["checkD_sg_dev"],
                "slopes": slopes, "eps_star": eps_star(EPS_SY, [rel[f"V{5 + k}"] for k in range(len(EPS_SY))],
                                                       rel["V0a"]),
                "production": {"variant": ROW_VARIANT[fam], "row": row_used, "noise_term_rel": noise_used,
                               "changes": prod},
                "R1": reading_r1(rel["V0a"], rel["V2"], rel["V3"]),
                "R2": ("one rounding of the exact vector fails check D" if rel["V4"] > LIMIT_D
                       else "one rounding passes"),
                "R2_ratio": rel["V4"] / rel["V0a"],
                "seconds_solve": round(t_solve)}
            log(f"{lab}: done ({round(time.time() - t0)} s)")
    finally:
        flint.ctx.prec = old
    checks["(4) V1 exact"] = (all(out[lab]["gaps"]["V1"]["rel"] <= EXACT_TOL for lab in out),
                              ", ".join(f"{lab} {out[lab]['gaps']['V1']['rel']:.1e}" for lab in out))
    checks["(5) s_g part"] = (all(abs(out[lab]["sg_dev"] / out[lab]["sg_dev_pt4"] - 1) <= SG_TOL for lab in out),
                              ", ".join(f"{lab} {out[lab]['sg_dev']:.6e} (PT4 {out[lab]['sg_dev_pt4']:.6e})"
                                        for lab in out))
    passed = all(v[0] for v in checks.values())
    return {"rule": "PT5", "omega": OMEGA, "quadrature_n": ORDER, "N": len(st.basis),
            "E": st.energy.str(22, radius=False),
            "checks": {k: {"passed": bool(v[0]), "detail": v[1]} for k, v in checks.items()},
            "all_checks_pass": passed, "families": out, "readings_formed": passed,
            "seconds_state": round(t_state), "seconds_v0": round(t_v0 - t_state), "seconds": round(time.time() - t0),
            "host": host, "peak_rss_kB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def report(res):
    lines = ["W5 run 70: rule PT5, rule PT4's check D at (Omega, order) = (12, 10) split into its sources, from PT4's "
             "committed sums (estimates; a measurement, no value)"]
    for k, v in res["checks"].items():
        lines.append(f"check {k}: {'pass' if v['passed'] else 'FAIL'} ({v['detail']})")
    if not res.get("families"):
        lines.append("PT5 forms no reading.")
        return lines
    for lab, d in res["families"].items():
        g = d["gaps"]
        lines.append(f"{lab}: check D's gap (relative to its scale), 512-bit arithmetic:")
        lines.append(f"  V0  PT1's code path {d['V0_code']:.6e} (PT4 committed {d['V0_pt4']:.6e}); "
                     f"V0a every input as committed {g['V0a']['rel']:.6e}")
        names = {"V1": "every input exact", "V2": "sy as committed, scalars exact",
                 "V3": "sy exact, scalars as committed", "V4": "sy* rounded once to double, scalars exact"}
        for k, txt in names.items():
            lines.append(f"  {k}  {txt}: {g[k]['rel']:.3e}")
        for k, e in enumerate(EPS_SY):
            v = d["eps_gaps"][f"V{5 + k}"]
            lines.append(f"  V{5 + k}  sy* x (1 + {e:.0e} xi), scalars exact, {DRAWS} draws: median {v['median']:.3e} "
                         f"(from {v['min']:.3e} to {v['max']:.3e})")
        lines.append(f"  V2's part quadratic in sy's error, F(delta, delta) / scale: {d['V2_quadratic_part']:.3e}; "
                     f"max |sy - sy*| / max |sy*| = {d['sg_dev']:.6e} (PT4 {d['sg_dev_pt4']:.6e})")
        lines.append("  slopes d log gap / d log eps (V5-V6, V6-V7, V7-V8): "
                     + ", ".join(f"{s:.2f}" for s in d["slopes"]))
        es = d["eps_star"]
        lines.append(f"  eps* (the eps whose gap equals V0a's): {es if isinstance(es, str) else f'{es:.2e}'}")
        pr = d["production"]
        lines.append(f"  the row in use ('{pr['variant']}', {pr['row']:.9f}; committed noise term "
                     f"{pr['noise_term_rel']:.2e} relative): " + "; ".join(
                         f"eps {e}: row {c['row_rel']:.2e}, T {c['T_rel']:.2e} (relative)"
                         for e, c in pr["changes"].items()))
        lines.append(f"  R1 (where the gap comes from): {d['R1']}")
        lines.append(f"  R2 (one rounding): {d['R2']}; gap(V4) / gap(V0a) = {d['R2_ratio']:.3e}")
    if not res["readings_formed"]:
        lines.append("A check failed: PT5 forms no reading; the numbers above are not readings.")
    lines.append(f"time: state {res['seconds_state']} s, V0 {res['seconds_v0']} s, total {res['seconds']} s; "
                 f"peak {res['peak_rss_kB'] / 1e6:.2f} GB; {res['host']['cpu']}")
    lines.append("Every number here is an estimate. PT5 changes no value, u, total, table or rule.")
    return lines


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("run")
    ap.parse_args(argv)
    if OUT_JSON.exists() or OUT_TXT.exists():
        raise SystemExit("rule PT5 has been applied; it is not rerun")
    res = run()
    OUT_JSON.write_text(json.dumps(res, indent=1, default=float) + "\n")
    lines = report(res)
    OUT_TXT.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
