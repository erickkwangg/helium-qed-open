#!/usr/bin/env python3
"""Task W5, run 54: S_HR of helium 2^3P by rule SP8: rule SP7's long-double row at the next basis, Omega = 12, which
gives a second basis step (estimates).

    OMP_NUM_THREADS=1 python helium/w5/sp8_shr_p_omega12.py part --part 0 --of 4   # one part of the row (12, 8, 1500)
    OMP_NUM_THREADS=1 python helium/w5/sp8_shr_p_omega12.py combine               # the row from its four parts
    OMP_NUM_THREADS=1 python helium/w5/sp8_shr_p_omega12.py checks                # the second pass on the same parts
    python helium/w5/sp8_shr_p_omega12.py value                                    # rule SP8 on the row
    OMP_NUM_THREADS=1 python helium/w5/sp8_shr_p_omega12.py pass10                # the check before the rule

Why (NOTES 62e, 62i item 2). Since rule S14 the per-term table compares rule SP7's S_HR(2^3P) = 190.798615831
(u 4.34e-5) with PYP21 Table 3's 190.798218(3): "more than 3U apart (unconfirmed)", 8.6 U. 88 % of SP7's u is twice
its one basis step, Omega 8 -> 10 (+1.91e-5). With one step nothing tests that the convergence is regular, so a
second step is the direct test (62e). Run 53's probe (omega12_timing_probe.py) found that one part of four of an
Omega = 12 row in SP6's long-double form takes about 25 minutes and 2 GB, so the row fits the cloud sandbox.

RULE SP8 (written and pushed before its row existed; PREREGISTRATION.md section 2, in the form of SP6 and SP7):
  - Production row, fixed now: (Omega, quadrature order, chunk) = (12, 8, 1500), ea_prime.log_rule, run 47's "both"
    form (pfree_trial.VARIANTS["both"]), N = 910, with SP6's long-double code unchanged (sp6_shr_p_ld.run_part and
    vectors_free_ld): K = 4 parts over the quadrature's chunks (sp4_shr_p.chunk_starts), one process and one thread
    each, stored as SP6's parts are; `combine` is SP6's with SP7's noise factor (sp6_shr_p_ld.combine with
    noise_ld=True: three draws at 1e-16, each factor formed in long double). Nothing else counts as a row of SP8.
  - The second pass (`checks`), fixed now, on the same four parts summed in the same order: one more 512-bit solve
    (sh1_shr.gram's lines, keeping |x^T S c_j / s| for each column j) with the columns Af and Bf (the "both" form's
    two sides, formed as pfree_trial.trial_row forms them), b, bp, b - g_y and bp - kappa g_y. Here g_y = (H - E S) y
    is formed at 512 bits (flint) from the exact matrices and passed to the solve as arbs (ea_prime.to_arb lets
    arbs through), and y^T g_y, x^T S y and x^T g_y are formed at 512 bits too. It gives check D2 in exact form
    (run 48's diagnostic, sp4_d2_diagnostic.py, without its rounding of g_y to double), the orthogonality of the
    value's two columns, and the "both" form's smooth part, <H_R> and <H_R'> a second time.
  - Why the second pass (from committed rows, before this row): two of SP6's checks measure their own columns, not
    the value, and both grow fast with the basis.
      Check D2 as trial_row forms it (g_y in double from the float matrices): 9.6e-12 of its scale at Omega = 8
        (SP4), 3.1e-6 at Omega = 10 (SP4 and SP6), up 3.2e5 times. Run 48's diagnostic showed that this is the
        double arithmetic of g_y (5.3e-11 with g_y exact, then rounded to double). Another such step would bring it
        to about 1 at Omega = 12, far above SP5's 1e-4.
      The largest |x^T S c_j / s| over all of trial_row's columns: 3.8e-16 at Omega = 8, 8.2e-13 at Omega = 10, up
        2,160 times; it is the same in SP4's double row and SP6's long-double row to 11 digits, so the rounding of
        the value's columns does not set it. Another such step gives about 2e-9, above SP6's 1e-10.
    SP8 records both as the row gives them, and checks the exact D2 and the orthogonality's effect on the value.
  - Checked before the rule was pushed (`pass10`, on SP6's committed parts at Omega = 10; sp8_pass_omega10.json; not a
    row of any rule): the second pass gives SP7's row's "both" smooth part, <H_R> and <H_R'> exactly; check D2 in
    exact form is -1.2e-16 of its scale (the row's, g_y in double: -3.1e-6); a_j is -3.1e-24 for Af and 3.6e-23 for
    Bf, and 1.0e-13 and 8.2e-13 for D2's two columns, the latter being the row's orthogonality figure; the
    orthogonality term is 1.3e-22. A dry run at Omega = 2 on a truncated quadrature (four parts, `combine`, the second
    pass; values meaningless) also repeats its row exactly.
  - Value: S = s_12 + SQ1's correction, where s_12 is the "both" value of the row and SQ1's correction is the order
    correction D8 + d10 + d12 = 8.999e-5 that rule SQ1 stored for 2^3P (sq1_value.json), unchanged, as SP6.
  - u, added linearly:
      the Omega term: the larger of 2 |D12| and the geometric tail |D12| r / (1 - r), where D12 = s_12 - s_10,
        D10 = s_10 - s_8 and r = |D12| / |D10|; s_10 is SP7's s_LD (the "both" value of SP7's committed row
        (10, 8, 1500)) and s_8 the "both" value of SP4's committed double row (8, 8, 1500) (section 2: twice the
        change between the two largest bases, or the spread of an extrapolation if that is larger);
      SQ1's order term for 2^3P as SQ1 stored it (1.63e-6), as SP6;
      the noise term of the new row: the largest |change| of s_12 in its three draws;
      the rounding allowance of the earlier rows: SP7's noise term once (s_10 enters the Omega step) and 2 x the
        largest |noise change| stored in SP4's double rows (8, 8, 1500) and (8, 10, 1500) (their model at 1e-13;
        they enter SQ1's D8 once each);
      the orthogonality term from the second pass: (|a_Af| |m_Bf| + |a_Bf| |m_Af|) / 2, with a_j = x^T S c_j / s and
        m_j = x^T col_j / s (a component a x of c_j moves G_ij = col_i^T c_j / s by a m_i);
      half the |asymmetry| of the "both" form at the new row.
  - Checks; if one fails, the rule gives no value:
    (1) the row is made of exactly the parts 0, ..., 3 of 4, which cover each of its chunks once (sp4.parts_check),
        in long double with a 64-bit mantissa; it is (12, 8, 1500) with N = 910 and SP7's noise factor; the parts,
        the row and the second pass have the same N and the same energy (22 digits);
    (2) the quadrature reproduces the state's exact norm, |<psi|psi>_quadrature / s - 1| <= 1e-6;
    (3) the second pass gives the row's "both" smooth part, <H_R> and <H_R'> to 1e-12 relative, and the energy at
        Omega = 12 lies below SP7's at Omega = 10 (the Omega = 10 basis is part of the Omega = 12 one);
    (4) check C3 <= 1e-3 and each of the three parts of check C4 <= 1e-5 in absolute value (SP4's);
    (5) check D2 in exact form <= 1e-4 x its scale (SP5's tolerance), and the orthogonality term <= 1e-6;
    (6) the noise term and the half asymmetry each below 1 % of |value| (SP4's);
    (7) the steps fall: |D12| < |D10|;
    (8) SQ1's file passes SP6's check (8) (sp6_shr_p_ld's lines, unchanged);
    (9) SP7's file passes all its checks and has a value; its s_LD is the "both" value of SP7's committed row
        exactly, that row is (10, 8, 1500) and its energy is the one stored in the row.
  - Also printed (not part of the value): D10, D12 and r; the other forms at Omega = 12 and their change from
    Omega = 10; check D2 and the largest |x^T S c_j / s| as trial_row forms them; the per-column orthogonality of
    the second pass; SP8 - SP7 with both u.
  - What a later rule does with SP8 (fixed now, before the row): a later rule S15 (not yet written) puts SP8's value
    and u in place of SP7's S_HR(2^3P) if and only if SP8's u is smaller than SP7's (4.34e-5); and if
    |SP8 - SP7| > u(SP8) + u(SP7), S15 adds |SP8 - SP7| to the u it uses. Otherwise SP7 stays.
A rule that gives no value is not changed afterwards; a new rule would say what it knew. SP7, SQ1 and S14 stand as
applied; SP8 changes none of them, and nothing here changes a total or the per-term table.

Not blind, and it cannot be: SP7's, SP6's, SP4's and SQ1's rows and values, the printed value, S14's table (8.6 U)
and the probe's Omega = 12 energy and timing were known; no S_HR at Omega = 12 had been formed. A reading written
before the row (not a rule): the step 8 -> 10 is +1.91e-5; if the convergence is regular, the step 10 -> 12 is
smaller and of the same sign, which moves the value away from the printed one; the printed value would need a step
of about -4e-4, twenty times the last one and of the other sign. Everything here is an **estimate** (quadrature;
convergence with the basis).
"""

import argparse
import decimal
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "h5"))
import flint  # noqa: E402
import ea_prime as ep  # noqa: E402
import pfree_trial as pf  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
import sp4_shr_p as sp4  # noqa: E402
import sp6_shr_p_ld as sp6  # noqa: E402

LD = np.longdouble
ROWS_DIR = HERE / "sp8_rows"
PARTS_DIR = ROWS_DIR / "parts"
VALUE_FILE = HERE / "sp8_value.json"
OUTPUT_FILE = HERE / "sp8_value_output.txt"
SP7_FILE = HERE / "sp7_value.json"
SP7_ROWS = sp6.SP7_ROWS_DIR
SP4_ROWS = sp4.ROWS_DIR
SQ1_FILE = sp6.SQ1_FILE
ROW = (12, 8, 1500)
N_ROW = 910
SP7_ROW = sp6.VALUE_ROW                     # (10, 8, 1500)
OMEGA8_ROWS = sp6.OMEGA8_ROWS               # (8, 8, 1500), (8, 10, 1500)
K_PARTS = sp6.K_PARTS                       # 4
OMEGA8_FACTOR = 2                           # SP4's two Omega = 8 rows enter SQ1's D8 once each
SP7_FACTOR = 1                              # s_10 enters the Omega step once
TOL_NORM, TOL_C3, TOL_C4, TOL_D2, TOL_SHARE = sp6.TOL_NORM, sp6.TOL_C3, sp6.TOL_C4, sp6.TOL_D2, sp6.TOL_SHARE
TOL_REPRO = 1e-12                           # check (3)
TOL_ORTHO_TERM = 1e-6                       # check (5)
FORMS, OTHER_FORMS = sp6.FORMS, sp6.OTHER_FORMS
PASS_COLS = ("Af", "Bf", "b", "bp", "b - g_y", "bp - kappa g_y")
PASS10_FILE = HERE / "sp8_pass_omega10.json"     # the second pass on SP6's parts at Omega = 10, run before the rule


def part_file(part, of=K_PARTS, d=PARTS_DIR):
    return sp6.part_file(*ROW, part, of, d)


def row_file(d=ROWS_DIR):
    return sp6.row_file(*ROW, d=d)


def checks_file(d=ROWS_DIR):
    return pathlib.Path(d) / ("omega%d_n%d_chunk%d_checks.json" % ROW)


def load_json(f):
    f = pathlib.Path(f)
    return json.loads(f.read_text()) if f.exists() else None


def load_parts(omega, n, chunk, of, parts_dir):
    return [json.loads(sp6.part_file(omega, n, chunk, k, of, parts_dir).read_text()) for k in range(of)]


def gram_columns(S, H, x, energy, cols, prec=512):
    """sh1_shr.gram's lines, returning for every column j also a_j = x^T S c_j / s (signed), not only the largest
    |a_j|: G[i][j] = col_i^T c_j / s with c_j = (E S - H + S x x^T S)^-1 (col_j - (x^T col_j / s) S x), the means
    x^T col_j / s and the list of a_j."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        N, k = len(x), len(cols)
        xa = flint.arb_mat([[v] for v in x])
        Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
        Sx = Sa * xa
        s = (xa.transpose() * Sx)[0, 0]
        B = flint.arb_mat([[ep.to_arb(cols[j][i]) for j in range(k)] for i in range(N)])
        xB = (xa.transpose() * B) * (1 / s)
        C = (Sa * energy - Ha + Sx * Sx.transpose()).solve(B - Sx * xB)
        Gm = (B.transpose() * C) * (1 / s)
        orth = (Sx.transpose() * C) * (1 / s)
        G = [[float(Gm[i, j].mid()) for j in range(k)] for i in range(k)]
        means = [float(xB[0, j].mid()) for j in range(k)]
        alphas = [float(orth[0, j].mid()) for j in range(k)]
        return G, means, alphas
    finally:
        flint.ctx.prec = old


def exact_gy(S, H, x, energy, y, prec=512):
    """g_y = (H - E S) y at prec bits (a list of arbs), and y^T g_y, x^T S y and x^T g_y at prec bits, as floats."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
        ya = flint.arb_mat([[float(v)] for v in y])
        xa = flint.arb_mat([[v] for v in x])
        g = Ha * ya - (Sa * ya) * energy
        gl = [g[i, 0] for i in range(len(y))]
        yg = float((ya.transpose() * g)[0, 0].mid())
        xSy = float((xa.transpose() * (Sa * ya))[0, 0].mid())
        xg = float((xa.transpose() * g)[0, 0].mid())
        return gl, yg, xSy, xg
    finally:
        flint.ctx.prec = old


def second_pass(st, S, H, vectors, prec=512):
    """Rule SP8's second pass (docstring) on vectors_free_ld's eight outputs summed over the parts."""
    b, bp, gv, gp, sums, weak, free, fsums = vectors
    c, K = sp1.QPRIME_OVER_Q, pf.KAPPA
    gvw = gv + weak["qr"]
    gP = free["gP_lap"]
    Af = b - gvw - gP                       # trial_row's lines, in its order
    Bf = bp - c * gvw - K * gP
    N = len(st.basis)
    y = np.random.default_rng(pf.Y_SEED).standard_normal(N)
    g, yg, xSy, xg = exact_gy(S, H, st.x, st.energy, y, prec=prec)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        ay = [ep.to_arb(b[i]) - g[i] for i in range(N)]
        by = [ep.to_arb(bp[i]) - g[i] * K for i in range(N)]
    finally:
        flint.ctx.prec = old
    G, means, alphas = gram_columns(S, H, st.x, st.energy, [Af, Bf, b, bp, ay, by], prec=prec)
    s = float(st.s.mid())
    hr, hrp = means[2], means[3]
    t_plain = 0.5 * (G[3][2] + G[2][3])
    sc_y = {"qf": 0.0, "qfp": 0.0, "qg_w": 0.0,
            "Ufp": float(bp @ y) / s - hrp * xSy / s, "Uf": float(b @ y) / s - hr * xSy / s,
            "gQ_U": 0.0, "gP_Q": 0.0, "gP_U": yg / s - (xg / s) * (xSy / s)}
    t_y2 = 0.5 * (G[5][4] + G[4][5]) + pf.scalars_free(1, K, c, sc_y)
    d2_scale = max(abs(K * sc_y["Uf"]), abs(sc_y["Ufp"]), abs(K * sc_y["gP_U"]))
    ortho_term = 0.5 * (abs(alphas[0]) * abs(means[1]) + abs(alphas[1]) * abs(means[0]))
    return {"N": N, "E": st.energy.str(22, radius=False), "columns": list(PASS_COLS),
            "both_smooth": 0.5 * (G[1][0] + G[0][1]), "H_R": hr, "H_R_prime": hrp,
            "means": dict(zip(PASS_COLS, means)), "alphas": dict(zip(PASS_COLS, alphas)),
            "ortho_term": ortho_term, "checkD2_exact_dev": t_y2 - t_plain, "checkD2_exact_scale": d2_scale,
            "plain": t_plain}


def run_checks(omega=ROW[0], n=ROW[1], chunk=ROW[2], of=K_PARTS, parts_dir=PARTS_DIR, prec=512):
    t0 = time.time()
    parts = load_parts(omega, n, chunk, of, parts_dir)
    ok, msg = sp4.parts_check(parts, of)
    if not ok:
        raise SystemExit("checks: " + msg)
    st, S, H = sp1.solve_p(omega, prec=prec)
    res = second_pass(st, S, H, sp6.add_parts(parts), prec=prec)
    res.update({"omega": omega, "quadrature_n": n, "chunk": chunk, "parts_check": msg, "E_parts": parts[0]["E"],
                "N_parts": parts[0]["N"], "mantissa_bits": sorted({p["longdouble_mantissa_bits"] for p in parts}),
                "arithmetic_parts": sorted({p["arithmetic"] for p in parts}), "seconds": round(time.time() - t0),
                "label": "rule SP8's second pass (sp8_shr_p_omega12.py): check D2 in exact form, the orthogonality "
                         "of each column, the 'both' smooth part, <H_R> and <H_R'>, from the row's parts"})
    return res


def apply_rule(row, chk, sp7, sp7_row, sp4_rows, sq1):
    """Rule SP8 on its row, its second pass, SP7's file and committed row, SP4's committed double rows
    ({(Omega, n, chunk): row}) and SQ1's file. Returns a dict with the checks, and the value and u if all pass."""
    checks, notes = {}, []
    if row is None or chk is None:
        return {"value": None, "checks": {"row_present": False}, "notes": ["missing row or second pass %s" % (ROW,)]}
    if (any(sp4_rows.get(k) is None for k in OMEGA8_ROWS + (SP7_ROW,)) or sq1 is None or sp7 is None
            or sp7_row is None):
        return {"value": None, "checks": {"inputs_present": False},
                "notes": ["missing SP4 rows, SQ1's file or SP7's file or row"]}
    s_12 = row["forms"]["both"]["value"]
    s_10 = sp7_row["forms"]["both"]["value"]
    s_8 = sp4_rows[OMEGA8_ROWS[0]]["forms"]["both"]["value"]
    # (1) parts
    pp = row.get("sp6_parts", {})
    checks["1_parts"] = bool(pp.get("of") == K_PARTS and pp.get("check", "").startswith("parts 0..")
                             and pp.get("E_parts") == row["E"] and pp.get("N_parts") == row["N"]
                             and row.get("arithmetic") == "longdouble" and row.get("noise_ld") is True
                             and (row["omega"], row["quadrature_n"], row["chunk"]) == ROW and row["N"] == N_ROW
                             and chk.get("N") == row["N"] and chk.get("E") == row["E"]
                             and chk.get("E_parts") == row["E"] and chk.get("N_parts") == row["N"]
                             and (chk.get("omega"), chk.get("quadrature_n"), chk.get("chunk")) == ROW
                             and str(chk.get("parts_check", "")).startswith("parts 0..")
                             and chk.get("mantissa_bits") == [64])
    # (2) norm
    checks["2_norm"] = abs(row["norm_ratio"] - 1) <= TOL_NORM
    # (3) the second pass reproduces the row; the energy falls
    c3 = True
    for name, a_, b_ in (("both smooth", chk["both_smooth"], row["forms"]["both"]["smooth"]),
                         ("<H_R>", chk["H_R"], float(row["H_R"])), ("<H_R'>", chk["H_R_prime"], float(row["H_R_prime"]))):
        rel = (a_ - b_) / abs(b_)
        notes.append("check 3: second pass minus row, %s: %+.2e relative (at most %.0e)" % (name, rel, TOL_REPRO))
        c3 = c3 and abs(rel) <= TOL_REPRO
    e_falls = decimal.Decimal(row["E"]) < decimal.Decimal(sp7_row["E"])
    notes.append("check 3: E(12) - E(10) = %+.3e" % float(decimal.Decimal(row["E"]) - decimal.Decimal(sp7_row["E"])))
    checks["3_second_pass_and_energy"] = bool(c3 and e_falls)
    # (4) C3 and C4
    checks["4_c3_c4"] = bool(row["checkC3_rel"] <= TOL_C3 and abs(row["checkC4_gPq_rel"]) <= TOL_C4
                             and abs(row["checkC4_gPU_rel"]) <= TOL_C4 and abs(row["checkC4_lap_rel"]) <= TOL_C4)
    # (5) D2 in exact form; the orthogonality term
    d2_rel = chk["checkD2_exact_dev"] / chk["checkD2_exact_scale"]
    notes.append("check 5: D2 in exact form %+.2e of its scale (at most %.0e); orthogonality term %.2e (at most %.0e)"
                 % (d2_rel, TOL_D2, chk["ortho_term"], TOL_ORTHO_TERM))
    notes.append("recorded, not checks: D2 as trial_row forms it %+.2e of its scale; largest |x^T S c_j / s| over "
                 "trial_row's columns %.2e" % (row["checkD2_dev"] / row["checkD2_scale"], row["ortho_check"]))
    checks["5_d2_exact_ortho"] = bool(abs(chk["checkD2_exact_dev"]) <= TOL_D2 * chk["checkD2_exact_scale"]
                                      and chk["ortho_term"] <= TOL_ORTHO_TERM)
    # (7) the steps fall
    d10, d12 = s_10 - s_8, s_12 - s_10
    r = abs(d12) / abs(d10)
    notes.append("check 7: D10 = s_10 - s_8 = %+.3e, D12 = s_12 - s_10 = %+.3e, r = |D12|/|D10| = %.3f"
                 % (d10, d12, r))
    checks["7_steps_fall"] = bool(abs(d12) < abs(d10))
    # (8) SQ1's file, SP6's check (8) unchanged
    q = sq1.get("states", {}).get("2^3P", {})
    stp = q.get("steps", {})
    corr = q.get("correction")
    s_dbl = sp4_rows[SP7_ROW]["forms"]["both"]["value"]
    c8 = (sq1.get("rule") == "SQ1" and sq1.get("all_guards_pass") is True and q.get("value_rule") == "SP5"
          and q.get("value_row") == str(SP7_ROW) and q.get("s_v") == s_dbl and corr is not None
          and all(k in stp for k in ("D8", "d10", "d12"))
          and abs(corr - (stp["D8"] + stp["d10"] + stp["d12"])) <= sp6.TOL_SQ1_CORRECTION
          and "order_term" in q.get("u_parts", {}))
    checks["8_sq1"] = bool(c8)
    # (9) SP7's file and row
    checks["9_sp7"] = bool(sp7.get("rule") == "SP7" and sp7.get("value") is not None
                           and all(sp7.get("checks", {}).values()) and len(sp7.get("checks", {})) == 9
                           and sp7.get("s_LD") == s_10
                           and (sp7_row["omega"], sp7_row["quadrature_n"], sp7_row["chunk"]) == SP7_ROW
                           and sp7_row.get("noise_ld") is True and "noise_ld" in sp7.get("u_parts", {}))
    if not (c8 and checks["9_sp7"]):
        return {"value": None, "checks": checks, "notes": notes + ["SQ1's or SP7's file does not pass its check"]}
    value = s_12 + corr
    noise = max(abs(x) for x in row["noise_changes_both"])
    half_asym = 0.5 * abs(row["forms"]["both"]["asymmetry"])
    omega8 = max(abs(x) for k in OMEGA8_ROWS for x in sp4_rows[k]["noise_changes_both"])
    tail = abs(d12) * r / (1 - r) if r < 1 else math.inf
    parts = {"omega_term": max(2 * abs(d12), tail), "order_term_sq1": q["u_parts"]["order_term"], "noise_ld": noise,
             "sp7_rounding": SP7_FACTOR * sp7["u_parts"]["noise_ld"], "omega8_rounding": OMEGA8_FACTOR * omega8,
             "ortho_term": chk["ortho_term"], "half_asymmetry": half_asym}
    # (6) shares
    checks["6_noise_asymmetry"] = bool(noise < TOL_SHARE * abs(value) and half_asym < TOL_SHARE * abs(value))
    out = {"checks": checks, "notes": notes, "u_parts": parts, "s_12": s_12, "s_10": s_10, "s_8": s_8,
           "D10": d10, "D12": d12, "r": r, "geometric_tail": tail, "sq1_correction": corr,
           "sp7_value": sp7["value"], "sp7_u": sp7["u"]}
    if all(checks.values()):
        out["value"] = value
        out["u"] = sum(parts.values())
    else:
        out["value"] = None
    return out


def value(rows_dir=ROWS_DIR, sp7_file=SP7_FILE, sp7_rows=SP7_ROWS, sp4_dir=SP4_ROWS, sq1_file=SQ1_FILE, write=True,
          value_file=VALUE_FILE, output_file=OUTPUT_FILE):
    row = load_json(row_file(rows_dir))
    chk = load_json(checks_file(rows_dir))
    sp7 = load_json(sp7_file)
    sp7_row = load_json(sp6.row_file(*SP7_ROW, d=sp7_rows))
    sp4_rows = {k: load_json(sp4.row_file(*k, d=sp4_dir)) for k in OMEGA8_ROWS + (SP7_ROW,)}
    sq1 = load_json(sq1_file)
    res = apply_rule(row, chk, sp7, sp7_row, sp4_rows, sq1)
    res["rule"] = "SP8"
    lines = ["W5 run 54: S_HR of 2^3P by rule SP8 (helium/w5/sp8_shr_p_omega12.py): SP7's long-double row at "
             "Omega = 12, a second basis step; estimates; no printed number here", ""]
    if "row_present" in res["checks"] or "inputs_present" in res["checks"]:
        lines += res["notes"]
    else:
        lines.append("forms: Omega = 12 (this rule), Omega = 10 (SP7's row), change")
        for f in FORMS:
            a_, b_ = row["forms"][f]["value"], sp7_row["forms"][f]["value"]
            lines.append(f"  {f:<14s} {a_:.12f}  {b_:.12f}  {a_ - b_:+.3e}")
        for f in OTHER_FORMS:
            a_, b_ = float(row[f]), float(sp7_row[f])
            lines.append(f"  {f:<14s} {a_:.12f}  {b_:.12f}  {a_ - b_:+.3e}")
        lines += ["", f"checks of the row: norm - 1 {row['norm_ratio'] - 1:+.1e}, C3 {row['checkC3_rel']:.1e}, C4 "
                  f"{row['checkC4_gPq_rel']:+.1e} {row['checkC4_gPU_rel']:+.1e} {row['checkC4_lap_rel']:+.1e}",
                  "noise changes (both, at 1e-16, the factor in long double): ["
                  + ", ".join(f"{x:+.2e}" for x in row["noise_changes_both"])
                  + f"]; parts {row['sp6_parts']['seconds_parts']} s; second pass {chk.get('seconds')} s",
                  "second pass, a_j = x^T S c_j / s: " + ", ".join(f"{k} {v:+.1e}" for k, v in chk["alphas"].items()),
                  ""]
        lines += res["notes"] + [""]
        lines.append("checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in res["checks"].items()))
        lines.append("")
        if res["value"] is None:
            lines.append("S_HR(2^3P): no value (a check failed; rule SP8 gives no value and is not changed)")
        else:
            lines.append(f"S_HR(2^3P) = {res['value']:.9f}, u = {res['u']:.2e} (rule SP8; estimate)")
            lines.append(f"  = s_12 {res['s_12']:.12f} + SQ1's correction {res['sq1_correction']:+.6e}")
            lines.append("  u parts: " + ", ".join(f"{k} {v_:.2e}" for k, v_ in res["u_parts"].items()))
            d = res["value"] - res["sp7_value"]
            res["minus_sp7"] = d
            lines.append(f"  SP8 - SP7 = {d:+.2e} (u: SP8 {res['u']:.2e}, SP7 {res['sp7_u']:.2e}; sum "
                         f"{res['u'] + res['sp7_u']:.2e})")
    if write:
        pathlib.Path(value_file).write_text(json.dumps(res, indent=1, default=str) + "\n")
        pathlib.Path(output_file).write_text("\n".join(lines) + "\n")
    return res, lines


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=("part", "combine", "checks", "value", "pass10"))
    ap.add_argument("--part", type=int)
    ap.add_argument("--of", type=int, default=K_PARTS)
    ap.add_argument("--outdir", help="rows folder (default sp8_rows/); parts go to its parts/ subfolder")
    a = ap.parse_args()
    omega, n, chunk = ROW
    rows_dir = ROWS_DIR if a.outdir is None else pathlib.Path(a.outdir)
    parts_dir = rows_dir / "parts"
    if a.what == "value":                  # with --outdir, the value files go to that folder too
        files = {} if a.outdir is None else {"value_file": rows_dir / VALUE_FILE.name,
                                             "output_file": rows_dir / OUTPUT_FILE.name}
        print("\n".join(value(rows_dir=rows_dir, **files)[1]))
        return
    if a.what == "pass10":                 # the check of the second pass before the rule (docstring)
        res = run_checks(*SP7_ROW, K_PARTS, parts_dir=sp6.PARTS_DIR)
        res["label"] = ("a check of rule SP8's second pass before the rule was pushed: run_checks on SP6's "
                        "committed parts of (10, 8, 1500); not a row of any rule")
        PASS10_FILE.write_text(json.dumps(res, indent=1) + "\n")
        print(json.dumps({k: res[k] for k in ("N", "ortho_term", "checkD2_exact_dev", "checkD2_exact_scale")}))
        return
    if a.what == "part":
        if a.part is None:
            ap.error("--part is needed")
        out = sp6.part_file(omega, n, chunk, a.part, a.of, parts_dir)
        out.parent.mkdir(parents=True, exist_ok=True)
        res = sp6.run_part(omega, n, chunk, a.part, a.of)
        res["label"] = ("rule SP8's part of its row (sp8_shr_p_omega12.py): sp6_shr_p_ld.run_part unchanged, "
                        "vectors_free_ld over this part's chunks; each long-double vector as [hi, lo] with hi + lo exact")
        out.write_text(json.dumps(res) + "\n")
        print(out, res["seconds"], "s")
        return
    rows_dir.mkdir(parents=True, exist_ok=True)
    if a.what == "checks":
        res = run_checks(omega, n, chunk, a.of, parts_dir)
        checks_file(rows_dir).write_text(json.dumps(res, indent=1) + "\n")
        print(json.dumps({k: res[k] for k in ("N", "ortho_term", "checkD2_exact_dev", "checkD2_exact_scale",
                                              "seconds")}))
        return
    row = sp6.combine(omega, n, chunk, a.of, parts_dir=parts_dir, noise_ld=True)
    row["label"] = ("rule SP8's row (sp8_shr_p_omega12.py): S_HR of 2^3P in run 47's forms at Omega = 12, "
                    "basis-function sums in long double (SP6's code), from " + str(a.of) + " parts; the noise "
                    "factor formed in long double (SP7's)")
    row_file(rows_dir).write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps({k: row[k] for k in ("omega", "quadrature_n", "N", "norm_ratio", "checkC3_rel", "seconds")}))


if __name__ == "__main__":
    main()
