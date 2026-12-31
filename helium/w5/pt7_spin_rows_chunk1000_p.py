#!/usr/bin/env python3
"""Task W5, run 71: rule PT7, the 3P^o (Q_B) and 1P^o (Q_C) spin rows of PYP21 Table 3 for helium 2^3P by rule
PT1's transformed sum at Omega = 12 with quadrature order 10, formed anew in four parts with chunks of 1000 points,
with PT1's check D replaced by a form that is linear in the quadrature's errors (every number from it is an
**estimate**).

    OMP_NUM_THREADS=1 python helium/w5/pt7_spin_rows_chunk1000_p.py part --index K   # part K of 4, K = 0..3
    OMP_NUM_THREADS=2 python helium/w5/pt7_spin_rows_chunk1000_p.py merge             # the production row
    python helium/w5/pt7_spin_rows_chunk1000_p.py value                               # rule PT7, applied once

Why. Rules PT2 and PT4 gave no value at Omega = 12 because PT1's check D failed there: with u a random basis
combination B y, the transformed sum T_y must equal the plain sum, and it did so only to 3.0e-3 and 2.9e-3 of the
forms' scale (limit 1e-3). Rules PT5 and PT6 (run 70, NOTES 79d) took PT4's failure apart from PT4's committed sums:
the whole gap is the part of T_y quadratic in the error of check D's own vector s_gy, passed twice through the nearly
singular resolvent; a random relative error of 2 to 5e-15 per component of s_gy reproduces it; the rows in use respond
to errors of that kind 1,800 to 6,400 times more weakly, and about linearly. So check D, as built, is ill-conditioned
at Omega = 12, and its failure is not evidence of an error in the rows. NOTES 79h asked for a rule with a
better-conditioned check D on a new row (PT4's rows and gaps are known, so they cannot be re-used for a value).

The replacement, check D' (written for this rule). The identity behind PT1's transformed sum holds for any u, also
with u on one side only: for one family, with g = (H - E) u,

    <f_c|G|f_d> = <f_c - g|G|f_d> - <P u|f_d>,

which is PT1's identity with u_c = u and u_d = 0. With u = B y, as in check D, the cross form
T_x[c][d] = F(s_a,c - s_gy, s_a,d) - (2/(3 s_ref)) <P u|a_d> must equal the plain form F(s_a,c, s_a,d) (F is PT1's
smooth form, (2/9)/s_ref x^T (E S - H)^-1 x', with the state removed for 3P^o; <P u|a_d> is the quadrature scalar
ay_d, less pa_d py/(3 s_ref) for 3P^o). It is linear in s_gy's error, as the rows are in theirs, so it does not pass
that error twice through the resolvent. It tests the same code path as check D's quadratic form except the term
<g|P u> (gyy), which PT1's check D tested at Omega = 6, 8 and 10 (PT1's rows) and at (10, 10) (PT3's row), where it
passed; that code does not depend on Omega. Check D's first part (s_gy against 3 (H - E S) y from the exact
matrices, componentwise, to 1e-4 of its largest component) is kept unchanged. The quadratic form is kept as
information, with a reading fixed below.

Why chunks of 1000 points. With PT1's chunk (1500) and the split tool, the row would be PT4's bit for bit (PT5's
check 3), so it would hold nothing new, and its check D gap would be PT4's. With chunks of 1000 points the quadrature
points and weights are the same, but every sum over points is added in another order (within a chunk's contractions
and across chunks), so the row differs from PT4's by rounding only. That also tests run 70's reading directly: if
check D's quadratic gap is mainly the rounding of how the sums are added, it changes with the chunk size; if it is
fixed by the values at the points (their own rounding, or quadrature error in the ill-conditioned directions), it
does not (NOTES 79d's last item: PT5 could not tell these apart).

Time. PT4's parts took 1,437 to 1,444 s each (four at once, one thread each, AMD EPYC 9V74), 240 to 260 s of it the
state; its merge took 709 s on two threads. Chunks of 1000 points make 4,260 chunks (PT4: 2,840); the per-chunk
overhead is small against the per-point work, so each part should take about 20 to 30 minutes.

What is computed. Exactly rule PT1's row code (pt_transformed_p.quadrature_sums and pt_transformed_p.row with PT1's
settings: quadrature ea_prime.log_rule, double precision, noise size 1e-13 with seed 20261231, check D's y from seed
20261230, check B on), unchanged, except (i) the chunk, 1000 in place of 1500, and (ii) the assembly, which is
pt_transformed_p.assemble_variant copied here as assemble_variant_x with the cross form's numbers added (every other
number it returns is the original's; tests/test_w5_pt7.py checks that bit for bit). The parts use pt_split_p's
part_points (with the chunk as a parameter, as that function allows), rule_replaced, encode and merge_sums, unchanged;
form_part and form_merged_row below are pt_split_p.run_part and merged_row with the chunk taken as a parameter (the
split tool fixes PT1's 1500) and the extended assembly in the merge.

RULE PT7 (written and pushed before any of its parts; PREREGISTRATION.md section 2; PT4's form):
  - Production row, fixed now; nothing else counts: (Omega, order) = (12, 10), chunk 1000, formed from exactly the
    four parts k = 0, 1, 2, 3 of 4 (the chunks c of 1000 points with c mod 4 = k; one process and one thread each;
    they may run at once), each run once, then merged once (one process, two threads). Each part and the merged row
    are committed as produced, with the host, the thread count, the peak memory and the time. The parts may run in
    different runs and on different hosts. PT1's committed rows (8, 8) and (10, 8) and PT3's committed row (10, 10)
    are read through their rules' loaders, not rerun. PT2's row (12, 8) enters no value, u or check (NOTES 76g); PT4's
    row (12, 10) enters no value, u or check; both are information only.
  - Value and u of each row and variant: exactly PT4's (pt4_spin_rows_omega12_n10_p.variant_value, unchanged, on this
    rule's row): the transformed row at (12, 10); u added linearly from the basis term (the largest of twice |D12|,
    D12 = V(12, 10) - V(10, 10) with PT3's row, the geometric tail with D10 = V(10, 8) - V(8, 8) from PT1's rows, and,
    when D10 and D12 have the same sign, PT2's power tail; no value if no p > 0 fits), the quadrature term (the larger
    of PT1's and twice |q10|), the noise term at (12, 10) and half the |asymmetry| at (12, 10). The value of each row
    is the variant with the smaller u (for 1P^o, 'nuclear', as in PT1 and PT4).
  - Checks; if any of (1) to (6) fails, the rule gives no value for either row; if (7) or (8) fails for a variant,
    that variant has no value; if (9) fails, the row has no value:
    (1) to (4): PT1's checks (1) to (4) (pt1_spin_rows_p.global_checks, unchanged) on the production row: the norm to
        1e-6; check A to 1e-12; check B to 1e-10; check C to 1e-4 (PT1's limit for order 10);
    (5') in place of PT1's check D:
        (a) PT1's check D, first part, unchanged: max |s_gy - 3 (H - E S) y| / max |3 (H - E S) y| <= 1e-4, for both
            families and variants;
        (b) the cross form: for both families and variants, max over c, d of |T_x[c][d] - T_plain[c][d]| divided by
            max over c, d of (|T_x[c][d]| + |the correction (2/(3 s_ref)) <P u|a_d>|) is at most 1e-3, PT1's limit
            for check D;
    (6) PT4's check (6) (pt4_spin_rows_omega12_n10_p.input_checks, unchanged) for (6a) PT1's file, (6b) PT1's
        committed rows, (6c) PT3's file and row and (6e) the plain sum's continuation; and in place of PT4's (6d):
        (6d') the production row has PT1's noise size and check B setting, chunk 1000, the state 2^3P, Omega = 12,
        order 10 and more basis functions than PT3's row; it records a merge of 4 parts; the committed parts are
        exactly parts 0 to 3 of 4 of this rule, each with one thread, Omega = 12, order 10, chunk 1000 and the row's
        N and energy string; their chunks cover the rule's 4,260 chunks (4,259,960 points) once each; and the row's
        record of the parts' times, hosts, threads and peak memory is the committed parts';
    (7), (8), (9): PT4's, unchanged (Cauchy-Schwarz and negative forms, rho < 1; |D12| < |D12_plain|, the noise term
        and half the asymmetry each at most 1 % of |value|; for 3P^o, the two variants agree within the sum of their
        u when both have a value).
    A rule that gives no value is not changed afterwards.
  - Reading RQ (where check D's quadratic gap comes from), formed only if PT4's committed row (12, 10) is rule PT4's
    with chunk 1500 and the production row's N and energy string (otherwise RQ is not formed; this does not affect
    the value): for each family, r = g7 / g4, the quadratic gap's relative size (PT1's checkD_T_rel, variant 'full')
    in this row over PT4's. "summation order" if |r - 1| >= 0.1; "fixed by the points" if |r - 1| <= 0.01; "not
    decided" otherwise.
  - As information (no part of any value, u or check): the rows' changes from PT4's (transformed, plain and noise
    rows, both variants; relative), check D's s_g part beside PT4's, the cross form's numbers, D10, D12, rho and the
    power exponent beside PT1's, and the change of value and u from PT1's.
  - Use: PT7 changes no total or table itself. If it gives a value for a row, a later rule, pushed before its values,
    may put PT7's value and u in place of PT1's for that row in the 2^3P assembly (S_spin: the 3P^o (Q_B) and 1P^o
    (Q_C) rows, each counted once, as rule S11 put PT1's there), and the per-term table may then list PT7's rows.
    If PT7 gives no value for a row, PT1's stays the one in use.
  - Forecast, written now and not part of the rule: each part in 20 to 35 minutes (the fast test set runs beside
    the parts) and under 2.5 GB; the merge in 8 to 15 minutes and under 3 GB; the rows within 1e-8 of PT4's, relative
    (rounding only; PT5's rows moved by 5e-10 at a relative error of 1e-16 per component): 'full' 3P^o near
    -0.015992641, 1P^o near -0.057030349; checks (1) to (4), (6) to (9) pass as PT4's did; (5'a) near PT4's 5.2e-8;
    (5'b) between 1e-9 and 1e-5 for both families, so it passes; so a value for both rows: 3P^o 'full' with u near
    6.3e-5 (PT1's: 1.29e-4), 1P^o 'nuclear' with u near 3.3e-7; RQ "summation order" for both families (PT5's four
    draws of the same error size spread over a factor of about 20).

Not blind. Known when this rule was written: PT1's rows, value, u and output; PT2's row and output at (12, 8); PT3's
row and output at (10, 10); PT4's parts, row, checks and output at (12, 10), including its rows and its candidate
values and u, which this rule's rows will be near, since they differ only by rounding; PT5's and PT6's readings of
PT4's check D, from which check D' was designed; PS1's plain rows; the printed rows (3P^o -0.008025, 1P^o -0.028515),
M3's reading, and that PT1's rows agree with twice the printed values in the per-term table (table_w5.py). Not known:
the cross form's gap in any row (it was never computed; this rule's code is the first to compute it), and any sum of
the rule at (12, 10) with chunks of 1000 points (none had been formed before this rule was pushed). What PT7 tests is
check D' at Omega = 12, whether check D's quadratic gap depends on the summation order, and with them whether rows
at Omega = 12 can be used.
"""

import argparse
import contextlib
import json
import math
import os
import pathlib
import resource
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ps3_fo_rows_p as ps3  # noqa: E402  (rule PS3: the host record, unchanged)
import pt1_spin_rows_p as pt1  # noqa: E402  (rule PT1: its settings, loader and checks (1) to (4), unchanged)
import pt2_spin_rows_omega12_p as pt2  # noqa: E402  (rule PT2: its row as information)
import pt3_quadrature_omega10_p as pt3  # noqa: E402  (rule PT3: its loader and its row (10, 10))
import pt4_spin_rows_omega12_n10_p as pt4  # noqa: E402  (rule PT4: its value, u, checks (6) to (9), unchanged)
import pt_split_p as split  # noqa: E402  (the split tool of run 68, unchanged)
import pt_transformed_p as pt  # noqa: E402  (PT1's row code, unchanged)

VALUE_ROW = (12, 10)
CHUNK = 1000
K_PARTS = 4
N_POINTS = pt4.N_POINTS  # 4,259,960
N_CHUNKS = -(-N_POINTS // CHUNK)  # 4,260
LABELS = pt1.LABELS  # ("3Po", "1Po")
VARIANTS = pt4.VARIANTS  # ("nuclear", "full")
LIMIT_SG = 1e-4  # PT1's check D, first part
LIMIT_X = 1e-3  # PT1's check D limit, here on the cross form
ROWS_DIR = HERE / "pt7_rows"
PARTS_DIR = ROWS_DIR / "parts"
VALUE_FILE = HERE / "pt7_value.json"
OUTPUT_FILE = HERE / "pt7_value_output.txt"


def assemble_variant_x(st, S, H, acc, u_units, prec=512, noise_eps=1e-13, seed=20261231):
    """pt_transformed_p.assemble_variant, copied unchanged, with the cross form of check D' added (the lines marked
    'D''). Every other number is the original's."""
    np_, sh, ps, singlet_p = np, pt.sh, pt.ps, pt.singlet_p
    FAMILIES, UNITS, to_float = pt.FAMILIES, pt.UNITS, pt.to_float
    acc = dict(acc)
    for fam in FAMILIES:
        for c in UNITS:
            if c in u_units:
                continue
            acc[(fam, "s_g", c)] = np_.zeros_like(acc[(fam, "s_g", c)])
            acc[(fam, "s_g_kin", c)] = np_.zeros_like(acc[(fam, "s_g_kin", c)])
            acc[(fam, "psi_u", c)] = 0.0
            for d in UNITS:
                acc[(fam, "au", d, c)] = 0.0
                acc[(fam, "guu", d, c)] = 0.0
                acc[(fam, "guu", c, d)] = 0.0
    s_ref = float(st.s.mid())
    x = np_.array([float(v.mid()) for v in st.x])
    E = st.energy
    out = {}
    Ss, Ts, Vs, Ws = singlet_p.build_components_p_sigma(st.basis, 1)
    mats = {"B": (S, H), "C": (Ss, Ts - 2 * Vs + Ws)}
    for fam, (_, _, label, f) in FAMILIES.items():
        Sm, Hm = mats[fam]
        sa = [acc[(fam, "s_a", c)] for c in UNITS]
        sg = [acc[(fam, "s_g", c)] for c in UNITS]
        sy = acc[(fam, "s_gy")]
        y = acc["y"]
        exact_gy = 3 * (to_float(Hm) @ y - float(E.mid()) * (to_float(Sm) @ y))
        dev_gy = float(np_.max(np_.abs(sy - exact_gy)) / np_.max(np_.abs(exact_gy)))
        cols = [sa[i] - sg[i] for i in range(2)] + sa + [sa[i] - sy for i in range(2)]
        rng = np_.random.default_rng(seed)
        cols += [(sa[i] - sg[i]) * (1 + noise_eps * rng.standard_normal(sa[i].size)) for i in range(2)]
        reduced = fam == "B"
        if reduced:
            G, means, ortho = sh.gram(S, H, st.x, E, [c / 3 for c in cols], prec=prec)
            Gs = [[2.0 * G[i][j] for j in range(len(cols))] for i in range(len(cols))]
        else:
            G = ps.plain_form(Sm, Hm, E, cols, prec=prec)
            Gs = [[(2.0 / 9.0) / s_ref * G[i][j] for j in range(len(cols))] for i in range(len(cols))]
            means, ortho = None, None
        norm_full = 3 * s_ref
        corr = [[0.0, 0.0], [0.0, 0.0]]
        corr_y = [[0.0, 0.0], [0.0, 0.0]]
        psi_g = {}
        for i, c in enumerate(UNITS):
            psi_g[c] = float(x @ acc[(fam, "s_g", c)])
        psi_gy = float(x @ sy)
        for i, c in enumerate(UNITS):
            for j, d in enumerate(UNITS):
                au_cd = acc.get((fam, "au", c, d), 0.0)
                au_dc = acc.get((fam, "au", d, c), 0.0)
                guu = acc.get((fam, "guu", c, d), 0.0)
                pa_c, pa_d = acc[(fam, "psi_a", c)], acc[(fam, "psi_a", d)]
                pu_c, pu_d = acc[(fam, "psi_u", c)], acc[(fam, "psi_u", d)]
                if reduced:
                    au_cd -= pa_c * pu_d / norm_full
                    au_dc -= pa_d * pu_c / norm_full
                    guu -= 0.5 * (psi_g[c] * pu_d + psi_g[d] * pu_c) / norm_full
                corr[i][j] = (2.0 / (3.0 * s_ref)) * (-au_cd - au_dc + guu)
                ay_c, ay_d = acc[(fam, "ay", c)], acc[(fam, "ay", d)]
                gyy = acc[(fam, "gyy")]
                py = acc[(fam, "psi_y")]
                if reduced:
                    ay_c -= pa_c * py / norm_full
                    ay_d -= pa_d * py / norm_full
                    gyy -= psi_gy * py / norm_full
                corr_y[i][j] = (2.0 / (3.0 * s_ref)) * (-ay_c - ay_d + gyy)
        T = [[Gs[i][j] + corr[i][j] for j in range(2)] for i in range(2)]
        T_plain = [[Gs[2 + i][2 + j] for j in range(2)] for i in range(2)]
        T_y = [[Gs[4 + i][4 + j] + corr_y[i][j] for j in range(2)] for i in range(2)]
        T_noise = [[Gs[6 + i][6 + j] + corr[i][j] for j in range(2)] for i in range(2)]
        dev_y = max(abs(T_y[i][j] - T_plain[i][j]) for i in range(2) for j in range(2))
        scale_y = max(abs(T_y[i][j]) + abs(corr_y[i][j]) for i in range(2) for j in range(2))
        # D': the cross form, u = B y on the left only: T_x[c][d] = F(s_a,c - s_gy, s_a,d) - (2/(3 s_ref)) <P u|a_d>
        corr_x = []
        for d in UNITS:
            ay_d = acc[(fam, "ay", d)]
            if reduced:
                ay_d -= acc[(fam, "psi_a", d)] * acc[(fam, "psi_y")] / norm_full
            corr_x.append(-(2.0 / (3.0 * s_ref)) * ay_d)
        T_x = [[Gs[4 + i][2 + j] + corr_x[j] for j in range(2)] for i in range(2)]
        dev_x = max(abs(T_x[i][j] - T_plain[i][j]) for i in range(2) for j in range(2))
        scale_x = max(abs(T_x[i][j]) + abs(corr_x[j]) for i in range(2) for j in range(2))
        dev_kin = max(float(np_.max(np_.abs(acc[(fam, "s_g", c)] - acc[(fam, "s_g_kin", c)])))
                      for c in UNITS if np_.any(acc[(fam, "s_g", c)]))
        scale_kin = max(float(np_.max(np_.abs(acc[(fam, "s_g", c)]))) for c in UNITS if np_.any(acc[(fam, "s_g", c)]))
        dev_kin = dev_kin / scale_kin
        dev_gy_kin = float(np_.max(np_.abs(acc[(fam, "s_gy")] - acc[(fam, "s_gy_kin")])) / np_.max(np_.abs(exact_gy)))
        if np_.any(acc[(fam, "s_a_ps", "N")]):
            dev_proj = max(float(np_.max(np_.abs(acc[(fam, "s_a", c)] - acc[(fam, "s_a_ps", c)]))) for c in UNITS)
            scale_proj = max(float(np_.max(np_.abs(acc[(fam, "s_a_ps", c)]))) for c in UNITS)
        else:
            dev_proj, scale_proj = None, None
        out[label] = {"T": T, "T_plain": T_plain, "T_noise": T_noise, "T_smooth": [r[:2] for r in Gs[:2]],
                      "corrections": corr,
                      "psi_g_over_norm": ({c: psi_g[c] / norm_full for c in UNITS} if reduced else None),
                      "checkB_dev": dev_proj, "checkB_scale": scale_proj,
                      "checkC_rel": dev_kin,
                      "checkD_sg_dev": dev_gy, "checkD_sg_kin_dev": dev_gy_kin,
                      "checkD_T_rel": dev_y / scale_y,
                      "first_order": means[:2] if means else None, "ortho": ortho,
                      "checkDx_T_rel": dev_x / scale_x, "checkDx_dev": dev_x, "checkDx_scale": scale_x,  # D'
                      "checkD_T_dev": dev_y, "checkD_T_scale": scale_y, "T_x": T_x, "corrections_x": corr_x}  # D'
    rows = {}
    q = ps.operator_coefficients()
    for fam, (_, _, label, f) in FAMILIES.items():
        def form(T, left, right):
            return sum(q[left][c] * q[right][d] * T[c][d] for c in range(2) for d in range(2))
        qp, qq = f"Q'_{fam}", f"Q_{fam}"
        o = out[label]
        rows[label] = {
            "row": f / math.pi * 0.5 * (form(o["T"], qp, qq) + form(o["T"], qq, qp)),
            "row_plain": f / math.pi * 0.5 * (form(o["T_plain"], qp, qq) + form(o["T_plain"], qq, qp)),
            "row_noise": f / math.pi * 0.5 * (form(o["T_noise"], qp, qq) + form(o["T_noise"], qq, qp)),
            "asymmetry": f / math.pi * (form(o["T"], qp, qq) - form(o["T"], qq, qp)),
            "QQ": form(o["T"], qq, qq), "QpQp": form(o["T"], qp, qp), "QpQ": form(o["T"], qp, qq),
            "QQ_plain": form(o["T_plain"], qq, qq), "QpQp_plain": form(o["T_plain"], qp, qp)}
    return out, rows


ADDED_KEYS = ("checkDx_T_rel", "checkDx_dev", "checkDx_scale", "checkD_T_dev", "checkD_T_scale", "T_x",
              "corrections_x")


@contextlib.contextmanager
def extended_assembly():
    """pt_transformed_p.assemble (and so row) uses assemble_variant_x inside the block."""
    original = pt.assemble_variant
    pt.assemble_variant = assemble_variant_x
    try:
        yield
    finally:
        pt.assemble_variant = original


def form_part(omega, n, parts, index, chunk, prec=512, log=print):
    """pt_split_p.run_part with the chunk as a parameter: the state (PT1's sp1.solve_p) and PT1's quadrature_sums,
    unchanged, on the whole chunks of `chunk` points c with c mod parts = index."""
    t0 = time.time()
    host = ps3.host_record()
    st, _, _ = pt.sp1.solve_p(omega, prec=prec)
    points, mine = split.part_points(n, parts, index, chunk=chunk)
    with split.rule_replaced(points, n):
        acc = pt.quadrature_sums(st, n=n, chunk=chunk, check_b=True, log=log)
    return {"tool": "pt_split_p", "omega": omega, "quadrature_n": n, "chunk": chunk, "parts": parts,
            "index": index, "chunks": mine, "points": int(points[0].size), "N": len(st.basis),
            "E": st.energy.str(22, radius=False), "sums": split.encode(acc), "seconds": round(time.time() - t0),
            "host": host, "threads": os.environ.get("OMP_NUM_THREADS"),
            "peak_rss_kB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def form_merged_row(part_records, prec=512, log=print):
    """pt_split_p.merged_row with the parts' chunk and the extended assembly: PT1's row() on the parts' summed sums."""
    acc = split.merge_sums(part_records)
    p0 = part_records[0]
    omega, n, chunk = p0["omega"], p0["quadrature_n"], p0["chunk"]
    original = pt.quadrature_sums

    def merged(st, n=8, chunk=1500, check_b=True, log=print):
        if n != p0["quadrature_n"] or chunk != p0["chunk"] or check_b is not True or len(st.basis) != p0["N"]:
            raise RuntimeError("the merged sums are for another row")
        return dict(acc)

    pt.quadrature_sums = merged
    try:
        t0 = time.time()
        with extended_assembly():
            data = pt.row(omega, n=n, chunk=chunk, prec=prec, noise_eps=pt1.NOISE_EPS, check_b=True, log=log)
    finally:
        pt.quadrature_sums = original
    if data["E"] != p0["E"]:
        raise RuntimeError("the merge's state is not the parts' state")
    by_index = sorted(part_records, key=lambda p: p["index"])
    data["split"] = {"parts": p0["parts"], "part_seconds": [p["seconds"] for p in by_index],
                     "part_hosts": [p["host"] for p in by_index],
                     "part_threads": [p["threads"] for p in by_index],
                     "part_peak_rss_kB": [p["peak_rss_kB"] for p in by_index],
                     "merge_seconds": round(time.time() - t0)}
    return data


def row_file(directory=ROWS_DIR):
    return pathlib.Path(directory) / f"pt7_O{VALUE_ROW[0]}_n{VALUE_ROW[1]}_c{CHUNK}.json"


def part_file(index, directory=PARTS_DIR):
    return pathlib.Path(directory) / f"pt7_O{VALUE_ROW[0]}_n{VALUE_ROW[1]}_c{CHUNK}_part{index}of{K_PARTS}.json"


def run_part(index, directory=PARTS_DIR, log=print):
    """Part `index` of rule PT7's row, with one thread."""
    if not (isinstance(index, int) and 0 <= index < K_PARTS):
        raise SystemExit(f"part {index} is not a part 0 to {K_PARTS - 1} of rule PT7")
    if os.environ.get("OMP_NUM_THREADS") != "1":
        raise SystemExit("rule PT7's parts run with OMP_NUM_THREADS=1")
    f = part_file(index, directory)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PT7's parts are never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    data = form_part(VALUE_ROW[0], VALUE_ROW[1], K_PARTS, index, CHUNK, log=log)
    data["rule"] = "PT7"
    f.write_text(json.dumps(data, indent=1, default=float) + "\n")
    return f


def load_parts(directory=PARTS_DIR):
    parts = []
    for k in range(K_PARTS):
        f = part_file(k, directory)
        if not f.exists():
            raise SystemExit(f"missing part {f.name}: rule PT7's row cannot be formed")
        d = json.loads(f.read_text())
        if d.get("rule") != "PT7" or d.get("index") != k or d.get("parts") != K_PARTS or d.get("chunk") != CHUNK:
            raise SystemExit(f"{f.name} is not part {k} of {K_PARTS} of rule PT7")
        parts.append(d)
    return parts


def run_merge(rows_dir=ROWS_DIR, parts_dir=PARTS_DIR, log=print):
    """The production row from the four parts, with two threads."""
    if os.environ.get("OMP_NUM_THREADS") != "2":
        raise SystemExit("rule PT7's merge runs with OMP_NUM_THREADS=2")
    f = row_file(rows_dir)
    if f.exists():
        raise SystemExit(f"{f} exists: rule PT7's row is never re-formed")
    parts = load_parts(parts_dir)
    host = ps3.host_record()
    data = form_merged_row(parts, log=log)
    data["rule"] = "PT7"
    data["host"] = host
    data["threads"] = os.environ.get("OMP_NUM_THREADS")
    data["peak_rss_kB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    f.write_text(json.dumps(data, indent=1, default=float) + "\n")
    return f


def load_rows(directory=ROWS_DIR):
    f = row_file(directory)
    if not f.exists():
        raise SystemExit(f"missing production row {f.name}: rule PT7 gives no value")
    d = json.loads(f.read_text())
    if (d["omega"], d["quadrature_n"]) != VALUE_ROW or d.get("rule") != "PT7" or d.get("chunk") != CHUNK:
        raise SystemExit(f"{f.name} is not the production row {VALUE_ROW} of rule PT7")
    return {VALUE_ROW: d}


def load_inputs():
    """PT1's value file and rows, PT3's reading and row, PT2's row and PT4's row (information only)."""
    pt1_value, pt1_rows, pt3_reading, pt3_rows, pt2_rows = pt4.load_inputs()
    pt4_row = json.loads(pt4.row_file().read_text())
    return pt1_value, pt1_rows, pt3_reading, pt3_rows, pt2_rows, pt4_row


def split_check(new, parts):
    """Check (6d')'s part on the parts: (passed, detail)."""
    sp = new.get("split") or {}
    ok = sp.get("parts") == K_PARTS and len(parts) == K_PARTS
    ok = ok and sorted(p.get("index") for p in parts) == list(range(K_PARTS))
    for p in parts:
        ok = ok and (p.get("rule") == "PT7" and p.get("tool") == "pt_split_p" and p.get("parts") == K_PARTS
                     and p.get("threads") == "1" and p.get("omega") == VALUE_ROW[0]
                     and p.get("quadrature_n") == VALUE_ROW[1] and p.get("chunk") == CHUNK
                     and p.get("N") == new["N"] and p.get("E") == new["E"])
    chunks = sorted(c for p in parts for c in p.get("chunks", []))
    points = sum(p.get("points", 0) for p in parts)
    ok = ok and chunks == list(range(N_CHUNKS)) and points == N_POINTS
    by_index = sorted(parts, key=lambda p: p.get("index"))
    ok = ok and (sp.get("part_seconds") == [p.get("seconds") for p in by_index]
                 and sp.get("part_hosts") == [p.get("host") for p in by_index]
                 and sp.get("part_threads") == [p.get("threads") for p in by_index]
                 and sp.get("part_peak_rss_kB") == [p.get("peak_rss_kB") for p in by_index])
    detail = (f"{len(parts)} parts, threads {[p.get('threads') for p in by_index]}, {len(chunks)} chunks, {points} "
              f"points; the row's record of the parts is theirs: {sp.get('part_seconds')} s")
    return bool(ok), detail


def settings_check(new, parts, pt3_rows):
    """Check (6d'): (passed, detail)."""
    q = pt3_rows[pt4.PT3_ROW]
    ok_d = (new["chunk"] == CHUNK and new["noise_eps"] == pt1.NOISE_EPS and new["check_b"] is True
            and new["state"] == "2^3P" and new["omega"] == VALUE_ROW[0] and new["quadrature_n"] == VALUE_ROW[1]
            and new["N"] > q["N"])
    ok_s, det_s = split_check(new, parts)
    return bool(ok_d and ok_s), (f"chunk {new['chunk']}, noise {new['noise_eps']}, check B {new['check_b']}, N "
                                 f"{new['N']} (PT3's (10, 10): {q['N']}); {det_s}")


def check_d_prime(new):
    """Check (5'): name -> (passed, detail)."""
    f = new["forms"]
    sg = max(f[v][lab]["checkD_sg_dev"] for v in f for lab in LABELS)
    xx = max(f[v][lab]["checkDx_T_rel"] for v in f for lab in LABELS)
    return {"(5'a) check D, s_g": (sg <= LIMIT_SG, f"max relative difference {sg:.2e} (limit {LIMIT_SG:.0e})"),
            "(5'b) check D, cross form": (xx <= LIMIT_X, f"max relative gap {xx:.2e} (limit {LIMIT_X:.0e})")}


def reading_rq(new, pt4_row):
    """Reading RQ and its numbers; None if PT4's row is not the comparison the rule names."""
    ok = (pt4_row.get("rule") == "PT4" and pt4_row.get("chunk") == pt1.CHUNK and pt4_row.get("N") == new["N"]
          and pt4_row.get("E") == new["E"] and (pt4_row["omega"], pt4_row["quadrature_n"]) == VALUE_ROW)
    if not ok:
        return None
    out = {}
    for lab in LABELS:
        g7 = new["forms"]["full"][lab]["checkD_T_rel"]
        g4 = pt4_row["forms"]["full"][lab]["checkD_T_rel"]
        r = g7 / g4
        if abs(r - 1) >= 0.1:
            verdict = "summation order"
        elif abs(r - 1) <= 0.01:
            verdict = "fixed by the points"
        else:
            verdict = "not decided"
        out[lab] = {"g7": g7, "g4": g4, "ratio": r, "reading": verdict,
                    "sg7": new["forms"]["full"][lab]["checkD_sg_dev"],
                    "sg4": pt4_row["forms"]["full"][lab]["checkD_sg_dev"]}
    return out


def row_changes(new, pt4_row):
    """The rows' relative changes from PT4's (information)."""
    out = {}
    for var in VARIANTS:
        for lab in LABELS:
            a, b = new["rows"][var][lab], pt4_row["rows"][var][lab]
            out[f"{var} {lab}"] = {k: (a[k] - b[k]) / abs(b[k]) for k in ("row", "row_plain", "row_noise")}
    return out


def apply_rule(rows, parts, pt1_value, pt1_rows, pt3_reading, pt3_rows, pt2_rows, pt4_row):
    """Rule PT7 on its row and parts and on PT1's, PT3's and PT4's committed files. Returns (result, text)."""
    new = rows[VALUE_ROW]
    g = pt1.global_checks({VALUE_ROW: new})
    checks = {k: g[k] for k in ("(1) norm", "(2) check A", "(3) check B", "(4) check C")}
    checks.update(check_d_prime(new))
    inp = pt4.input_checks(new, parts, pt1_value, pt1_rows, pt3_reading, pt3_rows)
    for k in ("(6a) PT1's file", "(6b) PT1's committed rows", "(6c) PT3's file and row"):
        checks[k] = inp[k]
    checks["(6d') settings and parts"] = settings_check(new, parts, pt3_rows)
    checks["(6e) the plain sum continues"] = inp["(6e) the plain sum continues"]
    ok_all = all(p for p, _ in checks.values())
    values = {}
    for lab in LABELS:
        var = {name: pt4.variant_value(new, pt1_rows, pt1_value, pt3_rows, name, lab, pt2_rows) for name in VARIANTS}
        if lab == "1Po":
            chosen, c9 = "nuclear", True
        else:
            have = [n for n in var if var[n]["value"] is not None]
            chosen = min(have, key=lambda n: var[n]["u"]) if have else None
            c9 = True
            if len(have) == 2:
                c9 = abs(var["nuclear"]["value"] - var["full"]["value"]) <= var["nuclear"]["u"] + var["full"]["u"]
        ok = ok_all and chosen is not None and var[chosen]["value"] is not None and c9
        old = pt1_value["rows"][lab]
        values[lab] = {"value": var[chosen]["value"] if ok else None, "u": var[chosen]["u"] if ok else None,
                       "variant": chosen, "check9": bool(c9), "variants": var,
                       "pt1_value": {"value": old["value"], "u": old["u"], "variant": old["variant"]},
                       "change_from_pt1": ({"value": var[chosen]["value"] - old["value"],
                                            "u": var[chosen]["u"] - old["u"]} if ok else None)}
    rq = reading_rq(new, pt4_row)
    changes = row_changes(new, pt4_row)
    cross = {lab: {v: {k: new["forms"][v][lab][k] for k in ("checkDx_T_rel", "checkDx_dev", "checkDx_scale",
                                                           "checkD_T_rel", "checkD_T_dev", "checkD_T_scale")}
                   for v in VARIANTS} for lab in LABELS}
    sp = new.get("split", {})
    lines = ["Rule PT7 (W5 run 71): the 3P^o (Q_B) and 1P^o (Q_C) spin rows of 2^3P by PT1's transformed sum at "
             "Omega = 12, quadrature order 10, chunks of 1000 points, in four parts, with check D' (estimates)", ""]
    lines.append(f"Production row (12, 10), chunk {new['chunk']}: N {new['N']}, merged from {sp.get('parts')} parts "
                 f"of {sp.get('part_seconds')} s (threads {sp.get('part_threads')}, peak "
                 f"{[round(k / 1e6, 2) for k in sp.get('part_peak_rss_kB', [])]} GB); merge {new['seconds']} s "
                 f"(matrices {new['seconds_matrices']} s), threads {new.get('threads')}, peak "
                 f"{new.get('peak_rss_kB', 0) / 1e6:.2f} GB")
    lines.append("Checks:")
    for name, (p, detail) in checks.items():
        lines.append(f"  {name}: {'pass' if p else 'FAIL'} ({detail})")
    lines.append("")
    for lab in LABELS:
        x = values[lab]
        for name, y in x["variants"].items():
            if lab == "1Po" and name == "full":
                continue
            lines.append(f"{lab}, variant '{name}': rows (Omega, order) -> transformed | plain "
                         f"((8,8), (10,8): PT1's; (10,10): PT3's; (12,10): this rule's)")
            for kk in y["rows"]:
                lines.append(f"    ({kk}): {y['rows'][kk]:.12f} | {y['rows_plain'][kk]:.12f}")
            pt_ = "none" if y["power_tail"] is None else f"{y['power_tail']:.2e} (p = {y['p']:.2f})"
            o = y["information"]["pt1"]
            opt = "none" if o["power_tail"] is None else f"{o['power_tail']:.2e} (p = {o['p']:.2f})"
            lines.append(f"  D10 = {y['D10']:.3e} (order 8), D12 = {y['D12']:.3e} (order 10; plain "
                         f"{y['D12_plain']:.3e}), rho = {y['rho']:.3f}, power tail {pt_}; checks (7) "
                         f"{'pass' if y['check7'] else 'FAIL'}, (8) {'pass' if y['check8'] else 'FAIL'}")
            lines.append(f"  (PT1, through Omega = 6, 8, 10: rho = {o['rho']:.3f}, power tail {opt}; candidate "
                         f"{o['candidate_value']:.12f}, u {o['candidate_u']:.2e})")
            parts_u = ", ".join(f"{k} {'none' if v is None else f'{v:.2e}'}" for k, v in y["u_parts"].items())
            cu = "none" if y["candidate_u"] is None else f"{y['candidate_u']:.2e}"
            lines.append(f"  candidate {y['candidate_value']:.12f}, u {cu} ({parts_u}; 2|D12| {y['twice_step']:.2e}; "
                         f"quadrature: PT1's {y['quadrature_pt1']:.2e}, 2|q10| {y['twice_q10']:.2e})")
        verdict = "no value" if x["value"] is None else f"value {x['value']:.12f}, u {x['u']:.2e}"
        lines.append(f"  => {lab}: variant '{x['variant']}', check (9) {'pass' if x['check9'] else 'FAIL'}: {verdict}"
                     f"; PT1's: {x['pt1_value']['value']:.12f}, u {x['pt1_value']['u']:.2e}")
        lines.append("")
    lines.append("Check D' (b), the cross form, and check D's quadratic form (information), relative gap; dev; scale:")
    for lab in LABELS:
        for v in VARIANTS:
            c = cross[lab][v]
            lines.append(f"    {lab} '{v}': cross {c['checkDx_T_rel']:.2e}; {c['checkDx_dev']:.2e}; "
                         f"{c['checkDx_scale']:.2e} | quadratic {c['checkD_T_rel']:.2e}; {c['checkD_T_dev']:.2e}; "
                         f"{c['checkD_T_scale']:.2e}")
    lines.append("")
    if rq is None:
        lines.append("Reading RQ: not formed (PT4's row is not the comparison the rule names)")
    else:
        lines.append("Reading RQ (check D's quadratic gap, chunk 1000 against PT4's chunk 1500, variant 'full'):")
        for lab, d in rq.items():
            lines.append(f"    {lab}: g7 {d['g7']:.3e}, g4 {d['g4']:.3e}, ratio {d['ratio']:.3f} => {d['reading']}"
                         f" (s_g part: {d['sg7']:.3e} against {d['sg4']:.3e})")
    lines.append("")
    lines.append("As information: the rows' relative changes from PT4's (transformed; plain; noise row)")
    for k, d in changes.items():
        lines.append(f"    {k}: {d['row']:+.2e}; {d['row_plain']:+.2e}; {d['row_noise']:+.2e}")
    lines.append("")
    lines.append("Every number here is an estimate; no printed value is used or compared here.")
    return {"rule": "PT7", "checks": {k: [bool(p), d] for k, (p, d) in checks.items()}, "rows": values,
            "reading_RQ": rq, "check_d_forms": cross, "row_changes_from_pt4": changes, "row_N": new["N"],
            "merge_seconds": new["seconds"], "part_seconds": sp.get("part_seconds")}, "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("part")
    p.add_argument("--index", type=int, required=True)
    sub.add_parser("merge")
    sub.add_parser("value")
    args = ap.parse_args(argv)
    if args.cmd == "part":
        print(run_part(args.index))
        return
    if args.cmd == "merge":
        print(run_merge())
        return
    if VALUE_FILE.exists():
        raise SystemExit(f"{VALUE_FILE} exists: rule PT7 is applied once")
    rows = load_rows()
    parts = load_parts()
    data, text = apply_rule(rows, parts, *load_inputs())
    VALUE_FILE.write_text(json.dumps(data, indent=1) + "\n")
    OUTPUT_FILE.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
