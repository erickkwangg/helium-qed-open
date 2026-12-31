#!/usr/bin/env python3
"""Task W5, run 62: rule SH6, rule SH5's two Omega = 14 rows of S_HR(2^3S) again with only the summation changed:
pairwise sums within a chunk and compensated sums across chunks, in long double (a measurement, no value of S_HR).

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python helium/w5/sh6_shr_ld_comp14.py row --chunk 250   # then 150
    python helium/w5/sh6_shr_ld_comp14.py reading      # rule SH6 on its rows, SH5's rows and SH2's committed rows

Why. Rule SH5 (sh5_shr_ld_omega14.py, same run) gave reading (R): its rows (14, 8, 250) and (14, 8, 150) differ by
R14 = 4.00e-5, 1.11 times the step D14 = -3.60e-5 from SH2's Omega = 12 value row, so the step could not be read.
At Omega = 12 the same regrouping moved the value by 3.0e-10 (SH2) and four groupings spread by 8.6e-10 (SH4).
Where the rounding enters SH2's code (sh2_shr_ld.vectors_shr_ld and helium/w2/ea_prime._ld_orientation), read after
SH5's output: each chunk's sums over its points are taken along axis 0 of a (points x functions) array, which numpy
adds row by row (sequentially); and the chunks' sums are added into b, bp and gv one after another, 8,722 times at
chunk 250 and 14,537 times at chunk 150. A probe in this run (not committed; 4,000 terms of mixed size in long
double) gave a median relative error of 4.9e-19 for numpy's sum along axis 0 against 5.5e-20 along a contiguous axis,
where numpy sums pairwise. So SH6 keeps every formula, every product and every quantity of the point exactly as in
SH2's code and changes only how the sums are added:
  - within a chunk, every sum over the points is numpy's pairwise sum along a contiguous axis (the array is copied
    to contiguous memory with the points last);
  - across chunks, b, bp and gv are accumulated with Neumaier's compensated summation in long double (a running sum
    and a running correction for every component; the direct and the exchanged orientation are added as two terms,
    so their difference is not rounded first), and the correction is added at the end.
The seven integrals over the state alone, the state, the matrices, the noise draws and the Gram solve are SH2's
code, unchanged (`sh2_shr_ld.shr_row_ld` is called with this file's vector function in place of SH2's).

Not blind: SH2's, SH4's and SH5's rows, readings and values, SQ1's value and u, the printed S_HR of 2^3S and the
per-term table were known. No row of S_HR(2^3S) with compensated sums had been formed before this rule was pushed.

RULE SH6 (written after SH5's output and pushed before either of its rows existed):
  - Rows, fixed now: `sh2_shr_ld.shr_row_ld` with `vectors_shr_comp` (this file) as its vector function, at
    (Omega, order, chunk) = (14, 8, 250) and (14, 8, 150), ea_prime.log_rule; one process and one thread each; each
    row once, never rerun; each file records the host (SH3's host record), the thread setting and the summation.
  - Inputs: SH5's two rows, its reading file; SH2's committed rows (12, 8, 250) and (10, 8, 250) and its value file;
    H3's Q1 at Omega = 14; R3's E4.
  - Measured: D14c = t(14, 8, 250) - s(12, 8, 250), with t this rule's rows and s SH2's value row; r = D14c / D12
    with D12 = -7.037e-5 (SH2's rows); R14c = |t(14, 8, 150) - t(14, 8, 250)|; and, as information, t - s5 at each
    chunk (what the summation changed in SH5's rows) and every stored form's steps.
  - Reading, fixed now, only if every check passes (SH5's four readings with the compensated rows):
      (R) R14c >= |D14c|/2: the rounding is still of the step's size; next, the products in finer arithmetic (the
          rounding is then not in the sums alone) or the row on the DGX Spark in higher precision;
      otherwise, by r: (F) 0 < r <= 2/3: the steps fall by at least a third (twice the last step would cover a
      geometric tail); (N) r > 2/3: they do not; (O) r <= 0: the step changes sign.
  - A forecast written into the rule, not part of it: if the sequential sums were the main source, R14c of about
    1e-7 to 1e-6 (the sums' error falls by 10 to 100 times, and the response is quadratic) and reading (F), (N) or
    (O) by the size of D14c, which would then lie near one of SH5's two values or between them; if the products
    are the main source, R14c stays near 1e-5 and reading (R).
  - Checks; if one fails, no reading:
      (1) each row is the named row: Omega 14, order 8, rule log, its chunk, long double with noise size 1e-16,
          summation "pairwise within chunks, Neumaier across chunks", N = 988, E equal to SH5's rows', a host
          record with one thread;
      (2) SH2's per-row checks on each new row (SH5's check 2);
      (3) the integrals over the state alone equal SH5's chunk-250 row's (SH5's tolerances): this code leaves them
          unchanged;
      (4) SH5's reading file is its committed result: rule SH5, every check passing, reading (R);
      (5) SH2's committed inputs as stated (SH5's check 4);
      (6) SH2's check 5 one step on (SH5's check 5): the plain diagonal sums fall from Omega = 12 to 14.
  - Use: SH6 changes no value, u, total or table; SQ1's S_HR(2^3S) and its u stay in use. A later rule may use SH6's
    rows only together with the owner's decision on how S_HR's u is set when the basis steps do not fall (NOTES 70j
    item 2), as SH5's use clause says.
A rule that gives no reading is not changed afterwards.
Everything here is an **estimate**.
"""

import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sh1_shr as sh1  # noqa: E402
import sh2_shr_ld as sh2  # noqa: E402
import sh3_shr_double12 as sh3  # noqa: E402
import sh5_shr_ld_omega14 as sh5  # noqa: E402
from sh1_shr import ep, qd, so, Evaluator2, cartesian_derivatives  # noqa: E402

LD = np.longdouble
OMEGA, ORDER = sh5.OMEGA, sh5.ORDER
CHUNKS = sh5.CHUNKS
VALUE_CHUNK = sh5.VALUE_CHUNK
SUMMATION = "pairwise within chunks, Neumaier across chunks"
ROWS_SUBDIR = "sh6_rows"
READING_NAME = "sh6_reading.json"
OUTPUT_NAME = "sh6_reading_output.txt"
READINGS = {
    "R": "(R) the rounding is still of the step's size with compensated sums: D14c is not read as a basis step; next, "
         "the products in finer arithmetic or the row in higher precision on the DGX Spark",
    "F": "(F) with compensated sums the steps fall by at least a third: twice the last step would cover a geometric "
         "tail; a later rule may use this only with the owner's decision on how S_HR's u is set (NOTES 70j item 2)",
    "N": "(N) with compensated sums the steps do not fall by a third: twice the last step is not shown to cover the "
         "tail; the owner's question on S_HR's u (NOTES 70j item 2) stands for both states",
    "O": "(O) with compensated sums the step changes sign: the convergence is not monotonic at these bases; the "
         "owner's question on S_HR's u (NOTES 70j item 2) stands",
}


def psum(X):
    """The sum over the points (axis 0) of a (points x functions) long-double array, by numpy's pairwise summation
    along a contiguous axis."""
    return np.ascontiguousarray(X.T).sum(axis=1)


def ld_orientation_pairwise(P1, P2, P12, EX, ia, ib, ic, ie, A, B, C, al, be, inv1, inv2, inv12, cos1, cos2,
                            c1, s1, sr, c2, c3, cg, cg3):
    """ea_prime._ld_orientation with the third term, every line unchanged except the sums over the points (psum)."""
    phi = P1[:, ia] * P2[:, ib]
    phi *= P12[:, ic]
    phi *= EX[:, ie]
    d1 = A * inv1 - al                                    # (d phi/d r1)/phi
    d2 = B * inv2 - be
    d12 = C * inv12
    common = d12 * d12 - C * (inv12 * inv12) + 2 * d12 * inv12
    l1 = d1 * d1 - A * (inv1 * inv1) + 2 * d1 * inv1 + common + 2 * d1 * d12 * cos1     # (lap1 phi)/phi
    l2 = d2 * d2 - B * (inv2 * inv2) + 2 * d2 * inv2 + common - 2 * d2 * d12 * cos2
    w = c1 - d1 * s1 - d12 * sr + 0.125 * (l1 * c2 + l2 * c3)
    return psum(phi * w), psum(phi * cg), psum(phi * cg3)


class Neumaier:
    """A compensated running sum of long-double vectors (Neumaier's variant of Kahan summation)."""

    def __init__(self, n):
        self.s = np.zeros(n, dtype=LD)
        self.c = np.zeros(n, dtype=LD)

    def add(self, x):
        t = self.s + x
        big = np.abs(self.s) >= np.abs(x)
        self.c += np.where(big, (self.s - t) + x, (x - t) + self.s)
        self.s = t

    def value(self):
        return self.s + self.c


def vectors_shr_comp(state, energy, n=8, chunk=250, rule="log"):
    """sh2_shr_ld.vectors_shr_ld with the sums over the points pairwise within a chunk (ld_orientation_pairwise) and
    b, bp, gv accumulated across chunks by Neumaier's compensated summation. Every other line is SH2's."""
    assert state.sym == "S"
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n) if rule == "symmetric" else ep.log_rule(n)
    basis = state.basis
    N = len(basis)
    ia = np.array([f.a for f in basis])
    ib = np.array([f.b for f in basis])
    ic = np.array([f.c for f in basis])
    A, B, C = ia.astype(LD), ib.astype(LD), ic.astype(LD)
    exact = lambda q: LD(int(q.p)) / LD(int(q.q))        # noqa: E731
    al = np.array([exact(f.alpha) for f in basis], dtype=LD)
    be = np.array([exact(f.beta) for f in basis], dtype=LD)
    pairs = sorted({(f.alpha, f.beta) for f in basis})
    ie = np.array([pairs.index((f.alpha, f.beta)) for f in basis])
    pal = np.array([exact(p[0]) for p in pairs], dtype=LD)
    pbe = np.array([exact(p[1]) for p in pairs], dtype=LD)
    kpow = np.arange(int(max(ia.max(), ib.max(), ic.max())) + 1)
    acc_b, acc_bp, acc_gv = Neumaier(N), Neumaier(N), Neumaier(N)
    sums = {k: LD(0) for k in ("qf", "qfp", "qg", "q", "norm", "g", "fp")}
    E0, Z = float(energy), so.Z
    lam = Z**2 / 2
    eye = np.eye(3)[None]
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        psi, grad, hess = cartesian_derivatives(ev, state.sym, a1, a2, a)
        psi, gp1, gp2 = psi[:, 0], grad[:, 0, :3], grad[:, 0, 3:]
        lp1 = np.einsum("nii->n", hess[:, 0, :3, :3])
        lp2 = np.einsum("nii->n", hess[:, 0, 3:, 3:])
        v1, v2, vr = qd.frame(a1, a2, a)
        u1, u2, ur = v1 / a1[:, None], v2 / a2[:, None], vr / a[:, None]
        V = -Z / a1 - Z / a2 + 1 / a
        ww = w[sl]
        d1 = np.einsum("ni,ni->n", gp1, u1)
        d2 = np.einsum("ni,ni->n", gp2, u2)
        hpsi = -0.5 * (E0 - V) ** 2 * psi - (Z / 4) * (d1 / a1**2 + d2 / a2**2)
        ppsi = -2 * Z * (d1 / a1**2 + d2 / a2**2)                    # H_R' psi
        K = (eye + ur[:, :, None] * ur[:, None, :]) / (2 * a)[:, None, None]
        t = np.einsum("nij,nj->ni", K, gp2)
        gpsi = -(lam / 2) * (1 / a1**2 + 1 / a2**2) * psi - lam * (d1 / a1 + d2 / a2)
        R1, R2, R12 = a1.astype(LD)[:, None], a2.astype(LD)[:, None], a.astype(LD)[:, None]
        P1, P2, P12 = R1**kpow, R2**kpow, R12**kpow
        inv1, inv2, inv12 = 1 / R1, 1 / R2, 1 / R12
        cos1 = (R1 * R1 + (R12 - R2) * (R12 + R2)) / (2 * R1 * R12)
        cos2 = (R1 * R1 - R2 * R2 - R12 * R12) / (2 * R2 * R12)
        col = lambda v: v.astype(LD)[:, None]             # noqa: E731
        args = (inv1, inv2, inv12, cos1, cos2, col(ww * hpsi), col(ww * np.einsum("ni,ni->n", u1, t)),
                col(ww * np.einsum("ni,ni->n", ur, t)), col(ww * lp2), col(ww * lp1), col(ww * gpsi),
                col(ww * ppsi))
        direct = ld_orientation_pairwise(P1, P2, P12, np.exp(-R1 * pal - R2 * pbe), ia, ib, ic, ie, A, B, C, al, be,
                                         *args)
        swapped = ld_orientation_pairwise(P1, P2, P12, np.exp(-R1 * pbe - R2 * pal), ib, ia, ic, ie, B, A, C, be, al,
                                          *args)
        acc_b.add(direct[0])
        acc_b.add(-swapped[0])
        acc_gv.add(direct[1])
        acc_gv.add(-swapped[1])
        acc_bp.add(direct[2])
        acc_bp.add(-swapped[2])
        Q = lam * (np.log(a1) + np.log(a2))
        gq1 = lam * u1 / a1[:, None]
        qpsi = Q * psi
        qg1 = Q[:, None] * gp1 + psi[:, None] * gq1
        ql1 = Q * lp1 + 2 * lam * d1 / a1 + lam * psi / a1**2
        ql2 = Q * lp2 + 2 * lam * d2 / a2 + lam * psi / a2**2
        sums["qf"] += LD(np.sum(ww * (qpsi * hpsi + 0.125 * ql1 * lp2 + 0.125 * ql2 * lp1
                                      - np.einsum("ni,ni->n", qg1, t))))
        sums["qfp"] += LD(np.sum(ww * qpsi * ppsi))
        sums["qg"] += LD(np.sum(ww * qpsi * gpsi))
        sums["q"] += LD(np.sum(ww * qpsi * psi))
        sums["norm"] += LD(np.sum(ww * psi * psi))
        sums["g"] += LD(np.sum(ww * psi * gpsi))
        sums["fp"] += LD(np.sum(ww * psi * ppsi))
    scale = 1 / (2 * math.pi**2)
    b, bp, gv = acc_b.value(), acc_bp.value(), acc_gv.value()
    return b * LD(scale), bp * LD(scale), gv * LD(scale), {k: float(v) * scale for k, v in sums.items()}


def shr_row_comp(omega, n=8, chunk=250, rule="log", log=print):
    """SH2's row (`sh2_shr_ld.shr_row_ld`, unchanged) with vectors_shr_comp as its vector function."""
    old = sh2.vectors_shr_ld
    sh2.vectors_shr_ld = vectors_shr_comp
    try:
        row = sh2.shr_row_ld(omega, n=n, chunk=chunk, rule=rule, log=log)
    finally:
        sh2.vectors_shr_ld = old
    row["summation"] = SUMMATION
    return row


def row_file(chunk, base=HERE):
    return pathlib.Path(base) / ROWS_SUBDIR / f"omega{OMEGA}_n{ORDER}_chunk{chunk}.json"


def run_row(chunk, base=HERE, log=print):
    if chunk not in CHUNKS:
        raise SystemExit(f"rule SH6's rows have chunk {CHUNKS[0]} or {CHUNKS[1]}, not {chunk}")
    f = row_file(chunk, base)
    if f.exists():
        raise SystemExit(f"{f} exists: rule SH6's rows are never rerun")
    f.parent.mkdir(parents=True, exist_ok=True)
    host = sh3.host_record()
    row = shr_row_comp(OMEGA, n=ORDER, chunk=chunk, rule="log", log=log)
    row["host"] = host
    f.write_text(json.dumps({"label": "helium 2^3S: S_HR = <H_R' psi|G'|H_R psi>, rule SH2's long-double code at "
                                      "Omega = 14 with compensated sums; estimates, rule SH6's rows "
                                      "(helium/w5/sh6_shr_ld_comp14.py)", "rows": [row]}, indent=1) + "\n")
    return f


def apply_rule(new, old, sh5_read, ref, sh2_val, sh2_10, q1=None, e4=None):
    """Rule SH6. new: {250: row, 150: row} (SH6's rows); old: {250: row, 150: row} (SH5's rows); sh5_read: SH5's
    reading file; ref: SH2's (12, 8, 250) row; sh2_val: SH2's value file; sh2_10: SH2's (10, 8, 250) row."""
    lines, checks = [], {}
    missing = [f"SH6 chunk {c}" for c in CHUNKS if new.get(c) is None]
    missing += [f"SH5 chunk {c}" for c in CHUNKS if old.get(c) is None]
    missing += [n for n, v in (("SH5 reading file", sh5_read), ("SH2 (12, 8, 250)", ref), ("SH2 value file", sh2_val),
                               ("SH2 (10, 8, 250)", sh2_10)) if v is None]
    if missing:
        return {"rule": "SH6", "reading": None, "reason": f"missing inputs: {missing}"}, [f"missing inputs: {missing}"]
    if q1 is None:
        q1 = sh1.h3_q1()
    if e4 is None:
        e4 = float(json.loads(sh1.R3_E4.read_text())["values"]["E4"])
    Z = sh1.so.Z
    e5 = old[VALUE_CHUNK].get("E")

    ok1, why1 = True, []
    for c in CHUNKS:
        d = new[c]
        host = d.get("host") or {}
        good = (d.get("omega") == OMEGA and d.get("quadrature_n") == ORDER and d.get("rule") == "log"
                and d.get("chunk") == c and d.get("arithmetic") == "longdouble" and d.get("noise_eps") == 1e-16
                and d.get("summation") == SUMMATION and d.get("N") == sh5.N_EXPECTED and d.get("E") == e5
                and e5 is not None and bool(host.get("cpu")) and str(host.get("omp_num_threads")) == "1")
        ok1 = ok1 and good
        why1.append(f"chunk {c}: N {d.get('N')}, E {d.get('E')}, summation {d.get('summation')!r}, host "
                    f"{host.get('cpu')}, threads {host.get('omp_num_threads')}: {'ok' if good else 'NOT the named row'}")
    checks["1_rows"] = ok1
    lines.append("check 1, the rows: " + "; ".join(why1))

    ok2, why2 = True, []
    for c in CHUNKS:
        d = new[c]
        f = {k: float(d[k]) for k in sh5.FORMS + ("H_R", "H_R_prime")}
        a = f["H_R_prime"] / (2 * Z * q1[OMEGA]) - 1
        b = f["H_R"] - e4
        pg = float(d["psi_g"])
        cs_plain = f["S_HR_plain"] ** 2 / (f["EA_prime_plain"] * f["plain_primeprime"])
        cs_tr = f["S_HR_transformed"] ** 2 / (f["EA_prime_transformed"] * f["T_primeprime_transformed"])
        good = abs(a) <= 1e-6 and abs(b) <= 1e-4 and abs(pg) < 1e-6 and 0 < cs_plain <= 1 and 0 < cs_tr <= 1
        ok2 = ok2 and good
        why2.append(f"chunk {c}: {a:+.2e}, {b:+.2e}, psi_g {pg:+.1e}, CS {cs_plain:.9f} / {cs_tr:.9f}")
    checks["2_row_checks"] = ok2
    lines.append("check 2, <H_R'>/(2 Z Q1) - 1, <H_R> - E4, <psi|g>, Cauchy-Schwarz plain / transformed: "
                 + "; ".join(why2))

    ok3, worst = True, {}
    for k, tol in sh5.STATE_TOLERANCES.items():
        diff = max(abs(float(new[c][k]) - float(old[VALUE_CHUNK][k])) for c in CHUNKS)
        worst[k] = diff
        ok3 = ok3 and diff <= tol
    checks["3_state_integrals"] = ok3
    lines.append("check 3, |SH6 row - SH5's chunk-250 row| of the integrals over the state (largest over both rows): "
                 + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))

    c5 = sh5_read.get("checks", {})
    ok4 = (sh5_read.get("rule") == "SH5" and sh5_read.get("all_checks_pass") is True and sh5_read.get("reading") == "R"
           and len(c5) == 6 and all(c5.values())
           and all(sh5_read.get("S_HR_long_double", {}).get(f"14 (chunk {c})") == old[c]["S_HR_transformed"]
                   for c in CHUNKS))
    checks["4_sh5_reading"] = ok4
    lines.append(f"check 4, SH5's file: rule {sh5_read.get('rule')}, reading {sh5_read.get('reading')}, checks "
                 + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in c5.items()))

    st = sh2_val.get("steps", {})
    up = sh2_val.get("u_parts", {})
    d12 = float(ref["S_HR_transformed"]) - float(sh2_10["S_HR_transformed"])
    ok5 = (sh2_val.get("rule") == "SH2" and sh2_val.get("all_checks_pass") is True
           and len(sh2_val.get("checks", {})) == 6 and all(sh2_val["checks"].values())
           and sh2_val.get("value_row") == [12, ORDER, VALUE_CHUNK] and sh2_val.get("S_HR") == sh3.SH2_STATED["value"]
           and up.get("noise") == sh3.SH2_STATED["noise"] and up.get("rounding") == sh3.SH2_STATED["rounding"]
           and ref.get("omega") == 12 and ref.get("chunk") == VALUE_CHUNK and sh2_10.get("omega") == 10
           and abs(st.get("omega_10_to_12", 0.0) - sh3.SH2_D12) <= 5e-9
           and abs(st.get("omega_10_to_12", 0.0) - d12) <= 1e-11)
    checks["5_sh2_inputs"] = ok5
    lines.append(f"check 5, SH2's file: value {sh2_val.get('S_HR')}, Omega step "
                 f"{st.get('omega_10_to_12', float('nan')):+.6e} (from its rows {d12:+.6e})")

    v14 = new[VALUE_CHUNK]
    ok6 = all(float(v14[q]) < float(ref[q]) for q in ("EA_prime_plain", "plain_primeprime"))
    checks["6_plain_falls"] = ok6
    lines.append("check 6, plain <f|G'|f>, <f'|G'|f'> at Omega 12 and 14: "
                 + "; ".join(f"{float(d['EA_prime_plain']):.9f}, {float(d['plain_primeprime']):.9f}" for d in (ref, v14)))
    ok = all(checks.values())
    lines.append("checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items()))

    s12 = float(ref["S_HR_transformed"])
    t14 = {c: float(new[c]["S_HR_transformed"]) for c in CHUNKS}
    s5v = {c: float(old[c]["S_HR_transformed"]) for c in CHUNKS}
    d14 = t14[VALUE_CHUNK] - s12
    r14 = abs(t14[CHUNKS[1]] - t14[VALUE_CHUNK])
    r = d14 / d12
    forms = {}
    for k in sh5.FORMS:
        forms[k] = {"step_12_to_14": float(v14[k]) - float(ref[k]),
                    "regrouping_150_minus_250": float(new[CHUNKS[1]][k]) - float(v14[k]),
                    "minus_SH5": {str(c): float(new[c][k]) - float(old[c][k]) for c in CHUNKS}}
    reading = sh5.classify(d14, d12, r14) if ok else None
    result = {
        "rule": "SH6", "checks": checks, "all_checks_pass": ok, "reading": reading,
        "reading_text": READINGS[reading] if ok else None,
        "S_HR_long_double": {"12 (SH2, chunk 250)": ref["S_HR_transformed"],
                             **{f"14 (chunk {c}, compensated)": new[c]["S_HR_transformed"] for c in CHUNKS},
                             **{f"14 (chunk {c}, SH5)": old[c]["S_HR_transformed"] for c in CHUNKS}},
        "D12": d12, "D14c": d14, "r": r, "R14c": r14, "R14c_over_D14c": r14 / abs(d14) if d14 else None,
        "R14_SH5": abs(s5v[CHUNKS[1]] - s5v[VALUE_CHUNK]),
        "minus_SH5": {str(c): t14[c] - s5v[c] for c in CHUNKS},
        "noise_model_omega14": max(v14["noise_changes"]),
        "noise_draws_1e-16": {str(c): new[c]["noise_changes"] for c in CHUNKS},
        "forms": forms,
        "hosts": {str(c): new[c].get("host") for c in CHUNKS},
        "seconds": {str(c): new[c].get("seconds") for c in CHUNKS},
        "label": "estimates; SH5's Omega = 14 rows of S_HR(2^3S) with compensated sums, a measurement, no value of "
                 "S_HR; rule SH6 applied once; not blind",
    }
    lines.append("")
    lines.append("transformed S_HR, order 8, long double (Omega = 12: SH2's value row; Omega = 14: SH6's compensated "
                 "rows and SH5's rows):")
    lines.append(f"  Omega 12, chunk 250 (SH2): {ref['S_HR_transformed']}")
    for c in CHUNKS:
        lines.append(f"  Omega 14, chunk {c}: compensated {new[c]['S_HR_transformed']}, SH5 {old[c]['S_HR_transformed']}"
                     f" (compensated minus SH5 {t14[c] - s5v[c]:+.3e})")
    lines.append(f"D12 = {d12:+.4e}; D14c = {d14:+.4e}; r = D14c/D12 = {r:.4f}")
    lines.append(f"R14c = |chunk 150 - chunk 250| with compensated sums = {r14:.3e}"
                 + (f" = {r14 / abs(d14):.2e} |D14c|" if d14 else "")
                 + f"; SH5's R14 = {result['R14_SH5']:.3e}")
    lines.append("noise model of the compensated chunk-250 row (SH2's three draws at 1e-16, information): "
                 + ", ".join(f"{x:.4e}" for x in v14["noise_changes"]))
    lines.append("every stored form: step 12 -> 14, regrouping at 14 (150 - 250), compensated minus SH5 at 250 and 150:")
    for k, v in forms.items():
        m = v["minus_SH5"]
        lines.append(f"  {k:26s} {v['step_12_to_14']:+.4e} {v['regrouping_150_minus_250']:+.3e} "
                     f"{m['250']:+.3e} {m['150']:+.3e}")
    lines.append("")
    lines.append(f"reading: {READINGS[reading]}" if ok else "rule SH6 gives no reading: a check failed")
    lines.append("No value, u, total or table changes (rule SH6's use clause).")
    return result, lines


def load_inputs(base=HERE):
    new = {c: sh3.first_row(sh3.load_json(row_file(c, base))) for c in CHUNKS}
    old = {c: sh3.first_row(sh3.load_json(sh5.row_file(c))) for c in CHUNKS}
    sh5_read = sh3.load_json(HERE / sh5.READING_NAME)
    ref = sh3.first_row(sh3.load_json(sh3.sh2_row_file(VALUE_CHUNK)))
    sh2_val = sh3.load_json(sh2.VALUE_FILE)
    sh2_10 = sh3.first_row(sh3.load_json(sh2.ROWS_DIR / "omega10_n8_chunk250.json"))
    return new, old, sh5_read, ref, sh2_val, sh2_10


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    pr = sub.add_parser("row")
    pr.add_argument("--chunk", type=int, required=True)
    pr.add_argument("--outdir", default=str(HERE))
    rd = sub.add_parser("reading")
    rd.add_argument("--outdir", default=str(HERE))
    args = ap.parse_args()
    base = pathlib.Path(args.outdir)
    if args.cmd == "row":
        run_row(args.chunk, base)
        return
    jf, tf = base / READING_NAME, base / OUTPUT_NAME
    if jf.exists() or tf.exists():
        raise SystemExit(f"{jf} or {tf} exists: rule SH6 is applied once")
    result, lines = apply_rule(*load_inputs(base))
    jf.write_text(json.dumps(result, indent=1) + "\n")
    text = ["W5 run 62: rule SH6, SH5's Omega = 14 rows of S_HR(2^3S) with compensated long-double sums "
            "(helium/w5/sh6_shr_ld_comp14.py); estimates; a measurement, no value; not blind"] + lines
    tf.write_text("\n".join(text) + "\n")
    print("\n".join(text))


if __name__ == "__main__":
    main()
