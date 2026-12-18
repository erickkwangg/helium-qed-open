#!/usr/bin/env python3
"""Task R3d (W2), item 1: E_i of the alpha^6 m^2/M recoil correction of helium 2^3S (PYP16 =
arXiv:1610.04060v1, eq. label `Ei`) on one more basis, Omega = 12 (658 functions), with the vectors
over the basis in long double. Estimates.

    python helium/w2/recoil_e6_i_ld.py --run TAG      # one point (TAGs: --list) -> recoil_e6_i_ld_rows/TAG.json
    python helium/w2/recoil_e6_i_ld.py --assemble     # the rule -> e6_recoil_i_ld_23S.json, .txt

Why. Rule 2 of recoil_e6_i_value.py gave E_i = 1.190 058 2 with u = 4.1e-4, and 87 % of that u is
one term: twice the step of M = dN/dkappa between Omega = 8 and 10 (NOTES.md 26f). One more basis
needs the vectors <Phi_n|F> in long double: in double precision the nearly dependent directions of
the basis of Omega = 12 amplify their rounding (NOTES.md 14a; run 6 measured 1e-3).

What is in long double (x87 extended, 64-bit mantissa), as in ea_prime.vectors_regularized_ld: the
values of the antisymmetrized basis functions at the points (integer powers by repeated products,
exponentials with the exponents as exact rationals) and their sums over the points; the vectors
enter the 512-bit solve exactly (ea_prime.to_arb). What stays in double: everything that depends on
the point only (the functions D_R phi, g_R, D_d psi, g_d, b psi, g_b of recoil_e6_i_cross.Pointwise,
the weights, the plain integrals): an error there is the same for every basis function, acts like
a small change of the function, and is not amplified. The sums of one point are formed by the
stored recoil_e6_i_cross.sums_of, unchanged.

THE RULE (rule 3 for E_i), written and pushed before any code of this script had been run on any
basis (R3d run 2, 2026-12-18).

Known when it was written (not blind): the published E_i = 1.190 05 (PYP16 Table 3); the project's
E_i = 1.190 058 2 (u 4.1e-4) by rule 2, which agrees; every stored row of recoil_e6_i_rows/ (M by
the three-point formula 0.127 016, 0.128 957, 0.129 137 at Omega = 6, 8, 10 at order 8 and
0.129 136 160 at Omega = 10, order 10; X_Y with both sides transformed -16.128 893 016 there); that
the blind checker's E_i agrees with the published value (journal, R3c run 35). I expect M to rise
by about 2e-5 and X_Y to move by less than 1e-5, so a value near 1.190 08 with u near 1e-4. If that
is what comes out, the comparison will say "agree" again, with U about four times smaller.

New rows (recoil_e6_i_ld_rows/TAG.json), vectors in long double:
  o12_n10_rest, o12_n10_k1, o12_n10_k-1    Omega = 12, quadrature order 10: the atom at rest;
                                           kappa = +-1/100. The rows at rest and at kappa = +1/100
                                           carry a noise test of their own vectors (below).
  o8_n8_rest, o8_n8_k1                     the control: Omega = 8, order 8, against the stored
                                           double-precision rows of the same tags.
Value:
  E'_A: run 11's value and u (ea_prime_third_23S.json), as in rule 2.
  X_Y:  X_d - X_b with both sides transformed, of o12_n10_rest.
  M:    [N(+h) - N(-h)]/(2h), h = 1/100, of the transformed N of o12_n10_k1 and o12_n10_k-1.
  E_i = -E'_A + M + X_Y.
u (added linearly; "stored" means a row of recoil_e6_i_rows/, read by this script):
  u(X_Y) = max(2 [|X_Y(o12_n10) - X_Y(stored o10_n10)| + r_X], the larger distance of the two
               one-sided forms from the two-sided one in o12_n10_rest)
           + |X_Y(stored o10_n10) - X_Y(stored o10_n8)|      (the quadrature step, at Omega = 10)
           + the noise test's largest change of X_Y in o12_n10_rest.
  u(M)   = 2 [|M3(o12_n10) - M3(stored o10_n10)| + 100 r_N]
           + |M5(stored o8_n8) - M3(stored o8_n8)|           (the five-point formula, in full)
           + |M3(stored o10_n10) - M3(stored o10_n8)|        (the quadrature step, at Omega = 10)
           + 100 x the noise test's largest change of N in o12_n10_k1
           + |M| x the relative error of the stretching law at Omega = 8 (stored rows).
  u(E_i) = u(E'_A) + u(X_Y) + u(M).
  r_X and r_N are the stored noise tests of the double-precision vectors of Omega = 10
  (noise_o10_rest: X_Y; noise_o10_k1: N): the stored rows of Omega = 10, against which the steps are
  taken, carry rounding of their own, and the step is widened by it before it is doubled. (Run 1 of
  this task missed exactly this for item 3; NOTES.md 28e.)
  The noise test of a new row: every element of its long-double vectors times 1 + 1e-18 xi, xi
  standard normal, three draws; 1e-18 is 9 times long double's epsilon (2^-63), where the stored
  test's 1e-15 is 4.5 times double's (2^-52). Reported and not in u: the same with 1e-17.
Guards (no value if one fails or a point is missing). Thresholds are rule 2's where rule 2 had the
guard and it held; the new guard's thresholds are read from stored rows:
  G1  the control: the transformed N of o8_n8_rest and of o8_n8_k1, and X_Y (both sides) of
      o8_n8_rest, with long-double vectors, differ from the stored double-precision rows of the
      same tags by no more than the stored noise test of that quantity at Omega = 10 (r_N at rest,
      r_N at kappa = +1/100, r_X): the stored rows of Omega = 8 should carry less rounding than noise
      of 1e-15 makes at Omega = 10.
  G2  rule 2's guards on the three new rows of Omega = 12, thresholds unchanged: the norm by
      quadrature within 1e-8 of the exact one; |<psi|G' b>| < 1e-20; <D_R> of o12_n10_rest within
      1e-6 of E^(4) (eq_23S.json); the transformed N of o12_n10_rest within 2e-6 of run 9's stored
      row of the same basis and order (ea_prime_third_23S.json, Omega = 12, order 10: another code
      path); the stretching law at Omega = 8 within 1e-3 (stored rows).
Reported and not in the rule: N of o12_n10_rest minus run 9's row beside the same difference at
Omega = 10 (-7.3e-9 with double-precision vectors); N minus run 11's E'_A; the control's differences.
Order of reading: the control may be read as soon as it exists (it tells early whether the pipeline
is wrong). The rows of Omega = 12 are not opened before `--assemble` applies the rule as a whole.
Which row is the project's: if the rule gives a value, it is the project's E_i (the same split on
one more basis); rule 2's row stays in the table under its name. If it gives none, rule 2's row
stays the project's and the notes say why. The m alpha^6 recoil row (the seven parts together) is
not formed again in this run; the notes say what the new E_i would do to it.
Comparison: after the value is pushed, a new row 'E_i, R3d' of compare_w2.py, against the same
target record as rule 2's row (PYP16 Table 3, row E_i), under PREREGISTRATION.md section 2.

ADDENDUM, written at 05:51 UTC while the rows were running, before any row had finished or been
read, and pushed then.
- What the rule above did not cover: rounding in the functions at the points. They are formed in
  double precision from 1316 primitives whose coefficients cancel, and the noise test moves the
  vectors only, so it cannot see that rounding (NOTES.md 16d found this kind of effect at Omega = 14
  and none above 2e-9 at Omega = 12, for run 9's sums, not for these). An error of N at kappa = +-h
  enters M a hundredfold.
- The measure: d = |N(o12_n10_rest) - run 9's stored row of Omega = 12, order 10|. The two are the
  same sum on the same basis and order by two code paths that form the functions differently, so
  their distance holds the rounding of both (and whatever else separates them).
- The change: u(X_Y) gains the term d, and u(M) gains the term 100 d. Nothing else changes; u can
  only grow by it. The guard on the same distance (2e-6) stays.
- Also corrected here: the comparison row is named 'E_i, R3d' (the docstring first said
  'E_i of E^(6,1), R3d'; compare_w2.py was prepared with the short name in 6f42852).

A DIAGNOSTIC OUTSIDE THE RULE, stated at 06:06 UTC, after the rule's outcome and its comparison had
been seen, and pushed before any of its rows was computed.
- What was seen: M fell from Omega = 10 to 12, by 7.5e-6, where the three steps before it were
  +0.0445, +0.0019 and +0.000 18 and the rule's statement expected about +2e-5.
- The question: is that fall the basis, or the rounding of the stored double-precision rows of
  Omega = 10? Their noise test allows 3.7e-6 in M, half the fall.
- The rows: Omega = 10, order 10, at rest and at kappa = +-1/100, with long-double vectors
  (tags diagnostic_o10_n10_*), and `--diagnostic`, which sets them beside the stored rows of the
  same basis and order and beside the new rows of Omega = 12 (e6_recoil_i_ld_diagnostic.json, .txt).
- What it cannot change: the value and u of rule 3. The rule took its steps against the stored
  rows and widened them by the stored noise tests; that stands whatever these rows show. The
  diagnostic is reported in the notes; it also prints what the basis terms of u would be against
  the long-double rows, labelled as not the rule's.
- A second question, stated at 06:10 UTC while those rows were running (none had finished or been
  read): the rule takes its quadrature terms from the stored rows of Omega = 10 (order 8 against
  order 10), because Omega = 12 had no row of order 8. Rows of Omega = 12 at order 8 with long-double
  vectors (tags diagnostic_o12_n8_*) give the same step at the value's own basis. Reported beside
  the stored step; it changes no value and no u either.
"""

import argparse
import contextlib
import json
import math
import pathlib
import sys
import time
from fractions import Fraction

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
ROW_DIR = HERE / "recoil_e6_i_ld_rows"
STORED_DIR = HERE / "recoil_e6_i_rows"
OUT_JSON = HERE / "e6_recoil_i_ld_23S.json"
OUT_TXT = HERE / "e6_recoil_i_ld_23S.txt"
LD = np.longdouble
H_STEP = Fraction(1, 100)
NOISE_EPS, NOISE_EPS_REPORTED, NOISE_DRAWS, NOISE_SEED = 1e-18, 1e-17, 3, 20261218

POINTS = {  # tag: (omega, order, kappa, noise test)
    "o12_n10_rest": (12, 10, 0, True), "o12_n10_k1": (12, 10, H_STEP, True), "o12_n10_k-1": (12, 10, -H_STEP, False),
    "o8_n8_rest": (8, 8, 0, False), "o8_n8_k1": (8, 8, H_STEP, False),
}
NEW = ("o12_n10_rest", "o12_n10_k1", "o12_n10_k-1")
CONTROL = ("o8_n8_rest", "o8_n8_k1")
DIAGNOSTIC = {"diagnostic_o10_n10_rest": (10, 10, 0, False), "diagnostic_o10_n10_k1": (10, 10, H_STEP, False),
              "diagnostic_o10_n10_k-1": (10, 10, -H_STEP, False),
              "diagnostic_o12_n8_rest": (12, 8, 0, False), "diagnostic_o12_n8_k1": (12, 8, H_STEP, False),
              "diagnostic_o12_n8_k-1": (12, 8, -H_STEP, False)}
DIAG_JSON = HERE / "e6_recoil_i_ld_diagnostic.json"
DIAG_TXT = HERE / "e6_recoil_i_ld_diagnostic.txt"


class BasisLD:
    """The antisymmetrized basis functions r1^a r2^b r12^c exp(-al r1 - be r2) - (1 <-> 2) at points,
    in long double: the functions that spin_second_order.Primitives.of_state(basis, 1, -1) gives in
    double, in the order of the basis."""

    def __init__(self, basis):
        self.ia = np.array([int(f.a) for f in basis])
        self.ib = np.array([int(f.b) for f in basis])
        self.ic = np.array([int(f.c) for f in basis])
        pairs = sorted({(f.alpha, f.beta) for f in basis})
        self.ie = np.array([pairs.index((f.alpha, f.beta)) for f in basis])
        exact = lambda q: LD(int(q.p)) / LD(int(q.q))        # an exact rational exponent, to long double
        self.al = np.array([exact(p[0]) for p in pairs], dtype=LD)
        self.be = np.array([exact(p[1]) for p in pairs], dtype=LD)
        self.top = int(max(self.ia.max(), self.ib.max(), self.ic.max()))

    @staticmethod
    def _powers(a, top):
        out = np.ones((a.size, top + 1), dtype=LD)
        for k in range(1, top + 1):
            out[:, k] = out[:, k - 1] * a
        return out

    def values(self, r1, r2, r12):
        """Matrix (points, basis functions), long double."""
        a1, a2, a12 = (np.asarray(v, dtype=LD) for v in (r1, r2, r12))
        P1, P2, P12 = (self._powers(a, self.top) for a in (a1, a2, a12))
        direct = np.exp(-np.outer(a1, self.al) - np.outer(a2, self.be))
        swapped = np.exp(-np.outer(a2, self.al) - np.outer(a1, self.be))
        phi = P1[:, self.ia] * P2[:, self.ib]
        phi *= direct[:, self.ie]
        other = P1[:, self.ib] * P2[:, self.ia]
        other *= swapped[:, self.ie]
        phi -= other
        phi *= P12[:, self.ic]
        return phi


def point_vectors_ld(pt, basis, n=10, chunk=20000, sub=400, recoil=True, arithmetic="longdouble"):
    """recoil_e6_i_cross.point_vectors with the basis functions and their sums over the points in long
    double (arithmetic='double': the same loop with the stored double-precision basis functions, for
    the plumbing test). The functions at the points and the plain integrals are the stored code's."""
    import recoil_e6_i_cross as rc

    sso = pt.sso
    r1, r2, r12, w = sso.quadrature_rule("log", n)
    names = [k for k in rc.FUNCTIONS if recoil or k in ("D_R", "g_R")]
    pairs = list(rc.PAIRS) + (list(rc.PAIRS_RECOIL) if recoil else [])
    sums = {p: 0.0 for p in pairs}
    if arithmetic == "longdouble":
        bas = BasisLD(basis)
        acc = np.zeros((len(basis), len(names)), dtype=LD)
    else:
        prim = sso.Primitives.of_state(basis, np.ones(len(basis)), -1)
        acc = np.zeros((len(basis), len(names)))
    for c0 in range(0, r1.size, chunk):
        sl = slice(c0, c0 + chunk)
        a1, a2, a12 = r1[sl], r2[sl], r12[sl]
        f = pt.fields(a1, a2, a12, recoil=recoil)
        for a, b in pairs:
            sums[(a, b)] += float(np.sum(w[sl] * f[a] * f[b]))
        if arithmetic == "longdouble":
            C = np.stack([w[sl] * f[k] for k in names], axis=1).astype(LD)
            for s0 in range(0, a1.size, sub):
                ss = slice(s0, s0 + sub)
                acc += bas.values(a1[ss], a2[ss], a12[ss]).T @ C[ss]
        else:
            pv = prim.values(a1, a2, a12)
            pv = pv[:, 0::2] - pv[:, 1::2]
            acc += pv.T @ np.stack([w[sl] * f[k] for k in names], axis=1)
    scale = 1 / (2 * math.pi**2)
    return ({k: acc[:, j] * scale for j, k in enumerate(names)},
            {f"{a}|{b}": v * scale for (a, b), v in sums.items()})


def reduced_bilinear_ld(S, H, state, lefts, rights, prec=512):
    """recoil_e6_i_cross.reduced_bilinear with the vectors carried into the solve exactly (a long double
    is the sum of two doubles, ea_prime.to_arb) and all right-hand sides in one solve."""
    import flint
    from ea_prime import to_arb

    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in state.x])
        Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
        Sx = Sa * xa
        s = (xa.transpose() * Sx)[0, 0]
        A = Sa * state.energy - Ha + Sx * Sx.transpose()
        cols = {k: flint.arb_mat([[to_arb(v)] for v in b]) for k, b in {**lefts, **rights}.items()}
        mean = {k: (xa.transpose() * b)[0, 0] / s for k, b in cols.items()}
        keys = list(rights)
        n = len(state.x)
        rhs = flint.arb_mat(n, len(keys))
        for j, k in enumerate(keys):
            col = cols[k] - Sx * mean[k]
            for i in range(n):
                rhs[i, j] = col[i, 0]
        X = A.solve(rhs)
        sol = {}
        for j, k in enumerate(keys):
            sol[k] = flint.arb_mat([[X[i, j]] for i in range(n)])
        ortho = max(abs(float(((Sx.transpose() * c)[0, 0] / s).mid())) for c in sol.values())
        out = {(l, r): float(((cols[l].transpose() * sol[r])[0, 0] / s).mid()) for l in lefts for r in rights}
        return out, {k: float(v.mid()) for k, v in mean.items()}, float(s.mid()), ortho
    finally:
        flint.ctx.prec = old


@contextlib.contextmanager
def long_double_solve():
    """Inside: recoil_e6_i_cross.sums_of uses `reduced_bilinear_ld`."""
    import recoil_e6_i_cross as rc

    stored = rc.reduced_bilinear
    rc.reduced_bilinear = reduced_bilinear_ld
    try:
        yield
    finally:
        rc.reduced_bilinear = stored


def noise(vec, sums, S, H, state, at_rest, base, eps, draws=NOISE_DRAWS, seed=NOISE_SEED, prec=512):
    """recoil_e6_i_cross.noise_test on long-double vectors: every element times 1 + eps xi."""
    import recoil_e6_i_cross as rc

    keys = ["N_transformed"] + (["X_Y_both"] if at_rest else [])
    rng = np.random.default_rng(seed)
    out = {"eps": eps, "draws": draws, "changes": {k: [] for k in keys}}
    for _ in range(draws):
        noisy = {k: v + v * (LD(eps) * rng.standard_normal(v.shape).astype(LD)) for k, v in vec.items()}
        with long_double_solve():
            row = rc.sums_of(noisy, sums, S, H, state, at_rest, prec=prec)
        for k in keys:
            out["changes"][k].append(row[k] - base[k])
    out["largest"] = {k: max(abs(v) for v in out["changes"][k]) for k in keys}
    return out


def point_ld(omega, n=10, kappa=0, prec=512, log=print, noise_test=False, arithmetic="longdouble"):
    """recoil_e6_i_cross.point with long-double vectors (t = 0). Same keys as the stored rows."""
    import recoil_e6_i_cross as rc

    t0 = time.time()
    rest, state, S, H, dE = rc.setup(omega, 0, kappa, prec)
    at_rest = not Fraction(kappa)
    pt = rc.Pointwise(state, float(rest.energy.mid()), dE, t=0.0, kappa=float(Fraction(kappa)))
    vec, sums = point_vectors_ld(pt, state.basis, n=n, recoil=at_rest, arithmetic=arithmetic)
    row = {"omega": omega, "N": len(state.basis), "quadrature_n": n, "t": "0", "kappa": str(kappa),
           "arithmetic": arithmetic, "E": state.energy.str(25, radius=False),
           "E_rest": rest.energy.str(25, radius=False), "dE": dE}
    with long_double_solve():
        row.update(rc.sums_of(vec, sums, S, H, state, at_rest, prec=prec))
    row["seconds_row"] = round(time.time() - t0)
    if noise_test:
        row["noise"] = noise(vec, sums, S, H, state, at_rest, row, NOISE_EPS, prec=prec)
        row["noise_reported"] = noise(vec, sums, S, H, state, at_rest, row, NOISE_EPS_REPORTED, prec=prec)
    row["seconds"] = round(time.time() - t0)
    log(f"  Omega = {omega} (N = {row['N']}), order {n}, kappa = {kappa}, {arithmetic}: done ({row['seconds']} s)")
    return row


def run_point(tag):
    omega, order, kappa, noise_test = {**POINTS, **DIAGNOSTIC}[tag]
    ROW_DIR.mkdir(exist_ok=True)
    row = point_ld(omega, n=order, kappa=kappa, noise_test=noise_test, log=lambda text: None)
    row["label"] = ("recoil_e6_i_ld.point_ld: one point of the sums of E_i's split for helium 2^3S with the vectors over "
                    "the basis in long double (estimates; no value by itself)")
    if tag in DIAGNOSTIC:
        row["label"] += "; a diagnostic outside rule 3: it enters no value and no u"
    (ROW_DIR / f"{tag}.json").write_text(json.dumps(row, indent=1) + "\n")
    print(f"{tag}: written ({row['seconds']} s)")


def load(tag, directory):
    path = pathlib.Path(directory) / f"{tag}.json"
    return json.loads(path.read_text()) if path.exists() else None


def control(new, stored):
    """G1: the control's differences and limits (limits from the stored noise tests of Omega = 10)."""
    if any(new.get(tag) is None for tag in CONTROL):
        return None
    limits = {"N at rest": stored["noise_o10_rest"]["largest"]["N_transformed"],
              "N at kappa = +h": stored["noise_o10_k1"]["largest"]["N_transformed"],
              "X_Y at rest": stored["noise_o10_rest"]["largest"]["X_Y_both"]}
    found = {"N at rest": new["o8_n8_rest"]["N_transformed"] - stored["o8_n8_rest"]["N_transformed"],
             "N at kappa = +h": new["o8_n8_k1"]["N_transformed"] - stored["o8_n8_k1"]["N_transformed"],
             "X_Y at rest": new["o8_n8_rest"]["X_Y_both"] - stored["o8_n8_rest"]["X_Y_both"]}
    return {"found": found, "limits": limits, "holds": all(abs(found[k]) <= limits[k] for k in found)}


def apply_rule3(new, stored, ea_prime, u_ea_prime, e4, run9_o12_n10, run9_o10_n10):
    """The rule of the module docstring. new: {tag: row} of recoil_e6_i_ld_rows/; stored: {tag: row} of
    recoil_e6_i_rows/ (rule 2's rows and noise tests). 'value' is None when a guard fails or a row is missing."""
    import recoil_e6_i_value as rv

    need_stored = ["o10_n10_rest", "o10_n10_k1", "o10_n10_k-1", "o10_n8_rest", "o10_n8_k1", "o10_n8_k-1",
                   "o8_n8_rest", "o8_n8_k1", "o8_n8_k-1", "o8_n8_k2", "o8_n8_k-2", "o8_n8_t1", "o8_n8_t-1",
                   "noise_o10_rest", "noise_o10_k1"]
    missing = [tag for tag in POINTS if new.get(tag) is None] + [f"stored {tag}" for tag in need_stored if stored.get(tag) is None]
    out = {"missing": missing, "guards": {}, "value": None}
    if missing:
        return out
    h, t = float(H_STEP), float(rv.T_STEP)
    N = lambda rows, tag: rows[tag]["N_transformed"]
    m3 = {"o12_n10": (N(new, "o12_n10_k1") - N(new, "o12_n10_k-1")) / (2 * h),
          "o10_n10": (N(stored, "o10_n10_k1") - N(stored, "o10_n10_k-1")) / (2 * h),
          "o10_n8": (N(stored, "o10_n8_k1") - N(stored, "o10_n8_k-1")) / (2 * h),
          "o8_n8": (N(stored, "o8_n8_k1") - N(stored, "o8_n8_k-1")) / (2 * h)}
    m5_8 = (8 * (N(stored, "o8_n8_k1") - N(stored, "o8_n8_k-1")) - (N(stored, "o8_n8_k2") - N(stored, "o8_n8_k-2"))) / (12 * h)
    row, s10, s10_8, s8 = new["o12_n10_rest"], stored["o10_n10_rest"], stored["o10_n8_rest"], stored["o8_n8_rest"]
    stretch_numeric = (N(stored, "o8_n8_t1") - N(stored, "o8_n8_t-1")) / (2 * t)
    stretch_law = -s8["N_transformed"] - s8["X_b_both"]
    stretch_error = abs(stretch_numeric / stretch_law - 1)
    ctl = control(new, stored)
    norm = max(abs(new[tag]["norm_ratio"] - 1) for tag in NEW)
    ortho = max(new[tag]["ortho_check"] for tag in NEW)
    guards = {
        "G1 control": ctl["holds"],
        "norm": norm < 1e-8,
        "orthogonal": ortho < 1e-20,
        "<D_R> = E4": abs(row["mean_D_R"] - e4) < 1e-6,
        "run 9's row of Omega = 12, order 10": abs(row["N_transformed"] - run9_o12_n10) < 2e-6,
        "stretching law": stretch_error < 1e-3,
    }
    out["guards"] = guards
    out["control"] = ctl
    out["checks"] = {"norm": norm, "orthogonal": ortho, "<D_R> - E4": row["mean_D_R"] - e4,
                     "N(o12_n10_rest) - run 9's row": row["N_transformed"] - run9_o12_n10,
                     "N(stored o10_n10_rest) - run 9's row of Omega = 10": s10["N_transformed"] - run9_o10_n10,
                     "N(o12_n10_rest) - E'_A": row["N_transformed"] - ea_prime,
                     "stretching law, relative error": stretch_error}
    r_x = stored["noise_o10_rest"]["largest"]["X_Y_both"]
    r_n = stored["noise_o10_k1"]["largest"]["N_transformed"]
    x = row["X_Y_both"]
    u_x = {"basis": 2 * (abs(x - s10["X_Y_both"]) + r_x),
           "forms": max(abs(row["X_Y_right"] - x), abs(row["X_Y_left"] - x)),
           "quadrature": abs(s10["X_Y_both"] - s10_8["X_Y_both"]),
           "noise": row["noise"]["largest"]["X_Y_both"],
           "point values (addendum)": abs(row["N_transformed"] - run9_o12_n10)}
    u_m = {"basis": 2 * (abs(m3["o12_n10"] - m3["o10_n10"]) + r_n / h),
           "five-point": abs(m5_8 - m3["o8_n8"]),
           "quadrature": abs(m3["o10_n10"] - m3["o10_n8"]),
           "noise": new["o12_n10_k1"]["noise"]["largest"]["N_transformed"] / h,
           "stretching": abs(m3["o12_n10"]) * stretch_error,
           "point values (addendum)": abs(row["N_transformed"] - run9_o12_n10) / h}
    u_xy = max(u_x["basis"], u_x["forms"]) + u_x["quadrature"] + u_x["noise"] + u_x["point values (addendum)"]
    u_mm = sum(u_m.values())
    out.update({"X_Y": x, "u_X_Y": u_xy, "u_X_Y_terms": u_x, "M": m3["o12_n10"], "u_M": u_mm, "u_M_terms": u_m,
                "M3": m3, "M5_omega8": m5_8, "X_Y_stored_o10_n10": s10["X_Y_both"],
                "X_Y_forms": {k: row[f"X_Y_{k}"] for k in ("plain", "right", "left", "both")},
                "X_d": row["X_d_both"], "X_b": row["X_b_both"], "N_rest": row["N_transformed"],
                "N_k1": N(new, "o12_n10_k1"), "N_k-1": N(new, "o12_n10_k-1"),
                "E_A_prime": ea_prime, "u_E_A_prime": u_ea_prime,
                "noise_reported": {"X_Y at rest": row["noise_reported"]["largest"]["X_Y_both"],
                                   "N at rest": row["noise_reported"]["largest"]["N_transformed"],
                                   "N at kappa = +h": new["o12_n10_k1"]["noise_reported"]["largest"]["N_transformed"],
                                   "eps": NOISE_EPS_REPORTED},
                "noise_rule": {"X_Y at rest": row["noise"]["largest"]["X_Y_both"],
                               "N at rest": row["noise"]["largest"]["N_transformed"],
                               "N at kappa = +h": new["o12_n10_k1"]["noise"]["largest"]["N_transformed"],
                               "eps": NOISE_EPS}})
    if all(guards.values()):
        out["value"] = -ea_prime + m3["o12_n10"] + x
        out["u"] = u_ea_prime + u_xy + u_mm
    return out


def outcome():
    import recoil_e6_i_value as rv

    new = {tag: load(tag, ROW_DIR) for tag in POINTS}
    stored = {tag: load(tag, STORED_DIR) for tag in list(rv.POINTS) + list(rv.NOISE) + list(rv.POINTS2)}
    ea = json.loads((HERE / "ea_prime_third_23S.json").read_text())
    e4 = float(json.loads((HERE / "eq_23S.json").read_text())["values"]["E4"])
    run9 = {r["omega"]: float(r["EA_prime_transformed"]) for r in ea["rows"] if r.get("quadrature_n") == 10}
    return apply_rule3(new, stored, float(ea["values"]["EA_prime"]), float(ea["u"]["EA_prime"]), e4, run9[12], run9[10])


def diagnostic(write=True):
    """The rows of Omega = 10, order 10 with long-double vectors beside the stored double-precision rows of
    the same basis and order and beside the new rows of Omega = 12 (docstring: outside the rule)."""
    import recoil_e6_i_value as rv

    ld10 = {tag.replace("diagnostic_", ""): load(tag, ROW_DIR) for tag in DIAGNOSTIC if "o10_n10" in tag}
    o12n8 = {tag.replace("diagnostic_", ""): load(tag, ROW_DIR) for tag in DIAGNOSTIC if "o12_n8" in tag}
    if any(v is None for v in ld10.values()):
        print("diagnostic rows missing: " + ", ".join(k for k, v in ld10.items() if v is None))
        return None
    st10 = {tag: load(tag, STORED_DIR) for tag in ld10}
    new = {tag: load(tag, ROW_DIR) for tag in NEW}
    noise = {tag: load(tag, STORED_DIR) for tag in rv.NOISE}
    h = float(H_STEP)
    m3 = lambda rows, o: (rows[f"{o}_k1"]["N_transformed"] - rows[f"{o}_k-1"]["N_transformed"]) / (2 * h)
    out = {"label": "a diagnostic outside rule 3 of recoil_e6_i_ld.py (stated before its rows were computed): the rows of "
                    "Omega = 10, order 10 with long-double vectors; estimates; enters no value and no u",
           "long double minus stored double, Omega = 10, order 10": {
               "N at rest": ld10["o10_n10_rest"]["N_transformed"] - st10["o10_n10_rest"]["N_transformed"],
               "N at kappa = +h": ld10["o10_n10_k1"]["N_transformed"] - st10["o10_n10_k1"]["N_transformed"],
               "N at kappa = -h": ld10["o10_n10_k-1"]["N_transformed"] - st10["o10_n10_k-1"]["N_transformed"],
               "X_Y (both sides)": ld10["o10_n10_rest"]["X_Y_both"] - st10["o10_n10_rest"]["X_Y_both"],
               "M (three-point)": m3(ld10, "o10_n10") - m3(st10, "o10_n10")},
           "stored noise tests of Omega = 10 (1e-15 on the double vectors)": {
               "N at rest": noise["noise_o10_rest"]["largest"]["N_transformed"],
               "N at kappa = +h": noise["noise_o10_k1"]["largest"]["N_transformed"],
               "X_Y (both sides)": noise["noise_o10_rest"]["largest"]["X_Y_both"],
               "M (100 x N at kappa = +h)": noise["noise_o10_k1"]["largest"]["N_transformed"] / h},
           "M": {"stored double, Omega = 10": m3(st10, "o10_n10"), "long double, Omega = 10": m3(ld10, "o10_n10"),
                 "long double, Omega = 12": m3(new, "o12_n10")},
           "X_Y": {"stored double, Omega = 10": st10["o10_n10_rest"]["X_Y_both"],
                   "long double, Omega = 10": ld10["o10_n10_rest"]["X_Y_both"],
                   "long double, Omega = 12": new["o12_n10_rest"]["X_Y_both"]},
           "X_Y forms, long double, Omega = 10": {k: ld10["o10_n10_rest"][f"X_Y_{k}"] for k in ("plain", "right", "left", "both")}}
    out["step Omega = 10 to 12"] = {
        "M, against the stored double row (the rule's)": out["M"]["long double, Omega = 12"] - out["M"]["stored double, Omega = 10"],
        "M, between long-double rows": out["M"]["long double, Omega = 12"] - out["M"]["long double, Omega = 10"],
        "X_Y, against the stored double row (the rule's)": out["X_Y"]["long double, Omega = 12"] - out["X_Y"]["stored double, Omega = 10"],
        "X_Y, between long-double rows": out["X_Y"]["long double, Omega = 12"] - out["X_Y"]["long double, Omega = 10"]}
    out["twice the step between long-double rows (NOT the rule's basis terms)"] = {
        "M": 2 * abs(out["step Omega = 10 to 12"]["M, between long-double rows"]),
        "X_Y": 2 * abs(out["step Omega = 10 to 12"]["X_Y, between long-double rows"])}
    if all(v is not None for v in o12n8.values()):
        st8 = {tag: load(tag, STORED_DIR) for tag in ("o10_n8_rest", "o10_n8_k1", "o10_n8_k-1")}
        out["quadrature step, order 8 to 10"] = {
            "X_Y at Omega = 12 (long double)": new["o12_n10_rest"]["X_Y_both"] - o12n8["o12_n8_rest"]["X_Y_both"],
            "X_Y at Omega = 10 (stored; the rule's term)": st10["o10_n10_rest"]["X_Y_both"] - st8["o10_n8_rest"]["X_Y_both"],
            "M at Omega = 12 (long double)": m3(new, "o12_n10") - m3(o12n8, "o12_n8"),
            "M at Omega = 10 (stored; the rule's term)": m3(st10, "o10_n10") - m3(st8, "o10_n8"),
            "N at rest at Omega = 12 (long double)": new["o12_n10_rest"]["N_transformed"] - o12n8["o12_n8_rest"]["N_transformed"],
            "N at rest at Omega = 10 (stored)": st10["o10_n10_rest"]["N_transformed"] - st8["o10_n8_rest"]["N_transformed"]}
    lines = ["A diagnostic outside rule 3 (recoil_e6_i_ld.py): Omega = 10, order 10 with long-double vectors (and, if its rows",
             "exist, Omega = 12 at order 8); estimates. It enters no value and no u.", ""]
    for key, block in out.items():
        if isinstance(block, dict):
            lines.append(key + ":")
            lines += [f"  {k}: {v:+.3e}" if abs(v) < 1e-2 else f"  {k}: {v:.9f}" for k, v in block.items()]
    text = "\n".join(lines) + "\n"
    if write:
        DIAG_JSON.write_text(json.dumps(out, indent=1) + "\n")
        DIAG_TXT.write_text(text)
    sys.stdout.write(text)
    return out


def recoil_row_effect(value, u):
    """Arithmetic on the stored m alpha^6 recoil row (e6_recoil_23S.json: the seven parts added, their u
    added linearly): what the sum and its u would be with this E_i in the place of rule 2's. Not a row."""
    rec = json.loads((HERE / "e6_recoil_23S.json").read_text())
    k = rec["kHz_per_unit"]
    total, u_total = float(rec["values"]["E61"]), float(rec["u"]["E61"])
    new_total = total + value - rec["parts"]["E_i"]["value"]
    new_u = u_total - rec["parts"]["E_i"]["u"] + u
    return {"stored_sum": total, "stored_u": u_total, "sum": new_total, "u": new_u, "stored_kHz": total * k,
            "stored_u_kHz": u_total * k, "kHz": new_total * k, "u_kHz": new_u * k}


def assemble(write=True):
    out = outcome()
    rule2 = json.loads((HERE / "e6_recoil_i_23S.json").read_text())
    data = {"state": "2^3S",
            "label": "E_i of the alpha^6 m^2/M recoil correction of helium 2^3S by rule 3 (recoil_e6_i_ld.py; task R3d, "
                     "item 1): Omega = 12, order 10, vectors over the basis in long double; estimates; preregistered work, "
                     "not blind. 'values' is present only if the rule gives a value",
            "rule_outcome": out}
    lines = ["E_i of the alpha^6 m^2/M recoil correction, helium 2^3S, on one more basis (task R3d, item 1); estimates.",
             "E_i = -E'_A + M + X_Y (NOTES.md 25e); rule 3 is the docstring of recoil_e6_i_ld.py.", ""]
    if out["missing"]:
        lines.append("NO VALUE: missing: " + ", ".join(out["missing"]))
    else:
        lines.append("guards: " + ", ".join(f"{k}: {'holds' if v else 'FAILS'}" for k, v in out["guards"].items()))
        c = out["control"]
        lines.append("control (Omega = 8, order 8; long-double vectors minus the stored double rows; limit from the stored "
                     "noise test of Omega = 10): " + ", ".join(f"{k} {c['found'][k]:+.2e} (limit {c['limits'][k]:.2e})" for k in c["found"]))
        lines.append("checks: " + ", ".join(f"{k} {v:+.3e}" for k, v in out["checks"].items()))
        f = out["X_Y_forms"]
        lines.append(f"X_Y = {out['X_Y']:.9f} (X_d {out['X_d']:.9f}, X_b {out['X_b']:.9f}; plain {f['plain']:.9f}, right "
                     f"{f['right']:.9f}, left {f['left']:.9f}; stored row of Omega = 10, order 10: {out['X_Y_stored_o10_n10']:.9f}), "
                     f"u {out['u_X_Y']:.2e}: " + ", ".join(f"{k} {v:.2e}" for k, v in out["u_X_Y_terms"].items()))
        lines.append(f"M = {out['M']:.9f} (three-point; N at rest {out['N_rest']:.9f}, at kappa = +1/100 {out['N_k1']:.9f}, at "
                     f"-1/100 {out['N_k-1']:.9f}; stored: Omega = 10, order 10: {out['M3']['o10_n10']:.9f}, order 8: "
                     f"{out['M3']['o10_n8']:.9f}, Omega = 8: {out['M3']['o8_n8']:.9f}), u {out['u_M']:.2e}: "
                     + ", ".join(f"{k} {v:.2e}" for k, v in out["u_M_terms"].items()))
        lines.append(f"E'_A = {out['E_A_prime']:.9f}, u {out['u_E_A_prime']:.2e} (run 11)")
        n1, n2 = out["noise_rule"], out["noise_reported"]
        lines.append(f"noise tests on the long-double vectors (largest change in three draws): at {n1['eps']:.0e}: X_Y "
                     f"{n1['X_Y at rest']:.2e}, N at rest {n1['N at rest']:.2e}, N at kappa = +1/100 {n1['N at kappa = +h']:.2e}; "
                     f"at {n2['eps']:.0e} (reported, not in u): {n2['X_Y at rest']:.2e}, {n2['N at rest']:.2e}, {n2['N at kappa = +h']:.2e}")
        if out["value"] is None:
            lines.append("NO VALUE: a guard fails. The arithmetic -E'_A + M + X_Y would be "
                         f"{-out['E_A_prime'] + out['M'] + out['X_Y']:.9f} (not a value; compared with nothing).")
        else:
            lines.append(f"E_i = {out['value']:.9f} with u = {out['u']:.2e}   (alpha^6 m^2/M)")
            lines.append(f"rule 2 (Omega = 10, stored): E_i = {float(rule2['values']['E_i']):.9f} with u = {float(rule2['u']['E_i']):.2e}; "
                         f"rule 3 minus rule 2: {out['value'] - float(rule2['values']['E_i']):+.2e}")
            data["values"] = {"E_i": f"{out['value']:.10f}", "X_Y": f"{out['X_Y']:.10f}", "M": f"{out['M']:.10f}"}
            data["u"] = {"E_i": f"{out['u']:.2e}", "X_Y": f"{out['u_X_Y']:.2e}", "M": f"{out['u_M']:.2e}"}
            effect = recoil_row_effect(out["value"], out["u"])
            data["recoil_row_effect"] = effect
            lines.append("What it would do to the m alpha^6 recoil row (e6_recoil_23S.json; arithmetic only: the row is NOT "
                         "formed again here and keeps rule 2's E_i): the sum of the seven parts "
                         f"{effect['stored_sum']:.9f} (u {effect['stored_u']:.2e}) would be {effect['sum']:.9f} "
                         f"(u {effect['u']:.2e}); in kHz {effect['stored_kHz']:.4f} (u {effect['stored_u_kHz']:.4f}) would be "
                         f"{effect['kHz']:.4f} (u {effect['u_kHz']:.4f}).")
    text = "\n".join(lines) + "\n"
    if write:
        OUT_JSON.write_text(json.dumps(data, indent=1) + "\n")
        OUT_TXT.write_text(text)
    sys.stdout.write(text)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--run", help="one point, by its tag")
    parser.add_argument("--assemble", action="store_true")
    parser.add_argument("--diagnostic", action="store_true", help="the rows of Omega = 10 in long double, outside the rule")
    args = parser.parse_args()
    if args.list:
        print("\n".join(list(POINTS) + list(DIAGNOSTIC)))
    elif args.run:
        run_point(args.run)
    elif args.assemble:
        assemble()
    elif args.diagnostic:
        diagnostic()


if __name__ == "__main__":
    main()
