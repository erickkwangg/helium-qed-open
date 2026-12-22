#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P, E_L2), run 14: the response P_L2(k) of 2^3P at production level, from the three
families of pfam.py. Every number from this file is an **estimate**. `build` rows are convergence data: this
script forms no value of E_L2 and compares nothing with a published number. A later rule (E2P, not written
yet) does that from these rows; it must be pushed before its rows and before any E0(K) of a 2^3P row is
looked at, because the lead has seen the published E_L2 of 2^3P (run 2).

    python helium/w3/el2_p_pl2.py build --omega-s 6 --omega 5 --out helium/w3/el2_p_pl2_rows/S6_O5.json
    python helium/w3/el2_p_pl2.py steps BASE.json ROW.json [ROW.json ...] --out helium/w3/el2_p_study_run14.txt

What is new against el2_p_trial.py (runs 12 and 13; that script is kept as the record of those rows):
 1. check 3 of el2_pl2.py for each family: the double-precision spectrum against 512-bit linear solves of the
    dipole response J(k) at k = 0.1, 100, 1e4;
 2. the family is named by options, one basis direction each, so that a rule can say which basis a row has:
    `--steep-omega` (the powers of the steep sets apart from the bulk sets), `--amax`, `--cplus`,
    `--spectator`, `--omega-family`, besides `--cross` and the ladder `--rungs`;
 3. the reading functions a rule needs: `kp` (k P_N of a stored row), `low_integral` (the PRINCIPAL VALUE of
    int_0^K k P_N dk in closed form), `bracket`, `constants` (with u), the fits with and without a linear
    term, and `e0`, the estimator of rule E2a's kind. They read the rows of el2_p_trial.py as well.

Definitions (el2_pl2.py, pfam.py; YPP18 = arXiv:1808.00806v3, labels `eq:PL2:0`, `eqL2`). For the three
components psi_m of the 3P^o state, with s the norm of one component and c_f = 3, 2, 1 the contraction factor
of the 3S^e, 3P^e and 3D^e family (pfam.FAMILIES; measured against the exact overlap matrices, NOTES.md 20d):
    P_N(k) = - sum_f sum_n alpha_fn beta_fn / [3 s c_f (omega_fn + k)],        omega_n = E_n - E,
    k P_L2 = A_2 + B_2/sqrt(k) + C_2 ln k/k + D_2/k + w(k),
    E_L2 = (4/3 pi) lim_K F(K),   F(K) = PV int_0^K k P_L2 dk - [A_2 K + 2 B_2 sqrt K + (C_2/2) ln^2 K + D_2 ln K].

THE PRINCIPAL VALUE. The 2^3S state lies below 2^3P, so the 3S^e family has one negative omega (-0.042 07 at
Omega = 6) and k P_L2 has a pole at k = -omega. The energy shift is the real part, the principal value (the
imaginary part is the decay rate of 2^3P to 2^3S; the Bethe logarithm of an excited state has ln|E_n - E| for
the same reason). Per pseudostate, for either sign of omega,
    PV int_0^K k dk/(omega + k) = K - omega ln|1 + K/omega|.
tests/test_w3_el2_p_pl2.py checks this against a numerical principal value (mpmath) on made-up poles.

THE ESTIMATOR (not applied to any 2^3P row in run 14; see the first paragraph)
    E0(K) = (4/3 pi) [PV int_0^K k P_N dk - bracket(K) + rho T_H(K)],   rho = B_2(2^3P)/B_2(He+ 1s),
with el2_tail.py's He+(1s) tail T_H, exactly rule E2a's E0 (el2_rule.e0) with the principal value and the
family weights. `e0(..., own_a2=True)` takes the A_2 of the bracket from the row itself (`A2_own`, the direct
A_2 of the row's variational state on the row's quadrature): a complete family returns the state's own A_2 as
its closure, not the true one, and the difference times K is linear in K (at Omega = 6 it is 5.7e-4 K). The
test file checks `e0` against el2_rule.e0 on a stored 2^3S row rewritten as a one-family row.
"""
import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))

Z = 2
PREF = 4 / (3 * math.pi)
CONTRACTION = {"S": 3, "Pe": 2, "D": 1}            # pfam.FAMILIES[...]["contraction"] (tested equal)
KGRID = [0.01, 0.1, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4]
KCHECK = [0.1, 100.0, 1e4]
LADDER = ["5", "10", "20", "40", "80", "160", "320", "640", "1280", "2560", "5120"]
BULK = (("3/5", "2"), ("5/2", "5/2"))
GRIDS = {"M": [200, 300, 500, 700, 1000, 1500, 2000],          # rule E2a's three grids
         "lo": [150, 200, 300, 500, 700, 1000, 1500],
         "hi": [300, 500, 700, 1000, 1500, 2000, 3000],
         "G9": [150, 200, 300, 500, 700, 1000, 1500, 2000, 3000]}      # rule E3b's grid for the forms with m K
FITS = (("L", "M"), ("Q", "M"), ("L", "lo"), ("L", "hi"), ("LW", "G9"), ("QW", "G9"), ("LW", "hi"))


# ------------------------------------------------------------------------------------------------
# The families
# ------------------------------------------------------------------------------------------------
def families(omega, rungs, cross=False, steep_omega=None, amax=1, cplus=0, spectators=(), omega_family=None,
             bulk=BULK):
    """{family: [(kind, Primitive)]}. With the defaults this is el2_p_trial.families(omega, rungs, cross=cross)
    (tested). The options, one direction each:
      steep_omega    the steep sets have a + b + c <= steep_omega - 1 (default: omega, as in the trial rows, so
                     that raising omega raised the bulk sets AND the powers of the steep sets);
      amax           a <= amax on the steep electron (default 1);
      cplus          the limits of the power of r12 on the steep sets, each raised by cplus (defaults: 3S^e on
                     (kappa, 3/5) c <= 2, every other steep set c <= 1);
      spectators     further exponents of the electron that is not steep: all four steep sets on (kappa, sp);
      omega_family   {'S' | 'Pe' | 'D': Omega of that family's bulk sets} (defaults omega + 1, omega, omega)."""
    import pfam
    fs = pfam.family_set
    so = (omega if steep_omega is None else steep_omega) - 1
    om = {"S": omega + 1, "Pe": omega, "D": omega}
    om.update(omega_family or {})
    S, Pe, D = [], [], []
    for al, be in bulk:
        S += fs("S", om["S"], al, be)
        Pe += fs("Pe", om["Pe"], al, be)
        D += fs("D", om["D"], al, be, "12")
        D += fs("D", om["D"], al, be, "11")
        if al != be:
            D += fs("D", om["D"], be, al, "11")

    def steep(fam, kap, other, cmax, kind=None, only_c=None):
        got = fs(fam, so, kap, other, kind) if kind else fs(fam, so, kap, other)
        if only_c is not None:
            return [(k, f) for k, f in got if f.a <= amax and f.c == only_c]
        return [(k, f) for k, f in got if f.a <= amax and f.c <= cmax]

    for kap in rungs:
        S += steep("S", kap, "3/5", 2 + cplus)
        S += steep("S", kap, "2", 1 + cplus)
        Pe += steep("Pe", kap, "3/5", 1 + cplus)
        D += steep("D", kap, "3/5", 1 + cplus, "12")
        D += steep("D", kap, "2", 1 + cplus, "11")
        if cross:
            S += steep("S", kap, "2", None, only_c=2 + cplus)
            Pe += steep("Pe", kap, "2", 1 + cplus)
            D += steep("D", kap, "2", 1 + cplus, "12")
            D += steep("D", kap, "3/5", 1 + cplus, "11")
        for sp in spectators:
            S += steep("S", kap, sp, 2 + cplus)
            Pe += steep("Pe", kap, sp, 1 + cplus)
            D += steep("D", kap, sp, 1 + cplus, "12")
            D += steep("D", kap, sp, 1 + cplus, "11")
    return {"S": S, "Pe": Pe, "D": D}


# ------------------------------------------------------------------------------------------------
# One row
# ------------------------------------------------------------------------------------------------
def build(args):
    import el2_helium as el2
    import el2_p_a2
    import el2_pl2
    import pfam
    from states import solve_state
    assert {k: v["contraction"] for k, v in pfam.FAMILIES.items()} == CONTRACTION
    t0 = time.time()
    third = getattr(args, "third", None)
    sets = None
    if third:                         # run 14 (addendum): a third exponent pair for the state (state_p_scan.py)
        from fractions import Fraction
        from states import STATE_SETUPS
        sets = list(STATE_SETUPS["2^3P"]["sets"]) + [tuple(Fraction(x) for x in third)]
    st = solve_state("2^3P", args.omega_s, sets=sets)
    s = float(st.s.mid())
    omega_family = dict(zip(args.omega_family[::2], map(int, args.omega_family[1::2])))
    bases = families(args.omega, args.rungs, cross=args.cross, steep_omega=args.steep_omega, amax=args.amax,
                     cplus=args.cplus, spectators=tuple(args.spectator), omega_family=omega_family)
    radii = el2_pl2.steep_radii(args.rungs + ["2"]) if args.rungs else []
    rule = el2.steep_rule(args.order, radii)
    own = el2_p_a2.row_p(st, args.order)                 # this state's own A_2, <T>, norm on the plain rule
    norms = pfam.channel_norms(st, rule)
    row = {"label": "convergence data (estimates); no value of E_L2", "driver": "el2_p_pl2.py",
           "omega_s": args.omega_s, "N_state": len(st.basis), "E": float(st.energy.mid()), "s": s,
           "state_sets": [[str(a), str(b)] for a, b in st.sets],
           "omega": args.omega, "steep_omega": args.omega if args.steep_omega is None else args.steep_omega,
           "rungs": args.rungs, "order": args.order, "cross": bool(args.cross), "amax": args.amax,
           "cplus": args.cplus, "spectators": list(args.spectator), "omega_family": omega_family,
           "points": int(rule[0].size), "A2_own": own["A2"], "A2_own_guards": {"norm_rel": own["norm_rel"],
                                                                              "T_minus_exact": own["T_minus_exact"]},
           "channel_norms": {k: float(v) for k, v in norms.items()}, "Z_Q1": Z * float(st.Q1().mid()),
           "kcheck": KCHECK, "check3_prec": args.check3_prec, "families": {}}
    ks = np.array(KGRID)
    tot = {"trk": 0.0, "sum_w": 0.0, "sum_w_omega": 0.0, "closure_ab": 0.0}
    for fam, basis in bases.items():
        t1 = time.time()
        S, T, V, W = pfam.exact_components(fam, basis, workers=args.workers)
        H = T - Z * V + W
        t2 = time.time()
        vec = pfam.source_vectors(st, fam, basis, rule, workers=args.workers)
        t3 = time.time()
        bx = pfam.dipole_vector_exact(basis, st)
        bxf = np.array([float(v.mid()) for v in bx])
        t4 = time.time()
        omegas, (alpha, beta, beta_q), info = el2_pl2.spectrum(H, S, st.energy, [list(vec["a"]), bx, list(vec["b"])])
        t5 = time.time()
        if args.check3_prec:
            j_direct = el2_pl2.direct_j(H, S, st.energy, bx, KCHECK, st.s, prec=args.check3_prec)
            j_spec = [float(3 * np.sum(beta**2 / (omegas + k)) / s) for k in KCHECK]
            check3 = [a / b - 1 for a, b in zip(j_spec, j_direct)]
        else:
            check3 = None
        t6 = time.time()
        c = CONTRACTION[fam] * 3 * s
        w = beta**2 / c
        jq = np.sum(beta_q**2 / (omegas + ks[:, None]), axis=1) / np.sum(beta**2 / (omegas + ks[:, None]), axis=1) - 1
        part = {"N": len(basis), "lowest_omega": float(omegas.min()), "highest_omega": float(omegas.max()),
                "check1_b_quadrature_error": float(np.max(np.abs(vec["b"] - bxf)) / np.max(np.abs(bxf))),
                "check2_J_quadrature_b_relative": float(np.max(np.abs(jq))),
                "check3_J_spectrum_minus_solve_relative": check3,
                "closure_ab_quadrature_b": -float(np.sum(alpha * beta_q)) / c,
                "orthonormality": info["orthonormality"], "sum_w": float(np.sum(w)),
                "trk": (2 / 3) * float(np.sum(w / omegas)), "sum_w_omega": float(np.sum(w * omegas)),
                "closure_ab": -float(np.sum(alpha * beta)) / c,
                "seconds": {"matrices": t2 - t1, "vectors": t3 - t2, "exact_b": t4 - t3, "spectrum": t5 - t4,
                            "check3": t6 - t5},
                "omegas": [float(x) for x in omegas], "alpha": [float(x) for x in alpha], "beta": [float(x) for x in beta]}
        for key in tot:
            tot[key] += part[key]
        row["families"][fam] = part
        print(f"{fam}: N = {part['N']}, omega from {part['lowest_omega']:+.6f} to {part['highest_omega']:.3e}; "
              f"check 1 {part['check1_b_quadrature_error']:.1e}, check 2 {part['check2_J_quadrature_b_relative']:.1e}, "
              f"check 3 {'not run' if check3 is None else '%.1e' % max(abs(v) for v in check3)}; "
              f"sum w {part['sum_w']:.6f} of {norms[fam]:.6f}; seconds "
              + " + ".join(f"{v:.0f}" for v in part["seconds"].values()), flush=True)
    row.update(tot)
    row["kgrid"], row["k_PL2"] = KGRID, [float(x) for x in kp(row, KGRID)]
    row["seconds_total"] = time.time() - t0
    print(f"Thomas-Reiche-Kuhn {tot['trk']:.8f} (2);  sum w {tot['sum_w']:.7f} of <P^2> {norms['P2']:.7f};  "
          f"sum w omega {tot['sum_w_omega']:.5f} of Z Q1 {row['Z_Q1']:.5f};  closure of a.b {tot['closure_ab']:.6f} "
          f"of own A_2 {own['A2']:.6f}")
    print(f"total {row['seconds_total']:.0f} s", flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")
    return row


# ------------------------------------------------------------------------------------------------
# Reading a stored row (of this driver or of el2_p_trial.py)
# ------------------------------------------------------------------------------------------------
def poles(row):
    """(omega_n, r_n) over all families: P_N(k) = - sum_n r_n/(omega_n + k), r_n = alpha_n beta_n/(3 s c_f)."""
    om, res = [], []
    for fam, part in row["families"].items():
        c = CONTRACTION[fam] * 3 * row["s"]
        om.append(np.array(part["omegas"], float))
        res.append(np.array(part["alpha"], float) * np.array(part["beta"], float) / c)
    return np.concatenate(om), np.concatenate(res)


def kp(row, ks):
    """k P_N(k) of a stored row."""
    om, r = poles(row)
    ks = np.atleast_1d(np.asarray(ks, float))
    return -ks * np.sum(r / (om + ks[:, None]), axis=1)


def pv_kernel(om, K):
    """PV int_0^K k dk/(omega + k) = K - omega ln|1 + K/omega|, for either sign of omega (not at K = -omega)."""
    om = np.asarray(om, float)
    x = K / om
    safe = np.where(x > -0.5, x, 0.0)
    log = np.where(x > -0.5, np.log1p(safe), np.log(np.abs(1.0 + np.where(x > -0.5, 1.0, x))))
    return K - om * log


def low_integral(row, K):
    """The principal value of int_0^K k P_N(k) dk of a stored row, in closed form."""
    om, r = poles(row)
    return float(-np.sum(r * pv_kernel(om, K)))


def constants():
    """(c, cu): our large-k constants of P_L2 for 2^3P and their u. A_2 of rule A2P (run 12); B_2, C_2
    (multiples of Q1) and D_2 of rule D2 (run 2)."""
    a2 = json.loads((HERE / "el2_a2_g3_23P.json").read_text())["rules"]["A2"]
    d2 = json.loads((HERE / "el2_d2_23P.json").read_text())
    c = {"A2": a2["value"], "B2": d2["B2"]["value"], "C2": d2["C2"]["value"], "D2": d2["D2"]["value"]}
    cu = {"A2": a2["u"], "B2": d2["B2"]["u"], "C2": d2["C2"]["u"], "D2": d2["D2"]["u"]}
    return c, cu


def bracket(c, K):
    return c["A2"] * K + 2 * c["B2"] * math.sqrt(K) + c["C2"] / 2 * math.log(K) ** 2 + c["D2"] * math.log(K)


def e0(row, K, c, own_a2=False):
    """The estimator E0(K) of the docstring. NOT to be applied to a 2^3P row before rule E2P is pushed."""
    import el2_tail
    cc = dict(c, A2=row["A2_own"]) if own_a2 else c
    return PREF * (low_integral(row, K) - bracket(cc, K) + el2_tail.rho(c["B2"]) * el2_tail.t_hydrogen(K))


def fit(Ks, y, form="L"):
    """(E, coefficients, residuals) of a least-squares fit with equal weights, x = K^-1/2:
        L:  E - p x - x^2 (q + s ln K)        Q:  E - p x - q x^2 - r x^3            (rule E2a's forms)
        LW, QW: the same plus m K/1000                                              (rule E3b's forms)"""
    Ks = np.asarray(Ks, float)
    y = np.asarray(y, float)
    x = Ks ** -0.5
    cols = [np.ones_like(x), -x, -x**2, -x**2 * np.log(Ks) if form in ("L", "LW") else -x**3]
    if form in ("LW", "QW"):
        cols.append(Ks / 1000.0)
    M = np.stack(cols, axis=1)
    coef, *_ = np.linalg.lstsq(M, y, rcond=None)
    return float(coef[0]), [float(v) for v in coef], [float(v) for v in (M @ coef - y)]


def checks(row):
    """(check 1, check 2, check 3): the largest over the families; check 3 is None on rows without it (those
    of el2_p_trial.py), and all three are None on run 12's first two rows, made before the exact b existed."""
    fam = list(row["families"].values())
    if any("check1_b_quadrature_error" not in p for p in fam):
        return (None, None, None)
    c3 = [p.get("check3_J_spectrum_minus_solve_relative") for p in fam]
    return (max(p["check1_b_quadrature_error"] for p in fam), max(p["check2_J_quadrature_b_relative"] for p in fam),
            None if any(v is None for v in c3) else max(abs(x) for v in c3 for x in v))


# ------------------------------------------------------------------------------------------------
# The basis study: steps between rows (differences only; no value)
# ------------------------------------------------------------------------------------------------
def step(row, base, Ks=(100, 300, 1000, 2000, 3000)):
    """What a change of basis does: the change of k P_N on the grid, and the change of
    (4/3 pi) PV int_0^K k P_N dk (alpha^7 m; this is the change of E0(K), every other term of E0 being the
    same for the two rows unless their states differ). A difference of two rows: no value of E_L2."""
    ks = np.array(base["kgrid"])
    return {"k_PL2": [float(v) for v in (kp(row, ks) - kp(base, ks))],
            "E0": {K: PREF * (low_integral(row, K) - low_integral(base, K)) for K in Ks}}


def fitted_step(row, base, form="L", grid="M", own=False):
    """The change of the fitted limit E between two rows. A least-squares fit is linear in its data, so this is
    the fit of the DIFFERENCE of the two rows' E0(K): (4/3 pi) times the difference of their low integrals
    (every other term of E0 is the same for one state and one set of constants). No E0 and no value is formed.
    own: for rows of different states, each with its own A_2 in the bracket (e0(..., own_a2=True))."""
    Ks = np.array(GRIDS[grid], float)
    y = np.array([PREF * (low_integral(row, K) - low_integral(base, K)) for K in Ks])
    if own:
        y = y - PREF * (row["A2_own"] - base["A2_own"]) * Ks
    return fit(Ks, y, form)[0]


def describe(r):
    fam = r["families"]
    text = (f"state Omega = {r['omega_s']}"
            + (f" with the third pair ({', '.join(r['state_sets'][2])})" if len(r.get("state_sets", [])) > 2 else "")
            + f", bulk Omega = {r['omega']}"
            + (f", steep Omega = {r['steep_omega']}" if r.get("steep_omega", r["omega"]) != r["omega"] else "")
            + f", {len(r['rungs'])} rungs {r['rungs'][0]} to {r['rungs'][-1]}"
            + (", cross" if r.get("cross") else "") + (f", a <= {r['amax']}" if r.get("amax", 1) != 1 else "")
            + (f", c + {r['cplus']}" if r.get("cplus") else "")
            + (f", spectators {r['spectators']}" if r.get("spectators") else "")
            + (f", bulk Omega by family {r['omega_family']}" if r.get("omega_family") else "")
            + (f", order {r['order']}" if r["order"] != 8 else ""))
    return text + "; N = " + " + ".join(str(fam[k]["N"]) for k in fam)


def steps_table(base_file, files, out=None):
    Ks = (100, 300, 1000, 2000, 3000)
    base = json.loads(pathlib.Path(base_file).read_text())
    bname = pathlib.Path(base_file).stem
    L = ["W3 run 14: steps of P_L2(k) of 2^3P between stored rows (el2_p_pl2.py steps). Convergence data, estimates:",
         "differences of rows only; no value of E_L2, no E0(K), no fit, nothing compared with a published number.",
         "", f"base {bname}: {describe(base)}",
         "   checks 1, 2, 3: " + ", ".join("not run" if v is None else f"{v:.1e}" for v in checks(base))
         + f";  Thomas-Reiche-Kuhn {base['trk']:.8f};  closure of a.b {base['closure_ab']:.6f} of own A_2 {base['A2_own']:.6f}"]
    rows = [(pathlib.Path(f).stem, json.loads(pathlib.Path(f).read_text())) for f in files]
    for name, r in rows:
        L.append(f"{name}: {describe(r)}")
        L.append("   checks 1, 2, 3: " + ", ".join("not run" if v is None else f"{v:.1e}" for v in checks(r))
                 + f";  Thomas-Reiche-Kuhn {r['trk']:.8f};  closure of a.b {r['closure_ab']:.6f} of own A_2 {r['A2_own']:.6f}")
    ks = base["kgrid"]
    L += ["", f"change of k P_L2(k) from {bname}", "%-26s" % "row" + "".join("%11g" % k for k in ks)]
    st = {name: step(r, base, Ks) for name, r in rows}
    for name, _ in rows:
        L.append("%-26s" % name + "".join("%11.2e" % v for v in st[name]["k_PL2"]))
    L += ["", f"change of (4/3 pi) PV int_0^K k P_L2 dk from {bname} (alpha^7 m; the change of E0(K) for one state)",
          "%-26s" % "row" + "".join("%11g" % K for K in Ks)]
    for name, _ in rows:
        L.append("%-26s" % name + "".join("%+11.5f" % st[name]["E0"][K] for K in Ks))
    L += ["", f"change of the fitted limit from {bname} (alpha^7 m): the fit of the difference of the two rows' E0(K);",
          "forms L, Q (rule E2a) and LW, QW (with m K/1000, rule E3b) on the grids M, lo, hi, G9 of el2_p_pl2.GRIDS",
          "%-26s" % "row" + "".join("%11s" % f"{form} on {grid}" for form, grid in FITS)]
    for name, r in rows:
        st[name]["fitted"] = {f"{form} on {grid}": fitted_step(r, base, form, grid) for form, grid in FITS}
        L.append("%-26s" % name + "".join("%+11.5f" % v for v in st[name]["fitted"].values()))
    if any(r["omega_s"] != base["omega_s"] for _, r in rows):
        L += ["", "the same with each row's own A_2 in the bracket (rows of another state than the base)"]
        for name, r in rows:
            if r["omega_s"] != base["omega_s"]:
                L.append("%-26s" % name + "".join("%+11.5f" % fitted_step(r, base, form, grid, own=True) for form, grid in FITS))
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        with open(out, "a") as fh:
            fh.write(text + "\n")
    return st


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--omega-s", type=int, default=6, help="Omega of the 2^3P state")
    b.add_argument("--third", nargs=2, help="a third exponent pair for the state, e.g. 5/2 2 (run 14, addendum)")
    b.add_argument("--omega", type=int, default=4, help="Omega of the bulk sets (3S^e: one more)")
    b.add_argument("--steep-omega", type=int, help="the steep sets have a + b + c <= this - 1 (default: --omega)")
    b.add_argument("--rungs", nargs="*", default=LADDER)
    b.add_argument("--amax", type=int, default=1)
    b.add_argument("--cplus", type=int, default=0)
    b.add_argument("--cross", action="store_true", help="steep functions with the other spectator too")
    b.add_argument("--spectator", action="append", default=[], help="one more spectator exponent, e.g. 5/2")
    b.add_argument("--omega-family", nargs="*", default=[], help="pairs: family Omega, e.g. S 7 D 6")
    b.add_argument("--order", type=int, default=8)
    b.add_argument("--workers", type=int, default=2)
    b.add_argument("--check3-prec", type=int, default=512, help="bits of the solves of check 3 (0: skip it)")
    b.add_argument("--out")
    t = sub.add_parser("steps")
    t.add_argument("base")
    t.add_argument("files", nargs="+")
    t.add_argument("--out", help="append the table to this file")
    args = ap.parse_args()
    if args.cmd == "build":
        build(args)
    else:
        steps_table(args.base, args.files, args.out)


if __name__ == "__main__":
    main()
